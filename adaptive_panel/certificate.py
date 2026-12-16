"""Sharp adverse-count rank certificates on a fixed panel.

Standard library only. The only randomization here is the uniform size-k subset.
Use sharp(n, k, ranks, h=h); ranks[a] is the pre-specified cap rank when a
sampled units have nonpositive alignment. Zero means off, and a=k forces off.
No empirical moments or tolerance labels are used to select a map.
"""
import argparse
from dataclasses import asdict, dataclass
from fractions import Fraction
from functools import lru_cache
from itertools import combinations_with_replacement
from math import comb
import json


@dataclass(frozen=True)
class Certificate:
    count: int
    total: int
    d: int
    word: str

    @property
    def probability(self):
        return Fraction(self.count, self.total)


def choose(n, k):
    return comb(n, k) if 0 <= k <= n else 0


def _check(n, k, ranks, h, d, observed):
    if not all(type(y) is int for y in (n, k, h)) or not 1 <= k < n or not 1 <= h <= n-k:
        raise ValueError("require integer 1 <= k < n and 1 <= h <= n-k")
    ranks = tuple(ranks)
    if len(ranks) not in (k, k+1) or any(type(r) is not int or not 0 <= r <= k for r in ranks):
        raise ValueError("supply k or k+1 integer ranks in [0,k]")
    for label, x, bound in (("d", d, n), ("observed", observed, k)):
        if x is not None and (type(x) is not int or not 0 <= x <= bound):
            raise ValueError(f"invalid {label}")
    return ranks[:k] + (0,)


@lru_cache(maxsize=60000)
def _splits(left, right, x, y, s, k):
    """Counts by sampled D count at an omitted pivot.

    Pick s earlier and k-s later indices. Earlier/later D populations are
    x and y. Require at least one later P. Impossible choices are excluded.
    """
    counts = [0]*k
    for p in range(max(0, s-left+x), min(x, s)+1):
        before = comb(x, p)*comb(left-x, s-p)
        for q in range(max(0, k-s-right+y), min(y, k-s-1)+1):
            counts[p+q] += before*comb(y, q)*comb(right-y, k-s-q)
    return tuple((a, size) for a, size in enumerate(counts) if size)


def _weight(n, k, ranks, pivot, x, y, h, zero, mean, observed):
    left, right = pivot-1, n-pivot
    lo, hi = max(0, k-right), min(left, k-1)
    if not mean:
        s = pivot-h
        if not lo <= s <= hi:
            return 0
        lo = hi = s
    score = 0
    for s in range(lo, hi+1):
        for a, amount in _splits(left, right, x, y, s, k):
            if (observed is None or observed == a) and ranks[a] > s and (not zero or ranks[a] > a):
                score += amount
    return score


def _denom(n, k, d, observed, mean):
    samples = (comb(n, k) if observed is None else
               choose(d, observed)*choose(n-d, k-observed))
    return samples*(n-k if mean else 1)


def witness_count(word, k, ranks, *, h=1, zero=False, mean=False, observed=None):
    """Evaluate the extremal panel for a specified sign word, not the mean of a random word."""
    n, d = len(word), word.count("D")
    ranks = _check(n, k, ranks, h, d, observed)
    if set(word) - {"D", "P"} or (zero and "PD" in word):
        raise ValueError("a sign word uses D and P only; zero tolerance requires D first")
    if not _denom(n, k, d, observed, mean):
        raise ValueError("infeasible conditional sample")
    x = result = 0
    for pivot, letter in enumerate(word, 1):
        after = x + (letter == "D")
        result += _weight(n, k, ranks, pivot, x, d-after, h, zero, mean, observed)
        x = after
    return result


def _one_total(n, k, ranks, d, h, zero, mean, observed):
    if zero:
        word = "D"*d+"P"*(n-d)
        return witness_count(word, k, ranks, h=h, zero=True, mean=mean, observed=observed), word

    # A state x stores the best score through the current prefix with x Ds.
    # At a tie take the smaller binary word (P=0). Common suffixes available
    # to that state depend on x only. Never optimize separately for different a.
    states = {0: (0, 0)}
    for i in range(1, n+1):
        nxt = {}
        for x, (value, word) in states.items():
            for u in (0, 1):
                z = x+u
                if z > d or d-z > n-i:
                    continue
                add = _weight(n, k, ranks, i, x, d-z, h, False, mean, observed)
                cand = value+add, (word << 1) | u
                old = nxt.get(z)
                if old is None or cand[0] > old[0] or (cand[0] == old[0] and cand[1] < old[1]):
                    nxt[z] = cand
        states = nxt
    score, bits = states[d]
    return score, format(bits, f"0{n}b").translate(str.maketrans("01", "PD"))


def sharp(n, k, ranks, *, h=1, d=None, zero=False, mean=False, observed=None):
    """Exact sup over all realizable sign orders; d=None also optimizes the D total.

    mean=False targets Pr{V>=h}. mean=True targets E[V/(n-k)] and ignores
    the valid h argument. observed=a conditions on exactly a sampled D, with
    the appropriate hypergeometric denominator for EACH compatible d. In
    general a conditional probability is not the unconditional certificate.
    """
    ranks = _check(n, k, ranks, h, d, observed)
    best = None
    for total_D in (range(n+1) if d is None else (d,)):
        den = _denom(n, k, total_D, observed, mean)
        if not den:
            continue
        score, word = _one_total(n, k, ranks, total_D, h, zero, mean, observed)
        if best is None or score*best.total > best.count*den:
            best = Certificate(score, den, total_D, word)
    if best is None:
        raise ValueError("no compatible panel has positive conditional probability")
    if not 0 <= best.count <= best.total:
        raise ArithmeticError("invalid count")
    return best


def first_rank_design(n, k, alpha=Fraction(1, 5)):
    """Locked design: smallest h at which the first sampled cap is feasible."""
    if not 1 <= k < n or not 0 < alpha < 1:
        raise ValueError("check n, k and alpha")
    N = comb(n, k)
    return next((h for h in range(1, n-k+1) if Fraction(comb(n-h, k), N) <= alpha), None)


def frontier(n, k, h, alpha=Fraction(1, 5)):
    """Positive tolerance. Optimize allowed rank sum, not prediction utility."""
    data = []
    for ranks in combinations_with_replacement(range(1, k+1), k):
        result = sharp(n, k, ranks, h=h)
        data.append((ranks, result, result.probability <= alpha))
    ok = [r for r, _, feasible in data if feasible]
    choice = max(ok, key=lambda r: (sum(r), r)) if ok else None
    fixed = max((r for r in ok if r[0] == r[-1]), default=None)
    return choice, fixed, data


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("n", type=int)
    p.add_argument("k", type=int)
    p.add_argument("ranks", help="comma-separated entries r(0),...,r(k-1)")
    p.add_argument("--h", type=int, default=1)
    p.add_argument("--d", type=int)
    p.add_argument("--observed", type=int)
    p.add_argument("--zero", action="store_true")
    p.add_argument("--mean", action="store_true")
    args = vars(p.parse_args())
    args["ranks"] = [int(x) for x in args["ranks"].split(",")]
    c = sharp(**args)
    print(json.dumps(dict(**asdict(c), fraction=str(c.probability)), indent=2))
