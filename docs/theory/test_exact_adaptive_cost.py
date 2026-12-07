"""Independent integer-grid minimax falsification, no external dependencies."""
from functools import lru_cache
from random import Random
from itertools import product


def solve(lo, widths, groups, a, b, gamma):
    n = len(widths)
    W = sum(widths)
    full = (1 << n) - 1
    def cost(mask):
        ids = [i for i in range(n) if mask >> i & 1]
        return sum(b[i] for i in ids) + sum(a[g] for g in {groups[i] for i in ids})
    cap = min(cost(m) for m in range(full + 1)
              if W - sum(widths[i] for i in range(n) if m >> i & 1) < gamma)
    @lru_cache(None)
    def minimax(mask, lower):
        remain = W - sum(widths[i] for i in range(n) if mask >> i & 1)
        upper = lower + remain
        # Stop with + or -, or abstain when no separated completion exists.
        if lower > 0 or upper < 0 or (lower > -gamma and upper < gamma):
            return 0
        return min(cost(mask | (1 << i)) - cost(mask) +
                   max(minimax(mask | (1 << i), lower + x)
                       for x in range(widths[i] + 1))
                   for i in range(n) if not (mask >> i & 1))
    return cap, minimax(0, lo), minimax.cache_info().currsize


def main():
    rng = Random(20261208)
    states = cases = 0
    for _ in range(600):
        n = rng.randint(2, 7)
        w = [rng.randint(0, 5) for _ in range(n)]
        W = sum(w)
        if W < 2:
            continue
        gamma = rng.randint(1, W // 2)
        lo = rng.randint(gamma-W, -gamma)
        groups = [rng.randrange(3) for _ in range(n)]
        a = [rng.randrange(8) for _ in range(3)]
        b = [rng.randint(1, 5) for _ in range(n)]
        cap, opt, s = solve(lo,w,groups,a,b,gamma)
        assert cap == opt, (lo,w,groups,a,b,gamma,cap,opt)
        states += s
        cases += 1
    # Enumerate every feasible local adversary state on a small integer grid.
    checks = 0
    for W in range(1, 41):
        for gamma in range(1, W + 1):
            for L in range(gamma-W, 1):
                U = L + W
                for w in range(W-gamma+1):
                    x = max(0, gamma-U+w)
                    assert x <= min(w, -L)
                    assert L+x <= 0 and U-w+x >= gamma
                    checks += 1
    print(f'cases={cases}; exact Bellman states={states}; local adversary checks={checks}; discrepancies=0')


if __name__ == '__main__':
    main()
