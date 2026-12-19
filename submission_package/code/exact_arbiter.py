"""Exact algebraic adjudication of strict breach events from rational paired moments.

Evaluates breach decisions for rank-capped minimax-regret calibration and comparator
rules using exact rational and quadratic-radical arithmetic (a + b * sqrt(D)),
avoiding floating-point rounding artifacts in cap comparisons and tie resolution.

Only Python standard library modules are required.
"""

from collections import defaultdict
from fractions import Fraction
from functools import cache, cmp_to_key
from itertools import combinations
from math import comb, hypot, lcm, sqrt
from pathlib import Path
import csv
import json
import sys


RULE_NAMES = (
    "off",
    "half",
    "full",
    "mean",
    "mm",
    "cap",
    "cap_mean",
    "rank1",
    "1112",
)


def _sign(x: int) -> int:
    return (x > 0) - (x < 0)


def rad_sign(a: int, b: int, disc: int) -> int:
    """Return the exact sign in {-1, 0, +1} of a + b * sqrt(disc) for integer a, b, disc >= 0."""
    if b == 0 or disc == 0:
        return _sign(a)
    if a == 0 or _sign(a) == _sign(b):
        return _sign(b)
    return _sign(a) * _sign(a * a - b * b * disc)


class ExactPanelOracle:
    """Exact decision oracle for a fixed finite panel with rational second moments."""

    def __init__(self, B_vals, A_vals, Q_vals, c):
        if not __debug__:
            raise RuntimeError("Run without -O so verification assertions remain active.")
        B = [Fraction(v) for v in B_vals]
        A = [Fraction(v) for v in A_vals]
        Q = [Fraction(v) for v in Q_vals]
        c_frac = Fraction(c)
        assert len(B) == len(A) == len(Q) > 1 and c_frac >= 0
        assert all(b >= 0 and q > 0 and a * a <= b * q for b, a, q in zip(B, A, Q))

        scale = lcm(*(v.denominator for v in B + A + Q)) * c_frac.denominator
        U = [int(scale * c_frac * b) for b in B]
        A_int = [int(scale * a) for a in A]
        Q_int = [int(scale * q) for q in Q]
        self.U = U
        self.A = A_int
        self.Q = Q_int
        self.n = len(A_int)

        peak = [
            Fraction(0) if a <= 0 else Fraction(2 * a - q) if a >= q else Fraction(a * a, q)
            for a, q in zip(A_int, Q_int)
        ]

        # Precompute exact comparisons at each omitted unit's cap s_i < 1.
        self.tab = []
        for i in range(self.n):
            if Q_int[i] - 2 * A_int[i] <= U[i]:
                continue  # Cap saturates at s_i = 1; strict breach impossible on [0, 1].
            disc = A_int[i] ** 2 + U[i] * Q_int[i]

            def eval_linear(z_rat: Fraction, t_int: int, _qi=Q_int[i], _ai=A_int[i], _d=disc) -> int:
                # Exact sign of z_rat + t_int * s_i where s_i = (A_i + sqrt(disc)) / Q_i.
                num = z_rat * _qi + t_int * _ai
                return rad_sign(num.numerator, t_int * num.denominator, _d)

            cap_is_zero = (A_int[i] <= 0) and (U[i] == 0)
            active_forms = []
            cap_le = []
            neg_slope = []
            for j in range(self.n):
                # Since Q_i * s_i^2 = 2 * A_i * s_i + U_i, Q_i * R_j(s_i) = z_j + t_j * s_i.
                z_j = peak[j] * Q_int[i] + Q_int[j] * U[i]
                t_j = 2 * (Q_int[j] * A_int[i] - A_int[j] * Q_int[i])
                active_forms.append((z_j, t_j))
                if cap_is_zero:
                    cap_le.append((A_int[j] <= 0) and (U[j] == 0))
                else:
                    cap_le.append(eval_linear(Q_int[j] * U[i] - Q_int[i] * U[j], t_j) >= 0)
                neg_slope.append(eval_linear(Fraction(-A_int[j]), Q_int[j]) < 0)

            def _cmp_regret(j: int, v: int, _af=active_forms, _el=eval_linear, _ns=neg_slope) -> int:
                z1, t1 = _af[j]
                z2, t2 = _af[v]
                diff = _el(z1 - z2, t1 - t2)
                # Break ties in regret by preferring nonnegative slope so max-rank checks all active terms.
                return diff if diff != 0 else (_ns[v] - _ns[j])

            order = sorted(range(self.n), key=cmp_to_key(_cmp_regret))
            ranks = [order.index(j) for j in range(self.n)]
            half_exceeds = eval_linear(Fraction(1), -2) > 0
            self.tab.append((i, disc, cap_le, neg_slope, ranks, half_exceeds))

    def classify(self, sample: tuple[int, ...], rank_table=None):
        """Return breach counts across all nine benchmark rules and rank-one breach bitmask."""
        A, Q = self.A, self.Q
        sum_A = sum(A[j] for j in sample)
        sum_Q = sum(Q[j] for j in sample)
        adverse_cnt = sum(A[j] <= 0 for j in sample)
        counts = [0] * 9
        rank1_mask = 0
        for i, disc, cap_le, neg_slope, ranks, half_exceeds in self.tab:
            if i in sample:
                continue
            pooled_exceeds = rad_sign(sum_A * Q[i] - sum_Q * A[i], -sum_Q, disc) > 0
            mm_exceeds = neg_slope[max(sample, key=ranks.__getitem__)]
            caps_le = sum(cap_le[j] for j in sample)
            counts[1] += half_exceeds
            counts[2] += 1
            counts[3] += pooled_exceeds
            counts[4] += mm_exceeds
            counts[5] += (caps_le == 0)
            counts[6] += pooled_exceeds and (caps_le == 0)
            counts[7] += mm_exceeds and (caps_le == 0)
            if rank_table is None:
                r_adapt = 1 + int(adverse_cnt == len(sample) - 1) if adverse_cnt < len(sample) else 0
            else:
                r_adapt = rank_table[adverse_cnt]
            counts[8] += mm_exceeds and (caps_le < r_adapt)
            if mm_exceeds and (caps_le == 0):
                rank1_mask |= 1 << i
        return tuple(counts), rank1_mask


def verify_floating_point_counterexample() -> dict:
    """Verify the Appendix B binary64 rounding counterexample and exact boundary cases."""
    c = Fraction(1, 100)
    oracle = ExactPanelOracle([Fraction(1, 4), 25], [Fraction(1, 2), -Fraction(1, 2**56)], [1, 1], c)
    exact_breaches = oracle.classify((0,))[0][7]
    assert exact_breaches == 1

    # Binary64 cap evaluation rounds to 0.5 exactly despite strict positive excess.
    a_float = -(2.0**-56)
    s_float = float(c) * 25.0 / (hypot(a_float, sqrt(float(c) * 25.0)) - a_float)
    assert s_float == 0.5
    true_excess = Fraction(1, 4) - Fraction(-1, 2**56) - 25 * c
    assert true_excess == Fraction(1, 2**56) > 0

    # Exact ties and zero-safe boundaries must never register as strict breaches.
    for a_val in (0, Fraction(1, 2**56)):
        assert ExactPanelOracle([Fraction(1, 4), 25], [Fraction(1, 2), a_val], [1, 1], c).classify((0,))[0][7] == 0
    assert ExactPanelOracle([0, 0], [0, 0], [1, 1], 0).classify((0,))[0][7] == 0
    assert ExactPanelOracle([1, 0], [1, 0], [1, 1], 0).classify((0,))[0][7] == 1
    return {
        "binary64_cap": s_float,
        "exact_excess": str(true_excess),
        "exact_breach_count": exact_breaches,
    }


def verify_archived_panels(data_dir: Path) -> dict:
    """Independently verify all discrete counts across sensor panels and dual-gas BOF replay."""
    def load_csv(name: str):
        with (data_dir / name).open(encoding="utf8", newline="") as f:
            return list(csv.DictReader(f))

    panels = defaultdict(list)
    for fname in (
        "air_moments.csv",
        "mox_moments.csv",
        "london_moments.csv",
        "london_converted.csv",
        "rouen_moments.csv",
        "bof_paired_moments.csv",
    ):
        for row in load_csv(fname):
            panels[row["panel"]].append(row)

    @cache
    def get_oracle(panel_name: str, c_str: str) -> ExactPanelOracle:
        rows = panels[panel_name]
        return ExactPanelOracle(
            [r["B"] for r in rows],
            [r["A"] for r in rows],
            [r["Q"] for r in rows],
            c_str,
        )

    @cache
    def evaluate_design(panel_name: str, c_str: str, k: int, kind: str):
        n = len(panels[panel_name])
        mid = (n + 1) // 2
        if kind == "prefix":
            subsets = [tuple(range(k))]
        else:
            subsets = combinations(range(n), k)
        oracle = get_oracle(panel_name, c_str)
        return [
            oracle.classify(C)
            for C in subsets
            if kind != "quota" or sum(i < mid for i in C) == 2
        ]

    perf_rows = load_csv("quota_performance.csv")
    for row in perf_rows:
        idx = RULE_NAMES.index(row["rule"])
        vals = [
            cnts[idx]
            for cnts, _ in evaluate_design(
                row["panel"], row["c"], int(row.get("k", 4)), row["design"].replace("uniform", "pooled")
            )
        ]
        got = (len(vals), sum(vals), sum(v > 0 for v in vals), sum(v >= int(row["h"]) for v in vals))
        exp = tuple(int(row[col]) for col in ("draws", "breaches", "any", "tail"))
        assert got == exp, (row, got, exp)

    bound_rows = load_csv("quota_bounds.csv")
    for row in bound_rows:
        idx = 8 if row["ranking"] == "1112" else 7
        vals = [cnts[idx] for cnts, _ in evaluate_design(row["panel"], row["c"], 4, row["design"])]
        got = sum(vals) if row["endpoint"] == "mean" else sum(v >= int(row["h"]) for v in vals)
        assert got == int(row["observed"]), (row, got)

    ord_rows = load_csv("ordered_sensitivity.csv")
    ord_checked = 0
    for row in ord_rows:
        if row["panel"] not in panels:
            continue
        got = evaluate_design(row["panel"], "0.01", int(row["k"]), "prefix")[0][0][7]
        assert got == int(row["breaches"]), (row, got)
        ord_checked += 1

    # Exact adaptive-branch activation counts (enabled, action-changed, more-breaches).
    panel_order = [
        "air_quality_CO",
        "mox_chamber_CO",
        "rouen_ase4_SUD3_to_QDP_NO2",
        "rouen_ase12_QDP_to_SUD3_NO2",
        "london_3to5_NO2",
        "london_5to3_NO2",
        "london_3to5_NO2_converted",
        "london_5to3_NO2_converted",
    ]
    opportunities = {}
    for pname in panel_order:
        oracle = get_oracle(pname, "0.01")
        n = oracle.n
        d = sum(a <= 0 for a in oracle.A)
        changed = more = extra = 0
        for C in combinations(range(n), 4):
            if sum(oracle.A[i] <= 0 for i in C) != 3:
                continue
            action_inc = any(
                i in C and sum(cap_le[j] for j in C) == 1 and neg_slope[max(C, key=ranks.__getitem__)]
                for i, _, cap_le, neg_slope, ranks, _ in oracle.tab
            )
            cnts, _ = oracle.classify(C)
            assert cnts[8] >= cnts[7] and (action_inc or cnts[8] == cnts[7])
            changed += int(action_inc)
            more += int(cnts[8] > cnts[7])
            extra += cnts[8] - cnts[7]
        opportunities[pname] = {
            "n": n,
            "d": d,
            "draws": comb(n, 4),
            "enabled": comb(d, 3) * (n - d),
            "changed": changed,
            "more_breaches": more,
            "extra_breaches": extra,
        }

    # Exact dual-gas BOF paired-moment replay checks.
    bof_results = {}
    for code, expected in (("BC", [(10, 10), (8, 8), (5, 5), (1, 1)]), ("CB", [(4, 4), (1, 2)])):
        p_co, p_co2 = f"{code}_CO", f"{code}_CO2"
        assert [r["unit"] for r in panels[p_co]] == [r["unit"] for r in panels[p_co2]]
        paired = list(zip(evaluate_design(p_co, "0.01", 2, "pooled"), evaluate_design(p_co2, "0.01", 2, "pooled")))
        got = [
            (
                sum(max(v[7], w[7]) >= h for (v, _), (w, _) in paired),
                sum((m1 | m2).bit_count() >= h for (_, m1), (_, m2) in paired),
            )
            for h in range(1, len(expected) + 1)
        ]
        assert got == expected, (code, got, expected)
        bof_results[code] = got

    return {
        "floating_point_counterexample": verify_floating_point_counterexample(),
        "quota_performance_rows_verified": len(perf_rows),
        "quota_bounds_rows_verified": len(bound_rows),
        "chronological_splits_verified": ord_checked,
        "opportunities": opportunities,
        "bof_dual_gas": bof_results,
    }


if __name__ == "__main__":
    base = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parent / "data"
    summary = verify_archived_panels(base)
    print(json.dumps(summary, indent=2))
