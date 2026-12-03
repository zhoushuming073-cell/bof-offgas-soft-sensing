"""Experiment 2: First-Frame Spectrum Permutation & `pref` Decomposition Test.

Tests whether `prior_fpcr`'s performance originates from genuine startup first-frame spectral
information, low-dimensional 2-mode fPCA curve regularization (`mu`), or startup oxygen `q[0]`:
1. `pref` Component Decomposition (under both train-fold 90 s `d_g` and fixed `d = 30 s`):
   - `fpca_mean_only`: training mean curve `mu` on oxygen dose grid (zero `pref`).
   - `process_template`: training median curve `med` on oxygen dose grid (reference).
   - `prior_fpcr_full`: full 9-dim `pref` (`[x[0].mean(), 0, q[0], 0, sh[0], c[0].mean()]`).
   - `prior_fpcr_spec_only`: pure 6-dim first-frame spectral `pref` (no `q[0]`, no zero columns).
   - `prior_fpcr_q0_only`: `[q[0]]` only (zero spectral features).
   - `prior_fpcr_O0_only`: `[raw_O[0]]` only (diagnostic for raw initial counter offset).
2. Random Permutation Test (`N = 200`, `seed = 20261202`):
   - Generates 200 unique random derangements (`perm[i] != i`, without replacement) of `pref`
     across the 10 heats while holding oxygen curves, targets, and feedback schedules fixed.
   - Evaluates complete 10-heat Nested LOHO (Open-Loop & 5 s feedback) for both `full` and
     `spec_only`, computing empirical one-sided p-value `(1 + sum(perm_r2 >= real_r2)) / (N + 1)`.
"""
from __future__ import annotations

from pathlib import Path
import sys
import numpy as np
import pandas as pd
from sklearn.linear_model import Ridge
from threadpoolctl import threadpool_limits

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from experiments.falsification.common_h1 import (  # noqa: E402
    GAINS,
    G_GRID,
    HEATS,
    H1Evaluator,
    RESULTS_DIR,
    SEED,
    build_h1_data_map,
    feedback_h1,
    grid_h1,
    load_raw_and_cache_arrays,
    make_fixed_lead_fn,
    make_train_median_lead_fn,
    replay_feedback_h1,
    score_predictions,
)

DECOMP_STEPS = (0.0, 5.0, 15.0)
DECOMP_POS_STEPS = (5.0, 15.0)
N_PERMUTATIONS = 200


def _eval_single_prior_variant(
    raw_bundle: dict[str, dict],
    lead_fn,
    setting_name: str,
    variant_name: str,
    pref_mode: str,
    curve_key: str = "fpcr",
) -> list[dict]:
    """Evaluate a single curve/prior variant under complete 10-heat Nested LOHO."""
    data_map = build_h1_data_map(raw_bundle, pref_mode=pref_mode, include_physics=False)
    ev = H1Evaluator(data_map, lead_fn)
    rows = []
    for h in HEATS:
        tr = tuple(j for j in HEATS if j != h)
        for g in (0, 1):
            gas_name = ("CO2", "CO")[g]
            inner_scores = []
            for j in tr:
                sub = tuple(k for k in tr if k != j)
                d_j = ev.lead(sub, g)
                v_j = np.maximum(0.0, ev.prior(sub, j, d_j, g)[curve_key])[None, :]
                y_j = data_map[j]["y"][data_map[j]["idx"], g]
                inner_scores.append(
                    np.stack([grid_h1(v_j, y_j, d_j, s, data_map[j]["dt"]) for s in DECOMP_POS_STEPS])
                )
            scores = np.mean(inner_scores, axis=0)  # (len(DECOMP_POS_STEPS), 1, len(GAINS))

            d_outer = ev.lead(tr, h, g) if False else ev.lead(tr, g)
            v_outer = np.maximum(0.0, ev.prior(tr, h, d_outer, g)[curve_key])
            y = data_map[h]["y"][data_map[h]["idx"], g]
            dt = data_map[h]["dt"]

            for step in DECOMP_STEPS:
                if step == 0.0:
                    gain = 0.0
                    inn = float(scores[0, 0, 0])
                    vv = v_outer.copy()
                    n_fb = 0
                else:
                    si = DECOMP_POS_STEPS.index(step)
                    jj = int(np.argmax(scores[si, 0, :]))
                    gain = float(GAINS[jj])
                    inn = float(scores[si, 0, jj])
                    vv, n_fb = feedback_h1(v_outer, y, d_outer, step, gain, dt)
                    chk = replay_feedback_h1(v_outer, y, d_outer, step, gain, dt)
                    assert float(np.max(np.abs(chk - vv))) < 1e-10

                rows.append({
                    "setting": setting_name,
                    "heat": h,
                    "gas": gas_name,
                    "variant": variant_name,
                    "pref_mode": pref_mode,
                    "curve_key": curve_key,
                    "interval_s": float(step),
                    "gain": gain,
                    "lead_s": int(d_outer),
                    "inner_r2": inn,
                    "n": int(len(y)),
                    "n_with_feedback": int(n_fb),
                    **score_predictions(y, vv),
                })
    return rows


def generate_unique_derangements(n_items: int, count: int, seed: int) -> list[tuple[int, ...]]:
    """Sample `count` distinct random derangements (perm[i] != i for all i) with fixed seed."""
    rng = np.random.default_rng(seed)
    seen: set[tuple[int, ...]] = set()
    out: list[tuple[int, ...]] = []
    idx = np.arange(n_items)
    while len(out) < count:
        p = rng.permutation(n_items)
        if np.any(p == idx):
            continue
        tup = tuple(int(x) for x in p)
        if tup not in seen:
            seen.add(tup)
            out.append(tup)
    return out


class FastFPCAPermutationRunner:
    """Precomputes `pref`-invariant oxygen-dose templates & SVD modes so each Nested-LOHO
    permutation uses the exact `Ridge(alpha=10)` fit without redundant interpolation/SVD."""

    def __init__(self, data_map: dict[str, dict], lead_fn, g: int):
        self.D = data_map
        self.g = g
        ev = H1Evaluator(data_map, lead_fn)
        self.outer_specs = {}
        self.inner_specs = {}
        self.targets = {h: data_map[h]["y"][data_map[h]["idx"], g] for h in HEATS}
        self.dts = {h: data_map[h]["dt"] for h in HEATS}

        for h in HEATS:
            tr = tuple(j for j in HEATS if j != h)
            d_outer = ev.lead(tr, g)
            self.outer_specs[h] = self._build_svd_spec(ev, tr, h, d_outer)
            self.inner_specs[h] = {}
            for j in tr:
                sub = tuple(k for k in tr if k != j)
                d_j = ev.lead(sub, g)
                self.inner_specs[h][j] = self._build_svd_spec(ev, sub, j, d_j)

    def _build_svd_spec(self, ev: H1Evaluator, train: tuple[str, ...], target_heat: str, d: int) -> dict:
        u = ev.features(target_heat, d)[0]
        V = np.array([np.interp(G_GRID, *ev.template(j, d, self.g)) for j in train])
        mu = V.mean(0)
        _, _, vt = np.linalg.svd(V - mu, full_matrices=False)
        phi = vt[:2]
        scores_target = (V - mu) @ phi.T  # (len(train), 2)
        return {
            "train": train,
            "target_heat": target_heat,
            "d": int(d),
            "u": u,
            "mu": mu,
            "phi": phi,
            "scores_target": scores_target,
        }

    @staticmethod
    def _predict_fpcr(spec: dict, pref_dict: dict[str, np.ndarray]) -> np.ndarray:
        tr = spec["train"]
        h = spec["target_heat"]
        z_raw = np.stack([pref_dict[j] for j in tr])
        z_mean = z_raw.mean(0)
        sd = np.maximum(z_raw.std(0), 1e-5)
        z = (z_raw - z_mean) / sd
        pt = np.clip((pref_dict[h] - z_mean) / sd, -3.0, 3.0)
        pred_scores = Ridge(alpha=10).fit(z, spec["scores_target"]).predict(pt[None])[0]
        fp = spec["mu"] + pred_scores @ spec["phi"]
        return np.maximum(0.0, np.interp(spec["u"], G_GRID, fp))

    def eval_nested_loho(self, pref_dict: dict[str, np.ndarray]) -> dict[float, float]:
        """Return 10-heat Macro R^2 for Open-Loop (0.0 s) and 5.0 s feedback."""
        r2_by_step = {0.0: [], 5.0: []}
        for h in HEATS:
            tr = tuple(j for j in HEATS if j != h)
            inner_5s = []
            for j in tr:
                sp_j = self.inner_specs[h][j]
                v_j = self._predict_fpcr(sp_j, pref_dict)[None, :]
                inner_5s.append(grid_h1(v_j, self.targets[j], sp_j["d"], 5.0, self.dts[j])[0])
            mean_inner_5s = np.mean(inner_5s, axis=0)  # (len(GAINS),)
            best_gain_5s = float(GAINS[int(np.argmax(mean_inner_5s))])

            sp_h = self.outer_specs[h]
            v_h = self._predict_fpcr(sp_h, pref_dict)
            y_h = self.targets[h]
            r2_by_step[0.0].append(score_predictions(y_h, v_h)["r2"])

            vv_5s, _ = feedback_h1(v_h, y_h, sp_h["d"], 5.0, best_gain_5s, self.dts[h])
            r2_by_step[5.0].append(score_predictions(y_h, vv_5s)["r2"])

        return {0.0: float(np.mean(r2_by_step[0.0])), 5.0: float(np.mean(r2_by_step[5.0]))}


def run_exp2(raw_bundle: dict[str, dict] | None = None) -> dict:
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    with threadpool_limits(limits=1):
        if raw_bundle is None:
            raw_bundle = load_raw_and_cache_arrays(include_physics=False)

        # Verify q[0] values across all 10 heats for explicit audit transparency
        q0_vals = {h: float(raw_bundle[h]["q"][0]) for h in HEATS}
        print(f"[Exp 2] Audited q[0] across 10 heats: {q0_vals}", flush=True)

        settings = [
            ("A_dg_90s", make_train_median_lead_fn()),
            ("B_fixed_30s", make_fixed_lead_fn(30)),
        ]
        decomp_specs = [
            ("fpca_mean_only", "none", "mean"),
            ("process_template", "none", "median"),
            ("prior_fpcr_full", "full", "fpcr"),
            ("prior_fpcr_spec_only", "spec_only", "fpcr"),
            ("prior_fpcr_q0_only", "q0_only", "fpcr"),
            ("prior_fpcr_O0_only", "O0_only", "fpcr"),
        ]

        decomp_rows = []
        for s_name, l_fn in settings:
            for var_name, p_mode, c_key in decomp_specs:
                decomp_rows.extend(_eval_single_prior_variant(raw_bundle, l_fn, s_name, var_name, p_mode, c_key))

        df_decomp = pd.DataFrame(decomp_rows)
        decomp_summary = (
            df_decomp.groupby(["setting", "gas", "interval_s", "variant"], as_index=False)
            .agg(
                macro_r2=("r2", "mean"),
                macro_rmse=("rmse", "mean"),
                macro_mae=("mae", "mean"),
                median_r2=("r2", "median"),
                worst_r2=("r2", "min"),
                heats=("heat", "nunique"),
                total_points=("n", "sum"),
            )
        )
        assert (decomp_summary["heats"] == 10).all() and (decomp_summary["total_points"] == 12449).all()

        # Verify numerical equivalence between full and spec_only (since q[0] == 0 and cols 1,3 == 0)
        full_r2 = df_decomp[df_decomp.variant == "prior_fpcr_full"].sort_values(["setting", "heat", "gas", "interval_s"])["r2"].to_numpy()
        spec_r2 = df_decomp[df_decomp.variant == "prior_fpcr_spec_only"].sort_values(["setting", "heat", "gas", "interval_s"])["r2"].to_numpy()
        full_vs_spec_diff = float(np.max(np.abs(full_r2 - spec_r2)))
        print(f"[Exp 2] Max |R2(full) - R2(spec_only)| across all folds/settings = {full_vs_spec_diff:.3e}", flush=True)

        # Part 2: N = 200 Random Derangement Permutations (seed = 20261202)
        derangements = generate_unique_derangements(len(HEATS), N_PERMUTATIONS, seed=SEED)
        perm_run_rows = []
        perm_summary_rows = []

        for s_name, l_fn in settings:
            for pref_mode in ("full", "spec_only"):
                dmap = build_h1_data_map(raw_bundle, pref_mode=pref_mode, include_physics=False)
                base_prefs = {h: dmap[h]["pref"].copy() for h in HEATS}
                for g in (0, 1):
                    # Run both CO2 and CO under Setting A, and CO2 under Setting B (plus CO too—fast!)
                    gas_name = ("CO2", "CO")[g]
                    runner = FastFPCAPermutationRunner(dmap, l_fn, g)
                    real_res = runner.eval_nested_loho(base_prefs)

                    # Cross-check FastFPCAPermutationRunner against _eval_single_prior_variant
                    var_match = f"prior_fpcr_{pref_mode}"
                    for st in (0.0, 5.0):
                        ref_val = float(
                            decomp_summary[
                                (decomp_summary.setting == s_name)
                                & (decomp_summary.gas == gas_name)
                                & (decomp_summary.interval_s == st)
                                & (decomp_summary.variant == var_match)
                            ]["macro_r2"].iloc[0]
                        )
                        assert abs(real_res[st] - ref_val) < 1e-12, f"Fast runner mismatch: {real_res[st]} vs {ref_val}"

                    perm_vals = {0.0: [], 5.0: []}
                    for perm_idx, perm in enumerate(derangements, start=1):
                        perm_prefs = {HEATS[i]: base_prefs[HEATS[perm[i]]] for i in range(len(HEATS))}
                        res_p = runner.eval_nested_loho(perm_prefs)
                        for st in (0.0, 5.0):
                            perm_vals[st].append(res_p[st])
                            perm_run_rows.append({
                                "setting": s_name,
                                "gas": gas_name,
                                "pref_mode": pref_mode,
                                "interval_s": st,
                                "perm_id": perm_idx,
                                "macro_r2": res_p[st],
                                "real_macro_r2": real_res[st],
                            })

                    for st in (0.0, 5.0):
                        arr = np.asarray(perm_vals[st], dtype=float)
                        n_ge = int(np.sum(arr >= real_res[st] - 1e-15))
                        p_val = float((1 + n_ge) / (N_PERMUTATIONS + 1))
                        perm_summary_rows.append({
                            "setting": s_name,
                            "gas": gas_name,
                            "pref_mode": pref_mode,
                            "interval_s": st,
                            "n_permutations": N_PERMUTATIONS,
                            "seed": SEED,
                            "real_macro_r2": real_res[st],
                            "perm_mean_r2": float(arr.mean()),
                            "perm_std_r2": float(arr.std(ddof=1)),
                            "perm_median_r2": float(np.median(arr)),
                            "perm_q05_r2": float(np.percentile(arr, 5.0)),
                            "perm_q95_r2": float(np.percentile(arr, 95.0)),
                            "perm_max_r2": float(arr.max()),
                            "exceed_count": n_ge,
                            "empirical_p_one_sided": p_val,
                        })
                    print(
                        f"[Exp 2] Permutations done: {s_name} {gas_name} {pref_mode} | "
                        f"Open-Loop real={real_res[0.0]:.4f} vs null_mean={np.mean(perm_vals[0.0]):.4f} "
                        f"(p={(1 + np.sum(np.array(perm_vals[0.0]) >= real_res[0.0] - 1e-15)) / (N_PERMUTATIONS + 1):.4f}) | "
                        f"5s real={real_res[5.0]:.4f} vs null_mean={np.mean(perm_vals[5.0]):.4f} "
                        f"(p={(1 + np.sum(np.array(perm_vals[5.0]) >= real_res[5.0] - 1e-15)) / (N_PERMUTATIONS + 1):.4f})",
                        flush=True,
                    )

        df_perm_runs = pd.DataFrame(perm_run_rows)
        df_perm_summary = pd.DataFrame(perm_summary_rows)

        df_decomp.to_csv(RESULTS_DIR / "exp2_decomposition_folds.csv", index=False)
        decomp_summary.to_csv(RESULTS_DIR / "exp2_decomposition_summary.csv", index=False)
        df_perm_runs.to_csv(RESULTS_DIR / "exp2_permutation_runs.csv", index=False)
        df_perm_summary.to_csv(RESULTS_DIR / "exp2_permutation_summary.csv", index=False)

        print("\n=== [Exp 2] CO2 Decomposition Summary ===", flush=True)
        print(
            decomp_summary[decomp_summary.gas == "CO2"][
                ["setting", "interval_s", "variant", "macro_r2", "macro_rmse", "macro_mae"]
            ].to_string(index=False),
            flush=True,
        )

        return {
            "decomposition_folds": df_decomp,
            "decomposition_summary": decomp_summary,
            "permutation_runs": df_perm_runs,
            "permutation_summary": df_perm_summary,
            "q0_values": q0_vals,
            "full_vs_spec_max_diff": full_vs_spec_diff,
        }


if __name__ == "__main__":
    run_exp2()
