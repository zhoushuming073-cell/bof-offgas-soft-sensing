"""Shared Zero-Leakage H1 Protocol Engine & Metallurgical Narrow-Line Feature Extractor.

Strictly enforces the non-anticipative H1 evaluation firewall:
- H1 clock: dt = 1.0 s for 6C02057, dt = 0.5 s for the other 9 heats.
- Detector target support: t_det >= 60.0 s (N = 12,449 scored observations per gas across 10 heats).
- Non-anticipativity: t_feat <= t_pub = t_det - d, and sparse analyzer feedback t_fb <= t_pub.
- Strict train-only / inner-LOHO fitting of leads, standardization, fPCA bases, Ridge weights,
  residual shrinkage strengths, model variants, and feedback gains.
- Deterministic random seed = 20261202.
"""
from __future__ import annotations

from pathlib import Path
from typing import Callable, Iterable
import hashlib
import numpy as np
import pandas as pd
from scipy.ndimage import uniform_filter1d
from sklearn.linear_model import Ridge

SEED = 20261202
START_S = 60.0
GAINS = np.arange(0.0, 1.50001, 0.1)
G_GRID = np.linspace(0.0, 5000.0, 201)
DATA_SHA256 = "cb662ce5ea17c247d0733ec8a4245fec37abf82d823a0ddc08597b300d95a727"

HEATS = (
    "6B03205", "6B03206", "6B03270", "6B03271", "6C02057",
    "6C02058", "6C02059", "6C02060", "6C02107", "6C02108",
)
HEATS_6B = ("6B03205", "6B03206", "6B03270", "6B03271")
HEATS_6C = ("6C02057", "6C02058", "6C02059", "6C02060", "6C02107", "6C02108")
HEATS_6C_REG = ("6C02058", "6C02059", "6C02060", "6C02107", "6C02108")

ORIG_ALPHAS = (0.03, 0.3, 3.0)
ORIG_STRENGTHS = (0.25, 0.5, 1.0)
SYM_ALPHAS = (0.03, 0.3, 3.0, 30.0)
SYM_STRENGTHS = (0.1, 0.25, 0.5, 1.0)

REPO_ROOT = Path(__file__).resolve().parents[2]
REPLAY_DIR = REPO_ROOT / "data" / "replay_q3"
RESULTS_DIR = REPO_ROOT / "results" / "falsification"

# Metallurgical narrow emission windows: (name, line_lo, line_hi, left_sh_lo, left_sh_hi, right_sh_lo, right_sh_hi)
# Carefully chosen so K I doublet (763-773 nm) and O I triplet (775-780 nm) never contaminate each other's shoulders.
PHYSICS_WINDOWS = (
    ("Na_D_589", 586.0, 592.0, 578.0, 585.0, 593.0, 600.0),
    ("K_I_768", 763.0, 773.0, 754.0, 762.0, 782.0, 790.0),
    ("FeCa_430", 420.0, 440.0, 408.0, 419.0, 441.0, 452.0),
    ("FeMg_525", 515.0, 535.0, 503.0, 514.0, 536.0, 547.0),
    ("CaO_620", 615.0, 625.0, 606.0, 614.0, 626.0, 634.0),
    ("Red_656", 650.0, 662.0, 640.0, 649.0, 663.0, 672.0),
    ("O_I_777", 775.0, 780.0, 773.2, 774.8, 780.5, 786.5),
)
COLOR_BLUEGREEN = (550.0, 600.0)
COLOR_REDNIR = (800.0, 850.0)


def verify_required_files(require_raw: bool = True) -> dict[str, str]:
    """Verify all required H1 cache, lag-window, and full-resolution raw spectral files exist."""
    lag_csv = REPLAY_DIR / "q2_lag_windows_h1.csv"
    if not lag_csv.is_file():
        raise FileNotFoundError(f"Missing required lag window table: {lag_csv}")

    for h in HEATS:
        cpath = (REPLAY_DIR / "cache_h1" if h == "6C02057" else REPLAY_DIR / "cache") / f"{h}.npz"
        if not cpath.is_file():
            raise FileNotFoundError(f"Missing required H1 cache file for {h}: {cpath}")
        if require_raw:
            rpath = REPLAY_DIR / "raw" / f"{h}.npz"
            if not rpath.is_file():
                raise FileNotFoundError(f"Missing required full-resolution raw spectral file for {h}: {rpath}")
            with np.load(rpath) as r:
                for key in ("x", "wl", "O", "gas"):
                    if key not in r:
                        raise KeyError(f"Raw spectral file {rpath} missing required key '{key}'")
                if r["x"].shape[1] != 2047 or len(r["wl"]) != 2047:
                    raise ValueError(f"Expected 2047 wavelength channels in {rpath}, got {r['x'].shape}")

    archive_path = REPO_ROOT / "data" / "raw" / "Data.zip"
    sha_ok = False
    if archive_path.is_file():
        with archive_path.open("rb") as f:
            sha_ok = hashlib.file_digest(f, "sha256").hexdigest() == DATA_SHA256

    return {
        "repo_root": str(REPO_ROOT),
        "replay_dir": str(REPLAY_DIR),
        "raw_dir": str(REPLAY_DIR / "raw"),
        "cache_dir": str(REPLAY_DIR / "cache"),
        "cache_h1_dir": str(REPLAY_DIR / "cache_h1"),
        "lag_windows_h1": str(lag_csv),
        "archive_sha256_verified": str(sha_ok),
    }


def trailing(x: np.ndarray, n: int) -> np.ndarray:
    """Strictly one-sided backward trailing mean of window length up to n samples."""
    x = np.asarray(x, dtype=float)
    s = np.concatenate([np.zeros_like(x[:1]), np.cumsum(x, axis=0)])
    j = np.arange(1, len(x) + 1)
    k = np.maximum(0, j - n)
    return (s[j] - s[k]) / (j - k).reshape((-1,) + (1,) * (x.ndim - 1))


def lag_arr(x: np.ndarray, n: int) -> np.ndarray:
    """Strictly backward lag clamped at frame 0."""
    x = np.asarray(x)
    return x[np.maximum(0, np.arange(len(x)) - n)]


def shift_left(x: np.ndarray, k: int) -> np.ndarray:
    return x[np.maximum(0, np.arange(len(x)) - k)]


def causal_q1_repair(x: np.ndarray) -> tuple[np.ndarray, int]:
    """Exact one-sided causal Q1 transient spike repair from prepare.py (preserves saturation >= 65535)."""
    z = np.log1p(x.astype(float))
    ps, ds = [], []
    for k in (1, 3, 5):
        prev = shift_left(z, k)
        r = z - prev
        sm = uniform_filter1d(r, 9, axis=1, mode="nearest")
        base = (np.roll(sm, 5, axis=1) + np.roll(sm, -5, axis=1)) / 2.0
        ps.append(prev + base)
        ds.append(r - base)
    p = np.stack(ps)
    e = np.stack(ds)
    gap = np.ptp(p, axis=0)
    local = uniform_filter1d(np.abs(e[0]), 41, axis=1, mode="nearest")
    lim = np.maximum(0.12, 6.0 * 1.4826 * local)
    mask = (np.all(e > 0, axis=0) | np.all(e < 0, axis=0)) & (np.min(np.abs(e), axis=0) > np.maximum(lim, 2.0 * gap))
    mask[:5] = False
    mask[:, :40] = False
    mask[:, -40:] = False
    mask &= x < 65535
    for i in np.flatnonzero(mask.any(1)):
        ids = np.flatnonzero(mask[i])
        runs = np.split(ids, np.where(np.diff(ids) > 1)[0] + 1)
        for run in runs:
            if len(run) > 25:
                mask[i, run] = False
    v = x.astype(float).copy()
    v[mask] = np.expm1(np.mean(p, axis=0)[mask])
    assert np.array_equal(v[x >= 65535], x[x >= 65535])
    assert (v >= 0).all()
    return v, int(mask.sum())


def _window_slice_interp(v: np.ndarray, wl: np.ndarray, lo: float, hi: float) -> tuple[np.ndarray, np.ndarray]:
    """Exact piecewise-linear wavelength slice [lo, hi] matching prepare.py."""
    assert wl[0] < lo < hi < wl[-1], f"Window [{lo}, {hi}] outside spectrometer range [{wl[0]}, {wl[-1]}]"
    ind = np.flatnonzero((wl > lo) & (wl < hi))
    a = int(np.searchsorted(wl, lo))
    b = int(np.searchsorted(wl, hi))
    lv = v[:, a - 1] + (v[:, a] - v[:, a - 1]) * (lo - wl[a - 1]) / (wl[a] - wl[a - 1])
    rv = v[:, b - 1] + (v[:, b] - v[:, b - 1]) * (hi - wl[b - 1]) / (wl[b] - wl[b - 1])
    vx = np.column_stack([lv, v[:, ind], rv])
    wx = np.r_[lo, wl[ind], hi]
    return vx, wx


def _band_log_integral(v: np.ndarray, wl: np.ndarray, lo: float, hi: float) -> np.ndarray:
    vx, wx = _window_slice_interp(v, wl, lo, hi)
    return np.log1p(np.trapezoid(vx, wx, axis=1) / (hi - lo))


def extract_physics_spectral(x: np.ndarray, wl: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Extract causal metallurgical narrow-line intensities, shoulder contrasts, color ratio, and saturation.

    Returns:
      z_phys: shape (T, 8) -> 7 narrow-window log-integrals + 1 two-color log-ratio (550-600 vs 800-850 nm).
      c_phys: shape (T, 8) -> 7 narrow-peak-to-shoulder log-contrasts + 1 full-spectrum 65535 saturation fraction.
    Strictly frame-by-frame after backward 5-frame spike screen -> zero future dependence.
    """
    v, _ = causal_q1_repair(x)
    line_integrals = []
    peak_shoulder_contrasts = []
    for _, lo, hi, l_lo, l_hi, r_lo, r_hi in PHYSICS_WINDOWS:
        vx_line, wx_line = _window_slice_interp(v, wl, lo, hi)
        vx_left, _ = _window_slice_interp(v, wl, l_lo, l_hi)
        vx_right, _ = _window_slice_interp(v, wl, r_lo, r_hi)

        z_line = np.log1p(np.trapezoid(vx_line, wx_line, axis=1) / (hi - lo))
        line_integrals.append(z_line)

        # Narrow peak (95th percentile within emission window) minus mean log-median of left/right shoulders
        peak_log = np.log1p(np.quantile(vx_line, 0.95, axis=1))
        sh_log = 0.5 * (np.log1p(np.median(vx_left, axis=1)) + np.log1p(np.median(vx_right, axis=1)))
        peak_shoulder_contrasts.append(peak_log - sh_log)

    z_bg = _band_log_integral(v, wl, *COLOR_BLUEGREEN)
    z_rnir = _band_log_integral(v, wl, *COLOR_REDNIR)
    color_log_ratio = z_bg - z_rnir  # Wien two-color flame temperature proxy

    sat_frac = (x >= 65535).mean(axis=1).astype(float)

    z_phys = np.column_stack(line_integrals + [color_log_ratio])  # (T, 8)
    c_phys = np.column_stack(peak_shoulder_contrasts + [sat_frac])  # (T, 8)
    return z_phys, c_phys


def build_s_physics(z_phys: np.ndarray, c_phys: np.ndarray, dt: float) -> np.ndarray:
    """Construct 64-dim causal rolling/difference matrix S_phys matching original S structure exactly."""
    n = lambda sec: max(1, int(round(sec / dt)))
    x = trailing(z_phys, n(15))
    # Relative line profile across the 7 emission windows + centered color ratio trajectory
    sh_lines = x[:, :7] - x[:, :7].mean(axis=1, keepdims=True)
    sh_color = x[:, 7:8] - x[0:1, 7:8]
    sh = np.column_stack([sh_lines, sh_color])
    S_phys = np.c_[
        x,
        sh,
        sh - sh[0],
        trailing(c_phys, n(15)),
        x - lag_arr(x, n(10)),
        x - trailing(z_phys, n(60)),
        trailing(z_phys, n(60)),
        trailing(z_phys, n(3)) - x,
    ]
    return S_phys


def build_pref_vector(
    x0: np.ndarray,
    sh0: np.ndarray,
    c0: np.ndarray,
    q0: float,
    O0_raw: float,
    pref_mode: str = "full",
) -> np.ndarray:
    """Build startup frame-0 descriptor under different decomposition modes."""
    if pref_mode == "full":
        return np.r_[x0.mean(), 0.0, q0, 0.0, sh0.reshape(4, 2).mean(1), c0.mean()]
    if pref_mode == "spec_only":
        return np.r_[x0.mean(), sh0.reshape(4, 2).mean(1), c0.mean()]
    if pref_mode == "q0_only":
        return np.array([float(q0)], dtype=float)
    if pref_mode == "O0_only":
        return np.array([float(O0_raw)], dtype=float)
    if pref_mode == "none":
        return np.zeros(1, dtype=float)
    raise ValueError(f"Unknown pref_mode: {pref_mode}")


def make_heat_record_h1(
    O_raw: np.ndarray,
    bands: np.ndarray,
    contrast: np.ndarray,
    gas: np.ndarray,
    q: np.ndarray,
    O_fit: np.ndarray,
    template_y: np.ndarray,
    dt: float,
    pref_mode: str = "full",
    z_phys: np.ndarray | None = None,
    c_phys: np.ndarray | None = None,
) -> dict:
    """Construct H1 causal feature dictionary for a single heat (exact match to run.py)."""
    t = np.arange(len(O_raw), dtype=float) * dt
    n = lambda sec: max(1, int(round(sec / dt)))
    O0_raw = float(O_raw[0])
    z8 = bands.reshape(-1, 8, 4).mean(2)
    c8 = contrast.reshape(-1, 8, 4).mean(2)
    x = trailing(z8, n(15))
    sh = x - x.mean(1)[:, None]
    O = np.maximum.accumulate(np.maximum(O_fit - O_fit[0], 0.0))
    q60 = (O - lag_arr(O, n(60))) / np.maximum(t - lag_arr(t, n(60)), dt)
    S = np.c_[
        x, sh, sh - sh[0], trailing(c8, n(15)),
        x - lag_arr(x, n(10)), x - trailing(z8, n(60)),
        trailing(z8, n(60)), trailing(z8, n(3)) - x,
    ]
    S32 = np.c_[
        trailing(bands, n(15)), trailing(contrast, n(15)),
        trailing(bands, n(15)) - lag_arr(trailing(bands, n(15)), n(10)), S,
    ]
    pref = build_pref_vector(x[0], sh[0], contrast[0], float(q[0]), O0_raw, pref_mode=pref_mode)
    idx = np.arange(int(round(START_S / dt)), len(t))
    rec = dict(
        dt=dt, t=t, O=O, O0_raw=O0_raw, q=q, q60=q60,
        S=S, S32=S32, pref=pref, pref_mode=pref_mode,
        y=gas, template_y=template_y, idx=idx,
    )
    if z_phys is not None and c_phys is not None:
        rec["S_phys"] = build_s_physics(z_phys, c_phys, dt)
    return rec


def load_raw_and_cache_arrays(include_physics: bool = False) -> dict[str, dict]:
    """Load raw H1 cached arrays (and optionally precompute causal narrow-line z_phys/c_phys)."""
    verify_required_files(require_raw=include_physics)
    bundle = {}
    for h in HEATS:
        dt = 1.0 if h == "6C02057" else 0.5
        cpath = (REPLAY_DIR / "cache_h1" if dt == 1.0 else REPLAY_DIR / "cache") / f"{h}.npz"
        with np.load(cpath) as b:
            item = {
                "dt": dt,
                "O": b["O"].copy(),
                "bands": b["bands"].copy(),
                "contrast": b["contrast"].copy(),
                "gas": b["gas"].copy(),
                "q": b["q"].copy(),
                "O_fit": b["O_fit"].copy(),
                "gas_k2": b["gas_k2"].copy(),
            }
        if include_physics:
            rpath = REPLAY_DIR / "raw" / f"{h}.npz"
            with np.load(rpath) as r:
                assert np.array_equal(r["O"], item["O"])
                assert np.array_equal(r["gas"], item["gas"])
                item["raw_x"] = r["x"].copy()
                item["wl"] = r["wl"].copy()
                z_phys, c_phys = extract_physics_spectral(item["raw_x"], item["wl"])
                item["z_phys"] = z_phys
                item["c_phys"] = c_phys
        bundle[h] = item
    return bundle


def build_h1_data_map(
    raw_bundle: dict[str, dict],
    pref_mode: str = "full",
    include_physics: bool = False,
    pref_override: dict[str, np.ndarray] | None = None,
) -> dict[str, dict]:
    """Construct complete 10-heat H1 data map from loaded arrays."""
    data_map = {}
    for h, b in raw_bundle.items():
        rec = make_heat_record_h1(
            O_raw=b["O"],
            bands=b["bands"],
            contrast=b["contrast"],
            gas=b["gas"],
            q=b["q"],
            O_fit=b["O_fit"],
            template_y=b["gas_k2"],
            dt=b["dt"],
            pref_mode=pref_mode,
            z_phys=b.get("z_phys") if include_physics else None,
            c_phys=b.get("c_phys") if include_physics else None,
        )
        if pref_override is not None and h in pref_override:
            rec["pref"] = np.asarray(pref_override[h], dtype=float).copy()
        data_map[h] = rec
    return data_map


def make_train_median_lead_fn(lag_csv: Path | None = None, window_s: int = 90) -> Callable[[ tuple[str, ...], int], int]:
    """Return train-only 90 s median lag estimator matching run.py line 42."""
    path = lag_csv or (REPLAY_DIR / "q2_lag_windows_h1.csv")
    df = pd.read_csv(path)
    df = df[df.window_s == window_s].copy()

    def lead_fn(train: tuple[str, ...], g: int) -> int:
        gas_name = ("CO2", "CO")[g]
        z = df[(df.heat.isin(train)) & (df.gas == gas_name)]
        assert set(z.heat) == set(train), f"Missing lag windows for heats: {set(train) - set(z.heat)}"
        return int(np.floor(z.lag_s.median() + 0.5))

    return lead_fn


def make_fixed_lead_fn(fixed_d: int) -> Callable[[tuple[str, ...], int], int]:
    def lead_fn(train: tuple[str, ...], g: int) -> int:
        return int(fixed_d)
    return lead_fn


def score_predictions(y: np.ndarray, v: np.ndarray) -> dict[str, float]:
    e = y - v
    denom = float(np.sum((y - y.mean()) ** 2))
    return {
        "r2": float(1.0 - np.sum(e ** 2) / denom),
        "rmse": float(np.sqrt(np.mean(e ** 2))),
        "mae": float(np.mean(np.abs(e))),
    }


def feedback_h1(v: np.ndarray, y: np.ndarray, d: int, step: float, gain: float, dt: float) -> tuple[np.ndarray, int]:
    """Apply scheduled sparse analyzer feedback strictly obeying t_fb <= t_pub = t_det - d."""
    if step <= 0.0:
        return np.maximum(0.0, v.copy()), 0
    nstep = int(round(step / dt))
    delay = int(round(d / dt))
    k = np.arange(len(v))
    pub = k - delay
    last = (pub // nstep) * nstep
    ok = last >= 0
    if np.any(ok):
        assert np.all(last[ok] <= pub[ok]), "Feedback clock firewall violation!"
    r = np.zeros(len(v), dtype=float)
    r[ok] = y[last[ok]] - v[last[ok]]
    return np.maximum(0.0, v + gain * r), int(ok.sum())


def replay_feedback_h1(v: np.ndarray, y: np.ndarray, d: int, step: float, gain: float, dt: float) -> np.ndarray:
    """Independent sequential state-machine replay of analyzer feedback to verify zero leakage."""
    nstep = int(round(step / dt))
    delay = int(round(d / dt))
    out = np.empty(len(y), dtype=float)
    last = -1
    next_sample = 0
    err = 0.0
    for k in range(len(y)):
        now = k - delay
        while next_sample <= now:
            assert next_sample < k or d == 0
            err = y[next_sample] - v[next_sample]
            last = next_sample
            next_sample += nstep
        assert last <= now or last == -1
        out[k] = max(0.0, v[k] + gain * err)
    return out


def grid_h1(v: np.ndarray, y: np.ndarray, d: int, step: float, dt: float) -> np.ndarray:
    """Cache-friendly vectorized inner-LOHO R^2 across models x GAINS for a positive feedback step."""
    nstep = int(round(step / dt))
    delay = int(round(d / dt))
    k = np.arange(len(y))
    pub = k - delay
    last = (pub // nstep) * nstep
    ok = last >= 0
    if np.any(ok):
        assert np.all(last[ok] <= pub[ok])
    r = np.zeros_like(v)
    r[:, ok] = y[last[ok]][None, :] - v[:, last[ok]]
    denom = float(((y - y.mean()) ** 2).sum())
    out = np.empty((len(v), len(GAINS)), dtype=float)
    for gi, gain in enumerate(GAINS):
        e = np.maximum(0.0, v + gain * r) - y
        out[:, gi] = 1.0 - np.einsum("ij,ij->i", e, e) / denom
    return out


def model_family(name: str) -> str:
    if name in ("fpca_mean_only",) or name.startswith("prior"):
        return "prior"
    if name.startswith("process"):
        return "process"
    if name.startswith("spectral_physics"):
        return "spectral_physics"
    if name.startswith("spectral"):
        return "spectral"
    if name.startswith("fusion_physics"):
        return "fusion_physics"
    if name.startswith("fusion"):
        return "fusion"
    raise ValueError(f"Unknown model family for candidate: {name}")


def is_in_orig_pool(name: str, g: int) -> bool:
    """Exact membership predicate for original asymmetric model_core.py candidate pool."""
    if "_ridge30.0" in name or name.endswith("_s0.1"):
        return False
    if name.startswith("fusion"):
        if g == 0 and "_fpcr_" in name:
            return False
        if g == 1 and "_sim_" in name:
            return False
    return True


def is_in_sym_origgrid_pool(name: str) -> bool:
    """Exact membership predicate for symmetric base on original alpha/strength grid."""
    return ("_ridge30.0" not in name) and (not name.endswith("_s0.1"))


class H1Evaluator:
    """Isolated, zero-global-state H1 forecasting engine with instance-scoped caches."""

    def __init__(self, data_map: dict[str, dict], lead_fn: Callable[[tuple[str, ...], int], int]):
        self.D = data_map
        self.lead_fn = lead_fn
        self._feat_cache: dict = {}
        self._tmpl_cache: dict = {}
        self._prior_fit_cache: dict = {}
        self._prior_cache: dict = {}
        self._tp_fit_cache: dict = {}
        self._tp_cache: dict = {}

    def lead(self, train: Iterable[str], g: int) -> int:
        tr = tuple(train)
        return int(self.lead_fn(tr, g))

    def features(self, h: str, d: int):
        key = (h, int(d))
        if key not in self._feat_cache:
            a = self.D[h]
            delay = int(round(d / a["dt"]))
            i = a["idx"] - delay
            assert np.all(i >= 0), f"Negative feature index for heat={h}, d={d}"
            assert np.all(a["t"][i] <= a["idx"] * a["dt"] - d + 1e-12), f"Clock violation for heat={h}, d={d}"
            t = a["t"][i]
            O = a["O"][i]
            q = a["q"][i]
            u = np.maximum.accumulate(O + 1.25 * d * O / np.maximum(t, 1.0))
            p = u / 1000.0
            X = np.c_[
                p, p * p, p * p * p,
                np.maximum(p[:, None] - np.array([0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5]), 0.0) ** 2,
                q, a["q60"][i], O / np.maximum(t, 1.0), t / 100.0, q * p, a["q60"][i] * p,
            ]
            s_phys = a["S_phys"][i] if "S_phys" in a else None
            self._feat_cache[key] = (u, X, a["S"][i], a["S32"][i], s_phys)
        return self._feat_cache[key]

    def template(self, h: str, d: int, g: int):
        key = (h, int(d), int(g))
        if key not in self._tmpl_cache:
            u = self.features(h, d)[0]
            y = self.D[h]["template_y"][self.D[h]["idx"], g]
            keep = np.r_[True, np.diff(u) > 1e-7]
            self._tmpl_cache[key] = (u[keep], y[keep])
        return self._tmpl_cache[key]

    def _fit_prior_train(self, tr: tuple[str, ...], d: int, g: int) -> dict:
        fkey = (tr, int(d), int(g))
        if fkey not in self._prior_fit_cache:
            V = np.array([np.interp(G_GRID, *self.template(j, d, g)) for j in tr])
            mu = V.mean(0)
            med = np.median(V, 0)
            if self.D[tr[0]].get("pref_mode") == "none":
                self._prior_fit_cache[fkey] = {"none": True, "mu": mu, "med": med}
            else:
                z_raw = np.stack([self.D[j]["pref"] for j in tr])
                z_mean = z_raw.mean(0)
                sd = np.maximum(z_raw.std(0), 1e-5)
                z = (z_raw - z_mean) / sd
                s = max(float(mu.std()), 1.0)
                coef = []
                for v in V:
                    A = np.c_[np.ones(len(mu)), mu / s]
                    aa, bb = np.linalg.solve(
                        A.T @ A / len(mu) + np.eye(2) * 0.05,
                        A.T @ ((v - mu) / s) / len(mu),
                    )
                    coef.append([aa, np.log(np.clip(1.0 + bb, 0.25, 4.0))])
                ridge_sim = Ridge(alpha=10).fit(z, coef)
                _, _, vt = np.linalg.svd(V - mu, full_matrices=False)
                phi = vt[:2]
                ridge_fp = Ridge(alpha=10).fit(z, (V - mu) @ phi.T)
                self._prior_fit_cache[fkey] = {
                    "none": False,
                    "mu": mu,
                    "med": med,
                    "z_mean": z_mean,
                    "sd": sd,
                    "s": s,
                    "phi": phi,
                    "ridge_sim": ridge_sim,
                    "ridge_fp": ridge_fp,
                }
        return self._prior_fit_cache[fkey]

    def prior(self, train: tuple[str, ...], h: str, d: int, g: int) -> dict[str, np.ndarray]:
        tr = tuple(train)
        assert h not in tr, f"Test heat {h} leaked into prior training set!"
        key = (tr, h, int(d), int(g))
        if key not in self._prior_cache:
            u = self.features(h, d)[0]
            fit = self._fit_prior_train(tr, d, g)
            mu, med = fit["mu"], fit["med"]
            if fit["none"]:
                sim = mu
                fp = mu
            else:
                pt = np.clip((self.D[h]["pref"] - fit["z_mean"]) / fit["sd"], -3.0, 3.0)
                aa, bb = fit["ridge_sim"].predict(pt[None])[0]
                sim = aa * fit["s"] + np.exp(np.clip(bb, -0.7, 0.7)) * mu
                fp = mu + fit["ridge_fp"].predict(pt[None])[0] @ fit["phi"]
            self._prior_cache[key] = {
                "mean": np.interp(u, G_GRID, mu),
                "median": np.interp(u, G_GRID, med),
                "sim": np.interp(u, G_GRID, sim),
                "fpcr": np.interp(u, G_GRID, fp),
            }
        return self._prior_cache[key]

    def design(self, h: str, d: int, mode: str) -> np.ndarray:
        u, p, s, s32, s_phys = self.features(h, d)
        phase = np.clip(u / 3000.0, 0.0, 1.5)[:, None]
        if mode == "process":
            return p
        if mode == "spectral":
            return s
        if mode == "spectral32":
            return s32
        if mode == "fusion":
            return np.c_[p, s, s[:, :16] * (phase - 0.5)]
        if mode == "fusion32":
            return np.c_[p, s32, s[:, :16] * (phase - 0.5)]
        if mode == "spectral_physics":
            assert s_phys is not None, "Physics spectral features not loaded!"
            return s_phys
        if mode == "fusion_physics":
            assert s_phys is not None, "Physics spectral features not loaded!"
            return np.c_[p, s_phys, s_phys[:, :16] * (phase - 0.5)]
        raise ValueError(f"Unknown design mode: {mode}")

    def _fit_tp_train(
        self,
        tr: tuple[str, ...],
        d: int,
        g: int,
        mode: str,
        base: str | None,
        alphas: tuple[float, ...],
    ) -> dict:
        fkey = (tr, int(d), int(g), mode, base, alphas)
        if fkey not in self._tp_fit_cache:
            X = [self.design(j, d, mode)[:: int(round(1.0 / self.D[j]["dt"]))] for j in tr]
            Y = []
            for j in tr:
                y = self.D[j]["y"][self.D[j]["idx"], g]
                others = tuple(k for k in tr if k != j)
                res = y if base is None else y - self.prior(others, j, d, g)[base]
                Y.append(res[:: int(round(1.0 / self.D[j]["dt"]))])
            mu = np.mean([x.mean(0) for x in X], 0)
            sd = np.maximum(np.sqrt(np.mean([((x - mu) ** 2).mean(0) for x in X], 0)), 1e-6)
            X = [np.clip((x - mu) / sd, -5.0, 5.0) for x in X]
            X = [np.c_[np.ones(len(x)), x] for x in X]
            AA = np.array([x.T @ x / len(x) for x in X])
            bb = np.array([x.T @ y / len(y) for x, y in zip(X, Y)])
            reg = np.eye(X[0].shape[1])
            reg[0, 0] = 1e-8
            AA_mean = AA.mean(0)
            bb_mean = bb.mean(0)
            pool_coefs = {}
            exp_coefs = {}
            has_experts = base is None and mode in ("spectral", "fusion", "spectral_physics", "fusion_physics")
            for alpha in alphas:
                pool_coefs[alpha] = np.linalg.solve(AA_mean + alpha * reg, bb_mean)
                if has_experts:
                    co = np.linalg.solve(AA + alpha * reg, bb[..., None]).squeeze(-1)
                    exp_coefs[alpha] = co.mean(0)
            self._tp_fit_cache[fkey] = {
                "mu": mu,
                "sd": sd,
                "pool_coefs": pool_coefs,
                "exp_coefs": exp_coefs,
            }
        return self._tp_fit_cache[fkey]

    def trainpredict(
        self,
        train: tuple[str, ...],
        h: str,
        d: int,
        g: int,
        mode: str,
        base: str | None = None,
        alphas: tuple[float, ...] = ORIG_ALPHAS,
        strengths: tuple[float, ...] = ORIG_STRENGTHS,
    ) -> dict[str, np.ndarray]:
        tr = tuple(train)
        assert h not in tr, f"Test heat {h} leaked into trainpredict!"
        key = (tr, h, int(d), int(g), mode, base, alphas, strengths)
        if key not in self._tp_cache:
            fit = self._fit_tp_train(tr, d, g, mode, base, alphas)
            xt_raw = self.design(h, d, mode)
            xt = np.c_[np.ones(len(xt_raw)), np.clip((xt_raw - fit["mu"]) / fit["sd"], -5.0, 5.0)]
            outp = {}
            a0 = 0.0 if base is None else self.prior(tr, h, d, g)[base]
            for alpha in alphas:
                v = xt @ fit["pool_coefs"][alpha]
                for strength in ((1.0,) if base is None else strengths):
                    outp[f'{mode}_{base or "direct"}_ridge{alpha}_s{strength}'] = a0 + strength * v
                if alpha in fit["exp_coefs"]:
                    outp[f"{mode}_experts_ridge{alpha}"] = xt @ fit["exp_coefs"][alpha]
            self._tp_cache[key] = outp
        return self._tp_cache[key]

    def candidates_orig(self, train: tuple[str, ...], h: str, g: int) -> tuple[dict[str, np.ndarray], int]:
        """Exact original asymmetric candidate set from model_core.py."""
        tr = tuple(train)
        assert h not in tr
        d = self.lead(tr, g)
        pr = self.prior(tr, h, d, g)
        p = {
            "process_template": pr["median"],
            "prior_sim": pr["sim"],
            "prior_fpcr": pr["fpcr"],
        }
        for mode in ("process", "spectral", "spectral32", "fusion", "fusion32"):
            p.update(self.trainpredict(tr, h, d, g, mode, None, ORIG_ALPHAS, ORIG_STRENGTHS))
        for mode in ("process", "fusion", "fusion32"):
            bases = ("median",) if mode == "process" else ("median", "sim" if g == 0 else "fpcr")
            for base in bases:
                p.update(self.trainpredict(tr, h, d, g, mode, base, ORIG_ALPHAS, ORIG_STRENGTHS))
        return {k: np.maximum(v, 0.0) for k, v in p.items()}, d

    def candidates_sym(
        self,
        train: tuple[str, ...],
        h: str,
        g: int,
        alphas: tuple[float, ...] = SYM_ALPHAS,
        strengths: tuple[float, ...] = SYM_STRENGTHS,
        include_physics: bool = False,
    ) -> tuple[dict[str, np.ndarray], int]:
        """Symmetric candidate set unlocking base in ('median', 'sim', 'fpcr') for both CO2 and CO."""
        tr = tuple(train)
        assert h not in tr
        d = self.lead(tr, g)
        pr = self.prior(tr, h, d, g)
        p = {
            "process_template": pr["median"],
            "prior_sim": pr["sim"],
            "prior_fpcr": pr["fpcr"],
        }
        direct_modes = ["process", "spectral", "spectral32", "fusion", "fusion32"]
        resid_modes = ["process", "fusion", "fusion32"]
        if include_physics:
            direct_modes.extend(["spectral_physics", "fusion_physics"])
            resid_modes.append("fusion_physics")
        for mode in direct_modes:
            p.update(self.trainpredict(tr, h, d, g, mode, None, alphas, strengths))
        for mode in resid_modes:
            bases = ("median",) if mode == "process" else ("median", "sim", "fpcr")
            for base in bases:
                p.update(self.trainpredict(tr, h, d, g, mode, base, alphas, strengths))
        return {k: np.maximum(v, 0.0) for k, v in p.items()}, d


def run_truncated_prefix_checks(
    raw_bundle: dict[str, dict],
    lead_fn: Callable[[tuple[str, ...], int], int],
    heats_to_test: tuple[str, ...],
    include_physics: bool = False,
    pref_mode: str = "full",
    experiment_tag: str = "exp",
) -> list[dict]:
    """Execute end-to-end truncated-prefix tests from raw/cached inputs (asserting max diff < 1e-10).

    For each tested heat and gas, truncates raw inputs (including raw 2047-channel spectra x[:cut+1]
    when include_physics=True) at multiple cut points, rebuilds all causal features from scratch,
    re-evaluates all symmetric/physics candidates, and verifies bit-level agreement with full-run prefixes.
    """
    full_map = build_h1_data_map(raw_bundle, pref_mode=pref_mode, include_physics=include_physics)
    ev_full = H1Evaluator(full_map, lead_fn)

    audit_rows = []
    for h in heats_to_test:
        tr = tuple(j for j in HEATS if j != h)
        b = raw_bundle[h]
        dt = b["dt"]
        total_len = len(b["O"])
        start_row = int(round(START_S / dt))
        cut_points = sorted(set([
            min(start_row, total_len - 2),
            total_len // 3,
            total_len // 2,
            (3 * total_len) // 4,
            total_len - 2,
        ]))
        for g in (0, 1):
            full_preds, d = ev_full.candidates_sym(tr, h, g, include_physics=include_physics)
            delay = int(round(d / dt))
            for cut in cut_points:
                last_target_row = min(total_len - 1, cut + delay)
                n_valid = last_target_row - start_row + 1
                if n_valid <= 0:
                    continue
                if include_physics:
                    zp_short, cp_short = extract_physics_spectral(b["raw_x"][: cut + 1], b["wl"])
                else:
                    zp_short, cp_short = None, None

                short_rec = make_heat_record_h1(
                    O_raw=b["O"][: cut + 1],
                    bands=b["bands"][: cut + 1],
                    contrast=b["contrast"][: cut + 1],
                    gas=b["gas"],  # targets are only indexed via short_rec['idx'], never read by features/candidates!
                    q=b["q"][: cut + 1],
                    O_fit=b["O_fit"][: cut + 1],
                    template_y=b["gas_k2"][: cut + 1],
                    dt=dt,
                    pref_mode=pref_mode,
                    z_phys=zp_short,
                    c_phys=cp_short,
                )
                # Extend t/O/q/S arrays only up to cut+1; targets up to cut+delay only access feature index <= cut!
                # Wait: make_heat_record_h1 sets idx = arange(start_row, cut+1), whereas at cut, we can even
                # publish forecasts up to detector row `last_target_row = min(total_len-1, cut+delay)` because
                # `last_target_row - delay <= cut`!
                short_rec["idx"] = np.arange(start_row, last_target_row + 1)

                short_map = dict(full_map)
                short_map[h] = short_rec
                ev_short = H1Evaluator(short_map, lead_fn)
                short_preds, d_short = ev_short.candidates_sym(tr, h, g, include_physics=include_physics)
                assert d_short == d

                max_diff = max(
                    float(np.max(np.abs(short_preds[name] - full_preds[name][:n_valid])))
                    for name in full_preds
                )
                assert max_diff < 1e-10, (
                    f"Truncated-prefix violation on {experiment_tag} {h} gas={g} cut={cut}: {max_diff}"
                )
                audit_rows.append({
                    "experiment": experiment_tag,
                    "heat": h,
                    "gas": ("CO2", "CO")[g],
                    "lead_s": int(d),
                    "cut_row": int(cut),
                    "cut_time_s": float(cut * dt),
                    "scored_prefix_points": int(n_valid),
                    "candidates_checked": int(len(full_preds)),
                    "include_physics": bool(include_physics),
                    "pref_mode": pref_mode,
                    "max_abs_diff": max_diff,
                })
    return audit_rows
