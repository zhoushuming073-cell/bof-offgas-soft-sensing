"""Independent reconstruction of frozen paired moments from raw public sensor files.

Verifies SHA-256 digests of local raw archives, builds pre-specified target units,
fits frozen source ridge models (penalty 0.3, standardized features, unpenalized
intercept) by augmented least squares, and checks unit counts and paired second
moments against ./data within 1e-10 tolerance.
"""

from argparse import ArgumentParser
from pathlib import Path
import hashlib
import io
import json
import zipfile
import numpy as np
import pandas as pd

from fetch_public_data import SHA256_PINS


def _verify_present(raw_dir: Path) -> set[str]:
    present = set()
    for fname, expected in SHA256_PINS.items():
        fpath = raw_dir / fname
        if not fpath.exists():
            continue
        with fpath.open("rb") as f:
            got = hashlib.file_digest(f, "sha256").hexdigest()
        assert got == expected, f"SHA-256 mismatch for {fname}"
        present.add(fname)
    return present


def _fit_ridge(train_arr: np.ndarray, test_arr: np.ndarray, p_cols: int) -> np.ndarray:
    mu = train_arr[:, :p_cols].mean(axis=0)
    sd = train_arr[:, :p_cols].std(axis=0, ddof=0)

    def design_mat(arr: np.ndarray) -> np.ndarray:
        return np.column_stack([np.ones(len(arr)), (arr[:, :p_cols] - mu) / sd])

    reg = np.column_stack([np.zeros(p_cols), np.eye(p_cols) * np.sqrt(0.3 * len(train_arr))])
    X_aug = np.vstack([design_mat(train_arr), reg])
    y_aug = np.concatenate([train_arr[:, -1], np.zeros(p_cols)])
    beta = np.linalg.lstsq(X_aug, y_aug, rcond=None)[0]
    return design_mat(test_arr) @ beta


def _check_moments(train_arr, test_arr, unit_ids, base_width, ref_df: pd.DataFrame, label: str) -> dict:
    b0 = _fit_ridge(train_arr, test_arr, base_width)
    u = _fit_ridge(train_arr, test_arr, test_arr.shape[1] - 1) - b0
    e = test_arr[:, -1] - b0
    moments = np.column_stack([e * e, e * u, u * u])
    vals, counts = [], []
    for uid in np.unique(unit_ids):
        mask = unit_ids == uid
        counts.append(int(mask.sum()))
        vals.append(moments[mask].mean(axis=0))
    assert counts == ref_df["n"].tolist(), f"Unit record-count mismatch in {label}"
    gold = ref_df[["B", "A", "Q"]].to_numpy(dtype=float)
    got = np.asarray(vals, dtype=float)
    np.testing.assert_allclose(got, gold, rtol=1e-10, atol=1e-10)
    return {
        "panel": label,
        "train_records": int(len(train_arr)),
        "target_records": int(len(test_arr)),
        "units": len(counts),
        "max_abs_moment_diff": float(np.max(np.abs(gold - got))),
    }


def refit_public_archives(data_dir: Path, raw_dir: Path) -> dict:
    present = _verify_present(raw_dir)
    results = []

    if "air.zip" in present:
        with zipfile.ZipFile(raw_dir / "air.zip") as zf, zf.open("AirQualityUCI.csv") as f:
            df = pd.read_csv(f, sep=";", decimal=",", na_values=["-200", "-200,0"]).dropna(subset=["Date"])
        assert len(df) == 9357
        df.index = pd.to_datetime(df["Date"] + " " + df["Time"], format="%d/%m/%Y %H.%M.%S")
        cols = ["PT08.S1(CO)", "T", "RH", "PT08.S2(NMHC)", "PT08.S3(NOx)", "PT08.S4(NO2)", "PT08.S5(O3)", "CO(GT)"]
        df = df.loc["2004-03-15":"2005-04-03", cols].astype(float).replace(-200, np.nan).dropna()
        tr, te = df.loc[:"2004-10-17"], df.loc["2004-10-18":]
        wk = (te.index - pd.Timestamp("2004-10-18")).days // 7
        results.append(_check_moments(tr.to_numpy(), te.to_numpy(), wk, 3, pd.read_csv(data_dir / "air_moments.csv"), "air_quality_CO"))

    if "mox.zip" in present:
        with zipfile.ZipFile(raw_dir / "mox.zip") as zf:
            inner = zf.read("gas-sensor-array-temperature-modulation.zip")
        assert hashlib.sha256(inner).hexdigest() == "4a6b4e3609aeff297dcbed084e7c85f1c88a8c5219417afebe99281c369dcd11"
        runs = []
        with zipfile.ZipFile(io.BytesIO(inner)) as zf:
            for member in sorted(m for m in zf.namelist() if m.endswith(".csv")):
                with zf.open(member) as f:
                    rec = pd.read_csv(f)
                tsec = rec.iloc[:, 0]
                keep = (tsec >= 900) & (tsec < 90900) & ((tsec % 900) >= 300) & ((tsec % 900) < 780)
                sub = rec[keep].copy()
                slots = (tsec[keep] // 900).astype(int)
                high = sub.iloc[:, 5] > 0.55
                y = sub.iloc[:, 1].groupby(slots).first().to_numpy()
                env = sub.iloc[:, 2:4].groupby(slots).mean().to_numpy()
                xm = np.log(sub.iloc[:, 6:20]).groupby([slots, high]).mean().to_numpy().reshape((100, 2, 14))
                runs.append(np.column_stack([env, xm[:, :, :7].reshape(100, 14), xm[:, :, 7:].reshape(100, 14), y]))
        assert len(runs) == 13
        results.append(
            _check_moments(runs[0], np.vstack(runs[1:]), np.repeat(np.arange(12), 100), 16, pd.read_csv(data_dir / "mox_moments.csv"), "mox_chamber_CO")
        )

    rouen_ref = pd.read_csv(data_dir / "rouen_moments.csv")
    for ase, src, dst in ((4, "SUD3", "QDP"), (12, "QDP", "SUD3")):
        fname = f"ASE{ase}.csv"
        if fname in present:
            df = pd.read_csv(raw_dir / fname, sep=";", parse_dates=["date"], index_col="date").sort_index()
            def _slice(loc, start, stop):
                z = df.loc[start:stop]
                return z[z.Location == loc][["ASE_NO2", "ASE_T", "ASE_HR", "ASE_NO", "ASE_CO", "ASE_Ox", f"{loc}_NO2"]].dropna()
            tr = _slice(src, "2021-11-01", "2021-11-28")
            te = _slice(dst, "2021-12-20", "2022-03-20")
            wk = (te.index - pd.Timestamp("2021-12-20")).days // 7
            pname = f"rouen_ase{ase}_{src}_to_{dst}_NO2"
            results.append(_check_moments(tr.to_numpy(), te.to_numpy(), wk, 3, rouen_ref[rouen_ref.panel == pname], pname))

    if {"node_3.csv", "node_5.csv", "node_TH2_MER.csv", "node_TH7_KEMP.csv"} <= present:
        base_cols = ["no2_low_mgsv2_raw", "temperature_low_sht45_celsius", "humidity_low_sht45_percentage"]
        aux_cols = ["no2_mid_alphasense_op1_voltage", "no2_mid_alphasense_op2_voltage"]
        y_col = "no2_high_met_one_ug_m3"
        blocks = {}
        for site, station, off_w, off_a, sens in ((3, "TH2_MER", 230, 233, 0.288), (5, "TH7_KEMP", 247, 245, 0.303)):
            def _load_utc(fn, cols):
                z = pd.read_csv(raw_dir / fn, usecols=["timestamp_utc", *cols])
                z.index = pd.to_datetime(z.pop("timestamp_utc"), utc=True, format="ISO8601")
                return z.sort_index().loc["2025-04-21":"2026-06-07", cols].dropna()
            xs = _load_utc(f"node_{site}.csv", base_cols + aux_cols)
            yr = _load_utc(f"node_{station}.csv", [y_col])
            temp = xs[base_cols[1]]
            n_t = np.interp(temp, [-30, 0, 10, 20, 30, 40, 50], [1.3, 1.3, 1.0, 0.6, 0.4, 0.2, -1.5])
            xs["converted"] = ((1000 * xs[aux_cols[0]] - off_w) - n_t * (1000 * xs[aux_cols[1]] - off_a)) * 46.0055 * 101.325 / (sens * 8.314 * (273.15 + temp))
            def _agg(fr, freq, min_n):
                g = fr.groupby(fr.index.floor(freq))
                return g.mean()[g.size() >= min_n]
            blocks[site] = _agg(_agg(xs, "15min", 10).join(yr, how="inner"), "4h", 12)
        raw_ref = pd.read_csv(data_dir / "london_moments.csv")
        conv_ref = pd.read_csv(data_dir / "london_converted.csv")
        for src, dst in ((3, 5), (5, 3)):
            tr = blocks[src].loc[:"2025-10-19"]
            te = blocks[dst].loc["2025-10-20":].copy()
            wk = (te.index - pd.Timestamp("2025-10-20", tz="UTC")).days // 7
            keep = np.bincount(wk)[wk] >= 32
            for suffix, extra, ref_df in (("", aux_cols, raw_ref), ("_converted", ["converted"], conv_ref)):
                fields = base_cols + extra + [y_col]
                pname = f"london_{src}to{dst}_NO2{suffix}"
                results.append(_check_moments(tr[fields].to_numpy(), te[keep][fields].to_numpy(), wk[keep], 3, ref_df[ref_df.panel == pname], pname))

    return {
        "verified_files": sorted(present),
        "missing_files": sorted(set(SHA256_PINS) - present),
        "refits": results,
    }


if __name__ == "__main__":
    here = Path(__file__).resolve().parent
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("raw_dir", type=Path, help="Directory holding the downloaded public archives")
    ap.add_argument("--data", type=Path, default=here / "data")
    args = ap.parse_args()
    print(json.dumps(refit_public_archives(args.data, args.raw_dir), indent=2))
