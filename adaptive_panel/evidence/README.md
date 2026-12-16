# Gas-sensor calibration: reproducible evidence and an exact rank-price result

The [pre-analysis lock](../PROTOCOL.md) defines a decision for a 24-week sensor panel. This folder supplies the external input panels, a separate analytical result about that decision, and an evidence audit. It is **not** a replacement for the entire manuscript or a claim of publication.

## Start here

- [First-relaxation theorem and proof](MARGINAL_PRICE.md) · [three-page PDF](marginal_price.pdf) · [LaTeX source](marginal_price.tex) · [integer verifier](marginal_price.py) · [checked result](marginal_price.json).
- [Literature, provenance, and journal-scope audit](EVIDENCE_AUDIT.md) · [28 references](evidence_refs.bib).
- [Descriptive results](external_summary.csv) and raw-to-moment replay below. The design lock designates A as primary. B and C are supplementary, and the C transformation is post hoc.

For four calibration weeks out of 24, the locked endpoint is at least eight of the remaining 20 units breaching the loss tolerance. With positive tolerance the worst-case bound for fixed rank 1 is **1,820/10,626 = 17.13%**. Even the smallest nonconstant nondecreasing map with positive ranks, (1,1,1,2), has worst-case probability **3,422/10,626 = 32.20%**. Thus the 20% budget rules out a deterministic relaxation within this class **before any observations are examined**. These are probabilities across uniform subsets of an extremal feasible panel, not observed failure rates of the air-quality model. The analytical corollary was developed after the design was locked; it does not replace the original rule.

```sh
python -B marginal_price.py --check
```

The check exercises 1,187,384 direct integer loss decisions, 420 exact tail comparisons and 12,650 two-parameter comparisons. The script can also evaluate a new design; for example, `python -B marginal_price.py --n 24 --k 4 --b 1 --h 8`. A zero tolerance is reported separately because adverse units share a zero cap. `n` on this command line counts units; the column `n` in the moments files counts rows within one unit.

## External gas-sensor panels

**Question.** If two calibrations are frozen, when does adding a sensor improve the mean squared error but harm individual weeks or runs? These are three public archives outside the ten-heat BOF development data. They test the *decision calculation* on physically interpretable sensor pairs. None measures steelmaking gases.

## Quick replay

The four moment files suffice to recompute all descriptive results below, offline, with the Python standard library:

```sh
python -B summarize_evidence.py
```

Run the following **from this directory**, in a separate environment with CPython 3.12, NumPy 2.3.5 and pandas 2.2.3. The raw replay downloads about 0.9 GiB if both London steps fetch the same files separately. The commands below write only to the new output directory, upload nothing and require no service account. To check the released files first, run `sha256sum -c MANIFEST.sha256` here (or `shasum -a 256 -c MANIFEST.sha256` on macOS) in an LF checkout.

```sh
python -m pip install numpy==2.3.5 pandas==2.2.3
python -B make_air.py --out rebuilt
python -B make_mox.py --out rebuilt
python -B make_london.py --out rebuilt
python -B london_sensitivity.py --out rebuilt
python -B summarize_evidence.py --path rebuilt --verify-against . > rebuilt/external_summary.csv
```

For offline replay from your own raw copies, append `--input /path/to/original.zip` separately to each UCI command, and `--input /path/to/data` to **both** London commands. Supply the outer MOX ZIP unchanged, not its nested ZIP. The London directory needs the four files listed in [its protocol](LONDON_PROTOCOL.md), with the two station files either under `reference/` or alongside the node files. Use genuine Git LFS content rather than text pointers. Keep all four protocol files next to the source scripts. The main London run must precede its sensitivity analysis. Each importer checks the recorded source and protocol SHA-256 values. If a remote file changes, retrieve the listed version instead of silently revising a hash.

The comparison checks panel names, ordered unit IDs, paired row counts, signs and all moments against the packaged CSVs with absolute and relative tolerances of 10⁻⁹. The released CSV and JSON files reproduced byte-for-byte from cached verified archives on CPython 3.12.16 with the package versions above. An independently written raw refit with a rectangular least-squares solver matched the unit counts and signs; its largest absolute difference across B, A and Q was below 5.1 × 10⁻¹¹. Textual byte equality is not expected across all BLAS implementations.

## What the rows mean

For one unit, let e be reference minus baseline prediction and h be augmented minus baseline prediction. The paired means are B = mean(e²), A = mean(e h), Q = mean(h²); n counts observations in that unit. At mixing fraction t, gain relative to the baseline is 2tA − t²Q. At t = 1, the full augmented model is used. “Adverse” means A ≤ 0. This is **not** the same as negative gain at t = 1: a positive initial slope can still lead to overshooting. A “>1% loss” means strictly negative gain below −0.01B; it is not a 1% change in RMSE.

[Summary CSV](external_summary.csv) uses equal unit weights except in its explicitly row-weighted final column. Panel-dependent squared response units make gains **incomparable across gases and archives**. These are descriptive full-model diagnostics, not performance estimates of any selected mixing rule.

| Archive and target | Source rows | Target units / paired rows | Adverse | >1% loss at t=1 | Mean B | Mean gain | Median gain |
|---|---:|---:|---:|---:|---:|---:|---:|
| A: urban CO, (mg/m³)² | 3,734 | 24 weeks / 3,499 hours | 0 | 4 | 0.810 | +0.214 | +0.230 |
| B: chamber CO, ppm² | 100 | 12 runs / 1,200 exposures | 0 | 0 | 14.604 | +13.354 | +11.260 |
| C: London NO₂, 3→5, raw, (µg/m³)² | 1,080 | 21 weeks / 859 blocks | 2 | 15 | 140.003 | −64.950 | −101.405 |
| C: London NO₂, 5→3, raw | 928 | 19 weeks / 778 blocks | 18 | 19 | 97.241 | −1,332.332 | −1,320.273 |
| C: London NO₂, 3→5, converted* | 1,080 | Same 21 / 859 | 12 | 12 | 140.003 | −5.350 | −2.727 |
| C: London NO₂, 5→3, converted* | 928 | Same 19 / 778 | 5 | 10 | 97.241 | +2.964 | −1.337 |

\* **Post hoc device conversion**, not another independent dataset. In all six variants, the count of strictly negative gains happened to equal the count beyond the 1% threshold. The converted 5→3 example has positive mean gain and a negative median, with 10 of 19 weeks worse. It should not replace the much worse raw-voltage primary comparison. A and B have no A ≤ 0 units, hence cannot demonstrate an advantage of adapting to different sign counts.

## Provenance, rights and limitations

- **[A: UCI Air Quality](https://doi.org/10.24432/C59K5F)**. S. De Vito, 2008; [associated study](https://doi.org/10.1016/j.snb.2007.09.060) concerns benzene, whereas this analysis targets contemporaneous CO. The CSV has 9,357 hourly labels rather than the catalog’s 9,358. Of these, 117 fall in partial edge weeks and 2,007 are incomplete on the selected fields in the full weeks; 7,233 enter the comparisons. The catalog displays CC BY 4.0 and a separate research-only statement. No raw redistribution. [Design and hash](AIR_PROTOCOL.md) · [calendar audit](air_audit.json) · [moments](air_moments.csv).
- **[B: UCI Gas sensor array temperature modulation](https://doi.org/10.24432/C5S302)**. J. Burgués, 2018, CC BY 4.0. Cite both [linearized calibration](https://doi.org/10.1016/j.aca.2018.01.062) and [temperature-modulated MOX](https://doi.org/10.1016/j.aca.2018.03.005). The response is the recorded chamber CO level, not a second flue-gas analyzer. The 13 runs share an array and chamber; each of the 12 target runs is one unit. [Design and hashes](MOX_PROTOCOL.md) · [run audit](mox_audit.json) · [moments](mox_moments.csv).
- **[C: QM Air Quality Network Data, v1.0.1](https://doi.org/10.5281/zenodo.23482843)**. A. A. Mercado-Velazquez, S. Poslad and P. J. Escamilla-Ambrosio, 2026. Both directions are from the same London network and time interval. Government reference data from stations TH2 and TH7 were obtained from the Environmental Research Group of Imperial College London, using data from the London Air Quality Network. This information is licensed under the [Open Government Licence v2.0](https://www.nationalarchives.gov.uk/doc/open-government-licence/version/2/). Node data use [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The [companion field paper](https://doi.org/10.3390/s26206441) already documents transfer problems; the June 2026 data snapshot, comparison designs and question differ here. Eligibility removes 12 and 14 of 33 target weeks in the two directions. Instrument, location, weather, time, outages and measurement offsets are confounded. [Design, license and hashes](LONDON_PROTOCOL.md) · [calendar and exclusions](london_audit.json) · [moments](london_moments.csv).
- **[C sensitivity](LONDON_SENSITIVITY.md)**. The [published calibration software](https://doi.org/10.5281/zenodo.22850320) informs the conversion alone. It is not a reproduction of the entire authors’ pipeline. The auxiliary OP2 voltage lies outside its source training range for 833/859 and 737/778 target blocks; after device-specific conversion, the new feature is out of its own source range for 0/859 and 28/778 blocks. This change does not by itself establish why performance changed. [Diagnostics](london_shift.json) · [converted moments](london_converted.csv).

All raw-data transformations, including multiscale aggregation, exclusion rules and two newly fitted ridge regressions per design, are documented in the linked protocols. The protocols were specified in stages within the project before the corresponding fits, **not** publicly preregistered. C was introduced after seeing A and B, and its sensitivity after seeing the raw-voltage findings. No panel proves deployment safety or external BOF replication. Uniform random splits of a fixed panel and chronological future prediction answer different questions.
