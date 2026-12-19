# Reproducibility Package: Adaptive Rank-Capped Calibration on Finite Panels

This anonymized code and data archive reproduces every theorem check, counterexample, numerical certificate, figure (PDF and EPS), and LaTeX table in the article *"Sharp Design-Based Breach Risk for Adaptive Rank-Capped Calibration on Finite Panels"* and its Online Supplementary Material.

## Environment

- Python 3.11 or newer (`python3`)
- Required packages: see `requirements.txt` (`numpy`, `pandas`, `matplotlib`, `scipy`)
- Optional (for PDF compilation via `--build-pdfs`): `pdflatex` and `bibtex` (TeX Live with `newtxtext`, `newtxmath`, `natbib`, `booktabs`, `microtype`)

Install dependencies via:

```bash
pip install -r requirements.txt
```

## Quick Offline Reproduction

From the `code/` directory, run:

```bash
python3 -B reproduce_all.py
```

This deterministic offline command executes five verification and generation stages without network access:

1. `exact_arbiter.py`: Exact rational-radical (`a' + b' sqrt(D)`) adjudication certifying the full archived evaluation grid (648 empirical performance rows and 1,416 sharp and observed tail-bound rows), 110 chronological prefix splits, all eight adaptive-branch activation-support tables, both basic oxygen furnace (BOF) dual-gas replay directions, and the IEEE 754 binary64 rounding counterexample (Appendix B).
2. `risk_bounds.py`: Common-order dynamic program with primal--dual potential certification (Theorem 2), closed-form minimum price of positive monotone relaxation (Theorem 3), abstention corner bounds, noncommuting zero-tolerance envelopes (Proposition 2), and two-per-half chronological stratification bounds (Table 1 and Section S3).
3. `short_window.py`: Short-window univariate integer polynomial reduction and recursive forward-difference optimizer (Proposition 1 and Section S2), single-step `1 -> 2` binary search, synthetic `n = 10^12` arithmetic demonstration, and both six-unit projective-boundary counterexamples (Section 3.1).
4. `range_phase.py`: Bounded residual-range four-regime phase diagram (Theorem 4), global minimization of `K(c)` and nonmonotonic tolerance slice (Corollary 1), exact rational witnesses at `c = 0.01`, and both counterexamples for dropping parallel residuals or equal `Q_i` (Section S1).
5. `generate_exhibits.py`: Regenerates all six article figures (`fig01_mechanism` through `fig06_activation_support` in both `.pdf` and `.eps`) and exact LaTeX macro tables for the main manuscript and supplementary material.

Pass `--build-pdfs` to additionally compile the anonymized manuscript, title page, supplementary material, and cover letter PDFs.

## Optional Raw Public-Archive Reconstruction

The `data/` directory includes frozen unit-level paired second moments `(B_i, A_i, Q_i)` for all four public sensor benchmarks and the archived BOF paired-moment replay. To independently download the eight raw public files (~522 MiB) from their originating repositories, verify every SHA-256 checksum, and reconstruct all 142 public target-unit paired-moment rows from scratch:

```bash
python3 -B fetch_public_data.py ./raw_public --download
python3 -B verify_raw_refits.py ./raw_public
```

Running `fetch_public_data.py ./raw_public` without `--download` prints the source URLs, licenses, and pinned SHA-256 digests without initiating any download.

## Data Sources and Licenses

- **Urban CO (Italy)**: UCI Air Quality (`doi:10.24432/C59K5F`, CC BY 4.0).
- **Chamber CO**: UCI Gas Sensor Array Temperature Modulation (`doi:10.24432/C5S302`, CC BY 4.0).
- **London NO2**: QM Air Quality Network Data (`doi:10.5281/zenodo.23482843`, CC BY 4.0), incorporating TH2 and TH7 government reference measurements supplied through the Environmental Research Group, Imperial College London, using London Air Quality Network data under the Open Government Licence v2.0.
- **Rouen NO2**: ATMO Normandie Rouen NO2 Raw Dataset (`doi:10.17632/82dnstrd93.2`, CC BY 4.0).
