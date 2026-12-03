# Claim 2: independent size-matched and stratified-permutation validation

Run in a writable scratch directory with Python 3.13, numpy 2.3.5, scipy 1.17.0, pandas 2.2.3, pyxlsb 1.0.10. Use the hash-verified original archive, not a Git LFS pointer. Rebuild the raw-derived arrays and causal preprocessing, then run historical setting A and fixed 30 s, fixed 10/20/45 s, clock control and four H2 sensitivity scenarios.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python prepare.py /absolute/path/to/Data.zip
python run.py
python run_fixed.py
python clock_control.py
python prepare_h2.py
for s in R711 R740 R763 C740; do
  CLAIM2_CLOCK=$s python run_h2.py
done
```

Fixed 4-heat training, all 15 C subsets, 5 regular-only C subsets, same target comparison B->C vs C->C. Both gases, open and 5 s feedback. Exact stratified 4! * 6! permutations of six-dimensional first-frame descriptors; all folds refit. A is historical 90 s train-only lag setting for reproduction only, not proposed primary deployment horizon. Ridge pools and extrapolation constant remain historical; neither is a new method. H2 scenario clocks are synthetic and scoring counts vary. Preprocessing and prediction prefix checks are separate audits, not a guarantee of no every conceivable historical selection bias. Do not commit raw or derived data. Compact result tables in results/claim2_matched/.
