# true-or-F — BOF scientific falsification workspace

This branch is an isolated workspace for testing whether candidate scientific claims survive fair comparisons, not for maximizing R². Existing baseline code and the PDF originally present on this branch are unchanged.

## Data (not bundled)
The corrected ten-heat archive is stored in Git LFS in [B-APMCM](https://github.com/zhoushuming073-cell/B-APMCM/blob/f616de9282ca580b4ab53f272dbfa165c38e37e9/data/raw/official/Data.zip). It is **not** present as a binary in this branch. Its pinned source commit, archive SHA256 and size are in scripts/bootstrap_data.py; all ten workbook hashes are in research_data/manifest.csv. The bootstrap rejects mismatches and LFS pointers. Data publication rights remain unverified; do not redistribute outside authorized research use.

Use Linux, Python 3.13.5 (historical replay environment), git and git-lfs:
```sh
python -m pip install -r baseline/delivery_validation_h1_h2/requirements.linux-core.lock.txt
python scripts/bootstrap_data.py --fetch --prepare
# Or, with a locally acquired corrected archive:
python scripts/bootstrap_data.py --archive /absolute/path/to/Data.zip --prepare
python -m experiments.falsification.test_falsification_integrity
python -m experiments.falsification.run_all_falsification
```

The new bootstrap is not yet end-to-end executed. It creates local ignored data/ and reconstructs caches with archived code. Existing experimental results copied from exp/falsification are historical evidence, not new independent validation. Archive the tracked results before rerunning, as the original runner writes to results/falsification/. Do not use --skip-completed for independent replication.

## Optional physical data upload (authorized collaborator only)
After confirming redistribution permission and completing the hash-verified bootstrap, an authenticated local Git client can add the actual archive to this private branch with Git LFS:
```sh
git switch true-or-F
git lfs install
git lfs track "data/raw/Data.zip"
git add .gitattributes
git add -f data/raw/Data.zip
git commit -m "Add verified corrected ten-heat data via Git LFS"
git push origin true-or-F
```
This is optional for local experiments. Do not commit generated replay caches or raw-equivalent derived arrays. A Git LFS pointer alone does not establish availability of the binary.

## Contents
- baseline/: original competition implementations, immutable reference.
- experiments/falsification/: four prior falsification experiments and archived integrity script (only the branch guard and pinned reference were adapted), copied from exp/falsification at 8c19eca3bd5804d8c423bfd03779b3619e408e31.
- results/falsification/: historical fold-level results, audit, report; preserve originals.
- reference/competition/: original source documents and identified limitations.
- research_data/: exact manifest and source access documentation.
- protocols/: claim registration and evidence rules.

No hypothesis is confirmed by this setup commit. H1/H2 clocks are conditional; gas signals remain in recorded channel units. No raw data upload or numerical replay is claimed by this commit.
