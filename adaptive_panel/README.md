# How many units can a shared sensor correction harm?

**Sharp finite-panel bounds for sign-adaptive calibration ranks** · Methods manuscript for review, not a submission or deployment recommendation.

[Read the 15-page paper](paper.pdf) · [中文导读及投稿前核对](REVIEW_ZH.md) · [Analysis lock](PROTOCOL.md) · [Chronology, extensions and limits](DEVIATIONS.md) · [Data, related literature and journal scope](evidence/EVIDENCE_AUDIT.md)

## Decision and finding

Suppose two predictions are already frozen and reference labels can be recovered for only a uniform subset of periods. How many other periods can we make worse by using one mixture of the two predictions? The sample provides both the mixture estimate and a count of unfavorable signs. We determine the exact worst-case tail for a **prespecified** table mapping the count to a rank cap. The proof has to use one ordering for the entire draw distribution, rather than a different ordering for each sampled sign count.

With four fully labeled weeks out of 24 and a positive loss tolerance, rank one gives a worst-case probability of **1,820/10,626 = 17.13%** for at least eight omitted weeks breaching their tolerance. Even the least expensive nonconstant, nondecreasing relaxation with positive ranks costs **3,422/10,626 = 32.20%**. At a 20% budget the locked rule therefore matches fixed rank one. Equating that bound to the chance of **any** breach would be a substantial mistake: in the urban CO panel, only four weeks could breach, but 8,855 of 10,626 draws had at least one breach.

The BOF competition data are a historical illustration. No new independent furnace heats are claimed. New public gas-sensor archives test the calculations, not furnace transfer. A uniform random subset of a fixed archive does not model future prediction: in one London transfer, **every** nonzero four-week action used the last eligible week to score earlier weeks.

## Reproduce without network access

Run from the directory containing this file. Use CPython 3.12 and an LF checkout. The integer solver needs only the Python standard library:

```sh
python -B certificate.py 24 4 1,1,1,1 --h 8
python -B certificate.py 24 4 1,1,1,2 --h 8
python -B certificate.py 24 4 1,1,1,2 --h 8 --zero
python -B evidence/marginal_price.py --check
```

The first three counts are 1,820, 3,422 and 1,820. The output string of D and P signs is an **attaining example**, not a recovered order of measured sensors. Add `--mean` for the worst expected fraction, `--observed a` to condition on the number of observed adverse units, or `--d d` to restrict the population total. Without the last option the optimizer ranges over all compatible totals. A population count computed using omitted labels is an oracle diagnostic, not a valid choice before inspection.

Install the pinned packages once if needed, preferably in a virtual environment. Network is not used by the verification steps. NumPy suffices for the bundled-moment replay; pandas is included for raw processing.

```sh
python -m pip install -r requirements.txt
python -B verify.py
python -B verify.py --audit
```

The second command checks `MANIFEST.sha256`, strict boundary tests and all ten generated exhibits in a temporary directory. The third includes those checks and runs the independent implementations and exact supplements. Do not run with Python optimization enabled: several independent checks use assertions. A changed checksum halts verification. After editing code deliberately, `--edited` skips **only** that check; it does not relax result tests. Very small cross-platform variation is allowed for four floating columns only. The release build on CPython 3.12.16 reproduced all ten artifacts byte for byte.

To inspect a new build without modifying the release:

```sh
python -B build.py --out regenerated
python -B report.py --out regenerated
```

To typeset [paper.tex](paper.tex) from [references.bib](references.bib) and the supplied [tables and vector figures](results/exhibits.tex), run the following in a **copy** with TeX Live including amsplain, amsmath, amssymb, booktabs, geometry, xcolor and fancyhdr. A TeX installation is not required for the numerical audit.

```sh
pdflatex -no-shell-escape -halt-on-error paper.tex
bibtex paper
pdflatex -no-shell-escape -halt-on-error paper.tex
pdflatex -no-shell-escape -halt-on-error paper.tex
```

## Evidence and private-data boundary

- **Public gas-sensor panels.** [Exact raw replay and rights](evidence/README.md) includes raw-to-moment scripts, licenses, source hashes, exclusions and dates for [urban CO](https://doi.org/10.24432/C59K5F), [chamber CO](https://doi.org/10.24432/C5S302) and [network NO₂](https://doi.org/10.5281/zenodo.23482843). The London conversion is post hoc and reuses the same observations. See the attribution for the London Air Quality Network there and in §11.
- **Stored historical moments.** [inputs/historical.csv](inputs/historical.csv) has 141 aggregate records: 30 BOF, 105 gas-array and six turbine records. Only target rows enter the decision replay. No original BOF workbook or raw third-party measurement file is redistributed. The package can be verified offline without access to the private source archive.
- **Optional historical reconstruction.** Run `python -B legacy.py --bof ../results/refocus/units.csv.gz --out rebuilt-history` in the matching private checkout. The BOF source is a [pinned derived-score archive](https://github.com/zhoushuming073-cell/bof-offgas-soft-sensing/blob/32b97ff317a12f6554a0dae1f28082055dd57148/results/refocus/units.csv.gz), not a raw-model refit. A standalone ZIP omits that private upstream file. Supply `--drift original-270.zip --turbine original-551.zip` for cached public inputs; otherwise these two are downloaded from UCI. All three source hashes are checked by [legacy.py](legacy.py). Compare the generated CSV using panel, domain, unit and sample count keys, allowing numerical rounding across linear-algebra libraries.
- **Historical source credits.** [Gas Sensor Array Drift Dataset at Different Concentrations](https://doi.org/10.24432/C5MK6M), A. Vergara (UCI), research use; acknowledge [Vergara et al.](https://doi.org/10.1016/j.snb.2012.01.074) and [Rodriguez-Lujan et al.](https://doi.org/10.1016/j.chemolab.2013.10.012). [Gas Turbine CO and NOx Emission Data Set](https://doi.org/10.24432/C5WC95), UCI Machine Learning Repository, 2019, CC BY 4.0. The original BOF contest release and correction are documented in [the provenance audit](evidence/EVIDENCE_AUDIT.md). Recheck derivative rights before any public release.

## Reading the archive

| Question | Source and result |
|---|---|
| Which decision was feasible? | [certificate.py](certificate.py), [design](results/design.json), [31 breakpoints](results/frontier.csv), [840 map certificates](results/certificates.csv) |
| How much does the first relaxation cost? | [Proof](evidence/MARGINAL_PRICE.md), [standalone PDF](evidence/marginal_price.pdf), [exact solver](evidence/marginal_price.py), [unrestricted rank-two tests](results/rank_two_atoms.csv) |
| How did decisions behave on data? | [study.py](study.py), [1,508 performance rows](results/performance.csv), [sign strata](results/activation.csv), [110 chronological splits](results/ordered_sensitivity.csv) |
| Where are the limits attained? | [1,088 worst-case calculations](results/tails.csv), [184 empirical tails](results/empirical_tails.csv), [build.py](build.py), [report.py](report.py) |
| What does the second implementation check? | [D: dual upper bounds](qa/DUAL.md), [M: monotone ceiling](qa/MONOTONE.md), [C: conditional counts](qa/CONDITIONAL.md), [R: randomized mixtures](qa/RANDOMIZED.md), [58-digit replay](qa/offline_audit.py) |

Here `draws` counts calibration subsets and `positions` counts omitted units with repetition; neither counts statistically independent experiments. `tail` counts draws with at least h breaches, `any` draws with at least one, `breaches` individual omitted losses beyond the tolerance, and `off_draws` actions equal to zero. Gains and regrets are squared-response quantities; never pool their magnitudes across gases. The software treats equal stored actions and caps as safe, stops on unequal positive-cap near-ties within 32 binary64 epsilons, and counts every positive action against a zero cap. The independent decimal replay tests the loss polynomial directly as well as by a separately computed boundary. Integer extremal counts use neither floating-point routine.

No claim of novelty for simple sampling ranks, generic dynamic programming, LP randomization or minimax regret is necessary. The claim to evaluate is the **joint attainable count for a shared fitted action with a sign-dependent cap**, and the analytical price of relaxing that cap. The reader should evaluate the mathematical argument separately from the usefulness of a particular tolerance and budget.
