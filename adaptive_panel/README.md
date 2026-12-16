# How many weeks can a shared sensor correction make worse?

**Sharp finite-panel bounds for sign-adaptive ranks and reference recovery** · 26-page private methods draft, round 2.

[Manuscript](paper.pdf) · [中文导读](REVIEW_ZH.md) · [Response to internal review](RESPONSE_TO_REVIEWER.md) · [Decision history](DEVIATIONS.md) · [Original lock](PROTOCOL.md)

## What changed

We study what can go wrong when one partly labeled archive sets one correction per sensor response. Both prediction streams and the paired record mask are fixed. The correction is fitted by minimax regret on the revealed units, then clipped at a sampled cap whose rank may depend on the number of initially unfavorable signs. A breach is a strict increase in a unit's baseline **mean squared error** beyond a relative allowance. It is not a process-safety criterion or a forecast.

- **Joint attainability.** Theorem 1 now keeps the actual prediction vectors fixed, even for one record per unit. The proof varies only the unknown references. Theorem 3 gives the strict price of the first relaxation in a prescribed class. Theorem 4 explains why reweighting the sample cannot reverse this price at the original risk limit.
- **Uniform or quota draws.** Sampling four of 24 weeks, the worst probability of at least eight breaches rises from 17.13% for rank one to 32.20% for the smallest nonconstant positive nondecreasing relaxation at positive tolerance. Sampling two from each half changes those numbers to 18.00% and 49.49%. The selected table remains fixed rank one at the 20% budget. [Exact quota comparisons](stratified/README.md)
- **Expected versus binding workload.** On the urban CO record mask, uniform sampling requires 583.17 paired records on average. A certified near-optimum uses 552.15, but a draw can still require 664. A 573-record cap is feasible and 572 is impossible for *any* draw law under the stated fixed rule and budget. Optimizing average burden under the cap gives 554.58. This is a count proxy, not labor or money. [Proof, certificates and sampler](recovery/README.md)
- **Negative results remain.** At the original 1% MSE allowance the urban eight-breach event cannot occur, yet 83.33% of uniform draws give at least one breach. Under the low-mean-cost law this rises to 85.63%. In London 5→3 every active draw includes the last eligible week; a capped pooled fit simply stays off and beats the minimax fit on several summaries. In a new Rouen transfer the four-breach event occurs on 115/715 uniform draws and 54/315 quota draws. Neither Rouen transfer can activate the relaxed branch.
- **Two gas readings on the same heats.** A paired rank-one BOF replay uses identical labeled heat IDs for CO and CO₂. One gas reaching three affected heats and three distinct heats affected by either gas are different events. Their worst counts on the six-heat target are 6 and 9 of 15 draws; the single-output count is only 3. [Paired checks](qa/joint_bof.py) · [Results](qa/joint_bof.json)

The historical ten basic oxygen furnace heats were used in development. No new independent furnace heats, independent field trial or journal acceptance is claimed. Internal reviews here are checks by separate AI-assisted implementations within this project, not independent human peer review. All new design and paired analyses are extensions, not replacements for the [original decision](PROTOCOL.md).

## Reproduce without network access

Run from the directory containing this file. Use CPython 3.12 (tested: 3.12.16), UTF-8 and an LF checkout. Pinned NumPy 2.3.5 requires Python 3.11 or later. The integer solver needs only the Python standard library:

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

The second command checks `MANIFEST.sha256`, boundary tests, all ten original generated exhibits in a temporary directory, recovery games, four new tables and the exact sampler. The third adds independent implementations, paired BOF and fixed-prediction checks, the named-subset transform (one 128 MiB array), the quota proofs and six regenerated quota tables. Allow several minutes on a laptop. No SciPy or raw measurements are needed. Do not run with Python optimization enabled: several independent checks use assertions. A changed checksum halts verification. After editing code deliberately, `--edited` skips **only** the outer release manifest; it does not relax any result or nested supplement checks. Very small cross-platform variation is allowed for four floating columns only. Recovery summaries use rounded ten-decimal empirical gains and exact fractions for costs and counts. The LP certificates are inputs to verification, not opaque solver output: exact feasibility and objective bounds are checked separately, and optional search instructions are supplied.

To inspect a new build without modifying the release:

```sh
python -B build.py --out regenerated
python -B report.py --out regenerated
```

To typeset [paper.tex](paper.tex) from [references.bib](references.bib) and the supplied [original exhibits](results/exhibits.tex) and [new tables](recovery/exhibits.tex), run the following in a **copy** with TeX Live including amsplain, amsmath, amssymb, booktabs, geometry, xcolor and fancyhdr. A TeX installation is not required for the numerical audit.

```sh
pdflatex -no-shell-escape -halt-on-error paper.tex
bibtex paper
pdflatex -no-shell-escape -halt-on-error paper.tex
pdflatex -no-shell-escape -halt-on-error paper.tex
```

## Evidence and private-data boundary

- **Public gas-sensor panels.** [Exact raw replay and rights](evidence/README.md) includes raw-to-moment scripts, licenses, source hashes, exclusions and dates for [urban CO](https://doi.org/10.24432/C59K5F), [chamber CO](https://doi.org/10.24432/C5S302) and [network NO₂](https://doi.org/10.5281/zenodo.23482843). The London conversion is post hoc and reuses the same observations. See the attribution for the London Air Quality Network there and in §11.
- **Rouen NO₂ relocations.** Michel Bobbia and Emma Thulliez, ATMO Normandie, [Mendeley Data version 2](https://doi.org/10.17632/82dnstrd93.2), CC BY 4.0. [Source lock](stratified/ROUEN_LOCK.md) · [Scripts, download and attribution](stratified/README.md). The two estimates share a network and calendar; no independence assertion. Given both original files, run `python -B stratified/verify_round2.py --base . --rouen-raw DIR` and `python -B qa/rouen_refit.py DIR`. The latter performs a separate augmented least-squares fit and pairwise-regret intersection replay; [the recorded check](qa/rouen_refit.json) reports numerical discrepancies on the reference platform.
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
| How do caps interact with paired gases? | [All relative orders through n=7 and 58-digit paired BOF](qa/joint_bof.py), [profile and inverse illustrations](qa/joint_bof.json) |
| What do the sampling constraints cost? | [Mixed quotas](stratified/quota.py), [first relaxation](band_lottery.py), [fixed comparator](stratified/verify_fixed_lottery.py), [worst burden](hard_budget.py), [mean burden](recovery.py), [outcome-free lottery](draw_reference.py) |
| Which certificates do not rely on the optimizing program? | [Right derivatives](qa/fixed_vectors.py), [named-subset transform](qa/zeta_audit.py), [small integer geometry](stratified/verify_quota.py), [ticket allocations](qa/draw_checks.py) |
| What does the second implementation check? | [D: dual upper bounds](qa/DUAL.md), [M: monotone ceiling](qa/MONOTONE.md), [C: conditional counts](qa/CONDITIONAL.md), [R: randomized mixtures](qa/RANDOMIZED.md), [58-digit replay](qa/offline_audit.py) |

Here `draws` counts calibration subsets and `positions` counts omitted units with repetition; neither counts statistically independent experiments. `tail` counts draws with at least h breaches, `any` draws with at least one, `breaches` individual omitted losses beyond the tolerance, and `off_draws` actions equal to zero. Gains and regrets are squared-response quantities; never pool their magnitudes across gases. The software treats equal stored actions and caps as safe, stops on unequal positive-cap near-ties within 32 binary64 epsilons, and counts every positive action against a zero cap. The independent decimal replay tests the loss polynomial directly as well as by a separately computed boundary. Integer extremal counts use neither floating-point routine.

No claim of novelty for simple sampling ranks, generic dynamic programming, LP randomization or minimax regret is necessary. The claim to evaluate is the **joint attainable count for a shared fitted action with a sign-dependent cap**, and the analytical price of relaxing that cap. The reader should evaluate the mathematical argument separately from the usefulness of a particular tolerance and budget.
