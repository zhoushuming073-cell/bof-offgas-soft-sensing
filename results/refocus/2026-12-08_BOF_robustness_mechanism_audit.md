# BOF within-archive robustness and controlled mechanism audit — 2026-12-08

Protocol committed before execution: 68523cbaedb5dec28e66d8d4f6030d6f1622bfc0. Retrospective on the same ten heats; external G1 B0 unchanged. No target-dependent tuning, new external data, synthetic data, frozen theory, or manuscript rewrite. All results descriptive conditional on the finite archive and specified learners; robustness means explicit perturbation stability, not a confidence statement.

## Actual execution and reproducibility
Reconstructed 12,449 causal scoring origins from the original Data.zip (SHA256 cb662ce5ea17c247d0733ec8a4245fec37abf82d823a0ddc08597b300d95a727). Existing numeric reader verified first three complete rows per heat against pyxlsb. Python 3.13.5, NumPy 2.3.5, pandas 2.2.3, SciPy 1.17.0, sklearn 1.8.0, numba 0.65.1. 30-second forecast, equal 596/612 source rows per heat in BC/CB. Refit unique subsets, all omitted source heats and opposite-domain targets, 9,120 unique per-heat scores. No cache reused. Original strict equal-row 440 groups/3240 comparisons, 1524 eligible, 159 global switches, 156 local, 3 separations reproduced. 90,000 per-heat controlled score rows, all 30 ordered anchor/validation pairs, six compositions each, five representations, two gases, two clipping regimes, five comparisons. D=2A-Q checked for every score. Original historic tolerance 1e-8 and each composition's own 1%/5% baseline MSE margins retained; not the new external protocol's scale-aware strict tolerance. No claim of independent third-party replay or data rights clearance.

Full local bundle BOF_Robustness_Audit.zip SHA256 31536cd64a13665e500a8f1deb314f546ff2f2161971cbe7160a6c7f2187882a. Includes archive_reader.py, run.py, analyze.py, joint.py, all unit/pair/group outputs and logs. SHA256 run.py 718d23faff48064157694ad46f75bbe2444285b3f698526f10fe9bdb44c90293; analyze.py ef4af1af69d2fd08d9e885e1270deb9a86d51171b973c677ec544b04c682d5c3; joint.py 0892076462f6f779bf1d76faca878c14dedffad7755e46d71017df8123108197; reader d6b1c4bd6cfce1de2b13a6de7f96fc1dea9c6fc9d972a4c2ae254c8904bfb961. Run in fresh directory: python run.py /path/to/Data.zip; python analyze.py; python joint.py. Unit outputs SHA256 full f6e7076a46c9ecc2ff25ead365459de2a8a646e9c171d6b435846fc19fde37ab, controlled f3779e58d5f755cd474222d0b3f9ef2c0688c5d7c7e4acc911276ea63f2634ff. The bundle contains scores, not original raw data.

## A. Full refit, fixed source validation, target influence

|source validation units|training k|groups|comparisons|strict switch|strict separation|all target omissions switch|all source omissions switch|
|---:|---:|---:|---:|---:|---:|---:|---:|
|1|2 (BC+CB)|200|1440|67|2|43|NA|
|1|3 (CB)|120|1200|55|1|37|NA|
|1|4 (CB)|120|600|37|0|20|NA|
|2|2 (CB)|300|1800|123|0|76|66|
|2|3 (CB)|300|1200|74|0|51|43|
|3|2 (CB)|400|1200|93|0|47|40|

k3 with two source validation heats has K=4 (complete graph); k2 with three source validation heats has K=3 (complete graph); separation impossible by design, so zero here cannot be evidence against mechanism. BC with two source validation heats leaves only one k2 composition and is excluded from switch tests. Only 300 two-validation k2 groups have noncomplete graph and are pertinent to strict separation challenge. This change also reduces candidate pool from five to four, so absence of separation cannot be attributed uniquely to source validation averaging.

For original 440 groups: 159/137/81 switches at 0/1/5% margins; 100/93/44 survive every single target omission, and 98/91/43 preserve at least one same oriented endpoint pair. Original 1179 reversals: 986 remain negative under every single target omission; 664 negative on every target heat individually. 766 have A_T<=0, 413 have positive alignment but excessive energy; fixed half correction rescues 228 (all positive-alignment). These are conditional retrospective score diagnostics, not probabilities or deployment recommendations. 43 of 220 matched model-setting groups switch under both PLS and Ridge, 25 under both after all target omissions (not necessarily the same endpoints). BC only two switching groups, Ridge raw/grid CO; CB PLS 66 and Ridge 91. Three strict separations all CB PLS. Two survive all target omissions with same endpoints at strict and 1% margins; none of 2 at 5% survives all omissions. Two-validation k2 has one 5% apparent separation but source graph connected via neutral target vertices, not genuine strict source barrier.

Post-protocol additional descriptive joint deletion analysis (joint.py; no refits or outcome-tuned parameters): two source validation units, full panel plus either one source dropped crossed with full target plus each target dropped; 15 scenarios/group. Require same positive/negative endpoints in every scenario. Stronger check both source heats individually qualified and all four target heats individually opposite signs for two fixed compositions.

|k|margin|switch|every joint deletion scenario switch|same pair in all scenarios|all individual heats|
|---:|---:|---:|---:|---:|---:|
|2|0|123|37|36|10|
|2|1%|98|35|33|6|
|2|5%|70|13|13|4|
|3|0|74|24|23|6|
|3|1%|61|19|19|6|
|3|5%|34|6|6|0|

Thus strong finite-panel existence of ordinary composition-driven switches even at 5% (four k2 groups), not an independent frequency estimate. No strict source barrier under two-source k2 validation. 5% is internal sensitivity, not economic significance.

## B. Matched fixed-map controlled residual ridge
CB only. Shared anchor g trained on one source heat and fixed within group; all representations fitted on anchor only. Two additional heats (1224 rows) fit residual corrections. Fixed X and Z representations; average-loss lambda=.3, penalized explicit constant, primary no clipping and sensitivity clipped [0,100]. No target information in training. Same supervised row budget for X-only vs XZ residual correction; different feature dimension is the intended intervention. g vs Z alone uses additional labels relative to g, is diagnostic not matched primary. Common moment uses extra candidate covariates (no extra labels), not fair deployable competitor. Do not claim causal hardware effect.

|unclipped contrast|groups|source eligible comparisons|reversals|switch groups|same endpoints all target omissions|strict separation|
|---|---:|---:|---:|---:|---:|---:|
|g+X vs g+XZ (matched)|300|956|771|102|65|0|
|g vs g+Z|300|921|660|94|64|0|
|g vs g+XZ|300|1047|626|106|90|0|
|g vs g+Z common moment|300|876|645|76|53|0|
|g vs g+X (negative control, deduplicated prep)|60|229|48|18|12|0|

X-only contrast is exactly repeated over 5 prep variants; deduplicate (all other table rows retain representation conditions, which are correlated). Matched contrast 102/300 strict switches, 66 survive all target omissions; each of six anchors exhibits switches (8,30,15,24,10,15). Clipping: 985 eligible, 783 reversals, 112 switches, 72 all-target-omission switches, 71 same endpoints, zero strict separations. Unclipped matched contrast has two 1% source barriers and one 5% apparent separation without source barrier; none survive all target omissions. At strict threshold, no separation across all five controlled comparisons. Does not prove fixed map prevents separation for PLS or every algorithm. In unclipped matched contrast 581/771 reversals have A_T<=0; 190 amplitude-only, 70 rescued by half correction. Clipped 595/783 A_T<=0, 98 rescued. Confirms ordinary reversal can occur without refitting the anchor and fixed representation; correction on X alone also reverses, so not uniquely spectral or a causal sensor pathology.

Moment intervention g+Z actual vs common M_bar, same first moment v_C, unclipped: 1800 paired records, 197 source sign changes, 220 target sign changes, 800 both source-eligible; 51 reverse->retain vs 58 retain->reverse. Strict switching groups 94->76, still present. Clipped: 201 source and 276 target sign changes, 884 both source-eligible, 69 reverse->retain vs 82 retain->reverse; switches 111->94. Thus training second-moment variation can matter but is neither necessary nor a uniformly beneficial explanation; varying residual cross-moment alone under fixed common matrix can suffice for switching. No need to infer new mathematics beyond standard ridge algebra. Complete controlled grid refutes a simple claim that eliminating matrix heterogeneity eliminates reversal in this design.

## C. Evidence tier and final verdict
1. Reproducible archive facts: ordinary source-beneficial target switches at fixed rows and fit settings; exact risk decomposition; strict graph counterexamples in historical single-validation PLS; original counts reproduced from raw.
2. Strong within-archive stability: same-pair sign patterns under source/target joint deletion and even every individual heat, including four 5% groups with noncomplete K=4 graph. Ordinary switches across both model families and fixed-map residual learner; not uniform across direction/prep/anchor. Not independent evidence because all reuse ten heats.
3. Conditional mechanism: residual direction and energy account algebraically for observed loss; common-moment intervention alters both signs but does not remove ordinary switching; fixed anchor alone does not remove switching. These identify algorithmic dependencies under intervention, not physical causation. No single necessary mechanism established, no source-only predictor.
4. Weak/descriptive: strict local-global separation occurs only in three original PLS settings, two stable to target deletion at strict threshold, none at 5%; absent in noncomplete two-validation groups and all fixed-map strict groups. Not an independently replicated or engineering-relevant core finding. Prior decision study found no clear actual decision benefit over strong baselines. No pooled frame-level or composition-level significance tests.
5. NO-GO Q2, G1 independent production verification remains B0. G2 partial controlled mechanism, not originality or identified universal cause. Ordinary reversal is the strongest finite-archive finding; demote local-global separation to a boundary case unless independent evidence rehabilitates it. Stop adding ad hoc BOF searches to chase separations. No alteration to prespecified external gates, no main/frozen/competition repo changes.
