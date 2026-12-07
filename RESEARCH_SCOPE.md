# Active research scope — single-topic decision (2026-12-08)

**This is the governing scope for ongoing research in this repository.** It supersedes the former three-topic manuscript plan and the earlier request to expand the certification methodology. It does not supersede the negative evidence in SCIENTIFIC_GO_NO_GO.md. No prior result is deleted or relabelled as successful.

## One active scientific question

**分布偏移下工业辅助传感信息增量预测价值的跨域反转机制与数学判据研究**

*Cross-domain reversal of incremental predictive value of auxiliary sensor information under distribution shift: mechanisms and mathematical criteria.*

For a frozen source-trained baseline b(X) and augmented predictor f(X,Z), define D=(Y-b)^2-(Y-f)^2 and Delta_d=E_d[D]. The main question is when a positive independently evaluated source gain fails to survive deployment, especially whether changing the composition of a fixed-size source training set changes the sign of target gain with the target evaluation panel held fixed. The candidate scientific contribution is an empirically testable explanation and a prospective criterion, not the generic existence of negative transfer.

Do not assert that the whole industry believes source gain guarantees target gain. Study that particular source-only deployment selection rule. Distinguish attenuation (Delta_T<Delta_S), actual harm (Delta_T<0), and reversal (Delta_S>0 and Delta_T<0). A finite-sample counterexample to a universal implication does not establish a population failure frequency. No causal instrument claim without identification.

## Disposition of all other work

| Previous topic | Status | Permitted role |
|---|---|---|
| Physical delay non-identification | FROZEN | Only the causal forecast-horizon safeguard needed for matched experiments |
| Cross-domain incremental sensor value | ACTIVE, sole topic | Phenomenon, mechanisms, mathematical explanation, independent replication |
| Sparse-label risk certification, C1–C5 and F1–F4 | FROZEN | Existing tools may be reused if necessary; no new theorems, cost-optimal sampling branches, or parallel papers |
| Stage 19–26 imperfect proxies / prevalence / audit games | ARCHIVED | No further expansion |
| Finance factor instability | METHOD SOURCE ONLY | Borrow econometric research design; not a fourth topic or separate finance paper |

Do not rewrite Manuscript V1.0 until a new scientific go/no-go review. Active research takes place on `research/auxiliary-gain-refocus`. The default branch `main` is a public entry point and historical archive; the author has authorized documentation-only synchronization of the research scope there. Do not merge unrelated research histories or change `paper-production`, `paper/v1-sci-q2-revision`, `research/stage25-bounded-channel-drift`, or the old competition repository. Retain negative findings and old proofs; no reset, force-push or deletion. The later finite-pool randomized frontier on main is preserved as a frozen research asset, not a competing active task.

## Evidence and gates

The latest refocus audit (1ac1533) explicitly chose E: no confirmed common industrial phenomenon. BOF shows an exploratory source/target reversal candidate and contradictory results under changed training splits. Training composition and size were confounded. Zenodo is same-grid measurement repeatability; Hall lacks independently verified reference and event boundaries. Mendeley injection uses the same Hall file. These facts are not resolved by renaming the topic.

Next gate: matched-size exhaustive source-subset study on existing BOF data, predeclared before running; retain all combinations, both directions, both gases, common scoring units, identical causal availability and fixed preprocessing/model grids. Hold a common source validation unit outside each comparison of training sets as well as an unchanged target panel. Separate sample-size effects. This is descriptive on the reused archive; do not present overlapping folds or frames as independent, or call it prospective. Independently acquire qualifying industrial datasets with explicit domain boundaries, a reliable reference outcome, enough independent units, and a meaningful nested sensor comparison. Report dataset eligibility before looking for negative transfer.

Next gate: one parsimonious mathematical model directly linked to source composition and residual-feature covariance; see the literature bridge. Standard ridge algebra and gain decomposition are diagnostics, not originality. A useful new criterion must outperform simple source-validation and shift-distance baselines on unseen environments under stated assumptions, or be demoted to explanation only. No source-only unconditional guarantee without assumptions linking target outcomes to source; acknowledge non-identification.

Stop or narrow if matched-size contrasts eliminate the candidate, source benefit fails to replicate, independent industrial data cannot be obtained, or close prior art already provides the same result. Do not require every domain to reverse and do not tune to find reversal. Do not claim Q2 readiness based on number of proofs or commits.

See [econometric literature and operational research path](https://github.com/zhoushuming073-cell/bof-offgas-soft-sensing/blob/65980fb3feaccace7e0a782216f7ac28fb5af3d0/docs/literature/2026-12-08_finance_forecast_instability_bridge.md). This decision establishes a single active topic, not a new empirical result.
