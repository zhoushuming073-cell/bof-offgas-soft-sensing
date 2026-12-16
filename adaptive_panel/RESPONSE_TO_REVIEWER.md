# Response to internal review · reference recovery, round 2

**Baseline:** [15-page manuscript, commit 2f44f87](https://github.com/zhoushuming073-cell/bof-offgas-soft-sensing/tree/2f44f87eaff8d2f8e44de8f7bf8e9ac6cd148fef/adaptive_panel). **Revision:** 26 pages; [manuscript and analytical exhibits, commit 53a47f7](https://github.com/zhoushuming073-cell/bof-offgas-soft-sensing/tree/53a47f7990f1c83b8fe4b953ee2128aae4b6bd1f/adaptive_panel). Page references below refer to this PDF (SHA-256 `65daa9b0fb3e0dcb4d9dd3e7fdcc9d02a85a8231719176e7e83dbe6ba0b0be22`). The accompanying archive adds this response, guides and checksums.

**Disposition:** Initial internal recommendation: major revision. After checking the revised proofs, computations and typeset claims, the separate reviewing agent recommends author and advisor review as a **finite-population methods study**. This is an internal, AI-assisted exchange. No external reviewer, advisor or journal has endorsed the work. It is not an independent validation of a furnace model.

## 1. What information does the design actually have?

**Concern.** The earlier presentation put all moments behind the reference reveal. A sharpness example that can freely rescale the prediction difference need not give a sharp bound at the observed predictions.

**Revision, pp. 2–4, 21.** The paired-record mask and fixed predictions are explicit inputs. Their mean squared difference Q is known before labeling, unlike the reference-dependent moments A and B. Theorem 1 now holds with every actual prediction vector fixed and Q positive, including one record per unit. A single set of references realizes the entire claimed array for all samples, ranks and thresholds at the chosen allowance. At zero tolerance the adverse tie is treated separately. The construction does not promise realistic cap separation, measurable resolution or arbitrary bounded-label support. Appendix B gives an obstruction to transferring the one-record, every-word conclusion to the pooled selector.

**Verification.** `qa/fixed_vectors.py` computes active right derivatives using fractions, not the production fit: 4,662 zero-tolerance and 42,624 positive-tolerance comparisons over an unequal-Q six-unit example. These are checks of the construction, not a replacement for its proof.

## 2. Separate the contribution from earlier laws and algorithms

**Concern.** The fixed-rank distribution, random sampling with discards, batch dynamic programming and the inspection LP all have close precedents.

**Revision, pp. 2, 5–6, 17, 20–24.** The paper claims neither ordinary order statistics nor generic dynamic programming or minimax regret. [Gärtner and Welzl, Theorem 4.1 and Lemma 3.4](https://doi.org/10.1007/s00454-001-0006-2) cover the regular nondegenerate count law and a route to the two-list upper bound. Section 10.2 gives a direct proof and establishes joint attainment with the fitted actions. Appendix C.1 supplies a seven-unit example violating LP-type locality on the same ground set; it does not exclude auxiliary reductions. [Romao et al.](https://proceedings.mlr.press/v144/romao21a.html) analyze a scenario-program cascade; [Lee et al.](https://doi.org/10.1214/26-AOS2678) use ordered-score recursions. The point here is that a single interleaving of signs and caps must account for all subsets under a fitted and then clipped action. The first-relaxation price is stated for a specific monotone class.

The rank-one cost game in Appendix D.1 **is a specialization of [Aslam, Popa and Rivest, §12](https://www.usenix.org/legacy/event/evt08/tech/full_papers/aslam/aslam_html/)** with unit capacities, threshold h and sample size k. The link from the fitted-action event to the audit game, restrictions on admissible laws, and checkable numerical certificates are distinguished from the LP itself. Priority beyond these comparisons remains a question for human review.

**Verification.** `qa/fixed_vectors.py` checks the three breach sets in the locality example. `qa/tables_audit.py` checks 840 map certificates and 1,088 other calculations using 635,759 inequalities. `evidence/marginal_price.py` and `qa/marginal_crosscheck.py` exercise the first-relaxation formula separately. The Lee journal metadata were checked against [Crossref](https://api.crossref.org/works/10.1214/26-AOS2678); the analytical version examined is [arXiv v5](https://arxiv.org/abs/2409.13990v5).

## 3. Keep the null result and invert the decision

**Concern.** The primary threshold was chosen for feasibility and can never be reached on the primary measured archive. The rank sum is not a measure of utility.

**Revision, pp. 6–8, 12, 19.** The selected rule stays at fixed rank one. The least relaxation from 17.13% to 32.20% refers to positive, nondecreasing deterministic rank tables at positive tolerance, not all policies. The post hoc unrestricted deterministic check retains only 16 on/off-or-rank-one maps out of 625 at the illustrative limit. At fixed 20% risk and n=24, preventing at least h=1, 2, 4 or 8 breaches under uniform rank-one sampling requires at least 20, 13, 8 or 4 labels respectively. Only four measured weeks could breach at the primary allowance. An observed zero for eight is structural; it does not show a useful adaptive effect. The observed chance of any breach is 8,855/10,626.

**Verification.** `results/design.json`, `results/rank_two_atoms.csv` and `qa/fixed_vectors.py` distinguish the locked choice, the later policy search and the inverse calculation. No threshold or fitted model was replaced to produce a favorable result.

## 4. Change the draw law, not just the data split

**Concern.** An unstructured random draw can omit a whole period. A chronological selection is not the same probability experiment.

**Revision, pp. 8–11, 22, 24.** Theorem 4 proves the uniform minimax value over sampling laws for the fixed table, with a separate uniqueness argument only under stated hypotheses. For two halves of 12 weeks and a two-plus-two draw the first relaxation has sharp count 2,156/4,356, compared with 3,422/10,626 for simple random sampling. Fixed rank one gives 784/4,356 versus 1,820/10,626. A mixed quota design must use a common maximizing panel. Adding independently maximized tails is justified for the fixed-quota rank-one special case, not generally. The deterministic prefix is reported as one split, not a certified chance.

**Verification.** `stratified/verify_round2.py` checks the overlay against pinned inputs. The supplement records 648 performance rows, 120 sign-composition rows, 24 cost rows, 1,416 empirical ≤ known-composition ≤ unrestricted comparisons, and small integer geometry checks. The separate reviewer also compared quota witnesses by a reverse recurrence and re-evaluated empirical summaries using quadratic intersections.

## 5. Four weeks are not a fixed number of records

**Concern.** A workload cap and an average cost target are different. A solution inside a restricted probability family must not be sold as globally optimal.

**Revision, pp. 13, 19, 23–24.** With the same rank-one, n=24, k=4, h=8 and 20% limit, 646 rows is the smallest ceiling **only for uniform sampling over all affordable draws**. An unequal law can guarantee a ceiling of 573, while a rational adversary rules out 572. The expected-cost optimum lies in [552.14966655, 552.14966794] without a mandatory cap and [554.57949648, 554.57949651] under the 573 ceiling. The separate minimax-risk witness at 573 has mean 556.59; it is not the mean-cost optimum. Under the low-mean law, a lower inclusion probability for week 19 raises measured any-breach frequency to 85.63%, although the expected number of breaches falls. These are record counts, not financial savings.

The post hoc two-band comparison controls the same 1/3 risk and uses uniform draws conditional on each band count. Fixed rank one costs 520.47 records versus 579.66 for the relaxed table. This is a cost comparison, not dominance in empirical gain or any-breach risk. The relaxed table remains infeasible at the primary 1/5 limit.

**Verification.** `recovery/README.md` explains the integer certificates. `qa/zeta_audit.py` checks named draws and adversarial sets directly with a 2²⁴-entry transform, independently of the group-count matrix. `qa/draw_checks.py` checks the outcome-free integer sampler, including tickets above 2⁵³. `stratified/verify_lottery.py` and `stratified/verify_fixed_lottery.py` check the restricted comparison. Solver success is not used as a proof of any reported inequality.

## 6. Report when simpler policies win; add a source with a nonzero tail

**Concern.** The original examples were not evidence of future performance, and evaluation should include unfavorable simple comparators.

**Revision, pp. 10–16.** Raw London 5→3 requires the last eligible week for every active draw. The capped pooled selector stays off on all 3,876 draws and beats the capped minimax selector in gain, breach count and average maximum regret. In 3→5 it gives 935 rather than 966 of 5,985 draws at the seven-breach threshold but has slightly larger maximum regret on average. The timing caveat refers to a reported PM₂.₅ displacement, not a measured NO₂ lag. The voltage conversion is a sensitivity exercise, not independent replication.

The added [Rouen source, version 2](https://doi.org/10.17632/82dnstrd93.2) has same-device moves in opposite directions, not independent plants. ASE4 has an impossible four-breach event. ASE12 reaches it on 115/715 uniform and 54/315 quota draws, below limits of 126/715 and 60/315. Neither device can activate the extra rank. Both directions are retained.

**Verification.** `qa/offline_audit.py` checks 1,508 base performance summaries with a separate decimal solver. Both original Rouen CSVs were hash-checked and processed by the research implementation and an independent augmented least-squares reconstruction in `qa/rouen_refit.py`. Maximum absolute discrepancy in the moment tables was below 6.36 × 10⁻¹⁰. The optional raw check needs the source CSVs; offline verification uses the released derived moments.

## 7. Return to the furnace without calling ten old heats new

**Concern.** Recovery reveals both gas references for the same furnace heat. Marginal guarantees do not automatically control combined losses.

**Revision, pp. 16–18.** Proposition 6 and Table 8 distinguish either individual count reaching the threshold from the number of distinct affected heats. At n=6, k=2, h=3 the sharp single-gas count is 3/15, the either-gas bound is 6/15 and the distinct-heat bound is 9/15. Observed individual events are disjoint, producing 5/15 for either. At n=4, h=2 the two observed joint endpoints differ, 1/6 versus 2/6. The upper law varies references freely, with no joint physical constraint. Neither target has a nonvacuous 20% guarantee for distinct affected heats. The ten-heat illustration is not a sample-size recommendation.

**Verification.** `qa/joint_bof.py` checks matched IDs and record counts, direct 58-digit loss comparisons, 1,187,962 relative-order tail cells through seven units, 480 geometric draws and exact assignments at the historical adverse totals. The supplemental flag `known_d_sufficient_condition_met` is sufficient only. The separate maxima are computed, not inferred from the flag.

## 8. Reproducibility and remaining decisions

Run `python -B verify.py --audit` from the extracted directory after installing the pinned dependencies. The command checks release hashes; reconstructs the original ten result files in temporary storage; checks recovery games, typeset tables and the sampler; and runs the independent and quota checks. The Python 3.11 minimum for the NumPy pin is reflected in the two corrected importer headers. The first-round core code, input moments, historical summaries and original result tables were not refitted or changed. `DEVIATIONS.md` separates internal design notes from post hoc analyses.

**Not resolved by computation:** human review of the proofs, applications and priority; a meaningful operational tolerance and workload model; permission to share derivatives and stable access to allowed inputs; actual independent, synchronized furnace data if the application is to support steelmaking claims; author approvals, contributions, disclosures and venue fit. No submission or public release has been made.
