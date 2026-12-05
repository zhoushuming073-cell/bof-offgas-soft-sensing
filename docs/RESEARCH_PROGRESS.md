# Research progress

Last updated: 2026-12-06

## Stage 1 — Cross-device incremental-risk partial identification
- Defined the target estimand as the paired risk difference between two frozen predictors.
- Established non-identification from source data and unlabeled target features without restrictions on target conditional labels.
- Derived sharp squared-loss population bounds under physical support and a bounded conditional-mean shift.
- Added a stratified finite-sample confidence construction with simultaneous coverage under independent representative labels.
- Status: conditional theory complete; source/target estimation uncertainty, temporal dependence and empirical BOF validation remain open.
- Main note: [stratified risk certification](theory/2026-12-06_stratified_risk_certification.md).

## Stage 2 — Minimax supervision complexity
- Derived a sequential KL information lower bound for any adaptive stratum-sampling policy.
- Solved the fixed-budget subset allocation within the Hoeffding procedure family by a scalar threshold equation.
- In a centered bounded-observation submodel, constructed a least-favourable pair and proved matching minimax rates.
- Constructed a sequential likelihood-ratio test attaining the asymptotic leading constant in that submodel.
- Distinguished separated binary testing from honest three-way certification; recorded the stricter sufficient condition for the latter.
- Status: T5–T8 proved under explicit assumptions; not a general result for asymmetric boxes, temporal dependence, misspecified transfer constraints or unequal costs. Novelty and BOF applicability not established.
- Main note: [minimax supervision theory](theory/2026-12-06_minimax_label_budget.md).
- Formalization commit: [8073946](https://github.com/zhoushuming073-cell/bof-offgas-soft-sensing/commit/8073946d95e5db7f2ee15fdc4f5ba0104ff70b60).

## Stage 3 — Honest certification and unequal costs
- T9–T13: full-class false-certificate control, threshold F(t)=gamma/2, conditional lower bound, capped anytime-valid three-way decision, cost-sensitive allocation and calibrated structural-envelope guarantee.
- T14–T18: exact fixed-subset structural-width obstruction for asymmetric boxes; anytime-valid three-action confidence sequence with finite-cap power conditions; continuous cost-aware width allocation; additive and violation-mass transfer robustness; beta-mixing confidence bounds and joint cost/time design.
- Reproduced the prior 3,000-trajectory T11 stress table independently; separate Stage 4 audit reports 10,000-trajectory dependence and invalid-box stresses. These are simulations, not BOF validation.
- [Stage 3 base note](theory/2026-12-06_honest_risk_certification.md), [Stage 3 extensions](theory/2026-12-06_stage3_robust_temporal_extensions.md).
- Status: conditional results only. T14's necessity needs endpoint-realizable laws; T15's union-bound CS is a conservative baseline; T16 optimizes a Hoeffding proxy, not all sequential policies; T17 needs a defensible slack or violation-mass cap; T18 needs a known beta-mixing envelope or independent heat-level units. No general minimax or empirical BOF claim.

## Stage 4 — Falsification and feasibility audit
- Identified exact weighted-box modulus interpretation of threshold; standalone theoretical novelty downgraded. Full equivalence audit incomplete.
- Inspected uploaded BOF, industrial hall, and flame data. Ten BOF heats are historical development observations, not independent external replication.
- 50000 simulated trajectories: repeated-block dependence and false structural bounds cause severe false certification. Heat-level repair requires independent representative heats.
- Exploratory source-only ridge benchmark on flame SET1/SET2: gain +.0025571 versus -.0036605; not BOF validation and no device-causal claim.
- [Audit](theory/2026-12-06_stage4_falsification_audit.md), [script](../scripts/stage4_falsification.py).
- Decision: REVISE. Focus on physically supported structural restrictions, prospective independent heats, established method comparisons and robust calibration. If external BOF data unavailable, narrow or stop BOF-specific claims.

## Stage 5 — Endogenous structural trust and minimum joint cost
- T14: coupling obstruction to skipping unverified decision-relevant strata. T15: anytime structural failure alarms and finite audit power, with explicit exploration coverage conditions.
- T16–T17: full-class honest joint risk/structure certification; KL max-min information rate, equivalent semi-infinite allocation LP, and information reuse cost comparison.
- T18: split pilot calibration plus joint fixed-look testing attains the minimax leading constant in the compact independent Bernoulli model at a specified high-power limit. Fixed-beta expected-cost caveat recorded.
- Executed three-stratum numerical optimization: risk-only coefficient 2215.47, audit-only 2523.13, joint 2772.80, approximately 41.5% reuse saving relative to separate procedures. Pointwise asymptotic coefficients, not measured BOF costs or global numerical minimax optimum.
- [Theory note](theory/2026-12-06_stage5_endogenous_structural_trust.md) ([4737f11](https://github.com/zhoushuming073-cell/bof-offgas-soft-sensing/commit/4737f11235f26389066e793dffd2e8cb239e21f8)); [numerical solver](../scripts/stage5_joint_information_cost.py).
- Status: conditional proofs and numerical sanity check only. Independent representative target labels, known masses/costs and defensible broad parameter bounds unverified for BOF. Established controlled-sensing and active-inference literature is close. Next investigate decision-relevant violations and finite-budget comparison, not compulsory verification of all coordinates regardless of utility.

### Stage 5 supplement — Split-stream calibration and randomized audit
- S5C-T14–S5C-T15: independent calibration confidence, randomized per-stratum violation audits, and contamination-mixture structural intervals.
- S5C-T16: honest positive/negative/abstain certification using audit-inflated intervals and independent risk labels.
- S5C-T17: cost-adjusted subset threshold based on audited interval widths; S5C-T18: cube-root calibration/audit allocation for a planned structural width.
- S5C-T19: explicit three-cost optimization over calibration, audit and full-label certification; S5C-T20: information lower bound for detecting a violation-rate increase.
- This is a conservative disjoint-stream alternative, not a replacement for canonical Stage 5's shared-label joint-information design. It assumes an exact gold-standard violation flag and a calibration observable with a validated mean equation. No BOF validation.
- S5C-T21: proved weak cost dominance when full risk labels also return audit flags (and, conditionally, calibration observables); pooled marginal confidence bounds remain valid by union bound if risk labels are fresh after subset selection. In the toy example, reusing about 173 H3 audit flags saves only 0.0173 at the hypothetical audit unit cost, because most audit cost lies in omitted strata.
- S5C-T22: generalized the information lower-bound LP to acquisition actions and joint measurement bundles. Split streams and shared-label designs are special cases; joint channels must use their joint KL, not summed marginal KL unless conditionally independent. Finite-alphabet attainability is conditional on the existing pilot/confirmatory regularity assumptions.
- Action-bundle LP numerical check: separate-action coefficient 23.21446; a cost-.8 joint bundle reduced it to 17.55900 (24.36%) in a synthetic independent-channel example; at bundle cost 1.06 the LP reverted to separate actions. This is a toy information-cost comparison, not BOF evidence.
- [Action-bundle solver](../scripts/stage5_action_bundle_lp.py), [results](../results/stage5_action_bundle_lp/README.md). Commits: [287ed15](https://github.com/zhoushuming073-cell/bof-offgas-soft-sensing/commit/287ed15ccb6707e3b27a033e5858b64aab621223), [0748502](https://github.com/zhoushuming073-cell/bof-offgas-soft-sensing/commit/07485027b35f5c51e910c3834fc1d722289cd60a), [f116839](https://github.com/zhoushuming073-cell/bof-offgas-soft-sensing/commit/f1168394b4cdfec096259d154d771471f48b76e4).
- Latest supplement commits: [6e6fa4e](https://github.com/zhoushuming073-cell/bof-offgas-soft-sensing/commit/6e6fa4ec19be233b9a1891ea38e54fc10cb73cd6), [3c21d8c](https://github.com/zhoushuming073-cell/bof-offgas-soft-sensing/commit/3c21d8c7985c28bb3a89ac0732a1cf5a63b3ca42).
- [Finite-sample simulation](../scripts/stage5_split_stream_validation.py), [results](../results/stage5_split_stream_validation/README.md). Commits: [9e46735](https://github.com/zhoushuming073-cell/bof-offgas-soft-sensing/commit/9e46735782b5e9f9e48db06f1d07d1d0de9c92df), [5938b1b](https://github.com/zhoushuming073-cell/bof-offgas-soft-sensing/commit/5938b1b270a45f8d11a16a393b95afe458479671), [9213a18](https://github.com/zhoushuming073-cell/bof-offgas-soft-sensing/commit/9213a1863c9a921fa9ac41e0b2aea767c20084b8), [6e6fa4e](https://github.com/zhoushuming073-cell/bof-offgas-soft-sensing/commit/6e6fa4ec19be233b9a1891ea38e54fc10cb73cd6).
- [Split-stream theory note](theory/2026-12-06_stage5_randomized_audit_joint_cost.md). Commits: [5e64892](https://github.com/zhoushuming073-cell/bof-offgas-soft-sensing/commit/5e64892a1eea894e41c9322619ab1dad597fe82e), [db66918](https://github.com/zhoushuming073-cell/bof-offgas-soft-sensing/commit/db669183f3ea17cdefc066b8b09e0c924df8fc07).
- Next: implement and test coverage/power; compare its total cost against shared-label reuse before selecting a paper's main method.

- Reproducible split-stream validation: 5,000 synthetic runs per null/positive/negative world. Null false certificate 3/5,000; correct margin certification 4,999/5,000 in each direction. All three strata audited; only one selected for full labels. Hypothetical cheap-proxy scenario gave 32.8% saving versus direct-label Hoeffding upper bound; saving vanishes if proxy costs approach full-label costs.
- [Simulation script](../scripts/stage5_split_stream_validation.py), [results](../results/stage5_split_stream_validation/README.md). This is a separate-stream synthetic check, not BOF validation.
## Stage 6 — Decision-relevant structural audit and minimum safe decision cost
- S6-T19–T23: directional weighted damage, exact union-of-halfspaces representation, KL cost lower bound and allocation program, audit redundancy criterion and covering identity, and matching high-power asymptotic minimax coefficient under the compact independent Bernoulli model.
- Fixed-subset fiber criterion distinguishes defensible omission from unsupported trust. Sign-only certification remains the least demanding decision objective; directional damage tolerance adds an explicit separate guarantee.
- Executed synthetic three-stratum numerical optimization: risk-only coefficient 2215.47, full audit 2772.80, directional audit at kappa=.005 2251.48, at .008 approximately 2215.47. Very small tolerance can cost more than full audit. S6-T22 proves redundancy at .015 and .02, not the numerical equality at .008. No numerical global worst-case supremum evaluated.
- Verified covering identity against direct LP on 200 random boxes, maximum discrepancy 2.22e-16. Not empirical coverage or BOF validation.
- [Theory note](theory/2026-12-06_stage6_decision_relevant_audit.md) ([8e49858](https://github.com/zhoushuming073-cell/bof-offgas-soft-sensing/commit/8e4985886e88455b9e69cbd4cd2bbad2570b5260)); [numerical script](../scripts/stage6_decision_audit.py).
- Stage-qualified theorem IDs used because Stage 3 extensions and Stage 5 both use T14–T18. No prior notes overwritten. Current-mean damage is not future physical drift; external tolerance justification, representative independent heats, and novelty audit remain necessary. Next: finite-sample anytime-valid dynamic certification and same-objective benchmark comparisons.

## Stage 7 — Entry result (after Stage 6 checkpoint)
- S7-P1: common beta-mixture likelihood confidence process controls any false directional certificate over all adaptive sampling times, with reuse of pilot/audit labels and no split of alpha between directions. Exact finite-sample correction recorded.
- Forced randomized audits with rate t^(-a), 0<a<1, imply eventual correct certification with probability >=1-alpha for strictly safe interior-model worlds; finite-cap power and sequential expected-cost optimality remain open.
- [Entry note](theory/2026-12-06_stage7_anytime_entry.md) (193df3cd0f928f9c3d07ca5e2aaf38a8627ed314). Preliminary proof only; no new simulation or empirical claim. Next implement clipped empirical KL projection and compare identical decision objectives at fixed caps.

### Stage 7 — Matched-objective finite-sample falsification
- Executed 11,200 synthetic algorithm paths (7 parameter worlds, 8 evidence/design combinations, 200 paired replications each), plus 600 fine-grid reruns. All primary methods use the same directional null, alpha=.05, cap=4000, and check interval 50. Native sign/full tasks reported separately. Beta mixture versus original PEAK averaged capital with matched sampling rules; conservative dual/grid bound, not exact continuous projection. Directional/full allocation uses local Gaussian design proxy, not exact KL optimal design.
- Results: mixture dynamic moderate positive 84.5% correct vs uniform 34.5%, risk-directed 85%; favourable shift all 100%, mean costs 573.5 vs 916.5 vs 575, PEAK dynamic 1037.25. Adverse-but-safe: mixture dynamic 6.5%, risk-directed 3%, PEAK dynamic 15%; no universal advantage. Fine-grid check preserved ranking in selected comparisons. All methods abstain at risk null, audit boundary and weak effect. Observed false certificates zero per 200-run cell, not uniform empirical validation.
- Finite-cap lower bound: at weak effect .015, a valid zero-risk alternative gives >=5719 labels for 95% power and alpha=.05; cap 4000 upper power 78.77%. Actual zero power still leaves a large efficiency gap.
- [Theory and results](theory/2026-12-06_stage7_finite_sample_falsification.md) ([da6b042](https://github.com/zhoushuming073-cell/bof-offgas-soft-sensing/commit/da6b042a0e8477157990d27beb3c0268111ab5a9)); [benchmark code](../scripts/stage7_finite_sample.py); [grid sensitivity code](../scripts/stage7_grid_check.py). Full raw outputs reproducible locally; no real industrial data. Reject universal efficiency claims; next test exact KL allocation/projection, multiple power-cost caps and seeds, bounded non-Bernoulli observations and independent heat-block design, without changing the safety objective after outcomes.

## Stage 8 — Finite-sample efficiency optimization (fixed certification objective)
- No new theorem system or safety-objective changes. Replaced grid mixture stopping projection by continuous KL dual lower bound; added Jeffreys mixture comparator and halfspace-directed predictable likelihood factors with explicit null expectation normalization. Global alpha=.05 via directional alpha/2; established safe-testing machinery, not a generic novelty claim.
- Continuous KL allocation with 5% total exploration, cutting-plane LP, target relative gap .5%, numerical diagnostics and Gaussian fallback. Verified 120 projections independently and checked null expected factors by linear programming; maximum objective difference 4.70e-13, maximum normalized expectation .999999999999. 15,582 allocation solves and 1,944 fallbacks, mean gap .355%; boundary gaps can be much larger.
- Two seeds, 160 independent replicates per world, seven unchanged worlds, six budget slices, eight method variants = 8,960 correlated method-level paths. At cap 4000, KL directed vs uniform Beta correct counts: moderate 159 vs 149; favourable 160 vs 160; adverse 116 vs 37; negative 159 vs 147; weak 22 vs 0. Capped mean cost reductions 45.7%, 26.9%, 28.7%, 44.1%, 6.4% respectively. Jeffreys not better here. KL allocation alone shows a modest adverse-world gain; Gaussian remains economical default. PEAK matched Gaussian histories included, but its conservative grid remains a comparison limitation.
- At cap 12000, directed weak effect only 95/160 correct; adverse 160/160. Directed false certificates 2/160 at zero risk and 1/160 at audit boundary, for both designs. Other cells zero observed errors; finite simulations do not prove uniform error control. No empirical BOF validation. Prioritize physical tolerance justification, bounded non-Bernoulli and independent heat-block validation, weak-effect power, and novelty audit; avoid adding new theorem systems.
- [Stage 8 derivation, results and reproducibility](theory/2026-12-06_stage8_finite_sample_efficiency.md) ([62b252c](https://github.com/zhoushuming073-cell/bof-offgas-soft-sensing/commit/62b252c307ac9cceb23c8913d0c887ea13170f12)); [simulation](../scripts/stage8_efficiency.py), [numerical check](../scripts/stage8_numerical_check.py), [matched PEAK](../scripts/stage8_peak_matched.py). Raw CSV/NPZ outputs separately delivered; regenerate with recorded commands.

## Session closeout — 2026-12-06
- [Stages 1–8 consolidated research checkpoint](theory/2026-12-06_session_closeout_stages_1_8.md), commit 171a127b3dee21254cb83d720a11417a51010ac5. All stage notes and core scripts read back at the Stage 8 commit; key numerical outputs checked locally. This is an archive/verification checkpoint, not a new research stage.
- Stage 7 local CSV was incomplete (72/168 rows); reconstructed all 168 rows from the complete 56-array NPZ, matching the original full CSV SHA-256 exactly. Stage 8 complete results, frontier and diagnostics CSV hashes match documented values. Raw outputs are local artifacts, not all committed; reproduction scripts and result summaries are in the repository.
- Decision: REVISE AND CONTINUE. Freeze theoretical expansion; prioritize independent BOF heats, physical tolerance/units and sampling assumptions, bounded-loss/heat-block validation, weak-effect power, fair PEAK comparisons and theorem-level originality audit. No claim of submission readiness.


## Stage 9 — Common joint-observation model and acquisition-scheme comparison
- Defined one finite-alphabet joint target law P(C,V,Z), with D reconstructed from Z, and three acquisition restrictions: separate C/V/D; separate C plus paired V/D risk labels; V audit plus full C/V/D bundle.
- S9-T24: proved unpaired one-dimensional marginals cannot certify a structural restriction involving E[D|V=0] when an alternative preserves all three marginals but changes V-D dependence. Adaptive allocation cannot overcome this observational equivalence.
- S9-T25: derived joint-KL chain-rule decompositions and data-processing inequalities; demonstrated joint KL is not the sum of marginal KLs.
- S9-T26: placed all schemes in one action-level change-of-measure LP. S9-T27: gave a finite-alphabet fixed-look GLR/type-count construction attaining the leading coefficient under compactness, separation and independent representative sampling.
- Synthetic one-stratum finite-alternative LP: disjoint C/V/D infeasible; C plus paired VD coefficient 45.3972; CVD bundle coefficient 37.1269 at hypothetical cost .20 (18.22% below paired design). Bundle break-even cost .24455. Exact only for the three specified alternatives; continuous nulls add constraints. No BOF evidence.
- Joint-law counterexample: Q2 preserves all univariate C,V,D marginals but changes conditional risk mean mu0 from .50 to .90; unpaired scheme has zero KL against Q2, while paired VD KL is .11199.
- [Theory](theory/2026-12-06_stage9_joint_observation_cost.md), [solver](../scripts/stage9_joint_observation_comparison.py), [results](../results/stage9_joint_observation_comparison/README.md).
- Status: conditional mathematical comparison and synthetic sanity check. Need actual measurement-architecture mapping, paired-heat V/D availability, calibration scale validation, misclassification analysis, independent heat/campaign sampling, and measured marginal costs before industrial claims. This is an application of established KL/change-of-measure and finite-type machinery, not a new general information-theoretic paradigm.


## Stage 10 — Imperfect audit labels (2026-12-06)
- Derived nondifferential channel inversion and sharp latent cell-mass boxes under differential misclassification envelopes. Closed-form necessary/sufficient population safety over the box; conditional fixed-look confidence-polytope proof.
- Explicit safe/unsafe latent worlds have identical observed (C,W,D) laws. In 10,000 synthetic replicates at n=1e6, treating W as exact V certified 9,984 times, all false in the unsafe world; the robust unknown-channel method abstained in every replicate. Extreme n and narrow synthetic tolerance are not BOF recommendations.
- Checked 900 random linear objectives against independent latent-cell LPs, maximum discrepancy 2.22e-16. General finite-sample LP not implemented yet; simulation uses the special nondifferential fixed-look Hoeffding procedure.
- Molinari (2008) establishes misclassification partial identification; do not claim basic inversion or box bounds as new general theory. Stage 9 V-only redundancy is not generic at unequal costs (see Stage 10 correction).
- [Theory](theory/2026-12-06_stage10_imperfect_structural_audit.md), [script](../scripts/stage10_noisy_audit.py). Theory commit c16cf0e8eed56cff8d74bf1efd8923455eb9a7be; code commit ac7e8b3c3c152e3514bc855d4196596c2d2d8160.
- Decision: REVISE AND CONTINUE; not submission-ready for SCI Q2. Next gate: calibrated audit definition and independent validation labels; same-objective proxy/gold-standard cost frontier and full confidence-LP benchmark. No claim of industrial evidence or verified novelty.


## Stage 10 — BOF measurement-architecture audit
- Inspected all ten uploaded heat workbooks after conversion for inspection. Total 13,589 rows, 2,047 spectral channels plus cumulative oxygen consumption, CO2 and CO, with consecutive within-heat sequence and no missingness in the three process/target columns.
- Identified two non-identical wavelength-grid families: 6B heats 340.535–1,027.963 (median step .3385), 6C heats 339.390–1,023.303 (median step .3370). Their cause/device identity is not documented.
- Within-heat lag-one correlations are very high: CO .998–1.000, CO2 .994–1.000, cumulative oxygen consumption about 1.000. Rows are not independent; whole heat is the minimum defensible split unit, with only ten clusters.
- No explicit general structural-failure label V or validated same-scale calibration reference C is present. An exact narrow ADC-saturation proxy V_sat is derivable (14,805 clipped cells across 92 rows/eight heats); with frozen predictors and held-out CO, it can form a paired V_sat/D audit for saturation-conditioned risk only. This makes Scheme II conditionally feasible for that narrow event, not a broad physical-failure claim. Scheme III remains blocked by absent C and unverified physical synchronization. Existing repository timebase scenarios and 6C02057 timestamp ambiguity remain unresolved.
- Conclusion: full C/V/D structural-audit certification is BLOCKED by measurement architecture. Data can support heat-held-out CO soft-sensing experiments, but not the full Stage 9 structural-validity claim. Indoor-fire and Zenodo flame files are different domains and cannot supply BOF V/C labels.
- Existing Claim 2/3 analyses and unresolved-issues audit were reviewed to avoid duplicating same-ten-heat experiments. Uploaded Data.zip SHA-256 matches the corrected archive pinned in the repo. Whole-heat validation remains mandatory; only ten clusters.
- [Measurement audit](data/2026-12-06_stage10_bof_measurement_architecture_audit.md). Raw user data were not uploaded to GitHub. No BOF performance experiment run in this audit. Supplement commit [40aeb14](https://github.com/zhoushuming073-cell/bof-offgas-soft-sensing/commit/40aeb147357beeed3967e157939741904ca5f4f8).


## Stage 11 — Selective gold-standard verification and irreducible information cost
- S11-T1–T7: sharp population decision fiber; stopped KL lower bound with arrival constraints; continuous-null cost-rate optimization; universal likelihood anytime error control; pilot-based high-power first-order attainability; exact free-proxy limit; single-null scalar KL-ball characterization. Conditional finite-alphabet model with exact gold standard, known calibration/tolerance, independent representative units, and compact interior probabilities.
- Full continuous-null cutting-plane optimization, all nine relative numerical gaps <0.03%. At c0=.2 and extra verification cost 1, cost coefficients selective 185.09, optimal random 222.20, full 449.09; proxy-only impossible. Complete free-proxy union coefficient [36.571419,36.577450]. Synthetic costs only.
- Consolidated oracle fixed-look comparison (1200 paths, 100 per cell): budget1000 correct selective/random/full 13/4/0; budget3000 92/89/32; one common near-boundary null 0/100 each. Initial slow solver timed out; complete fast rerun changed random-good at budget1000 from 5 to 4, all else unchanged. No claim of statistically significant selective advantage over random, learned-pilot performance, hard-cap performance or industrial cost saving.
- Prior literature: misclassification partial identification, optimal two-phase validation, controlled sensing, universal inference, PEAK. Selective verification and general safe testing already known. T6/T7 need theorem-level originality audit; PEAK matched-objective empirical comparison not yet done.
- [Theory and results](theory/2026-12-06_stage11_selective_gold_cost.md); [solver](../scripts/stage11_selective_gold_cost.py). Commits 8ec3380, d183dbf, f3d197b. Decision: REVISE AND CONTINUE. Next learn design on independent pilot with cost counted, audit actual availability of D before V and gold-standard mechanism, test multiple nulls, hard caps and bounded continuous data; no claim of Q2 readiness.
