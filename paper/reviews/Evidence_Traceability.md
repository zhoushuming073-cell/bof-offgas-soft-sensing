# Full-Project Evidence Traceability & Reproducibility Ledger (`Manuscript V0.1`)

- **Document Role:** Independent evidence audit and claim-to-artifact traceability ledger for `Manuscript V0.1 — Research-in-Progress Edition`
- **Audit Date (UTC):** `2026-12-07`
- **Target Delivery Branch:** `paper-production` (`zhoushuming073-cell/bof-offgas-soft-sensing`)

---

## 1. Audited Repositories, Branches, and Commit Topology

All accessible branches and commit histories across both repositories were unshallowed (`286` commits in `B-APMCM`; `238` commits in `bof-offgas-soft-sensing`) and cross-audited prior to manuscript drafting:

| Repository & Branch | Head Commit SHA | Role & Relationship | Modification Policy |
| --- | --- | --- | --- |
| `zhoushuming073-cell/B-APMCM` (`main`) | `f616de9282ca580b4ab53f272dbfa165c38e37e9` | Archived 2026 APMCM Problem B submission (`Submission/main.pdf`, Q1--Q3 baseline code, LFS pointer to `Data.zip`) | **Read-only** (untouched) |
| `bof-offgas-soft-sensing` (`main`) | `f6f524c5c6e6fdef321a24e16ea078cc8a5f5063` | Main research trunk through Stage 24 (`e559cf0`), plus `main`-line Stage 25 five-action critical target-channel heterogeneity (`e8b1141..f6f524c`, including localization/sandwich proof `75b1522` and probability-feasibility constraint `a1370b6`) | **Read-only** (untouched) |
| `bof-offgas-soft-sensing` (`research/stage25-bounded-channel-drift`, PR #2) | `3da38a43db97c7ca4c3eaaba1dcf65aff4798a4f` | Diverged from `e559cf0`: defines Stage 25 as 3-stream proxy-only bounded $L_\infty$ channel drift (`1534153`), renumbers 5-action critical heterogeneity to Stage 26 with one-sided vs.\ two-sided scope audit (`46295fa`), and adds industrial assumptions memo (`3da38a4`) | **Read-only** (untouched) |
| `bof-offgas-soft-sensing` (`paper-production`) | Branched at `ab79267be049ac81c17569914c0521e55f643366` (from `3da38a4`) | Dedicated manuscript authoring, compilation, and editorial review pipeline (`paper/` directory only) | **Active delivery branch** (`paper/` only) |
| Historical merged PR #1 (`true-or-F`) | Merged at `2d630e6` (into `main` / ancestor of `e559cf0`) | Controlled falsification workspace (`FALSIFICATION_WORKSPACE.md`, `results/falsification/*`) | Inherited & audited |

---

## 2. Data Access, Provenance Overlap, and Reproducibility Tier Boundaries

### 2.1 Inaccessible Raw Binaries & Audit Gaps (Explicitly Disclosed, Never Overclaimed)

1. **Ten-heat BOF binary archive (`Data.zip`):**
   - Path in `B-APMCM`: `data/raw/official/Data.zip` (Git LFS pointer only in cloud checkout; `117,196,772` bytes; SHA-256 `cb662ce5ea17c247d0733ec8a4245fec37abf82d823a0ddc08597b300d95a727`, verified against `research_data/manifest.csv` and `research_data/ORIGINAL_DATA_ACCESS.md`).
   - **Audit status:** Raw `.xlsb` workbooks were **not** freshly re-parsed in this session. All BOF empirical figures and tables strictly report **historical audited outputs** committed in `results/claim1_real_data/`, `results/claim1_identifiability/`, `results/falsification/`, `results/claim2_matched/`, `results/claim3_redesign/`, `results/claim3_robustness/`, and `docs/data/2026-12-06_stage10_bof_measurement_architecture_audit.md`.
2. **External public dataset raw binaries:**
   - Mendeley Data (`10.17632/yghykzm4km.1`, CSV SHA-256 `b431b6116cb26e15e14275b563a35197e285348b0ed3d90090f9475c17134839`) and Zenodo (`10.5281/zenodo.14733117`, ZIP SHA-256 `925aa32cb0ae0c39267119ba7df92c3e1cf3df121ae150b5733463918c5828ca`) raw binaries are git-ignored by policy (`protocols/EXTERNAL_VALIDATION_GATE.md`).
   - **Audit status:** Analyzed strictly from committed trial/condition summary tables and JSON audits under `experiments/external_validation_round1/results/` (recorded as **historical audited external stress tests**, never as fresh raw-binary replays or BOF validations).
3. **Paywalled publisher full texts:**
   - Bibliographic entries where open-access full text was unavailable (`Han2020IIoT`, `Wu2026FlueGas`, `Xie2024OffGasForecasting`, `Chai2025CrossDomainSurvey`, `TransferSoftSensorsIECR2026`, `KattenbeltRoffel2008`, `Sandloebes2011InSitu`, `Wang1992CalibrationTransfer`, etc.) were verified via official publisher landing pages, DOIs, and abstracts, and are explicitly tagged `Abstract + Metadata Verified (Paywalled Full Text)` in `paper/references/Citation_Verification_Ledger.md`. Full theorem-level comparisons rely on open-access full texts (`An2026Decarburization`, `ChoiKimKim2026SurvivalBounds`, `Zhang2026PPRM`, `ChoGanKallus2024PEAK`, `Kossen2021ActiveTesting`, `Angelopoulos2023PPI`, `Fisch2024StratifiedPPI`, `Howard2021ConfidenceSequences`, `KoningVanMeer2026AnytimeValid`, `Ham2026SCALE`, `DegenneSerre2026OptimalRates`).
4. **Freshly executed computations in this session:**
   - `paper/figures/generate_figures.py` (executed end-to-end, exit code `0`), which freshly runs the `50,000`-trajectory Stage 4 Monte Carlo sequential dependence and misspecification stress test (`10,000` trajectories $\times$ `5` scenarios, seed `20261206`, reproducing `scripts/stage4_falsification.py` identically) and generates analytical partial-identification curves alongside visualizations of committed historical CSV/JSON results;
   - `paper/tables/generate_tables.py` (executed end-to-end, exit code `0`);
   - `paper/build/build_paper.sh` and `paper/build/build_docx.py` (`pdflatex` + `bibtex` + `pandoc` + `python-docx` + OOXML audit, exit code `0`).

### 2.2 Potential BOF Data-Provenance Overlap Disclosure

- `An2026Decarburization` (*Applied Sciences* 16(6):3059, `10.3390/app16063059`, open-access full text audited) and related studies from the same research group (`Han2020IIoT`, `Wu2026FlueGas`) describe a steelmaking converter dataset with `0.5 s` synchronous sampling, `2,048` optical channels (`300--1,100 nm`), `~1,480` samples per heat (`740 s`), cumulative oxygen consumption, and flue-gas `CO`/`CO2` across two converters (`7` heats + `6` heats).
- Our 10-heat APMCM archive contains `4` `6B` heats and `6` `6C` heats with `0.5 s` nominal sampling, `2,047` spectral channels (`339.39--1,027.96 nm`), `1,311--1,555` rows on regular heats (`775` on `6C02057`), cumulative oxygen consumption, and `CO`/`CO2`.
- **Editorial ruling enforced in §2.1 of `main.tex`:** Shared plant/instrument lineage or overlapping heats **cannot be ruled out** without raw plant hashes; published metrics in `Han2020IIoT`, `Wu2026FlueGas`, and `An2026Decarburization` are **never** cited as independent external validation of our 10-heat archive.

---

## 3. Mathematical Results Traceability Matrix

| Manuscript Item | Mathematical Statement | Proof & Originality Status | Source Files & Commit SHAs |
| --- | --- | --- | --- |
| **Proposition 1** (`prop:delay_nonid`) | Shift-convolution observational equivalence $G(t;x,\tau_1)=G(t;x_c,\tau_2)$ and two-point minimax error floor $\ge |\tau_1-\tau_2|/2$ | **Proved** (Appendix A; domain-specific adaptation of classical blind-deconvolution / Le Cam two-point non-identifiability) | `results/claim1_identifiability/VERDICT.md`, `results/claim1_identifiability/independent_simulation.json` (`3da38a4`) |
| **Proposition 2** (`prop:unlabeled_and_weight`) | Unlabeled sign non-identification ($+100$ vs.\ $-300$ under $\mathbb{P}_T^W=\mathbb{P}_S^W$) and minimax blending weight $w^\star=\mathrm{clip}(a_L/B_g,0,1)$ | **Proved** (Appendix B; squared-loss specialization of Manski / Ben-David impossibility) | `results/claim3_redesign/VERDICT.md`, `docs/theory/2026-12-06_partial_id_risk_diff.md` (`3da38a4`) |
| **Proposition 3** (`prop:fixed_trace_box`) | Sharp fixed-trace box interval $[E_L(S),E_U(S)]$, causal block max-$|h_i|$ width optimality, and exact hindsight-oracle floor $k^\star$ | **Proved** (Appendix B; exact finite-trace linear endpoint arithmetic; $k^\star$ explicitly labeled non-deployable hindsight floor) | `results/claim3_redesign/VERDICT.md`, `experiments/claim3_redesign/` (`3da38a4`) |
| **Proposition 4** (`prop:ledger_and_pps`) | Deterministic online unsettled excess-loss ledger guarantee $\sum_{j\le k} e_j \le B_k$ and disagreement-PPS randomized block Hoeffding audit | **Proved** (Appendix B; exact convex endpoint maximization + Horvitz--Thompson / Hoeffding bound) | `results/claim3_redesign/VERDICT.md`, `results/claim3_redesign/compact_audit_summary.csv` (`3da38a4`) |
| **Proposition 5** (`prop:pop_sharp_bounds`) | Sharp population squared-loss partial-identification set $[L_0,U_0]$ under conditional-mean shift envelope $|\mu_T-\mu_S|\le\eta$ | **Proved** (Appendix C; conditional-expectation attainment; paired-squared-loss parallel to survival Brier bounds in `ChoiKimKim2026SurvivalBounds`) | `docs/theory/2026-12-06_partial_id_risk_diff.md` (`Stage 1`, `3da38a4`) |
| **Theorem 1** (`thm:cost_threshold_upper`) | Stratified fixed-design upper bound and cost-weighted threshold allocation $F_c(t_c)=\gamma/2$, $S_c=\{j:z_j>t_c\sqrt{c_j}\}$ | **Proved** (Appendix C; conditional on known $\pi_j$, valid $[a_j,b_j]$, independent within-stratum draws; geometric modulus connection to `Donoho1994OptimalRecovery` disclosed) | `docs/theory/2026-12-06_stage2_supervision_thresholds.md`, `docs/theory/2026-12-06_stage3_sequential_cost_thresholds.md` (`3da38a4`) |
| **Theorem 2** (`thm:lower_and_obstruction`) | Exact fixed-subset omission barrier ($2B(S)<\gamma$ necessary) and general sequential cost lower bound $\ge c_{\mathrm{seq}}/t_c^2$ | **Proved** (Appendix C; TV two-point indistinguishability + Wald/Kaufmann KL identity on interior Bernoulli realizations) | `docs/theory/2026-12-06_stage3_sequential_cost_thresholds.md` (`3da38a4`) |
| **Theorem 3** (`thm:anytime_supermartingale`) | Capped anytime-valid Hoeffding log-supermartingale honest three-way test ($N_{\max}$ cap, Ville inequality) | **Proved** (Appendix C; conditional on independent draws & valid boxes) | `docs/theory/2026-12-06_stage3_sequential_cost_thresholds.md` (`3da38a4`) |
| **Proposition 6** (`prop:cluster_repair`) | Whole-heat cluster-average repair $G_h = T_h^{-1}\sum_t D_{h,t}$ under arbitrary within-heat serial dependence + misspecification bias bound $2\mathbb{E}_T[|h|e]$ | **Proved** (Appendix C; cluster independence + affine envelope perturbation) | `docs/theory/2026-12-06_stage4_dependence_and_misspecification_falsification.md`, `scripts/stage4_falsification.py` (`3da38a4`) |
| **Proposition 7** (`prop:unpaired_impossibility`) | Non-identification of violation-conditioned risk $\mathbb{E}_T[D\mid V=0]$ from unpaired marginal streams (Fr\'echet--Hoeffding witness $+0.80$ vs.\ $0.00$) | **Proved** (Appendix D; justifies separating Stages 10--26 binary-prevalence extensions from Manuscript V0.1) | `docs/theory/2026-12-06_stage9_joint_audit_observation_model_repair.md` (`S9-T24`, `3da38a4`) |

---

## 4. Tables and Figures Traceability Matrix

| Asset | Content Summary | Evidence Tier & Unit | Primary Source Files (`3da38a4`) | Generator Script |
| --- | --- | --- | --- | --- |
| **Table 1** (`tab1_prior_art_comparison`) | Assumption/estimand comparison across 4 prior-art streams vs.\ V0.1 | Literature audit (`47` verified BibTeX entries) | `paper/references/references.bib`, `paper/references/Citation_Verification_Ledger.md`, `docs/literature/*` | `paper/tables/generate_tables.py` |
| **Table 2** (`tab2_bof_archive_audit`) | Per-heat row counts, wavelength grids, 16-bit `65,535` clipping, zero-$\Delta\mathrm{O}_2$, clocks | Historical audit ($H=10$ heats, $13,589$ rows) | `results/claim1_real_data/data_audit_rounded.csv`, `docs/data/2026-12-06_stage10_bof_measurement_architecture_audit.md` | `paper/tables/generate_tables.py` |
| **Table 3** (`tab3_falsification_and_transfer`) | Symmetric ablation (`fusion_sym` vs.\ `prior_fpcr`), `6C02057` removal, `6B->6C` vs.\ `6C->6C`, Block-DRO V3.1 FAIL | Historical audit ($H=10$ / $9$ / $6$ target heats; $140$ zero-leakage prefix checks) | `results/falsification/exp1_summary.csv`, `results/falsification/exp3_paired_significance.csv`, `results/claim2_matched/summary_CO2_open_selected.csv`, `results/claim2_matched/clock_control_B_to_C_CO2.csv`, `results/claim3_robustness/VERDICT.md` | `paper/tables/generate_tables.py` |
| **Table 4** (`tab4_external_method_stress`) | Mendeley `9,088`-trial common-mode delay stress test + Zenodo `SET1->SET2` `303`-condition PLS/SNV & box-bound test | Historical external non-BOF methodological stress test | `experiments/external_validation_round1/results/mendeley_delay_method_summary.csv`, `zenodo_transfer_metrics.csv`, `zenodo_claim3_intervals.csv`, `zenodo_oracle_minimum_budget.csv` | `paper/tables/generate_tables.py` |
| **Table 5** (`tab5_sparse_audit_bof`) | BOF `30 s` box intervals (`0/6` certified), `92.68%` oracle floor, PPS `-66.8%` RMSE, SRSWOR `83.0%` undercoverage | Historical audit ($6$ `6C` heats / $10$ mixed heats; $1,000$ schedules/heat) | `results/claim3_redesign/compact_budget_summary.csv`, `compact_audit_summary.csv`, `compact_audit_two_summary.csv` | `paper/tables/generate_tables.py` |
| **Table 6** (`tab6_stage3_stage4_sequential`) | Stage 3 i.i.d.\ (`3,000` runs/cell) + Stage 4 dependence/misspecification/cluster repair (`10,000` runs/cell) | Historical Stage 3 + **Freshly executed** Stage 4 (`50,000` runs) | `docs/theory/2026-12-06_stage3_sequential_cost_thresholds.md`, `scripts/stage4_falsification.py`, `paper/figures/source_data/fig6a_stage4_dependence_falsification.csv` | `paper/tables/generate_tables.py` |
| **Figure 1** (`fig1_delay_nonidentifiability`) | **(a)** Two-world shift counterexample; **(b)** BOF `12/12` null flow-lag CIs; **(c)** Mendeley `9,088`-trial common-mode CCF curve | **(a,b)** Historical audit; **(c)** Historical external stress test | `results/claim1_identifiability/independent_simulation.json`, `results/claim1_real_data/within_heat_flow_regression.csv`, `experiments/external_validation_round1/results/mendeley_delay_method_summary.csv` | `paper/figures/generate_figures.py` |
| **Figure 2** (`fig2_bof_cohort_shift_and_falsification`) | **(a)** `6B` vs.\ `6C` clipping & intensity separation; **(b)** `fusion_sym` ablation; **(c)** `6B->6C` vs.\ matched `6C->6C` per heat | Historical audit ($H=10$ BOF heats) | `results/claim1_real_data/data_audit_rounded.csv`, `results/falsification/exp1_summary.csv`, `results/claim2_matched/paired_targets_A_CO2.csv`, `clock_control_B_to_C_CO2.csv` | `paper/figures/generate_figures.py` |
| **Figure 3** (`fig3_external_zenodo_transfer_and_bounds`) | **(a)** Zenodo `SET1` CV vs.\ `SET2` raw PLS collapse & SNV recovery; **(b)** `SET2` `CH4` sparse-label box bounds & `34.3%` oracle line | Historical external non-BOF stress test (`303` conditions) | `experiments/external_validation_round1/results/zenodo_transfer_metrics.csv`, `zenodo_claim3_intervals.csv`, `zenodo_oracle_minimum_budget.csv` | `paper/figures/generate_figures.py` |
| **Figure 4** (`fig4_bof_sparse_audit_and_adaptation`) | **(a)** Per-heat BOF `5 s` box bounds & oracle floors; **(b)** Uniform vs.\ PPS vs.\ SRSWOR coverage; **(c)** `8`-method delayed adaptation frontier (`0` pass) | Historical audit (`6` `6C` heats / `10` mixed heats) | `results/claim3_redesign/compact_per_heat_summary.csv`, `compact_audit_summary.csv`, `compact_audit_two_summary.csv`, `compact_adaptation.csv` | `paper/figures/generate_figures.py` |
| **Figure 5** (`fig5_structural_threshold_and_geometry`) | **(a)** Analytical sharp partial-ID wedge $[L_0(\eta),U_0(\eta)]$; **(b)** Structural modulus $F_c(t)$ & omission subset $S_h=\{1\}$ | **Freshly computed** analytical curves from Propositions 5 & Theorem 1 | `docs/theory/2026-12-06_partial_id_risk_diff.md`, `docs/theory/2026-12-06_stage3_sequential_cost_thresholds.md` | `paper/figures/generate_figures.py` |
| **Figure 6** (`fig6_sequential_dependence_falsification`) | **(a)** `50,000`-run false-certificate bar chart (`1.33%` -> `53.76%`/`93.62%` -> `1.42%` cluster repair); **(b)** Sample log-supermartingale paths | **Freshly executed** Monte Carlo simulation (`seed=20261206`) | `scripts/stage4_falsification.py`, `docs/theory/2026-12-06_stage4_dependence_and_misspecification_falsification.md` | `paper/figures/generate_figures.py` |

---

## 5. Conflict & Negative-Result Resolution Ledger

No unfavorable or conflicting result was suppressed during manuscript assembly:

1. **Competition Q3 / external note `gemini评价.pdf` hypothesis (`prior_fpcr > fusion` on $\mathrm{CO}_2$) vs.\ `results/falsification/FALSIFICATION_REPORT.md`:**
   - *Conflict:* Competition report (`B-APMCM/Submission/main.pdf`) reported `prior_fpcr` beating multimodal `fusion` (`0.6973` vs.\ `0.6783`), and `gemini评价.pdf` suggested elevating this to a headline finding *if* it survived ablation checks.
   - *Resolution:* `results/falsification/exp1_summary.csv` and `exp3_paired_significance.csv` proved the gap was caused by an asymmetric base exclusion in `model_core.py` line 52 plus leverage from anomalous heat `6C02057`. Manuscript V0.1 prominently reports this **falsification** in Abstract, §1, §6.2, Table 3, and Figure 2b.
2. **Robust and adaptive remedies for `6B -> 6C` negative transfer (V3.1 Block-DRO/SOCP, V3.2 RLS/OU, Claim 3 delayed adaptation ledgers):**
   - *Conflict:* Candidate algorithmic remedies were tested to rescue `6B -> 6C` spectral fusion.
   - *Resolution:* All failed their prespecified acceptance gates (`V3.1` source CV selected $\epsilon=0$, $R^2=-0.3422$; `V3.2` worsened final-`60 s` RMSE and shrank $\mathrm{CO}_2$ coverage from `92.57%` to `82.93%`; Claim 3 delayed ledgers suppressed fusion weight $\le 0.10$ and `0/8` methods passed both `6B->6C` safety and mixed-LOHO non-inferiority). All three negative outcomes are reported verbatim in §6.2--§6.3, Table 3, and Figure 4c.
3. **Stage 3 sequential sample complexity vs.\ BOF sample reality (Stage 4):**
   - *Conflict:* Stage 3's i.i.d.\ supermartingale bound required `~1,542--4,587` queries on the benchmark parameterization, tempting a naive practitioner to treat `0.5 s` BOF frames (`~1,400` per heat) as sequential queries.
   - *Resolution:* Stage 4 falsified frame-level sequential testing (`53.76%--93.62%` false certification under block persistence) and proved that whole-heat cluster units (`G_h`) are required (`1.42%` error), transparently exposing why `H = 10` archival heats cannot certify population deployment (§6.4, §7.2, Table 6, Figure 6).
4. **Branch divergence between `main` (`Stage 25`) and `research/stage25-bounded-channel-drift` (`Stages 25--26`):**
   - *Conflict:* Differing stage numbers and complementary mathematical caveats (`main` adds localization/global-sandwich proof and $0 \le f_T \le s_T \le 1$; `stage25` branch adds 3-stream proxy drift $\Delta^\star$ and one-sided $\delta_{\mathrm{crit}}=0.04$ vs.\ two-sided $\delta_{\mathrm{crit}}=0.02$ scope audit).
   - *Resolution:* Reconciled completely in `paper/reviews/Research_Selection_and_Open_Issues.md`, and separated cleanly from Manuscript V0.1's continuous squared-loss estimand $\Delta = \mathbb{E}_T[D]$ via Proposition 7 (`S9-T24`) and the Stage 10 BOF data audit.
