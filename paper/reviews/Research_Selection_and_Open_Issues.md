# Full-Project Scientific Audit, Mainline Selection Rationale, and Pre-Submission Open Issues (`Manuscript V0.1`)

- **Review Role:** Independent Senior Research Auditor, Statistical Peer Reviewer, and Academic Editor
- **Reviewed Artifact:** `paper/manuscript/main.tex` (`Manuscript V0.1 — Research-in-Progress Edition`)
- **Audited Scope:** Whole-project Git history across `zhoushuming073-cell/B-APMCM` (`main@f616de9`, 286 commits) and `zhoushuming073-cell/bof-offgas-soft-sensing` (`main@f6f524c`, `research/stage25-bounded-channel-drift@3da38a4`, `paper-production@ab79267`, 238 commits, Stages 1--26)
- **Review Date (UTC):** `2026-12-07`

---

## 1. Executive Peer-Review Verdict & SCI Q2 Maturity Assessment

**Current Maturity Verdict:** *Strong, transparent, and mathematically disciplined Research-in-Progress manuscript (`V0.1`), suitable for internal co-author review, metallurgical collaborator sign-off, and preprint preparation, **not yet ready for direct SCI Q2 journal submission** without completing prospective plant validation and nuisance-estimation gates.*

### Why Manuscript V0.1 Has Genuine Publication Potential
1. **Coherent Scientific Question:** Rather than presenting another black-box converter-flame regression model claiming high retrospective $R^2$, Manuscript V0.1 addresses a concrete, practically consequential failure chain in delayed industrial soft sensing: *(i) apparent cross-correlation lag does not identify physical duct transport delay $\to$ (ii) evaluation must occur at a fixed causal publication horizon along an intrinsic process coordinate (cumulative oxygen) $\to$ (iii) frozen auxiliary spectral models suffer severe cross-cohort negative transfer under wavelength/ADC-clipping shifts that source-only CV and DRO fail to catch $\to$ (iv) certifying whether spectral fusion helps or hurts under sparse verification requires partial-identification bounds and whole-heat cluster units rather than correlated $0.5\,\mathrm{s}$ frames.*
2. **Exemplary Falsification Culture:** Self-falsifying an earlier positive competition result (`prior_fpcr > fusion` on $\mathrm{CO}_2$, traced to line 52 of `model_core.py` and single-heat leverage from `6C02057`), reporting negative verdicts on source-selected Block-DRO/SOCP (`V3.1`, $\epsilon=0$), RLS/OU filtering (`V3.2`), and worst-case online adaptation ledgers (`0/8` passing), and demonstrating `53.76%--93.62%` sequential false certification under within-batch dependence give the paper substantially greater credibility than selective positive-only reporting.

### Why Manuscript V0.1 Does Not Yet Claim SCI Q2 Acceptance Readiness
1. **Ten-Heat Single-Archive Ceiling ($H = 10$):** All BOF empirical analyses derive from `4` `6B` heats and `6` `6C` heats (`13,589` rows) iteratively reused across competition and post-competition audits, with undocumented gas units, missing wall-clock timestamps on `6C02057`, unconfirmed data-publication rights, and unresolved potential hardware/heat overlap with published converter-mouth spectroscopy studies (`Han2020IIoT`, `Wu2026FlueGas`, `An2026Decarburization`).
2. **Conditional Theoretical Scope:** Theorems 1--3 establish clean, sharp results *conditional* on known target stratum masses $\pi_j$, valid prespecified shift envelopes $[a_j,b_j]$, and independent sampling units. Bridging from synthetic `4,612`-cluster sequential simulations to a realistic `30--50`-heat steelmaking trial requires finite-sample joint confidence budgeting for estimated $(\hat{\pi}_j, \hat{\mu}_S)$ and tighter physical or calibration priors than raw `[0, 100]` outcome boxes.

---

## 2. Full-Project Audit & Mainline Selection / Splitting Decisions

Across the competition repository and all 26 stages of the research repository, six distinct clusters of work were audited and triaged into **three dispositions**: (I) **Main Manuscript V0.1 (Line A)**, (II) **Candidate Paper #2 (Line B — Standalone Theoretical/Methodological Manuscript)**, and (III) **Archived Background / Falsified Exploratory Work**.

### 2.1 Disposition Summary Table

| Project Component | Source Location & Commits | Scientific Assessment | Disposition |
| --- | --- | --- | --- |
| **Claim 1:** Shift-convolution delay non-identifiability, BOF stage-adjusted flow-lag regressions, Mendeley `9,088`-trial common-mode CCF stress test | `results/claim1_identifiability/`, `results/claim1_real_data/`, `experiments/external_validation_round1/` (`3da38a4`) | Mathematically sound domain framing; cleanly justifies fixed causal horizon $t_{\mathrm{pub}} = t_{\mathrm{det}} - d$ without overclaiming a new general deconvolution theorem | **Included in V0.1 (§3.2, §6.1, Prop. 1, Fig. 1)** |
| **Falsification Exps 1--4 & Claim 2:** Symmetric base ablation (`fusion_sym`), `pref` decomposition & cohort-stratified permutations, `6C02057` removal, `6B->6C` vs.\ matched `6C->6C`, Zenodo `SET1->SET2`, V3.1 DRO & V3.2 RLS/OU negative verdicts | `results/falsification/`, `results/claim2_matched/`, `results/claim3_robustness/` (`2d630e6`, `3da38a4`) | Strongest empirical contribution in the repository; decisive code-level falsification + controlled isolation of cross-cohort spectral negative transfer | **Included in V0.1 (§5.1, §6.2, Tabs. 2--4, Figs. 2--3)** |
| **Claim 3 Redesign (Regime I):** Fixed-trace sharp box bounds, exact hindsight-oracle floor (`92.68%` median), disagreement-PPS block audit (`-66.8%` RMSE), SRSWOR undercoverage (`83.0%`), worst-case excess-loss ledger | `results/claim3_redesign/`, `experiments/claim3_redesign/` (`3da38a4`) | Exact finite-trace algebra and honest diagnostic comparison of deterministic vs.\ randomized sparse verification on realized BOF/Zenodo traces | **Included in V0.1 (§4.1, §6.3, Props. 2--4, Tab. 5, Fig. 4)** |
| **Stages 1--4 (Regime II):** Population sharp squared-loss partial ID, cost-weighted threshold law $F_c(t_c)=\gamma/2$, fixed-subset barrier $2B(S)<\gamma$, capped anytime supermartingale, `50,000`-run dependence/misspecification stress test & whole-heat cluster repair | `docs/theory/2026-12-06_partial_id_risk_diff.md`, `stage2..stage4*.md`, `scripts/stage4_falsification.py` (`3da38a4`) | Directly shares the exact paired squared-loss estimand $\Delta = \mathbb{E}_T[D]$ with Claims 2--3; provides the theoretical core and explains why whole heats are the independent unit | **Included in V0.1 (§4.2--§4.4, §6.4, Prop. 5--6, Thms. 1--3, Tab. 6, Figs. 5--6)** |
| **Competition Q1 Optical Denoising & Q3 Asymmetric Baseline Claim** | `B-APMCM/Submission/main.pdf` (`f616de9`), `gemini评价.pdf` | Q1 3-step despiking/Savitzky--Golay smoothing is standard engineering preprocessing; Q3 `prior_fpcr > fusion` claim was falsified as a code-asymmetry + single-heat artifact | **Q1 condensed to 1-sentence method detail; Q3 included strictly as a falsified artifact** |
| **Stages 5--9 & Stages 10--26 (Line B):** Endogenous joint violation audits, unpaired non-identification (`S9-T24`), BOF architecture gate (`BLOCKED`), and 3-/4-/5-action bounded-purity anchor + imperfect-proxy latent-prevalence game under channel drift | `docs/theory/2026-12-06_stage5..stage26*.md` (`main@f6f524c` & `stage25@3da38a4`) | Substantive sequential-information-theory programme, **but addresses a different estimand** ($q = \mathbb{P}_T(V=1) < q_0$ via binary proxy $G$) and is empirically **blocked** on the BOF archive | **Split out as Candidate Paper #2** (summarized as scope boundary in V0.1 §7.3 & Appendix D, Prop. 7) |

### 2.2 Why Stages 10--26 Must Not Be Artificially Stitched Into Manuscript V0.1

The task instructions explicitly warned:
> *"Stage 25--26 的有界纯度锚定群体、不完美代理测量、潜在事件概率认证和成本最优信息博弈，并不自动等价于原始预测风险差问题。只有建立明确且严格的数学映射后，才能把相关结果作为同一主线的理论贡献。否则应独立处理，不得为了显示数学深度而强行拼接。"*

Our mathematical and data audit confirms **three strict obstructions** to merging Stages 19--26 into the main BOF off-gas soft-sensing manuscript:
1. **Non-equivalent statistical estimands:** Manuscript V0.1 certifies the continuous paired squared-error contrast $\Delta = \mathbb{E}_T[(Y - b(X))^2 - (Y - f(X,S))^2] \in \mathbb{R}$. Stages 19--26 certify whether the prevalence of a binary latent event satisfies $q = \mathbb{P}_T(V = 1) < q_0$ using noisy binary classifications $G \in \{0, 1\}$. Even if $V = \mathbb{I}\{\text{sensor corruption}\}$ were defined, $q < q_0$ does not determine the sign of $\Delta = (1-q)\mathbb{E}_T[D\mid V=0] + q\,\mathbb{E}_T[D\mid V=1]$ without simultaneous bounds on both conditional expectations.
2. **Unpaired non-identification (`S9-T24` / Proposition 7):** Observing marginal target risk draws $D$ and separate marginal failure audits $V$ on distinct timestamps leaves the joint coupling $(D, V)$ unidentified across Fr\'echet--Hoeffding bounds (yielding conditional risk spans as wide as $[0.00, +0.80]$ under identical marginals).
3. **Empirical absence of required measurement channels in the BOF archive (`Stage 10 BLOCKED`):** Auditing all 10 `.xlsb` workbooks (`docs/data/2026-12-06_stage10_bof_measurement_architecture_audit.md`) established that the BOF archive has **no** general ground-truth structural-violation channel $V$ (only a narrow 16-bit `65,535` ADC saturation indicator $V^{\mathrm{sat}}$ active in `92 / 13,589` rows), **no** same-scale optical calibration reference $C$, and **no** negative/positive bounded-purity anchor cohorts ($A_-, A_+$). Presenting 5-action bounded-purity anchor theorems in a BOF soft-sensing paper with zero BOF anchor data would violate journal coherence and invite immediate desk or reviewer rejection.

---

## 3. Branch-Divergence Reconciliation & Roadmap for Candidate Paper #2 (Line B)

### 3.1 Exact Reconciliation of `main` vs.\ `research/stage25-bounded-channel-drift`

Both branches share exact history through **Stage 24** (`e559cf0`, four-action anchor adjudication under zero target-channel drift) and then diverge along complementary paths:

| Dimension | `main` (`e8b1141..f6f524c`, 5 commits post-`e559cf0`) | `research/stage25-bounded-channel-drift` (`1534153..3da38a4`, 3 commits post-`e559cf0`) | Synthesis Required for Candidate Paper #2 |
| --- | --- | --- | --- |
| **Stage 25 Definition** | *5-Action Critical Target-Channel Heterogeneity* (`e8b1141`): target sensitivity/FPR shift by $\delta$ relative to anchors ($|s_T - s_A| \le \delta$, $|f_T - f_A| \le \delta$ or one-sided degradation), adding action $a_5 = (V,G)$ on target $T$ at cost $c_{\mathrm{cal},T}$ | *3-Stream Proxy-Only Bounded $L_\infty$ Channel Drift* (`1534153`): actions $\{G\text{ on }A_-, G\text{ on }A_+, G\text{ on }T\}$ without paired $(V,G)$ adjudication; derives closed-form critical drift radius $\Delta^\star$ and 3-variable perspective-LP minimax oracle | Present **3-stream proxy-only drift ($\Delta^\star$)** as Section 3 baseline, **4-action zero-drift anchor adjudication** (Stage 24) as Section 4, and **5-action target paired calibration** as Section 5 |
| **Stage 26 Definition** | Not numbered separately on `main` | Renumbers the 5-action critical heterogeneity analysis to **Stage 26** (`46295fa`) | Adopt unified numbering (3-action $\to$ 4-action $\to$ 5-action) without internal stage labels |
| **Critical Drift Threshold ($\delta_{\mathrm{crit}}$) Scope Audit** | Uses benchmark $\delta_{\mathrm{crit}} = 0.04$ without distinguishing one-sided degradation vs.\ two-sided symmetric box | **Crucial correction (`46295fa`):** Proves $\delta_{\mathrm{crit}} = 0.04$ holds *only* under **one-sided channel degradation** ($s_T \in [s_A-\delta, s_A]$, $f_T \in [f_A, f_A+\delta]$); under **two-sided symmetric drift** ($s_T \in [s_A-\delta, s_A+\delta]$, $f_T \in [f_A-\delta, f_A+\delta]$), feasible $(q=0.145, s_T=0.84, f_T=0.18)$ matches $p_T = 0.2757$, halving the threshold to $\delta_{\mathrm{crit}}^{\mathrm{two\text{-}sided}} = 0.02$! | **Must enforce `stage25` branch's one-sided vs.\ two-sided theorem split**; claiming $\delta_{\mathrm{crit}} = 0.04$ for symmetric two-sided boxes is mathematically false |
| **Target Probability-Box Feasibility** | **Crucial correction (`a1370b6`, `f6f524c`):** Explicitly enforces $0 \le f_T \le s_T \le 1$ in nonlinear boundary verification scripts (`stage25_critical_target_heterogeneity_check.py`) | Does not include `a1370b6`'s explicit $0 \le f_T \le s_T \le 1$ clipping guard in the nonlinear check | **Must merge `main`'s $0 \le f_T \le s_T \le 1$ domain constraint** into all 5-action theorems and solvers |
| **Global Asymptotic Optimality Proof** | **Unique asset (`75b1522`):** `docs/theory/2026-12-07_stage25_global_asymptotic_optimality_proof.md` proves a **Localization Lemma** and **Conditional Global Asymptotic Sandwich Theorem** reducing global KL infima near $\delta = \delta_{\mathrm{crit}}$ to the local Fisher-information saddle QP ($K_{\mathrm{loc}} \approx 1.4314481421$) | Treats $K_{\mathrm{loc}} \approx 1.4314481421$ strictly as a floating-point KKT numerical candidate (residual $\sim 1.75 \times 10^{-16}$) without the global localization proof | Combine `main`'s localization/sandwich proof with `stage25`'s one-sided/two-sided feasible set, **and** verify the finite-dimensional Fisher-QP value via rigorous interval arithmetic / exact rational KKT multipliers rather than IEEE-754 floats |

### 3.2 Requirements Before Drafting Candidate Paper #2
1. **Closest prior art to beat/differentiate explicitly:** `Obradovic2024ImperfectReference` (*JASA* 2024), `Cox2025WeakIdBounds` (*QE* 2025), `Ham2026SCALE` (`arXiv:2603.10912`), `Skiredj2026PartiallyIdentifiedTickets` (`arXiv:2603.22553`), and `DegenneSerre2026OptimalRates` (`arXiv:2612.05673`, which already solves asymptotic sequential allocation across general smooth hypothesis spaces via subgradient games, meaning Paper #2's novelty must rest on *closed-form regime phase transitions* $\Delta^\star$, $\delta_{\mathrm{crit}}^{\mathrm{one\text{-}sided}}$, $\delta_{\mathrm{crit}}^{\mathrm{two\text{-}sided}}$ and finite-time stopping rules rather than claiming the general KL saddle game itself is new).
2. **Real empirical application:** Pair Line B with a real quality-control, medical/industrial screening, or fault-detection benchmark that naturally provides bounded-purity negative/positive anchor cohorts and expensive gold adjudication $(V, G)$.

---

## 4. Mandatory Blocking Gates Before Formal SCI Q2 Submission of Manuscript V0.1

Before removing the `Manuscript V0.1 — Research-in-Progress Edition` banner or submitting `main.tex` to an external journal, the following four gates must be satisfied on a research branch and selectively synced to `paper-production`:

### Gate G1 — Prospective Multi-Campaign BOF Plant Validation & Data Governance
- Acquire **30--50 independent new BOF heats** spanning at least two operating campaigns or converter maintenance cycles (with **3--5 initial target heats quarantined** if used for spectrometer wavelength alignment or radiometric gain transfer).
- Obtain **written plant data-ownership and publication authorization** confirming whether any heats in the 10-heat competition archive overlap with converter datasets in `Han2020IIoT`, `Wu2026FlueGas`, or `An2026Decarburization`.

### Gate G2 — Physical Metrology, Optical Gain Control, and Clock Synchronization
- Record explicit physical analyzer units (`% vol` dry/wet vs.\ `Nm^3/h` off-gas flow), calibrated off-gas flowmeter/pitot logs, and analyzer step-response $T_{90}$ sheets.
- Record spectrometer integration times, dark-current frames, wavelength calibration mercury-argon lamp lines, and neutral-density filter states so 16-bit `65,535` ADC saturation is either eliminated optically or logged as an independent hardware flag.
- Enforce hardware-synchronized PLC and spectrometer UTC/monotonic timestamps to eliminate fifth-heat (`6C02057`) frame-drop clock ambiguity.

### Gate G3 — Statistical Nuisance Budgeting & Head-to-Head Sequential Baselines
- Extend Theorems 1 and 3 from known target stratum weights $\pi_j$ and known $\mu_S(w)$ to a **joint finite-sample confidence budget** $(\alpha_{\pi} + \alpha_{\mu} + \alpha_D \le \alpha)$ accounting for empirical target covariate estimation $\hat{\pi}_j$ across finite target heats and source regression uncertainty $\hat{\mu}_S$.
- Benchmark the whole-heat cluster supermartingale empirically on multi-campaign heat data against **PEAK** (`ChoGanKallus2024PEAK`), **Prediction-Powered Risk Monitoring** (`Zhang2026PPRM`), and **Active Testing** (`Kossen2021ActiveTesting`) under matched verification budgets.
- Test physics-informed bounded-variation / Lipschitz off-gas rate constraints alongside `[0, 100]` outcome boxes to determine whether fixed-trace certification budgets can be reduced below the `92.68%` box-only oracle floor without sacrificing coverage when assumptions hold.

### Gate G4 — Pre-Submission Editorial & Bibliographic Sign-Off
- Populate verified human author names, affiliations, ORCIDs, funding grant numbers, and CRediT author contribution statements in `paper/manuscript/main.tex`.
- Replace the two truncated author lists flagged in `paper/references/Citation_Verification_Ledger.md` (`Guo2025Reblowing` and `TransferSoftSensorsIECR2026`) with complete author lists from publisher RIS/BibTeX exports, and perform full-text verification of any paywalled secondary citations retained in final claims.
