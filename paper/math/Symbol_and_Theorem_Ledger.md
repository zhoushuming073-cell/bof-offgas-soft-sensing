# Mathematical Symbol and Theorem Ledger — Manuscript V0.1

**Scope:** Unified mathematical notation, assumptions, formal statements, proof statuses, and repository traceability for Manuscript V0.1 (*Certifying the Incremental Predictive Value of Auxiliary Optical Spectroscopy in Delayed Off-Gas Soft Sensing Under Cross-Cohort Shift and Sparse Verification*).

---

## 1. Unified Notation Table

| Symbol | Domain / Definition | Physical or Statistical Meaning |
| --- | --- | --- |
| $h \in \{1,\dots,H\}$ | Heat (batch) index ($H=10$ in archival BOF data: $4$ in `6B`, $6$ in `6C`) | Primary independent experimental cluster unit |
| $t_{\mathrm{det}}, t_{\mathrm{pub}}$ | $t_{\mathrm{pub}} = t_{\mathrm{det}} - d$ ($d > 0$ forecast lead horizon, s) | Analyzer target timestamp and causal forecast publication timestamp |
| $O_h(t), \hat{q}_h(t)$ | $O_h(t) = O_h(0) + \int_0^t \hat{q}_h(u)\,du$, $\hat{q}_h(u) \ge 0$ | Cumulative lance oxygen consumption and nonnegative B-spline flow reconstruction |
| $\tau_{\mathrm{tr}}, \tau_{\mathrm{rxn}}, \hat{\tau}_{\mathrm{CCF}}$ | $\tau_{\mathrm{tr}}, \tau_{\mathrm{rxn}} \ge 0$ (s) | Pure physical duct transport delay, latent reaction/mixing delay, and empirical CCF peak lag |
| $K(u)$ | Causal mixing/analyzer impulse-response kernel ($u \ge 0$, $\int_0^\infty K(u)\,du = 1$) | Hood/duct dispersion and gas-analyzer response operator |
| $X, S, W$ | $W = (X, S) \in \mathcal{X} \times \mathcal{S}$ | Primary process covariates ($X$, e.g., cumulative $\mathrm{O}_2$ state) and auxiliary optical spectral features ($S \in \mathbb{R}^{2047}$) |
| $Y$ | $Y \in [a(W), b(W)] \subset \mathbb{R}$ (or finite-trace conditional box $[L, U]$) | Recorded off-gas analyzer outcome ($\mathrm{CO}_2$ or $\mathrm{CO}$, in recorded channel units) |
| $b(X), f(W)$ | Frozen measurable predictors trained solely on source-domain heats | Process-only baseline predictor $b(X)$ and spectrally augmented fusion predictor $f(X,S)$ |
| $h(W), c(W)$ | $h(W) = f(W) - b(X)$, $c(W) = \frac{1}{2}(f(W) + b(X))$ | Pointwise predictor disagreement and midpoint |
| $D$ | $D = (Y - b(X))^2 - (Y - f(W))^2 = 2h(W)(Y - c(W))$ | Paired squared-loss contrast ($D > 0$ means fusion $f$ has lower squared error than baseline $b$) |
| $\Delta_{\mathrm{tr}}$ | $\Delta_{\mathrm{tr}} = \frac{1}{N}\sum_{i=1}^N D_i$ (note: Claim 3 scripts define excess loss $-D_i = (f_i-y_i)^2 - (b_i-y_i)^2$) | Realized finite-trace paired risk gain over $N$ published timestamps (sign convention harmonized explicitly in §3.4) |
| $\Delta$ | $\Delta = \mathbb{E}_T[D] = \sum_{j=1}^K \pi_j \theta_j$ | Target-population expected paired squared-loss gain across future independent heats |
| $\mu_S(w), \mu_T(w), \eta(w)$ | $\mu_J(w) = \mathbb{E}_J[Y \mid W=w]$, $\|\mu_T(w)-\mu_S(w)\| \le \eta(w)$ | Source/target conditional outcome means and sensitivity shift envelope |
| $H_1,\dots,H_K$; $\pi_j$ | Partition of $\mathcal{W}$ with $\pi_j = \mathbb{P}_T(W \in H_j) > 0$, $\sum_{j=1}^K \pi_j = 1$ | Prespecified covariate / disagreement strata and target stratum masses |
| $\theta_j \in [a_j, b_j]$ | $m_j = \frac{a_j+b_j}{2}$, $s_j = \frac{b_j-a_j}{2}$ | Stratum conditional risk-gain mean, structural midpoint, and structural uncertainty radius |
| $r_j, d_j, w_j, z_j$ | $D \mid H_j \in [d_j - r_j/2, d_j + r_j/2]$, $w_j = \pi_j r_j$, $z_j = s_j / r_j$ | Individual paired-loss range width/midpoint, range-weighted mass, and normalized structural uncertainty |
| $c_j > 0$ | Positive scalar cost per representative target label in stratum $j$ | Stratum-specific verification / assay acquisition cost |
| $A(S), A_c(S), B(S)$ | $A(S)=\sum_{j\in S} w_j$, $A_c(S)=\sum_{j\in S} w_j\sqrt{c_j}$, $B(S)=\sum_{j\notin S}\pi_j s_j$ | Sampled active range mass, cost-weighted active mass, and omitted-stratum worst-case structural bias |
| $\gamma > 0$; $\alpha, \beta \in (0, 1/2)$ | Practical risk-gain margin $\gamma$; false-certificate level $\alpha$; power target $1-\beta$ | Decision parameters for honest three-way certification $d \in \{-1, 0, +1\}$ |
| $F_c(t), t_c, t_h, t^\star$ | $F_c(t) = \sum_{j=1}^K w_j \min(z_j, t\sqrt{c_j})$; $F_c(t_c) = \gamma/2$ | Weighted-box modulus defining active sampling set $S_c = \{j: z_j > t_c\sqrt{c_j}\}$ |

---

## 2. Formal Results, Epistemic Status, and Source Traceability

| Manuscript Label | Mathematical Content | Epistemic Status | Repository Source & Commit (`paper-production` base `3da38a4` / `main` `f6f524c`) |
| --- | --- | --- | --- |
| **Proposition 1** | Shift-convolution observational equivalence $(x,\tau) \sim (x_c,\tau+c)$ and minimax two-point pure-delay error bound $\ge |\tau_1-\tau_2|/2$ | **Proved conditional proposition** (elementary specialization of blind-deconvolution / unknown-input delay non-identifiability) | `results/claim1_identifiability/VERDICT.md`; `experiments/claim1_identifiability/verify_claim1.cjs` (`3da38a4`) |
| **Proposition 2** | Unlabeled sign non-identification of $\Delta = \mathbb{E}_T[D]$ and minimax excess-risk blending weight $w^\star = \mathrm{clip}(a_L/B_g, 0, 1)$ | **Proved conditional proposition** (specialization of domain-adaptation impossibility, Ben-David et al., 2010) | `docs/theory/2026-12-06_incremental_risk_identification.md`; `results/claim3_redesign/VERDICT.md` §1 (`3da38a4`) |
| **Proposition 3** | Sharp fixed-trace deterministic box identification interval $[D_L(S), D_U(S)]$, causal block max-$\|h_i\|$ width minimization, and exact hindsight-oracle minimum query floor $k^\star$ | **Proved exact finite-trace algebraic identity** (conditional on $Y_i \in [L, U]$) | `results/claim3_redesign/VERDICT.md` §4; `experiments/claim3_redesign/budget.py` (`3da38a4`) |
| **Proposition 4** | Deterministic cumulative excess-loss ledger bound $\le B_k$ and design-unbiased disagreement-PPS randomized block audit ($p_i \propto \|h_i\|$) | **Proved finite-sequence inductive bound & finite-population design result** | `results/claim3_redesign/VERDICT.md` §2, §5; `experiments/claim3_redesign/{validate.py,audit.py}` (`3da38a4`) |
| **Proposition 5** | Sharp population squared-loss partial-identification bounds $[L_0, U_0]$ under conditional-mean shift $\|\mu_T-\mu_S\|\le\eta$ and support $[a,b]$ | **Proved conditional population identification result** (Stage 1 `T2`) | `docs/theory/2026-12-06_stratified_risk_certification.md` (`3da38a4`) |
| **Theorem 1** | Honest three-way fixed-budget upper bound and cost-weighted structural-threshold allocation $F_c(t_c)=\gamma/2$ | **Proved conditional theorem** (Stage 3 `T9`, `T12`; modulus interpretation audited against Donoho, 1994 in Stage 4) | `docs/theory/2026-12-06_honest_risk_certification.md` (`3da38a4`) |
| **Theorem 2** | Matching stopped-KL supervision-cost lower bound $\Omega((\log(1/\alpha)+\log(1/\beta))/t_c^2)$ and exact fixed-subset omission obstruction ($2B(S)<\gamma$ iff uniform honest certifiability) | **Proved conditional theorem** under endpoint-realizable interior Bernoulli submodel (Stage 3 `T10`, `T12`) | `docs/theory/2026-12-06_honest_risk_certification.md` (`3da38a4`) |
| **Theorem 3** | Capped anytime-valid two-sided Hoeffding supermartingale sign certification ($E_n^\pm$) with global false-certificate control $\le \alpha$ and finite-cap power $\ge 1-\beta$ | **Proved conditional theorem** under representative independent draws (Stage 3 `T11`) | `docs/theory/2026-12-06_honest_risk_certification.md` (`3da38a4`) |
| **Proposition 6** | Whole-heat cluster-mean repair $G_h = T_h^{-1}\sum_t D_{h,t}$ under arbitrary within-heat serial dependence and misspecification bias bound $2\mathbb{E}_T[\|h\|e(W)]$ | **Proved conditional corollary** (Stage 4 repair) | `docs/theory/2026-12-06_stage4_falsification_audit.md` (`3da38a4`) |
| **Proposition 7** | Unpaired marginal non-identification of violation-conditioned risk $\mathbb{E}_T[D \mid V=0]$ (`S9-T24`) and measurement-architecture boundary for imperfect-proxy latent-prevalence models (Stages 19–26) | **Proved structural obstruction & explicit scope boundary** | `docs/theory/2026-12-06_stage9_joint_observation_cost.md`; `docs/data/2026-12-06_stage10_bof_measurement_architecture_audit.md` (`3da38a4`, `f6f524c`) |
