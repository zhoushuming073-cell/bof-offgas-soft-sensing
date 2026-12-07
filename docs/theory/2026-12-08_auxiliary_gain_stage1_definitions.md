# Stage 1 — Mathematical specification of fixed-size training composition and cross-domain auxiliary gain

2026-12-08. Governing topic: Cross-Domain Reversal of Incremental Predictive Value of Auxiliary Sensor Information under Distribution Shift: Mechanisms and Mathematical Criteria. This note implements the author's request for definitions and assumptions only. It follows RESEARCH_SCOPE.md, SCIENTIFIC_HYPOTHESIS.md, PRIMARY_EXPERIMENT_PROTOCOL.md and the E verdict in SCIENTIFIC_GO_NO_GO.md. No new data fitting, evidence of reversal, or novelty claim. The old protocol remains historical; the forthcoming matched-size protocol must be locked separately before fitting.

## 1. Observation space, time and domains

Let d in {S,T} denote source and target. An acquisition unit U is an entire furnace heat (or an independently justified industrial batch/event in external replication). Its eligible forecast origins t belong to a finite set I(U). At origin t the baseline feature vector X in R^p and auxiliary sensor vector Z in R^q use only information released by t; Y is the reference outcome at t+tau, where tau>0 is a fixed forecast horizon. Use a common target definition, units, horizon, admissible origin rule and feature availability for both models and domains. The BOF primary setting inherits tau=30 seconds, original CO or CO2 reading (analyzed separately), the established causal clock and physical clipping [0,100]. No inference of physical delay from this notation.

P_d denotes the distribution of (X,Z,Y) induced by drawing a domain-d acquisition unit according to the intended unit-weighting law, then drawing an eligible origin uniformly within that unit. Thus E_d[g]=E_{U~P_d^U}[|I(U)|^{-1} sum_{t in I(U)} g(U,t)]. Only units with defined eligible origins enter the predeclared target population. The archive analogue replaces the outer expectation by the uniform average over a specified finite panel. A different origin or unit weighting defines a different estimand; no pooling of all frames as if independent. P_S and P_T need not coincide in marginal features or conditional outcome laws. No covariate-shift, label-shift, conditional invariance, Gaussianity or independent-frame assumption is imposed.

## 2. Training composition at fixed size

Let H_S be the set of eligible source training units after excluding a fixed source validation panel V. Let K=|H_S|. Choose an integer k with 1<=k<=K. A training composition is a subset C of H_S with |C|=k; its incidence-weight vector w(C) satisfies w_j=1(j in C)/k, sum_j w_j=1. For source units, define their empirical training distributions P_j^tr using only eligible causal training origins, not the validation or target units. Distinguish the unit-level composition w from frame-count weights.

For strict fixed size, additionally fix an integer m>=1 and a deterministic outcome-blind origin-selection rule selecting exactly m eligible training origins per eligible source unit, with the same rule across compositions. Feasibility must be verified before fitting (m cannot exceed the minimum available count in the eligible training pool). The resulting training set D_C has exactly k units and n=k*m rows, with empirical measure P_C^tr=sum_j w_j(C) P_j^tr and equal per-unit training weights. The sampling rule and m are to be specified in the upcoming protocol without inspecting gain signs. An alternative all-eligible-row design has n(C)=sum_{j in C} m_j and row weights m_j/n(C); holding k fixed there controls the number of units only, not the number of rows or the empirical unit weights. It must not be advertised as an exactly matched row-count experiment. A companion equal-unit weighted full-row fit controls total training mass but not row count. These designs are distinguished, not pooled. No claim that any single definition of size controls effective sample size under temporal dependence.

For every comparison C,C' keep k,m, origin-selection rule, V, target panel T_eval, algorithm, hyperparameter protocol, feature groups, loss, clipping and random seed policy identical. Source validation and target evaluation units are disjoint from all compared training compositions; T_eval is the same complete panel. No target outcomes determine subsets, transformations, parameters, or model selection. For a stochastic algorithm condition on a predeclared seed, or average over a common prespecified seed distribution as a separately defined estimand. The fixed-size composition contrast is a controlled computational intervention on the training set, not a causal effect of industrial hardware or physical operating conditions.

Archive plan inherited from the scope (not executed here): 6C as source, one validation heat and all 3-of-5 training combinations per held-out heat (6*10=60); 6B as source, one validation heat and all 2-of-3 combinations (4*3=12). Both directions and both gases. Comparisons across validation heats are not fixed-V contrasts. The two primary directions have different k; a common-k sensitivity is necessary for comparing directions. Fixing k and n does not imply equal information or temporal coverage; these are possible composition mechanisms, not nuisances to silently remove.

## 3. Frozen nested prediction procedures

Let A_b and A_f be specified learning procedures with inputs X and (X,Z), respectively, in a matched model family with prespecified hyperparameter/selection protocol. For each C,
b_C = A_b(D_C; X),  f_C = A_f(D_C; X,Z).
Both use the same selected training outcomes/origins. Any trainable preprocessing (including standardization and MSC reference) is estimated on D_C only; the baseline cannot receive Z indirectly. Use the same allowed preprocessing of common X where applicable. Feature nesting is an information-set comparison, not necessarily parameter-space nesting under all fitting algorithms, penalties, component counts or clipping. Freeze the two functions after fitting, and evaluate the identical pair on V and T_eval. With output clipping, b_C and f_C denote the actual post-clipping predictors. Their difference includes all consequences of refitting, not only a physical auxiliary-channel contribution.

Define e_C=Y-b_C(X), h_C=f_C(X,Z)-b_C(X), and augmented residual Y-f_C=e_C-h_C. The pair is conditional on the realized source training composition; any population-risk notation treats the frozen functions as fixed. Random training-set averaging is a different estimand.

## 4. Strict risk and incremental predictive value

Assume E_d[Y^2+b_C(X)^2+f_C(X,Z)^2]<infinity for each considered C and d (BOF clipping/bounded reference is sufficient where applicable; otherwise audit integrability). Under square loss define:
R_{b,d}(C)=E_d[(Y-b_C(X))^2],
R_{f,d}(C)=E_d[(Y-f_C(X,Z))^2],
D_C(X,Z,Y)=(Y-b_C(X))^2-(Y-f_C(X,Z))^2,
Delta_d(C)=R_{b,d}(C)-R_{f,d}(C)=E_d[D_C].

Delta_d>0 means the realized augmented predictor improves expected squared prediction error; Delta_d=0 means equal risk; Delta_d<0 means harm relative to the matched baseline. Units are Y squared. If R_{b,d}>0 define G_d=Delta_d/R_{b,d}; otherwise G_d is undefined. G_d has the same sign as Delta_d when defined, but cross-domain magnitudes can differ because baseline risks differ. Do not combine CO and CO2 losses or different industrial outcome scales. The primary sign estimand is Delta, not R^2, RMSE difference, feature importance or a conditional mutual-information quantity.

Define A_d(C)=E_d[e_C h_C], Q_d(C)=E_d[h_C^2]>=0, and T(C)=Delta_T(C)-Delta_S(C). Exact expansion yields D_C=2 e_C h_C-h_C^2 and Delta_d=2 A_d-Q_d. A is an uncentered cross moment, NOT generally a covariance; Q is a second moment, NOT generally a variance. Both exist by the square-moment assumption and Cauchy-Schwarz. This identity holds for full refits, nonlinear models and clipped outputs. It is an accounting identity, not a new theorem or a prospective predictor. Target A requires target labels.

## 5. Event definitions (strict boundaries)

For fixed C:
- source benefit: Delta_S(C)>0;
- target harm: Delta_T(C)<0, regardless of source sign;
- cross-domain gain deterioration: T(C)<0;
- positive-gain attenuation without harm: Delta_S(C)>0 and 0<=Delta_T(C)<Delta_S(C);
- cross-domain sign reversal: Delta_S(C)>0 and Delta_T(C)<0.

Zero gain is not a strict sign reversal. A practically meaningful reversal can be defined using nonnegative domain-specific margins delta_S,delta_T: Delta_S>delta_S and Delta_T<-delta_T. No numerical practical margins are selected here; these require physical relevance or independent pilot evidence, not tuning to past signs.

For C,C' with the same k,m and evaluation panels, the target composition contrast is B_T(C,C')=Delta_T(C')-Delta_T(C); analogously B_S. A strict composition-induced target sign switch satisfies Delta_T(C)*Delta_T(C')<0. The main scientific event additionally requires BOTH Delta_S(C)>0 and Delta_S(C')>0: one composition retains positive source/target gain and the other reverses from positive source to negative target. If source eligibility itself changes, record it separately, not as evidence of a switch conditional on source benefit. Quantify spread among all fixed-size compositions (and among source-beneficial ones separately); empty or singleton eligible sets do not establish switching. No averaging across compositions can substitute for demonstrating a pair on the same panels. The notation "composition-induced" describes the matched computational contrast only.

## 6. Finite-panel estimators and evidence boundary

For each held-out unit u, let I_u be its fixed eligible scoring origins, identical for every compared frozen pair. Define
hat Delta_u(C)=|I_u|^{-1} sum_{t in I_u} D_C(u,t),
hat Delta_E(C)=|E|^{-1} sum_{u in E} hat Delta_u(C), E=V or T_eval.
Define hat R_b, hat R_f, hat A, hat Q by the same averaging operator, preserving the identity exactly in real arithmetic. Define hat T=hat Delta_T-hat Delta_V and paired composition contrasts by differencing gains on the same panel. The finite-panel signs are exact descriptive properties of the evaluated archived rows (up to numerical rounding), not automatically population signs. In particular a one-heat source validation panel is independent of fitting in the sense of disjoint data, but does not provide reliable inference about all future source heats; cross-heat stochastic independence requires external justification. Overlapping training compositions, reused target heats and within-heat frames are not independent experimental replications. Enumerating all subsets does not create more independent industrial units. Report all subsets including nonpositive source gain and no-reversal cases; no post-hoc best-subset selection. Inference for any population claim needs a justified acquisition-unit sampling design, uncertainty and multiplicity handling. The previous E verdict remains in force.

## 7. Population information versus fitted incremental value

If a predictor can be chosen anew from all square-integrable measurable functions on a single domain d, the Bayes predictors are b_d^*=E_d[Y|X] and f_d^*=E_d[Y|X,Z]. The conditional expectation projection gives R_{b,d}^*-R_{f,d}^*=E_d[(f_d^*-b_d^*)^2]>=0. Indeed write Y-b_d^*=(Y-f_d^*)+(f_d^*-b_d^*); the cross term vanishes by conditioning on (X,Z). This standard fact is compatible with negative Delta_T(C) for source-trained frozen predictors. The research concerns actual fitted risk, not the sign of ideal information value. No assumption of perfect source fitting or domain-invariant Bayes rule.

## 8. Scope and next gate

The symbols and estimands above are locked as a mathematical specification, subject to an explicitly documented feasibility check for the exact-row training design. The historical row-based protocol is not retroactively altered. Next: freeze the matched-size empirical protocol, then derive a composition-specific mechanism and test it with fixed evaluation panels; a fixed-baseline/fixed-representation residual model will be a controlled diagnostic distinct from full refits. The target-label-dependent identity is not an unlabeled warning rule. Prior literature on forecast breakdown, nested-model prediction, estimation windows and transfer (see docs/literature/2026-12-08_finance_forecast_instability_bridge.md) already covers important nearby ideas. No new literature priority claim, no new experiment, no paper-readiness claim. The only active topic is the auxiliary-gain reversal question.
