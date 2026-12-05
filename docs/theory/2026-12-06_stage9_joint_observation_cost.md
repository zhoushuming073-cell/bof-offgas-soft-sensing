# Stage 9 — Joint observation model and information-cost comparison of acquisition schemes

Date: 2026-12-06  
Status: conditional theory plus an exact finite-alternative synthetic LP comparison. No BOF validation, measured acquisition costs, or claim of a new general information-theoretic paradigm.  
Depends on Stage 5 action-level information LP, Stage 6 decision-relevant structural audit, and Stage 8 finite-sample efficiency work. This note does not overwrite those results.

## 1. Common target law and decision objective

For each prespecified target stratum j, one experimental unit (preferably one independent heat, not one serial frame) yields a potential joint observation
\[
X_j=(C_j,V_j,Z_j)\in\mathcal X_C\times\{0,1\}\times\mathcal X_Z.
\]
C is a calibrated structural reference on the same dimensionless scale as the conditional risk quantity; V=1 marks a structural-restriction violation; Z is a finite-alphabet encoding of the paired loss difference. In the binary endpoint submodel, Z in {0,1} and
\[
D_j=\ell_j+R_j Z_j,\quad R_j=u_j-\ell_j>0.
\]
The full law is P_{\psi,j}(c,v,z). All acquisition actions below return marginals of this *same* joint law; they are not allowed to posit different data-generating mechanisms.

Define
\[
m_j=E[C_j],\quad q_j=P(V_j=1),\quad
\mu_{0j}=E[D_j\mid V_j=0],\quad
\theta_j=E[D_j],
\]
and the target incremental risk
\[
\Delta(\psi)=\sum_{j=1}^K\pi_j\theta_j,\quad \pi_j>0,\quad \sum_j\pi_j=1.
\]
The mixture identity is
\[
\theta_j=(1-q_j)\mu_{0j}+q_j\mu_{1j},\qquad
\mu_{1j}=E[D_j\mid V_j=1].
\]
A stratum is structurally acceptable when q_j<=q_j^max and |mu_0j-m_j|<=s_j. C must be physically calibrated to the same scale; if that measurement equation is unsupported, this structural condition is not meaningful.

For direction s in {+1,-1}, define the false-certificate set
\[
H_s=\{\psi:s\Delta(\psi)\le0\}\ \cup\
\{\psi:\exists j,\ q_j\ge q_j^{max}\text{ or }|\mu_{0j}-m_j|\ge s_j\}.
\]
Define a separated good set G_s by s Delta>=gamma>0, q_j<=q_j^max-eta_q and |mu_0j-m_j|<=s_j-eta_s for every j. Work on a compact interior parameter space with P(V=0) bounded away from zero, so mu_0 is defined and the good and false sets are separated. A certificate s must have false-certificate probability <=alpha for every psi in H_s and correct-certificate probability >=1-beta for psi in G_s; abstention is allowed. These are joint risk-and-structure guarantees, not merely sign inference.

## 2. Three acquisition schemes as restrictions of one action model

An action a returns a finite-alphabet observation X^a with law P^a_psi and incurs measured marginal cost c_a>0. Independent experimental units are used for distinct action draws. The action distributions are marginals of P_{\psi,j}:
- C-only: P^C_psi;
- V-only: P^V_psi;
- D-only: P^D_psi (equivalently Z);
- paired risk/audit: P^{VD}_psi;
- full bundle: P^{CVD}_psi.

The three designs are:
1. **Disjoint acquisition:** A_1={C,V,D}. C, V and D are measured on separate units. This is the transparent split-stream baseline.
2. **Risk label also audits:** A_2={C,V,VD}. A full risk-label unit returns the paired (V,D), so its V flag is counted as an audit. V-only actions remain available for strata/units receiving audit but not a full risk label. In a single fully sampled stratum the V-only action is redundant and has zero optimal allocation.
3. **One three-channel bundle:** A_3={V,CVD}. A bundle returns C,V,D on the same unit. V-only audits remain available for strata not selected for a full bundle. In a single stratum where every acquired unit is a bundle, V-only is redundant.

For K strata, index actions by (j,a) and retain an audit-only action in every stratum where the design does not guarantee a positive paired/bundle audit quota. The one-stratum numerical example below does not need an additional V-only floor because every paired/bundle acquisition already observes V.

A bundle's cost c_CVD is an empirical incremental acquisition cost, not automatically c_C+c_V+c_D. It may be smaller due to shared sampling, or larger due to extra hardware, calibration, handling and laboratory work.

## 3. S9-T24 — Unpaired marginals cannot certify a dependence-based structural restriction

**Theorem.** Suppose two joint laws P and Q have identical one-dimensional marginals P_C=Q_C, P_V=Q_V and P_D=Q_D, but differ in the joint law of (V,D). Any adaptive procedure restricted to the disjoint actions {C,V,D} has identical transcript distributions under P and Q. If P is in G_+ and Q is in H_+, no such procedure can simultaneously have false-certificate probability <=alpha and positive-certificate power >=1-beta when alpha+beta<1.

**Proof.** Under either law, every possible next action in {C,V,D} has the same observation distribution. The action-selection kernel is a function of the observed history and external randomization, both governed by the same law under P and Q. Induction over acquisition times gives equality of the complete transcript distributions, including stopping and final decisions. Hence P_P(certify +)=P_Q(certify +). Validity requires this common probability <=alpha under Q, while power requires it >=1-beta under P. Contradiction when 1-beta>alpha. The argument is unaffected by the number of samples or adaptive allocation. □

This is a non-identification obstruction, not merely an inefficient sample allocation. If the structural claim concerns E[D|V=0], separate V and D marginals do not identify it. Paired (V,D) observations are necessary unless an independently justified model supplies their dependence.

## 4. S9-T25 — Joint KL is not the sum of marginal KLs

For any alternative law Q and target law P, the chain rule gives
\[
D_{KL}(P_{CVD}\Vert Q_{CVD})
=D_{KL}(P_{VD}\Vert Q_{VD})
+E_{P_{VD}}D_{KL}(P_{C\mid VD}\Vert Q_{C\mid VD}),
\]
and also
\[
D_{KL}(P_{CVD}\Vert Q_{CVD})
=D_{KL}(P_C\Vert Q_C)
+E_{P_C}D_{KL}(P_{VD\mid C}\Vert Q_{VD\mid C}).
\]
Therefore the full joint KL is at least each marginal KL by data processing, but it is not generally their sum. The same applies to D and V individually. The conditional terms can be zero, positive, and strongly dependent on the alternative.

For a fixed P,Q, the information vectors are
\[
d_1=(d_C,d_V,d_D),\quad
d_2=(d_C,d_V,d_{VD}),\quad
d_3=(d_V,d_{CVD})
\]
for the three action sets above. Information from independent action draws adds as \sum_a n_a d_a. For one bundle draw, use d_CVD once. Never add d_C+d_V+d_D to represent one CVD observation unless conditional-independence assumptions under both P and Q actually justify that factorization.

## 5. S9-T26 — Common action-level information lower bound

Fix a good law psi in G_s and any false-certificate law phi in H_s. Let N_a be the number of times action a is acquired by an arbitrary adaptive policy. If the policy has false-certificate probability <=alpha and power >=1-beta, the stopped-experiment KL chain rule and data processing to the event "certify s" imply
\[
\sum_a E_\psi[N_a]D_{KL}(P^a_\psi\Vert P^a_\phi)
\ge \operatorname{kl}(1-\beta,\alpha).
\]
The action-selection probabilities cancel in the likelihood ratio because the policy uses the same predictable selection rule under both laws.

Define the scheme-specific coefficient
\[
J_r(\psi)=\min_{x_a\ge0}\sum_{a\in A_r}c_a x_a
\quad\text{s.t.}\quad
\sum_{a\in A_r}x_aD_{KL}(P^a_\psi\Vert P^a_\phi)\ge1
\quad\forall\phi\in H_s.
\]
Then every valid policy obeys
\[
E_\psi\sum_a c_aN_a
\ge \operatorname{kl}(1-\beta,\alpha)J_r(\psi).
\]
For a uniform good set, take the supremum of J_r(psi) over psi in G_s. If the LP is infeasible because some false law has zero KL under every allowed action, the minimax certification cost is infinite. This LP is a lower-bound coefficient; it becomes an attainable leading coefficient under the finite-alphabet regularity conditions in T27.

For K strata, replace a by (j,a), use P^a_{\psi,j}, and sum over j,a. The same physical unit must not be counted twice: a CVD bundle contributes one bundle observation and one bundle cost, not one C, one V and one D action.

## 6. S9-T27 — Finite-alphabet fixed-design attainability

Assume finitely many actions with finite alphabets, independent representative units for repeated action draws, and a compact separated good set and false set. For fixed counts n_a, let \hat P_a be the empirical distribution from action a and define
\[
T_s=\inf_{\phi\in H_s}\sum_a n_aD_{KL}(\hat P_a\Vert P^a_\phi).
\]
The procedure certifies s only if
\[
T_s\ge \log(1/\alpha)+\sum_a |\mathcal X_a|\log(n_a+1).
\]

**False-certificate control.** Under any true phi in H_s, T_s is no larger than \sum_a n_a KL(\hat P_a||P^a_phi). For each joint type vector, its probability under phi is at most the exponential of minus this sum. The number of type vectors is at most \prod_a(n_a+1)^{|\mathcal X_a|}. Summing their probabilities above the threshold gives at most alpha. This is a finite-sample bound.

**Power and leading cost.** If n_a/L -> x_a as L=log(1/alpha)->infinity and
\[
\inf_{\phi\in H_s}\sum_a x_aD_{KL}(P^a_\psi\Vert P^a_\phi)>1,
\]
the law of large numbers and compactness imply T_s/L converges to a value strictly above one, while the threshold divided by L tends to one. Power therefore tends to one. Scaling an optimal LP allocation by 1+epsilon and then letting epsilon decrease gives the same first-order coefficient J_r(psi). For unknown psi, an independent o(L) pilot can select the allocation, followed by fresh confirmatory samples; uniform attainment needs continuity and boundedness of the optimal allocation on the compact good set. This is a fixed-look construction, not an anytime-valid stopping theorem. Continuous observations require a suitable likelihood/e-process argument; the finite-type proof does not automatically apply.

## 7. Exact finite-alternative synthetic comparison

This example is deliberately small and fully specified. It is a finite-alphabet endpoint submodel, not BOF data. Let C,V,Z be binary and D=2Z-1. The good joint law is specified by
\[
P(V,Z)=(.10,.30,.20,.40)
\]
in the order (0,0),(0,1),(1,0),(1,1), and
\[
P(C=1\mid V,Z)=(.10,.30,.70,.90)
\]
in the same order. It follows that m=E[C]=.60, q=P(V=1)=.60, P(Z=1)=.70, Delta=E[D]=.40, and mu_0=E[D|V=0]=.50. Set q_max=.70 and s=.12. The good law satisfies |mu_0-m|=.10<.12.

Use three false alternatives:
- Q1 (risk null): P_Q1(V,Z)=(.20,.20,.30,.30), retaining P(C|V,Z). Then Delta=0.
- Q2 (structural failure): P_Q2(V,Z)=(.02,.38,.28,.32), retaining P(C|V,Z). It preserves all univariate marginals m=.60, q=.60, P(Z=1)=.70, but mu_0=.90 and |mu_0-m|=.30>.12.
- Q3 (calibration/structure failure): set Q3(C=1)=.65 and preserve P(V,Z|C). Then |mu_0-m|=.13315>.12.

Thus Q2 is the explicit T24 counterexample: the separate C, V and D actions have zero KL against it, whereas paired (V,D) and full (C,V,D) observations have positive KL.

The exact KL matrix (rows Q1,Q2,Q3; columns actions) is:

| Alternative | C | V | D | (V,D) | (C,V,D) |
|---|---:|---:|---:|---:|---:|
| Q1 risk null | .00327165 | 0 | .08228288 | .08630462 | .08630462 |
| Q2 structural failure | 0 | 0 | 0 | .11199013 | .11199013 |
| Q3 calibration failure | .00538693 | .00180481 | .00009376 | .00198794 | .00538693 |

The full joint KL is not the sum of univariate KLs: for Q2 the univariate sum is zero but the joint KL is .11199013; for Q3 the joint KL .00538693 is below the univariate sum .00728550.

Take hypothetical costs c_C=.20, c_V=.10, c_D=1.00, c_VD=1.00 and c_CVD=.20. Solve the finite-alternative LP (one information constraint per Q_i):
- Scheme 1 {C,V,D}: infeasible, because Q2 is observationally identical under every available action.
- Scheme 2 {C,VD}: coefficient 45.397199; optimal allocation (182.339204 C-only units, 8.929358 paired VD units). The information constraints bind at 1 for Q2 and Q3; Q1 receives 1.3672.
- Scheme 3 {CVD}: coefficient 37.126881; allocation 185.634405 bundle units. Q3 is the binding alternative; Q1 and Q2 information are 16.0211 and 20.7892.

At these hypothetical costs, the full bundle reduces the finite-alternative coefficient by 18.22% relative to scheme 2. Its break-even per-unit cost is
\[
c_{CVD}^{*}=45.397199/185.634405=.2445516.
\]
If c_CVD exceeds this threshold, scheme 2 is cheaper in this toy model. The threshold is specific to this distribution, alternative set and cost vector; it is not a general industrial rule.

These LP values are exact optima for the three-alternative subproblem. Since a real H_s is generally continuous and contains more alternatives, the three-constraint LP is only a lower-bound relaxation for the full problem. It is not an attainable finite sample count, a global minimax coefficient, or evidence of BOF savings.

Reproduce with [stage9_joint_observation_comparison.py](../../scripts/stage9_joint_observation_comparison.py) and see [the result record](../../results/stage9_joint_observation_comparison/README.md).

## 8. Multi-stratum design and operational cost accounting

For multiple strata, solve the action LP over (j,a). A risk label paired with V counts once as one VD action. A CVD bundle counts once as one CVD action. For strata not selected for VD/CVD acquisition, retain a randomized V-only audit action with an explicit minimum quota or positive exploration schedule. If the same heat provides several channels, use its joint action law and joint cost; do not count it as multiple independent observations.

The relevant cost is not just instrument price. Record marginal costs per usable independent heat: sampling interruption, sample preparation, analyzer cycle time, calibration standards, operator time, failed/invalid assays, synchronization, data-quality rejection and opportunity cost. Estimate c_C, c_V, c_D, c_VD and c_CVD from actual workflows before making a deployment recommendation. If the bundle does not exist operationally, its LP column must be removed.

## 9. What is and is not established

Established conditionally:
1. Separate one-dimensional marginals cannot identify the conditional structural quantity mu_0 without an additional dependence model.
2. Paired VD data resolve that specific non-identification.
3. Full CVD data have joint KL at least as large as either marginal action, but not the sum of marginal KLs.
4. All three designs fit one action-level KL lower-bound program; their comparison depends on joint laws and measured acquisition costs.
5. A finite-alphabet fixed-look GLR construction attains the LP coefficient to first order under compactness, separation and independent representative sampling.

Not established:
- That BOF calibration, audit and risk outputs can be acquired jointly on the same heat.
- That V is a gold-standard structural-failure label or has known misclassification rates.
- That heat-level observations are independent or identically distributed across campaigns.
- That the toy cost ratio or finite-alternative LP approximates actual industrial costs.
- A new general information-theoretic paradigm or superiority over PEAK/active statistical inference.

The next gate is a measurement-architecture audit: map each physical instrument/sample workflow to an actual action, determine which variables are observed on the same heat, quantify missingness and measurement error, and estimate marginal costs. Only then construct a realistic joint law and solve the full continuous-null action LP. No empirical BOF claim should be made before that gate.
