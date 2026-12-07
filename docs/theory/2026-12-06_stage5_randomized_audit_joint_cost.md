# Stage 5 supplement — Split-stream calibration, randomized audits and joint supervision-cost optimization
Date: 2026-12-06
Status: alternative split-stream extension to the canonical shared-information Stage 5 note. S5C-S5C-T14–S5C-S5C-T20 are conditional results under explicit assumptions. Calibration, audit and risk labels are disjoint independent streams; this is conservative and must be compared against the canonical shared-label design. No BOF implementation or empirical validation. It does not claim a new general theory of sequential testing.

## 1. Estimand, strata and three independent data streams
Freeze baseline and fusion predictors. For one independent target experimental unit (preferably a heat, not a frame), define the paired loss difference
\[
D=(Y-\hat Y_0)^2-(Y-\hat Y_1)^2.
\]
Positive D favours fusion. Partition target units into K prespecified strata H_j with known target masses pi_j>0, sum pi_j=1. Let theta_j=E_T[D|H_j], Delta=sum pi_j theta_j. Assume D in [ell_j,U_j^{phy}] with range R_j=U_j^{phy}-ell_j>0. The sign of Delta is the incremental risk decision; no causal claim about sensor value follows.

A structural validity indicator V is defined at the sampled experimental-unit level. V=0 means the local transfer/physical restriction is satisfied; V=1 means it is violated. q_j=P_T(V=1|H_j). The model assumes
- mu_{0j}=E[D|H_j,V=0] lies in [m_j-s_j,m_j+s_j];
- mu_{1j}=E[D|H_j,V=1] lies in [ell_j,U_j^{phy}];
- theta_j=(1-q_j)mu_{0j}+q_j mu_{1j}.
The interval [m_j-s_j,m_j+s_j] is a *conditional mean restriction on the non-violating subpopulation*, not a pointwise claim about every D observation. The support interval applies to both groups.

The baseline cost model uses three disjoint data streams:
1. Calibration: C_{j,l} in [c^-_j,c^+_j], independent, with E C_{j,l}=m_j; range R^C_j=c^+_j-c^-_j. This is a measurement-equation assumption. If no physically defensible calibration observable has this expectation, calibration cannot be claimed.
2. Random audit: select target experimental units randomly within every stratum and obtain an exact gold-standard V flag. Audit flags are iid Bernoulli(q_j). A noisy flag requires a separately validated sensitivity/specificity correction; it is not covered here.
3. Risk certification: independent representative target units with paired labels, observing D. Within-heat serial dependence is unrestricted only if each sampled unit is a separate independent heat and D is first aggregated to one bounded heat-level observation.

For the simple split-stream cost formula below, the streams are disjoint. Statistical validity itself does not require cross-stream independence: if one independent experimental unit yields several observables, each marginal confidence statement remains valid and a union bound controls their joint failure. Safe reuse is formalized in S5C-T21. Samples used to choose the certification subset must not also enter a fixed-look risk estimate unless selection is accounted for; use fresh risk labels after the subset is frozen.

## 2. S5C-T14 — Simultaneous calibration and randomized-audit bounds
The symbol u_j below denotes the calibration confidence radius only; U_j^{phy} is the physical upper support endpoint.
Choose error allocations delta_C, delta_A in (0,1). In stratum j take n^C_j calibration observations and n^A_j randomized audits, with n^A_j>=1. Define
\[
\hat m_j=n_C^{-1}\sum_l C_{j,l},\quad
u_j=R^C_j\sqrt{\frac{\log(2K/\delta_C)}{2n^C_j}},
\]
\[
\hat q_j=n_A^{-1}\sum_l V_{j,l},\quad
v_j=\sqrt{\frac{\log(2K/\delta_A)}{2n^A_j}},\quad
\bar q_j=\min(1,\hat q_j+v_j).
\]
Hoeffding plus a union bound gives
\[
P(\forall j:|m_j-\hat m_j|\le u_j)\ge1-\delta_C,
\]
\[
P(\forall j:|\hat q_j-q_j|\le v_j)\ge1-\delta_A.
\]
On the audit event, q_j<=bar q_j and bar q_j<=q_j+2v_j. Thus all strata are covered simultaneously. The second inequality is useful for planning under a design cap q_j<=q^0_j; it is not required for validity.

Randomization is within each stratum: audited units are sampled uniformly from its target-unit population, not selected by model disagreement. For an online randomized stratum scheduler, require P(J_t=j|F_{t-1})>=p_min>0 for every j. Then P(stratum j is not audited in the next n opportunities)<= (1-p_min)^n, and under repeated conditionally randomized opportunities each stratum is audited infinitely often almost surely. A finite fixed-budget design instead imposes n^A_j>=1 for every stratum. Merely assigning positive probabilities without enough finite-budget opportunities does not guarantee that every stratum is observed in a short run.

## 3. S5C-T15 — Robust structural interval under an audited violation fraction
Clip the calibrated non-violating interval to physical support:
\[
a^0_j=\max(\ell_j,\hat m_j-s_j-u_j),\qquad
b^0_j=\min(U_j^{\rm phy},\hat m_j+s_j+u_j).
\]
If a^0_j>b^0_j, the calibration and physical support are inconsistent; set the interval to the full support and flag a calibration failure.

Define the audit-inflated interval
\[
L^S_j=(1-\bar q_j)a^0_j+\bar q_j\ell_j,\qquad
U^S_j=(1-\bar q_j)b^0_j+\bar q_j U_j^{\rm phy}.
\]
Let W_j=U^S_j-L^S_j. On the simultaneous calibration/audit event, mu_0j lies in [a^0_j,b^0_j], q_j<=bar q_j, and mu_1j lies in [ell_j,U_j^{phy}]. Since a^0_j>=ell_j and b^0_j<=U_j^{phy}, the lower mixture endpoint decreases and the upper endpoint increases with q. Hence
\[
L^S_j\le(1-q_j)\mu_{0j}+q_j\mu_{1j}\le U^S_j.
\]
Therefore
\[
P(\forall j:\theta_j\in[L^S_j,U^S_j])\ge1-\delta_C-\delta_A.
\]
The exact interval width is
\[
W_j=(1-\bar q_j)(b^0_j-a^0_j)+\bar q_jR_j.
\]
It obeys W_j<=2(s_j+u_j)+R_j bar q_j, after clipping. If bar q_j=1, W_j=R_j: the structural restriction has been discarded and the method falls back to the physical support.

This is a contamination-mixture bound. It is not a claim that the audit proves the pointwise physical model true. It only bounds the target mass of violations and their worst-case contribution using the known support.

## 4. S5C-T16 — Honest three-action risk certification
Choose a subset S of strata for full risk-label acquisition. For j in S take n^R_j independent representative D observations and let Dbar_j be their mean. For j not in S use the midpoint c^S_j=(L^S_j+U^S_j)/2. Define
\[
\hat\Delta_S=\sum_{j\notin S}\pi_jc^S_j+
\sum_{j\in S}\pi_j\bar D_j,\quad
B(S)=\frac12\sum_{j\notin S}\pi_jW_j,
\]
\[
V(S)=\sum_{j\in S}\frac{(\pi_jR_j)^2}{n^R_j}.
\]
Conditional on calibration/audit data, the risk-label draws are independent and bounded. Weighted Hoeffding gives one-sided radii
\[
e_\alpha=\sqrt{\frac{V(S)}2\log\frac{2}{\alpha_R}},\qquad
e_\beta=\sqrt{\frac{V(S)}2\log\frac1{\beta_R}}.
\]
Set
\[
L=\hat\Delta_S-B(S)-e_\alpha,\quad
U=\hat\Delta_S+B(S)+e_\alpha.
\]
Output +1 if L>0, -1 if U<0, and 0 (abstain) otherwise.

On the structural event, |E[hat Delta_S]-Delta|<=B(S). If Delta<=0, L>0 implies an upper-tail deviation exceeding e_alpha; its probability is at most alpha_R/2. If Delta>=0, U<0 has the symmetric bound. At Delta=0, the union of the two false certificates has probability at most alpha_R. Adding the structural failure probability gives
P(false positive or false negative at Delta=0)<=delta_C+delta_A+alpha_R.
For Delta>=gamma, if
\[
2B(S)+e_\alpha+e_\beta<\gamma,
\]
then E[hat Delta_S]>=gamma-B(S), and L<=0 requires a lower-tail deviation at least e_beta. Thus P(failure to certify positive)<=delta_C+delta_A+beta_R. The negative case is symmetric. Therefore it is sufficient to choose
\[
delta_C+delta_A+alpha_R\le alpha,\qquad
delta_C+delta_A+beta_R\le beta
\]
and satisfy the strict margin condition. A convenient choice is alpha_R=alpha-delta_C-delta_A and beta_R=beta-delta_C-delta_A, with delta_C+delta_A<min(alpha,beta).
This yields full-parameter-space false-certificate control and power at both +/-gamma. It is not merely a binary test on the separated class.

## 5. S5C-T17 — Cost-optimal risk-label subset and threshold
Let c^R_j>0 be the cost of one full risk label, w_j=pi_jR_j, z_j=W_j/R_j. For a fixed S define
\[
A_c(S)=\sum_{j\in S}w_j\sqrt{c^R_j},\quad
B_2(S)=\sum_{j\notin S}\pi_jW_j.
\]
For total risk-label cost C=sum_{j in S}c^R_j n^R_j, Cauchy-Schwarz gives
\[
V(S)C\ge A_c(S)^2,
\]
with equality for n^R_j proportional to w_j/sqrt(c^R_j). Thus a sufficient continuous cost is
\[
C_R(S)=
\frac{A_c(S)^2\left(\sqrt{\log(2/\alpha_R)}+\sqrt{\log(1/\beta_R)}\right)^2}
{2(\gamma-B_2(S))^2},
\]
provided B_2(S)<gamma. The corresponding allocation is
\[
n^R_j=C_R(S)\frac{w_j/\sqrt{c^R_j}}{A_c(S)}.
\]
Round counts upward and recheck the strict inequality.

The subset problem is solved by one scalar threshold. Let t>0 solve
\[
F_c(t)=\sum_{j=1}^Kw_j\min(z_j,t\sqrt{c^R_j})=\gamma.
\]
If the aggregate structural interval already excludes zero, its sign can be certified without full risk labels. If its width is strictly below gamma but includes zero, neither separated alternative is feasible; abstention is valid for the specified power requirement. At equality, a zero and separated alternative can share the same envelope, so a zero-label uniform guarantee is not generally possible. Handle equality by solving the positive-margin subset problem (use gamma-epsilon if needed). Otherwise F_c is continuous and strictly increasing until saturation and has a unique root. Set
\[
S^*=\{j:z_j>t\sqrt{c^R_j}\}.
\]
For every S,
\[
\gamma=\sum_jw_j\min(z_j,t\sqrt c_j)
\le tA_c(S)+B_2(S),
\]
so (gamma-B_2(S))/A_c(S)<=t. Equality holds for S*. This proves optimality within the fixed-subset, Hoeffding-certified design class. Ties may be included or omitted without changing the bound.
At S*, B_2+tA_c=gamma and
\[
C_R^*=\frac{(\sqrt{\log(2/\alpha_R)}+\sqrt{\log(1/\beta_R)})^2}{2t^2}.
\]
The threshold uses the *audited full interval width* W_j, not the original un-audited structural radius. An unselected stratum is not blind: it receives random audits and contributes its audited interval to B_2.

### Conditional minimax lower bound
Suppose, additionally, that each effective interval is centered in a least-favourable bounded submodel, both Delta=0 and Delta=gamma are feasible, endpoint Bernoulli laws are admissible, and the full observed label contains no more information than D. Put h_j=W_j/2. The Stage-3 change-of-measure construction applies with half-width h_j. Its threshold t_0 solves sum pi_j R_j min(h_j/R_j,t_0 sqrt(c^R_j))=gamma/2; hence t=2t_0. For normalized support probabilities bounded away from 0 and 1 by epsilon, any honest procedure must incur worst-case expected risk-label cost at least
\[
C_R^{LB}\ge
\frac{\epsilon(1-\epsilon)}{t^2}
\operatorname{kl}(1-\beta_R,\alpha_R).
\]
This matches the upper bound in order as alpha_R,beta_R decrease, up to constants depending on epsilon. It is a conditional lower bound, not valid for arbitrary non-endpoint-realizable BOF observations or extra informative audit channels.

## 6. S5C-T18 — Calibration and audit allocation for a target structural width
For ex-ante planning, let q^0_j be a defensible design cap on the violation mass. It is a planning scenario, not a fact inferred from the audit. On the two-sided audit event, if q_j<=q^0_j then bar q_j<=q^0_j+2v_j. Consequently
\[
W_j\le 2s_j+R_jq^0_j+2u_j+2R_jv_j.
\]
Write w^0_j=2s_j+R_jq^0_j. To achieve a planned width Wbar_j>w^0_j, set g_j=Wbar_j-w^0_j and require
\[
2u_j+2R_jv_j\le g_j.
\]
For fixed confidence splits define
\[
L_C=\log(2K/\delta_C),\quad L_A=\log(2K/\delta_A),
\]
\[
A_j=c^C_j(R^C_j)^2L_C/2,\qquad
B_j^A=c^A_jL_A/2.
\]
The continuous calibration-plus-audit problem in stratum j is
\[
\min_{u,v>0} A_j/u^2+B_j^A/v^2
\quad\text{s.t.}\quad 2u+2R_jv\le g_j.
\]
It is strictly convex. The KKT equations yield the unique interior solution. Define
\[
Q_j=2(A_j^{1/3}+R_j^{2/3}(B_j^A)^{1/3}).
\]
Then
\[
u_j^*=A_j^{1/3}g_j/Q_j,\qquad
v_j^*=(B_j^A/R_j)^{1/3}g_j/Q_j,
\]
\[
n^{C*}_j=(R^C_j)^2L_C/(2(u_j^*)^2),\quad
n^{A*}_j=L_A/(2(v_j^*)^2),
\]
and the minimum continuous cost is
\[
C^{CA}_j(Wbar_j)=Q_j^3/(2g_j^2).
\]
Integer ceilings, minimum audit quotas, and calibration feasibility are enforced afterwards; if an interior count falls below the required minimum, solve the corresponding boundary KKT problem. If Wbar<=w0, no finite calibration/audit count attains that planned width under this conservative envelope. If w0>=R_j, the structural route offers no width reduction. If q^0_j is unsupported, set q^0_j=1 for a fully worst-case design; this removes any guaranteed structural saving.

If actual q_j exceeds q^0_j, the audit coverage result remains valid because the operational interval uses observed bar q_j. The planned width/cost guarantee may fail; recompute S and the risk budget from the realized W_j, acquire more labels if feasible, or abstain. Never retain the smaller planned width after an audit contradicts it.

## 7. S5C-T19 — Unified three-cost optimization
Fix epsilon>0 and use gamma_*=gamma-epsilon to make the strict certification margin explicit. For confidence splits satisfying delta_C+delta_A<min(alpha,beta), set alpha_R=alpha-delta_C-delta_A and beta_R=beta-delta_C-delta_A. The ex-ante continuous design problem is
\[
\min_{\delta_C,\delta_A,\{Wbar_j\},S,\{n^R_j\}}
\sum_j C^{CA}_j(Wbar_j;\delta_C,\delta_A)
+\sum_{j\in S}c^R_jn^R_j
\]
subject to
\[
\sum_{j\notin S}\pi_jWbar_j+
\sqrt{\frac{\log(2/\alpha_R)}2\sum_{j\in S}\frac{(\pi_jR_j)^2}{n^R_j}}
+\sqrt{\frac{\log(1/\beta_R)}2\sum_{j\in S}\frac{(\pi_jR_j)^2}{n^R_j}}
\le\gamma_*,
\]
\[
w^0_j<Wbar_j\le R_j
\]
for strata using the structural route. A stratum may instead use the label-only route Wbar_j=R_j. If ongoing no-blind-stratum monitoring is required, add the mandatory audit-floor cost sum_j c^A_j n^A_{j,min} to every design and impose n^A_j>=n^A_{j,min}; for active structural routes, the displayed interior KKT solution applies only when it exceeds this floor, otherwise solve the corresponding boundary problem. Calibration is not purchased for a label-only stratum. The objective explicitly includes calibration, audit and full-label certification costs. The split-stream design does not reuse audit/calibration observations as risk labels; the canonical Stage 5 shared-information design may be cheaper when the same observations can legitimately serve both roles. For fixed Wbar, the optimal risk subset and risk-label cost are given by S5C-T17; for fixed Wbar, the interior calibration/audit allocation is given by S5C-T18. The remaining outer optimization over Wbar and confidence splits is finite-dimensional and can be solved numerically; because route activation and integer ceilings create discrete choices, do not call the entire integer problem globally convex. Enumerate structural/label-only route choices or use mixed-integer branch-and-bound, then solve each continuous subproblem.

An equivalent post-audit operational optimization replaces planned Wbar_j by the realized audit-inflated W_j and chooses S,n^R to minimize remaining certification cost. This conditional re-optimization is valid because the structural confidence event was constructed independently of the risk-label stream.

## 8. S5C-T20 — Audit cost is information-theoretically unavoidable
In one stratum consider testing H0:q=q0 against H1:q=q1, 0<q0<q1<1. Any audit test with false-invalid probability at most delta and detection probability at least 1-beta must, by stopped-experiment change of measure and data processing, satisfy
\[
\mathbb E_{q_1}[N^A] D_{KL}(\mathrm{Bern}(q_1)\Vert\mathrm{Bern}(q_0))
\ge\operatorname{kl}(1-\beta,\delta).
\]
Thus
\[
\mathbb E_{q_1}[N^A]\ge
\frac{\operatorname{kl}(1-\beta,\delta)}
{D_{KL}(\mathrm{Bern}(q_1)\Vert\mathrm{Bern}(q_0))}.
\]
For q0 bounded away from 0 and 1 and q1-q0=eta small, KL is of order eta^2/[q0(1-q0)], so audit cost is at least order log(1/delta)/eta^2. The Hoeffding audit upper bound has the same order, though its constants can be conservative. If q0 is at a boundary (especially zero), use exact binomial confidence bounds rather than this local quadratic approximation.
Similarly, estimating m_j to accuracy u_j from bounded calibration observations has a two-point Bernoulli lower bound of order (R^C_j)^2 log(1/delta)/u_j^2. These bounds show that calibration and auditing are not free preprocessing; they consume genuine information and budget.

## 9. Properties and proof summary
1. **Simultaneous validity:** S5C-T14–S5C-T15 give all structural intervals coverage at least 1-delta_C-delta_A. S5C-T16 adds risk-label tails. Hence false positive and false negative certificates are each controlled at their respective nulls; at Delta=0 their union is at most alpha.
2. **Power:** If 2B(S)+e_alpha+e_beta<gamma, correct certification at either margin is at least 1-beta.
3. **No permanently blind stratum:** every stratum has n^A_j>=1 in a finite audit cycle; a persistent randomized scheduler with probabilities bounded below audits each stratum infinitely often almost surely.
4. **Monotone robustness:** for fixed calibration/audit observations, W_j is nondecreasing in bar q_j and in u_j, since partial derivatives are R_j-(b^0_j-a^0_j)>=0 and 2(1-bar q_j)>=0. More precise audit/calibration bounds cannot widen the structural interval. If bar q_j=1, the procedure falls back to full physical support.
5. **Cost monotonicity:** higher per-unit costs cannot lower the minimum cost; larger gamma weakly reduces it; smaller alpha/beta weakly increases it. These follow by nesting of feasible sets and the explicit threshold/cost expressions.
6. **Audit allocation:** the KKT solution in S5C-T18 is unique on the interior and allocates precision according to cube-root cost/range tradeoffs.
7. **Risk allocation:** S5C-T17 is optimal within the fixed-subset Hoeffding design class; the cost-adjusted allocation is n^R_j proportional to pi_jR_j/sqrt(c^R_j).
8. **Misspecification safety:** qbar is computed from the actual audit, not frozen at q0. A violated planning cap can increase cost or force abstention but cannot justify keeping an invalid narrow interval.

## 10. Synthetic algebra check and limitations
Illustrative design only: pi=(.1,.2,.7), R=(1,1,1), planned audited widths W=(.02,.02,.20), risk-label costs all one, gamma=.05. Then F(t)=.1 min(.02,t)+.2 min(.02,t)+.7 min(.20,t); the root is t=.062857142857. The optimal full-label set is S={3}; omitted structural width B2=.006, A_c=.7, and the continuous sufficient risk-label cost is approximately 1946.50 for alpha_R=beta_R=.03. This is a mathematical illustration, not an observed industrial cost. It demonstrates that strata 1 and 2 are not permanently skipped: they still receive random structural audits, while only stratum 3 receives expensive full risk labels.
For a separate calibration/audit planning illustration, take w0=(.01,.01,.05), Wbar=(.02,.02,.20), R_C=.1, c_C=(2,2,2), c_A=(1,1,1), delta_C=delta_A=.01, K=3. The continuous interior allocation gives u=(.0010675,.0010675,.0160119), v=(.0039325,.0039325,.0589882), calibration counts approximately (28070,28070,125), audit counts approximately (206821,206821,920). The large counts expose the conservatism of Hoeffding for rare-violation auditing; exact binomial/empirical-Bernstein bounds should be evaluated next. Counts are continuous-relaxation values before ceilings, not recommendations or real data.
Key limitations: exact gold-standard violation flags; known pi_j and support; a calibration measurement with E C=m; independent heat-level sampling; known costs; target violation planning caps q0_j for ex-ante cost guarantees. If these are unavailable, the confidence intervals still use observed audit rates, but no guaranteed structural cost saving follows. The 10 existing BOF heats are not enough to validate these assumptions. No empirical BOF result is claimed.


### Finite-sample synthetic check (after theory commit)
A reproducible NumPy simulation was subsequently run in [stage5_split_stream_validation.py](../../scripts/stage5_split_stream_validation.py), with detailed results in [the experiment record](../../results/stage5_split_stream_validation/README.md). Seed 20261206; 5,000 replications each for Delta=0,+0.175,-0.175. Each of three strata received 10,000 independent calibration observations and 10,000 random audit flags. The design used alpha=beta=.05, delta_C=delta_A=.01, alpha_R=beta_R=.03, and gamma_design=.170.

Observed null false certificates were 3/5,000 (0.06%); positive and negative correct certification were each 4,999/5,000 (99.98%). Mean full risk labels were about 172.83, with only stratum 3 selected for full labels; all three strata still received audits. Under hypothetical proxy costs 0.0001 and full-label cost 1, total split-stream cost was about 178.83 versus a direct-label continuous upper bound 266.11 (32.8% illustrative saving). This is not a universal saving: at equal unit costs, separate calibration and audits dominate. The simulation validates only this synthetic iid design and does not establish BOF applicability or replace the proof.


## S5C-T21 — Safe reuse of audit/calibration observables
Suppose each fresh full risk-label unit in stratum j also returns an exact V flag at no additional marginal acquisition cost. The fixed-look risk subset S is chosen using the earlier calibration/audit pilot; subsequent risk labels are fresh conditional on S. If the audit precision plan requires N^A_j total flags and n^R_j full risk labels are already collected, only
\[
n^{A,\mathrm{extra}}_j=(N^A_j-n^R_j)_+
\]
additional audit-only units are needed. The pooled audit count is max(N^A_j,n^R_j). Compared with disjoint acquisition, cost falls from c^R_j n^R_j+c^A_jN^A_j to c^R_j n^R_j+c^A_j(N^A_j-n^R_j)_+, a saving of c^A_j min(N^A_j,n^R_j). If each full risk unit also returns a calibration observable with the required marginal mean and support, the analogous calibration saving is c^C_j min(N^C_j,n^R_j). The resulting cost is weakly lower, strictly lower whenever a positive overlap is used and the marginal bundle cost is as assumed.

Proof: the risk and audit confidence inequalities are marginal statements about iid observations within each channel. Dependence between D and V on the same unit does not invalidate either marginal inequality; a union bound controls simultaneous failure. The risk sample must be fresh after S is selected. Audit observations used to choose S are not silently recycled into a fixed-look risk estimator. If adaptive reuse is desired, use a valid confidence sequence or a joint likelihood construction. If V requires a separate destructive assay, or C is a source-only reference unavailable on target risk units, the corresponding overlap is zero and no saving is available.

In the illustrative simulation, S={3}, n^R_3 about 173 and N^A_3=10,000. If the risk label yields V at no extra cost, the extra audit count in stratum 3 falls by about 173; at c^A=.0001 this saves only .0173. If it also yields C, the additional saving is another .0173. Most audit cost remains in strata 1 and 2, which are intentionally not given full risk labels. This shows why the canonical shared-information Stage 5 likelihood design may be more efficient than the split-stream baseline and must be compared on the same observation model.


## S5C-T22 — Action-level information design unifies split and shared measurements
The split-stream optimization is not globally optimal when one physical acquisition returns several observables. Define a finite action set A. An action a has cost c_a>0 and returns an observation X^a with law P^a_psi for unknown state psi in a broad parameter space Psi. The good set G_s and false-certificate set H_s are as in the joint decision problem. A bundle action may return (C,V,D) from the same experimental unit; its law is the *joint* P^a_psi. Separate calibration, audit and risk actions are distinct elements of A.

For any valid adaptive policy, any psi in G_s and phi in H_s, stopped-experiment KL and data processing give
\[
\sum_{a\in A} E_\psi[N_a(\tau)]D_{KL}(P^a_\psi\Vert P^a_\phi)
\ge \operatorname{kl}(1-\beta,\alpha).
\]
Normalize x_a=E N_a / kl(1-beta,alpha). Then every policy has expected cost at least kl(1-beta,alpha) times
\[
J(\psi)=\min_{x_a\ge0}\sum_a c_ax_a
\quad\text{s.t.}\quad
\sum_a x_aD_{KL}(P^a_\psi\Vert P^a_\phi)\ge1
\quad\forall\phi\in H_s.
\]
This is a semi-infinite linear program. It explicitly charges calibration, audit and risk acquisition while allowing one bundle to provide multiple channels. The disjoint-stream design is the restricted action set {C_j,A_j,R_j}; the canonical shared-label Stage 5 design is a restricted action set where one label action informs both the risk and structural nulls. Thus the two existing formulations are special cases of this action-level lower-bound framework.

Crucial accounting rule: if a bundle returns correlated (C,V,D), use KL(P^bundle_psi||P^bundle_phi), not the sum of marginal KLs. KL of a joint observation is at least each marginal KL by data processing, but it is not generally equal to the sum of marginal KLs unless the channels are conditionally independent under both states. This prevents double-counting information. If a full risk label also returns an exact audit flag, a bundle action may dominate separate risk and audit actions when its cost is no greater than the separate acquisition cost and its joint experiment is at least as informative. If calibration comes from a different source population or requires a destructive assay, that bundle may not exist.

For finite-alphabet actions, fixed K, compact separated G_s and H_s, and a unique continuous optimal allocation x*(psi), the Stage-5 pilot/confirmatory construction extends: use o(log(1/alpha)) pilot observations of every action to estimate psi; select x*(psihat); collect (1+zeta)log(1/alpha)x*_a fresh observations per action; and certify when the generalized likelihood ratio against H_s exceeds log(1/alpha)+sum_a d_a log(n_a+1), where d_a is the alphabet size. Conditional on the pilot, method-of-types bounds the false-certificate probability by alpha. Uniform separation and continuity give power tending to one and expected cost log(1/alpha)J(psi)+o(log(1/alpha)). This is a conditional extension of the existing Stage-5 T18 proof, not a new sequential-testing theorem. Continuous observations need an appropriate exponential-family or e-process argument; the finite-alphabet type-count proof does not automatically apply.

This action-level LP is the correct common benchmark for the next comparison: compute its lower-bound coefficient for (i) disjoint calibration/audit/risk actions, (ii) audit flags reused from full labels, and (iii) a genuine joint bundle. Compare each with an attainable upper procedure on the same joint observation model. The separate-stream KKT design remains a transparent conservative upper bound, not the final global optimum.


### Action-bundle numerical check
The action LP was solved on a three-channel Bernoulli toy model in [stage5_action_bundle_lp.py](../../scripts/stage5_action_bundle_lp.py); outputs are recorded in [results](../../results/stage5_action_bundle_lp/README.md). Separate-action coefficient was 23.21446. With a joint bundle cost of .8, the LP used the bundle for risk+calibration and a small audit-only action, reducing the coefficient to 17.55900 (24.36%). At bundle cost 1.06 or 1.5 it reverted to separate actions. This is a proof-of-concept for the action-level LP, not a BOF cost estimate; the toy bundle channels were conditionally independent.
