# Stage 26 — Critical target-channel heterogeneity and local cost asymptotics

**Date:** 2026-12-06  
**Status:** exact critical-radius argument established for the stated benchmark; local Fisher-QP solved numerically with an interior KKT residual below \(1.2\times10^{-15}\); finite-\(\delta\) checks are fixed-design numerical diagnostics. No directed-rounding certificate, no BOF validation, and no SCI novelty claim.

## Executive result

Stage 25 treated a proxy-only three-cohort model with cohort-specific channels and derived its own drift breakdown frontier. This extension adds priced paired status/proxy calibration actions for two anchors and constrains a target-specific channel relative to a shared calibration channel; it is a different, richer observation model. Stage 24 supplied the common-channel five-action benchmark, and Stage 26 quantifies how bounded target-channel drift changes its information-cost frontier.

For the synthetic benchmark
\[
q_0=0.30,\quad q_{\rm th}=0.35,\quad
f_0=0.10,\quad s_0=0.90,\quad
\pi_-^0=0.05,\quad \pi_+^0=0.90,
\]
allow the target channel to differ from the calibration channel by
\[
|f_T'-f'|\leq\delta,\qquad |s_T'-s'|\leq\delta.
\]
The exact non-identification threshold is
\[
\boxed{\delta_{\rm crit}=(q_{\rm th}-q_0)(s_0-f_0)=0.04.}
\]
For every \(\delta\geq0.04\), an unsafe parameter has exactly the same law under all five actions as the safe truth, so the characteristic information rate is zero.

Let \(\varepsilon=\delta_{\rm crit}-\delta\downarrow0\). The local Fisher-information game gives the benchmark coefficient
\[
\boxed{
\Gamma_c(\delta)
=
1.43144814211607\,\varepsilon^2+o(\varepsilon^2).
}
\]
Equivalently, in the convention \(\Gamma_c=(\mathcal K/2)\varepsilon^2+o(\varepsilon^2)\),
\[
\mathcal K=2.86289628423215.
\]
The corresponding characteristic cost coefficient diverges as
\[
\boxed{
\Gamma_c(\delta)^{-1}
\sim 0.698593243148666\,\varepsilon^{-2}.
}
\]

The quadratic KL/Fisher expansion is standard local asymptotic machinery. The candidate contribution is the explicit critical-radius and cost-allocation calculation for this nested target/calibration measurement architecture—not a new general LAN theorem. The coefficient is currently numerical, not interval-certified.

---

## 1. Model and five acquisition actions

The safe data-generating parameter is
\[
\theta_0=(q_0,f_0,s_0,\pi_-^0,\pi_+^0)
=(0.30,0.10,0.90,0.05,0.90),
\]
with target and calibration channels equal under the safe truth. Write \(\kappa_0=s_0-f_0=0.80\). The three proxy success probabilities are
\[
p_T^0=f_0+\kappa_0q_0=0.34,\quad
p_-^0=f_0+\kappa_0\pi_-^0=0.14,\quad
p_+^0=f_0+\kappa_0\pi_+^0=0.82.
\]

The five actions are
\[
\mathcal A=\{T_G,-_G,+_G,-_{VG},+_{VG}\}.
\]
The first three observe Bernoulli proxy outcomes in the target, negative-anchor and positive-anchor populations. The last two observe paired status/proxy outcomes in the two calibration populations. For an anchor with prevalence \(\pi\),
\[
P(V=1,G=1)=\pi s,\quad P(V=1,G=0)=\pi(1-s),
\]
\[
P(V=0,G=1)=(1-\pi)f,\quad P(V=0,G=0)=(1-\pi)(1-f).
\]
The costs are
\[
c=(0.30,0.20,0.20,2,2).
\]
The unsafe composite alternative has \(q'\geq q_{\rm th}\), the stated anchor-purity bounds, and valid probability/channel constraints. Its calibration channel is \((f',s')\), while its target channel is \((f_T',s_T')\), constrained by the two drift inequalities above.

For expenditure shares \(w\in\Delta_5\), define
\[
\Gamma_c(\delta)=
\sup_{w\in\Delta_5}
\inf_{\eta\in\Theta_U(\delta)}
\sum_{a=1}^5\frac{w_a}{c_a}
D_{\rm KL}(P_{\theta_0}^a\Vert P_\eta^a).
\tag{25.1}
\]
As in Stage 23–24, \(w_a\) denotes expenditure share, not sample-count share.

## 2. Exact critical heterogeneity radius

**Proposition 25.1 (critical radius for symmetric channel drift).**  
Under the benchmark assumptions, the smallest symmetric drift radius at which an unsafe parameter can be observationally equivalent to the safe truth is
\[
\delta_{\rm crit}=(q_{\rm th}-q_0)\kappa_0.
\]

**Proof.** If all five action laws agree, equality of either interior paired-anchor law identifies its prevalence, sensitivity and false-positive rate. Since both anchor prevalences are strictly between zero and one, equality of the paired laws forces
\[
f'=f_0,\quad s'=s_0,\quad
\pi_-'=\pi_-^0,\quad\pi_+'=\pi_+^0.
\]
The target proxy rate under an unsafe alternative is
\[
p_T'=(1-q')f_T'+q's_T'.
\]
The drift constraints imply \(f_T'\geq f_0-\delta\) and \(s_T'\geq s_0-\delta\). Hence, for \(q'\geq q_{\rm th}\),
\[
p_T'\geq(1-q')(f_0-\delta)+q'(s_0-\delta)
=f_0+\kappa_0q'-\delta
\geq p_T^0+\kappa_0(q_{\rm th}-q_0)-\delta.
\]
If \(\delta<\delta_{\rm crit}\), this lower bound is strictly greater than \(p_T^0\), so exact equality is impossible.

At \(\delta=\delta_{\rm crit}\), choose
\[
q'=q_{\rm th},\quad f'=f_0,\quad s'=s_0,\quad
\pi_\pm'=\pi_\pm^0,
\]
\[
f_T'=f_0-\delta_{\rm crit}=0.06,\qquad
s_T'=s_0-\delta_{\rm crit}=0.86.
\]
Then
\[
p_T'=0.06+(0.86-0.06)(0.35)=0.34=p_T^0,
\]
and all anchor laws are unchanged. Thus all five action laws coincide. The same alternative remains feasible for every larger \(\delta\). \(\square\)

For \(\delta<\delta_{\rm crit}\), no all-action observational equivalence exists. With strictly positive expenditure shares and a compact parameter space, the fixed-design infimum is therefore positive. At and above the critical radius, \(\Gamma_c(\delta)=0\), so no allocation or sequential rule can uniformly certify the unsafe boundary against this alternative.

The argument also establishes uniqueness of the zero-KL unsafe alternative at \(\delta_{\rm crit}\): equality in the displayed lower bound requires \(q'=q_{\rm th}\) and both target-channel drift inequalities to bind at their lower endpoints.

## 3. Local Fisher-information game

At the critical point, the least-favourable unsafe parameter is
\[
\eta^*=(q_{\rm th},f_0,s_0,\pi_-^0,\pi_+^0,
f_0-\delta_{\rm crit},s_0-\delta_{\rm crit}).
\]
Set \(\varepsilon=\delta_{\rm crit}-\delta\). The two active lower drift constraints imply, to first order,
\[
d f_T-d f\geq1,\qquad d s_T-d s\geq1,
\]
after dividing local parameter changes by \(\varepsilon\). Also \(dq\geq0\).

Use the reduced local coordinates
\[
y=(df,ds,d\pi_-,d\pi_+,dt_T)^\top,
\]
where \(dt_T\) is the first-order change in the target proxy success probability. Since
\[
dt_T=(1-q_{\rm th})df_T+q_{\rm th}ds_T+\kappa_0dq,
\]
the tangent constraints imply
\[
dt_T\geq1+(1-q_{\rm th})df+q_{\rm th}ds+\kappa_0dq.
\tag{25.2}
\]
The objective has no direct \(dq\) term; setting \(dq=0\) weakly relaxes (25.2). Thus the reduced local problem has
\[
a^\top y\geq1,\qquad
a=(-(1-q_{\rm th}),-q_{\rm th},0,0,1)^\top.
\tag{25.3}
\]

For each action,
\[
D_{\rm KL}(P_{\eta^*}^a\Vert P_{\eta^*+\varepsilon v}^a)
=\frac{\varepsilon^2}{2}v^\top I_av+o(\varepsilon^2),
\]
where \(I_a\) is the action-specific Fisher information matrix in the reduced coordinates. At the benchmark, define
\[
g_-=(0.95,0.05,0.80,0,0)^\top,\qquad
g_+=(0.10,0.90,0,0.80,0)^\top.
\]
The five matrices are
\[
I_T=\frac{e_5e_5^\top}{0.34(0.66)},\qquad
I_-=\frac{g_-g_-^\top}{0.14(0.86)},\qquad
I_+=\frac{g_+g_+^\top}{0.82(0.18)},
\]
\[
I_{-V}=\operatorname{diag}\left(
\frac{0.95}{0.10(0.90)},
\frac{0.05}{0.90(0.10)},
\frac{1}{0.05(0.95)},0,0\right),
\]
\[
I_{+V}=\operatorname{diag}\left(
\frac{0.10}{0.10(0.90)},
\frac{0.90}{0.90(0.10)},
0,\frac{1}{0.90(0.10)},0\right).
\]
The diagonal paired-action terms follow directly from the exact KL chain rule for \((V,G)\).

For an expenditure allocation \(w\), let
\[
H(w)=\sum_{a=1}^5\frac{w_a}{c_a}I_a.
\]
The local value function is the convex quadratic program
\[
C(w)=\inf_{a^\top y\geq1}\frac12y^\top H(w)y.
\tag{25.4}
\]
For interior \(w\), \(H(w)\) is positive definite and
\[
y(w)=\frac{H(w)^{-1}a}{a^\top H(w)^{-1}a},\qquad
C(w)=\frac{1}{2a^\top H(w)^{-1}a}.
\tag{25.5}
\]
The function \(C(w)\) is concave because it is the infimum, over \(y\), of functions linear in \(w\).

## 4. Numerical solution and global KKT check

Solving the outer simplex problem and refining the equal-gradient equations gives
\[
w^*=(0.4390104530,\ 0.1031107631,\ 0.0452754246,\
0.2478414921,\ 0.1647618672).
\]
The corresponding local direction is
\[
y^*=(-0.5346004377,-0.6099978927,
0.3447610102,0.3896843365,0.4390104530),
\]
and
\[
C(w^*)=1.431448142116073.
\]
All five outer derivatives are equal:
\[
\frac{1}{2c_a}(y^*)^\top I_a y^*
=1.431448142116073,\qquad a=1,\ldots,5,
\]
with numerical spread \(1.78\times10^{-15}\). Since \(C\) is concave and \(w^*\) is interior, exact satisfaction of these KKT equations would certify a global maximizer of the local game. The present computation is double-precision numerical evidence, not an interval proof.

The local drift constraint multiplier is \(2C(w^*)=2.8628962842\). The multiplier for the \(dq\geq0\) boundary is \(\kappa_0\,2C(w^*)=2.2903170274>0\), confirming that the threshold boundary is active at the benchmark solution. The eigenvalues of \(H(w^*)\) are
\[
(0.90568211,\ 2.03945266,\ 3.13363167,\ 6.52124856,\ 8.59261070),
\]
so the reduced local information matrix is well-conditioned and positive definite.

### Conditional local asymptotic conclusion

Under compactness, uniqueness of the zero-KL alternative at \(\delta_{\rm crit}\), local differentiability of the action laws, and positive definiteness of the reduced Fisher information, the local minimizers are forced into an \(O(\varepsilon)\) neighborhood of \(\eta^*\). Taylor expansion of the action KL divergences then gives the tangent-cone problem (25.4).

The lower bound is obtained by evaluating the outer supremum at \(w^*\) and minimizing the local quadratic form. For the matching upper bound, take the feasible local path with
\[
dq=0,\quad df_T=df+1,\quad ds_T=ds+1,
\]
and the other components given by \(y^*\). Its five cost-normalized action contributions are all \(C(w^*)\). Therefore every expenditure mixture has local objective \(C(w^*)\), yielding the matching upper bound. Subject to the stated regularity and the exact KKT root,
\[
\boxed{\Gamma_c(\delta_{\rm crit}-\varepsilon)
=C(w^*)\varepsilon^2+o(\varepsilon^2).}
\tag{25.6}
\]
This is a benchmark-specific local theorem. A fully formal manuscript proof should spell out the uniform local remainder and argmin-localization steps rather than relying on the summary above.

## 5. Finite-\(\varepsilon\) nonlinear checks

The script minimizes the original nonlinear five-action KL objective at the limiting allocation \(w^*\), warm-started from the local direction. It does **not** globally optimize the outer allocation for each finite \(\varepsilon\), and SLSQP is not a global certificate.

| \(\varepsilon\) | \(\delta\) | Fixed-design inner value / \(\varepsilon^2\) |
|---:|---:|---:|
| 0.020 | 0.020 | 1.42081043 |
| 0.010 | 0.030 | 1.42577102 |
| 0.005 | 0.035 | 1.42852399 |
| 0.002 | 0.038 | 1.43025850 |
| 0.001 | 0.039 | 1.43085004 |
| \(0^+\) | 0.040 | 1.43144814 (local QP limit) |

The ratios approach the local coefficient from below in these fixed-design runs. This is a numerical consistency check, not a proof of global finite-\(\varepsilon\) optimality.

## 6. Literature boundary and novelty assessment

The following results are close enough that the current contribution must be narrowly framed.

1. **Local asymptotic normality and Fisher geometry.** The quadratic KL expansion is standard; see van der Vaart (1998), *Asymptotic Statistics*, Chapters 7–9. Re-deriving a Fisher quadratic program is not a standalone novelty claim.
2. **Weak identification with bounds.** Gregory F. Cox (2025), “Weak identification with bounds in a class of minimum distance models,” *Journal of Econometrics* 252(A), 106111, DOI: [10.1016/j.jeconom.2025.106111](https://doi.org/10.1016/j.jeconom.2025.106111). This paper develops identification-robust inference that combines weak identification and parameter bounds. Its objective is inference in minimum-distance models, not the cost-optimal sequential certification rate studied here.
3. **Composite controlled sensing.** Deshmukh, Bhashyam and Veeravalli (2021), “Sequential controlled sensing for composite multihypothesis testing,” *Sequential Analysis* 40(2), 259–289, DOI: [10.1080/07474946.2021.1912525](https://doi.org/10.1080/07474946.2021.1912525). Composite hypotheses and KL-optimal sensing allocations are established.
4. **Selective verification and calibration.** Ham, Zhao, Jasin and Yang (2026), “Human-AI-Powered Hypothesis Testing: Cost-Aware Selective AI Scoring and Sequential Human Escalation,” [arXiv:2609.28859](https://arxiv.org/abs/2609.28859). The preprint already studies cost-aware selective verification, finite-sample testing, first-order cost optimality and paired pilot calibration for an unknown AI-output model.

The plausible distinction is the exact interaction among (i) a one-sided latent-risk threshold, (ii) a target channel that can drift relative to two imperfectly pure calibration cohorts, and (iii) a cost-optimal five-action certification frontier whose information rate collapses at an explicit observational-equivalence radius. This distinction remains a **candidate**, not an established originality claim. The generic quadratic rate and the existence of a critical radius are not, by themselves, enough to claim SCI Q2 novelty.

## 7. Reproducibility and next gates

Run:

    python scripts/stage26_critical_heterogeneity.py --output results/stage26_critical_heterogeneity/summary.json

The script reports the exact same-law construction, local Fisher matrices, local allocation, KKT residuals, and finite-\(\varepsilon\) fixed-design diagnostics.

Next:
1. Prove the local argmin localization and uniform Taylor remainder in full detail.
2. Replace double-precision KKT evidence with an interval-Newton/Krawczyk enclosure for \(w^*\), \(y^*\), positive definiteness and equal-gradient residuals.
3. Derive the asymmetric \((\delta_f,\delta_s)\) critical boundary and map changes in the active set.
4. Compare finite-sample sequential procedures at identical type-I/type-II targets and total measurement costs.
5. Validate whether target/calibration channel drift and the two anchor actions have physical meaning and measurable costs in independent BOF heats. The current ten heats remain development data, not external replication.

**Decision:** continue the project, but do not count Stage 26 as a completed Q2-level novelty result. Its value is a sharper, falsifiable mathematical module and a precise target for the next proof and validation work.


## 8. Scope clarification: one-sided versus two-sided drift

The parameter space in this stage is **one-sided**:

- The safe data-generating truth is fixed at the common-channel point, so
  \\(f_T=f_0,\\ s_T=s_0\\).
- Only the unsafe alternative is enlarged. It must satisfy
  \\( |f_T'-f'|\\leq\\delta\\) and
  \\( |s_T'-s'|\\leq\\delta\\).

The word *symmetric* in Sections 1–2 refers to using the same two-sided
\(L_\infty\) radius for the false-positive-rate and sensitivity coordinates
of the **unsafe alternative**. It does not mean that both the safe and unsafe
hypotheses independently receive a drift allowance. Under this one-sided
specification, the critical radius remains
\[
\delta_{\rm crit}^{\rm one\text{-}sided}
=(q_{\rm th}-q_0)(s_0-f_0)=0.04.
\]

A different, more conservative model would allow both hypotheses to have
independent target-channel offsets:
\[
d_f^{S},d_s^{S},d_f^{U},d_s^{U}\in[-\delta,\delta],
\]
where (S) and (U) denote safe and unsafe worlds, respectively. Conditional
on equal calibration-channel and anchor laws, each target proxy rate can then
move by at most \(\delta\) around its common-channel value. The safe and
unsafe target-rate intervals overlap exactly when
\[
(s_0-f_0)(q_{\rm th}-q_0)\leq 2\delta.
\]
For the benchmark, this gives
\[
\delta_{\rm crit}^{\rm two\text{-}sided}
=\frac{(0.90-0.10)(0.35-0.30)}{2}=0.02.
\]
At the boundary, one explicit equivalence construction uses
\(d_f^S=d_s^S=+\delta\) and
\(d_f^U=d_s^U=-\delta\), while keeping the calibration channels and anchor
prevalences equal across the two worlds.

These two radii are not contradictory: they correspond to different
hypothesis spaces. The Stage 26 coefficient
\(1.43144814211607\) and its local Fisher-QP derivation belong only to the
one-sided model. They must **not** be reused for the two-sided model without
re-deriving the tangent problem and its information matrices.

This distinction is a substantive modeling assumption, not a cosmetic
factor-of-two convention. Before using Stage 26 as a deployment guarantee,
the empirical protocol must justify why the safe reference channel can be
treated as fixed/common-channel, or else the two-sided model must replace it.
