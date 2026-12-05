# Stage 16 — Weak-identification cost frontier with an imperfect reference channel

**Date:** 2026-12-06  
**Status:** local asymptotic derivation, exact numerical profile-KL check, and conditional sequential construction. One-stratum synthetic submodel only; no BOF validation and no established novelty claim.

## Executive result

Consider a latent binary state \(V\sim\mathrm{Bernoulli}(q)\) and an imperfect reference measurement G with unknown sensitivity s and false-positive rate f. Write
\[
\kappa=s-f>0,\qquad h=P(G=1)=f+\kappa q.
\]
The target population supplies Bernoulli(h) observations at cost \(c_T\). Independently known-negative and known-positive anchor populations supply Bernoulli(f) and Bernoulli(s) observations at costs \(c_-\) and \(c_+\).

For the one-sided decision \(q\le q_0\) versus \(q\ge q_0\), let the true safe point be \(q=q_0-\Delta\), with \(\Delta>0\) small. The local least-favourable null can change f and s to partially offset the change in q.

For target and anchor counts \(n_T,n_-,n_+\), define
\[
A_T=h(1-h),\quad
A_-=(1-q)^2f(1-f),\quad
A_+=q^2s(1-s),
\]
and
\[
S(q,f,s;c)=
\sqrt{A_Tc_T}+\sqrt{A_-c_-}+\sqrt{A_+c_+}.
\]

The profiled local KL information is
\[
\boxed{
I_{\rm loc}(n,\Delta)
=
\frac{\kappa^2\Delta^2}
{2\left\{
A_T/n_T+A_-/n_-+A_+/n_+
\right\}}
\{1+o(1)\}.
}
\tag{1}
\]
Under total cost \(B=c_Tn_T+c_-n_-+c_+n_+\), the optimal allocation is
\[
\boxed{
n_j^*=
\frac{B}{S}\sqrt{\frac{A_j}{c_j}},
\qquad j\in\{T,-,+\},
}
\tag{2}
\]
and the maximum worst-case local information is
\[
\boxed{
I_{\rm loc}^*(B,\Delta)
=
\frac{\kappa^2\Delta^2B}{2S^2}\{1+o(1)\}.
}
\tag{3}
\]
Thus the high-power sequential certification cost has the local coefficient
\[
\boxed{
B^*(\alpha,\Delta,\kappa)
=
\frac{2S^2}{\kappa^2\Delta^2}
\log\frac1\alpha\{1+o(1)\},
}
\tag{4}
\]
provided the least-favourable alternative is the local boundary point and the regularity conditions below hold.

The \(\kappa^{-2}\) divergence quantifies the weak-identification penalty as the reference channel loses discrimination. This is a candidate local cost frontier, not yet a new general theory.

---

## 1. One-stratum submodel and decision problem

The latent state is
\[
V\sim\mathrm{Bernoulli}(q).
\]
The reference test has
\[
P(G=1\mid V=1)=s,\qquad
P(G=1\mid V=0)=f,
\]
with \(0<f<s<1\). Hence
\[
h=P(G=1)=f+(s-f)q=f+\kappa q.
\]

There are three independent observation streams:
- target units: \(G_T\sim\mathrm{Bernoulli}(h)\), cost \(c_T\);
- negative controls with known V=0: \(G_-\sim\mathrm{Bernoulli}(f)\), cost \(c_-\);
- positive controls with known V=1: \(G_+\sim\mathrm{Bernoulli}(s)\), cost \(c_+\).

The target cost \(c_T\) includes the cheap target acquisition and the reference measurement in this one-stratum reduction. All costs are strictly positive.

We test
\[
H_1:q\le q_0\quad\text{(safe)}
\qquad\text{against}\qquad
H_0:q\ge q_0\quad\text{(unsafe)}.
\]
At the true safe parameter, let
\[
q=q_0-\Delta,\qquad \Delta\downarrow0.
\]
The nuisance parameters f,s are unknown and belong to an interior compact set. In the weak-identification regime, \(\kappa=s-f\downarrow0\) while f remains bounded away from 0 and 1. The local alternative is allowed to perturb f and s within the nuisance parameter space.

This is a submodel of the broader imperfect-reference framework. Any procedure claiming uniform validity for the broader model must also work on this submodel, so its lower bound applies to the full model.

## 2. S16-T1 — Profiled local KL after nuisance adjustment

Suppose the sample counts are \(n_T,n_-,n_+\), all tending to infinity with proportions bounded away from zero. Consider the local false alternative
\[
q'=q+\Delta,\quad f'=f+\delta_f,\quad s'=s+\delta_s.
\]
The target mean under the alternative is
\[
h'=f'+(s'-f')q'.
\]
Expanding,
\[
h'-h
=(1-q)\delta_f+q\delta_s+\kappa\Delta
+\Delta(\delta_s-\delta_f).
\]
For \(\delta_f,\delta_s=O(\kappa\Delta)\), the last term is of smaller order, so
\[
h'-h=(1-q)\delta_f+q\delta_s+\kappa\Delta
+o(\kappa\Delta).
\]

For Bernoulli probabilities bounded away from zero and one,
\[
\operatorname{kl}(p,p+\varepsilon)
=\frac{\varepsilon^2}{2p(1-p)}+O(\varepsilon^3).
\]
Therefore the joint KL between the true and false observation laws is
\[
\begin{aligned}
K_n
=\frac12\Bigg[
&\frac{n_T\{(1-q)\delta_f+q\delta_s+\kappa\Delta\}^2}
{h(1-h)}\\
&+\frac{n_-\delta_f^2}{f(1-f)}
+\frac{n_+\delta_s^2}{s(1-s)}
\Bigg]
+o(N\kappa^2\Delta^2),
\end{aligned}
\tag{5}
\]
where \(N=n_T+n_-+n_+\).

Let
\[
w_T=\frac{n_T}{h(1-h)},\quad
w_-=\frac{n_-}{f(1-f)},\quad
w_+=\frac{n_+}{s(1-s)},\quad
a=\begin{pmatrix}1-q\\q\end{pmatrix},
\]
and \(W=\operatorname{diag}(w_-,w_+)\). The quadratic form inside (5), before the factor 1/2, is
\[
w_T(a^\top d+\kappa\Delta)^2+d^\top Wd,
\qquad d=(\delta_f,\delta_s)^\top.
\]
The first-order conditions give
\[
d^*=
-\frac{w_T\kappa\Delta}
{1+w_Ta^\top W^{-1}a}W^{-1}a.
\]
Equivalently,
\[
\delta_f^*
=-\frac{\kappa\Delta(1-q)f(1-f)/n_-}{D_n},
\]
\[
\delta_s^*
=-\frac{\kappa\Delta q\,s(1-s)/n_+}{D_n},
\]
where
\[
D_n=
\frac{h(1-h)}{n_T}
+\frac{(1-q)^2f(1-f)}{n_-}
+\frac{q^2s(1-s)}{n_+}.
\]

Substitution yields
\[
\inf_{\delta_f,\delta_s}K_n
=\frac{\kappa^2\Delta^2}{2D_n}
+o(N\kappa^2\Delta^2),
\]
which proves (1). The nuisance shifts are both negative: the false state increases q while reducing f and s so that the observable target mean h changes as little as possible.

The local expansion is uniform when f,s and h remain in a compact interior interval, the allocation proportions stay away from zero, and \(\Delta\to0\). Since the least-favourable nuisance shifts are O(\kappa\Delta), the constraint \(s'>f'\) remains satisfied for sufficiently small \(\Delta\).

## 3. S16-T2 — Optimal allocation across target and anchors

Let the total cost be
\[
B=c_Tn_T+c_-n_-+c_+n_+.
\]
By Cauchy–Schwarz,
\[
\begin{aligned}
S^2
&=\left(
\sum_{j\in\{T,-,+\}}
\sqrt{\frac{A_j}{n_j}}\sqrt{c_jn_j}
\right)^2\\
&\le
\left(\sum_j\frac{A_j}{n_j}\right)
\left(\sum_jc_jn_j\right).
\end{aligned}
\]
Thus
\[
D_n=\sum_j\frac{A_j}{n_j}\ge\frac{S^2}{B}.
\]
Equality holds precisely when
\[
n_j\propto\sqrt{\frac{A_j}{c_j}},
\]
giving (2). Substituting into (1) proves (3).

The cost shares are
\[
\frac{c_jn_j^*}{B}
=\frac{\sqrt{A_jc_j}}{S}.
\]
This is a Neyman-type allocation, but the three variance weights have a decision-specific interpretation:
- target uncertainty in h;
- negative-anchor uncertainty in f, amplified by \(1-q\);
- positive-anchor uncertainty in s, amplified by q.

If any one of the three streams is omitted, the unknown nuisance channel can absorb the local change in q and the profiled information collapses to zero. This is why both anchor types are indispensable in this submodel.

## 4. S16-T3 — Sequential minimax cost lower bound

Let \(\mathsf C\) be the event that the procedure certifies safety. Suppose
\[
P_\theta(\mathsf C)\ge1-\beta,\qquad
\sup_{\theta'\in H_0}P_{\theta'}(\mathsf C)\le\alpha.
\]
For any false alternative, the stopped KL chain rule gives
\[
D_{\rm KL}(\mathbb P_\theta^\pi\Vert
\mathbb P_{\theta'}^\pi)
=
E_\theta[N_T]\operatorname{kl}(h,h')
+E_\theta[N_-]\operatorname{kl}(f,f')
+E_\theta[N_+]\operatorname{kl}(s,s').
\]
The action-selection kernels cancel because the policy is the same under both parameters. Data processing gives
\[
D_{\rm KL}(\mathbb P_\theta^\pi\Vert
\mathbb P_{\theta'}^\pi)
\ge\operatorname{kl}(1-\beta,\alpha).
\]

Choose the local least-favourable nuisance shifts in (5) using the policy's expected counts. Applying (1)–(3) with
\[
B=E_\theta[c_TN_T+c_-N_-+c_+N_+]
\]
gives
\[
\boxed{
B\ge
\frac{2S^2}{\kappa^2\Delta^2}
\operatorname{kl}(1-\beta,\alpha)\{1+o(1)\}.
}
\tag{6}
\]
When \(\alpha\downarrow0\) and \(\beta\downarrow0\), the KL threshold is asymptotic to \(\log(1/\alpha)\), yielding (4).

This lower bound covers adaptive allocation because it is expressed in expected action counts. It is local: the least-favourable alternative is the boundary q'=q0 with nuisance parameters perturbed by O(\kappa\Delta).

## 5. S16-T4 — Matching pilot-plus-e-process construction

Under the additional assumptions that:
1. the nuisance parameter set is compact and interior;
2. the closest null point is the local boundary q'=q0;
3. the three observation streams are independent and have bounded Bernoulli log-likelihood increments;
4. the local profile-KL expansion is uniform over the considered joint sequence \((\kappa,\Delta)\);

a matching first-order construction is available.

Let \(L=\log(1/\alpha)\), and choose an independent pilot with
\[
m_L=\left\lceil
\frac{L^{2/3}}{\kappa^2\Delta^2}
\right\rceil
\]
observations in each stream, up to fixed positive pilot proportions. The pilot cost is
\[
O\left(\frac{L^{2/3}}{\kappa^2\Delta^2}\right),
\]
which is \(L^{-1/3}\) times the leading confirmatory cost.

The plug-in prevalence estimator
\[
\widehat q=\frac{\widehat h-\widehat f}
{\widehat s-\widehat f}
\]
satisfies
\[
\widehat q-q
=O_P\left(\frac{1}{\kappa\sqrt{m_L}}\right)
=O_P(\Delta L^{-1/3}),
\]
while
\[
\frac{\widehat\kappa-\kappa}{\kappa}
=O_P(\Delta L^{-1/3}).
\]
Thus both the safety margin and the channel separation can be estimated with relative error tending to zero.

Using the pilot estimates in (2), choose confirmatory counts
\[
n_j=
\left\lceil
(1+2\delta_L)
\frac{2\widehat S L}
{\widehat\kappa^2\widehat\Delta^2}
\sqrt{\frac{\widehat A_j}{c_j}}
\right\rceil,
\qquad \delta_L=L^{-1/8}.
\]
The pilot is excluded from the confirmatory likelihood. Define
\[
E_t=
\frac{L_t(\widehat\theta)}
{\sup_{q'\ge q_0,\ f',s'}L_t(q',f',s')}.
\]
Conditional on the pilot, for every fixed null \(\theta_0\), \(E_t\) is dominated by the likelihood-ratio martingale \(L_t(\widehat\theta)/L_t(\theta_0)\). Ville's inequality therefore gives type-I error at most \(\alpha\), uniformly over the composite null.

Under the true safe parameter, the local profile information has mean \(L(1+\delta_L)\). The pilot-induced numerator error is of order \(O_P(L^{1/3})\), while confirmatory fluctuations are \(O_P(\sqrt{L\log L})\) under the stated bounded finite-dimensional model. Since \(L\delta_L=L^{7/8}\) dominates both, power tends to one. The pilot cost is first-order negligible. Hence
\[
E_\theta[\mathrm{TotalCost}]
=
\frac{2S^2}{\kappa^2\Delta^2}
L\{1+o(1)\}.
\]
This matches (6) to first order.

**Important:** this is a local parametric theorem. It does not establish uniform optimality for arbitrary nonparametric covariate functions or for a null set whose global least-favourable point is not the local boundary.

## 6. Weak-identification phase diagram

Define the dimensionless information budget
\[
\mathfrak B=
\frac{B\kappa^2\Delta^2}{2S^2\log(1/\alpha)}.
\]
In the high-power local regime:
- if \(\limsup\mathfrak B<1\), the KL lower bound rules out vanishing type-II error;
- if \(\liminf\mathfrak B>1\), the pilot-plus-e-process construction can achieve vanishing type-II error;
- the boundary \(\mathfrak B=1\) requires second-order analysis.

Thus the critical budget scales as
\[
B_{\rm crit}\asymp
\frac{\log(1/\alpha)}{\kappa^2\Delta^2}.
\]
Halving the risk margin \(\Delta\) costs approximately four times as much. Halving the reference informativeness \(\kappa\) also costs approximately four times as much, up to the smooth change in S.

At \(\kappa=0\), G is independent of V. If the only information about V comes from this channel, q is not identified and no finite uniform certificate is possible. The divergence in (4) is the quantitative approach to this non-identifiable boundary.

## 7. Numerical verification

Synthetic truth:
\[
q=0.25,\quad f=0.10,\quad s=0.90,\quad\kappa=0.80,
\]
with costs
\[
(c_T,c_-,c_+)=(1,2,3).
\]
Then
\[
(A_T,A_-,A_+)=(0.2100,0.050625,0.005625),
\quad S=0.90635943.
\]

Optimal sample counts per unit total cost:
\[
(n_T,n_-,n_+)/B
=(0.505602,\ 0.175536,\ 0.047775).
\]
Corresponding cost shares:
\[
(50.56\%,\ 35.11\%,\ 14.33\%).
\]
The leading cost coefficient is
\[
\frac{2S^2}{\kappa^2}=2.567148
\]
per unit \(\log(1/\alpha)/\Delta^2\).

The exact nuisance-profiled Bernoulli KL was minimized numerically over (f',s') and compared with the local quadratic expression:

| Risk gap Δ | Exact KL per unit cost | Local approximation | Exact / local |
|---:|---:|---:|---:|
| 0.100 | 0.00336167 | 0.00389537 | 0.8630 |
| 0.050 | 0.00093630 | 0.00097384 | 0.9614 |
| 0.020 | 0.00015471 | 0.00015581 | 0.9929 |
| 0.010 | 0.00003887 | 0.00003895 | 0.9978 |
| 0.005 | 0.000009731 | 0.000009738 | 0.9993 |
| 0.002 | 0.000001558 | 0.000001558 | 0.9998 |

The ratio converges to one as the risk gap shrinks, as predicted by the local expansion.

With q=.25, f=.10 and costs (1,2,3), the weak-identification coefficient changes as follows:

| κ=s−f | s | Cost coefficient \(2S^2/\kappa^2\) |
|---:|---:|---:|
| 0.8 | 0.9 | 2.5671 |
| 0.4 | 0.5 | 10.9209 |
| 0.2 | 0.3 | 38.1677 |
| 0.1 | 0.2 | 135.1769 |

The increase is approximately quadratic in \(1/\kappa\), with smooth variation in S.

Reproduction:
\`python scripts/stage16_weak_id_cost_frontier.py\`

## 8. Novelty boundary and next gate

The efficient-information expression in (1) is a Schur complement of the Fisher information matrix. The allocation in (2) is Neyman allocation. The delta-method variance of \((\widehat h-\widehat f)/(\widehat s-\widehat f)\) produces the same denominator. Therefore neither the local quadratic formula nor the square-root allocation should be claimed as a new general principle.

Salim and Welsh (2009) already optimize two-phase prevalence designs without a gold standard using latent-class Fisher information. The candidate extension here is the **sequential, uniform-error-controlled cost frontier as both the decision margin and reference informativeness shrink**, with a matching pilot-plus-e-process construction. Whether this is genuinely beyond established sequential controlled sensing and latent-class design remains to be tested.

Next:
1. Compare the local coefficient and pilot allocation directly with Salim–Welsh's two-phase latent-class design and Deshmukh et al.'s controlled-sensing lower bound.
2. Extend the one-stratum lower bound to a continuous covariate \(\eta(x)\), identifying the least-favourable nuisance perturbation as a function of x.
3. Check whether the \(\kappa^{-2}\Delta^{-2}\) coefficient survives when the target proxy W is informative and selectively determines the verification propensity.
4. If the continuous extension reduces to a standard efficient-information/Neyman design, downgrade the novelty claim.

**Decision:** REVISE AND CONTINUE. This is a useful local theorem and a quantitative weak-identification diagnosis, but not yet a demonstrated SCI Q2 contribution. No BOF validation. The old competition repository remains untouched.
