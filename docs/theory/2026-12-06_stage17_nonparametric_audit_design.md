# Stage 17 — Nonparametric continuous-covariate verification: coverage necessity and optimal propensity

**Date:** 2026-12-06  
**Status:** local nonparametric derivation, global propensity optimization, and synthetic numerical checks. No BOF validation. This stage tests whether the Stage 14 bang-bang result survives when the latent risk regression is unrestricted.

## Executive result

Stage 14's bang-bang verification rule is valid for its compact, restricted false-parameter class. It is not valid as a universal rule when \(\eta(x)=P(V=1\mid X=x)\) is an unrestricted function.

In the nonparametric model, a false state can move risk into covariate regions that are never verified. This gives an exact non-identification obstruction. Even when every region has positive verification probability, the local worst-case information is governed by
\[
V(r)=\int\frac{h(x)(1-h(x))}{r(x)}\,P_X(dx).
\]
If this integral is infinite, the local minimax information is zero.

For \(V(r)<\infty\), the optimal propensity for a fixed target-stream cost is
\[
\boxed{
r^*(x)=\min\left\{1,\tau\sqrt{\frac{h(x)(1-h(x))}{c_G(x)}}\right\},
}
\]
where the scalar \(\tau>0\) solves
\[
\boxed{\tau^2=\frac{C_T(r^*)}{V(r^*)},\qquad
C_T(r)=c_0+\int c_G(x)r(x)P_X(dx).}
\]
This is a capped square-root allocation, not the bang-bang rule from a finite-dimensional alternative family. It is a Neyman-type structure, so its general allocation form is not claimed as new. The new point in this project is the exact connection between uniform risk certification, nonparametric coverage, unknown reference calibration, and the resulting local cost frontier.

---

## 1. Nonparametric model

Let \(X\sim P_X\) on a compact covariate space. The latent risk regression
\[
\eta(x)=P(V=1\mid X=x)
\]
is unrestricted apart from \(\epsilon\le\eta(x)\le1-\epsilon\).

The imperfect reference channel has unknown sensitivity s and false-positive rate f:
\[
h(x)=P(G=1\mid X=x)=f+\kappa\eta(x),
\qquad \kappa=s-f>0.
\]
The decision-relevant prevalence is
\[
q=\int\eta(x)P_X(dx).
\]

Every target unit supplies X at cost c0. After observing X=x, G is acquired with predictable probability r(x), at incremental cost cG(x). There are also independently known-status positive and negative anchors, with Bernoulli means s and f and costs c+ and c-.

The target data law under a fixed propensity r observes X always and G only on the selected fraction r(x). For a local alternative with conditional reference mean h'(x), the target KL per target unit is
\[
D(P_X\Vert Q_X)+
\int r(x)\operatorname{kl}(h(x),h'(x))P_X(dx).
\]
For the submodel used below, \(Q_X=P_X\).

## 2. S17-T1 — Exact coverage obstruction

### Proposition

Suppose there is a measurable set B with \(P_X(B)>0\) and r(x)=0 on B. Suppose also that \(\eta(x)\) is bounded away from its upper boundary on B. Then for sufficiently small \(\Delta>0\), there exists an alternative \(\eta'\) such that
\[
\int\eta'(x)dP_X=q+\Delta,
\]
while the entire observed-data law is identical under \(\eta\) and \(\eta'\), provided f,s and \(P_X\) are unchanged.

### Proof

Set
\[
\eta'(x)=
\begin{cases}
\eta(x)+\Delta/P_X(B),&x\in B,\\
\eta(x),&x\notin B.
\end{cases}
\]
For sufficiently small \(\Delta\), \(\eta'\) remains in the allowed interval. Its integral increases by exactly \(\Delta\).

On \(B\), G is never observed because r=0. Outside B, \(\eta'=\eta\), so the conditional distribution of every observed G is unchanged. X has the same law and the anchor channel is unchanged. Thus the transcript distributions are identical, despite different q. No procedure can uniformly distinguish the safe and unsafe worlds. \(\square\)

Consequently, in an unrestricted nonparametric model, any fixed design with a positive-mass blind region cannot provide a uniform risk certificate across all allowed \(\eta\).

## 3. S17-T2 — Profiled local information under a continuous propensity

Consider a local alternative
\[
q'=q+\Delta,\quad
f'=f+\delta_f,\quad
s'=s+\delta_s,\quad
\eta'(x)=\eta(x)+\delta\eta(x),
\]
subject to
\[
\int\delta\eta(x)P_X(dx)=\Delta.
\]

To first order,
\[
\delta h(x)
=(1-\eta(x))\delta_f+\eta(x)\delta_s
+\kappa\delta\eta(x).
\]
Write
\[
w(x)=h(x)(1-h(x)),\qquad
g(x)=(1-\eta(x))\delta_f+\eta(x)\delta_s,
\]
and \(z(x)=\delta h(x)\). The integral constraint becomes
\[
\int z(x)P_X(dx)
=\kappa\Delta+(1-q)\delta_f+q\delta_s
=:m.
\]

For nT target units, the quadratic target KL is
\[
\frac{n_T}{2}\int\frac{r(x)z(x)^2}{w(x)}P_X(dx).
\]
By Cauchy–Schwarz,
\[
\left(\int z\,dP_X\right)^2
\le
\left(\int\frac{r z^2}{w}\,dP_X\right)
\left(\int\frac{w}{r}\,dP_X\right).
\]
Define
\[
V(r)=\int\frac{w(x)}{r(x)}P_X(dx).
\]
If V(r) is finite, equality is attained at
\[
z^*(x)=\frac{m}{V(r)}\frac{w(x)}{r(x)}.
\]
Therefore the minimum target quadratic information, for fixed \(\delta_f,\delta_s\), is
\[
\frac{n_Tm^2}{2V(r)}.
\]

Adding the two anchor contributions gives
\[
\frac12\left[
\frac{n_T\{\kappa\Delta+(1-q)\delta_f+q\delta_s\}^2}{V(r)}
+\frac{n_-\delta_f^2}{f(1-f)}
+\frac{n_+\delta_s^2}{s(1-s)}
\right].
\]
The same two-dimensional quadratic minimization as Stage 16 yields
\[
\boxed{
I_{\rm loc}(r,n)
=
\frac{\kappa^2\Delta^2}
{2\left\{
V(r)/n_T+
A_-/n_-+
A_+/n_+
\right\}}\{1+o(1)\},
}
\tag{1}
\]
where
\[
A_-=(1-q)^2f(1-f),\qquad
A_+=q^2s(1-s).
\]

If r=0 on a set of positive P_X measure, V(r)=infinity and the local information is zero, consistent with S17-T1. More generally, r>0 almost everywhere is not enough if \(\int w/r\,dP_X=\infty\). Finite local uniform information requires V(r)<infinity.

## 4. S17-T3 — Joint target/anchor cost frontier

For a fixed propensity r, one target unit costs
\[
C_T(r)=c_0+\int c_G(x)r(x)P_X(dx).
\]
The effective target variance factor in (1) is V(r). Applying Cauchy–Schwarz across the target, negative-anchor and positive-anchor streams gives
\[
\begin{aligned}
S(r)
={}&\sqrt{C_T(r)V(r)}
+\sqrt{A_-c_-}+\sqrt{A_+c_+},\\
\boxed{
B^*(r)
={}&\frac{2S(r)^2}{\kappa^2\Delta^2}
\log\frac1\alpha\{1+o(1)\}.
}
\end{aligned}
\tag{2}
\]
The anchor terms do not depend on r, so optimizing the propensity reduces to
\[
\min_{0<r\le1}
F(r):=
\left(c_0+\int c_G r\,dP_X\right)
\left(\int\frac{w}{r}\,dP_X\right).
\tag{3}
\]

## 5. S17-T4 — Global solution of the nonparametric propensity problem

### Theorem

Assume c0>0, w and cG are continuous and bounded away from zero and infinity. Then (3) has a minimizer of the form
\[
\boxed{
r^*(x)=\min\left\{1,\tau\sqrt{\frac{w(x)}{c_G(x)}}\right\},
}
\tag{4}
\]
where \(\tau\) is the unique positive solution of
\[
\boxed{
\tau^2=\frac{C_T(r_\tau)}{V(r_\tau)}.
}
\tag{5}
\]

### Proof

Use the scalar identity
\[
\sqrt{CV}=\inf_{\lambda>0}\frac12
\left(\lambda C+\frac V\lambda\right).
\]
Then
\[
\begin{aligned}
\inf_r\sqrt{C_T(r)V(r)}
=\frac12\inf_{\lambda>0}\Bigg[
&\lambda c_0\\
&+\inf_{0<r\le1}
\int\left\{\lambda c_G(x)r(x)
+\frac{w(x)}{\lambda r(x)}\right\}dP_X
\Bigg].
\end{aligned}
\]
For fixed lambda, the integrand is separable in x. Its unconstrained minimizer solves
\[
\lambda c_G(x)-\frac{w(x)}{\lambda r(x)^2}=0,
\]
so
\[
r_\lambda(x)=
\min\left\{1,\frac1\lambda\sqrt{\frac{w(x)}{c_G(x)}}\right\}.
\]
Set \(\tau=1/\lambda\), giving (4).

The remaining scalar objective is strictly convex in lambda under the stated positive bounds. Its derivative is
\[
\frac12\left[
c_0+
\int_{\{w>\lambda^2c_G\}}
\left(c_G(x)-\frac{w(x)}{\lambda^2}\right)dP_X
\right].
\]
It is negative for sufficiently small lambda and tends to c0/2>0 for large lambda. It therefore has a unique zero. Rewriting this first-order condition in terms of \(r_\tau\) gives (5). The scalar minimization and pointwise minimization together establish global optimality. \(\square\)

The cap at one is important: expensive covariate regions receive partial verification; sufficiently informative and inexpensive regions are fully verified. Unlike the restricted finite-dimensional Stage 14 model, the unrestricted \(\eta(x)\) model has \(r^*(x)>0\) almost everywhere. A positive-mass blind region would otherwise permit an undetectable risk shift.

## 6. Numerical example

Take
\[
X\sim U[0,1],\quad
h(x)=0.2+0.2x,\quad
f=0.1,\quad s=0.9.
\]
Then
\[
\eta(x)=0.125+0.25x,\quad q=0.25,\quad\kappa=0.8.
\]
Let
\[
c_0=0.05,\quad c_G(x)=1+10x,\quad c_-=2,\quad c_+=3.
\]

The scalar solution is
\[
\tau=3.47022736.
\]
The optimal propensities are:

| x | 0 | 0.2 | 0.4 | 0.6 | 0.8 | 1 |
|---:|---:|---:|---:|---:|---:|---:|
| r*(x) | 1.0000 | 0.8557 | 0.6968 | 0.6118 | 0.5552 | 0.5126 |

Thus every covariate region receives positive verification, but expensive regions receive a lower rate.

The target cost and effective variance factors are
\[
C_T(r^*)=3.81038440,\qquad
V(r^*)=0.31641199.
\]
The total square-root coefficient, including anchors, is
\[
S(r^*)=1.54612340.
\]
The local total-cost coefficient is
\[
\frac{2S(r^*)^2}{\kappa^2}=7.47030494
\]
per unit \(\log(1/\alpha)/\Delta^2\).

The optimal cost shares are:
- target stream: 71.02%;
- negative anchors: 20.58%;
- positive anchors: 8.40%.

### Discretization and direct optimization

Midpoint discretization from 20 to 320 bins was compared with direct numerical optimization of the discretized product (3). The direct optimizer reproduces the capped square-root solution exactly to displayed precision. The continuous \(\sqrt{C_TV}\) value is 1.09802154; the 320-bin value is 1.09802186.

### Exact blind-region counterexample

If r(x)=0 on [0.8,1], that region has probability 0.2. Increase eta by 0.1 on that interval and leave it unchanged elsewhere. Then
\[
q:0.25\longrightarrow0.27,
\]
while every observed X, every audited G, and both anchor distributions remain exactly unchanged. This is a finite, exact non-identification example, not an asymptotic approximation.

## 7. Interpretation relative to Stage 14

Stage 14 assumes a compact restricted family of alternatives. Its least-favourable measure produces a fixed information-value function B_mu(x), and the linear acquisition LP gives a bang-bang rule.

Here \(\eta(x)\) is unrestricted. The least-favourable alternative can choose where to place the risk increase. The target information is therefore obtained by minimizing a quadratic functional over all perturbation functions with a fixed integral. This changes the design problem from a linear occupation-measure LP to the product functional (3), and changes the optimal policy from bang-bang to a positive capped square-root propensity.

Neither rule is universally correct. The choice depends on the structural model imposed on \(\eta(x)\). A manuscript must state and justify that model before reporting an “optimal” audit policy.

## 8. Novelty and application limits

The square-root propensity resembles classical Neyman allocation and optimal two-phase validation. It is not claimed as a new general allocation rule. The potentially differentiating result is the exact coverage obstruction and the local sequential certification cost frontier with unknown reference calibration under an unrestricted covariate risk function.

The model still assumes:
- a correctly specified Bernoulli reference channel;
- independent representative target and anchor samples;
- known-status positive and negative anchors;
- a known covariate distribution P_X;
- interior risk functions for local perturbations.

The current BOF files do not provide validated known-status anchors or a general physical structural-failure label. These results remain synthetic and cannot be used as industrial certification claims.

**Decision:** CONTINUE, but keep novelty provisional. Next compare (3) against existing two-phase prevalence and validation allocations under identical loss/error objectives, then extend the local lower bound to the actual cheap proxy W and heat-level sampling. No SCI Q2 readiness claim. The old competition repository remains untouched.
