# Stage 12 — Sharp small-cost asymptotics, continuous covariates, imperfect reference calibration, and non-oracle design

**Date:** 2026-12-06  
**Status:** conditional theory, synthetic numerical verification, and literature audit. No BOF validation. This note narrows the Stage 11 claims and records assumptions needed for publication-grade proofs.

## Executive result

Four extensions are developed.

1. Under a compact interior finite-dimensional model and a polyhedral false set, the free-proxy limit has a generic **square-root convergence rate**:
   \[
   0\le J(c_0)-J_0\le C\sqrt{c_0}+O(c_0).
   \]
   The exponent is sharp: an explicit one-dimensional example satisfies
   \[
   J(c_0)=J_0+3.0418287\sqrt{c_0}+o(\sqrt{c_0}).
   \]
2. The free-proxy audit allocation is a semi-infinite covering LP. Its dual is a least-favourable distribution over false states. Complementary slackness characterizes which strata should be audited; with K finite strata, a dual optimizer can be chosen with at most K support points.
3. For continuous covariates, the same problem becomes a measure-valued LP. In a local small-margin Bernoulli model, the optimal audit-intensity density has the Neyman-type shape \(\sqrt{\eta(x)(1-\eta(x))/c(x)}\).
4. If the purported gold-standard channel has unknown sensitivity and specificity, two imperfect tests in one population need not identify the true violation prevalence. A concrete pair of latent worlds has exactly the same observed 2x2 table but opposite safety decisions. Calibration anchors must therefore enter the information-cost LP as paid actions.

A separate non-oracle experiment counts pilot cost. It confirms a finite-budget exploration/pilot trade-off, but the pilot-optimal sample size is model- and budget-dependent.

---

## 1. Notation and Stage 11 baseline

Let the cheap observation be \(X\in\{1,\ldots,K\}\), with true cell probabilities \(p_i>0\). The latent exact violation label is \(V\in\{0,1\}\), with
\[
\eta_i=P(V=1\mid X=i).
\]
A cheap unit costs \(c_0>0\). After seeing X=i, an exact verification can be purchased at incremental cost \(c_i>0\). For a false alternative \(Q=(u,\zeta)\), define
\[
K(Q)=D_{\rm KL}(p\Vert u),\qquad
k_i(Q)=\operatorname{kl}(\eta_i,\zeta_i).
\]
The false-certificate set \(\mathcal H\) is a compact subset of a finite-dimensional interior probability simplex. The normalized lower-bound program is
\[
J(c_0)=\inf_{x\ge0,y\ge0}
\left\{c_0x+\sum_i c_i y_i:
\begin{array}{l}
xK(Q)+\sum_i y_i k_i(Q)\ge1,\quad Q\in\mathcal H,\\
0\le y_i\le p_i x
\end{array}\right\}.
\]
Here x and y_i are expected acquisition counts per unit of the KL testing threshold. The constraint \(y_i\le p_i x\) records that a gold-standard measurement can only be purchased after a cheap unit arrives in stratum i.

Let
\[
\mathcal H_p=\{(u,\zeta)\in\mathcal H:u=p\}.
\]
The free-proxy limit is
\[
J_0=\inf_{y\ge0}
\left\{\sum_i c_i y_i:
\sum_i y_i\operatorname{kl}(\eta_i,\zeta_i)\ge1
\ \forall (p,\zeta)\in\mathcal H_p\right\}.
\]
Since \(\mathcal H_p\subseteq\mathcal H\), \(J(c_0)\ge J_0\). Stage 11 proved convergence under compactness; the following result sharpens its rate.

## 2. S12-T1 — Square-root convergence rate

### Assumptions

(A1) The parameter space is compact and interior: every cell probability of p and u, and every conditional probability \(\eta_i,\zeta_i\), lies in \([\epsilon,1-\epsilon]\) for some \(\epsilon>0\).

(A2) \(\mathcal H=\bigcup_{j=1}^J\mathcal H_j\) is a finite union of compact polyhedra. The fiber \(\mathcal H_p\) is nonempty.

(A3) The map \(Q\mapsto k(Q)\) is Lipschitz on the parameter space.

(A4) For each component \(\mathcal H_j\) intersecting \(\mathcal H_p\), a Hoffman error bound holds:
\[
\operatorname{dist}(Q,\mathcal H_p)\le C_H\|u-p\|,
\qquad Q\in\mathcal H_j.
\]
For components disjoint from \(\mathcal H_p\), compactness implies \(K(Q)\ge\kappa_0>0\).

### Theorem

Under (A1)–(A4), if \(0<J_0<\infty\), there is a finite constant C such that, for sufficiently small \(c_0\),
\[
\boxed{0\le J(c_0)-J_0\le C\sqrt{c_0}+O(c_0).}
\]

If \(\mathcal H_p=\varnothing\), then \(J_0=0\) and \(J(c_0)=O(c_0)\).

### Proof

Let \(y^*\) solve the free-proxy program. Let \(L_y\) be a Lipschitz constant for \(Q\mapsto y^*\cdot k(Q)\). For any \(Q\in\mathcal H_j\) with \(\mathcal H_j\cap\mathcal H_p\ne\varnothing\), choose a nearest \(Q_0=(p,\zeta_0)\in\mathcal H_p\). Since \(y^*\cdot k(Q_0)\ge1\),
\[
y^*\cdot k(Q)\ge1-L_y\operatorname{dist}(Q,\mathcal H_p)
\ge1-L_yC_H\|u-p\|.
\]
Set \(y_\delta=(1+\delta)y^*\), \(0<\delta\le1\), and write \(h=\|u-p\|\). Then
\[
1-y_\delta\cdot k(Q)
\le -\delta+(1+\delta)L_yC_Hh
\le -\delta+2Lh,
\]
where \(L=L_yC_H\).

Pinsker's inequality gives
\[
K(Q)=D_{\rm KL}(p\Vert u)\ge\tfrac12\|p-u\|_1^2
\ge\tfrac12h^2.
\]
Consequently,
\[
xK(Q)+y_\delta\cdot k(Q)-1
\ge \tfrac{x}{2}h^2+ \delta-2Lh.
\]
The right side is nonnegative for every h whenever \(x\ge2L^2/\delta\). For components disjoint from the fiber, choose additionally \(x\ge1/\kappa_0\), which handles them using proxy information alone. For sufficiently small \(\delta\), \(y_{\delta,i}\le p_i x\) because p_i is bounded below and x is of order \(1/\delta\).

Thus
\[
J(c_0)\le(1+\delta)J_0+c_0\max(2L^2/\delta,1/\kappa_0).
\]
Taking \(\delta\asymp\sqrt{c_0}\) proves the upper bound. The lower bound \(J(c_0)\ge J_0\) follows because every feasible point for J(c0) must satisfy the constraints on \(\mathcal H_p\). If the fiber is empty, compactness gives \(\inf_{Q\in\mathcal H}K(Q)>0\), so y=0 and finite x suffice, yielding J(c0)=O(c0). □

### Sharpness: an explicit local path

Let the true cheap marginal be Bernoulli(p), p=1/2, and the true conditional violation probability be \(\eta=0.2\). A false state is indexed by h in [0,0.2] and \(\zeta\ge z_0-ah\), where \(z_0=0.6\), \(a=0.5\). The false fiber is h=0, \(\zeta\ge z_0\). Let the gold-verification cost be one.

For a fixed gold allocation y, the least proxy count is
\[
x(y)=\sup_{0<h\le0.2}
\frac{[1-y\operatorname{kl}(\eta,z_0-ah)]_+}
{\operatorname{kl}(p,p+h)}.
\]
Therefore
\[
J(c_0)=\inf_{y\ge y_0}\{y+c_0x(y)\},
\qquad y_0=\frac1{k_0},\quad k_0=\operatorname{kl}(\eta,z_0).
\]
Let \(k'_0=(z_0-\eta)/(z_0(1-z_0))\) and \(C_p=1/[2p(1-p)]\). Taylor expansion gives
\[
\operatorname{kl}(\eta,z_0-ah)=k_0-ak'_0h+O(h^2),
\quad
\operatorname{kl}(p,p+h)=C_ph^2+O(h^3).
\]
Writing y=y0+e, the local maximization yields
\[
x(y)\sim \frac{A}{e},\qquad
A=\frac{a^2(k'_0)^2}{4C_pk_0^3}.
\]
Minimizing \(e+c_0A/e\) gives
\[
\boxed{J(c_0)=J_0+2\sqrt{A}\sqrt{c_0}+o(\sqrt{c_0}).}
\]
For the stated parameters, J0=2.9868998749, A=2.3131804595 and the square-root coefficient is 3.0418286996. Numerical optimization at c0 from 10^-2 to 10^-6 gives \((J(c_0)-J_0)/\sqrt{c_0}\) decreasing from 3.08973 to 3.04234. This establishes sharpness of the generic exponent; it does not say every model has a square-root leading term. If the local information loss along the false boundary is second order rather than first order, an O(c0) rate can occur.

---

## 3. S12-T2 — Dual structure and active verification strata

The free-proxy primal is a semi-infinite covering LP:
\[
\min_{y\ge0}c^\top y
\quad\text{s.t.}\quad
y^\top k(\zeta)\ge1\quad\forall\zeta\in\mathcal H_p.
\]
Its dual is
\[
\boxed{
\max_{\mu\ge0}\mu(\mathcal H_p)
\quad\text{s.t.}\quad
\int_{\mathcal H_p}k_i(\zeta)\,\mu(d\zeta)\le c_i,
\quad i=1,\ldots,K.
}
\]
Here \(\mu\) is a finite nonnegative measure over false states. Under compactness, continuity and feasibility, standard semi-infinite LP duality gives equality of primal and dual values.

Complementary slackness gives:

1. \(\mu^*\) is supported on least-favourable false states:
   \[
   \operatorname{supp}(\mu^*)\subseteq
   \{\zeta:y^{*\top}k(\zeta)=1\}.
   \]
2. If \(y_i^*>0\), then the corresponding dual cost constraint binds:
   \[
   \int k_i(\zeta)\,\mu^*(d\zeta)=c_i.
   \]

Thus the optimum spends verification cost only on strata whose marginal information resource is exhausted. The dual measure describes a least-favourable mixture of unsafe states that makes the audit allocation just sufficient.

For finite K, a dual optimizer can be selected with at most K support points. To see this, normalize \(\mu^*\) by its positive mass. Its moment vector lies in the convex hull of \(\{k(\zeta):\zeta\in\mathcal H_p\}\). At least one dual resource constraint must bind, otherwise the measure could be scaled up. The moment vector therefore lies on a face of affine dimension at most K−1, and Carathéodory's theorem gives a representation using at most K points.

For c0>0, the dual of the Stage 11 program is
\[
\max_{\mu,\lambda\ge0}\mu(\mathcal H)
\]
subject to
\[
\int K(Q)\,\mu(dQ)+\sum_i p_i\lambda_i\le c_0,
\qquad
\int k_i(Q)\,\mu(dQ)-\lambda_i\le c_i.
\]
As c0 decreases to zero, the first constraint forces the dual measure onto the equal-proxy fiber and forces \(\lambda_i=0\), recovering the free-proxy dual. This gives a direct primal-dual explanation of the limit.

### Numerical KKT check

For p=(0.8,0.2), eta=(0.1,0.9), qmax=0.30 and verification costs c=(1,4), the single-constraint free-proxy solution has:

- Optimal cost shares: (0.79598569, 0.20401431).
- Least-favourable alternative: zeta=(0.13660282, 0.95358873).
- KL per unit cost in both strata: 0.00617721054.
- J0=161.88536778.
- Primal audit counts per unit log-error threshold: y=(128.85844, 8.25673), with c'y=161.88537 and y'k=1.
- A one-point dual measure of mass 161.88537 uses exactly (1,4) units of the two dual information budgets.

This is a numerical primal-dual equality check, not a general proof beyond the theorem above.

---

## 4. S12-T3 — Continuous covariates and measure-valued allocation

Let X take values in a standard Borel space with law P_X. Let eta(x)=P(V=1|X=x) and let c(x)>0 be the incremental cost of verifying a target unit after observing X=x. A predictable audit policy uses probability r(x) in [0,1]. For a false alternative Q with marginal Q_X and conditional violation probability zeta(x), the per-unit information and cost are
\[
I(P,Q;r)=D_{\rm KL}(P_X\Vert Q_X)
+\int r(x)\operatorname{kl}(\eta(x),\zeta(x))\,P_X(dx),
\]
\[
C(P;r)=c_0+\int r(x)c(x)\,P_X(dx).
\]
The information-cost design maximizes \(\inf_{Q\in\mathcal H}I(P,Q;r)/C(P;r)\).

In the free-proxy limit, let \(\nu(dx)\) denote expected gold-standard audit intensity per unit log-error threshold. It is absolutely continuous with respect to P_X, because a unit can only be verified after it arrives from the target population. The measure LP is
\[
J_0=\inf_{\nu\ll P_X}\int c(x)\nu(dx)
\]
subject to
\[
\int\operatorname{kl}(\eta(x),\zeta(x))\,\nu(dx)\ge1
\quad\forall Q\in\mathcal H_{P_X},
\]
where \(\mathcal H_{P_X}\) contains false alternatives with the same cheap-observation marginal P_X.

Its dual is
\[
\max_{\mu\ge0}\mu(\mathcal H_{P_X})
\quad\text{s.t.}\quad
\int\operatorname{kl}(\eta(x),\zeta(x))\,\mu(d\zeta)
\le c(x)
\quad P_X\text{-a.e. }x.
\]
Complementary slackness implies that the optimal audit measure is concentrated on covariate regions where the dual information value equals the marginal verification cost. This is the continuous analogue of the finite-stratum active-set rule. Existence and no-duality-gap require suitable compactness/tightness and integrability conditions; the formula alone does not establish them for arbitrary measurable alternative classes.

### Local small-margin design

For a simple prevalence constraint, suppose the true violation rate is q=∫eta dP_X and the unsafe boundary is q+γ. Consider local alternatives zeta=eta+h with ∫h dP_X≥γ, where gamma is small and eta is bounded away from zero and one. Let \(\sigma^2(x)=\eta(x)(1-\eta(x))\), and write \(\nu(dx)=v(x)P_X(dx)\).

The Bernoulli KL expansion gives
\[
\operatorname{kl}(\eta,\eta+h)
=\frac{h^2}{2\sigma^2}+o(h^2).
\]
For fixed v, the least local information over perturbations with ∫h≥γ is, by Cauchy–Schwarz,
\[
\inf_{\int h\,dP_X\ge\gamma}
\frac12\int\frac{v(x)h(x)^2}{\sigma^2(x)}\,dP_X
=
\frac{\gamma^2}
{2\int \sigma^2(x)/v(x)\,dP_X}.
\]
Requiring this to be at least one and minimizing ∫c(x)v(x)dP_X gives
\[
\boxed{
J_{0,\mathrm{local}}
=\frac{2}{\gamma^2}
\left[\int\sqrt{c(x)\eta(x)(1-\eta(x))}\,dP_X(x)\right]^2,
}
\]
with optimal intensity shape
\[
\boxed{v^*(x)\propto
\sqrt{\frac{\eta(x)(1-\eta(x))}{c(x)}}.}
\]
This is a local Fisher-information approximation, not the exact global KL solution. It resembles Neyman allocation; targeted validation designs already exist in the two-phase sampling literature. The relevant distinction here is the certification objective and the least-favourable testing interpretation, not the square-root allocation formula by itself.

### Continuous numerical check

Synthetic setting: X~Uniform[0,1], eta(x)=0.1+0.4x, c(x)=1+x, and margin gamma=0.02. The continuous local coefficient is 1472.26106595. Midpoint discretization gives:

| Bins | Coefficient | Relative error |
|---:|---:|---:|
| 10 | 1473.40298 | 7.76e−4 |
| 20 | 1472.54718 | 1.94e−4 |
| 50 | 1472.30687 | 3.11e−5 |
| 100 | 1472.27252 | 7.78e−6 |
| 200 | 1472.26393 | 1.94e−6 |
| 500 | 1472.26152 | 3.11e−7 |

The convergence is a quadrature/discretization check of the local formula, not an empirical validation.

---

## 5. S12-T4 — Unknown gold-standard error and a non-identification obstruction

Let G be the purported gold-standard binary measurement, with unknown sensitivity s=P(G=1|V=1) and false-positive rate f=P(G=1|V=0). Conditional on V and X, suppose
\[
P(G=1\mid X=x)=h_\gamma(x)
=f+(s-f)\eta(x),\qquad \gamma=(s,f).
\]
If s and f are unknown, observing arbitrarily many (X,G) target units does not necessarily identify eta.

### Constructive two-test counterexample

Take two conditionally independent imperfect binary tests W and G in one population.

| Parameter | World A | World B |
|---|---:|---:|
| True prevalence P(V=1) | 0.40 | 0.60 |
| W false-positive rate | 0.10 | 0.04 |
| W sensitivity | 0.70 | 0.54 |
| G false-positive rate | 0.20 | 0.04 |
| G sensitivity | 0.70 | 0.64 |

Both worlds generate exactly the same observable table, with rows W=0,1 and columns G=0,1:
\[
\begin{pmatrix}
0.468&0.192\\
0.132&0.208
\end{pmatrix}.
\]
The maximum absolute cell difference is 1.11e−16 (floating-point roundoff). For qmax=0.50, World A is structurally safe and World B is unsafe. Therefore no test based only on target (W,G) observations can uniformly distinguish these states, regardless of sample size. This is the classical latent-class non-identification issue, made explicit for the risk-certification decision.

### Paid anchor calibration

Suppose external control units with independently known V=0 and V=1 are available. On these controls, observe G with the same stable channel (f,s). The calibration actions are:
- negative controls: G~Bernoulli(f), cost c_- per unit;
- positive controls: G~Bernoulli(s), cost c_+ per unit.

For true parameter theta=(P_X,eta,s,f) and false theta'=(Q_X,zeta,s',f'), define
\[
h_\theta(x)=f+(s-f)\eta(x),\quad
h_{\theta'}(x)=f'+(s'-f')\zeta(x).
\]
Let x be cheap target acquisitions, nu(dx) target G-verifications, and z_-,z_+ anchor acquisitions. A common action-level lower-bound program is
\[
\inf\left\{
c_0x+\int c_G(x)\nu(dx)+c_-z_-+c_+z_+:
\right.
\]
\[
\left.
xD(P_X\Vert Q_X)
+\int\operatorname{kl}(h_\theta(x),h_{\theta'}(x))\,\nu(dx)
+z_-\operatorname{kl}(f,f')
+z_+\operatorname{kl}(s,s')\ge1
\quad\forall(\theta'\in\mathcal H_{\rm joint}),
\right.
\]
\[
\left.\nu\le xP_X,\quad x,z_-,z_+\ge0
\right\}.
\]
The calibration costs are not free nuisance estimation. They are actions that contribute information against alternatives changing the error channel. If the target-only observable laws coincide, the target KL term can be zero; the anchor terms must then carry the information burden. The same stopped change-of-measure proof as Stage 11 applies to the augmented action vector.

If both s and f are unrestricted unknowns, positive and negative controls (or another independently justified identifying design) are needed. If the controls are themselves imperfect and uncalibrated, the identifiability problem recurs. Alternative identification designs include the Hui–Walter multiple-population setup or at least three conditionally independent tests, but these require substantive invariance/conditional-independence assumptions and label-orientation restrictions. Conditional dependence can invalidate those assumptions.

### Calibration uncertainty and weak identification

When s−f≥kappa>0, inversion is locally stable:
\[
\eta(x)=\frac{h(x)-f}{s-f},\qquad
d\eta(x)=\frac{dh(x)-\eta(x)ds-(1-\eta(x))df}{s-f}.
\]
For independent target and anchor samples, the delta-method variance is approximately
\[
\operatorname{Var}(\widehat\eta_i)\approx
\frac{1}{(s-f)^2}
\left[
\frac{h_i(1-h_i)}{n_i^G}
+\frac{(1-\eta_i)^2f(1-f)}{n_-}
+\frac{\eta_i^2s(1-s)}{n_+}
\right].
\]
As s−f approaches zero, the problem becomes weakly identified and the variance explodes at rate (s−f)^{-2}. The lower-bound LP must include both anchor actions; a plug-in correction that treats estimated s,f as known is not uniformly valid.

### Synthetic calibration experiment

Take p=(0.8,0.2), eta=(0.1,0.9), s=0.9, f=0.1, and 200 target G-measurements per stratum. Estimate s and f from n_+=n_-=m known-status controls and invert the channel. Across 5,000 replications:

| Controls per status m | RMSE of estimated q |
|---:|---:|
| 20 | 0.0610 |
| 50 | 0.0477 |
| 100 | 0.0398 |
| 200 | 0.0352 |
| 500 | 0.0304 |

With exact V labels and the same target sample sizes, q RMSE is 0.01749. Each calibration row also incurs 2m anchor observations (unit-cost total 40 to 1,000 if both control types cost one). These results illustrate the calibration burden; they are not an optimized anchor design or a BOF measurement result.

---

## 6. S12-T5 — Non-oracle pilot regret with full pilot cost

Let theta collect the finite-dimensional parameters needed by the design, including p, eta and (when relevant) gamma=(s,f). Let r lie in a compact design set R and define the information rate
\[
\Phi_\theta(r)=\frac{I_\theta(r)}{C_\theta(r)}.
\]
Assume \(\Phi_\theta(r)\) is uniformly Lipschitz in theta, C is bounded away from zero, and an independent pilot estimator satisfies
\[
\|\widehat\theta_m-\theta\|=O_p(m^{-1/2}).
\]
Let \(\widehat r_m\in\arg\max_{r\in R}\Phi_{\widehat\theta_m}(r), and r^*\in\arg\max_R\Phi_\theta(r)\).

### Proposition: plug-in design regret

If the uniform Lipschitz constant is L, then
\[
0\le \Phi_\theta(r^*)-\Phi_\theta(\widehat r_m)
\le2L\|\widehat\theta_m-\theta\|
=O_p(m^{-1/2}).
\]
Proof: add and subtract \(\Phi_{\widehat\theta_m}(r^*)\) and \(\Phi_{\widehat\theta_m}(\widehat r_m)\); the middle difference is nonpositive by optimality of \(\widehat r_m\), and the two remaining differences are each bounded by L times the pilot estimation error.

For a target log-evidence scale \(L_\alpha=\log(1/\alpha)\), a first-order cost expansion is
\[
\operatorname{Cost}
=L_\alpha J(\theta)
+O_p(L_\alpha m^{-1/2})+O(m),
\]
where O(m) includes all pilot measurements at their actual action-specific costs. Balancing the two terms gives
\[
\boxed{m\asymp L_\alpha^{2/3},\qquad
\text{excess cost }O_p(L_\alpha^{2/3}),\quad
\text{relative regret }O_p(L_\alpha^{-1/3}).}
\]
If the optimizer is unique, interior, and the objective is twice differentiable and locally strongly concave in r, the design regret can improve to O_p(m^{-1}); then m~sqrt(L_alpha) gives O_p(sqrt(L_alpha)) excess cost. The LP/active-set problem is generally nonsmooth, so the m~L^(2/3) rate is the conservative default.

For unknown gold error, the pilot estimator has an additional factor depending on 1/(s−f). Under s−f≥kappa>0 and positive anchor sample fractions, it remains root-m. If kappa is not bounded away from zero, the stated pilot rate is not uniform.

A pilot used only to choose the design is independent of the confirmatory sample and is not reused in the likelihood test. Its cost is counted. Confirmatory anchor actions remain in the main action-level information design; otherwise the unknown channel is still uncalibrated. Reusing pilot data in the test requires a separate mixture/e-process construction and is not claimed here.

### Non-oracle simulation

A two-stratum one-sided certification problem was used:
- p=(0.8,0.2), true eta=(0.1,0.9), q=0.26, null q≥0.30;
- exact verification costs (1,4), total expected budget 3,000, alpha=0.05;
- the pilot obtains m0 exact labels per stratum, estimates eta using Jeffreys smoothing, chooses the plug-in optimal cost share, then mixes 10% random exploration;
- pilot data are excluded from the confirmatory GLR, but their full cost 5m0 is deducted from the main budget.

The fixed-count GLR statistic is
\[
T=\inf_{\zeta:\,p^\top\zeta\ge0.30}
\sum_i n_i\operatorname{kl}(\widehat\eta_i,\zeta_i).
\]
The method-of-types bound gives the finite-sample rule
\[
T\ge\log(1/\alpha)+\sum_i\log(n_i+1).
\]
Conditional on the independent pilot, the main allocation is fixed, so this controls the false-certification probability by alpha.

Results (seed 20261211; 5,000 baseline replications, 1,000 per pilot size):

| Design | Correct certifications | Power | 95% Wilson interval | Mean total cost |
|---|---:|---:|---:|---:|
| Oracle design | 3,413/5,000 | 68.26% | [66.96%,69.54%] | 2,999 |
| Random audit | 1,809/5,000 | 36.18% | [34.86%,37.52%] | 3,000 |
| Pilot m0=5 | 540/1,000 | 54.0% | [50.9%,57.1%] | 2,997.0 |
| Pilot m0=10 | 529/1,000 | 52.9% | [49.8%,56.0%] | 2,997.4 |
| Pilot m0=20 | 563/1,000 | 56.3% | [53.2%,59.3%] | 2,998.0 |
| Pilot m0=50 | 522/1,000 | 52.2% | [49.1%,55.3%] | 2,997.6 |
| Pilot m0=100 | 481/1,000 | 48.1% | [45.0%,51.2%] | 2,997.6 |
| Pilot m0=200 | 276/1,000 | 27.6% | [24.9%,30.5%] | 2,997.5 |

The plug-in cost share for the first stratum moves toward the oracle value 0.796 as m0 grows, but pilot expenditure leaves fewer confirmatory units. Among tested pilot sizes, m0=20 had the highest power; the differences across pilot sizes are not a proof of a globally optimal pilot size. This is the intended non-oracle trade-off: more pilot data improve design estimation but consume the budget.

At the exact null boundary q=0.30, the simulation observed 0 false certifications in 2,000 replications for each of m0=0,5,20,50. Zero observed errors is not proof of the guarantee; the method-of-types argument supplies the finite-sample bound.

---

## 7. Literature audit and novelty boundary

The broad Stage 11 information-cost formulation is not a sufficient originality claim.

1. **Sequential cost-minimizing subset sampling.** Xing (2026), *Journal of Multivariate Analysis* 215, 105640, DOI 10.1016/j.jmva.2026.105640, studies sequential testing of random vectors where different observed subsets have different costs, derives a universal lower bound and an asymptotically optimal adaptive sampling procedure. This is a close and recent competitor to the generic Stage 11 action-level KL allocation. The paper's model is finite multiple-hypothesis testing with selectable coordinate subsets; our possible distinction is nested verification, latent misclassification, anchor calibration and a decision-specific free-proxy information floor. A theorem-by-theorem comparison is mandatory.
2. **Two-phase validation.** Amorim et al. (2021), *JRSS Series A* 184(4), 1368–1389, DOI 10.1111/rssa.12689, already derives optimal/nearly optimal validation sampling using error-prone phase-one variables and discusses pilot-dependent designs. A targeted validation allocation or pilot by itself is not new.
3. **No-gold-standard identification.** Collins and Huynh (2014), *Statistics in Medicine* 33(24), 4141–4169, DOI 10.1002/sim.6218, reviews latent-class methods. Toft et al. (2005), *Preventive Veterinary Medicine* 68(1), 19–33, DOI 10.1016/j.prevetmed.2005.01.006, analyzes Hui–Walter assumptions and the consequences of conditional dependence. The two-test one-population obstruction is established territory; our counterexample is a decision-specific construction, not a new latent-class theorem.

**Current novelty assessment:** the square-root limit rate, least-favourable dual support and anchor-cost LP are mathematically coherent extensions, but their novelty relative to the 2026 sequential cost-minimization paper and the two-phase validation literature is not yet established. The most promising narrow contribution is a uniform, decision-specific cost frontier for certification when both the proxy and the verification channel are imperfect and the channel must itself be calibrated. Do not claim a new general active-sensing or latent-class framework.

## 8. Reproducibility and next gates

Run:
\`python scripts/stage12_small_cost_and_calibration.py\`
or \`--quick\` for a shorter smoke test. The script prints the asymptotic-rate table, primal-dual allocation check, continuous-bin convergence, exact non-identification table, calibration RMSE, pilot-size curve and null stress test. The full run uses fixed seeds and writes JSON only when \`--output\` is supplied.

Still open:
- prove strong duality in the continuous-covariate model under explicit function-space assumptions, and characterize when an optimizer exists versus only an infimum;
- derive a full finite-sample confidence/e-process for unknown (s,f) with calibration actions, including simultaneous nuisance uncertainty;
- compare the augmented action LP against Xing (2026), PEAK and two-phase validation on exactly the same null, observation availability, calibration costs and error metric;
- test non-oracle pilot regret under active-set changes and near-weak-identification (s−f close to zero);
- map any candidate anchor action to a physically available BOF measurement. The current BOF audit found no general gold-standard structural label, so the industrial claim remains blocked.

**Decision:** continue, but narrow the claimed contribution to the noisy-verification calibration-cost problem. No SCI Q2 readiness claim. No changes to the old competition repository.
