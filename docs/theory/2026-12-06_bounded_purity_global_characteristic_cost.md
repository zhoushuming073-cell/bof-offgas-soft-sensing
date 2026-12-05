# Technical addendum — Global characteristic cost for bounded-purity safety certification

**Date:** 2026-12-06  
**Relation to current stages:** extends Stage 20's feasibility-corrected identified set and Stage 21's simple-corner inverse-KL root. This is a technical addendum, not a new numbered stage.  
**Status:** exact convex representation and inverse-KL/LP solver; synthetic counterexamples checked. No new general sequential theorem and no BOF validation.

## Executive result

The scalar inverse-KL root in Stage 21 is exact only when its least-favourable point is feasible under the bounded-purity null. A mere bracket condition \(p_+^*>p_-^*\) is insufficient. The root can otherwise be zero or materially smaller than the true global information rate.

The full false-safe observable set has a simpler global representation than a manual enumeration of Stage 20 LP active sets. It is a convex polytope. Consequently, the exact three-ticket characteristic rate can be computed for **all** active sets by bisection over inverse-KL boxes, with one linear-feasibility problem at each bisection step.

This yields:
- an exact global information rate for the proxy-only bounded-purity model;
- a direct test of whether the true observable vector is already compatible with an unsafe latent configuration (\(D^*=0\));
- a global solver that subsumes the Stage 21 simple-corner formula;
- explicit counterexamples showing why the simple-corner feasibility check matters.

The result remains a model-specific evaluation of the established characteristic-cost information game. It is not a new general sequential-testing theorem.

---

## 1. Exact false-safe observable polytope

Let
\[
\rho=(q,\pi_-,\pi_+)
\]
and define the unsafe latent-prevalence polytope
\[
\mathcal R_0=
\left\{
\begin{array}{l}
q_0\le q\le1,\quad 0\le\pi_-\le\bar\pi_-,\\
\underline\pi_+\le\pi_+\le1,\quad
\pi_-\le q\le\pi_+
\end{array}
\right\}.
\tag{A.1}
\]
The last two inequalities encode the maintained bracketing assumption \(p_-\le p_T\le p_+\). The set \(\mathcal R_0\) is a compact convex polytope.

Under the shared reference channel,
\[
p=f\mathbf1+\kappa\rho,\qquad
\mathbf1=(1,1,1)^\top,
\]
where the weak closure of the channel restrictions is
\[
f\ge0,\qquad \kappa\ge0,\qquad f+\kappa\le1.
\]
The exact observable false-safe set is
\[
\boxed{
\mathcal B_0=
\left\{
f\mathbf1+\kappa\rho:
f,\kappa\ge0,\ f+\kappa\le1,\ \rho\in\mathcal R_0
\right\}.
}
\tag{A.2}
\]

Because \(\mathcal R_0\) is convex,
\[
\boxed{
\mathcal B_0=\operatorname{conv}
\bigl(\{0,\mathbf1\}\cup\mathcal R_0\bigr).
}
\tag{A.3}
\]
Indeed, \(p=(1-f-\kappa)0+f\mathbf1+\kappa\rho\) is a convex combination. Conversely, any convex combination of 0, \(\mathbf1\), and points in \(\mathcal R_0\) can be written in this form because the weighted average of points in the convex set \(\mathcal R_0\) remains in \(\mathcal R_0\).

### Perspective-variable representation

Set
\[
z_T=\kappa q,\qquad z_-=\kappa\pi_-,\qquad
z_+=\kappa\pi_+.
\]
Then \(p_j=f+z_j\), and membership in \(\mathcal B_0\) is equivalent to the following linear constraints:
\[
\begin{aligned}
&f\ge0,\quad \kappa\ge0,\quad f+\kappa\le1,\\
&q_0\kappa\le z_T\le\kappa,\\
&0\le z_-\le\bar\pi_-\kappa,\\
&\underline\pi_+\kappa\le z_+\le\kappa,\\
&z_-\le z_T\le z_+.
\end{aligned}
\tag{A.4}
\]
Thus \(\mathcal B_0\) is the linear image of a polytope. This representation handles all feasible-purity active sets without separately deriving the piecewise formula for \(q_U(p)\).

The strict model \(0<f<s<1\) is treated through its closure. For \(0<q_0<1\) and separated purity bounds, strict null configurations exist and are dense in this closure, so the infimum information rate is unchanged.

---

## 2. Exact characteristic-cost information game

For a true observable vector \(p\in(0,1)^3\) and per-observation costs \(c_j>0\), define
\[
D^*(p)=
\sup_{w\in\Delta_3}
\inf_{p'\in\mathcal B_0}
\sum_{j\in\{T,-,+\}}
\frac{w_j}{c_j}\operatorname{kl}(p_j,p_j').
\tag{A.5}
\]
The simplex is compact and convex; \(\mathcal B_0\) is compact and convex; the payoff is linear in w and convex and continuous in p' on the interior (with boundary values interpreted by limits). Sion's minimax theorem gives
\[
\boxed{
D^*(p)=
\inf_{p'\in\mathcal B_0}
\max_{j\in\{T,-,+\}}
\frac{\operatorname{kl}(p_j,p_j')}{c_j}.
}
\tag{A.6}
\]
The characteristic cost coefficient is \(1/D^*(p)\). If \(p\in\mathcal B_0\), then \(D^*(p)=0\): an unsafe latent configuration generates exactly the same observable distribution, and proxy-only certification is impossible. This is equivalent to the Stage 20 identified set intersecting \([q_0,1]\).

The information game and its expected-cost interpretation are established sequential-testing machinery. The model-specific result here is the exact representation (A.4), which makes the full bounded-purity null computationally tractable.

---

## 3. Inverse-KL boxes reduce the global game to LP feasibility

For each stream j and radius t, define
\[
K_j(t)=
\left\{x\in[0,1]:
\operatorname{kl}(p_j,x)\le c_jt
\right\}
=[\ell_j(t),u_j(t)].
\tag{A.7}
\]
The endpoints are obtained by solving the two scalar inverse-Bernoulli-KL equations.

By (A.6),
\[
\boxed{
D^*(p)=\inf\left\{
t\ge0:
\mathcal B_0\cap
\prod_{j\in\{T,-,+\}}K_j(t)\ne\varnothing
\right\}.
}
\tag{A.8}
\]
For a fixed t, intersection is a linear-feasibility problem in
\((f,\kappa,z_T,z_-,z_+)\). The required KL-box constraints are
\[
\begin{aligned}
&\ell_T(t)\le f+z_T\le u_T(t),\\
&\ell_-(t)\le f+z_-\le u_-(t),\\
&\ell_+(t)\le f+z_+\le u_+(t),
\end{aligned}
\tag{A.9}
\]
together with (A.4). Every constraint is linear in the five variables. Since the KL boxes expand monotonically with t, feasibility is monotone. Bisection therefore computes \(D^*(p)\) to arbitrary numerical precision, with a linear program at each step.

A valid initial upper bracket is obtained from any fixed null configuration, for example
\[
f=0.1,\quad\kappa=0.5,\quad
(q,\pi_-,\pi_+)=(q_0,0,1).
\]
Its observable vector is \(p^0=(0.1+0.5q_0,0.1,0.6)\), so
\[
t_{\rm hi}=
\max_j\frac{\operatorname{kl}(p_j,p_j^0)}{c_j}
\]
is feasible. If the LP is already feasible at t=0, then \(D^*=0\).

---

## 4. Why the Stage 21 simple-corner root needs a feasibility check

The Stage 21 half-space follows from the rectangle outer bound
\[
q\le \bar\pi_-+(1-\bar\pi_-)R.
\]
For any unsafe latent configuration, \(q\ge q_0\), so its observable vector must lie in
\[
\mathcal H=
\left\{p':
p_T'-(1-r_0)p_-' -r_0p_+'\ge0
\right\},\qquad
r_0=\frac{q_0-\bar\pi_-}{1-\bar\pi_-}.
\]
Thus \(\mathcal B_0\subseteq\mathcal H\). But the inclusion can be strict: the rectangle bound may use a purity corner that is infeasible under the probability constraints. The half-space inverse-KL root is therefore a lower bound on the global information rate, and its reciprocal is an upper bound on the global characteristic cost.

The scalar root is exact if its least-favourable point belongs to \(\mathcal B_0\). In the simple upper-corner case this can be checked by reconstructing
\[
\kappa^*=\frac{p_+^*-p_-^*}{1-\bar\pi_-},\quad
f^*=p_-^*-\bar\pi_-\kappa^*,\quad
q^*=\frac{p_T^*-f^*}{\kappa^*},
\]
with \(\pi_-^*=\bar\pi_-\) and \(\pi_+^*=1\). Equivalently, the weak feasibility conditions are
\[
p_-^*\le p_T^*\le p_+^*,\quad
p_+^*-p_-^*\le1-\bar\pi_-,\quad
p_-^*\ge\bar\pi_-p_+^*.
\tag{A.10}
\]
Checking only \(p_+^*>p_-^*\) is not enough.

If the simple-corner least-favourable point is infeasible, use (A.8). The global LP solver directly solves the full composite-null information game.

---

## 5. Numerical counterexamples and benchmark

### Benchmark: Stage 21 simple-corner regime

For
\[
p=(0.34,0.14,0.82),\quad
c=(1,2,3),\quad
q_0=0.40,\quad
\bar\pi_-=0.10,\quad
\underline\pi_+=0.85,
\]
the global LP-bisection solver returns
\[
D^*_{\rm global}=0.0003401137605,
\]
with least-favourable observable vector approximately
\[
p^*=(0.35242543,0.12753023,0.80221582).
\]
The Stage 21 scalar root is \(0.0003401137771\), and its reconstructed upper-corner witness is feasible. The two calculations agree to numerical precision.

### Counterexample A: the half-space says zero, the global rate is positive

Take
\[
p=(0.20,0.01,0.90),\quad c=(1,1,1),\quad q_0=0.25,
\]
with \(\bar\pi_-=0.10\), \(\underline\pi_+=0.90\). The Stage 20 feasibility-corrected population identified set is
\[
q\in[0.19213483,0.22222222],
\]
entirely below q0. The true observable vector is therefore separated from the false-safe polytope, and
\[
D^*_{\rm global}=0.001309919515.
\]
But the Stage 21 rectangle half-space already contains p, because the rectangle's upper corner is infeasible at p. Its surrogate rate is zero. This is a decisive example: an unchecked rectangle formula would falsely conclude that proxy-only certification is impossible.

### Counterexample B: the half-space root is not the global rate

Take
\[
p=(0.20,0.10,0.99),\quad c=(1,1,1),\quad q_0=0.25,
\]
with the same purity bounds. The exact population identified set is
\[
q\in[0.11111111,0.20112360],
\]
so the target is population-identifiable as safe. The Stage 21 half-space root is
\[
D^*_{\rm halfspace}=0.002612601348,
\]
but its least-favourable point violates the upper-corner feasibility constraints. The global solver instead gives
\[
\boxed{D^*_{\rm global}=0.005473373968.}
\]
The half-space root is a conservative lower bound on the global information rate; its reciprocal \(382.76\) overstates the global characteristic cost coefficient \(182.70\).

These examples demonstrate that the active-set qualification is not cosmetic. It can change the information rate from zero to positive, or change the cost coefficient by more than a factor of two.

The reproducible solver is scripts/bounded_purity_global_characteristic_cost.py; numerical outputs are in results/bounded_purity_global_characteristic_cost/summary.json.

---

## 6. Novelty and research decision

This addendum does **not** establish a new general theorem:
- the max–min information game and minimax interchange are standard;
- inverse-KL confidence boxes are standard;
- bisection over a monotone feasibility oracle is standard convex optimization.

The model-specific contribution is the perspective representation of the full false-safe set and its exact LP-feasibility oracle. It resolves the non-corner active-set issue left open by Stage 21 and prevents invalid scalar-root claims.

Skiredj et al. (2026) already provide a characteristic-cost theorem for a partially identified scalar target with independent priced Bernoulli streams. The current result should be presented as a computable specialization of that established framework, not as a new sequential optimality principle.

**Next research gate:** compare the five-action optional-adjudication model from Stage 20 against this global proxy-only characteristic rate. The pairwise \(\Omega(\log(1/\alpha))\) lower bound and local Fisher design are not yet a matching global characteristic-cost theorem. Any paper-level increment must be tied to the exact adjudication experiment and a physically justified industrial observation structure. No BOF validation or Q2 novelty claim is made.

## References

1. Skiredj, A., Skiredj, A., & El Fallah Seghrouchni, A. (2026). Sequential Certification of Partially Identified Product Targets: Information Limits and Adaptive Sampling. arXiv:2611.07567v1. https://arxiv.org/abs/2611.07567
2. Nitinawarat, S., & Veeravalli, V. V. (2015). Controlled sensing for sequential multihypothesis testing with controlled Markovian observations and non-uniform control cost. *Sequential Analysis*, 34(1), 1–24. https://doi.org/10.1080/07474946.2014.961864
3. Degenne, R., & Serré, G. (2026). The optimal rates of sequential testing and bandit identification. arXiv:2612.05673v1. https://arxiv.org/abs/2612.05673
