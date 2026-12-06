# Stage 25 — Bounded channel drift and robust proxy-only certification

**Date:** 2026-12-06  
**Status:** mathematically promising candidate; not a Q2-ready contribution and not yet empirically validated on BOF data.  
**Branch:** \`research/stage25-bounded-channel-drift\`

## 1. Why this extension is needed

The Stage 20–24 proxy-only model assumes one common misclassification channel across the target and both anchor cohorts. That is a strong transportability assumption. In the BOF data, the 6B and 6C campaigns use different wavelength grids; a spectral classifier's false-positive rate and sensitivity should not be presumed invariant across campaigns or process cohorts.

This stage replaces exact channel equality with an explicit, interpretable drift budget. It asks a more useful question:

> How much cohort-to-target channel drift is sufficient to make an unsafe target prevalence observationally indistinguishable from the observed proxy rates?

The purpose is not to declare drift negligible. It is to quantify the maximum drift that the proxy-only certificate can tolerate.

## 2. Model

For cohort \(j\in\{T,-,+\}\), let \(V\in\{0,1\}\) be the target event and \(G\in\{0,1\}\) the inexpensive proxy. Define cohort-specific false-positive and sensitivity parameters
\[
f_j=P(G=1\mid V=0,j),\qquad
s_j=P(G=1\mid V=1,j),\qquad 0\le f_j\le s_j\le1.
\]
Let \(\rho_T=q\), \(\rho_-=\pi_-\), and \(\rho_+=\pi_+\). The observable proxy-positive rates are
\[
p_j=f_j+(s_j-f_j)\rho_j.
\]

The target is unsafe when \(q\ge q_0\). The two anchor cohorts satisfy
\[
0\le\pi_-\le\bar\pi_-,\qquad
\underline\pi_+\le\pi_+\le1.
\]
Instead of a shared channel, impose the symmetric \(L_\infty\) drift restriction
\[
\Delta(\theta)=
\max_{j\in\{-,+\}}\max\{|f_j-f_T|,\ |s_j-s_T|\}.
\]
The critical drift radius is
\[
\Delta^\star(p;q_0)=
\inf\{\Delta(\theta):p(\theta)=p,\ q\ge q_0,\ \theta\text{ satisfies the anchor restrictions}\}.
\]
If \(\Delta_{\max}<\Delta^\star\), no unsafe latent configuration is compatible with the observed population rates under the stated drift budget. If \(\Delta_{\max}\ge\Delta^\star\), proxy-only data cannot distinguish at least one unsafe configuration from the observed rates, even with unlimited observations.

## 3. Exact critical-drift formula

Assume the ordered-rate regime
\[
0\le p_-\le p_T<q_0<1,\qquad p_T\le p_+\le1,\qquad
0\le\bar\pi_-<q_0.
\]
Define
\[
f^\star=
\left[p_T-\frac{q_0(p_+-p_-)}{1-\bar\pi_-}\right]_+,
\qquad
s_T^\star=\frac{p_T-(1-q_0)f^\star}{q_0}.
\]

**Theorem 25.1 (critical \(L_\infty\) channel-drift radius).**
Under the ordered-rate regime above,
\[
\boxed{\Delta^\star(p;q_0)=\left[p_+-s_T^\star\right]_+.}
\]
Equivalently,
\[
\Delta^\star=
\left[
p_+-\frac{p_T-(1-q_0)
\left[p_T-\frac{q_0(p_+-p_-)}{1-\bar\pi_-}\right]_+}{q_0}
\right]_+.
\]
The result does not depend on \(\underline\pi_+\), because the least-favourable construction may take \(\pi_+=1\), which is allowed by the anchor set.

### Proof sketch

Write \(f=f_T\). Since \(q\ge q_0\),
\[
p_T=f+(s_T-f)q\ge f+(s_T-f)q_0,
\]
so
\[
s_T\le S(f):=\frac{p_T-(1-q_0)f}{q_0}.
\]
For the positive anchor, \(p_+\le s_+\le s_T+\Delta\), hence
\[
\Delta\ge b_1(f):=p_+-S(f).
\]
For the negative anchor,
\[
p_-\le(1-\bar\pi_-)f_-+\bar\pi_-s_-
\le(1-\bar\pi_-)(f+\Delta)+\bar\pi_-(S(f)+\Delta),
\]
hence
\[
\Delta\ge b_2(f):=
p_--(1-\bar\pi_-)f-\bar\pi_-S(f).
\]
Therefore
\[
\Delta^\star\ge
\min_{0\le f\le p_T}\max\{0,b_1(f),b_2(f)\}.
\]
Because \(q_0>\bar\pi_-\), \(b_1\) is increasing and \(b_2\) is decreasing. Their intersection is
\[
f=p_T-\frac{q_0(p_+-p_-)}{1-\bar\pi_-}.
\]
Projecting this crossing onto the nonnegative half-line gives \(f^\star\), and the lower bound reduces to \([p_+-S(f^\star)]_+\).

Attainability is constructive. If \(\Delta^\star>0\), take \(q=q_0\), \(f_T=f^\star\), \(s_T=s_T^\star\), and \(\pi_+=1\). Set \(s_-=s_T^\star+\Delta^\star\) and choose \(f_-\) inside \([f_T-\Delta^\star,f_T+\Delta^\star]\) so that \(p_-=f_-+(s_--f_-)\pi_-\); the inequality \(\Delta^\star\ge b_2(f^\star)\) guarantees \(\pi_-\le\bar\pi_-\). The positive anchor is matched by \(f_+=f_T\), \(s_+=p_+\), \(\pi_+=1\). If \(\Delta^\star=0\), the equivalent common-channel feasibility interval is
\[
\left[
\max\left\{0,\frac{p_--\bar\pi_-p_+}{1-\bar\pi_-}\right\},
\ \min\left\{p_-,\frac{p_T-q_0p_+}{1-q_0}\right\}
\right],
\]
which is nonempty exactly in the zero-radius case; any \(f\) in this interval, with \(s=p_+\), \(\pi_+=1\), \(q=(p_T-f)/(p_+-f)\), and \(\pi_-=(p_--f)/(p_+-f)\), gives a common-channel unsafe witness. This completes the sharpness argument.

## 4. Polyhedral false-safe set and cost-optimal information rate

Set
\[
z_j=(s_j-f_j)\rho_j.
\]
Then \(p_j=f_j+z_j\), and the unsafe parameter restrictions become linear:
\[
\begin{aligned}
&0\le f_j\le s_j\le1,\\
&q_0(s_T-f_T)\le z_T\le s_T-f_T,\\
&0\le z_-\le\bar\pi_-(s_--f_-),\\
&\underline\pi_+(s_+-f_+)\le z_+\le s_+-f_+,\\
&|f_j-f_T|\le\Delta,\quad |s_j-s_T|\le\Delta,\quad j\in\{-,+\}.
\end{aligned}
\]
Consequently, the false-safe observable set \(\mathcal B_0(\Delta)\), obtained by projecting onto \(p'_j=f_j+z_j\), is a compact convex polytope.

For independent Bernoulli proxy streams with per-observation costs \(c_j>0\), the cost-normalized characteristic rate is
\[
D^\star(p;\Delta)=
\sup_{\lambda\in\mathcal S_3}
\inf_{p'\in\mathcal B_0(\Delta)}
\sum_{j\in\{T,-,+\}}\frac{\lambda_j}{c_j}
\operatorname{kl}(p_j,p'_j),
\]
where \(\lambda_j\) are expenditure shares. Since the observable false-safe set is convex and the Bernoulli KL divergence is convex in its second argument, the minimax interchange gives
\[
D^\star(p;\Delta)=
\inf_{p'\in\mathcal B_0(\Delta)}
\max_j\frac{\operatorname{kl}(p_j,p'_j)}{c_j}.
\]

For a trial value \(t\), define inverse-KL intervals
\[
I_j(t)=\{x\in[0,1]:\operatorname{kl}(p_j,x)\le c_jt\}
=[\ell_j(t),u_j(t)].
\]
Then \(D^\star(p;\Delta)\) is the smallest \(t\) for which
\[
\mathcal B_0(\Delta)\cap\prod_j I_j(t)\ne\varnothing.
\]
Each feasibility check is a linear program. Thus the global cost rate can be computed by scalar bisection plus LP feasibility, without the nonconvex five-action branch-and-bound used in Stage 23–24.

This cost game is a model-specific use of established finite-alphabet sequential testing/bandit-identification theory; it is not claimed as a new general sequential-testing theorem.

## 5. Numerical benchmark

Use
\[
p=(p_T,p_-,p_+)=(0.20,0.01,0.90),\quad
q_0=0.25,\quad\bar\pi_-=0.10,\quad\underline\pi_+=0.90,
\quad c=(1,1,1).
\]
The formula gives \(f^\star=0\), \(s_T^\star=0.8\), and
\[
\Delta^\star=0.10.
\]
The LP-based characteristic-rate calculation gives:

| Drift budget \(\Delta\) | \(D^\star(p;\Delta)\) | \(1/D^\star\) |
|---:|---:|---:|
| 0.000 | 0.00130991 | 763.4 |
| 0.050 | 0.00033646 | 2,972 |
| 0.090 | 0.000013768 | 72,630 |
| 0.095 | 0.0000034520 | 289,687 |
| 0.099 | 0.00000013834 | 7,228,600 |
| 0.100 | 0 | infinite |

For this benchmark the least-favourable face is
\[
p'_+-\frac{p'_T}{q_0}=\Delta,
\]
and the negative-anchor stream is inactive at the least-favourable point. The exact rate is therefore the root of
\[
\ell_+(D)-\frac{u_T(D)}{q_0}=\Delta,
\]
where \(\operatorname{kl}(p_+,\ell_+)=c_+D\) and \(\operatorname{kl}(p_T,u_T)=c_TD\).

As \(\Delta\uparrow\Delta^\star\), the inverse-KL expansion gives
\[
D^\star(p;\Delta)\sim
\frac{(\Delta^\star-\Delta)^2}
{2\left(
\sqrt{c_+p_+(1-p_+)}
+\frac{1}{q_0}\sqrt{c_Tp_T(1-p_T)}
\right)^2}.
\]
For the benchmark the coefficient is \(0.138504155\). Thus the asymptotic expected-cost coefficient \(1/D^\star\) diverges quadratically as the drift budget approaches the breakdown radius from below.

The executable script reproduces the closed-form/LP comparison on 250 randomized cases and the benchmark rate table. It uses floating-point LP and root finding; it is **not** a formal interval-arithmetic certificate.

## 6. Prior-art boundary — do not overclaim

The proposed increment is narrow:

1. an exact critical-drift radius for this three-population, bounded-purity binary proxy model;
2. a polyhedral representation of its false-safe observable set under cohort-specific channel drift;
3. an LP feasibility oracle for the cost-normalized information rate; and
4. a model-specific near-critical quadratic collapse calculation.

The following components are established prior art and must not be claimed as new:

- Sensitivity-indexed partial identification and breakdown-frontier analysis under misclassification/relaxed independence are established. Hu and Shiu (2024) explicitly use sup-norm perturbations and a breakdown frontier: <https://www.econ2.jhu.edu/people/hu/Partial_id.pdf>.
- General sequential cost-optimal testing and finite-alphabet bandit-identification rates are treated by Degenne and Serré (2026), arXiv:2612.05673: <https://arxiv.org/abs/2612.05673>.
- Sequential certification of partially identified scalar targets with priced Bernoulli observations is treated by Skiredj et al. (2026), arXiv:2611.07567: <https://arxiv.org/abs/2611.07567>.

Accordingly, the novelty claim must be limited to the exact bounded-purity/drift geometry and its specific information-cost frontier, if a broader literature search confirms that this exact result is not already known. A full comparison against multiple-population misclassification, transportability, validation-sampling, and breakdown-frontier literature remains a blocking task before manuscript drafting.

## 7. BOF relevance and empirical blockers

The uploaded BOF workbook archive contains ten heats. The first-row audit confirms 2,047 spectral wavelength columns plus sequence and three process columns. The 6B files use a wavelength grid from approximately 340.535 to 1027.963 nm; the 6C files use approximately 339.390 to 1023.303 nm. The final process columns encode cumulative oxygen consumption, CO₂, and CO, with inconsistent Chinese/English headers across files.

A possible empirical mapping is \(V=1\{CO\ge c_0\}\) and \(G\) as a frozen spectral classifier for that event. Before using this model in a paper, we must:

- pre-specify \(c_0\), target/anchor cohort definitions, and the classifier without using held-out labels;
- harmonize the 6B/6C wavelength grids without leakage;
- estimate or bound heat/campaign-specific \(f_j,s_j\) on whole-heat splits;
- account for strong within-heat serial dependence; random row splits are invalid;
- justify the operational costs \(c_j\) and why direct CO adjudication would be sparse/expensive in deployment.

Ten heats are insufficient for a strong independent-cluster validation of high-confidence asymptotics. The uploaded indoor-fire and flame-spectra datasets are different domains and cannot be presented as independent BOF validation.

## 8. Decision and next gates

**Stage 25 is a candidate theoretical advance, not a Q2-ready result.** It improves the shared-channel model and removes the Stage 24 global nonconvex numerical bottleneck for the proxy-only branch. It does not yet establish journal-level novelty or empirical validity.

Next gates:

1. complete the literature comparison specifically for bounded cross-population sensitivity/specificity drift and exact breakdown radii;
2. derive the two-parameter frontier for separate false-positive and sensitivity drift budgets \((\Delta_f,\Delta_s)\);
3. derive the full sharp identified interval \(q\in Q(p;\Delta_f,\Delta_s)\), not only the unsafe breakdown radius;
4. run a whole-heat BOF proof-of-concept with pre-registered event and anchor definitions; and
5. compare the proxy-only robust certificate with optional paired adjudication only after the proxy-only theory is complete.

No claim of SCI Q2 readiness should be made until all five gates are addressed and the main theorem survives an independent technical audit.
