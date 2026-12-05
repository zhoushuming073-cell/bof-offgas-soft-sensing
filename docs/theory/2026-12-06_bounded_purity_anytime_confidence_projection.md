# Technical note — Anytime-valid false-safe certification by confidence-set projection

**Date:** 2026-12-06  
**Status:** finite-sample validity theorem under iid Bernoulli streams and a common reference channel; synthetic implementation checked. No expected-cost optimality theorem and no BOF validation.

## Executive result

Stage 20 corrected the population identified set by imposing the probability constraints on the common misclassification channel. This stage moves from population identification to finite-sample inference.

A beta-mixture confidence sequence is constructed separately for the target, negative-calibration and positive-calibration Bernoulli streams. Their Cartesian product is projected through the bounded-purity latent model. A change of variables
\[
a=f/\kappa,\qquad t=1/\kappa,\qquad \kappa=s-f
\]
turns the projection into a linear program.

The resulting upper bound \(U_t\) satisfies
\[
\boxed{
\sup_{\theta:q(\theta)\ge q_0}
P_\theta\{\exists t:U_t<q_0\}\le\alpha.
}
\]
Thus stopping and issuing a safe certificate whenever \(U_t<q_0\) controls the false-safe probability at level \(\alpha\), uniformly over the maintained bounded-purity model and under predictable adaptive allocation among the three iid streams.

This is a valid finite-sample procedure. It is **not** a new general confidence-sequence or anytime-validity theorem: the ingredients are standard mixture martingales, Ville's inequality, Bonferroni, and linear projection. The possible research contribution remains the cost-optimal allocation and the value of direct adjudication, neither of which is proved here.

---

## 1. Sampling model and assumptions

There are three acquisition streams \(j\in\{T,-,+\}\). Each stream supplies an iid Bernoulli sequence with fixed success probability \(p_j\). The policy may choose predictably which stream to sample next, based on all observations collected so far. Equivalently, imagine three independent infinite Bernoulli sequences generated in advance and reveal the next unused observation from the selected stream.

The latent model is
\[
p_T=f+\kappa q,\qquad
p_-=f+\kappa\pi_-,\qquad
p_+=f+\kappa\pi_+,
\]
where
\[
\kappa=s-f>0,\qquad 0<f<s<1,
\]
\[
q\in[0,1],\quad
\pi_-\in[0,\bar\pi_-],\quad
\pi_+\in[\underline\pi_+,1],\quad
\bar\pi_-<\underline\pi_+.
\]
The same \((f,s)\) must apply in all three populations. This is a transportability assumption, not a consequence of the data.

The iid-stream assumption is also substantive. It does not cover row-level samples with within-heat dependence, finite-population sampling without replacement, or a drifting reference channel. Those require cluster-level, finite-population, or nonstationary confidence sequences.

## 2. Result 1 — Beta-mixture confidence sequence for each stream

For one stream, let \(X_1,\ldots,X_n\overset{iid}{\sim}\mathrm{Bernoulli}(p)\) and \(S_n=\sum_{i=1}^nX_i\). Fix a mixing distribution \(\mathrm{Beta}(a_0,b_0)\), with \(a_0,b_0>0\). Define
\[
M_n(p)=
\int_0^1
\frac{u^{S_n}(1-u)^{n-S_n}}
{p^{S_n}(1-p)^{n-S_n}}
\,\frac{u^{a_0-1}(1-u)^{b_0-1}}{B(a_0,b_0)}
\,du.
\]
Evaluating the beta integral gives
\[
\boxed{
M_n(p)=
\frac{B(S_n+a_0,n-S_n+b_0)}
{B(a_0,b_0)\,p^{S_n}(1-p)^{n-S_n}}.
}
\tag{21.1}
\]
For each fixed p, every integrand is a likelihood-ratio martingale under \(P_p\); integrating preserves the martingale property. Thus \(M_n(p)\) is a nonnegative martingale with \(M_0(p)=1\).

By Ville's inequality,
\[
P_p\left\{\sup_{n\ge0}M_n(p)\ge\frac1{\alpha_j}\right\}
\le\alpha_j.
\]
Consequently,
\[
C_{j,n}=
\left\{p\in[0,1]:M_{j,n}(p)\le\frac1{\alpha_j}\right\}
\tag{21.2}
\]
is a time-uniform confidence sequence:
\[
P_{p_j}\{p_j\in C_{j,n}\text{ for every }n\ge0\}\ge1-\alpha_j.
\]
For numerical work we use the Jeffreys mixing distribution \(a_0=b_0=1/2\). This is a mixture used to construct a martingale, not a Bayesian assumption about the unknown stream probability.

Set \(\alpha_T=\alpha_-=\alpha_+=\alpha/3\). By the union bound,
\[
P\left\{
p_j\in C_{j,n}\ \forall j\in\{T,-,+\},\ \forall n\ge0
\right\}\ge1-\alpha.
\tag{21.3}
\]
Because coverage holds simultaneously for every sample count in every stream, it remains valid when the stream sample counts are chosen adaptively.

Write \(C_{j,n}=[L_{j,n},U_{j,n}]\). At \(n=0\), use \([0,1]\). If a confidence set is empty or the projected model below is infeasible, the procedure abstains and does not issue a safe certificate.

## 3. Result 2 — Linear-program projection of the latent prevalence

At a calendar time t, let \(N_j(t)\) be the number of observations collected from stream j, and let
\[
[L_j(t),U_j(t)]=C_{j,N_j(t)}.
\]
The confidence region for the latent parameters is
\[
\begin{aligned}
L_T(t)&\le f+\kappa q\le U_T(t),\\
L_-(t)&\le f+\kappa\pi_-\le U_-(t),\\
L_+(t)&\le f+\kappa\pi_+\le U_+(t),
\end{aligned}
\]
together with the channel and purity restrictions.

Set
\[
a=\frac f\kappa,\qquad \lambda=\frac1\kappa.
\]
Then
\[
p_j\lambda=a+\rho_j,\qquad
(\rho_T,\rho_-,\rho_+)=(q,\pi_-,\pi_+).
\]
Using the weak closure \(f\ge0\), \(f+\kappa\le1\), the exact feasible projection is the polytope
\[
\begin{aligned}
\mathcal P_t=\{(a,\lambda,q,\pi_-,\pi_+):\quad
&L_T(t)\lambda\le a+q\le U_T(t)\lambda,\\
&L_-(t)\lambda\le a+\pi_-\le U_-(t)\lambda,\\
&L_+(t)\lambda\le a+\pi_+\le U_+(t)\lambda,\\
&a\ge0,\quad \lambda\ge1,\quad a+1\le\lambda,\\
&0\le q\le1,\quad 0\le\pi_-\le\bar\pi_-,\\
&\underline\pi_+\le\pi_+\le1\}.
\end{aligned}
\tag{21.4}
\]
The true strict-interior parameter is contained in this closure. Conversely, every feasible point in (21.4) reconstructs a weakly valid channel through
\[
\kappa=1/\lambda,\qquad f=a/\lambda,\qquad
s=(a+1)/\lambda.
\]
Therefore the projected endpoints
\[
\boxed{
L_q(t)=\min_{\mathcal P_t}q,\qquad
U_q(t)=\max_{\mathcal P_t}q
}
\tag{21.5}
\]
are obtained by two linear programs. This formulation automatically enforces the physical probability constraints that were missing from the uncorrected Stage 18 rectangle formula. It also handles changes in the active purity/channel constraints without manually differentiating a piecewise formula.

If \(\mathcal P_t=\varnothing\), the current confidence region is incompatible with the maintained model. The procedure must abstain; infeasibility is not evidence of safety.

## 4. Theorem 21.1 — Uniform false-safe control under adaptive allocation

Let \(\mathcal F_t\) be the filtration generated by the adaptive sampling decisions, observed Bernoulli outcomes and independent randomization. Assume:
1. each stream has a fixed Bernoulli mean \(p_j\);
2. conditional on selecting stream j, the next observation is the next unused element of its iid Bernoulli sequence;
3. the common-channel and bounded-purity restrictions hold.

Define a safe certificate at time t only if the LP is feasible and \(U_q(t)<q_0\). Then
\[
\boxed{
\sup_{\theta:q(\theta)\ge q_0}
P_\theta\{\exists t:\text{safe certificate at }t\}
\le\alpha.
}
\tag{21.6}
\]

### Proof

Let \(\mathcal E\) be the simultaneous coverage event in (21.3). It has probability at least \(1-\alpha\). On \(\mathcal E\), at every calendar time t, the true three means lie in the corresponding stream confidence sets. The true latent tuple therefore belongs to \(\mathcal P_t\), so the LP is feasible and
\[
q(\theta)\le U_q(t)
\]
for every t. If \(q(\theta)\ge q_0\), no safe certificate can be issued on \(\mathcal E\). Hence the event of ever issuing a false-safe certificate is contained in \(\mathcal E^c\), whose probability is at most \(\alpha\). The argument is pathwise and does not depend on the predictable adaptive allocation rule. \(\square\)

This is a finite-sample, time-uniform type-I guarantee. It is not a claim that the procedure has optimal expected sampling cost or good power at a specified budget.

## 5. Synthetic numerical check

Use the Stage 19 synthetic data-generating process:
\[
f=0.10,\quad s=0.90,\quad q=0.30,\quad
\pi_-=0.05,\quad\pi_+=0.90,
\]
with purity bounds
\[
\pi_-\in[0,0.10],\qquad \pi_+\in[0.85,1].
\]
The observable stream means are
\[
(p_T,p_-,p_+)=(0.34,0.14,0.82).
\]
The exact population identified set from Stage 19 is
\[
q\in[0.25,0.36470588].
\]
Thus a threshold \(q_0=0.35\) is not certifiable even with infinitely many proxy observations, whereas \(q_0=0.40\) is population-identifiable as safe.

For a reproducible realized-count illustration, take \(n_T=n_-=n_+=20{,}000\) and counts
\[
(S_T,S_-,S_+)=(6800,2800,16400).
\]
Use \(\alpha=0.05\), split equally across the three streams, and Beta(1/2,1/2) mixtures. The resulting confidence intervals are approximately
\[
\begin{aligned}
C_T&=[0.32568,0.35452],\\
C_-&=[0.12966,0.15079],\\
C_+&=[0.80811,0.83150].
\end{aligned}
\]
The projection LP returns
\[
[L_q,U_q]=[0.21838,0.39829].
\]
It therefore certifies at \(q_0=0.40\), but not at \(q_0=0.35\). This is one synthetic sample path, not a coverage simulation; the coverage guarantee comes from Theorem 21.1.

The implementation is in scripts/stage21_anytime_valid_bounded_purity.py, with the reproducible output in results/stage21_anytime_valid_bounded_purity/summary.json.

## 6. What this establishes — and what it does not

Established under the stated iid/common-channel model:
- a time-uniform confidence sequence for each observable Bernoulli stream;
- a simultaneous confidence region valid under predictable adaptive allocation;
- an exact linear-program projection through the bounded-purity latent model;
- uniform false-safe probability control at level \(\alpha\).

Not established:
- expected-cost optimality or a sharp sequential lower bound;
- a power guarantee at a given budget;
- robustness to channel drift, cohort-specific sensitivity/specificity, within-heat dependence or finite-population sampling;
- validity of any proposed purity bounds in BOF operations;
- any empirical result on the uploaded industrial data.

The anytime-validity construction itself is established methodology. Howard et al. develop general time-uniform confidence sequences; Koning and van Meer (2026) show that valid fixed-horizon tests can be sequentialized without losing their terminal test. In addition, Skiredj et al. (2026 preprint) already prove a characteristic-cost theorem for a partially identified scalar target with independent priced Bernoulli streams, including a charged pilot construction. SCALE (Ham et al., 2026 preprint) already studies nested first-stage signals followed by selective costly adjudication. These works block any generic novelty claim based only on partial identification, adaptive Bernoulli allocation, pilot calibration, or selective second-stage verification.

The LP projection here is a transparent model-specific implementation, not a new confidence-sequence or sequential-certification principle. A defensible increment would have to arise from the exact feasibility-corrected common-channel geometry and an additional operationally justified action—most plausibly direct status adjudication of selected calibration units—and survive a theorem-level comparison with Skiredj et al. and SCALE.

The next nontrivial question is whether direct adjudication of selected calibration units can shrink the purity intervals enough to cross the population-identification boundary, and how to allocate costs between target proxy sampling, anchor proxy sampling and direct adjudication. That requires a new value-of-information and cost-frontier analysis. The current three-stream proxy-only procedure cannot overcome an identified-set overlap.

## References

1. Howard, S. R., Ramdas, A., McAuliffe, J., & Sekhon, J. (2021). Time-uniform, nonparametric, nonasymptotic confidence sequences. *The Annals of Statistics*, 49(2), 1055–1080. https://doi.org/10.1214/20-AOS1991
2. Koning, N. W., & van Meer, S. (2026). Anytime validity is free: inducing sequential tests. *Journal of the Royal Statistical Society: Series B*, 88(4), 1366–1384. https://doi.org/10.1093/jrsssb/qkag050
3. Obradović, F. (2024). Measuring diagnostic test performance using imperfect reference tests: A partial identification approach. *Journal of Econometrics*, 244(1), 105842. https://doi.org/10.1016/j.jeconom.2024.105842
4. Hui, S. L., & Walter, S. D. (1980). Estimating the error rates of diagnostic tests. *Biometrics*, 36, 167–171.
5. Skiredj, A., Skiredj, A., & El Fallah Seghrouchni, A. (2026). Sequential Certification of Partially Identified Product Targets: Information Limits and Adaptive Sampling. arXiv:2611.07567v1. https://arxiv.org/abs/2611.07567
6. Ham, D. W., Zhao, X., Jasin, S., & Yang, F. (2026). Human–AI-Powered Hypothesis Testing: Cost-Aware Selective AI Scoring and Sequential Human Escalation. arXiv:2609.28859v1. https://arxiv.org/abs/2609.28859
