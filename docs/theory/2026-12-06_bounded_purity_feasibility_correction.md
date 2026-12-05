# Technical note — Feasibility-corrected sharp identified set for bounded-purity calibration cohorts

**Date:** 2026-12-06  
**Status:** exact population identification result, two LP-verified synthetic counterexamples, and a corrected local-design boundary. No BOF validation.

## Executive result

The Stage 18 bounded-purity proposal uses
\[
p_T=f+\kappa q,\quad p_-=f+\kappa\pi_-,\quad
p_+=f+\kappa\pi_+,\quad \kappa=s-f>0.
\]
Writing
\[
D=p_+-p_->0,\qquad R=(p_T-p_-)/D,
\]
gives
\[
q=(1-R)\pi_-+R\pi_+.
\]

The simple interval
\[
[R\underline\pi_+,\ (1-R)\bar\pi_-+R]
\tag{20.1}
\]
is sharp **only if its two endpoint purity pairs are feasible under the probability constraints on f and s**. It is otherwise an outer bound and can be unnecessarily wide.

The exact feasible-purity set is a two-dimensional polytope. The sharp identified interval is obtained by minimizing and maximizing a linear function over that polytope. This is a small LP, not a difficult nonlinear optimization.

---

## 1. Model and observable quantities

There are three populations:
- target population, latent prevalence \(q=P(V=1)\);
- nominal negative calibration cohort, latent positive fraction \(\pi_-=P(V=1\mid A_-)\);
- nominal positive calibration cohort, latent positive fraction \(\pi_+=P(V=1\mid A_+)\).

A common binary reference channel is assumed across all three populations:
\[
P(G=1\mid V=0)=f,\qquad
P(G=1\mid V=1)=s,\qquad
0<f<s<1.
\]
Let \(\kappa=s-f\). The observable Bernoulli success probabilities are
\[
p_T=f+\kappa q,\quad
p_-=f+\kappa\pi_-,\quad
p_+=f+\kappa\pi_+.
\]
The calibration purity restrictions are
\[
0\le\pi_-\le\bar\pi_-<\underline\pi_+\le\pi_+\le1.
\tag{20.2}
\]
Assume the observed target rate is bracketed:
\[
p_-\le p_T\le p_+.
\]
If \(D=0\), the two calibration cohorts do not separate the channel and the ratio below is undefined. If \(D>0\), define \(R=(p_T-p_-)/D\in[0,1]\).

The shared-channel assumption is substantive. If f or s varies by cohort, the cancellation below fails and the model must be expanded to cohort-specific channels.

## 2. Result 1 — Exact reduction and sharp identified set

### Algebraic reconstruction

For any candidate purity pair \((\pi_-,\pi_+)\) with \(\pi_+>\pi_-\), the observable equations imply
\[
\boxed{
\kappa=\frac{D}{\pi_+-\pi_-},\quad
f=p_- - \frac{D\pi_-}{\pi_+-\pi_-},\quad
s=p_-+\frac{D(1-\pi_-)}{\pi_+-\pi_-}.
}
\tag{20.3}
\]
Also,
\[
\boxed{q=(1-R)\pi_-+R\pi_+.}
\tag{20.4}
\]

Thus a candidate purity pair is feasible exactly when it satisfies the purity box and the probability constraints \(0\le f<s\le1\) (strict inequalities for the interior model).

### Feasibility polytope

Using (20.3), the weak probability constraints are equivalent to:
\[
\pi_+-\pi_-\ge D,
\tag{20.5}
\]
\[
p_-(\pi_+-\pi_-)-D\pi_-\ge0,
\tag{20.6}
\]
\[
(1-p_-)(\pi_+-\pi_-)-D(1-\pi_-)\ge0.
\tag{20.7}
\]
Each inequality is linear in \((\pi_-,\pi_+)\). In particular, (20.6) is \(f\ge0\), (20.7) is \(s\le1\), and (20.5) is \(\kappa\le1\).

Define
\[
\begin{aligned}
\mathcal F(p_-,p_+)=\{(\pi_-,\pi_+):\;&
0\le\pi_-\le\bar\pi_-,\
\underline\pi_+\le\pi_+\le1,\\
&\text{(20.5)--(20.7) hold}\}.
\end{aligned}
\tag{20.8}
\]
The strict-interior model \(0<f<s<1\) is nonempty if and only if there exists a point in the purity rectangle for which all three inequalities (20.5)--(20.7) are strict. This is checkable by maximizing a common slack \(\epsilon\ge0\) subject to each of the three linear inequalities having slack at least \(\epsilon\). A positive optimum is equivalent to strict feasibility.

If a strict-feasible point exists, the closure of the strict-feasible set equals \(\mathcal F\): take any weakly feasible point and form its convex combination with a strict-feasible point. Every positive mixture weight satisfies all three strict inequalities and converges to the original point as the weight tends to zero. The sharp infimum/supremum under the strict model are therefore the extrema over \(\mathcal F\):
\[
\boxed{
q_L=\min_{(\pi_-,\pi_+)\in\mathcal F}
\{(1-R)\pi_-+R\pi_+\},
}
\]
\[
\boxed{
q_U=\max_{(\pi_-,\pi_+)\in\mathcal F}
\{(1-R)\pi_-+R\pi_+\}.
}
\tag{20.9}
\]
Both endpoints are solutions of two-variable linear programs. If \(\mathcal F\) is empty, the maintained common-channel/purity model is incompatible with the observed rates.

### Proof of sharpness

Necessity follows by solving the three observable-rate equations for \((f,\kappa,s,q)\), obtaining (20.3)–(20.7).

Conversely, take any \((\pi_-,\pi_+)\in\mathcal F\), reconstruct \((f,\kappa,s)\) using (20.3), and set q using (20.4). The constraints ensure \(0\le f<s\le1\), so every point in \(\mathcal F\) is a weakly valid latent configuration reproducing exactly \(p_-,p_+,p_T\). If the strict model is nonempty, the convex-mixture argument above shows every weakly feasible point is a limit of strict-interior configurations. Hence no smaller closed prevalence set is identified, and the LP extrema are the sharp infimum/supremum. The image of the compact polytope under the linear map (20.4) is an interval, proving (20.9). □

### When does the simple formula apply?

The simple endpoints in (20.1) correspond to the two purity corners
\[
(0,\underline\pi_+),\qquad(\bar\pi_-,1).
\]
For \(0<R<1\), both corresponding corners must be feasible in the closure \(\mathcal F\) for the two simple endpoints to be sharp. If either violates (20.5), (20.6) or (20.7), the corresponding endpoint moves to another vertex of the feasible polygon. At the degenerate cases \(R=0\) or \(R=1\), one coordinate drops out of q, so corner feasibility is sufficient but not necessary; solve the LP directly.

The simple interval remains an outer bound because \(\mathcal F\) is a subset of the purity rectangle. It cannot understate the identified set, but it can be too conservative and falsely label an identifiable safe case as “not certifiable.”

---

## 3. Result 2 — Numerical counterexamples to the unconstrained rectangle formula

Use
\[
\bar\pi_-=0.10,\qquad \underline\pi_+=0.90.
\]

### Example A: the naive upper endpoint is infeasible

Take
\[
p_T=0.20,\quad p_-=0.01,\quad p_+=0.90.
\]
Then
\[
D=0.89,\qquad R=0.2134831461.
\]
The simple rectangle formula gives
\[
q_L=0.1921348315,\qquad q_U^{\rm rect}=0.2921348315.
\]
But its proposed upper corner \((\pi_-,\pi_+)=(0.10,1)\) implies
\[
\kappa=0.9888889,\quad f=-0.0888889,
\]
which is impossible.

The exact LP gives
\[
\boxed{q_L=0.1921348315,\qquad q_U=0.2222222222.}
\]
The upper optimizer is
\[
(\pi_-,\pi_+)=(0.0111111111,1),
\]
with reconstructed
\[
(\kappa,f,s)=(0.9,0,0.9).
\]
If the model requires strict \(f>0\), this upper endpoint is a supremum approached as \(f\downarrow0\).

For \(q_0=0.25\), the rectangle bound crosses the threshold and would abstain, while the exact identified-set closure lies below the threshold and certifies safety at the population-identification level.

### Example B: the naive lower endpoint is infeasible

Take
\[
p_T=0.20,\quad p_-=0.10,\quad p_+=0.99.
\]
Then
\[
D=0.89,\qquad R=0.1123595506.
\]
The rectangle formula gives
\[
q_L^{\rm rect}=0.1011235955,\qquad
q_U^{\rm rect}=0.2011235955.
\]
The lower corner \((0,0.90)\) implies \(s>1\) and is infeasible.

The exact LP gives
\[
\boxed{q_L=0.1111111111,\qquad q_U=0.2011235955.}
\]
The lower optimizer is
\[
(\pi_-,\pi_+)=(0,0.9888888889),
\]
with reconstructed
\[
(\kappa,f,s)=(0.9,0.1,1).
\]
Again, under strict \(s<1\), the endpoint is a sharp infimum.

These examples show that probability feasibility must be included in the identified-set calculation before deriving any decision boundary or sample-cost coefficient.

---

## 4. Result 3 — Correct local cost formula is active-set dependent

The Stage 18 local variance formula for
\[
R=\frac{p_T-p_-}{p_+-p_-}
\]
is correct:
\[
\operatorname{Var}(\widehat R)
=
\frac1{D^2}\left[
\frac{p_T(1-p_T)}{n_T}
+\frac{(1-R)^2p_-(1-p_-)}{n_-}
+\frac{R^2p_+(1-p_+)}{n_+}
\right]+o(n^{-1}).
\tag{20.10}
\]

However, the local cost coefficient for q_U must use the derivative of the **feasibility-corrected** endpoint in (20.9).

If the rectangle upper corner is feasible and remains active in a neighborhood, then
\[
q_U=\bar\pi_-+(1-\bar\pi_-)R,
\]
and the Stage 18 coefficient
\[
\frac{2(1-\bar\pi_-)^2
\left(\sqrt{A_Tc_T}+\sqrt{A_-c_-}+\sqrt{A_+c_+}\right)^2}
{D^2\delta^2}\log(1/\alpha)
\tag{20.11}
\]
is the local candidate, where
\[
A_T=p_T(1-p_T),\quad
A_-=(1-R)^2p_-(1-p_-),\quad
A_+=R^2p_+(1-p_+),
\]
and \(\delta=q_0-q_U>0\).

If another vertex is active, q_U is a different piecewise-smooth function of \((p_T,p_-,p_+)\). Let
\[
g_i=\frac{\partial q_U}{\partial p_i},\qquad
a_i=g_i^2p_i(1-p_i),\quad i\in\{T,-,+\}.
\]
On a region with a unique stable active vertex, the delta-method variance is
\[
\operatorname{Var}(\widehat q_U)
=\sum_i\frac{a_i}{n_i}+o(n^{-1}).
\]
Under total cost \(B=\sum_i c_i n_i\), the local cost-variance optimum is
\[
n_i\propto\sqrt{\frac{a_i}{c_i}},
\]
and the corresponding one-sided local coefficient is
\[
B^*\sim
\frac{2\left(\sum_i\sqrt{a_ic_i}\right)^2}{\delta^2}
\log(1/\alpha).
\tag{20.12}
\]
At active-set switches, q_U need not be differentiable. A uniform confidence-region/LP procedure is safer than a single delta-method approximation.

This is a local regularity result, not yet a proved sequential lower-bound/attainability theorem. The exact finite-sample procedure should propagate simultaneous confidence regions for the three Bernoulli rates through the feasible-purity LP.

---

## 5. Mapping to imperfect-reference and sequential-inference literature

### Obradović (2024)

Obradović derives sharp identified sets for the true sensitivity/specificity of an index test when the reference test is imperfect and its sensitivity/specificity are known or restricted to a set S. He also derives prevalence bounds and uniformly valid asymptotic confidence sets using moment inequalities.

The current bounded-purity construction is another way of restricting the feasible reference-channel parameters \((f,s)\): the three population rates and purity bounds induce a feasible set \(\mathcal F\), which maps into an identified set for q. Therefore:
- sharp partial identification under an imperfect reference is not new;
- prevalence bounds from an imperfect reference are not new;
- uniform moment-inequality inference for such identified sets is not new.

The possible difference is the explicit use of two nominal calibration cohorts with bounded latent purity, a decision-specific false-safe threshold, and a cost-optimal sequential allocation across target and calibration streams. This must be compared under matched assumptions and cannot be inferred from the algebraic interval alone.

### Hui–Walter (1980)

Hui–Walter point identification uses at least two populations with differing prevalences and at least two conditionally independent tests, together with common test accuracy across populations. The current bounded-purity model has only one binary reference G; its purity bounds are a weaker substitute for additional test information. If a second proxy W is available and conditional independence is scientifically credible, a Hui–Walter-type point-identification model may be preferable. Conditional independence must not be imposed merely for algebraic convenience: BOF spectral/process proxies may share physical causes and measurement artifacts.

### Koning & van Meer (2026)

Koning & van Meer show that a fixed-horizon valid test can be converted into an anytime-valid sequential test by taking conditional expectations under the null. Their composite-null result uses the essential infimum across null-specific tests. Thus anytime validity by itself is not a new contribution, and a fixed-horizon robust test need not lose terminal power when sequentialized.

Their result does not solve the expected-cost-optimal adaptive allocation problem. A distinct contribution would need to establish the sharp cost frontier and attain it under the bounded-purity identified-set geometry, not merely wrap a fixed-horizon test in an anytime-valid process.

### Ham et al. (2026), SCALE: selective scoring and sequential escalation

SCALE is the closest direct prior for nested follow-up. It already derives a transcript-KL decomposition, a report-dependent residual-information frontier, a cost lower bound, finite-sample feasibility, first-order optimality, and a pilot-calibrated extension that explicitly charges the paired pilot cost. Its exact human label and two simple prevalence hypotheses differ from the bounded-purity model, but it rules out novelty claims based only on conditional verification, report-dependent escalation, pilot calibration, or generic sequential cost optimality. The residual candidate is the partially identified reference channel and the composite decision boundary, not the nested action structure itself. [SCALE manuscript](https://arxiv.org/html/2609.28859v1).

### Skiredj et al. (2026): sequential certification of partially identified targets

Skiredj, Skiredj & El Fallah Seghrouchni (arXiv:2611.07567v1, 2026-11-05) study independent Bernoulli ticket streams with separate prices, a partially identified scalar target, an answer-dependent information game, globally honest sequential certification, and a charged pilot. Their Theorem 3.1 gives a sharp high-confidence expected-cost coefficient for their product/hidden-gate geometry; Theorem 10.4 treats precision-aware pilots and joint limits.

The bounded-purity model is a three-ticket analogue: the observed parameters are ((p_T,p_-,p_+)), the identified interval is ([q_L,q_U]), and the answer set is SAFE, UNSAFE or empty depending on its relation to (q_0). Their exact product/gate theorem does not automatically cover our LP-defined interval, but the answer-dependent information-game framework is close. Any extension must prove continuity/strict-feasibility conditions for the LP value functions and handle active-set switches. A generic sequential-certification theorem for partially identified Bernoulli targets is not a defensible novelty claim. [Manuscript](https://arxiv.org/html/2611.07567v1).

### Degenne & Serré (2026 preprint) and controlled sensing

For a finite set of acquisition actions, Degenne & Serré's composite-null finite-arm testing result is directly relevant; Nitinawarat–Veeravalli provide precedent for non-uniform control costs in finite controlled Markov models. The continuous-action extension and the specific feasible-purity geometry remain to be assessed, but generic sequential information allocation is not a novelty claim.

---

## 6. Revised next gates

1. Implement (20.8)–(20.9) as the canonical population identified set; retire (20.1) as an unconditional sharp formula.
2. Derive a simultaneous confidence region for \((p_T,p_-,p_+)\) and optimize q_U over both the sampling confidence region and \(\mathcal F\). This gives a fixed-look valid upper confidence bound.
3. Use Koning–van Meer's induction theorem or a direct confidence-sequence construction for anytime validity; do not claim the sequentialization itself as new.
4. Derive the active-set-specific local cost frontier and compare it with the finite-arm composite-null rate \(D^*\), not only the KL max–min coefficient.
5. Establish whether nominal calibration cohorts and defensible purity bounds exist in BOF practice. The current ten-heat archive does not establish them.
6. Only after these gates, decide whether optional direct adjudication produces a genuinely new value-of-information result.

**Decision:** the bounded-purity candidate remains mathematically viable, but its simple interval and cost formula require feasibility correction. Partial identification and anytime validity are established areas. The only plausible incremental contribution is the decision-specific, cost-optimal sequential acquisition problem under the exact bounded-purity geometry; novelty remains unproven.

## References

1. Obradović, F. (2024). Measuring diagnostic test performance using imperfect reference tests: A partial identification approach. *Journal of Econometrics*, 244(1), 105842. https://doi.org/10.1016/j.jeconom.2024.105842
2. Hui, S. L., & Walter, S. D. (1980). Estimating the error rates of diagnostic tests. *Biometrics*, 36(1), 167–171.
3. Koning, N. W., & van Meer, S. (2026). Anytime validity is free: inducing sequential tests. *Journal of the Royal Statistical Society: Series B*, 88(4), 1366–1384. https://doi.org/10.1093/jrsssb/qkag050
4. Degenne, R., & Serré, G. (2026). The optimal rates of sequential testing and bandit identification. arXiv:2612.05673v1. https://arxiv.org/abs/2612.05673
5. Salim, A., & Welsh, A. H. (2009). Designing 2-phase prevalence studies in the absence of a “gold standard” test. *American Journal of Epidemiology*, 170(3), 369–378. https://doi.org/10.1093/aje/kwp122
