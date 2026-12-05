# Stage 19 — Bounded-purity anchors: sharp partial identification and the proxy-only impossibility boundary

**Date:** 2026-12-06  
**Status:** exact one-stratum identification result and local cost benchmark; no sequential optimality theorem and no BOF validation. This is a first falsification gate for the revised Stage 18 research question, not an originality claim.

## 1. Why this subproblem comes first

Stage 14–17 assumes that the positive and negative calibration samples have known latent status. Stage 12 had already flagged that if these controls are themselves imperfect and uncalibrated, the identifiability problem returns. The Stage 18 proposal makes that gap precise: replace pure anchors by two calibration cohorts whose latent positive fractions are known only to lie in bounded intervals.

The first question is not how to optimize a sequential test. It is whether the latent target prevalence is identified well enough for any test to certify safety, even with infinitely many proxy observations.

## 2. One-stratum model

Let \(V\in\{0,1\}\) be the latent target status and let
\[
q=P(V=1\mid A=T)
\]
be the target prevalence. A binary reference measurement \(G\) has a common channel across the target and both calibration cohorts:
\[
f=P(G=1\mid V=0,A),\qquad
s=P(G=1\mid V=1,A),\qquad
0<f<s<1.
\]
Write \(\kappa=s-f>0\).

The negative and positive calibration cohorts are not pure:
\[
\pi_-=P(V=1\mid A=-)\in[0,\bar\pi_-],
\qquad
\pi_+=P(V=1\mid A=+)\in[\underline\pi_+,1],
\]
where
\[
0\le\bar\pi_-<\underline\pi_+\le1.
\]
The common-channel/transportability assumption is essential: f and s do not vary by cohort.

The three observable positive rates are
\[
p_T=f+\kappa q,\qquad
p_-=f+\kappa\pi_-,\qquad
p_+=f+\kappa\pi_+.
\]
Assume the target prevalence is bracketed by the calibration cohorts:
\[
p_-\le p_T\le p_+.
\]
Define
\[
D=p_+-p_->0,\qquad
R=\frac{p_T-p_-}{p_+-p_-}\in[0,1].
\tag{19.1}
\]
Then
\[
R=\frac{q-\pi_-}{\pi_+-\pi_-},
\qquad
q=(1-R)\pi_-+R\pi_+.
\tag{19.2}
\]

## 3. Theorem 19.1 — Sharp identified set

For fixed observable rates \((p_T,p_-,p_+)\), suppose every pair
\((u,v)\in[0,\bar\pi_-]\times[\underline\pi_+,1]\) yields admissible channel parameters
\[
\kappa(u,v)=\frac{D}{v-u},\qquad
f(u,v)=p_--\kappa(u,v)u,\qquad
s(u,v)=f(u,v)+\kappa(u,v),
\]
with \(0<f(u,v)<s(u,v)<1\). Then the sharp identified set for q is
\[
\boxed{
\mathcal Q(p_T,p_-,p_+)
=
\left[
R\underline\pi_+,\;
(1-R)\bar\pi_-+R
\right].
}
\tag{19.3}
\]

### Proof

Equation (19.2) expresses q as an affine function of \((\pi_-,\pi_+)\). Since \(R\in[0,1]\), it is nondecreasing in both coordinates. Therefore its minimum over the purity rectangle is attained at \((\pi_-,\pi_+)=(0,\underline\pi_+)\), and its maximum at \((\bar\pi_-,1)\). This gives the endpoints in (19.3).

For sharpness, take any admissible \((u,v)\) in the rectangle and define \(\kappa(u,v),f(u,v),s(u,v)\) as above, together with
\[
q(u,v)=(1-R)u+Rv.
\]
Then
\[
f+\kappa u=p_-,\qquad
f+\kappa v=p_+,\qquad
f+\kappa q(u,v)=p_-+RD=p_T.
\]
Thus every q in the image of the rectangle generates exactly the same observable rates. The rectangle is connected and q is continuous, so the image is the full interval between the two endpoint values. Both endpoint parameterizations are admissible by assumption. Hence the set is sharp. \(\square\)

**Important qualification.** If the reconstructed f or s violates the interior channel constraints at some purity pairs, the sharp set is instead the image of the feasible subset
\[
\mathcal F(p)=
\{(u,v)\in[0,\bar\pi_-]\times[\underline\pi_+,1]:
0<f(u,v)<s(u,v)<1\}.
\]
The simple endpoints in (19.3) remain sharp only if the extremal corners are feasible; the full rectangle condition above is a convenient sufficient condition.

## 4. Theorem 19.2 — Exact proxy-only impossibility

Let \(q_0\) be the safety threshold and suppose
\[
q_L=R\underline\pi_+<q_0\le
q_U=(1-R)\bar\pi_-+R.
\tag{19.4}
\]
Then no procedure using only proxy observations G from the target, negative-anchor and positive-anchor cohorts can simultaneously satisfy
\[
\sup_{q\ge q_0}P(\text{certify safe})\le\alpha,
\qquad
\inf_{q<q_0}P(\text{certify safe})\ge1-\beta
\]
when \(\alpha+\beta<1\).

### Proof

By Theorem 19.1, the lower and upper endpoints qL and qU are attained by two admissible latent parameter configurations. Both configurations induce exactly the same Bernoulli means \((p_T,p_-,p_+)\), hence exactly the same joint law for every finite collection of proxy observations. They therefore induce the same transcript law under any adaptive policy whose actions depend only on past proxy observations and randomization independent of the latent parameters.

The lower-endpoint configuration is safe because qL<q0; the upper-endpoint configuration is unsafe because qU≥q0. Let \(\gamma\) be the common probability of issuing a safe certificate under these observationally equivalent configurations. Uniform validity requires \(\gamma\le\alpha\), while power requires \(\gamma\ge1-\beta\). This is impossible if \(\alpha+\beta<1\). \(\square\)

This is stronger than a large-sample lower bound: the two worlds are observationally identical. Increasing the proxy sample size cannot resolve the ambiguity. One must tighten the purity bounds, obtain an additional measurement channel, or purchase direct-status adjudication.

## 5. Population-level certifiability regions

The sharp interval gives three regimes:

| Condition | Population-level conclusion |
|---|---|
| \(q_U<q_0\) | Uniform safety is identifiable from proxy streams |
| \(q_L<q_0\le q_U\) | The identified set crosses the threshold; proxy-only certification is impossible |
| \(q_L\ge q_0\) | Uniform unsafety is identifiable |

The strict inequality in the first row matters. If qU equals q0, the least-favourable configuration belongs to the unsafe null and prevents a uniform high-power safe certificate.

This is an identification statement. It does not yet provide a finite-sample confidence sequence or a sequential policy.

## 6. Local proxy-only cost benchmark

Suppose independent Bernoulli samples are acquired from the three streams, with sample sizes \(n_T,n_-,n_+\) and per-observation costs \(c_T,c_-,c_+>0\). Let \(v_j=p_j(1-p_j)\).

The gradient of R with respect to \((p_T,p_-,p_+)\) is
\[
\nabla R=
\frac1D\bigl(1,\;-(1-R),\;-R\bigr).
\]
Consequently, the delta-method variance is
\[
\operatorname{Var}(\widehat R)
=
\frac1{D^2}\left[
\frac{v_T}{n_T}
+\frac{(1-R)^2v_-}{n_-}
+\frac{R^2v_+}{n_+}
\right]+o(n^{-1}).
\tag{19.5}
\]
Since
\[
q_U(R)=\bar\pi_-+(1-\bar\pi_-)R,
\]
the variance of its plug-in estimator is \((1-\bar\pi_-)^2\) times (19.5).

Define
\[
A_T=v_T,\quad
A_-=(1-R)^2v_-,\quad
A_+=R^2v_+,
\]
\[
S_R=\sqrt{A_Tc_T}+\sqrt{A_-c_-}+\sqrt{A_+c_+}.
\]
Under a total proxy-sampling budget
\[
B=c_Tn_T+c_-n_-+c_+n_+,
\]
Cauchy–Schwarz gives
\[
\min_{n_T,n_-,n_+}
\left(\frac{A_T}{n_T}+\frac{A_-}{n_-}+\frac{A_+}{n_+}\right)
=\frac{S_R^2}{B},
\]
with the Neyman allocation
\[
\boxed{
\frac{n_j^*}{B}
=
\frac{\sqrt{A_j/c_j}}{S_R}.
}
\tag{19.6}
\]

Let \(\delta=q_0-q_U>0\) be a small safety margin. A local quadratic expansion of the product Bernoulli KL divergence to the least-favourable boundary \(q_U=q_0\) gives
\[
\inf_{p':q_U(p')=q_0}
\sum_{j\in\{T,-,+\}}n_j
\operatorname{kl}(p_j,p'_j)
=
\frac{D^2\delta^2}
{2(1-\bar\pi_-)^2}
\frac{B}{S_R^2}
+o(B\delta^2).
\tag{19.7}
\]
Thus the local cost benchmark for log-evidence L is
\[
\boxed{
B_{\rm proxy}^{\rm local}
\sim
\frac{2(1-\bar\pi_-)^2S_R^2}
{D^2\delta^2}\,L.
}
\tag{19.8}
\]
Since \(D=\kappa(\pi_+-\pi_-)\), the weak-identification penalty scales as
\[
\{\kappa(\pi_+-\pi_-)\}^{-2}\delta^{-2}.
\]

Equation (19.8) is a local benchmark, not yet a theorem for an adaptive sequential test. For a fixed non-small margin, the exact coefficient is the finite-action composite KL allocation problem over the null set \(q_U(p')\ge q_0\). The weighted Neyman allocation is standard and should not be claimed as an independent novelty.

## 7. Synthetic exact counterexample

Take
\[
f=0.10,\quad s=0.90,\quad q=0.30,
\]
\[
\pi_-=0.05,\quad \pi_+=0.90,
\]
with purity bounds
\[
\pi_-\in[0,0.10],\qquad
\pi_+\in[0.85,1].
\]
The observable rates are
\[
p_T=0.34,\qquad p_-=0.14,\qquad p_+=0.82.
\]
Therefore
\[
D=0.68,\quad R=0.29411765,
\]
and
\[
\boxed{\mathcal Q=[0.25,\;0.36470588].}
\]

Two endpoint configurations reproduce exactly the same observable rates:

| Configuration | \(\pi_-\) | \(\pi_+\) | f | s | q |
|---|---:|---:|---:|---:|---:|
| Lower endpoint | 0 | 0.85 | 0.140000 | 0.940000 | 0.250000 |
| Upper endpoint | 0.10 | 1 | 0.064444 | 0.820000 | 0.364706 |

For safety threshold \(q_0=0.35\), one configuration is safe and the other unsafe, yet the proxy data law is identical. This is an exact impossibility example, not a low-power simulation.

For \(q_0=0.40\), the entire identified set is safe. With proxy costs \((c_T,c_-,c_+)=(1,2,3)\), the local Neyman allocation per unit budget is approximately
\[
(0.46634,\;0.17050,\;0.06422)
\]
observations per cost unit in the target, negative-anchor and positive-anchor streams, respectively. At budget \(B=10{,}000\), the exact profile KL to the local null boundary is 3.36564, compared with the quadratic approximation 3.44574 (ratio 0.97675). The numerical agreement is a local approximation check, not evidence of sequential optimality.

## 8. Falsification and next research gate

1. **Transportability:** if f or s differs across target and anchor cohorts, the ratio cancellation in (19.2) fails. The model must then be expanded to cohort-specific channels; the identified set may be much wider or unbounded.
2. **Bracketing:** if \(p_T\notin[p_-,p_+]\), then R is outside [0,1] and Theorem 19.1 does not apply. A general feasible-corner analysis is required.
3. **Interior feasibility:** the reconstructed endpoint channels must satisfy \(0<f<s<1\). This is checked explicitly in the synthetic example and must be part of the theorem's assumptions.
4. **Purity information:** the bounds \(\bar\pi_-\) and \(\underline\pi_+\) must come from defensible external process knowledge. If they are arbitrary guesses, the resulting certificate has no scientific validity.
5. **Additional adjudication:** if the identified interval crosses q0, a costly direct-status audit on calibration cohorts may shrink the purity uncertainty. The next model should jointly optimize target proxy samples, anchor proxy samples and anchor adjudications. This is the nontrivial extension; merely using (19.6) is Neyman allocation.
6. **Prior art:** compare the resulting model against Hui–Walter multi-population latent-class identification, Salim–Welsh two-phase no-gold-standard designs, Obradović partial identification under imperfect reference tests, and SCALE's exact-label pilot calibration.

**Decision:** Theorem 19.1 and the proxy-only impossibility result are mathematically established under the explicit common-channel and interior-feasibility assumptions. They identify a real limitation of the current perfect-anchor model. The local cost formula is a benchmark only. Do not yet call this an original SCI contribution; proceed to the optional-adjudication model and full prior-art audit.

## References

1. Ham, D. W., Zhao, X., Jasin, S., & Yang, F. (2026). Human–AI-Powered Hypothesis Testing: Cost-Aware Selective AI Scoring and Sequential Human Escalation. arXiv:2609.28859v1. https://arxiv.org/abs/2609.28859
2. Salim, A., & Welsh, A. H. (2009). Designing 2-Phase Prevalence Studies in the Absence of a “Gold Standard” Test. *American Journal of Epidemiology*, 170(3), 369–378. https://doi.org/10.1093/aje/kwp122
3. Obradović, F. (2024). Measuring diagnostic test performance using imperfect reference tests: A partial identification approach. *Journal of Econometrics*, 244(1), 105842. https://doi.org/10.1016/j.jeconom.2024.105842
4. Hui, S. L., & Walter, S. D. (1980). Estimating the error rates of diagnostic tests. *Biometrics*, 36, 167–171.
