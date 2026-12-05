# Stage 22 — Five-action characteristic-cost game: numerical saddle candidate

**Date:** 2026-12-06  
**Status:** model-specific finite-action information game; numerical saddle candidate only. No global optimality certificate and no BOF validation.

## Executive result

Stage 20 introduced five acquisition actions: three inexpensive proxy-only streams and two expensive paired status-plus-proxy calibration streams. This stage writes the correct global characteristic-cost game and computes a reproducible numerical saddle candidate for one synthetic interior benchmark.

The key methodological correction is that the five-action alternative family is **not convex in the joint action-law space**. Therefore the minimax interchange used in the proxy-only three-ticket problem cannot be carried over automatically. The relevant rate is the max–min design game
\[
\boxed{
\Gamma(\vartheta)=
\sup_{w\in\Delta_5}
\inf_{\vartheta'\in\Theta_0}
\sum_{a=1}^{5}\frac{w_a}{c_a}
D_{\rm KL}(P_\vartheta^a\Vert P_{\vartheta'}^a),
}
\tag{22.1}
\]
where \(w_a\) is an **expenditure share**, not a sample-count share.

For the benchmark below, numerical optimization finds a saddle candidate with
\[
\widehat\Gamma=0.002272936131,\qquad
1/\widehat\Gamma=439.95957.
\]
All five cost-normalized action divergences are equal at the candidate, the nuisance KKT residual is \(1.5\times10^{-11}\), and 21 deterministic local starts converge to the same inner solution. This is strong numerical evidence, but **not a proof of global optimality**. The candidate alternative gives an upper bound on \(\Gamma\); the nonconvex inner problem still needs a certified lower bound.

## 1. Five-action experiment

Let
\[
\vartheta=(q,f,s,\pi_-,\pi_+),\qquad
\kappa=s-f>0.
\]
The proxy-positive rates are
\[
p_T=f+\kappa q,\qquad
p_-=f+\kappa\pi_-,\qquad
p_+=f+\kappa\pi_+.
\]

The actions are
\[
\mathcal A=\{T_G,-_G,+_G,-_{VG},+_{VG}\}.
\]
The first three return Bernoulli proxy observations with means \(p_T,p_-,p_+\). The last two return paired observations \((V,G)\) from the negative and positive calibration cohorts. In a cohort with prevalence \(\pi\),
\[
P(V=1,G=1)=\pi s,\quad P(V=1,G=0)=\pi(1-s),
\]
\[
P(V=0,G=1)=(1-\pi)f,\quad
P(V=0,G=0)=(1-\pi)(1-f).
\]
The target population is never directly adjudicated.

The synthetic benchmark uses
\[
\vartheta=(0.30,0.10,0.90,0.05,0.90),
\quad q_0=0.35,
\]
\[
\pi_-\in[0,0.10],\qquad
\pi_+\in[0.85,1],
\]
and action costs
\[
c=(0.30,0.20,0.20,2,2).
\]
The unsafe alternative set is \(\Theta_0=\{\vartheta':q'\ge q_0\}\), with the same purity and common-channel restrictions. Costs are synthetic and are not estimates of BOF sampling or laboratory costs.

## 2. Exact action-level KL decomposition

For a paired action, the chain rule gives
\[
\boxed{
D_{\rm KL}(P_{\vartheta}^{VG}\Vert P_{\vartheta'}^{VG})
=
\operatorname{kl}(\pi\Vert\pi')
+\pi\,\operatorname{kl}(s\Vert s')
+(1-\pi)\,\operatorname{kl}(f\Vert f').
}
\tag{22.2}
\]
This is exact because \(V\sim\operatorname{Bernoulli}(\pi)\), while \(G\mid V=1\sim\operatorname{Bernoulli}(s)\) and \(G\mid V=0\sim\operatorname{Bernoulli}(f)\).

Consequently the five-action game can be evaluated without repeatedly constructing four-cell tables:
\[
\begin{aligned}
J(w,\vartheta')={}&
\frac{w_T}{c_T}\operatorname{kl}(p_T,p_T')
+\frac{w_-}{c_-^G}\operatorname{kl}(p_-,p_-')
+\frac{w_+}{c_+^G}\operatorname{kl}(p_+,p_+')\\
&+\frac{w_{-V}}{c_-^{VG}}
\left[
\operatorname{kl}(\pi_-,\pi_-')
+\pi_-\operatorname{kl}(s,s')
+(1-\pi_-)\operatorname{kl}(f,f')
\right]\\
&+\frac{w_{+V}}{c_+^{VG}}
\left[
\operatorname{kl}(\pi_+,\pi_+')
+\pi_+\operatorname{kl}(s,s')
+(1-\pi_+)\operatorname{kl}(f,f')
\right].
\end{aligned}
\tag{22.3}
\]
Here the unprimed probabilities are fixed at the safe data-generating parameter; primed probabilities belong to the unsafe alternative.

If \(C\) is total expenditure and \(w_a\) is the fraction spent on action a, then the corresponding sample-count fraction is
\[
r_a=
\frac{w_a/c_a}{\sum_b w_b/c_b}.
\tag{22.4}
\]
Confusing \(w\) with sample-count proportions produces the wrong cost-normalized game.

## 3. Sequential-theory status and the minimax warning

The five actions have finite observation alphabets and are sampled as fresh observations from the selected action. Degenne and Serré (2026), Theorem 6.9 and Proposition 6.14, provide the finite-alphabet composite-null sequential-testing rate and its first-order expected-sample-size interpretation. Unequal acquisition costs are handled by expenditure normalization in (22.1). Thus the generic sequential lower/upper principle is established prior art; the current task is the model-specific information game, not a new sequential-testing theorem.

A minimax shortcut is **not** justified here. The shared-channel alternative family is nonconvex in the joint action-law space. For example, take two unsafe parameter points
\[
\vartheta_A=(0.40,0.10,0.90,0.02,0.90),\qquad
\vartheta_B=(0.50,0.20,0.80,0.08,0.95).
\]
Both satisfy the benchmark purity bounds and \(q'\ge0.35\). Mix their negative-cohort paired laws equally. The resulting conditional sensitivity is
\[
s_-^{\rm mix}
=\frac{0.02(0.90)+0.08(0.80)}{0.02+0.08}=0.82.
\]
Mix their positive-cohort paired laws equally. The conditional sensitivity becomes
\[
s_+^{\rm mix}
=\frac{0.90(0.90)+0.95(0.80)}{0.90+0.95}
=0.84864865.
\]
These are different, so the mixture cannot be generated by one common sensitivity \(s'\). The joint action-law family is therefore not convex.

Accordingly, do **not** replace (22.1) by
\[
\inf_{\vartheta'\in\Theta_0}\max_a
\frac{D_{\rm KL}(P_\vartheta^a\Vert P_{\vartheta'}^a)}{c_a}
\]
unless a saddle-point or other equality proof is supplied. That min–max expression is an upper bound on the max–min rate in general. The proxy-only Stage 21 problem admitted a convex observable-polytope argument; the paired-adjudication model does not inherit it automatically.

## 4. Numerical saddle candidate

A differential-evolution search for the pure-alternative upper bound, followed by a KKT root solve for the expenditure shares and a deterministic multistart inner check, gives the candidate unsafe alternative
\[
\widehat\vartheta'
=(q',f',s',\pi_-',\pi_+')
=(0.35,0.07896463,0.87516113,0.06379356,0.91592850).
\]
The candidate lies on the threshold boundary \(q'=q_0\). The one-sided derivative in the \(q'\) direction is positive (\(0.0905561\)), consistent with a lower-boundary minimizer.

| Action | Cost | Expenditure share \(w_a\) | Sample share \(r_a\) |
|---|---:|---:|---:|
| Target proxy \(T_G\) | 0.30 | 44.45% | 62.33% |
| Negative proxy \(-_G\) | 0.20 | 8.17% | 17.18% |
| Positive proxy \(+_G\) | 0.20 | 5.56% | 11.70% |
| Negative paired \(-_{VG}\) | 2.00 | 25.55% | 5.37% |
| Positive paired \(+_{VG}\) | 2.00 | 16.26% | 3.42% |

The paired actions account for 41.82% of expenditure but only 8.79% of acquired observations. This is the expected signature of expensive calibration evidence.

At the candidate alternative, the action divergences are
\[
D_a=(0.00068188084,\ 0.00045458723,\ 0.00045458723,\
0.00454587226,\ 0.00454587226),
\]
and every cost-normalized divergence is
\[
D_a/c_a=0.00227293613.
\]
The KKT residual is \(1.53\times10^{-11}\). The numerical inner optimizer returns the same objective from 21 successful deterministic starts. These checks support a saddle candidate; they do not rule out a remote, lower nonconvex minimum.

A preliminary interval branch-and-bound calculation was then run for the fixed candidate expenditure shares. After 500,000 expanded boxes, its interval relaxation gives
\[
0.00194131895\leq
\inf_{\vartheta'\in\Theta_0}J(\widehat w,\vartheta')
\leq0.00227293613.
\]
Since \(\Gamma\geq\inf_{\vartheta'}J(\widehat w,\vartheta')\), while the feasible equalizing alternative gives \(\Gamma\leq0.00227293613\), the resulting preliminary range is
\[
\boxed{0.00194131895\leq\Gamma\leq0.00227293613,}
\]
or a characteristic-cost interval of approximately \([439.96,515.11]\). The interval lower-bound logic uses independent enclosures of the Bernoulli KL terms over each parameter box. The current implementation uses floating-point arithmetic without formally verified directed rounding, and the gap remains material; it is a useful global lower-bound prototype, not a formal certificate.

The Stage 20 local Fisher design gives 433.33497 from the quadratic approximation and 447.90611 from its fixed-allocation nonlinear profile-KL check. The numerical saddle candidate improves the latter by about 1.77%, while remaining about 1.53% above the local quadratic coefficient. This is a finite-margin design comparison, not a universal efficiency claim.

**Interpretation of the numerical status:** 439.95957 is the lower endpoint of the current characteristic-cost interval, not a proved exact coefficient. The next step is to tighten and formally verify the interval lower bound or derive an analytic global saddle proof.

Reproducible code and output are in:
- scripts/stage22_five_action_game.py
- results/stage22_five_action_game/summary.json

## 5. Prior-art and novelty decision

The generic sequential theory is not new:
- Degenne and Serré (2026) cover finite-action composite-null sequential testing and finite-alphabet rate equality.
- Ham et al. (2026), SCALE, already studies cost-aware selective proxy scoring, direct human verification, adaptive escalation, paired pilot data and first-order cost optimality.
- Skiredj et al. (2026) already establish characteristic-cost sequential certification for a partially identified target with independently priced observation streams.

The possible model-specific increment is narrower: two bounded-purity calibration cohorts share one imperfect measurement channel, while direct adjudication is available only for selected calibration units and the target population remains unverified. The endpoint-purity constructions in Theorem 20.2 show that each paired cohort can be separately necessary for a uniform guarantee over a parameter space containing \(\pi_-=0\) and \(\pi_+=1\). That geometry must be compared carefully with latent-class validation and SCALE; it is not automatically a publishable novelty claim.

## 6. Next proof and empirical gates

1. **Global numerical certification:** tighten and formally verify the interval-relaxation lower bound at the candidate design, preferably with directed rounding or an independently checkable certificate. Multistart optimization alone is insufficient.
2. **Sensitivity:** map the game over \(q_0-q\), purity widths, channel separation and action-cost ratios. Identify when one paired cohort is enough and when both are necessary.
3. **Model robustness:** relax the common-channel assumption and test cohort-specific sensitivity/specificity, heat-level dependence and finite-population sampling. The iid action-stream model is not a substitute for an industrial sampling design.
4. **Operational definition:** specify what \(V\) means in BOF off-gas soft sensing, what constitutes direct adjudication, and the actual costs and sampling unit.
5. **Empirical validation:** only after the observation protocol is grounded should the uploaded industrial data be used to test the model and compare against standard soft-sensing baselines.

**Decision:** continue as a model-specific numerical/theoretical candidate. No Q2 novelty claim, no exact global-cost claim and no BOF empirical validation are made at this stage.

## References

1. Degenne, R., & Serré, G. (2026). *The optimal rates of sequential testing and bandit identification*. arXiv:2612.05673v1. https://arxiv.org/abs/2612.05673
2. Ham, D. W., Zhao, X., Jasin, S., & Yang, F. (2026). *Human–AI-Powered Hypothesis Testing: Cost-Aware Selective AI Scoring and Sequential Human Escalation*. arXiv:2609.28859v1. https://arxiv.org/abs/2609.28859
3. Skiredj, A., Skiredj, A., & El Fallah Seghrouchni, A. (2026). *Sequential Certification of Partially Identified Product Targets: Information Limits and Adaptive Sampling*. arXiv:2611.07567v1. https://arxiv.org/abs/2611.07567
4. Hui, S. L., & Walter, S. D. (1980). Estimating the error rates of diagnostic tests. *Biometrics*, 36, 167–171.


## Addendum — preliminary interval-relaxation lower bound

**Interpretation of the numerical status:** because \(\widehat\vartheta'\) is a feasible unsafe alternative and equalizes all five normalized divergences, it gives an upper bound \(\Gamma\le0.00227293613\). A follow-up interval-relaxation branch-and-bound calculation at the candidate expenditure design, with 500,000 expanded nodes, gives a preliminary lower bound of 0.00194131895. The resulting numerical bracket is \([0.00194132,0.00227294]\), corresponding to a cost-coefficient interval \([439.96,515.11]\). The implementation uses floating-point arithmetic without formally verified directed rounding, so this is not a machine-certified interval. The saddle candidate is still not an exact characteristic-cost result.
