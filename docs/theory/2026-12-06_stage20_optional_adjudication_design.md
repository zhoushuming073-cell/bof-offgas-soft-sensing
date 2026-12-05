# Stage 20 — Optional adjudication of imperfect anchors: an O(log(1/alpha)) necessity result and local five-action design

**Date:** 2026-12-06  
**Status:** exact pairwise lower bound plus local Fisher-design calculation; sequential first-order attainability remains open. Synthetic only; no BOF validation.

## 1. Research question

Stage 19 proved that proxy-only sampling cannot certify safety when the bounded-purity identified set crosses the threshold. The next question is operational:

> If direct status adjudication is available only at a high cost, how many adjudicated calibration units are fundamentally necessary, and how should they be allocated between the two imperfect anchor cohorts and proxy-only streams?

This differs from a standard pilot-calibration problem. In the difficult regime, the target proxy distribution can be exactly identical under a safe and an unsafe latent world. A small pilot can estimate nuisance parameters, but it cannot create the \(\log(1/\alpha)\) evidence needed to distinguish those worlds.

## 2. Five-action observation model

Let
\[
\vartheta=(q,f,s,\pi_-,\pi_+),\qquad 0<f<s<1.
\]
The target and two calibration cohorts share the same reference channel. Their proxy-positive probabilities are
\[
p_T=f+(s-f)q,\quad
p_-=f+(s-f)\pi_-,\quad
p_+=f+(s-f)\pi_+.
\]

There are five acquisition actions:

| Action | Observation | Cost |
|---|---|---:|
| \(T_G\) | Target proxy \(G_T\sim{\rm Bernoulli}(p_T)\) | \(c_T\) |
| \(-_G\) | Negative-cohort proxy \(G_-\sim{\rm Bernoulli}(p_-)\) | \(c_-^G\) |
| \(+_G\) | Positive-cohort proxy \(G_+\sim{\rm Bernoulli}(p_+)\) | \(c_+^G\) |
| \(-_{VG}\) | Paired direct status and proxy \((V,G)\) in the negative cohort | \(c_-^{VG}\) |
| \(+_{VG}\) | Paired direct status and proxy \((V,G)\) in the positive cohort | \(c_+^{VG}\) |

The target population is never directly adjudicated. The paired actions are performed only in the calibration cohorts. A paired observation in a cohort with latent prevalence \(\pi\) has four-cell probabilities
\[
P(V=1,G=1)=\pi s,\quad P(V=1,G=0)=\pi(1-s),
\]
\[
P(V=0,G=1)=(1-\pi)f,\quad
P(V=0,G=0)=(1-\pi)(1-f).
\tag{20.1}
\]

The hypothesis is
\[
H_0:q\ge q_0\quad\text{(unsafe)},\qquad
H_1:q<q_0\quad\text{(safe)}.
\]
All action-selection rules may depend predictably on past observations.

## 3. Theorem 20.1 — Proxy-only calibration cannot be replaced by an \(o(\log(1/\alpha))\) pilot in the crossing regime

Consider two admissible parameter points \(\vartheta_S,\vartheta_U\) such that
\[
q_S<q_0\le q_U,
\]
but
\[
p_T(\vartheta_S)=p_T(\vartheta_U),\quad
p_-(\vartheta_S)=p_-(\vartheta_U),\quad
p_+(\vartheta_S)=p_+(\vartheta_U).
\tag{20.2}
\]
Let
\[
d_-=
D_{\rm KL}\!\left(P_{\vartheta_S}^{-_{VG}}
\Vert P_{\vartheta_U}^{-_{VG}}\right),\quad
d_+=
D_{\rm KL}\!\left(P_{\vartheta_S}^{+_{VG}}
\Vert P_{\vartheta_U}^{+_{VG}}\right).
\]
For every sequential policy satisfying
\[
P_{\vartheta_U}(\text{certify safe})\le\alpha,\qquad
P_{\vartheta_S}(\text{certify safe})\ge1-\beta,
\]
the stopped change-of-measure inequality gives
\[
\boxed{
\mathbb E_{\vartheta_S}[N_-^{VG}]d_-
+\mathbb E_{\vartheta_S}[N_+^{VG}]d_+
\ge \operatorname{kl}(1-\beta,\alpha).
}
\tag{20.3}
\]

### Proof

The three proxy-only action laws are identical under the two parameter points by (20.2), so their likelihood-ratio increments are zero. The paired-action log-likelihood increments have conditional expected values d_- and d_+, respectively. The predictable action-selection probabilities cancel in the transcript likelihood ratio. Hence
\[
D_{\rm KL}(\mathbb P_{\vartheta_S}^{\pi}
\Vert\mathbb P_{\vartheta_U}^{\pi})
=
E_{\vartheta_S}[N_-^{VG}]d_-
+E_{\vartheta_S}[N_+^{VG}]d_+.
\]
Applying data processing to the event “certify safe” yields the right-hand side of (20.3). \(\square\)

If \(d_{\max}=\max(d_-,d_+)<\infty\), then
\[
E_{\vartheta_S}[N_-^{VG}+N_+^{VG}]
\ge\frac{\operatorname{kl}(1-\beta,\alpha)}{d_{\max}}
=\Omega(\log(1/\alpha))
\]
when \(\beta\to0\). Therefore an \(o(\log(1/\alpha))\) paired calibration pilot cannot solve the crossing-identified-set problem. This is an exact pairwise lower bound, not a heuristic about pilot size.

For paired-action costs \(c_-^{VG},c_+^{VG}\), (20.3) also implies
\[
E[C_{VG}]
\ge
\frac{\operatorname{kl}(1-\beta,\alpha)}
{\max\{d_-/c_-^{VG},\,d_+/c_+^{VG}\}}.
\tag{20.4}
\]
This bound is pair-specific. Uniform optimal design must optimize over all unsafe alternatives; the most informative paired cohort can change with the least-favourable alternative.

## 3.1 Theorem 20.2 — both paired anchor types can be separately necessary

The aggregate bound (20.3) does not by itself show that both paired actions are needed. Under purity intervals that include the endpoints \(\pi_-=0\) and \(\pi_+=1\), we can construct two separate indistinguishable pairs.

### Pair A: positive paired adjudication is necessary

Take \(q_0=0.28\), purity bounds \(\pi_-\in[0,0.25]\), \(\pi_+\in[0.70,1]\), and the two worlds
\[
\vartheta_{S,A}=(q,f,s,\pi_-,\pi_+)
=(0.25,0.10,0.90,0,0.75),
\]
\[
\vartheta_{U,A}
=(0.30769231,0.10,0.75,0,0.92307692).
\]
Both have exactly the same proxy rates
\[
(p_T,p_-,p_+)=(0.30,0.10,0.70).
\]
The negative cohort is pure V=0 in both worlds, so its paired \((V,G)\) distribution is identical: V=0 and G is Bernoulli(0.10). The positive paired distributions differ, with
\[
d_{+,A}=D_{\rm KL}(P_{\vartheta_{S,A}}^{+_{VG}}
\Vert P_{\vartheta_{U,A}}^{+_{VG}})
=0.19327947.
\]
All other action laws are identical. Therefore every uniformly valid policy must satisfy
\[
\boxed{
E_{\vartheta_{S,A}}[N_+^{VG}]
\ge
\frac{\operatorname{kl}(1-\beta,\alpha)}{0.19327947}.
}
\]
If \(c_+^{VG}=2\), the positive paired-adjudication cost is at least
\[
10.34771\,\operatorname{kl}(1-\beta,\alpha).
\]

### Pair B: negative paired adjudication is necessary

Take
\[
\vartheta_{S,B}
=(0.25,0.10,0.90,0.125,1),
\]
\[
\vartheta_{U,B}
=(0.31818182,0.02,0.90,0.20454545,1).
\]
Both have exactly the same proxy rates
\[
(p_T,p_-,p_+)=(0.30,0.20,0.90).
\]
The positive cohort is pure V=1 in both worlds, so its paired \((V,G)\) distribution is identical: V=1 and G is Bernoulli(0.90). The negative paired distributions differ, with
\[
d_{-,B}=D_{\rm KL}(P_{\vartheta_{S,B}}^{-_{VG}}
\Vert P_{\vartheta_{U,B}}^{-_{VG}})
=0.09560089.
\]
All other action laws are identical. Therefore
\[
\boxed{
E_{\vartheta_{S,B}}[N_-^{VG}]
\ge
\frac{\operatorname{kl}(1-\beta,\alpha)}{0.09560089}.
}
\]
If \(c_-^{VG}=2\), the negative paired-adjudication cost is at least
\[
20.92031\,\operatorname{kl}(1-\beta,\alpha).
\]

### Consequence and scope

The two pairs prove a uniform-design necessity statement over a parameter space containing both pure-anchor boundaries: positive paired adjudication is necessary at one admissible safe point, and negative paired adjudication is necessary at another. Both requirements are \(\Omega(\log(1/\alpha))\) when \(\beta\to0\).

This does **not** imply that both paired actions are necessary at every interior parameter point. If the purity parameter space is bounded away from \(\pi_-=0\) and \(\pi_+=1\), one paired cohort may contain both latent classes and identify both f and s. The separate necessity is driven by allowing the endpoint-purity configurations.

The proof is the same stopped-KL/data-processing argument as Theorem 20.1, but the constructed pairs isolate one paired action at a time. It is a model-specific identifiability result, not a new general sequential-testing theorem.

## 4. Interior observationally equivalent example

Use the Stage 19 observable rates
\[
(p_T,p_-,p_+)=(0.34,0.14,0.82)
\]
and threshold \(q_0=0.32\). Two *interior* parameter points are:

| Parameter | Safe world \(\vartheta_S\) | Unsafe world \(\vartheta_U\) |
|---|---:|---:|
| q | 0.260000 | 0.354706 |
| f | 0.132000 | 0.072000 |
| s | 0.932000 | 0.827556 |
| \(\pi_-\) | 0.010000 | 0.090000 |
| \(\pi_+\) | 0.860000 | 0.990000 |

Both satisfy the Stage 19 purity bounds \(\pi_-\in[0,0.10]\), \(\pi_+\in[0.85,1]\), and both produce exactly the same three proxy rates. All paired-cell probabilities are strictly positive.

The paired-action divergences from the safe to unsafe world are
\[
d_-=0.08369331,\qquad d_+=0.29232896.
\]
Thus proxy observations contribute zero information for distinguishing this pair, while paired calibration observations contribute positive information. If both paired actions cost 2, the pair-specific lower bound is
\[
E[N_-^{VG}+N_+^{VG}]
\ge3.42080\,\operatorname{kl}(1-\beta,\alpha),
\]
and
\[
E[C_{VG}]
\ge6.84161\,\operatorname{kl}(1-\beta,\alpha).
\]
The leading paired-adjudication cost is therefore linear in \(\log(1/\alpha)\).

## 5. Local efficient-information design

Let \(\lambda=(f,s,\pi_-,\pi_+)\) be the nuisance vector. For action a, let \(I_a(\vartheta)\) be its per-observation Fisher information matrix for \(\vartheta=(q,\lambda)\). For a categorical action with cell probabilities \(p_{a,k}(\vartheta)\),
\[
I_a(\vartheta)
=
\sum_k
\frac{\nabla p_{a,k}(\vartheta)
\nabla p_{a,k}(\vartheta)^\top}
{p_{a,k}(\vartheta)}.
\tag{20.5}
\]
For a Bernoulli action with success probability p,
\[
I_a(\vartheta)=
\frac{\nabla p(\vartheta)\nabla p(\vartheta)^\top}
{p(\vartheta)(1-p(\vartheta))}.
\]

For action proportions \(w\in\Delta_5\), define
\[
I(w)=\sum_{a\in\mathcal A}w_aI_a,
\]
and its efficient information for q after profiling the nuisance parameters:
\[
I_{\rm eff}(w)
=
I_{qq}(w)
-I_{q\lambda}(w)I_{\lambda\lambda}(w)^{-1}I_{\lambda q}(w).
\tag{20.6}
\]
The local information per unit cost is
\[
\boxed{
\rho^*(\vartheta)=
\max_{w\in\Delta_5}
\frac{I_{\rm eff}(w)}
{\sum_aw_ac_a}.
}
\tag{20.7}
\]
For a small margin \(\delta=q_0-q>0\), the local cost benchmark is
\[
\boxed{
C_{\rm local}(\alpha)
\sim
\frac{2}{\rho^*(\vartheta)\delta^2}
\log\frac1\alpha.
}
\tag{20.8}
\]
This is a standard efficient-information/c-optimal-design calculation. It is included to quantify the action mix, not claimed as a new general theorem.

### Why proxy-only information is zero

With only \(T_G,-_G,+_G\), the observation law depends on five latent parameters only through the three rates \((p_T,p_-,p_+)\). The Fisher information matrix has rank at most three, and q is locally confounded with f, s and the anchor prevalences. The efficient information for q is zero. Adding paired \((V,G)\) observations breaks this confounding; with the current purity intervals allowing \(\pi_-=0\) and \(\pi_+=1\), both paired cohorts may be needed for a guarantee uniform over the full parameter set.

## 6. Numerical local-design experiment

At
\[
\vartheta=(q,f,s,\pi_-,\pi_+)=(0.30,0.10,0.90,0.05,0.90)
\]
and synthetic costs
\[
(c_T,c_-^G,c_+^G,c_-^{VG},c_+^{VG})
=(0.3,0.2,0.2,2,2),
\]
the numerical maximizer of (20.7) is:

| Action | Sample proportion \(w_a\) | Share of total cost |
|---|---:|---:|
| Target proxy | 0.60541 | 44.07% |
| Negative proxy | 0.23246 | 11.28% |
| Positive proxy | 0.07791 | 3.78% |
| Negative paired adjudication | 0.05588 | 27.11% |
| Positive paired adjudication | 0.02835 | 13.76% |

The resulting efficient information is 0.760885 per acquired observation, average cost is 0.412148, and
\[
\rho^*=1.846147
\]
units of efficient information per cost unit. For a local margin \(\delta=0.05\), (20.8) gives a cost coefficient 433.335 per unit \(\log(1/\alpha)\).

An independent nonlinear profile-KL optimization at \(\delta=0.05\) gives 0.00092017 per acquired observation, versus the quadratic approximation 0.00095111; the ratio is 0.96747. The local approximation is therefore numerically reasonable at this margin, but it is not exact.

## 7. What this does and does not establish

Established in this stage:
1. In the crossing-identified-set regime, some safe/unsafe parameter pairs are indistinguishable under every proxy-only action.
2. For such a pair, paired adjudication must contribute \(\Theta(\log(1/\alpha))\) information; an \(o(\log(1/\alpha))\) calibration pilot cannot suffice.
3. A five-action local efficient-information design can quantify the cost-optimal mixture of target proxy, anchor proxy and paired anchor adjudication.

Not established:
- a numerical solution of the global five-action information game \(\Gamma(\vartheta)\); its general finite-arm composite-null sequential theory is already available and should be applied rather than reproved;
- a finite-sample confidence sequence for the nonlinear latent parameter set;
- a model-specific verification that the Degenne–Serré finite-arm theorem and its weighted-cost extension apply at every parameter point, including endpoint-purity boundaries;
- uniform attainability at purity-boundary points where some paired-cell probabilities vanish;
- superiority over the multi-population latent-class and sequential controlled-sensing literature.

### Global five-action information game and prior-art implication

Let \(\mathcal A=\{T_G,-_G,+_G,-_{VG},+_{VG}\}\), and let \(P_\vartheta^a\) be the finite-alphabet observation law under action a. For a safe parameter \(\vartheta\), define
\[
\Gamma(\vartheta)=
\sup_{w\in\Delta_5}
\inf_{\vartheta':q'\ge q_0}
\sum_{a\in\mathcal A}
\frac{w_a}{c_a}
D_{\rm KL}(P_\vartheta^a\Vert P_{\vartheta'}^a).
\tag{20.9}
\]
This is the cost-normalized finite-arm composite-null information game. The stopped-KL lower bound is
\[
E_\vartheta[C_\tau]\ge
\frac{\operatorname{kl}(1-\beta,\alpha)}{\Gamma(\vartheta)}
\]
whenever \(\Gamma(\vartheta)>0\).

The two pairs in Theorem 20.2 imply:
- if \(w_{+_{VG}}=0\), Pair A is an unsafe alternative with zero information under every action assigned positive weight, so \(\Gamma(\vartheta_{S,A})=0\);
- if \(w_{-_{VG}}=0\), Pair B similarly gives \(\Gamma(\vartheta_{S,B})=0\).

Thus a design that is uniformly informative over the full endpoint-purity parameter space must assign positive weight to both paired actions. When both paired actions are present, their joint observation-law map identifies \((f,s,\pi_-,\pi_+)\) over the stated purity rectangle, and the target proxy identifies q. On a compact parameter subset with probabilities bounded away from degenerate cells and a strict safe margin, this yields positive \(\Gamma\). Boundary cases require separate support/regularity treatment.

**Prior-art consequence:** with five finite actions and finite observation alphabets, this is a finite-arm composite-null sequential-testing problem. Degenne & Serré (2026), Theorem 6.9, directly supplies the unweighted finite-arm composite-null expected-sample-size framework. A cost-weighted design replaces pull fractions by expenditure fractions \(w_a=c_an_a/\sum_b c_bn_b\); this is a routine weighted extension, with non-uniform-cost precedent in Nitinawarat–Veeravalli (2015), Theorem 5.1. Therefore a global lower bound and matching first-order sequential upper bound are not open as a general theoretical principle. The remaining work is to verify the exact regularity conditions, compute \(\Gamma(\vartheta)\) for the five-action model, and establish whether the endpoint-purity geometry yields a useful explicit design.

### Novelty assessment

The generic five-action Fisher design is standard. The potential contribution is the **identification-regime-dependent calibration requirement**: proxy-only evidence is sufficient when the Stage 19 identified set lies entirely on one side of the threshold, impossible when it crosses, and costly paired adjudication becomes necessary to leave the crossing regime. The O(log(1/alpha)) lower bound formalizes why this is not merely a pilot-estimation problem.

Stage 22 now supplies a numerical five-action saddle candidate and the exact paired-action KL chain-rule decomposition. It also shows why the proxy-only minimax shortcut cannot be reused: the shared-channel five-action alternative family is nonconvex in joint action-law space. The candidate equalizes all five cost-normalized KL divergences, but differential evolution and multistart SLSQP do not certify the global inner minimum. See [Stage 22 theory](2026-12-06_stage22_five_action_global_game.md), [solver](../../scripts/stage22_five_action_game.py), and [results](../../results/stage22_five_action_game/summary.json).

The next proof gate is now a global lower bound or analytic saddle proof for this nonconvex five-action game, followed by sensitivity analysis over purity bounds and costs. Do not develop a new generic sequential-optimality theorem. The endpoint-purity necessity result must still be distinguished from SCALE and latent-class validation design.

**Decision:** continue only as a model-specific candidate pending global certification and an operational BOF sampling protocol. No SCI Q2 readiness claim. No BOF empirical validation.

## References

1. Ham, D. W., Zhao, X., Jasin, S., & Yang, F. (2026). Human–AI-Powered Hypothesis Testing: Cost-Aware Selective AI Scoring and Sequential Human Escalation. arXiv:2609.28859v1. https://arxiv.org/abs/2609.28859
2. Deshmukh, A., Bhashyam, S., & Veeravalli, V. V. (2021). Sequential controlled sensing for composite multihypothesis testing. *Sequential Analysis*, 40, 259–289. https://doi.org/10.1080/07474946.2021.1912525
3. Nitinawarat, S., & Veeravalli, V. V. (2015). Controlled sensing for sequential multihypothesis testing with controlled Markovian observations and non-uniform control cost. *Sequential Analysis*, 34(1), 1–24. https://doi.org/10.1080/07474946.2014.961864
4. Degenne, R., & Serré, G. (2026). The optimal rates of sequential testing and bandit identification. arXiv:2612.05673v1. https://arxiv.org/abs/2612.05673
