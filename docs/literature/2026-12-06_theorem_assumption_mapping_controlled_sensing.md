# Literature audit: theorem-by-theorem mapping of the joint calibration design

**Date:** 2026-12-06  
**Scope:** Xing (2026); Deshmukh, Bhashyam & Veeravalli (2021); Nitinawarat & Veeravalli (2015); plus the highly relevant Degenne & Serré (2026) preprint discovered during the audit.  
**Status:** critical novelty audit. This document does not claim a new theorem or SCI readiness.

## Executive decision

The current Stage 14 package is mathematically coherent under its stated regularity assumptions, but its central theoretical claims are not presently a defensible standalone novelty contribution.

The three requested papers already cover, in different combinations:

- information-per-cost allocation over sampling/control actions;
- composite-hypothesis testing;
- adaptive/state-dependent sensing;
- non-uniform control costs;
- non-asymptotic error/risk control and first-order asymptotic attainability.

A further preprint by Degenne & Serré, submitted on 2026-12-03, directly treats composite-null sequential testing and finite-arm adaptive sampling on general measurable observation spaces. It substantially narrows the remaining gap.

The exact continuous-action model is not literally identical to any one of the three requested papers: it has a compact, uncountable policy action space, continuous covariates, a nested “observe X, then optionally verify G” acquisition rule, and two separate calibration populations. However, the compact-action value is a uniform limit of finite-action values. Strong duality follows from standard minimax theory, the bang-bang rule from pointwise linear optimization, and the high-power first-order result overlaps with existing controlled-sensing/e-process theory.

**Decision: stop treating Stage 14's generic strong-duality and asymptotic-optimality theorems as the main originality claim. Preserve them as a rigorous framework or appendix. Do not submit the current theory as a novel Q2 contribution. Reframe the paper around an industrially real, statistically nontrivial calibration/identification problem, conditional on verifying the data and label mechanism.**

---

## 1. Canonical representation of the current model

Let the acquisition action space be
\[
\mathcal A=\mathcal R\sqcup\{-,+\},\qquad
\mathcal R=\{r\in L^\infty(P_X):0\le r\le1\}.
\]
A target action \(r\) means: observe a cheap covariate \(X\), then observe the imperfect reference \(G\) with known probability \(r(X)\). The two other actions collect reference outcomes in independently known negative and positive populations.

For a true parameter \(\theta\) and an unsafe false parameter \(\theta'\in\mathcal H\), write
\[
I(a,\theta')=D_{\mathrm{KL}}(P_\theta^a\Vert P_{\theta'}^a),
\qquad c(a)>0.
\]
The Stage 14 design coefficient is
\[
J(\theta)=
\inf_{\Lambda\in\mathcal M_+(\mathcal A)}
\left\{\int c(a)\Lambda(da):
\int I(a,\theta')\Lambda(da)\ge1\quad\forall\theta'\in\mathcal H\right\}.
\]
Equivalently,
\[
J(\theta)^{-1}=
\max_{\pi\in\mathcal P(\mathcal A)}
\inf_{\theta'\in\mathcal H}
\int\frac{I(a,\theta')}{c(a)}\pi(da).
\tag{1}
\]
Equation (1) is a max–min information-per-cost design. The central object is therefore a controlled-sensing design problem with a composite unsafe set, not a new kind of information bound.

### Finite-stratum latent-risk reparameterization

For \(K\) strata with known probabilities \(p_j\), let
\[
h_j=P(G=1\mid X=j)=f+(s-f)\eta_j,\qquad s>f.
\]
Then
\[
q=P(V=1)=\sum_{j=1}^Kp_j\eta_j
=\frac{\sum_jp_jh_j-f}{s-f}.
\]
For a threshold \(q_{\max}\), the safe condition is equivalent to
\[
\sum_jp_jh_j-(1-q_{\max})f-q_{\max}s\le0.
\tag{2}
\]
Thus, when \(P_X\) is known and the common sensitivity/specificity model is valid, the safe/unsafe boundary is an affine half-space in \((h_1,\ldots,h_K,f,s)\). The apparent nonlinearity in the latent prevalence is removed by reparameterization.

This observation is important for the Deshmukh mapping below. If \(P_X\) is unknown, or if sensitivity/specificity vary with X, equation (2) no longer gives the same simple affine geometry.

---

## 2. Xing (2026): finite-subset sampling under simple hypotheses

**Reference:** Y. Xing, “To minimize the expected total sampling cost in sequential testing about a random vector,” *Journal of Multivariate Analysis*, 215 (2026), 105640. DOI: [10.1016/j.jmva.2026.105640](https://doi.org/10.1016/j.jmva.2026.105640). [Publisher record](https://www.sciencedirect.com/science/article/pii/S0047259X26000461).

### Problem and assumptions

- The data are i.i.d. random vectors \(X(1),X(2),\ldots\in\mathbb R^d\).
- There are finitely many \(M\) **simple** hypotheses \(f=f_i\), with distinct known densities.
- At time n, the sampling rule chooses a subset \(S(n)\subseteq[d]\), based on information available before observing the current vector, and observes that subvector.
- Every subset has a positive cost \(C(B)\).
- The test controls all ordered pairwise misclassification probabilities \(P_i(D=j)\le\alpha_{i,j}\).
- The asymptotic assumption stated in the article preview is positivity and finiteness of the full-vector KL information between each pair of simple hypotheses.

### Theorem 1 — universal lower bound

For each true hypothesis i, Xing proves a lower bound of the form
\[
L_i(\alpha)\ge
\inf_{q\in\mathcal Q}\max_{j\ne i}
\left\{
\varphi_{j,i}(\alpha)
\frac{\sum_Bq(B)C(B)}
{\sum_Bq(B)I_{i,j}(B)}
\right\},
\]
where q is a probability distribution on the finite powerset of coordinates and \(\varphi_{j,i}(\alpha)\) has leading order \(|\log\alpha_{j,i}|\) as the error levels vanish.

**Mapping to Stage 14:** after fixing a finite set of actions and a finite set of false states, the same cost-share normalization produces the same information-per-cost structure. In a two-hypothesis/single-error specialization, the leading coefficient is the familiar reciprocal of the best worst-case information rate per unit cost.

**What is not covered exactly:** Xing's hypotheses are simple and finite. The selected subset is chosen before the current vector is observed. The current target policy may inspect X first and then decide whether to acquire G, and the false set is continuous and composite. Separate positive/negative anchor populations are not literally coordinates of the original target vector.

**Finite-action product-vector embedding.** More strongly, any finite family of independent experiment controls \(P_i^u\), with additive costs \(c_u\), can be embedded algebraically into Xing's subset-sampling model. Form a product vector \(Z=(Y^1,\ldots,Y^K)\), with independent coordinate \(Y^u\sim P_i^u\) under simple hypothesis i, and assign subset cost \(C(B)=\sum_{u\in B}c_u\). Then
\[
D(P_i^B\Vert P_j^B)=\sum_{u\in B}D(P_i^u\Vert P_j^u).
\]
For a subset distribution q, expected cost and information depend only on coordinate inclusion probabilities \(\pi_u=q\{B:u\in B\}\). After rescaling the \(\pi_u\)'s to lie in [0,1], the same information-cost ratio is obtained. Therefore the finite-action coefficient for independent target-policy/anchor experiments is not new even if the operational sampling architecture differs. This embedding still requires **finite simple hypotheses**, independent experiment coordinates and additive costs; it does not turn a continuous composite null into Xing's original theorem.

### Proposed procedure

Xing's procedure tracks the optimal subset-sampling distribution associated with the current maximum-likelihood hypothesis, while forcing sufficiently frequent full-coordinate exploration. It stops using pairwise likelihood-ratio thresholds and is shown to attain the lower bound asymptotically.

**Mapping:** the Stage 14 plug-in design followed by confirmatory likelihood evidence has the same explore/estimate/allocate/stop architecture. It should not be described as the first adaptive procedure to attain an information-cost lower bound.

**Access limitation:** the publisher full text is subscription-restricted. This audit relies on the indexed article preview, including the problem statement, Theorem 1, the lower-bound proof, and the proposed-procedure description. No unverified theorem numbering is assigned to the upper-bound result.

---

## 3. Deshmukh, Bhashyam & Veeravalli (2021): composite controlled sensing

**Reference:** A. Deshmukh, S. Bhashyam & V. V. Veeravalli, “Sequential controlled sensing for composite multihypothesis testing,” *Sequential Analysis*, 40(2) (2021), 259–289. DOI: [10.1080/07474946.2021.1912525](https://doi.org/10.1080/07474946.2021.1912525). [Full preprint](https://arxiv.org/abs/1910.12697).

### Model assumptions

- The control set \(\mathcal U\) is finite.
- The observation collected under control u belongs to a single-parameter exponential family, with its natural parameter equal to the u-th coordinate of a finite-dimensional vector \(\boldsymbol\theta\).
- The observation distribution under a control depends on that control's coordinate parameter.
- There are finitely many composite hypotheses \(\Theta_1,\ldots,\Theta_M\).
- Each \(\Theta_m\) is a disjoint finite union of convex sets open in their affine hulls.
- The component sets are mutually disjoint, and each point has positive distance from every component belonging to another hypothesis or another component.
- A control is chosen causally from the past; observations under the selected control are conditionally independent of the past in the model used by the paper.

### Lemma 1 — non-asymptotic information lower bound

For any \(\bar\alpha\)-correct policy,
\[
\mathbb E_{\boldsymbol\theta}[\tau]
\ge
\frac{d(\alpha\Vert1-\alpha)}{D^*(\boldsymbol\theta)},
\]
where
\[
D^*(\boldsymbol\theta)=
\sup_{q\in\mathcal P(\mathcal U)}
\inf_{\boldsymbol\theta'\in
\cup_{m\ne g(\boldsymbol\theta)}\Theta_m}
\sum_{u\in\mathcal U}q_u
D_u(\boldsymbol\theta\Vert\boldsymbol\theta').
\]
This is already a composite-hypothesis max–min information allocation result.

**Mapping:** the Stage 14 false set \(\mathcal H\) is exactly the role played by the union of competing composite hypothesis sets. The worst-case KL information over false states is not a new ingredient.

### Proposition 1 — existence of the optimal control distribution

The supremum over q is attained. Under the paper's uniqueness condition, the optimizer \(q^*(\boldsymbol\theta)\) is continuous in \(\boldsymbol\theta\).

**Mapping:** this already supplies optimizer existence and plug-in continuity for a finite control set. Our compact-action minimax theorem extends the action space, but its proof uses standard compactness and Sion minimax. It is not a new general existence principle.

### Theorems 1–3 — correctness and asymptotic attainability

- Theorem 1: the proposed policy is \(\bar\alpha\)-correct for any prescribed \(\alpha\in(0,1)\).
- Theorem 2: an almost-sure upper bound on \(\tau/|\log\alpha|\) with coefficient \(1/D^*(\boldsymbol\theta)\).
- Theorem 3: the corresponding expected stopping-time upper bound, which matches Lemma 1 to first order.

The policy uses generalized likelihood ratios between composite hypothesis sets, a plug-in optimal control allocation, and forced exploration.

**Mapping:** Stage 14's high-power first-order attainability is not a first composite-controlled-sensing asymptotic optimality theorem. Its pilot/e-process construction is a different proof strategy, not automatically a new optimality result.

### Exact Stage 16 submodel embedding

In the one-stratum Stage 16 model, let the observable parameter vector be \(\vartheta=(h,f,s)\), with controls \(u\in\{T,-,+\}\) observing Bernoulli parameters h, f and s, respectively. Each control is a one-parameter Bernoulli exponential family. For \(s>f\),
\[
q=\frac{h-f}{s-f}\le q_0
\iff h-(1-q_0)f-q_0s\le0.
\]
The safe and unsafe parameter regions are therefore separated convex half-spaces (intersected with the physical interior constraints). With finite controls and unit observation costs, this is a direct special case of Deshmukh et al.'s composite controlled-sensing model. Their results already cover the corresponding lower bound, optimal control proportions, correctness and first-order asymptotic attainability. The Stage 16 Schur-complement calculation is a local explicit evaluation of that model, not a new composite-testing principle. Their paper does not itself establish the arbitrary non-uniform-cost theorem.

### Exact partial embedding of the stratified latent-risk model

For known stratum probabilities \(p_j\), equation (2) shows that the safe and unsafe parameter regions in \((h_1,\ldots,h_K,f,s)\) are affine half-spaces, intersected with the physical constraints \(0<f<h_j<s<1\). The observations from separately sampled stratum-j reference measurements and positive/negative anchors are Bernoulli, hence single-parameter exponential-family observations.

Therefore, **if** the acquisition design is changed to allow independent direct sampling of each stratum and each anchor population, the finite-stratum latent-risk problem falls very close to the Deshmukh model.

However, that is not the exact Stage 14 acquisition architecture:

1. Stage 14 observes X for every target unit and then conditionally acquires G.
2. The target-stratum audit counts obey the shared screening constraint \(\nu_j\le xp_j\).
3. The action r produces a joint observation involving the covariate and potentially several stratum-specific conditional laws; it is not simply one independent coordinate observation under each control.
4. If \(P_X\) is unknown, the risk functional and parameter geometry require additional treatment.

**Novelty consequence:** Deshmukh does not literally prove the Stage 14 continuous nested-action theorem, but it already covers composite hypotheses, optimal control proportions, GLRT certification, and first-order attainability in a close finite-control parametric submodel. The remaining difference is the coupled nested acquisition architecture, not the generic composite-testing theory.

---

## 4. Nitinawarat & Veeravalli (2015): controlled Markov observations and arbitrary control costs

**Reference:** S. Nitinawarat & V. V. Veeravalli, “Controlled sensing for sequential multihypothesis testing with controlled Markovian observations and non-uniform control cost,” *Sequential Analysis*, 34(1) (2015), 1–24. DOI: [10.1080/07474946.2014.961864](https://doi.org/10.1080/07474946.2014.961864). [Full preprint](https://arxiv.org/abs/1310.1844).

### Model assumptions

- The observation alphabet \(\mathcal Y\) and control alphabet \(\mathcal U\) are finite.
- There are finitely many simple hypotheses i, each specifying controlled transition probabilities \(p_i^u(y\mid\tilde y)\).
- The paper assumes strict positivity \(p_i^u(y\mid\tilde y)>0\) for every i,u,y,\(\tilde y\).
- Controls may be randomized causal functions of the complete past.
- The observations are Markovian conditional on the current control and previous observation.
- In Section 5, the accumulated cost is \(\sum_{k\le N}c(U_k)\), for an arbitrary positive control-cost function \(c:\mathcal U\to\mathbb R^+\).

### Theorem 4.1 — equal-cost controlled Markov sensing

The optimal information rate is
\[
\max_{q(u\mid y)}
\min_{j\ne i}
\sum_{y,u}\mu_i^q(y)q(u\mid y)
D\!\left(p_i^u(\cdot\mid y)\Vert p_j^u(\cdot\mid y)\right),
\]
where \(\mu_i^q\) is the stationary distribution induced by the stationary randomized control rule. The proposed self-tuning policy attains the associated first-order lower bound.

**Mapping:** state-dependent control is already explicit in q(u|y). The target audit probability \(r(x)\) is precisely a state-dependent acquisition rule in the finite-covariate version.

### Theorem 4.2 — distinct non-asymptotic risk constraints

The paper modifies the stopping thresholds to satisfy separately specified decision-risk bounds \(R_i\le\bar R_i\), non-asymptotically. It retains asymptotic optimality when all risk levels vanish at comparable rates.

**Mapping:** distinct type-I and type-II error constraints are not new in controlled sensing. The exact one-sided safety objective can be represented as one of the decision risks in a binary formulation, with the reverse risk separately specified if desired.

### Theorem 5.1 — arbitrary non-uniform control costs

The cost-aware optimal control rule maximizes
\[
\frac{
\min_{j\ne i}
\sum_{y,u}\mu_i^q(y)q(u\mid y)
D(p_i^u(\cdot\mid y)\Vert p_j^u(\cdot\mid y))
}{
\sum_{y,u}\mu_i^q(y)q(u\mid y)c(u)
}.
\]
The paper proves the corresponding asymptotic lower bound and that its proposed policy attains it.

**Mapping:** this is already the cost-inferential reward structure that underlies Stage 14's normalized information rate. It directly rules out novelty claims based on unequal calibration costs, state-dependent action allocation, or generic cost-aware sequential sensing.

### Relationship to the nested target action

For a finite set of X strata, a target action can be viewed as a controlled experiment whose control specifies which stratum-specific reference channels are enabled. Alternatively, the target-only mechanism can be represented as a two-stage controlled Markov experiment: X is observed, and the next control decides whether the reference outcome associated with the previous X is acquired. A dummy full-support outcome can be used when no reference measurement is purchased.

This captures the key state-dependent availability mechanism in the controlled-Markov architecture. The exact Stage 14 model still differs in that X and the policy space are continuous, the unsafe set is composite, and positive/negative anchor samples are separate acquisition populations. The published Nitinawarat theorem itself has finite alphabets, finitely many simple hypotheses, and the strict positivity assumption; it is not a theorem for the full Stage 14 model.

**Novelty consequence:** state-dependent control, Markovian acquisition, arbitrary action costs, and asymptotic cost optimality are all established. The remaining gap is the simultaneous continuous-action/continuous-composite/latent-calibration structure.

---

## 5. Closest nested-action prior: Ham et al. (2026), SCALE

**Reference:** D. W. Ham, X. Zhao, S. Jasin & F. Yang, “Human–AI-Powered Hypothesis Testing: Cost-Aware Selective AI Scoring and Sequential Human Escalation,” arXiv:2609.28859v1, submitted 2026-09-24. [Full manuscript](https://arxiv.org/html/2609.28859v1). This is a preprint, not yet peer-reviewed.

This is the closest direct prior to the **nested conditional verification and pilot-calibrated cost design** in Stage 14.

### Model assumptions

- Each item has an unobserved binary ground-truth label \(X_i\sim\mathrm{Bernoulli}(p_h)\) under one of two **simple** hypotheses \(H_0:p=p_0\) and \(H_1:p=p_1\).
- The acquired item pool size N is selected and paid for in advance.
- An AI query returns a report from a finite alphabet \(\mathcal R\), with known strictly positive conditional pmfs \(f_x(r)=P(R=r\mid X=x)\).
- A human query reveals the exact ground-truth label.
- The policy may query AI only, query a human directly, query AI and then selectively escalate to a human conditional on the observed report, or stop.
- Data acquisition, AI scoring and human review have separate costs.
- The policy must satisfy both type-I and type-II error constraints.

### Theorem 4.6 — adaptive transcript-KL decomposition

The KL divergence between transcript laws decomposes into:
1. information from direct AI-only observations;
2. information from direct human labels;
3. the additional **report-conditional residual KL** from a human label obtained after the AI report.

This is the same basic accounting principle used in Stage 14: a second measurement of an item contributes only the information remaining after the first measurement is known.

### Lemma 4.7 and Proposition 4.8 — report-dependent follow-up frontier

For each testing direction h, the follow-up frontier \(\Psi_h(s)\) is nondecreasing, concave and continuous. It is the solution of a linear program allocating a limited expected human-escalation fraction across AI reports according to their residual information. The dual has a positive-part form, and the optimal report-dependent escalation rule is bang-bang except at ties.

This is structurally very close to Stage 14's positive-part dual and bang-bang rule \(r^*(x)=1\{K_{\mu^*}(x)>c_G(x)\}\). The fact that the first-stage signal is called an AI report in SCALE and a covariate/reference predictor in Stage 14 does not make the selective follow-up principle new.

### Theorem 4.11 — selective-scoring cost lower bound

SCALE derives a cost lower bound for every feasible policy, combining item-acquisition cost, direct AI information, direct human information and report-dependent escalation information.

**Mapping:** this directly overlaps with Stage 14's generic lower-bound decomposition and cost-aware selective verification. The specific KL kernels and latent-risk functional differ, but the general cost/information accounting principle is established.

### Theorems 5.2 and 5.3 — finite-sample feasibility and first-order optimality

Theorem 5.2 proves finite-sample type-I/type-II feasibility of SCALE using sequential likelihood boundaries and a full-human fallback on the pre-acquired pool. Theorem 5.3 proves first-order cost optimality in a balanced small-error regime.

**Important distinction:** SCALE chooses the pool size in advance and then adapts sensing/stopping within that pool. Stage 14 allows the number of target units itself to be a stopping-time decision. However, sequential stopping and adaptive sensing are independently established by the controlled-sensing literature; the fixed-pool distinction does not rescue a generic asymptotic-optimality novelty claim.

### Theorem 6.3 and Corollary 6.5 — unknown measurement channel and pilot cost

SCALE estimates the AI-output channel from paired AI–human pilot observations, uses a guarded plug-in policy, and proves first-order optimality. Corollary 6.5 explicitly charges the one-time paired-pilot acquisition, AI and human costs and still obtains a first-order optimal total cost.

**Mapping:** this is especially damaging to any claim that “unknown reference accuracy + pilot calibration + first-order cost optimality” is new. Stage 14's positive/negative anchor samples play the role of calibration observations for the imperfect reference channel. The difference is that SCALE's human label is exact and its hypotheses are simple; Stage 14's reference G remains imperfect and the false-safe set is composite.

### Residual differences

SCALE does not directly cover:
- a continuous covariate X and an unrestricted function \(\eta(x)\);
- a composite safety threshold \(q\le q_0\) versus \(q>q_0\);
- an imperfect reference label even after the costly follow-up;
- bounded-purity rather than known-status calibration cohorts;
- heat-level dependence or process drift.

These are the only plausible remaining directions. They need to be formulated as real statistical structure, not as relabelling AI as a reference sensor.

**Novelty consequence:** Stage 14's nested follow-up, positive-part allocation, transcript-KL accounting, finite-sample validity, first-order optimality and pilot-cost inclusion are all present in SCALE or the preceding controlled-sensing literature. Do not claim them as new principles.

---

## 6. Critical additional comparison: Degenne & Serré (2026 preprint)

**Reference:** R. Degenne & G. Serré, “The optimal rates of sequential testing and bandit identification,” arXiv:2612.05673v1, submitted 2026-12-03. [HTML manuscript](https://arxiv.org/html/2612.05673v1). This is a new preprint, not yet peer-reviewed.

This paper is especially relevant because it treats composite nulls and adaptive selection among observation sources.

### Model

There are finitely many arms \(a\in[K]\). An instance is a vector of arm-specific observation laws \(\mu=(\mu_a)_a\). At each time the algorithm chooses an arm based on the past and observes a fresh sample from that arm. The alternative set \(\Lambda\) may be composite, and the observation spaces need not be finite.

### Theorem 6.3 — Wald inequality with a design

For any adaptive algorithm, finite-mean stopping time and e-variable at the stopping time, the expected log evidence is bounded by a design-dependent rate:
\[
\mathbb E_\mu[\log Y]
\le \bar D(\mathbb E_\mu[N(\tau)])
\le D^*\mathbb E_\mu[\tau].
\]
Thus adaptive sampling cannot exceed the best rate available from fixed-block designs.

### Theorem 6.9 — optimal expected sample size for a composite-null test

For a fixed instance \(\mu\), a nonempty composite null set \(\Lambda\), and \(0<D^*<\infty\), the smallest expected number of observations of a level-\(\delta\) test satisfies
\[
\inf_{\text{level-}\delta\text{ tests}}
\mathbb E_\mu[\tau]
=(1+o(1))\frac{\log(1/\delta)}{D^*}.
\]

### Theorem 6.10 and Corollary 6.13 — adjacent identification results, not the one-sided test theorem

Theorem 6.10 constructs a multi-answer identification algorithm attaining \(D^*\) wherever a countable sequence of e-variable experts determines the rate. Corollary 6.13 gives such an algorithm at all dominated instances on countably generated observation spaces. These results reinforce the broader attainment theory, but they are not the direct theorem for our one-sided safety test. The directly relevant one-sided composite-null testing result is Theorem 6.9.

### Why this matters for Stage 14

For any **finite** action subset \(\mathcal A_m=\{a_1,\ldots,a_K\}\subset\mathcal A\), define an arm whose observation law under \(\theta\) is \(P_\theta^{a_j}\). The two anchor actions are simply additional arms. The unsafe set \(\mathcal H\) induces a composite null set of arm-law vectors.

Thus, subject to the paper's conditions on the rate and the observation-law class, the finite-action version of Stage 14 is already a composite-null, multi-source sequential testing problem of the type treated by Degenne & Serré. Theorem 6.9 is for finitely many arms and unweighted pull count; the extension to unequal costs is a weighted-design modification, for which Nitinawarat's Theorem 5.1 supplies close precedent.

For the smooth, dominated Stage 14 model, the bipolar rate \(D^*\) should be compared with the KL max–min coefficient rather than silently identified with it. Degenne & Serré show that these constants can differ in general. In finite alphabets, and under suitable lower-semicontinuity/compactness conditions, they coincide. The current compact smooth model is a plausible equality case, but this should be checked for the exact induced experiment family before using the KL coefficient as the sequentially attainable rate.

---

## 7. Closest partial-identification sequential prior: Skiredj et al. (2026)

**Reference:** A. Skiredj, A. Skiredj & A. El Fallah Seghrouchni, “Sequential Certification of Partially Identified Product Targets: Information Limits and Adaptive Sampling,” arXiv:2611.07567v1, submitted 2026-11-05. [Full manuscript](https://arxiv.org/html/2611.07567v1). This is a preprint.

### Model assumptions

- There are finitely many independent Bernoulli ticket streams \(\theta_j\in(0,1)\).
- Querying ticket j costs \(c_j>0\); queries can be adaptive.
- A scalar target is only partially identified because an unobserved terminal gate cannot be queried.
- The observable parameter \(\theta\) determines an identified interval and a set \(A_\theta\) of acceptable numerical answers.
- A procedure must be globally honest over all observable parameters and all compatible hidden-gate values; if no acceptable answer exists, honest finite termination is impossible.
- Efficiency is studied at fixed strictly feasible interior points as \(\delta\downarrow0\), with positive known costs.

### Proposition 2.1 — exact observable fiber

The paper derives the exact interval of target values compatible with the observable Bernoulli ticket means and an unobserved gate. It then derives the set of answers accurate for every point in that interval. This is the same logical separation required by the bounded-purity model: first compute the population identified set; only then address sampling uncertainty.

### Theorem 3.1 — complete characteristic-cost result

For its product/gate model, the optimal high-confidence expected cost satisfies
\[
\lim_{\delta\downarrow0}
\frac{B^*(\theta;\varepsilon,\delta)}{\log(1/\delta)}
=\frac1{D^*(\theta)},
\]
where \(D^*\) is an answer-and-allocation information game over acceptable answers, cost fractions, and observable alternatives that make the selected answer invalid. The theorem includes an independent-pilot attaining construction that is globally honest.

The theorem is proved for the paper's particular product/gate geometry; it is not automatically a theorem for every partially identified functional. Nevertheless, the finite-ticket information game, answer-dependent bad sets, change-of-measure lower bound, and pilot/confirmation architecture are directly relevant to the Stage 20 bounded-purity candidate.

### Theorem 10.4 — precision-aware pilot and joint limits

The paper also gives a charged, precision-aware pilot and checkpoint certification procedure for joint confidence/precision regimes near product cancellation. It explicitly controls expected cost, including unsuccessful pilots. This further rules out generic claims that a pilot-cost-aware sequential design for a partially identified target is new.

### Mapping to the bounded-purity candidate

The Stage 20 observable vector is
\[
\vartheta=(p_T,p_-,p_+),
\]
with three independent Bernoulli streams and costs \((c_T,c_-,c_+)\). The sharp identified set is \(Q(\vartheta)=[q_L(\vartheta),q_U(\vartheta)]\), where the endpoints are the two LP value functions in Stage 20.

Define acceptable answers
\[
A_\vartheta=
\begin{cases}
\{\mathrm{SAFE}\},&q_U(\vartheta)<q_0,\\
\{\mathrm{UNSAFE}\},&q_L(\vartheta)>q_0,\\
\varnothing,&q_L(\vartheta)\le q_0\le q_U(\vartheta).
\end{cases}
\]
This turns the bounded-purity problem into a three-ticket, partially identified, answer-dependent sequential certification problem. The exact geometry differs from the product target in Skiredj et al., but the high-confidence information-game framework is close enough that a new general theorem of the same form would be difficult to defend. A direct application requires checking continuity of the LP value functions, strict feasibility, and the geometry of the answer-specific bad sets, especially at active-set switches.

**Novelty consequence:** sequential certification of a partially identified scalar target with independent priced Bernoulli streams, a characteristic information game, and a charged pilot is already an explicit 2026 preprint contribution. The Stage 20 model may provide a new application-specific identified set and a computable three-ticket information game, but not a new general sequential-certification principle.

---

## 8. Continuous actions are a limit of finite-action designs

The remaining formal difference from the finite-arm literature is that \(\mathcal R\) is uncountable. This alone is unlikely to be a strong novelty claim.

Let
\[
g(a,\theta')=\frac{I(a,\theta')}{c(a)}
\]
be jointly continuous on compact \(\mathcal A\times\mathcal H\), and define
\[
\rho=\max_{\pi\in\mathcal P(\mathcal A)}
\min_{\theta'\in\mathcal H}\int g(a,\theta')\,\pi(da).
\]
Let \(\mathcal A_\varepsilon\) be a finite \(\varepsilon\)-net of \(\mathcal A\), and let \(\rho_\varepsilon\) be the same max–min value with \(\pi\) restricted to probability measures on \(\mathcal A_\varepsilon\).

### Proposition — finite-net convergence

If \(\omega_g(\varepsilon)\) is a uniform modulus of continuity of g in its action argument, then
\[
0\le \rho-\rho_\varepsilon\le\omega_g(\varepsilon),
\qquad
\rho_\varepsilon\longrightarrow\rho.
\]
Consequently,
\[
J_\varepsilon=\frac1{\rho_\varepsilon}
\longrightarrow
\frac1\rho=J
\]
whenever \(\rho>0\).

**Proof.** Since \(\mathcal A_\varepsilon\subset\mathcal A\), \(\rho_\varepsilon\le\rho\). For any probability measure \(\pi\) on \(\mathcal A\), select a measurable nearest-net map \(T_\varepsilon:\mathcal A\to\mathcal A_\varepsilon\). Its push-forward \(\pi_\varepsilon\) satisfies, uniformly over \(\theta'\),
\[
\left|
\int g(T_\varepsilon(a),\theta')\,\pi(da)
-\int g(a,\theta')\,\pi(da)
\right|
\le\omega_g(\varepsilon).
\]
Taking the infimum over \(\theta'\), then the supremum over \(\pi\), yields
\(\rho_\varepsilon\ge\rho-\omega_g(\varepsilon)\). □

This proposition shows that the continuous-action **design coefficient** is the uniform limit of finite-action controlled-sensing coefficients. It does not, by itself, prove a uniform finite-sample sequential-testing theorem for a growing action net; a diagonal construction or explicit complexity control would be required. But it does show that the static continuous-action extension is a standard compact approximation, not a fundamentally different information-theoretic problem.

---

## 9. Theorem-by-theorem novelty audit of Stage 14

| Stage 14 result | Existing overlap | Novelty verdict |
|---|---|---|
| S14-T1 strong duality and primal/dual attainment | Sion minimax; Deshmukh Proposition 1 for finite controls; finite-net approximation; Degenne–Serré block-design rate | Standard extension to compact actions; not a standalone new theorem |
| Positive-part dual \(\int[K_\mu-c_G]_+dP_X\) | Eliminating a box-constrained linear variable in the Lagrangian | Useful model-specific formula, but routine convex analysis |
| S14-T2 bang-bang verification | Linear optimization over \(0\le r(x)\le1\); state-dependent control already in Nitinawarat | Not a general theoretical novelty |
| S14-T3 stopped-KL lower bound | Xing Theorem 1; Deshmukh Lemma 1; Nitinawarat Theorems 4.1/5.1; Degenne–Serré Theorem 6.3 | Established change-of-measure/transportation structure |
| S14-T4 first-order high-power attainability | Deshmukh Theorems 1–3; Nitinawarat Theorems 4.2/5.1; Degenne–Serré Theorems 6.9/6.10/6.13 | New construction details, but not a new asymptotic-optimality principle |
| S14-T5 continuous synthetic threshold | Illustration of the positive-part dual and bang-bang rule | Numerical example only; not novelty evidence |

### What is genuinely different in the current model?

The most defensible model-specific difference is the **combination** of:

1. an observation X that must arrive before the costly reference G can be purchased;
2. a continuous covariate-dependent verification rule \(r(X)\);
3. a latent prevalence/safety functional tied to an imperfect reference channel;
4. positive and negative known-status calibration populations with separate costs;
5. a one-sided safety-certificate objective.

The existing papers do not present this exact industrial acquisition architecture as a named model. But all its abstract ingredients can be represented as controlled experiments or finite-arm approximations. This difference is not yet a sufficiently strong theoretical contribution for a Q2 claim.

---

## 10. Research decision: stop stacking generic theorems and change the question

### Claims to retire

Do not claim:
- the first composite-hypothesis KL lower bound;
- the first optimal information-per-cost allocation;
- the first state-dependent or non-uniform-cost sequential sensing policy;
- the first high-power asymptotically optimal composite sequential test;
- a novel general strong-duality theorem.

Retain Stage 14 as:
- a model-specific mathematical formulation;
- a transparent primal/dual representation;
- a useful threshold characterization;
- a reproducible synthetic design benchmark;
- a technical appendix if the eventual industrial paper needs it.

### The practical obstacle is more serious than the theorem gap

The current model assumes genuinely known negative and positive anchor populations. The existing BOF feasibility audit has not established that such independently verified populations exist at useful scale. If they do not exist, the present model is not the right physical model, regardless of how elegant its dual is.

### Immediate continuation after the Stage 14 audit

The repository has already advanced beyond Stage 14: Stage 16 derives a one-stratum weak-identification frontier, and Stage 17 derives a nonparametric coverage obstruction and a capped square-root audit propensity. These are the current candidate line, not an invitation to restart with another generic theorem.

A separate comparison against Salim–Welsh (2009) and Amorim et al. (2021) now shows that:
- the Stage 17 square-root propensity is a cost-adjusted Neyman allocation;
- the Stage 16 Schur complement is a nuisance-profiled efficient-information calculation;
- the exact blind-region result is a positivity/coverage obstruction familiar from missing-data and two-phase sampling.

See [the Stage 17 two-phase validation comparison](2026-12-06_stage17_two_phase_validation_comparison.md).

The next defensible step is therefore to integrate the actual cheap proxy W and heat-level sampling into the current model, and compare its local design against model-based and design-based validation schemes under the same estimand, cost and error criterion. This requires explicit treatment of the ten-heat clustering and within-heat dependence; row-level independence is invalid.

### Contaminated-anchor model as a fallback, not the immediate main path

If the BOF measurement audit confirms that no known-status anchors exist, a possible alternative is finite-sample robust safety certification with imperfect calibration labels. Let the negative and positive calibration populations have bounded but unknown contamination:
\[
P(V=1\mid A_-)\le\varepsilon_-,
\qquad
P(V=0\mid A_+)\le\varepsilon_+.
\]
The problem would become partial identification:
- derive the sharp identified set for \((f,s,q)\);
- determine when the safety threshold is identifiable/certifiable;
- build a finite-sample confidence region with time-uniform coverage;
- allocate a limited validation budget to minimize the worst-case width of the identified risk interval.

This is only a candidate. It is not automatically novel: Salim–Welsh already study two-phase prevalence estimation without a gold-standard test using random-effects latent-class models. Any replacement must demonstrate a decision-specific sequential certification result that is not just a re-expression of latent-class estimation.

### Required gates before new theorem development

1. Define the target risk event and establish an observable or independently adjudicated label.
2. Determine whether V_sat is the intended target or only a narrow sensor-quality proxy.
3. Identify a physically valid calibration observable C and its measurement equation; CO2 or cumulative oxygen consumption cannot be relabelled as C without validation.
4. Establish whether positive/negative anchor samples exist, or whether credible contamination bounds can be justified.
5. Recover heat timestamps, acquisition synchronization, analyzer identity, units and campaign metadata.
6. Use whole heats as the independent resampling/splitting units; ten heats are a very small cluster count.
7. Only then formulate the next confidence and design problem.

---

## References

1. Xing, Y. (2026). To minimize the expected total sampling cost in sequential testing about a random vector. *Journal of Multivariate Analysis*, 215, 105640. https://doi.org/10.1016/j.jmva.2026.105640
2. Deshmukh, A., Bhashyam, S., & Veeravalli, V. V. (2021). Sequential controlled sensing for composite multihypothesis testing. *Sequential Analysis*, 40(2), 259–289. https://doi.org/10.1080/07474946.2021.1912525. Preprint: https://arxiv.org/abs/1910.12697
3. Nitinawarat, S., & Veeravalli, V. V. (2015). Controlled sensing for sequential multihypothesis testing with controlled Markovian observations and non-uniform control cost. *Sequential Analysis*, 34(1), 1–24. https://doi.org/10.1080/07474946.2014.961864. Preprint: https://arxiv.org/abs/1310.1844
4. Degenne, R., & Serré, G. (2026). The optimal rates of sequential testing and bandit identification. arXiv:2612.05673v1, submitted 2026-12-03. https://arxiv.org/abs/2612.05673
5. Chernoff, H. (1959). Sequential design of experiments. *The Annals of Mathematical Statistics*, 30(3), 755–770. https://doi.org/10.1214/aoms/1177706205
6. Albert, A. E. (1961). The sequential design of experiments for infinitely many states of nature. *The Annals of Mathematical Statistics*, 32(3), 774–799. https://doi.org/10.1214/aoms/1177704973
7. Bessler, S. A. (1960). Theory and applications of the sequential design of experiments, k-actions and infinitely many experiments: Part I—Theory. Stanford University Technical Report 55.
