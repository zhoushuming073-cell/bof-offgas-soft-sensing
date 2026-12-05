# Stage 18 — Theorem-level literature mapping and a revised originality target

**Date:** 2026-12-06  
**Status:** theorem/assumption mapping of Stages 14, 16 and 17; no claim of established novelty. The analysis is restricted to the cited papers and the directly adjacent two-phase/partial-identification literature listed below.

## Executive verdict

The generic mathematical claims in Stage 14 are **not, by themselves, a substantial new sequential-testing theory**.

- The finite-action information-per-cost lower bound and asymptotic allocation are already present in Xing (2026) for finite simple hypotheses and in Nitinawarat–Veeravalli (2015) for finite-state controlled Markov observations with non-uniform control costs.
- Composite controlled sensing is already covered by Deshmukh, Bhashyam and Veeravalli (2021), including a non-asymptotic KL lower bound and an asymptotically optimal policy. Their theorem uses unit observation costs, however; it does not itself establish the arbitrary-cost result in Stage 14.
- Stage 16's Schur complement is efficient Fisher information after profiling nuisance parameters; its square-root allocation is Neyman allocation. Neither algebraic object is new. The combination of composite alternatives and non-uniform costs is not exactly one of the three papers' theorem statements, but is a natural weighted extension of their existing information-rate arguments.
- Stage 17's positive-coverage requirement is a nonparametric positivity/identification condition. Its capped square-root propensity is a Neyman-type two-phase allocation. Salim–Welsh (2009) already optimize two-phase sampling in a no-gold-standard latent-class setting; Amorim et al. (2021) study two-phase validation with covariate measurement error. These are close methodological precedents, although their objectives are estimator precision rather than sequential false-certificate control.

A direct 2026 preprint, Ham et al.'s SCALE, is even closer to the nested-observation and pilot-calibration architecture than the three requested papers: it already proves a cost lower bound, a report-dependent follow-up frontier, finite-sample validity, first-order optimality, and pilot-calibrated unknown AI accuracy for two simple hypotheses. The remaining candidate gap is narrower: **sequential, cost-optimal, one-sided certification of a partially identified latent-risk functional when calibration cohorts are themselves imperfect, covariate-dependent verification is selected after observing the covariate, and no exact target labels are available**. This candidate is formulated in Section 9. It is not yet an originality claim; Hui–Walter latent-class identification, Obradović (2024) partial identification under imperfect references, and sequential inference for moment inequalities must be reviewed before proceeding to a paper claim.

---

## 1. The common finite-action benchmark

Let \(\mathcal U=\{1,\ldots,K\}\) be a finite set of acquisition controls. Control \(u\) costs \(c_u>0\) and produces an observation with law \(P_\theta^u\). For a true parameter \(\theta\) and false parameter \(\theta'\), write
\[
I_u(\theta,\theta')=D_{\rm KL}(P_\theta^u\Vert P_{\theta'}^u).
\]

If \(n_u\) observations are acquired under control u, the deterministic information-cost program is
\[
\inf_{n_u\ge0}\sum_{u=1}^K c_un_u
\quad\text{s.t.}\quad
\sum_{u=1}^K n_u I_u(\theta,\theta')\ge L
\quad\forall\theta'\in\mathcal H.
\tag{18.1}
\]
Its normalized information-rate form is
\[
\sup_{w\in\Delta_K}
\inf_{\theta'\in\mathcal H}
\frac{\sum_u w_u I_u(\theta,\theta')}
{\sum_u w_uc_u}.
\tag{18.2}
\]
Equivalently, the leading cost coefficient is the reciprocal of (18.2).

This is the central algebraic object behind Stages 14 and 16. The continuous Stage 14 measure problem replaces the finite simplex by probability measures on a compact action space. The positive-part dual and bang-bang rule follow from linear programming/convex duality; they do not create a new information-theoretic lower bound.

### Exact embedding of finite controls into Xing's subset-sampling model

For a finite action set, form a product random vector \(Z=(Y^1,\ldots,Y^K)\), where, conditional on hypothesis i, the coordinates are independent and \(Y^u\sim P_i^u\). For a subset B of coordinates, define
\[
C(B)=\sum_{u\in B}c_u.
\]
Then
\[
D(P_i^B\Vert P_j^B)=\sum_{u\in B}D(P_i^u\Vert P_j^u).
\]
For any distribution q over subsets, let \(\pi_u=q\{B:u\in B\}\). Its expected cost and information are
\[
\sum_Bq(B)C(B)=\sum_u\pi_uc_u,
\quad
\sum_Bq(B)I_{i,j}(B)=\sum_u\pi_uI_u(i,j).
\]
Conversely, any nonnegative action weights can be rescaled so that each \(\pi_u\le1\), without changing the information-cost ratio. Thus a finite collection of independent experiment controls is algebraically representable as coordinate-subset sampling. This embedding concerns the **finite simple-hypothesis coefficient**; it does not turn a continuous composite null into Xing's finite collection of simple hypotheses.

---

## 2. Xing (2026): finite simple hypotheses and subset sampling

**Reference:** Yiming Xing (2026), “To minimize the expected total sampling cost in sequential testing about a random vector,” *Journal of Multivariate Analysis*, 215, 105640. DOI: 10.1016/j.jmva.2026.105640.

### Model and assumptions

- \(X(1),X(2),\ldots\) are i.i.d. d-dimensional random vectors.
- The distribution is one of a finite collection of distinct, fully specified densities \(f_1,\ldots,f_M\): the hypotheses are simple.
- At time n, the sampling rule selects a coordinate subset \(S(n)\subseteq[d]\) using past information; the selected subvector is observed.
- Each subset B has a positive cost \(C(B)\).
- All pairwise misclassification probabilities \(P_i(D=j)\), \(i\ne j\), are controlled at prescribed levels \(\alpha_{i,j}\).
- The asymptotic condition is \(\alpha^*=\max_{i,j}\alpha_{i,j}\to0\); the stated distributional separation requirement is finite, positive full-vector KL information between distinct hypotheses.

### Theorem-level map

**Theorem 1 (universal lower bound).** For sufficiently small error levels, Xing proves
\[
L_i(\alpha)\ge
\inf_{q\in\mathcal Q}\max_{j\ne i}
\left\{
\varphi_{j,i}(\alpha)
\frac{\sum_Bq(B)C(B)}
{\sum_Bq(B)I_{i,j}(B)}
\right\},
\]
where
\[
\varphi_{j,i}(\alpha)=
\left(1-\sum_{k\ne i}\alpha_{i,k}\right)|\log\alpha_{j,i}|-\frac{M}{e}.
\]
As the error levels vanish, \(\varphi_{j,i}(\alpha)\) has the logarithmic leading order. The bound already optimizes over a mixed sampling distribution on the action subsets.

**Proposed test and asymptotic upper bound.** The procedure follows the optimal subset distribution associated with the current maximum-likelihood hypothesis, while forcing full-coordinate exploration on a sparse recurrent schedule. It stops when the likelihood of the current maximum-likelihood hypothesis exceeds the competing likelihoods by the prescribed thresholds. The paper establishes error control and asymptotic attainment of its lower bound.

### Mapping to the BOF model

| BOF component | Mapping |
|---|---|
| Stage 14, finite action set and finite simple false states | The information-cost coefficient is algebraically the same after the product-coordinate embedding above. |
| Stage 16, three independent Bernoulli streams with a fixed finite set of simple parameter points | Exact finite-action coefficient mapping; target, negative-anchor and positive-anchor observations are three experiment coordinates. |
| Stage 14, continuous compact \(\mathcal H\) | Not covered by Xing's finite M simple hypotheses. A finite grid only controls the grid; it does not prove uniform control over the continuum without an additional approximation/entropy argument. |
| Stage 17, audit decision \(r(X)\) after observing current X | Not a native coordinate-subset action: the action is a conditional observation kernel within a unit, not simply a subset selected before that unit is observed. A finite set of precommitted kernels can be treated as a finite experiment family, but this changes the action representation and still leaves the continuous composite-null issue. |
| Separate target and anchor populations | Can be represented as independent experiment coordinates in an augmented product vector for finite simple hypotheses. The physical population and nested-availability restrictions are not part of Xing's original sampling architecture. |

**Conclusion for Xing.** The generic KL-per-cost allocation, finite-action lower bound, and asymptotic optimality are not new. A continuum of false parameters and a current-covariate-dependent verification kernel are outside the paper's literal theorem, but merely replacing a finite simplex by a compact measure space is not, by itself, a convincing SCI contribution.

---

## 3. Deshmukh, Bhashyam and Veeravalli (2021): composite controlled sensing

**Reference:** A. Deshmukh, S. Bhashyam and V. V. Veeravalli (2021), “Sequential controlled sensing for composite multihypothesis testing,” *Sequential Analysis*, 40, 259–289. DOI: 10.1080/07474946.2021.1912525.

### Model and assumptions

- The control set \(\mathcal U\) is finite.
- The parameter vector is \(\boldsymbol\theta=(\theta_1,\ldots,\theta_{|\mathcal U|})\), one coordinate per control.
- Under control u, observations belong to a known single-parameter exponential family whose parameter is \(\theta_u\):
  \[
  p(y;\boldsymbol\theta,u)
  =h_u(y)\exp\{\theta_uT_u(y)-A_u(\theta_u)\}.
  \]
- Each hypothesis \(m\) corresponds to a parameter set \(\Theta_m\). Each \(\Theta_m\) is a finite disjoint union of components; each component is convex and open in its affine hull; components from different hypotheses are disjoint; every point has positive distance from all other components.
- A control is chosen using past observations before the next observation is acquired.
- The objective in the paper is expected observation delay, with unit cost per observation. It does **not** state the arbitrary non-uniform control-cost theorem of Nitinawarat–Veeravalli.

### Theorem-level map

**Lemma 1 (non-asymptotic lower bound).** For every \(\bar\alpha\)-correct policy,
\[
\mathbb E_{\boldsymbol\theta}[\tau]
\ge
\frac{d(\alpha\Vert1-\alpha)}{D^*(\boldsymbol\theta)},
\]
where
\[
D^*(\boldsymbol\theta)
=
\sup_{q\in\mathcal P(\mathcal U)}
\inf_{\boldsymbol\theta'\notin\Theta_{g(\boldsymbol\theta)}}
\sum_{u\in\mathcal U}
q_uD_u(\boldsymbol\theta\Vert\boldsymbol\theta').
\]
This is already a composite-alternative controlled-sensing lower bound, not merely a pairwise simple-hypothesis result.

**Proposition 1.** The maximizing control distribution exists; under the paper's uniqueness condition, the optimizer is continuous in the parameter.

**Theorems 1–3.** The proposed policy is \(\bar\alpha\)-correct; it has an almost-sure upper bound on \(\tau/|\log\alpha|\); and its expected delay attains the lower-bound coefficient asymptotically.

### Exact one-stratum parameter embedding

For Stage 16, define
\[
h=f+(s-f)q,\qquad 0<f<s<1.
\]
The three controls are:
\[
T:\ G_T\sim{\rm Bernoulli}(h),\quad
-:\ G_-\sim{\rm Bernoulli}(f),\quad
+:\ G_+\sim{\rm Bernoulli}(s).
\]
Each is a one-parameter Bernoulli exponential family with parameter coordinate \(h,f,s\), respectively. The safety condition is
\[
q<q_0
\iff
h<(1-q_0)f+q_0s
\quad(s>f).
\]
Thus the safe and unsafe parameter sets are half-spaces in \((h,f,s)\). For a fixed interior true point separated from the null boundary, they satisfy the paper's convexity/separation structure (the boundary itself can be treated as the limiting least-favourable point). Consequently, the **composite nuisance geometry and finite-control KL lower bound in Stage 16 are already within Deshmukh's framework when all controls have unit cost**.

### What does not map exactly

- Stage 16 assigns different costs \(c_T,c_-,c_+\). Deshmukh et al. do not prove the arbitrary action-cost ratio; the weighted extension must be obtained from a separate cost-sensitive argument.
- Stage 14's action set is compact/infinite, not finite.
- Stage 17's verification decision depends on the current covariate X and its action availability is nested after X is observed. Deshmukh's control is selected before the next observation and is not a current-observation-dependent two-stage acquisition kernel.
- Stage 17's unrestricted \(\eta(x)\) is infinite-dimensional, whereas the paper uses a finite-dimensional parameter vector with one coordinate per finite control.

**Conclusion for Deshmukh et al.** The composite-hypothesis and unknown-nuisance parts of the one-stratum model are not new. The arbitrary-cost and nested continuous-state acquisition pieces are outside their literal theorem, but the Stage 16 local calculation is a weighted local expansion of the same composite information-rate problem.

---

## 4. Nitinawarat–Veeravalli (2015): controlled Markov observations and non-uniform costs

**Reference:** S. Nitinawarat and V. V. Veeravalli (2015), “Controlled sensing for sequential multihypothesis testing with controlled Markovian observations and non-uniform control cost,” *Sequential Analysis*, 34(1), 1–24. DOI: 10.1080/07474946.2014.961864.

### Model and assumptions

- The observation state space \(\mathcal Y\) and control set \(\mathcal U\) are finite.
- Under each of finitely many **simple** hypotheses i, the observation transition law is \(p_i^u(y\mid\tilde y)\).
- Transition probabilities are strictly positive for all states, controls and hypotheses.
- The control \(U_k\) is selected causally using the previous observation state \(Y_{k-1}\) and past data.
- The control cost is an arbitrary positive function \(c(u)\).
- The observation law is known under each simple hypothesis; there is no continuous composite nuisance set in the theorem.

### Theorem-level map

**Theorem 4.1.** Gives asymptotic optimality for the controlled Markov observation model under a common error criterion.

**Theorem 4.2.** Allows distinct preassigned risk constraints for different hypotheses and retains asymptotic optimality when the risk levels vanish at comparable rates.

**Theorem 5.1 (non-uniform control costs).** Replaces the unit-cost information rate by
\[
d_i^*=
\max_{q(u\mid\tilde y)}
\frac{
\min_{j\ne i}
\sum_{\tilde y,u}
\mu_i^q(\tilde y)q(u\mid\tilde y)
D\!\left(p_i^u(\cdot\mid\tilde y)\Vert
p_j^u(\cdot\mid\tilde y)\right)}
{
\sum_{\tilde y,u}
\mu_i^q(\tilde y)q(u\mid\tilde y)c(u)
}.
\]
It proves the corresponding lower bound on expected total control cost and an asymptotically optimal causal policy.

### Mapping to the BOF model

- For Stage 16 with a fixed finite set of simple parameter points, the three Bernoulli streams are finite controls; the non-uniform costs are exactly the kind of cost heterogeneity handled by Theorem 5.1.
- For finite-stratum Stage 17, the covariate stratum can be included in the finite observation state, and the audit decision can be represented as a state-dependent control after that state is observed. This is a close controlled-Markov representation of \(r(x)\).
- The mapping is not automatic: the BOF unit has a two-stage “observe X, then optionally observe G” structure, separate anchor populations, and potentially action-dependent support/missingness. An exact Markov embedding must preserve the transition law and cost without violating the paper's strict-positive-transition assumption. A finite-grid approximation alone is not an exact continuous-state theorem.
- Nitinawarat–Veeravalli handle simple hypotheses, not the continuous composite nuisance set \(\mathcal H\). Deshmukh et al. handle composite hypotheses, but not the same state-dependent non-uniform-cost model. Their combination is the relevant gap to investigate—not the generic information-per-cost ratio.

**Conclusion for Nitinawarat–Veeravalli.** Non-uniform control cost and state-dependent causal sensing are established. The missing piece relative to Stage 17 is the combination with continuous composite nuisance hypotheses and nested within-unit verification, not cost-aware active sampling itself.

---

## 5. Cross-paper theorem and assumption matrix

| Feature | Xing (2026) | Deshmukh et al. (2021) | Nitinawarat–Veeravalli (2015) | Current BOF stages |
|---|---|---|---|---|
| Finite simple hypotheses | Yes | Yes as special case | Yes | Stage 16 can be reduced to this |
| Continuous composite hypotheses | No | Yes, under separated convex-component assumptions | No | Stage 14/16 |
| Finite action/control set | Subsets of finite coordinates | Yes | Yes | Stage 16 |
| Non-uniform action costs | Yes | No, unit delay objective | Yes | Stage 14/16 |
| State-dependent control | Past-dependent subset choice; no current partial observation | Control chosen before next observation | Yes, depends on previous observation state | Stage 17 |
| Continuous covariate/action space | No literal continuous-control theorem | No | No | Stage 14/17 |
| Nonparametric \(\eta(x)\) | No | No | No | Stage 17 |
| Unknown reference sensitivity/specificity | Can be encoded as finite simple distributions, not as a composite nuisance theorem | Yes, in finite coordinate parameterization | Only as a finite list of simple parameter points | Stage 14–17 |
| Positive/negative calibration cohorts as actions | Finite action coordinates | Finite controls | Finite controls | Stage 13 onward |
| One-sided composite false-certificate objective | Requires grouping/reformulating finite hypotheses | Two-hypothesis composite special case | Finite simple hypotheses/risk constraints | Current target |
| Time-uniform validity | Sequential testing, but not the same e-process construction | Error-controlled sequential policy | Error-controlled sequential policy | Stage 7/14 |

### What the comparison actually establishes

1. **Stage 14:** strong duality, measure-valued action allocation, positive-part dual and bang-bang verification are valid conditional results. Their mathematical tools are standard. They are not a new general controlled-sensing theorem.
2. **Stage 16:** the profiled KL is a Schur complement/efficient-information calculation; the cost allocation is Neyman allocation. The three-channel nuisance structure is a useful model-specific expression, but not a new general information principle.
3. **Stage 17:** the blind-region counterexample is an exact positivity/coverage obstruction. The \(V(r)=\int h(1-h)/r\,dP_X\) term is the usual inverse-propensity variance geometry, and the capped square-root rule is a standard optimal two-phase allocation structure. The model-specific combination with unknown common reference calibration and a sequential risk objective remains a candidate, not a proved novelty.

---

## 6. Adjacent literature that blocks an easy originality claim

These works are not substitutes for the three theorem comparisons above, but they are close enough that a paper cannot ignore them.

### Salim and Welsh (2009): two-phase prevalence without a gold standard

A. Salim and A. H. Welsh (2009), “Designing 2-Phase Prevalence Studies in the Absence of a ‘Gold Standard’ Test,” *American Journal of Epidemiology*, 170(3), 369–378. DOI: 10.1093/aje/kwp122.

They use random-effects latent class analysis for phase-I screening tests and a phase-II test applied to a selected subset. They optimize phase-II sampling fractions to improve prevalence-estimator precision, including conditional dependence between tests. Their design is fixed-sample and estimator-efficiency based, not a sequential false-certificate cost frontier. Nevertheless, “two-phase design without a gold standard” and “optimal selective validation” are already established topics.

### Amorim et al. (2021): two-phase validation under covariate measurement error

G. Amorim et al. (2021), “Two-phase sampling designs for data validation in settings with covariate measurement error and continuous outcome,” *JRSS Series A*, 184(4), 1368–1389. DOI: 10.1111/rssa.12689.

This is a direct precedent for covariate-dependent validation sampling and continuous-covariate two-phase design. Its target is estimator efficiency, not anytime-valid composite-null certification.

### Obradović (2024): partial identification with an imperfect reference test

F. Obradović (2024), “Measuring diagnostic test performance using imperfect reference tests: A partial identification approach,” *Journal of Econometrics*, 244(1), 105842. DOI: 10.1016/j.jeconom.2024.105842.

The paper derives sharp identified sets for true sensitivity/specificity and implied prevalence bounds when the reference-test characteristics are known or belong to an externally specified set. It constructs uniformly valid confidence sets using moment inequalities. Therefore, partial identification and inference under an imperfect reference test are not new. A proposed extension must add a clearly different sampling/decision structure, not merely re-derive another prevalence interval.

### Koning and van Meer (2026): anytime-valid sequentialization

N. W. Koning and S. van Meer (2026), “Anytime validity is free: inducing sequential tests,” *JRSS Series B*, 88(4), 1366–1384. DOI: 10.1093/jrsssb/qkag050.

They show how to induce an anytime-valid sequential test from a fixed-horizon valid test, including composite hypotheses. Thus “anytime validity” alone is not an originality claim. The relevant unresolved question is whether a **cost-optimal adaptive acquisition policy** can be jointly optimized with a set-valued identification target and a uniform false-certificate constraint.

---

## 7. Ham et al. (2026): SCALE — the closest direct nested-sensing comparator

**Reference:** D. W. Ham, X. Zhao, S. Jasin and F. Yang (2026), “Human–AI-Powered Hypothesis Testing: Cost-Aware Selective AI Scoring and Sequential Human Escalation,” arXiv:2609.28859v1. Preprint, posted 24–25 September 2026. https://arxiv.org/abs/2609.28859.

This paper must be treated as a direct comparator, not a peripheral citation. It studies hidden binary labels (X_isim{m Bernoulli}(p_h)) under two **simple** hypotheses (H_0:p=p_0) and (H_1:p=p_1). A fixed pool of items is acquired in advance. For each item, the policy may query a finite-alphabet noisy AI report, query an exact human label directly, or query the human after observing the AI report. Costs are charged for item acquisition, AI queries and human queries. The AI-output law is known in the main theorem and is later estimated from paired AI–human pilot data.

### Theorem-level map

- **Lemma 4.5:** the two prescribed error probabilities force transcript KL divergences in both directions to exceed (operatorname{kl}(1-eta,alpha)) and (operatorname{kl}(1-alpha,eta)).
- **Theorem 4.6:** gives an exact adaptive KL decomposition into AI-only information, direct-human information and report-conditional residual information from human follow-up.
- **Lemma 4.7:** defines the follow-up frontier
  [
  \Psi_h(s)=\max_{0\le\eta(r)\le1,\;\sum_r g_h(r)\eta(r)\le s}
  \sum_r g_h(r)\eta(r)d^{(h)}(r),
  \]
  where (eta(r)) is the report-dependent human-escalation probability and (d^{(h)}(r)) is the residual KL information from the exact label after report r. This is a finite-dimensional linear program with a dual threshold rule.
- **Theorem 4.11:** proves a lower bound on worst-case expected total cost.
- **Theorem 5.2:** establishes finite-sample feasibility of SCALE using a sequential main stage and a precommitted fallback test.
- **Theorem 5.3:** proves first-order attainment of the lower bound as both type-I and type-II error levels vanish in the paper's balanced regime.
- **Theorems 6.1–6.3 and Corollaries 6.4–6.5:** extend the method to unknown AI-output probabilities using paired pilot data; the paper proves guarded finite-sample validity and first-order optimality, including the pilot acquisition cost.

### Exact overlap with Stages 14–17

| BOF element | SCALE counterpart | Assessment |
|---|---|---|
| Conditional second-stage verification | Human follow-up probability (eta(r)) after observing AI report r | Same nested-action principle. Stage 14's bang-bang rule is the continuous-covariate analogue of SCALE's report-dependent follow-up LP; not a new principle. |
| Marginal value of verification | Residual KL (d^{(h)}(r)) and concave frontier (Psi_h(s)) | Direct conceptual and mathematical overlap. |
| Joint cost/information allocation | Lower bound over AI-only, human-only and AI-then-human actions | Generic cost-aware nested sensing is already covered. |
| Unknown measurement channel | Paired AI–human pilot estimates (f_0,f_1) | Stage 14's pilot-plus-confirmation argument is not novel in itself. |
| Separate positive/negative anchor actions | Human labels on pilot items stratified by true label | Related calibration information, but SCALE treats the human label as exact and the pilot as a separate paired sample. |
| Composite safety threshold | (p=p_0) versus (p=p_1), two simple hypotheses | Not covered by SCALE. Its conclusion explicitly identifies composite hypotheses as future work. |
| Continuous covariate and unrestricted (eta(x)) | Finite AI-report alphabet and scalar prevalence p | Not covered literally; continuous report/covariate extensions are left open. |
| Imperfect calibration cohorts with bounded unknown purity | Exact human ground-truth labels in SCALE | Not covered. SCALE's pilot has an exact label; it does not address partial identification caused by uncertain anchor purity. |
| Adaptive number of acquired target units | Fixed pool size selected before data; stopping/actions occur within the pool | Different sampling architecture. SCALE does not optimize an unbounded sample-arrival stopping time. |

### What remains genuinely different

The strongest distinction is not that the BOF model has a continuous variable or an extra anchor action. It is that the target proxy channel can be **structurally non-identifying**: some false latent-risk states have exactly the same target ((X,G)) law as the safe state and can only be separated by independently sampled calibration cohorts. For such alternatives, a pilot of (o(\log(1/\alpha))) observations cannot supply the required log-evidence; the calibration action itself must be sampled on the order of (\log(1/\alpha)). SCALE's paired pilot estimates an AI model that is common to the two simple prevalence hypotheses, while its human labels on the main pool directly distinguish those hypotheses. This is a different identifiability geometry.

Even this distinction is not yet a novelty claim. The proposed bounded-purity version in Section 9 removes the exact-label assumption and turns the target into a set-valued risk decision. That is the direction worth testing against the latent-class and partial-identification literature.

---

## 8. Revised novelty decision

### Claims to withdraw or sharply narrow

Do not claim as novel:
- generic KL information lower bounds or information-per-cost ratios;
- generic asymptotic optimality of controlled sensing;
- arbitrary non-uniform action costs by themselves;
- composite controlled sensing by itself;
- Schur-complement profiling of Bernoulli nuisance parameters;
- square-root/Neyman allocation;
- positivity of the verification propensity;
- two-phase sampling without a gold standard;
- time-uniform validity by itself.

### Candidate surviving contribution

The most defensible remaining candidate is not “a new optimal sensing rule.” SCALE already has report-dependent escalation, a cost lower bound and first-order optimality. It is instead a **decision-specific sequential identification problem** in which the calibration populations are themselves imperfect and only partially known.

The current Stage 14–17 model assumes independently known-status positive and negative anchors. That assumption is also the main industrial feasibility blocker. Replace exact anchors with calibration cohorts whose latent positive fractions are only bounded, then ask whether a risk certificate is possible at all and how much sequential sampling/validation is required. This explicitly moves beyond SCALE's exact-human-label pilot, rather than claiming that pilot calibration itself is new.

This is more substantive than adding another action to the old LP because it changes the statistical object from point identification to a partially identified risk set.

---

## 9. Concrete new question: sequential certification with bounded-purity anchors

### Model

Let the latent target status be \(V\in\{0,1\}\), with target prevalence \(q=P(V=1)\). A shared imperfect reference channel satisfies
\[
P(G=1\mid V=0)=f,\qquad
P(G=1\mid V=1)=s,\qquad
\kappa=s-f>0.
\]

There are two calibration cohorts, but neither is perfectly pure:
\[
\pi_-=P(V=1\mid A=-)\in[0,\bar\pi_-],
\]
\[
\pi_+=P(V=1\mid A=+)\in[\underline\pi_+,1],
\qquad
\bar\pi_-<\underline\pi_+.
\]
The crucial transportability assumption is that the same f and s apply in the target and both calibration cohorts.

The observable positive rates are
\[
p_T=f+\kappa q,\qquad
p_-=f+\kappa\pi_-,\qquad
p_+=f+\kappa\pi_+.
\]
Assume the anchor cohorts bracket the target, \(p_-\le p_T\le p_+\), and define
\[
R=\frac{p_T-p_-}{p_+-p_-}\in[0,1].
\]
Then
\[
R=\frac{q-\pi_-}{\pi_+-\pi_-},
\qquad
q=(1-R)\pi_-+R\pi_+.
\]

### First exact identification calculation

The algebraic identity gives the outer interval
\[
\left[
R\underline\pi_+,\;
(1-R)\bar\pi_-+R
\right],
\]
but this interval is sharp only if the two endpoint purity pairs \((0,\underline\pi_+)\) and \((\bar\pi_-,1)\) also satisfy the probability constraints \(0\le f<s\le1\). The constraints are not automatic.

For an arbitrary observed triple, reconstruct
\[
\kappa=\frac{p_+-p_-}{\pi_+-\pi_-},\quad
f=p_--\kappa\pi_-,\quad s=f+\kappa.
\]
The feasible purity pairs must satisfy the purity rectangle and
\[
\pi_+-\pi_-\ge D,\quad
p_-(\pi_+-\pi_-)-D\pi_-\ge0,\quad
(1-p_-)(\pi_+-\pi_-)-D(1-\pi_-)\ge0,
\]
where \(D=p_+-p_-\). These are linear inequalities in \((\pi_-,\pi_+)\). The sharp identified interval is therefore obtained by minimizing and maximizing \((1-R)\pi_-+R\pi_+\) over the resulting feasible polygon. If the simple endpoint corners are feasible, the closed form above applies; otherwise solve the two-dimensional LP. See [Stage 20's exact derivation and counterexamples](2026-12-06_stage20_bounded_purity_identified_set.md).

The population decision boundary must use the feasibility-corrected \(q_L,q_U\):
- if \(q_U<q_0\), safety is identified under the maintained assumptions;
- if \(q_L<q_0<q_U\), the identified set crosses the threshold, so no amount of proxy-only sampling can uniformly certify safety;
- if \(q_L>q_0\), the target is uniformly on the unsafe side.

This is a population-identification boundary, not a finite-sample power statement.

### Local proxy-only sampling-cost calculation

Let
\[
D=p_+-p_-=\kappa(\pi_+-\pi_-),
\]
and suppose independent Bernoulli samples of sizes \(n_T,n_-,n_+\) are acquired from the three observable streams. The delta method gives
\[
\operatorname{Var}(\widehat R)
=
\frac{1}{D^2}
\left[
\frac{p_T(1-p_T)}{n_T}
+\frac{(1-R)^2p_-(1-p_-)}{n_-}
+\frac{R^2p_+(1-p_+)}{n_+}
\right]
+o(n^{-1}).
\]
Set
\[
A_T=p_T(1-p_T),\quad
A_-=(1-R)^2p_-(1-p_-),\quad
A_+=R^2p_+(1-p_+),
\]
\[
S_R=\sqrt{A_Tc_T}+\sqrt{A_-c_-}+\sqrt{A_+c_+}.
\]
If the upper rectangle corner is feasible and remains the active LP vertex, then for a true upper-bound margin \(\delta=q_0-q_U>0\), the local information calculation suggests the proxy-only cost coefficient
\[
\boxed{
B^*_{\rm proxy}
\sim
\frac{2(1-\bar\pi_-)^2S_R^2}
{D^2\delta^2}
\log\frac1\alpha.
}
\tag{18.4}
\]
Since \(D=\kappa(\pi_+-\pi_-)\), the weak-identification penalty scales as
\[
\{\kappa(\pi_+-\pi_-)\}^{-2}\delta^{-2}.
\]
Equation (18.4) is only a local candidate coefficient for that active-set region. If another LP vertex is active, differentiate the corresponding LP value function instead. It still requires a formal sequential proof and uniformity conditions.

### Research questions and required theorems

**RQ1 — Sharp identification.** Prove (18.3), including all feasibility restrictions imposed by \(0<f<s<1\). Characterize exactly when the interval endpoints are attainable.

**RQ2 — Uniform sequential certification.** Construct an anytime-valid upper confidence sequence for \(q_U(R)\) under adaptive sampling of the three streams. Establish false-safe probability at most \(\alpha\), uniformly over f, s, \(\pi_-\), and \(\pi_+\) in the maintained sets.

**RQ3 — Cost-optimal allocation.** Prove a stopped-KL lower bound for every adaptive allocation, derive the optimal target/negative-anchor/positive-anchor proportions, and determine whether (18.4) is attainable.

**RQ4 — Optional adjudication.** Add a costly direct-status audit of selected anchor units. Derive how the audit action shrinks the purity intervals and changes the identifiability boundary. Optimize proxy sampling and direct-label acquisition jointly.

**RQ5 — Continuous covariate extension.** Replace q by \(q=\int\eta(x)dP_X(x)\), allow verification after observing X, and determine whether the optimal propensity remains capped square-root or changes under the partially identified anchor model.

### What could make this genuinely different

- The calibration cohorts are not treated as known \(V=0\) and \(V=1\) populations.
- The estimand is a decision-specific upper endpoint of a partially identified risk set, not a point-identified prevalence estimator.
- The central result would be a necessary/sufficient infinite-sample certifiability condition plus a sequential cost frontier, not only a Fisher-information-optimal two-phase estimator.
- The weak-identification scale contains both reference-channel contrast \(\kappa\) and anchor separation \(\pi_+-\pi_-\).

### Immediate falsification tests

1. If the measurement channel is not transportable across target and calibration cohorts, the ratio cancellation fails. The model must then include cohort-specific \(f_a,s_a\); identification may collapse.
2. If the purity bounds are too weak, the identified interval may always cross \(q_0\). The method then honestly returns “not certifiable,” not a low-cost certificate.
3. If the target is not bracketed by the calibration cohorts, \(R\notin[0,1]\); the proposed interval formula is not applicable without a general endpoint analysis.
4. Hui–Walter multi-population latent-class models may point-identify related parameters under conditional independence and common test accuracy. The proposed bounded-purity model must be compared against those assumptions and must not silently rely on them.
5. Obradović (2024) already provides sharp partial-identification bounds and uniform moment-inequality inference for imperfect references. The incremental contribution must be the adaptive sequential acquisition and cost-optimal decision problem, not partial identification alone.

**Decision:** abandon any broad claim that Stages 14–17 introduce a new general controlled-sensing theory. Continue with the bounded-purity sequential-certification question as a *candidate*. First prove its sharp identified set and construct a counterexample showing why proxy-only sampling cannot cross an identified-set overlap. Only then proceed to the sequential cost theorem.

---

## References

1. Xing, Y. (2026). To minimize the expected total sampling cost in sequential testing about a random vector. *Journal of Multivariate Analysis*, 215, 105640. https://doi.org/10.1016/j.jmva.2026.105640
2. Deshmukh, A., Bhashyam, S., & Veeravalli, V. V. (2021). Sequential controlled sensing for composite multihypothesis testing. *Sequential Analysis*, 40, 259–289. https://doi.org/10.1080/07474946.2021.1912525
3. Nitinawarat, S., & Veeravalli, V. V. (2015). Controlled sensing for sequential multihypothesis testing with controlled Markovian observations and non-uniform control cost. *Sequential Analysis*, 34(1), 1–24. https://doi.org/10.1080/07474946.2014.961864
4. Salim, A., & Welsh, A. H. (2009). Designing 2-Phase Prevalence Studies in the Absence of a “Gold Standard” Test. *American Journal of Epidemiology*, 170(3), 369–378. https://doi.org/10.1093/aje/kwp122
5. Amorim, G., Tao, R., Lotspeich, S., Shaw, P. A., Lumley, T., & Shepherd, B. E. (2021). Two-phase sampling designs for data validation in settings with covariate measurement error and continuous outcome. *Journal of the Royal Statistical Society: Series A*, 184(4), 1368–1389. https://doi.org/10.1111/rssa.12689
6. Obradović, F. (2024). Measuring diagnostic test performance using imperfect reference tests: A partial identification approach. *Journal of Econometrics*, 244(1), 105842. https://doi.org/10.1016/j.jeconom.2024.105842
7. Koning, N. W., & van Meer, S. (2026). Anytime validity is free: inducing sequential tests. *Journal of the Royal Statistical Society: Series B*, 88(4), 1366–1384. https://doi.org/10.1093/jrsssb/qkag050
8. Hui, S. L., & Walter, S. D. (1980). Estimating the error rates of diagnostic tests. *Biometrics*, 36, 167–171.
9. Ham, D. W., Zhao, X., Jasin, S., & Yang, F. (2026). Human–AI-Powered Hypothesis Testing: Cost-Aware Selective AI Scoring and Sequential Human Escalation. arXiv:2609.28859v1. https://arxiv.org/abs/2609.28859.
