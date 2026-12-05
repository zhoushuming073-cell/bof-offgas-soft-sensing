# Stage 15 — Theorem-level novelty audit: reduction to controlled sensing and the remaining research gap

**Date:** 2026-12-06  
**Status:** literature audit and model-reduction result. No new empirical or BOF claim. This stage was undertaken after the Stage 14 checkpoint was committed.

## Executive decision

Stage 14 is mathematically coherent under its stated assumptions, but its generic strong-duality and first-order asymptotic-optimality results are **not sufficient by themselves to establish a new SCI Q2 contribution**.

A key reduction shows that the continuous verification LP is exactly the occupation-measure formulation of a controlled-sensing problem with an infinite action set. The positive-part dual is the support function of the set of measurable verification regions. This sharply reduces the novelty claim.

The closest literature already covers:
- composite hypotheses with continuous parameter sets and asymptotically optimal sequential controlled sensing (Deshmukh, Bhashyam & Veeravalli, 2021);
- sequential cost-minimizing sampling over subsets of coordinates under multiple simple hypotheses (Xing, 2026);
- two-phase prevalence design without a gold standard, using latent-class models and phase-II allocation (Salim & Welsh, 2009);
- optimal two-phase validation design under covariate measurement error (Amorim et al., 2021);
- foundational sequential design with composite states and/or infinitely many experiments (Chernoff, 1959; Albert, 1961; Bessler, 1960).

The candidate remaining gap is narrower: **uniform sequential certification of a decision-relevant latent-risk functional under covariate-dependent partial verification when the verification channel is itself unknown and its calibration actions have explicit costs**. Even this is only a candidate distinction until the theorem-level comparison is complete.

---

## 1. Exact reduction of the Stage 14 LP to controlled sensing

For a measurable set \(A\subseteq\mathcal X\), define a target experiment \(T_A\):

1. draw a target unit and observe its cheap covariate X;
2. if \(X\in A\), purchase the reference measurement G;
3. otherwise retain only X.

The cost of one such experiment is
\[
C(T_A)=c_0+\int_A c_G(u)P_X(du).
\]
Against a false parameter \(\theta'\), its KL information is
\[
I(T_A,\theta')
=a(\theta')+\int_A b(\theta',u)P_X(du).
\]
There are two further controls:
- negative anchor \(T_-\), cost \(c_-\), information \(d_-(\theta')\);
- positive anchor \(T_+\), cost \(c_+\), information \(d_+(\theta')\).

Thus the action set is
\[
\mathcal U=\{T_A:A\in\mathcal B(\mathcal X)\}\cup\{T_-,T_+\},
\]
which is generally infinite.

Let q be any probability distribution over these controls. Its expected cost is \(\bar C(q)\), and its information against \(\theta'\) is \(\bar I_q(\theta')\). The maximum worst-case information per unit cost is
\[
\Gamma(\theta)=
\sup_q\frac{\inf_{\theta'\in\mathcal H}\bar I_q(\theta')}
{\bar C(q)}.
\]
By homogeneity,
\[
\boxed{J(\theta)=\Gamma(\theta)^{-1}.}
\tag{1}
\]

### Equivalence with the density formulation

Suppose the target experiments are selected with total normalized frequency x, and conditional on selecting a target experiment, A is drawn from a distribution over measurable sets. Define
\[
v(u)=x\,P_q(u\in A\mid T_A).
\]
Then \(0\le v(u)\le x\), and Fubini's theorem gives
\[
x\,E_q[I(T_A,\theta')]
=x a(\theta')+\int b(\theta',u)v(u)P_X(du),
\]
with the analogous identity for cost.

Conversely, given any measurable \(v\) satisfying \(0\le v\le x\), put \(r(u)=v(u)/x\) when x>0. Let U be uniform on [0,1] and select
\[
A_U=\{u:r(u)\ge U\}.
\]
The layer-cake identity gives
\[
P(U\le r(u))=r(u).
\]
Therefore
\[
E[1\{u\in A_U\}]=r(u),
\]
and this randomized-region policy reproduces exactly the same expected information and cost as v. Anchor counts are represented by the corresponding action frequencies.

Hence (P) is not a separate information-acquisition paradigm: it is the homogeneous occupation-measure form of controlled sensing with a continuum of covariate-dependent verification-region actions and two anchor controls.

### Interpretation of the positive-part dual

For a fixed least-favourable measure \(\mu\), define
\[
B_\mu(u)=\int_{\mathcal H}b(\theta',u)\mu(d\theta').
\]
The best measurable verification region maximizes
\[
\int_A\{B_\mu(u)-c_G(u)\}P_X(du).
\]
Since A can be any measurable set,
\[
\sup_{A\in\mathcal B(\mathcal X)}
\int_A(B_\mu-c_G)dP_X
=
\int(B_\mu-c_G)_+dP_X.
\]
Thus the positive-part term in Stage 14 is exactly the support function of the verification-region action set. The bang-bang rule is the corresponding pointwise maximizer. This is a useful closed-form characterization, but not by itself a new general duality theorem.

---

## 2. Theorem-level comparison

### 2.1 Deshmukh, Bhashyam and Veeravalli (2021): closest sequential-theory competitor

Paper: *Sequential Controlled Sensing for Composite Multihypothesis Testing*, **Sequential Analysis** 40, 259–289, DOI 10.1080/07474946.2021.1912525; preprint arXiv:1910.12697.

Their model has:
- a finite set of controls;
- a continuous parameter vector, with each control producing an observation from a single-parameter exponential family;
- a finite collection of composite hypotheses, each a finite union of convex open parameter sets;
- a minimum expected stopping-time objective subject to a prescribed error-probability constraint.

They derive the information lower bound
\[
D^*(\theta)=
\max_{q\in\mathcal P(\mathcal U)}
\inf_{\theta'\in\mathcal H(\theta)}
\sum_{u\in\mathcal U}q(u)D_u(\theta\Vert\theta'),
\]
and construct a policy attaining the lower bound asymptotically as the error level tends to zero.

**Overlap:** continuous composite alternatives, KL max-min allocation, sequential error control, and first-order asymptotic attainability are already present. Our Stage 14 Theorem 2 is therefore not a new general asymptotic-optimality principle.

**Potential distinction:** their control is selected before the observation at each time. Our target experiment is a two-stage contextual action: X is observed first, then G is selectively purchased conditional on X. The resulting action space consists of measurable verification regions, with a domination constraint \(v\le xP_X\). In addition, the same unknown reference channel is calibrated through separately priced positive/negative known-status anchor populations. Whether this contextual two-stage structure yields a genuinely new theorem, rather than a direct extension of controlled sensing, remains unproved.

### 2.2 Xing (2026): unequal costs and sequential sampling

Paper: *To Minimize the Expected Total Sampling Cost in Sequential Testing About a Random Vector*, **Journal of Multivariate Analysis** 215, 105640, DOI 10.1016/j.jmva.2026.105640.

The paper considers iid random vectors under multiple simple hypotheses. At each time, the procedure selects a subset of coordinates to observe, with a cost depending on the subset. It derives a universal lower bound and an asymptotically optimal procedure that follows the optimal sampling distribution for the current maximum-likelihood hypothesis while forcing exploration.

**Overlap:** unequal action costs, information-rate lower bounds, optimal sampling mixtures, and asymptotic cost attainment are established.

**Potential distinction:** Xing's hypothesis set is a finite collection of simple distributions and its actions are coordinate subsets. Our target is a one-sided composite latent-risk decision, and the actions are context-dependent verification regions plus calibration anchors. This is a model-structure distinction, not evidence that the underlying KL optimization principle is new.

### 2.3 Salim and Welsh (2009): two-phase prevalence without a gold standard

Paper: *Designing 2-Phase Prevalence Studies in the Absence of a “Gold Standard” Test*, **American Journal of Epidemiology** 170(3), 369–378, DOI 10.1093/aje/kwp122.

They study a fixed-size phase-I screening sample and a phase-II subsample stratified by phase-I test-outcome classes. A random-effects latent-class model accommodates conditional dependence among imperfect tests. Their objective is to choose phase-II sampling fractions to minimize the variance of the prevalence estimator. They explicitly discuss using a pilot when model parameters are unknown.

**Overlap:** latent disease/risk prevalence, multiple imperfect tests, no perfect gold standard, two-phase sampling, and pilot-informed allocation.

**Difference:** their objective is estimator precision under a fixed phase-II budget, not sequential certification with a uniform type-I error guarantee and a minimax log-evidence cost coefficient. Their calibration is model-based through latent classes rather than explicitly priced known-status positive/negative anchor actions.

This is a particularly important predecessor because it combines the no-gold-standard and two-phase-design ingredients that appear separately in our Stage 12–14 work.

### 2.4 Amorim et al. (2021): continuous-covariate validation design

Paper: *Two-Phase Sampling Designs for Data Validation in Settings with Covariate Measurement Error and Continuous Outcome*, **JRSS Series A** 184(4), 1368–1389, DOI 10.1111/rssa.12689.

They optimize validation sampling for model-based and design-based estimators under covariate measurement error and a continuous outcome. Their designs use phase-I information to target the expensive validation sample; pilot and multi-wave designs are discussed.

**Overlap:** covariate-dependent partial verification, continuous covariates, unequal measurement costs, and pilot-informed sampling.

**Difference:** their objective is asymptotic estimator variance, not honest sequential certification under a composite latent-risk null with unknown reference-channel error.

### 2.5 Foundational sequential design

Chernoff (1959), *Sequential Design of Experiments*, **Annals of Mathematical Statistics**, DOI 10.1214/aoms/1177706205; Albert (1961), *The Sequential Design of Experiments for Infinitely Many States of Nature*, **Annals of Mathematical Statistics** 32(3), 774–799, DOI 10.1214/aoms/1177704973; and Bessler (1960), Stanford technical report SOL ONR 55, *Theory and Applications of the Sequential Design of Experiments, k-Actions and Infinitely Many Experiments*.

These works establish that composite states and large or infinite experiment classes are not new ingredients by themselves. The exact simultaneous scope of infinite state spaces and infinite action spaces differs across the classical works; a detailed historical theorem audit is still needed before asserting a gap.

### 2.6 No-gold-standard identification

Collins and Huynh (2014), *Estimation of Diagnostic Test Accuracy without Full Verification: A Review of Latent Class Methods*, **Statistics in Medicine** 33(24), 4141–4169, DOI 10.1002/sim.6218, reviews latent-class methods for imperfect and incomplete verification. The two-test non-identification obstruction and the need for identifying restrictions or external information are established results, not new contributions.

---

## 3. What Stage 14 does and does not establish

| Result | Assessment |
|---|---|
| Continuous primal/dual equality under compactness and strict feasibility | Correct conditional result; standard convex value-function duality |
| Positive-part dual | Exact and useful; support-function identity for measurable audit regions |
| Bang-bang audit region | Useful structural corollary; follows from linear action costs |
| Sequential stopped-KL lower bound | Established change-of-measure machinery |
| Pilot plus e-process first-order attainability | Valid under the stated regular parametric and uniform concentration assumptions; closely related to controlled-sensing optimality |
| Unknown-channel anchor costs | Application-specific action structure; potentially differentiating, but embeds naturally as additional controls |
| Continuous synthetic primal-dual agreement | Numerical verification only; no empirical industrial validation |
| SCI Q2 originality | Not established |

A key reduction is now explicit: the finite-stratum version of the model can be represented as a finite set of controls. A target control specifies which strata will receive G if they occur; positive and negative anchors are two additional controls. The continuous model is the measurable-region limit of this construction. Therefore the paper cannot be framed as a new general theory of sequential information acquisition.

---

## 4. Revised candidate contribution

The strongest defensible candidate is:

> **A decision-specific, finite-sample honest cost frontier for sequential certification of a latent risk functional under covariate-dependent partial verification and an imperfect reference channel whose calibration actions are themselves costly.**

To support this claim, a manuscript would need to establish more than Stage 14:
1. A theorem that is not a direct corollary of finite-control controlled sensing, e.g. a sharp weak-identification or small-proxy-cost asymptotic expansion with a nontrivial leading constant.
2. A uniform finite-sample certification procedure for a composite null with unknown calibration parameters, including certified numerical upper bounds on the null likelihood supremum.
3. A matched-objective comparison against (i) controlled sensing, (ii) two-phase latent-class prevalence design, and (iii) optimal validation sampling.
4. A clear measurement architecture in which positive/negative anchors or alternative identifying controls are physically available.

The most promising next theoretical attack is **weak identification of the reference channel**. Let \(\kappa=s-f\). When \(\kappa\) approaches zero, the proxy G becomes nearly uninformative about V, and inversion \(\eta=(h-f)/\kappa\) becomes unstable. A useful new result would be a sharp minimax cost expansion as \(\kappa\downarrow0\), jointly optimizing target verification and positive/negative anchor allocation, with a matching sequential certification procedure. This should be compared with the classical Fisher-information/Neyman-allocation results and no-gold-standard prevalence literature before being claimed as novel.

## 5. Research decision

**Decision: REVISE THE CONTRIBUTION, CONTINUE THE PROJECT.**

Do not submit the current Stage 14 theorem package as a standalone Q2 paper. Preserve it as the mathematical foundation and implementation checkpoint. Stop adding generic controlled-sensing theorems unless they are needed for a clearly differentiated result.

The next stage should derive the weak-identification cost frontier in a one-stratum Bernoulli submodel first, then test whether the result extends to continuous covariates and a composite risk functional. If the resulting theorem reduces to standard efficient-information/Neyman allocation after nuisance profiling, downgrade or abandon that novelty claim rather than dressing it up.

No BOF claim is validated by these synthetic examples. The repository's earlier measurement audit still blocks broad industrial certification because independently known-status anchors and a validated general structural-failure label have not been identified. The old competition repository remains untouched.

---

## References

1. Xing, Y. (2026). To minimize the expected total sampling cost in sequential testing about a random vector. *Journal of Multivariate Analysis*, 215, 105640. https://doi.org/10.1016/j.jmva.2026.105640
2. Deshmukh, A., Bhashyam, S., & Veeravalli, V. V. (2021). Sequential controlled sensing for composite multihypothesis testing. *Sequential Analysis*, 40, 259–289. https://doi.org/10.1080/07474946.2021.1912525. Preprint: https://arxiv.org/abs/1910.12697
3. Salim, A., & Welsh, A. H. (2009). Designing 2-phase prevalence studies in the absence of a “gold standard” test. *American Journal of Epidemiology*, 170(3), 369–378. https://doi.org/10.1093/aje/kwp122
4. Amorim, G., Tao, R., Lotspeich, S., Shaw, P. A., Lumley, T., & Shepherd, B. E. (2021). Two-phase sampling designs for data validation in settings with covariate measurement error and continuous outcome. *JRSS Series A*, 184(4), 1368–1389. https://doi.org/10.1111/rssa.12689
5. Chernoff, H. (1959). Sequential design of experiments. *Annals of Mathematical Statistics*. https://doi.org/10.1214/aoms/1177706205
6. Albert, A. E. (1961). The sequential design of experiments for infinitely many states of nature. *Annals of Mathematical Statistics*, 32(3), 774–799. https://doi.org/10.1214/aoms/1177704973
7. Bessler, S. A. (1960). Theory and applications of the sequential design of experiments, k-actions and infinitely many experiments, Part I: Theory. Stanford University Technical Report SOL ONR 55.
8. Collins, J., & Huynh, M. (2014). Estimation of diagnostic test accuracy without full verification: A review of latent class methods. *Statistics in Medicine*, 33(24), 4141–4169. https://doi.org/10.1002/sim.6218
