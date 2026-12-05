# Stage 23 — Five-action global characteristic rate at \(q_0=0.32\): endpoint necessity, joint sufficiency, and prior-art mapping

**Date:** 2026-12-06  
**Status:** preliminary numerical enclosure for a synthetic five-action game; endpoint necessity and joint-identification arguments established under the stated model. No formally verified global certificate, no BOF validation, and no SCI novelty claim.

## Executive result

This note completes the Stage 20–22 research gate at a second threshold, \(q_0=0.32\), while preserving Stage 22's separate \(q_0=0.35\) benchmark.

For
\[
\theta=(q,f,s,\pi_-,\pi_+)=(0.30,0.10,0.90,0.05,0.90),
\]
purity bounds
\[
\pi_-\in[0,0.10],\qquad \pi_+\in[0.85,1],
\]
and costs \(c=(0.30,0.20,0.20,2,2)\), the five-action game has the following preliminary numerical enclosure:
\[
\boxed{0.00032881668\ \leq\ \Gamma_c(\theta)\
\leq\ 0.00036635559.}
\]
The lower endpoint comes from a one-million-node interval-relaxation branch-and-bound calculation at one fixed expenditure design; the upper endpoint comes from a feasible unsafe alternative that equalizes all five cost-normalized KL divergences. The corresponding characteristic-cost coefficient is numerically bracketed by
\[
2729.59\ \leq\ \Gamma_c(\theta)^{-1}\ \leq\ 3041.21
\]
per unit \(\log(1/\alpha)\).

**This is not yet a formally certified global interval.** The interval-relaxation inequalities are conservative in exact arithmetic, but the implementation uses ordinary floating-point arithmetic rather than verified directed rounding. The upper bound is supported by an explicitly feasible alternative; the lower bound should be treated as preliminary until the implementation is audited with directed rounding or an independent exact-arithmetic certificate.

The two paired adjudication actions are separately necessary for a uniform guarantee over a purity space containing \(\pi_-=0\) and \(\pi_+=1\). They are jointly sufficient for identification when used with the target-proxy action: the negative paired cohort identifies \(f\), the positive paired cohort identifies \(s\), and the target proxy then identifies \(q\). This remains true at the two pure-anchor endpoints.

The prior-art audit also sharpens the theoretical positioning. Degenne–Serré Theorem 6.9 already gives the pointwise first-order sequential testing benchmark for finite-action composite-null testing. Its theorem is stated in observation counts; the heterogeneous-cost expression here is a block-design normalization, not a literal statement of Theorem 6.9. SCALE already covers cost-aware selective verification, transcript-KL accounting, finite-sample validity, first-order cost optimality, and charged pilot calibration in a different model. No generic sequential-testing or selective-verification theorem is claimed as new.

---

## 1. Five-action experiment and global information game

Let
\[
\theta=(q,f,s,\pi_-,\pi_+),\qquad \kappa=s-f>0.
\]
The target and two calibration cohorts share the same proxy channel:
\[
p_T=f+\kappa q,\qquad
p_-=f+\kappa\pi_-,\qquad
p_+=f+\kappa\pi_+.
\]

The action set is
\[
\mathcal A=\{T_G,-_G,+_G,-_{VG},+_{VG}\}.
\]
The first three actions observe one Bernoulli proxy result with means \(p_T,p_-,p_+\). The last two observe a paired direct-status/proxy outcome \((V,G)\) in the negative- and positive-anchor cohorts. For a cohort with prevalence \(\pi\), the four probabilities, in the order \((1,1),(1,0),(0,1),(0,0)\), are
\[
P(V=1,G=1)=\pi s,\quad P(V=1,G=0)=\pi(1-s),
\]
\[
P(V=0,G=1)=(1-\pi)f,\quad
P(V=0,G=0)=(1-\pi)(1-f).
\]
The target population is never directly adjudicated.

The unsafe composite null is
\[
\Theta_0=\{\theta':q'\geq q_0,\ 
\pi_-'\in[0,0.10],\
\pi_+'\in[0.85,1],\
0\leq f'\leq s'\leq1\},
\]
where the closed parameter set is used for optimization and boundary analysis. The true parameter is strictly interior.

For a safe true parameter \(\theta\), define the cost-normalized characteristic rate
\[
\boxed{
\Gamma_c(\theta)=
\sup_{w\in\Delta_5}
\inf_{\theta'\in\Theta_0}
\sum_{a\in\mathcal A}
\frac{w_a}{c_a}
D_{\rm KL}(P_\theta^a\Vert P_{\theta'}^a).
}
\tag{23.1}
\]
Here \(w_a\) is an **expenditure share**, not a sample-count share. The corresponding sample-count proportions are
\[
r_a=\frac{w_a/c_a}{\sum_b w_b/c_b}.
\tag{23.2}
\]
Confusing \(w\) with sample-count proportions changes the cost-normalized game.

For either paired action, the KL chain rule gives the exact identity
\[
D_{\rm KL}(P_{\pi,f,s}^{VG}\Vert P_{\pi',f',s'}^{VG})
=
\operatorname{kl}(\pi\Vert\pi')
+\pi\,\operatorname{kl}(s\Vert s')
+(1-\pi)\,\operatorname{kl}(f\Vert f').
\tag{23.3}
\]
This decomposition is used in both numerical solvers.

## 2. Numerical saddle candidate and preliminary global enclosure

### 2.1 Benchmark

The synthetic benchmark is
\[
\theta=(0.30,0.10,0.90,0.05,0.90),\quad q_0=0.32,
\]
\[
\pi_-\in[0,0.10],\quad \pi_+\in[0.85,1],\quad
c=(0.30,0.20,0.20,2,2).
\]
Thus the true safety margin is \(q_0-q=0.02\). Costs are illustrative and are not estimates of BOF laboratory or sampling costs.

### 2.2 Candidate

Differential evolution on the pure min–max upper-bound problem, followed by a KKT equalizer solve, gives
\[
\widehat\theta'
=(0.32000000,\ 0.09147309,\ 0.89013948,\
0.05554474,\ 0.90631709).
\]
All five cost-normalized action divergences equal, to numerical precision,
\[
\widehat\gamma=0.00036635558607.
\]
The corresponding candidate cost coefficient is
\[
1/\widehat\gamma=2729.5885.
\]

| Action | Expenditure share \(w_a\) | Sample-count share \(r_a\) | KL divergence |
|---|---:|---:|---:|
| Target proxy \(T_G\) | 44.1085% | 61.3297% | 0.00010990668 |
| Negative proxy \(-_G\) | 9.9526% | 20.7575% | 0.00007327112 |
| Positive proxy \(+_G\) | 4.4386% | 9.2574% | 0.00007327112 |
| Negative paired \(-_{VG}\) | 26.6852% | 5.5656% | 0.00073271117 |
| Positive paired \(+_{VG}\) | 14.8152% | 3.0899% | 0.00073271117 |

The average cost per acquired observation under these sample shares is 0.41712860. The one-sided derivative in \(q'\) at \(q'=q_0\) is positive (0.0365160), consistent with a threshold-boundary least-favourable candidate. The KKT residual is \(2.99\times10^{-11}\). A deterministic inner SLSQP multistart check (101 successful starts, including the candidate) returned objective values over a range of \(6.83\times10^{-15}\).

These are diagnostics, not a global optimality proof. The shared-channel alternative family is nonconvex in the joint action-law space; multistart convergence cannot exclude a remote lower minimum.

### 2.3 Interval-relaxation lower bound

Fix the candidate expenditure vector \(w^\star\). Since
\[
\Gamma_c(\theta)\geq
\inf_{\theta'\in\Theta_0}
\sum_a\frac{w_a^\star}{c_a}
D_{\rm KL}(P_\theta^a\Vert P_{\theta'}^a),
\]
a lower bound on this fixed-design inner infimum is also a lower bound on \(\Gamma_c\). The interval solver bounds each alternative Bernoulli probability and each nuisance probability over a parameter box, lower-bounds the corresponding Bernoulli KL term on that interval, and bisects the box with the smallest current lower bound.

At one million expanded nodes:
- interval-relaxation lower bound: \(0.00032881668269\);
- feasible fixed-design objective: \(0.00036635558607\);
- remaining boxes: 834,588;
- requested tolerance: \(10^{-7}\);
- elapsed solver time: approximately 45.64 seconds.

The candidate alternative is feasible for every expenditure vector and equalizes the five normalized divergences, so it supplies the upper bound \(\Gamma_c\leq0.00036635558607\). Combining the two gives the preliminary numerical enclosure
\[
\Gamma_c\in[0.00032881668,\ 0.00036635559],
\]
or
\[
\Gamma_c^{-1}\in[2729.59,\ 3041.21].
\]
The width is about 10.25% of the upper endpoint. The lower-bound implementation is not formally verified with directed rounding; this interval must not be described as a machine-certified proof.

The Stage 22 \(q_0=0.35\) benchmark is a separate experiment and is not overwritten. Its candidate rate and cost coefficient should not be compared with this \(q_0=0.32\) benchmark without accounting for the different safety margin.

## 3. Separate necessity of the two paired adjudication actions

The following two pairs satisfy the **same narrow purity bounds used in the \(q_0=0.32\) global benchmark**. Each pair has identical laws for all proxy-only actions. One paired action is also identical, while the other is the only source of information.

For any sequential test whose safe-certification event has probability at least \(1-\beta\) under the safe parameter and at most \(\alpha\) under the unsafe parameter, the stopped change-of-measure inequality yields
\[
\mathbb E_{\theta_S}[N_a]\,
D_{\rm KL}(P_{\theta_S}^a\Vert P_{\theta_U}^a)
\geq \operatorname{kl}(1-\beta,\alpha)
\tag{23.4}
\]
when action \(a\) is the only action with different laws. As \(\alpha\to0\) and \(\beta\to0\), the right side is asymptotic to \(\log(1/\alpha)\).

### 3.1 Positive paired adjudication is necessary at \(\pi_-=0\)

Take
\[
\theta_S=(0.30,0.10,0.90,0,0.90),
\]
\[
\theta_U=(0.32,0.10,0.85,0,0.96).
\]
Both are admissible, and the unsafe point lies on \(q'=q_0\). Their proxy rates are identical:
\[
(p_T,p_-,p_+)=(0.34,0.10,0.82).
\]
The negative paired laws are also identical:
\[
P_{\theta_S}^{-VG}=P_{\theta_U}^{-VG}
=(0,0,0.10,0.90).
\]
The positive paired KL divergence is
\[
d_+=D_{\rm KL}(P_{\theta_S}^{+VG}\Vert
P_{\theta_U}^{+VG})=0.04335085964.
\]
Thus, if the positive paired action is omitted, every remaining action has exactly the same law under the safe and unsafe worlds, and \(\Gamma_c(\theta_S)=0\) for any design assigning zero weight to \(+_{VG}\). The pairwise lower bound is
\[
\mathbb E_{\theta_S}N_+^{VG}
\geq \frac{\operatorname{kl}(1-\beta,\alpha)}{0.04335086}.
\]
As \(\beta\to0\), this is at least 23.0676 paired positive-anchor observations per unit \(\log(1/\alpha)\), or cost 46.1352 when \(c_+^{VG}=2\).

### 3.2 Negative paired adjudication is necessary at \(\pi_+=1\)

Take
\[
\theta_S=(0.30,0.10,0.90,0.05,1),
\]
\[
\theta_U=(0.32,0.0764705882,0.90,0.0771428571,1).
\]
Their proxy rates are identical:
\[
(p_T,p_-,p_+)=(0.34,0.14,0.90).
\]
The positive paired laws are identical:
\[
P_{\theta_S}^{+VG}=P_{\theta_U}^{+VG}=(0.90,0.10,0,0).
\]
The negative paired KL divergence is
\[
d_-=D_{\rm KL}(P_{\theta_S}^{-VG}\Vert
P_{\theta_U}^{-VG})=0.00927569872.
\]
Thus, if the negative paired action is omitted, every remaining action has exactly the same law under the safe and unsafe worlds, and \(\Gamma_c(\theta_S)=0\) for any design assigning zero weight to \(-_{VG}\). The pairwise lower bound is
\[
\mathbb E_{\theta_S}N_-^{VG}
\geq \frac{\operatorname{kl}(1-\beta,\alpha)}{0.00927570}.
\]
As \(\beta\to0\), this is at least 107.8086 paired negative-anchor observations per unit \(\log(1/\alpha)\), or cost 215.6172 when \(c_-^{VG}=2\).

### 3.3 Scope

The two constructions establish **separate uniform necessity** over a parameter space containing both pure-anchor endpoints. They do not imply that both paired actions are necessary at every interior parameter point. If one anchor prevalence is strictly between zero and one, that single paired cohort contains both latent classes and can identify both \(f\) and \(s\). If the purity parameter space is bounded away from \(\pi_-=0\) and \(\pi_+=1\), the endpoint-based separate necessity may disappear.

## 4. Joint sufficiency of the two paired actions

The two paired actions jointly identify the shared channel and both anchor prevalences over the stated purity rectangle, including its endpoints.

Assume
\[
\pi_-\leq0.10<1,\qquad \pi_+\geq0.85>0.
\]
The negative paired law identifies \(\pi_-\) from the marginal distribution of \(V\), and identifies \(f\) from
\[
P(G=1\mid V=0,\text{ negative anchor})=f,
\]
because \(P(V=0)=1-\pi_-\geq0.90\). The positive paired law identifies \(\pi_+\) from its \(V\)-marginal and identifies \(s\) from
\[
P(G=1\mid V=1,\text{ positive anchor})=s,
\]
because \(P(V=1)=\pi_+\geq0.85\). Finally, the target-proxy law identifies \(p_T\), and with \(s>f\),
\[
q=\frac{p_T-f}{s-f}.
\]
Therefore equality of the three action laws
\[
P_\theta^{T_G}=P_{\theta'}^{T_G},\quad
P_\theta^{-VG}=P_{\theta'}^{-VG},\quad
P_\theta^{+VG}=P_{\theta'}^{+VG}
\]
forces \(\theta=\theta'\). This remains true at \(\pi_-=0\) and \(\pi_+=1\): the negative anchor still contains the \(V=0\) class needed to identify \(f\), and the positive anchor still contains the \(V=1\) class needed to identify \(s\).

Consequently, a design with strictly positive weights on \(T_G,-_{VG},+_{VG}\) has no zero-KL unsafe alternative at a fixed safe point \(q<q_0\). On a compact closed alternative parameter set, lower semicontinuity of KL then gives a strictly positive inner information rate. Uniform positivity over a family of safe parameters additionally requires a margin \(q\leq q_0-\varepsilon\) and a channel-separation bound \(s-f\geq\kappa_{\min}>0\).

The two proxy-only anchor actions \(-_G,+_G\) are **not needed for identification** once the paired actions are present. They can nevertheless improve the cost-information tradeoff because their acquisition costs may be much lower than the paired-action costs. The target-proxy action is essential: paired anchor data alone contain no information about the target prevalence \(q\).

This is an identification and positive-information result, not a claim that a particular finite-sample policy is already implemented or optimal.

## 5. Degenne–Serré (2026), Theorem 6.9

**Reference:** R. Degenne and G. Serré, *The optimal rates of sequential testing and bandit identification*, arXiv:2612.05673v1 (2026).

### 5.1 The theorem and its assumptions

Theorem 6.9 fixes an instance \(\mu\) and a nonempty set of alternative instances \(\Lambda\), with \(0<D^\star<\infty\). A test of level \(\delta\) of \(\Lambda\) is a stopping time \(\tau\) satisfying
\[
\mathbb P_\lambda(\tau<\infty)\leq\delta
\quad\text{for every }\lambda\in\Lambda.
\]
The theorem states
\[
\inf\{\mathbb E_\mu[\tau]:
\text{tests of level }\delta\text{ of }\Lambda\}
=(1+o(1))\frac{\log(1/\delta)}{D^\star}
\quad(\delta\to0).
\tag{23.5}
\]
The upper construction samples arms in blocks of a fixed shape and applies an e-variable test to the block observations. The chosen block shape and e-variable depend on the fixed instance \(\mu\).

For finite observation alphabets, Proposition 6.14 reduces the design rate to the finite-arm KL game
\[
D^\star=
\sup_{r\in\Delta_5}
\inf_{\lambda\in\Lambda}
\sum_{a=1}^5 r_a
D_{\rm KL}(\mu_a\Vert\lambda_a),
\tag{23.6}
\]
where \(r\) is a sample-count allocation. The five actions here have finite Bernoulli or four-cell categorical alphabets, and conditional on the parameter each action stream is modelled as fresh iid observations. The shared-channel restriction couples the parameterization of the five arm laws but does not change the finite-arm observation structure.

### 5.2 Mapping to the five-action cost game

Theorem 6.9 is stated in **number of observations**, not heterogeneous acquisition cost. The cost-weighted block-design analogue is
\[
\Gamma_c(\theta)=
\sup_{n\in\mathbb N^5\setminus\{0\}}
\frac{
\inf_{\theta'\in\Theta_0}
\sum_a n_a D_{\rm KL}(P_\theta^a\Vert P_{\theta'}^a)
}{
\sum_a c_a n_a
},
\tag{23.7}
\]
with the continuous-share expression (23.1) obtained by taking the closure of block-count proportions. Set \(w_a=c_a n_a/(\sum_b c_b n_b)\); then (23.7) becomes (23.1). This is a derived weighted-cost extension of the block-design argument, not a literal heterogeneous-cost statement in Theorem 6.9.

The nonconvexity of the shared-channel alternative family does **not** by itself prevent application of Theorem 6.9 or the finite-alphabet KL representation. It does prevent an unproved minimax interchange and makes the numerical inner minimization difficult. These are different issues.

### 5.3 What Theorem 6.9 does not provide

Theorem 6.9 is pointwise at a fixed safe instance \(\mu\). Its attaining design/test may depend on \(\mu\); it is not by itself a practical, single policy that adapts uniformly to an unknown safe parameter. It controls the probability of ever rejecting the composite null under every \(\lambda\in\Lambda\) and optimizes expected sample size at the fixed \(\mu\). It does not directly state a uniform type-II error bound over an entire safe parameter set. The separate pairwise necessity bounds above use both \(\alpha\) and \(\beta\), and any uniform-power implementation requires its own analysis.

For the present model, take
\[
\Lambda=\{(P_{\theta'}^a)_{a=1}^5:\theta'\in\Theta_0\}.
\]
At a fixed safe \(\theta\) with \(\Gamma_c(\theta)>0\), Theorem 6.9 supplies the unweighted sequential testing principle; (23.7) supplies the cost normalization. At \(q=q_0\), the true parameter belongs to the unsafe null and the characteristic rate is zero, so the positive-rate condition fails as it should.

## 6. SCALE: cost-aware selective AI scoring and human escalation

**Reference:** D. W. Ham, X. Zhao, S. Jasin and F. Yang, *Human–AI-Powered Hypothesis Testing: Cost-Aware Selective AI Scoring and Sequential Human Escalation*, arXiv:2609.28859v1 (2026).

### 6.1 SCALE model and relevant results

SCALE studies simple hypotheses for a binary item label \(X_i\), with \(X_i\sim\mathrm{Bernoulli}(p_h)\) under \(H_h\). The AI report \(R_i\) has a finite alphabet and, in the main model, known strictly positive conditional distributions \(f_x(r)=P(R_i=r\mid X_i=x)\). A human query reveals the true label \(X_i\). The cost model charges for acquiring an item, querying the AI, and querying the human.

An important distinction is that SCALE chooses its item-pool size in advance: it is a fixed-pool design, not an adaptive stopping-time sample-size design. Within the pool, it may query AI, query a human directly, query both, or selectively escalate an AI-scored item to a human based on the realized report.

Relevant results include:
- Theorem 4.6: exact transcript-KL decomposition into direct-AI, direct-human and report-dependent escalation information;
- Lemma 4.7: the selective-escalation information frontier, expressed as a report-dependent constrained allocation;
- Theorem 5.2: finite-sample type-I/type-II feasibility of SCALE;
- Theorem 5.3: first-order cost optimality under a balanced small-error regime and explicit buffer/tuning conditions;
- Theorems 6.1 and 6.3, and Corollary 6.5: pilot-based estimation of unknown AI-output laws, conditional/unconditional validity, first-order optimality and charging the one-time paired pilot cost.

### 6.2 Overlap and distinction

SCALE already establishes that cost-aware selective verification, transcript-level KL accounting, report-dependent escalation, finite-sample error control, first-order cost optimization and pilot-cost accounting are not new general principles.

The present model differs in its statistical geometry:
1. the null is composite, \(q\geq q_0\), rather than a simple \(p=p_0\) hypothesis;
2. the target proxy channel \((f,s)\) is unknown and shared across two calibration cohorts;
3. the calibration cohorts have unknown but bounded purities \(\pi_-\) and \(\pi_+\);
4. direct adjudication is performed in the two anchor cohorts, while the target population is never directly adjudicated;
5. the two paired actions can be separately necessary because the admissible purity set includes the pure endpoints.

SCALE's pilot estimates known-form AI conditional laws using paired human labels, but it does not study this two-anchor bounded-purity identification geometry. Conversely, the current five-action model does not yet have SCALE's finite-sample policy construction or first-order achievability proof. The difference is a possible model-specific research direction, not evidence of novelty by itself.

## 7. Research decision and remaining gates

**Established under the model:** the five-action KL game is correctly expenditure-normalized; the q0=0.32 numerical candidate is reproducible; a preliminary interval-relaxation lower bound narrows the rate; each paired action is separately necessary for a uniform guarantee over the endpoint-purity parameter space; and the two paired actions together with the target proxy identify the latent parameter, including at the pure-anchor endpoints.

**Not established:** a formally verified global interval for \(\Gamma_c\); a single practical uniformly adaptive sequential policy attaining the cost rate; robustness to cohort-specific channels, within-heat dependence or sampling without replacement; operational definitions and measured costs for direct adjudication in BOF off-gas monitoring; independent BOF validation; or a defensible SCI novelty claim.

The next technical gate is to replace the floating-point interval relaxation with directed-rounding or an independently checkable global certificate, then map sensitivity over \(q_0-q\), purity widths, channel separation and cost ratios. In parallel, the industrial protocol must define the physical meaning of \(V\), the adjudication unit, and whether a shared iid channel across both anchor cohorts is defensible.

**Decision:** continue as a model-specific theoretical candidate. Do not claim a new general sequential-testing theorem, an exact \(\Gamma_c\), SCI Q2 readiness, or BOF empirical validation.

## References

1. Degenne, R., & Serré, G. (2026). *The optimal rates of sequential testing and bandit identification*. arXiv:2612.05673v1. https://arxiv.org/abs/2612.05673
2. Ham, D. W., Zhao, X., Jasin, S., & Yang, F. (2026). *Human–AI-Powered Hypothesis Testing: Cost-Aware Selective AI Scoring and Sequential Human Escalation*. arXiv:2609.28859v1. https://arxiv.org/abs/2609.28859
3. Stage 20, *Optional adjudication of imperfect anchors*. 2026-12-06_stage20_optional_adjudication_design.md.
4. Stage 22, *Five-action characteristic-cost game: numerical saddle candidate*. 2026-12-06_stage22_five_action_global_game.md.
