# Literature comparison — five-action bounded-purity certification, Degenne–Serré and SCALE

**Date:** 2026-12-06

## 1. Degenne–Serré (2026), Theorem 6.9

Primary source: https://arxiv.org/abs/2612.05673

Theorem 6.9 studies a fixed instance \(\mu\) against a nonempty composite null \(\Lambda\), assuming \(0<D^\star<\infty\). A level-\(\delta\) test satisfies
\[
\mathbb P_\lambda(\tau<\infty)\le\delta
\quad \forall\lambda\in\Lambda,
\]
and the theorem states
\[
\inf_{\text{level-}\delta\text{ tests}}
\mathbb E_\mu[\tau]
=(1+o(1))\frac{\log(1/\delta)}{D^\star}.
\]

Theorem 4.5 establishes \(d_\star(Q,\mathcal P)=\mathrm{KL}_{\inf}(Q,\mathcal P)\) on any finite alphabet. Definition 6.1 and Proposition 6.2 express \(D^\star\) as the best rate over fixed block designs. For the five-action model, every action alphabet is finite (2 or 4 outcomes), and a block with \(r_a\) observations from action a has divergence
\[
\inf_{\theta'\in\Theta_0}\sum_a r_a
D_{\rm KL}(P_\theta^a\Vert P_{\theta'}^a).
\]

For fixed positive action costs \(c_a\), dividing block information by block cost \(\sum_a c_ar_a\) gives the cost-weighted rate
\[
\Gamma_c(\theta)=
\sup_{r\in\mathbb N^5\setminus\{0\}}
\frac{\inf_{\theta'\in\Theta_0}\sum_a r_aD_{\rm KL}(P_\theta^a\Vert P_{\theta'}^a)}
{\sum_a c_ar_a}.
\]
This is a direct fixed-block cost normalization of their finite-action result, not a new information-theoretic principle.

Theorem 6.3 supplies the adaptive-sampling Wald lower bound. Theorem 6.9 supplies first-order attainability for a one-sided level test. It does not itself provide a finite-sample two-sided test with a prescribed type-II error uniformly over the safe composite set.

Theorem 6.10 and Corollary 6.13 go further: for countably many answers, a single algorithm can attain the rate wherever the relevant experts determine it; for dominated models on countably generated spaces, existence holds at every instance with positive rate. The five-action observation alphabets are finite and hence dominated by counting measure. However, Degenne–Serré explicitly note that the experts and resulting dominated-model algorithm are not constructed explicitly. The generic existence theorem therefore blocks a novelty claim for asymptotic attainability, while leaving room for a practical model-specific construction.

## 2. SCALE (Ham et al., 2026)

Primary source: https://arxiv.org/abs/2609.28859

SCALE considers a single population with binary hidden labels and simple hypotheses \(p=p_0\) versus \(p=p_1\). A finite-alphabet AI report has a class-conditional channel. On a fixed pool of items, the policy can query a human directly, query AI only, or query AI and selectively escalate the same item to a human after observing the AI report.

- Theorem 5.2 proves finite-sample type-I and type-II feasibility using sequential likelihood-ratio boundaries and a precommitted fallback test.
- Theorem 5.3 proves first-order cost optimality under a balanced logarithmic error regime and explicit buffer/boundary tuning.
- Theorem 6.1 and Corollary 6.2 provide pilot-conditional and unconditional validity for an unknown AI channel.
- Theorem 6.3 proves first-order optimality with a sufficiently informative paired pilot.

The overlap is substantial at the architectural level: both combine noisy proxy information with costly ground-truth adjudication and optimize sequential acquisition cost. We must not claim novelty for generic selective verification, cost-aware action allocation or sequential stopping.

The structural distinction is that the BOF model has three populations, two imperfect anchor cohorts with bounded latent prevalences, a common unknown sensitivity/specificity channel, and a composite one-sided prevalence threshold. Its paired actions sample \((V,G)\) in two distinct calibration populations; they are not SCALE's report-contingent escalation of the same item.

The defensible candidate contribution is therefore the endpoint-purity-dependent two-anchor identification geometry and its global information-cost implications. It still requires comparison with imperfect-reference-test and multi-population latent-class literature before any originality claim.

## 3. Research implication

The generic rate and sequential attainability are prior art. The next theorem should not reprove them. It should construct an explicit e-process or generalized likelihood-ratio procedure for the bounded-purity five-action null, prove finite-sample false-safe control, and show how its cost approaches the computed \(\Gamma_c\) benchmark. The numerical \(\Gamma_c\) also needs a certified global-optimization bound.
