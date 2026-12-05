# Stage 2 — Minimax supervision complexity and structural-threshold sampling

**Date:** 2026-12-06  
**Status:** Formal working note. Theorems T5–T8 are proved under the assumptions stated below. The results are conditional; originality against the full literature and applicability to BOF data remain unverified.

## Abstract

This stage studies the label-acquisition cost required to determine whether a fixed multimodal predictor improves or worsens target-device prediction risk. Starting from the sharp, stratum-wise risk bounds in Stage 1, it derives (i) an information-theoretic lower bound for every sequential certification policy, (ii) an exact threshold solution for a fixed-budget Hoeffding upper bound, and (iii) matching minimax rates and an asymptotically leading-constant optimal sequential test in a centered bounded-observation submodel.

The central threshold is the unique solution of
\[
F(t^*)=\sum_{j=1}^K \pi_jr_j\min(s_j/r_j,t^*)=\gamma.
\]
It induces a sampling set \(S^*=\{j:s_j/r_j\ge t^*\}\), with labels allocated in proportion to \(\pi_jr_j\) within that set. This is a result about a specified separated binary testing problem, not yet an anytime-valid three-way industrial certification procedure.

## 1. Estimand, strata, and assumptions

Two predictors are frozen before certification:
\[
p_0(W)=f_0(X),\qquad p_1(W)=f_1(X,Z).
\]
Under squared loss define the paired loss difference
\[
D=(Y-p_0)^2-(Y-p_1)^2.
\]
The target-device risk increment is
\[
\Delta=\mathbb E_T[D].
\]
For a prespecified partition \(H_1,\ldots,H_K\), let
\[
\pi_j=P_T(W\in H_j)>0,\quad \sum_j\pi_j=1,\quad
\theta_j=\mathbb E_T[D\mid W\in H_j],
\]
so \(\Delta=\sum_j\pi_j\theta_j\).

Assume:
- **A1 (frozen predictors):** both predictors and the strata are fixed independently of the certification labels.
- **A2 (known target masses):** \(\pi_j\) are known. Estimating them requires an additional uncertainty budget and is outside the core theorem.
- **A3 (representative labels):** whenever stratum \(j\) is selected, its next labeled observation is an independent draw from the same target conditional distribution \(P_T(\cdot\mid H_j)\). Adaptive choice of the next stratum is allowed. Correlated time windows do not satisfy this assumption.
- **A4 (valid structural mean bounds):** \(\theta_j\in[a_j,b_j]\), with midpoint \(m_j=(a_j+b_j)/2\) and radius \(s_j=(b_j-a_j)/2\).
- **A5 (known individual observation range):** every labeled \(D\) in stratum \(j\) lies in a known interval \([d_j-r_j/2,d_j+r_j/2]\), of width \(r_j>0\), with midpoint \(d_j\). This is a bound on individual observations, not merely on their conditional mean.
- **A6 (equal label costs):** each label has unit cost for T5–T8.
- **A7 (separated hypotheses):** for a fixed \(\gamma>0\), the binary task is to distinguish
\[
H_+:\Delta\ge\gamma,\qquad H_-:\Delta\le-\gamma.
\]
The parameter class must contain both hypotheses. A sufficient condition for the centered submodel below is \(0<\gamma<\sum_j\pi_js_j\).

The notation \(s_j\) is structural uncertainty in a stratum mean; \(r_j\) is the range of one observed paired loss difference. They are not interchangeable.

## 2. T5 — General sequential information lower bound

Let \(P_j,Q_j\) denote the one-label observation laws in stratum \(j\) under two admissible worlds \(P\in H_+\) and \(Q\in H_-\). Let \(N_j(\tau)\) be the number of labels collected from stratum \(j\) by a sequential policy, and \(\tau=\sum_jN_j(\tau)\).

For any policy whose probability of an incorrect sign decision is at most \(\alpha<1/2\) under every admissible law, the stopped-experiment change-of-measure inequality gives
\[
\boxed{
\sum_j \mathbb E_P[N_j(\tau)]
D_{\rm KL}(P_j\Vert Q_j)
\ge {\rm kl}(1-\alpha,\alpha)
}
\]
where
\[
{\rm kl}(1-\alpha,\alpha)
=(1-2\alpha)\log\frac{1-\alpha}{\alpha}.
\]

**Proof sketch.** The chain rule for KL divergence decomposes the information in the stopped transcript into the expected number of observations from each selected stratum times its per-observation KL divergence. Data processing from the full transcript to the final binary decision cannot increase KL. The two error constraints force the decision event to have probabilities at least \(1-\alpha\) and at most \(\alpha\) under the two worlds, giving the binary KL lower bound. Predictable adaptive sampling is allowed; absolute continuity and finite expected stopping time are assumed, with infinite cost making the result trivial.

For a policy with expected allocation proportions \(\omega_j=\mathbb E_PN_j/\mathbb E_P\tau\), define
\[
C^*(P)=
\sup_{\omega\in\mathcal S_K}
\inf_{Q\in H_-}
\sum_j\omega_jD_{\rm KL}(P_j\Vert Q_j).
\]
Then
\[
\boxed{
\mathbb E_P[\tau]\ge
\frac{{\rm kl}(1-\alpha,\alpha)}{C^*(P)}
}
\]
when \(0<C^*(P)<\infty\). This is a standard information-theoretic lower-bound template; it is not claimed as a new inequality.

## 3. T6 — Threshold-optimal fixed-budget upper bound

For a nonempty sampled-stratum set \(S\), define
\[
A(S)=\sum_{j\in S}\pi_jr_j,\qquad
B(S)=\sum_{j\notin S}\pi_js_j.
\]
For each sampled label, draw stratum \(J\in S\) independently with
\[
q_j=\frac{\pi_jr_j}{A(S)}
\]
and observe a representative \(D\) from that stratum. Set
\[
V=\frac{D-d_J}{r_J}\in[-1/2,1/2].
\]
Use the estimator
\[
\widehat\Delta_N=
\sum_{j\notin S}\pi_jm_j+
\sum_{j\in S}\pi_jd_j+
A(S)\bar V_N.
\]
Its expectation is
\[
\mathbb E[\widehat\Delta_N]
=\sum_{j\notin S}\pi_jm_j+
\sum_{j\in S}\pi_j\theta_j,
\]
so
\[
|\mathbb E[\widehat\Delta_N]-\Delta|\le B(S).
\]
Consequently, under either separated hypothesis, the sign of the estimator has error probability at most
\[
\exp\left[-2N\left(\frac{\gamma-B(S)}{A(S)}\right)^2\right],
\]
provided \(B(S)<\gamma\). A sufficient fixed budget is
\[
N(S)=\left\lceil
\frac{A(S)^2}{2[\gamma-B(S)]^2}\log\frac1\alpha
\right\rceil.
\]

The subset optimization is
\[
\max_{S:B(S)<\gamma}
\frac{\gamma-B(S)}{A(S)}.
\]
Write \(w_j=\pi_jr_j\), \(z_j=s_j/r_j\), and
\[
F(t)=\sum_jw_j\min(z_j,t).
\]
For \(0<\gamma<\sum_j\pi_js_j\), there is a unique \(t^*>0\) such that \(F(t^*)=\gamma\). For any \(S\),
\[
\gamma=F(t^*)\le t^*A(S)+B(S),
\]
hence \((\gamma-B(S))/A(S)\le t^*\). Equality is attained by
\[
\boxed{S^*=\{j:z_j\ge t^*\}}
\]
with arbitrary tie handling at \(z_j=t^*\), and \(q_j\propto\pi_jr_j\) on \(S^*\). Therefore
\[
\boxed{
N_H=
\left\lceil\frac{\log(1/\alpha)}{2(t^*)^2}\right\rceil
}
\]
is the smallest upper bound within this family of subset-plus-Hoeffding procedures. It is not, by itself, a proof of global minimax optimality.

## 4. T7 — Matching minimax lower bound in a centered submodel

Add the following restrictions:
\[
d_j=m_j,\qquad \sum_j\pi_jm_j=0,\qquad 0\le z_j\le1/4,
\]
and suppose the admissible class contains the following two-point least-favourable laws. Let
\[
v_j=\min(z_j,t^*).
\]
Under \(P^+\), observe
\[
D=m_j+r_j(B-1/2),\quad B\sim{\rm Bernoulli}(1/2+v_j);
\]
under \(P^-\), replace the Bernoulli parameter by \(1/2-v_j\). Both laws satisfy the structural mean intervals, and
\[
\Delta(P^+)=+\gamma,\qquad \Delta(P^-)=-\gamma.
\]
Their per-label divergence is
\[
D_{\rm KL}(P_j^+\Vert P_j^-)
=2v_j\log\frac{1/2+v_j}{1/2-v_j}
\le k(t^*),
\]
where
\[
k(t)=2t\log\frac{1/2+t}{1/2-t}.
\]
Combining with T5 gives, for every adaptive policy,
\[
\boxed{
N^*(\alpha,\gamma)\ge
\frac{{\rm kl}(1-\alpha,\alpha)}{k(t^*)}.
}
\]
For \(t^*\le1/4\), \(k(t^*)\le16(t^*)^2\). Together with T6, this proves
\[
\boxed{
N^*(\alpha,\gamma)=
\Theta\left(\frac{\log(1/\alpha)}{(t^*)^2}\right)
}
\]
for \(0<\alpha\le1/4\), with constants uniform over the stated centered submodel.

**Squared-loss realizability.** For \(r_j\le2\), take constant predictors within stratum
\[
p_{0j}=(1-r_j/2)/2,\qquad p_{1j}=(1+r_j/2)/2,
\]
and \(Y\sim{\rm Bernoulli}(1/2\pm v_j)\). Then \(D=r_j(Y-1/2)\), the source conditional mean can be \(1/2\), and the target conditional-mean shift is at most \(z_j\). Thus the two-point construction can be embedded in a squared-loss prediction problem. This construction assumes no additional label-side information distinguishes the two worlds.

## 5. T8 — Sequential test attaining the asymptotic leading constant

In the centered submodel, use \(S^*\) and the fixed sampling probabilities \(q_j=\pi_jr_j/A(S^*)\). Then \(V_i\in[-1/2,1/2]\) are iid and
\[
\mathbb E[V_i]\ge t^*\quad(H_+),\qquad
\mathbb E[V_i]\le-t^*\quad(H_-).
\]
Introduce independent algorithmic randomization:
\[
B_i\mid V_i\sim{\rm Bernoulli}(1/2+V_i).
\]
Then \(B_i\) are iid Bernoulli with parameter \(p\ge1/2+t^*\) under \(H_+\), and \(p\le1/2-t^*\) under \(H_-\).

Set
\[
\lambda=\log\frac{1/2+t^*}{1/2-t^*},\quad
G_n=\lambda\sum_{i=1}^n(2B_i-1),\quad
b=\log(1/\alpha),
\]
and stop at
\[
\tau=\inf\{n:|G_n|\ge b\}.
\]
Decide \(H_+\) at the upper boundary and \(H_-\) at the lower boundary.

Under \(H_+\), \(\exp(-G_n)\) is a nonnegative supermartingale because
\[
p e^{-\lambda}+(1-p)e^\lambda\le1
\quad\text{for }p\ge1/2+t^*.
\]
Ville's inequality bounds the probability of hitting the wrong boundary by \(\alpha\). The symmetric argument applies under \(H_-\).

The drift under \(H_+\) is
\[
\mu=\mathbb E[G_n-G_{n-1}]
=\lambda(2p-1)\ge k(t^*).
\]
For every \(n\), \(G_{\tau\wedge n}\le b+\lambda\). Wald's identity at the bounded stopping time gives
\[
\mu\,\mathbb E[\tau\wedge n]
=\mathbb E[G_{\tau\wedge n}]
\le b+\lambda.
\]
Monotone convergence yields
\[
\mathbb E[\tau]\le\frac{\log(1/\alpha)+\lambda}{k(t^*)}.
\]
Combining with T7:
\[
\boxed{
\frac{{\rm kl}(1-\alpha,\alpha)}{k(t^*)}
\le N^*(\alpha,\gamma)
\le
\frac{\log(1/\alpha)+\lambda}{k(t^*)}.
}
\]
For fixed feasible \(\gamma\) and \(t^*>0\),
\[
\boxed{
\lim_{\alpha\downarrow0}
\frac{N^*(\alpha,\gamma)}{\log(1/\alpha)}
=\frac1{k(t^*)}.
}
\]
This is asymptotic leading-constant optimality for the separated, centered binary model. It is not an exact finite-\(\alpha\) optimum and does not solve the honest three-way certification problem.

## 6. Honest confidence interval and the distinction from binary testing

For an arbitrary structural center, a valid fixed-look interval based on subset \(S\) is
\[
\left[
\widehat\Delta_N-B(S)-A(S)\epsilon_N,\;
\widehat\Delta_N+B(S)+A(S)\epsilon_N
\right],
\quad
\epsilon_N=\sqrt{\frac{\log(2/\alpha)}{2N}}.
\]
It covers \(\Delta\) with probability at least \(1-\alpha\). This interval is deliberately more conservative than the separated binary sign test.

To guarantee that this interval excludes zero uniformly for \(|\Delta|\ge\gamma\), the omitted structural radius must satisfy \(2B(S)<\gamma\), and it suffices to take
\[
N\ge
\left\lceil
\frac{9A(S)^2\log(2/\alpha)}
{2[\gamma-2B(S)]^2}
\right\rceil.
\]
Indeed, the worst-case lower endpoint under \(\Delta\ge\gamma\) is at least
\(\gamma-2B(S)-2A(S)\epsilon_N\), which is positive under this budget. The negative case is symmetric. This is a sufficient condition, not a matching minimax result.

The binary separated test in T6–T8 and an anytime-valid three-action policy (positive certification, negative certification, or abstention) are distinct problems. They must not be conflated.

## 7. Synthetic numerical check

Take
\[
\pi=(0.1,0.2,0.7),\quad r=(1,1,1),\quad
z=(0.2,0.01,0.005),\quad
\gamma=0.015,\quad\alpha=0.05.
\]
Then
\[
F(t)=0.1t+0.0055
\]
in the relevant segment, so \(t^*=0.095\), \(S^*=\{1\}\), \(A=0.1\), and \(B=0.0055\).

| Quantity | Value |
|---|---:|
| T7 information lower bound | 36.26 expected labels |
| T8 sequential expected-cost upper bound | 46.25 |
| T6 fixed-budget Hoeffding upper bound | 166 labels |
| Fixed-budget bound with all \(z_j=0.25\) | 6,658 labels |

These are mathematical bounds in a synthetic construction, not empirical label costs or measured sample savings.

A deterministic algebra check enumerated all nonempty subsets for 1,000 seeded random instances with \(K=2,\ldots,8\). The maximum absolute difference between exhaustive subset optimization and the threshold solution was \(3.0531\times10^{-16}\); no discrepancy exceeded \(10^{-12}\). This checks the subset identity only, not statistical coverage or BOF validity.

## 8. Scope, limitations, and next gates

The following are not established:
1. Global minimax optimality for non-centered or asymmetric structural boxes.
2. Honest three-way sequential certification with matching lower and upper bounds.
3. Validity when the source-to-target conditional-mean restriction is misspecified.
4. Validity for temporally dependent furnace heats.
5. Optimal design under unequal label costs, delayed assays, or sampling constraints.
6. Calibration of \(\eta\), \(\pi_j\), or source conditional means from actual BOF data.
7. Any causal claim that the added sensor itself creates predictive value.

The next mathematical stage should handle asymmetric one-sided structural radii, an anytime-valid three-action decision rule, sensitivity/contamination robustness, mixing-dependent confidence bounds, and cost-aware allocation. A direct equivalent in the sequential-testing or optimal-design literature would preclude claiming novelty for the corresponding result.

## 9. Related foundations (initial screening, not exhaustive novelty review)

- Kaufmann, Cappé & Garivier (2016), *On the Complexity of Best-Arm Identification*, JMLR: https://jmlr.org/papers/v17/14-301.html
- Garivier & Kaufmann (2016), *Optimal Best Arm Identification with Fixed Confidence*, COLT: https://proceedings.mlr.press/v49/garivier16a.html
- Fiez et al. (2019), *Sequential Experimental Design for Transductive Linear Bandits*, NeurIPS: https://proceedings.neurips.cc/paper/2019/hash/8ba6c657b03fc7c8dd4dff8e45defcd2-Abstract.html
- Fisch et al. (2024), *Stratified Prediction-Powered Inference*, NeurIPS: https://arxiv.org/abs/2406.04291
- Howard et al. (2021), *Time-uniform, nonparametric, nonasymptotic confidence sequences*, Annals of Statistics: https://arxiv.org/abs/1810.08240

**Research decision:** continue. T5–T8 form a coherent conditional theory package. Do not describe it as a new mathematical paradigm or submit it as an original contribution until the next-stage generalizations, literature comparison, and independent BOF validation are complete.
