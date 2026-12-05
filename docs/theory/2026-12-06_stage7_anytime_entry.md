# Stage 7 entry note — Anytime decision-relevant certification with shared evidence

Date: 2026-12-06. Preliminary next-stage result, AFTER Stage 6 checkpoint 08181a5ce182b20378618c4bb4f9db96673adf03 was committed and read back. No simulation, empirical cost comparison or new optimality claim in this entry.

## Model
Retain Stage 6 broad P=[eps,1-eps]^K, fixed predictors and weights, known c_j, independent representative Bernoulli(p_j) draws, predictable stratum actions (possibly randomized using past observations), fixed H_s=R_s union A_s. All acquired observations, including pilot and random audit labels, can be reused. The known broad restrictions, not the nominal structure, are needed for validity. For bounded observations use independent Bernoulli randomization; no full-observation efficiency claim.

## S7-P1 — A common anytime-valid confidence process
After t labels let n_j(t) be counts and k_j(t) successes. For q in P write
L_t(q)=product q_j^k_j (1-q_j)^(n_j-k_j).
Predictable action probabilities cancel in likelihood ratios (independent policy randomization can be conditioned on or included). Use independent Uniform[0,1] prior on candidate Bernoulli parameters v (a mixture for testing, NOT a substantive prior assumption about the true p):
MIX_t=integral L_t(v) dv=product Beta(k_j+1,n_j-k_j+1).
For each fixed q in P, M_t(q)=MIX_t/L_t(q) is a nonnegative q-martingale with initial value 1. Indeed, for each v the predictable selected-observation likelihood ratio has conditional expectation one under q; integrate using Tonelli. This is valid with adaptive stratum selection, arbitrary stopping, and reuse of calibration/audit observations. No conditioning on post-selection counts is required.

Define the common confidence set C_t(alpha)={q in P:M_t(q)<1/alpha}. Ville yields P_p(p in C_t for all t)>=1-alpha. Define directional evidence
E_s(t)=inf_{q in H_s} M_t(q)=MIX_t/sup_{q in H_s} L_t(q).
For nonempty compact H_s, reject null and certify s at E_s>=1/alpha, equivalently C_t intersect H_s empty. If C_t is empty, explicitly abstain; if two directions ever qualify, abstain. Empty H_s can be excluded without labels. E_s is not claimed to be a martingale/e-process in the supermartingale sense; it is pointwise dominated by M_t(p) for every p in H_s. For a true p, every false certificate (either direction, at any time) implies M_t(p)>=1/alpha, so the probability of ANY false certificate is <=alpha. No alpha/2 split needed for the two directions because the same mixture and confidence set are used. A capped policy abstains if no certificate by the cap. No finite-cap power guarantee yet.

## Computable criterion and finite-sample correction
Let phat_j=k_j/n_j when n_j>0 (arbitrary at n_j=0). Let Lmax_t=max over [0,1]^K L_t(v), and T_s(t)=inf_{q in H_s} sum n_j kl(phat_j,q_j). Then
log E_s=T_s-R_t,
R_t=log(Lmax_t/MIX_t)
   =sum log[(n_j+1) BinomialPMF(k_j;n_j,phat_j)].
Use 0*log(0)=0 and R contribution 0 for n=0. Beta integral identity gives this equality; each binomial probability is <=1, so R_t<=sum log(n_j+1). R_t>=0 since mixture <=maximum. Thus T_s>=log(1/alpha)+sum log(n_j+1) is a conservative sufficient anytime condition, while T_s>=log(1/alpha)+R_t is exact for this shared confidence process (subject to abstention if empty confidence set). Same halfspace decomposition as Stage 6 computes T_s; empirical means may lie outside P, so the KL projection must clip its unconstrained minimizer to P and handle zero counts. The Stage 6 solver as written assumes interior design means; do not reuse it unmodified for arbitrary empirical means.

## Forced random audits and eventual correct certification
At draw t choose a predictable design q_opt,t and mix it with uniform independent exploration at rate eta_t=t^(-a), 0<a<1. Independent exploration coins ensure each stratum receives order t^(1-a) audit observations almost surely: expected count in stratum j is (1/K)sum eta_t ~ t^(1-a)/[K(1-a)], and Chernoff plus Borel-Cantelli controls relative deviations. Other acquisitions only add counts. The within-stratum empirical means converge almost surely by the independent stream strong law; sample-dependent counts tend to infinity. If p is strictly safe for s (p outside closed H_s), compact separation and uniform KL continuity give inf_{q in H_s} sum_j kl(phat_j,q_j) bounded below by a strictly positive constant eventually. Hence T_s(t)>=const min_j n_j(t) grows faster than R_t=O(K log t), so E_s eventually crosses threshold almost surely on the un-stopped observation path. On the simultaneous confidence event no false direction qualifies, the confidence set is nonempty, and the correct certificate occurs in finite time. Thus for strictly safe p eventual correct certification has probability >=1-alpha. For unsafe/gap p no uniform termination or power is asserted without a cap. Random audits alone do not give a useful finite-budget power guarantee. The acquisition law q_opt,t may use pilot estimates and numerical KL designs, but asymptotic expected cost optimality for this fully sequential implementation requires separate tracking and tail arguments.

## Research gate
This is a standard mixture-likelihood confidence-sequence construction specialized to the Stage 6 decision nulls, not an original sequential testing theorem. Compare with PEAK and existing confidence sequences on identical decision objectives, alpha, cap, independent sampling assumptions and physical tolerances. Next implement the clipped empirical KL solver, run finite-budget power/error/cost stress experiments including correlated blocks and wrong nominal structure, and test the gain from using all labels without sample splitting. No real BOF data processed; no physical safety or future drift guarantee.
