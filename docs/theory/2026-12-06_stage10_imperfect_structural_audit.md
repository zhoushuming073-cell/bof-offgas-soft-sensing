# Stage 10 — Imperfect structural audit: sharp identified sets and certification obstruction

Date: 2026-12-06. Status: conditional extension and synthetic falsification; no BOF evidence or novelty claim. Preserve Stage 9.

## Setup
Stage 9 observes a gold-standard binary V (1 = structural violation), paired with bounded loss difference D. Replace V by a noisy binary W. On finite support d_i, let p_i=P(D=d_i), w_i=P(W=1,D=d_i), x_i=P(V=1,D=d_i), q=sum x_i, theta=sum d_i p_i, mu0=sum d_i(p_i-x_i)/(1-q). Structural safety requires q<qmax and |mu0-m|<t, with qmax<1, t>0. m is assumed known or separately bounded. Use independent representative experimental units, not frames.

## P1: exact error-channel inversion and observational equivalence
Under W independent of D conditional on V, let sensitivity s=P(W=1|V=1) and false positive f=P(W=1|V=0), s>f. Then w_i=f p_i+(s-f)x_i, so x_i=(w_i-f p_i)/(s-f). With a=E W, b=E WD, d=E D, q=(a-f)/(s-f) and mu0=(s d-b)/(s-a) when q<1. The latter does not depend on f. Feasibility requires 0<=x_i<=p_i. If s is unknown, the derivative with respect to s is (b-a d)/(s-a)^2. Thus the range over feasible sensitivities is attained at its endpoints (when included).

Counterexample: D in {-1,1}, p=(.30,.70), w=(.19,.39), m=.48, t=.015, qmax=.70, theta=.40. For s=.99,f=.10, q=.5393258427, mu0=.4780487805 (safe). For s=.90,f=.10, q=.60, mu0=.50 (unsafe). Both have the same W,D joint distribution (.11,.19,.31,.39) in order (W=0,D=-1),(W=1,D=-1),(W=0,D=1),(W=1,D=1). Attach identical independent calibration C in both worlds. All actions observing subsets of (C,W,D) have identical distributions. By the Stage 9 transcript induction, no adaptive policy restricted to these actions can guarantee false certification <=alpha and correct certification >=1-beta when alpha+beta<1. More proxy observations cannot break this equivalence. The choice of m and t is synthetic and not physically calibrated.

## P2: sharp rectangular latent-mass bounds with differential errors
Allow f_i=P(W=1|V=0,D=d_i) in [fL,fU] and s_i=P(W=1|V=1,D=d_i) in [sL,sU], independently unrestricted by cell, with 0<=fL<=fU<sL<=sU<=1. These are externally justified pointwise envelopes, not estimates of average error rates.
Then the exact identified set for x is the product box
L_i=max(0,(w_i-fU p_i)/(sU-fU)),
U_i=min(p_i,(w_i-fL p_i)/(sL-fL)).
Incompatible data give L_i>U_i in a cell.
Proof: w_i=f_i(p_i-x_i)+s_i x_i. For fixed x_i the image of the two error intervals is the entire interval [fL(p_i-x_i)+sL x_i,fU(p_i-x_i)+sU x_i]. Solving the two inequalities gives the stated interval. Conversely any x_i in it admits f_i,s_i realizing w_i, independently per cell, hence a valid joint distribution. Zero-mass conditioning events may be assigned arbitrary channels. This establishes sharpness, not merely an outer bound.
The box is sharp for differential errors with no cross-cell restrictions; imposing common unknown s,f changes the set.

## P3: necessary and sufficient robust population certification
Let r_i=p_i-x_i. The safe condition is equivalent to all of
theta>0, sum x_i<qmax,
sum (d_i-m-t)r_i<0,
sum (m-t-d_i)r_i<0.
For negative direction use -theta>0 and unchanged structural tests. If sum U_i>=qmax, the robust certificate fails directly. Otherwise every feasible law has q<1; multiplication by 1-q preserves the signs. For any coefficient vector c,
max_x sum c_i(p_i-x_i) = sum c_i p_i - sum [c_i L_i if c_i>=0 else c_i U_i].
Thus the certificate over the entire latent fiber is exact, with strict inequalities to match the Stage 9 false set including equality. This is a decision-specific closed-form support function, not a general new partial identification theorem.

## P4: finite-sample extension
Construct simultaneous confidence regions for the 2k observed multinomial cell masses using fixed-look Hoeffding bounds with Bonferroni correction. For n iid paired draws, epsilon=sqrt(log(4k/alpha)/(2n)). Intersect with the simplex. For each feasible observed law include all latent masses satisfying the four linear inequalities 0<=x_i<=p_i and fL(p_i-x_i)+sL x_i<=w_i<=fU(p_i-x_i)+sU x_i. Maximize each of the four false-direction linear contrasts over this polytope (minimize signed theta). Only certify when all are strictly safe; if the set is empty, abstain and flag model/data incompatibility. On simultaneous coverage the true law is in the polytope provided the envelope is correct. Thus false-certificate probability <=alpha, jointly for either sign because the same region is used. If m is separately estimated, use a simultaneous interval and its upper endpoint for the lower-mu contrast and lower endpoint for the upper-mu contrast. If error bounds are learned from independent representative gold-standard data, allocate an additional error budget to simultaneous envelope coverage; average error rates do not justify cellwise envelopes. This is a proof of validity, not a power/optimality claim or a numerical implementation of the general polytope procedure.

For the special nondifferential channel model with known m, one can instead use one-sided Hoeffding on the expectations of D, f+qmax(s-f)-W, sD-WD-(m-t)(s-W), (m+t)(s-W)-sD+WD. Requiring positive simultaneous lower bounds at all corners of an externally supplied rectangle for s,f is sufficient since the contrasts are affine in the rates. Require s>f, qmax<1. This conservative positive-direction fixed-look procedure is implemented in the accompanying script, NOT P4's full LP confidence set. Negative direction is analogous; use a joint error budget if testing both.

## Numerical falsification
Seed 20261206: 300 random finite-support distributions, three random linear objectives each, compared closed-form sharp box extrema to independent original latent-cell LP; max absolute error 2.22e-16 (900 objectives).
For the safe channel (.99,.10), allow differential rate deviations of e about nominal, clipped at 1. Exact maximum scaled lower-side violation crosses zero at e=.00657248157; upper-side at .00866583541. At e=.005 the entire box is safe; at e=.01 it is not. This is a synthetic sensitivity threshold.
Seed 20261207, 10,000 multinomial replicates at each fixed sample size, alpha=.05, same observed law in both latent worlds. Positive certificates at n=10,000 and 100,000: zero for all four methods. At n=1,000,000: naive treating W as exact V 9984/10000; known safe channel 10000/10000; known unsafe channel 0/10000; robust rectangle s in [.9,.99], f=.1: 0/10000. The naive certificates are false in the unsafe latent world. Known-channel tests are valid only if their channel assumptions hold. This stress test intentionally uses a narrow safety tolerance and extreme sample sizes; not a BOF budget recommendation, not independent proof of uniform validity.

## Literature and next gate
Molinari (2008), Partial identification of probability distributions with misclassified data, Journal of Econometrics 144:81–117, https://www.sciencedirect.com/science/article/pii/S0304407607002564, already develops identification with misclassification matrices; basic inversion and bounds must NOT be claimed as new general theory. Controlled sensing: https://arxiv.org/abs/1205.0858 ; composite controlled sensing: https://doi.org/10.1080/07474946.2021.1912525 ; PEAK: https://proceedings.mlr.press/v235/cho24a.html ; data fusion: https://arxiv.org/abs/2502.05319. Potential incremental contribution would require a demonstrably distinct decision-specific cost/power frontier for proxy and gold-standard acquisition, with independently defensible calibration, compared on the same objective to established methods.
Stage 9 also needs a correction: V-only is NOT generically redundant merely because every paired action returns V; a cheaper V-only action can reduce optimum cost when violation-rate alternatives bind. Establish redundancy via information-per-cost dominance or a solved LP, not pairing alone.
Decision: revise and continue; do not submit or present synthetic costs or thresholds as industrial evidence. Actual gold-standard V definition, audit channel, rates and costs remain unverified. No change to old competition repository.
