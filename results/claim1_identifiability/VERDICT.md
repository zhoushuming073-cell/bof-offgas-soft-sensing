# Claim 1 independent verification — 2026-12-03

## Decision
Conditional structural non-identifiability: PASS (proof + fresh synthetic counterexample).
Universal claim "absence of duct flow and mouth gas measurement alone implies non-identifiability": FAIL as stated, because a known sufficiently restrictive reaction model or informative independent proxy may identify the delay.
Actual ten-heat CCF/phase-adjustment replay and V1.1 saturation audit: BLOCKED, raw archive is Git LFS only; this session cannot retrieve binary or use networked local Git.
Novelty as general theorem: not established (see literature 41–44, 50). Domain-specific methodological contribution: candidate only.

## Proof and assumptions
Let G(t) = integral K(u) x(t-tau-u) du, fixed time-invariant convolution kernel, tau >= 0. Let tau_c=tau+c and x_c(s)=x(s+c). Then K*x_c(t-tau_c)=K*x(t-tau). The proof requires at least two admissible pairs: nonnegative delays, compatible input histories, preserved positivity/support and compatibility with every observed auxiliary channel. Nonnegativity alone is translation invariant; known onset, fixed boundary conditions, a known response law x=F(q), or a calibrated independent upstream proxy may restrict or eliminate the symmetry. Joint two-gas model with a shared delay does not by itself eliminate a common shift. If noise law is unchanged, the observational distribution is also unchanged. The proof does not apply automatically to arbitrary time-varying kernels.

For two indistinguishable parameter points tau1 and tau2, any estimator T based on the observed data has E|T-tau1|+E|T-tau2| >= |tau1-tau2|. Thus the worst of the two mean absolute errors is at least half the gap, independent of sample count or SNR. This is an elementary two-point lower bound, not a new general identification result.

## Fresh synthetic test
See verify_claim1.cjs and independent_simulation.json. Two causal positive latent responses with reaction delays 32 s and 12 s and pure transport delays 8 s and 28 s; common three-tap causal mixing kernel [0.25, 0.5, 0.25]. Both have 40 s total pure delay + one sample kernel centroid. Oxygen proxy is positive bounded AR(1)-transformed signal, same under both worlds; optical proxy can be taken as that same signal (not a calibrated upstream gas measurement). Noisy analyzer data use identical additive noise. Fixed CCF support [100,500), 0..80 s lag search. 200 panels per SNR amplitude ratio, seed 20261202. Pre-specified demonstration, not an industrial generative model. No comparison to actual plant time or novel general algorithm. Estimating lag to x1 rather than oxygen provides an illustrative upstream anchor benchmark, still includes kernel delay.

## Historical evidence audit (not freshly reproduced)
Frozen Q2.3 source report says 4200 circular-shift panels are conditional negative controls, not formal p-values; 2400 half-synthetic panels inject constant delays into detrended 2 s signals with empirical noise from other heats, not raw-meter end-to-end simulation. At SNR .15/.5/1 historic CO delay MAE 28.23/19.20/11.93 s; CO2 26.83/16.96/10.25 s. These support estimator sensitivity, not structural non-identifiability on their own. Stage adjustment intervals overlap zero and cannot demonstrate absence of a negative causal flow-delay effect. Full real-data replay and H2/phase checks remain outstanding.

## Correction to proposed claim
Do not say all literature treats CCF as physical delay. Distinguish empirical effective lag, analyzer forecast horizon, and physical transport delay. A fixed forecast horizon is defensible for evaluation but does not prove the physical delay or certify online timestamp semantics.
