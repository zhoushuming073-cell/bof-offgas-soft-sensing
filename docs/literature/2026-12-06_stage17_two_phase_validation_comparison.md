# Stage 18 — Audit of the nonparametric two-phase allocation against latent-class and validation-design literature

**Date:** 2026-12-06  
**Status:** theorem-to-theorem comparison of Stage 16–17 with Salim–Welsh (2009) and Amorim et al. (2021). No BOF validation and no new general allocation theorem claimed.

## Executive decision

The Stage 17 capped square-root propensity is a cost-adjusted Neyman allocation. Its derivation is correct under the stated local model, but the functional form is not a new sampling principle. Stage 16's Schur-complement profile information is the efficient Fisher information for prevalence after eliminating the sensitivity/specificity nuisance parameters. The \(\kappa^{-2}\Delta^{-2}\) cost scaling is the expected local testing analogue of a variance bound.

Salim & Welsh (2009) already study two-phase prevalence sampling without a gold-standard test, using random-effects latent-class models to handle dependent diagnostic errors. Amorim et al. (2021) already derive optimal and nearly optimal continuous-covariate validation designs under measurement error, with influence-function-based allocation and Neyman-type formulas.

The remaining possible contribution is not the square-root rule. It is the combination of a decision-specific, one-sided sequential safety certificate; a weakly informative reference channel; explicit calibration nuisance parameters; and a heat-level/temporally dependent industrial acquisition architecture. That contribution is not established by the current synthetic calculations and remains blocked by the available BOF labels and metadata.

---

## 1. Stage 17 objective is a cost-adjusted Neyman allocation

Stage 17 derives the target-stream local variance factor
\[
V(r)=\int\frac{w(x)}{r(x)}P_X(dx),
\qquad w(x)=h(x)\{1-h(x)\},
\]
and the per-target-unit cost
\[
C_T(r)=c_0+\int c_G(x)r(x)P_X(dx).
\]
The target component of the local total-cost frontier is proportional to
\[
\sqrt{C_T(r)V(r)}.
\]
Thus the propensity problem is
\[
\min_{0<r\le1}
\left(c_0+\int c_G r\,dP_X\right)
\left(\int\frac{w}{r}\,dP_X\right).
\tag{18.1}
\]

For a fixed available target budget B, the equivalent problem is
\[
\min_{0<r\le1}\int\frac{w(x)}{r(x)}dP_X
\quad\text{subject to}\quad
\int c_G(x)r(x)dP_X\le B-c_0.
\tag{18.2}
\]
The Lagrangian is
\[
\mathcal L(r,\lambda)=
\int\left\{\frac{w(x)}{r(x)}+\lambda c_G(x)r(x)\right\}dP_X
-\lambda(B-c_0).
\]
Pointwise differentiation gives
\[
-\frac{w(x)}{r(x)^2}+\lambda c_G(x)=0.
\]
After imposing \(r\le1\),
\[
\boxed{
r^*(x)=\min\left\{1,\tau\sqrt{\frac{w(x)}{c_G(x)}}\right\}.
}
\tag{18.3}
\]
This is precisely the continuous, cost-adjusted, capped Neyman allocation. The Stage 17 scalar equation determines the multiplier \(\tau\) jointly with the total-cost/variance product. The anchor allocation
\[
n_-\propto\sqrt{A_-/c_-},\qquad
n_+\propto\sqrt{A_+/c_+}
\]
is the same square-root cost-variance allocation across independent streams.

**Verdict:** the variational proof is useful and transparent, but the square-root form is a direct consequence of minimizing an inverse-propensity variance under a linear cost constraint. It should not be presented as a new general allocation law.

---

## 2. Salim & Welsh (2009): two-phase prevalence design without a gold standard

**Reference:** A. Salim & A. H. Welsh, “Designing 2-Phase Prevalence Studies in the Absence of a ‘Gold Standard’ Test,” *American Journal of Epidemiology*, 170(3) (2009), 369–378. DOI: [10.1093/aje/kwp122](https://doi.org/10.1093/aje/kwp122). [Full manuscript](https://citeseerx.ist.psu.edu/document?doi=6a7991e9cbe7226a67a6bacb6b45f12c5649ae9c&repid=rep1&type=pdf).

### Model and design

- Phase I applies M binary, imperfect diagnostic tests to all n subjects.
- The latent disease state is unobserved; prevalence and each test's sensitivity/specificity are estimated jointly by latent-class analysis.
- The phase-II sample is selected from the \(2^M\) possible phase-I outcome classes.
- A further imperfect test W is applied to the selected subjects; it is not assumed to be a gold standard.
- A random-effects latent-class model allows test errors to be dependent through subject-specific effects.
- The phase-I sample size and total phase-II sampling fraction are fixed.
- The design objective is to minimize the asymptotic variance of the prevalence estimator, equivalently maximize its Fisher information under the phase-II sample-size constraint.

The paper parameterizes phase-II sampling fractions \(p_k\) by phase-I outcome class and studies a quasi-optimal hybrid between random and balanced sampling. It explicitly notes that a pilot sample may be needed to estimate the latent-class parameters before choosing the phase-II design.

### Relation to Stage 16–17

Both approaches address latent prevalence with imperfect tests and a two-phase acquisition design. Salim–Welsh is actually closer to a **no-gold-standard** setting than Stage 16–17, because its phase-II test is also imperfect and the random-effects latent-class model handles conditional dependence.

The differences are material:

1. Salim–Welsh targets estimator precision for prevalence; Stage 16–17 target a one-sided false-certificate probability and a local sample-cost frontier.
2. Salim–Welsh uses multiple imperfect phase-I tests and a further imperfect phase-II test; Stage 16–17 use one imperfect reference channel plus independently known-status positive and negative anchors.
3. Salim–Welsh fixes phase-I n and total phase-II sample fraction; Stage 16–17 jointly price target acquisition and anchor streams and let the total sample size grow with \(\log(1/\alpha)\).
4. Salim–Welsh models correlated diagnostic errors through random effects; Stage 16–17 assume a correctly specified Bernoulli reference channel and independent representative anchors.

**Novelty consequence:** “two-phase prevalence estimation without a gold standard” is already established. A new paper cannot claim that general problem as its contribution. The sequential certification objective and explicit calibration-cost frontier are differences, but their value must be demonstrated against a matched sequential or confidence-sequence baseline.

---

## 3. Amorim et al. (2021): optimal two-phase validation under measurement error

**Reference:** G. Amorim, R. Tao, S. Lotspeich, P. A. Shaw, T. Lumley & B. E. Shepherd, “Two-Phase Sampling Designs for Data Validation in Settings with Covariate Measurement Error and Continuous Outcome,” *Journal of the Royal Statistical Society: Series A*, 184(4) (2021), 1368–1389. DOI: [10.1111/rssa.12689](https://doi.org/10.1111/rssa.12689). [Publisher record](https://academic.oup.com/jrsssa/article/184/4/1368/7068831).

### Model and objective

- Phase I observes error-prone covariates, a continuous outcome and other inexpensive covariates for all subjects.
- Phase II validates a subsample to obtain accurate covariates.
- The authors compare model-based and design-based estimators.
- Sampling can depend on phase-I information.
- The target is the efficiency of regression-parameter estimators, measured through asymptotic variance.
- For a stratified design-based estimator, the optimal stratum allocation has the form
  \[
  \frac{n_k}{n}
  =
  \frac{N_k s_k}{\sum_jN_j s_j},
  \]
  where \(s_k\) is the standard deviation of the relevant influence-function component in stratum k.
- The paper explicitly relates this to Neyman allocation and discusses how the optimal design depends on the estimator and the phase-I information.

### Relation to Stage 17

Stage 17's \(w(x)=h(x)\{1-h(x)\}\) is the Bernoulli conditional variance entering the inverse-propensity variance. The cost-adjusted rule \(r^*(x)\propto\sqrt{w(x)/c_G(x)}\), capped at one, is a continuous analogue of the same influence-function/Neyman allocation logic.

The differences are:

1. Amorim targets regression-coefficient efficiency under classical covariate measurement error; Stage 17 targets a latent prevalence/safety functional.
2. Amorim's phase-II sample provides validation of true covariates; Stage 17's reference measurement is itself imperfect and requires sensitivity/specificity calibration.
3. Amorim's objective is a fixed-sample asymptotic variance criterion; Stage 17 converts local information into a sequential \(\log(1/\alpha)\) certification-cost coefficient.
4. Stage 17 includes two separately priced anchor streams and weak-identification scaling in \(\kappa=s-f\).

**Novelty consequence:** the square-root propensity and the use of a phase-I proxy to target phase-II validation are not new. The candidate increment is the specific local decision-certification functional and its calibration nuisance structure, not the allocation form.

---

## 4. Reinterpretation of Stage 16–17 as efficient-information calculations

### Stage 16

The one-stratum profile-KL result
\[
I_{\rm loc}
=
\frac{\kappa^2\Delta^2}
{2\{A_T/n_T+A_-/n_-+A_+/n_+\}}\{1+o(1)\}
\]
is the local quadratic KL after profiling out f and s. Its denominator is the corresponding nuisance-adjusted asymptotic variance factor. The Schur complement is the standard efficient-information operation.

The \(\kappa^{-2}\Delta^{-2}\) sample-cost scaling is therefore expected: weak separation of the imperfect reference channel makes latent prevalence harder to recover, and a smaller safety margin requires more information.

### Stage 17

The unrestricted \(\eta(x)\) perturbation yields
\[
V(r)=\int w(x)/r(x)\,dP_X(x).
\]
The exact blind-region counterexample is a positivity/coverage obstruction: if a positive-mass region is never verified, the latent risk can move inside it without changing the observed-data law.

Both facts are important for correct modeling. Neither is, by itself, a new general statistical principle. The nonparametric coverage condition is the missing-data positivity requirement in a decision-specific latent-risk setting.

---

## 5. What remains potentially distinctive

The remaining candidate is a **sequential, one-sided, decision-focused certification problem** with all of the following present simultaneously:

- a latent binary risk \(V\);
- a continuous cheap proxy X observed on every target unit;
- an imperfect reference G selected after X;
- unknown sensitivity and specificity;
- independently sampled positive/negative calibration streams;
- a risk threshold q0 and a false-safe certification constraint;
- a total-cost objective with a high-confidence asymptotic regime;
- heat-level dependence or process drift in the industrial application.

The first six items are represented in the Stage 14–17 model, but the last item is not yet adequately modeled or empirically supported. The current local theory assumes independent representative target and anchor samples and known P_X. The BOF archive has only ten heats, strong within-heat serial dependence, no explicit timestamp or sampling interval, and no validated positive/negative structural-status anchors.

The potential contribution therefore remains conditional. It is not enough to place “sequential” in front of a Neyman allocation; the paper must establish a genuinely different decision-theoretic guarantee or a physically grounded industrial result.

---

## 6. Immediate research action

The next step should follow the actual BOF observation architecture rather than add another abstract theorem:

1. Define the cheap proxy W from the spectral/process variables without using the held-out CO outcome or future heat information.
2. Keep the sampling unit at the heat level. Rows within a heat are highly dependent and cannot be counted as independent replications.
3. Determine whether the narrow, directly observable ADC-saturation flag \(V_{\rm sat}\) is the scientific target, or merely a sensor-quality proxy. Do not rename it “structural failure.”
4. Specify a defensible calibration observable C and its physical measurement equation. CO2 or cumulative oxygen consumption cannot be treated as a same-scale calibration reference without validation.
5. Re-derive the local information and optimal phase-II propensity conditional on W and heat-level design, then compare against Amorim's model-based/design-based validation designs and Salim–Welsh's latent-class design under matched estimands and budgets.
6. If no validated anchors, C equation, or independent heats are available, stop the broad certification claim and report the identifiability/data limitation.

The existing BOF audit establishes ten historical heats, not ten independent external validation campaigns. It reports 13,589 highly autocorrelated rows, two different wavelength grids, ambiguous physical units/timestamps, and no gold-standard structural-failure label. A narrow \(V_{\rm sat}\) flag is observable from ADC clipping, but it is not a general structural-failure label. These constraints govern what can be claimed.

**Decision:** retain Stage 16–17 as conditional local theory; do not claim a new general Neyman/two-phase allocation theorem. The next meaningful advance is a heat-level, proxy-conditioned, physically validated design—or a decision to narrow/stop if the required labels and independent heats cannot be obtained.

## References

1. Salim, A., & Welsh, A. H. (2009). Designing 2-phase prevalence studies in the absence of a “gold standard” test. *American Journal of Epidemiology*, 170(3), 369–378. https://doi.org/10.1093/aje/kwp122
2. Amorim, G., Tao, R., Lotspeich, S., Shaw, P. A., Lumley, T., & Shepherd, B. E. (2021). Two-phase sampling designs for data validation in settings with covariate measurement error and continuous outcome. *Journal of the Royal Statistical Society: Series A*, 184(4), 1368–1389. https://doi.org/10.1111/rssa.12689
3. Collins, J., & Huynh, M. (2014). Estimation of diagnostic test accuracy without full verification: A review of latent class methods. *Statistics in Medicine*, 33(24), 4141–4169. https://doi.org/10.1002/sim.6218
