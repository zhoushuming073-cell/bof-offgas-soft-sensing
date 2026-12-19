# Cover Letter

[Date]

Professor Kamran Paynabar  
Editor-in-Chief, *Technometrics*  
American Statistical Association and American Society for Quality

Dear Professor Paynabar,

We are pleased to submit our manuscript entitled **"Sharp Design-Based Breach Risk for Adaptive Rank-Capped Calibration on Finite Panels"** for consideration as a regular research article in *Technometrics*.

In physical, chemical, and environmental monitoring networks, engineers frequently combine a routine baseline predictor with an auxiliary sensor stream across a fixed finite panel of monitoring periods, experimental runs, or industrial batches. Because certified reference measurements are expensive, calibration is typically performed on a small without-replacement subset of *k* labeled units to choose a global mixing weight applied to the remaining *n* − *k* units. Under distribution shift or sensor drift, capping the fitted weight conservatively protects against widespread accuracy degradation, whereas relaxing the cap adaptively when most sampled units oppose the auxiliary stream avoids severe near-zero weight shrinkage—at the cost of coupling the active order-statistic rank with whether the fitted minimax-regret estimator reaches the cap.

Existing distribution-free order-statistic laws and projective-boundary scenario frameworks do not capture this coupling. Our manuscript develops an exact finite-population design-based risk theory with four main components:

1. **Simultaneous realizability and boundary obstruction:** We prove that a single real-valued reference vector, holding all paired prediction streams fixed, simultaneously achieves an exact joint rank-and-sign criterion across every draw, rank table, and breach threshold at any fixed positive tolerance (Theorem 1), and construct explicit six-unit counterexamples showing that both all-adverse shutdown and adaptive rank escalation violate projective common-boundary retention.
2. **Exact risk computation and minimum relaxation penalty:** We establish an exact common-order dynamic program requiring *O*(*n*² + *n* *k*³) operations per fixed *d* and at most *O*(*n*³ *k*²) across all *d* per tail (Theorem 2), a short-window univariate integer polynomial reduction scaling logarithmically in panel size for fixed *k* (Proposition 1), and a closed-form formula for the minimum worst-case risk increase incurred by any positive nondecreasing rank relaxation (Theorem 3).
3. **Zero-tolerance noncommutation and bounded-range phase diagram:** We derive exact closed-form expressions for three noncommuting zero-tolerance envelopes (Proposition 2) and prove a four-regime phase diagram under bounded parallel residual-slope ratios (Theorem 4), exposing a nonmonotonic traversal of worst-case risk as the relative tolerance varies (Corollary 1).
4. **Sampling design and cross-network empirical audit:** We prove minimax optimality of uniform sampling (Proposition 3), quantify how two-per-half chronological stratification sharply inflates adaptive risk while leaving fixed rank one stable, and evaluate the methodology across four public environmental and laboratory sensor benchmarks plus an archived basic oxygen furnace dual-gas replay, verified without floating-point rounding error using exact rational-radical arithmetic.

This work aligns closely with *Technometrics*'s focus on statistical methodology motivated by the physical, chemical, and engineering sciences: it develops exact, distribution-free finite-population risk bounds grounded in sensor calibration transfer and quality auditing, establishes mathematical boundaries on when adaptive calibration helps or harms, and provides a self-contained, offline-reproducible code and frozen-moment package.

We confirm that this manuscript is original, has not been published elsewhere, and is not under consideration by another journal. All authors have approved the manuscript for submission. In accordance with *Technometrics*'s double-anonymized peer-review policy, the main manuscript, Online Supplementary Material, and reproducible code archive contain no author-identifying information; full author details are supplied exclusively on the separate Title Page. The authors report no competing interests, and a concise Generative AI Use Disclosure is provided in the Disclosure Statement in accordance with Taylor & Francis policy.

Thank you for your consideration. We look forward to your editorial evaluation of our manuscript.

Sincerely,

**[Corresponding Author Full Name]**  
[Title / Position]  
[Department and Institution]  
[Mailing Address]  
Email: `[corresponding.author@institution.edu]`  
ORCID: `[0000-0000-0000-0000]`
