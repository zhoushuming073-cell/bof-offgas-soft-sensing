# Stage 8 — finite-sample evidence efficiency and continuous KL allocation

Date: 2026-12-06. Status: synthetic exploratory validation of the existing directional certification objective; no new theorem numbering, no BOF empirical validation, and no claim of general novelty or finite-sample optimality.

## 1. Objective held fixed

Independent representative Bernoulli labels per stratum, predictable randomized allocation, unit label costs, three strata, weights (0.1,0.2,0.7), parameter box [0.05,0.95]^3, same nominal bounds and directional damage tolerance kappa=0.04 as Stage 7, global false-certification probability alpha=0.05. The safety null in each direction is the union of the existing risk halfspace and directional audit halfspaces. No change to the sign or damage requirements.

## 2. Evidence optimization

For a symmetric Beta(a,a) prior per coordinate, let M_a(t) be the integrated Bernoulli likelihood, and L_q(t) the likelihood under a fixed null q. M_a(t)/L_q(t) is a nonnegative martingale under q with predictable allocation. For a direction s, T_s = inf over H_s of sum n_j KL(phat_j,q_j); R_a = log L_MLE - log M_a. Certify if T_s >= log(1/alpha)+R_a, with a nonempty confidence set. Compare a=1 (uniform Beta) and a=1/2 (Jeffreys). In interior worlds R_a grows as (1/2) sum log n_j plus a bounded parameter-dependent term. Jeffreys is also equivalent to sequential posterior-predictive plug-in likelihood; neither prior dominates everywhere.

Targeted evidence: for each null halfspace H_m={q in P: a_m dot q<=h_m}, preselect an interior clipped prediction ptilde and the next randomized allocation r based on history before drawing J. Let qstar minimize sum r_j KL(ptilde_j,q_j) over H_m. For outcome B on J, e=(ptilde_J/qstar_J)^B*((1-ptilde_J)/(1-qstar_J))^(1-B). If ptilde is in H_m, use e=1. Otherwise for any q in H_m, conditional expectation (before J is drawn) equals 1+sum r_j (ptilde_j-qstar_j)(q_j-qstar_j)/(qstar_j*(1-qstar_j)). This is at most 1 by the convex KL projection first-order condition. The product is a nonnegative test supermartingale for that halfspace. To certify one direction require all its halfspace capital processes >=2/alpha; if the direction is false, at least one corresponding halfspace is true, so Ville's inequality gives <=alpha/2; a union bound over two directions gives alpha. No multiplicity penalty across halfspaces within a direction. If both directions cross at the same check, abstain. The proof relies on r being the actual conditional draw probabilities, set before observing J or its outcome; it does not justify reuse when selection depends on the as-yet unseen label. Oracle expected log increment for ptilde=p is the corresponding weighted KL information rate; estimating ptilde introduces learning costs. This is an application of established safe testing / reverse information projection ideas, not a claim of an original generic e-value result. See Grünwald, de Heide and Koolen, Safe Testing, JRSS B 2024, and Cho, Gan and Kallus, Peeking with PEAK, ICML 2024 (https://proceedings.mlr.press/v235/cho24a.html).

Numerical safeguard: compute Z=max(1,sup over H_m of the one-step expected factor) plus a small positive floating-point margin, then use e/Z. The supremum is a linear program over the box and a single halfspace, solved by fractional greedy allocation. This avoids overgrowth from approximate projection; floating-point computations are not formal interval arithmetic.

## 3. Continuous KL projection and allocation

For nonnegative halfspace weights and positive sampling weights, the KKT minimizer is q_j=2*p_j/(1+v_j+sqrt((1-v_j)^2+4*v_j*(1-p_j))) clipped to P, v_j=lambda*a_j/r_j. Bisection solves the scalar multiplier condition. Zero-weight coordinates use box endpoints as appropriate. For mixture stopping, the continuous Lagrange dual supplies a lower bound, not merely a feasible primal value; a numerical margin is subtracted. The min of lower bounds over null halfspaces lower-bounds the union projection.

For sampling, maximize the minimum weighted KL over null alternatives subject to sum r=1 and r_j>=0.05/3. Cutting-plane LP over (r_1,r_2,I) iteratively adds worst alternatives. Finite cuts yield an upper bound and a feasible design yields a lower bound. Aim for 0.5% relative gap, cap at 30 iterations; return best available design. Fall back to Stage 7 Gaussian design if the clipped estimate has no strict information separation (minimum halfspace gap <=1e-6). Thus "KL design" refers to the original objective, not infinite-precision global optimality at all looks. Pilot 150 labels uniform; subsequent design updates every 500 labels; evidence predictions and stopping checks every 50. Both designs use the same pilot and update schedule.

Independent numerical checks: 120 random continuous projections, no SLSQP failures, maximum absolute objective discrepancy 4.69643421374677e-13, maximum observed lower-bound or feasibility violation 0; normalized e-factor expectation independently maximized with SciPy LP, maximum 0.9999999999990001. 90 separated designs checked, max reported gap 0.004959530140875655 and min probability 0.016666666666666666. Across simulations 15,582 KL solves, 1,944 Gaussian fallbacks, solve-weighted mean relative gap 0.0035531051. Near zero/boundary individual gaps can exceed tolerance (maximum 1); exact optimality not guaranteed there. Safe moderate/favourable/adverse/negative scenario maximum gaps <=0.005; weak scenario maximum 0.0593.

## 4. Design and raw-result provenance

Seven unchanged Stage 7 worlds, seed 20261207 (60 replicates) and 20261208 (100), independently generated Bernoulli streams and shared potential stream/selection uniforms within a replicate. Six budget slices 1000/2000/4000/6000/8000/12000 from one stopping path, NOT six independent experiments. Three evidence rules x two designs, plus Stage 7 PEAK (50-label updates) and matched PEAK (500-label updates); 8,960 method-level paths but only 1,120 independent world-replicates, with shared histories. PEAK uses original averaged capital with the existing conservative 181-node grid dual, not continuous exact projection. Results exploratory; no tuning using real labels, no multiplicity-adjusted significance claim.

Run in scripts directory (requires Python, NumPy, SciPy, Numba):
python stage8_efficiency.py --rep 60 --cap 12000 --seed 20261207 --peak
python stage8_efficiency.py --rep 100 --cap 12000 --seed 20261208 --peak
python stage8_peak_matched.py
python stage8_numerical_check.py

Output per seed: stage8_results_<seed>.csv, stage8_diagnostics_<seed>.csv, stage8_paths_<seed>.npz. Matched PEAK: stage8_peak_matched.csv and stage8_peak_matched_paths.npz. Aggregate by scenario, design, evidence, cap, summing counts and weighting mean costs by rep. Null worlds count every nonzero certificate as false. Uncertified paths are charged the cap, not dropped. SHA-256 local full merged seed-level CSV 3424f52ed5819573ee9ac0cf3796f5f07add1deff896c2cb23d92cdbdf7411b0; aggregated frontier CSV 83556b19079d89185b56af0194bbe629dcfce692513009fd304957b84cb43b54; diagnostics CSV 866a2be25e90f762f600fa849a4be060afbada35006c708bef0a53f6425b1986. Raw generated CSV/NPZ delivered separately, not all committed; scripts regenerate them.

## 5. Results

Counts out of 160, cap 4000, all shared objectives. Entries correct count / mean capped labels.

| World | KL uniform Beta | KL Jeffreys | KL directed | Gaussian directed | PEAK matched Gaussian |
|---|---:|---:|---:|---:|---:|---:|
| moderate_safe |149/2159.1|147/2375.9|159/1171.6|160/1195.3|52/3761.3|
| favourable_shift |160/503.1|160/560.3|160/367.8|160/370.6|160/1007.5|
| adverse_but_safe |37/3699.7|33/3742.8|116/2637.5|105/2719.4|27/3768.4|
| negative_safe |147/2274.1|144/2511.9|159/1271.9|159/1289.4|31/3821.6|
| weak_safe |0/4000|0/4000|22/3744.1|19/3720.0|0/4000|

Paired cost (KL directed minus KL uniform Beta, cap 4000) with unadjusted approximate 95% t intervals:
moderate -987.50 [-1099.44,-875.56]; favourable -135.31 [-157.09,-113.54]; adverse -1062.19 [-1230.33,-894.04]; negative -1002.19 [-1127.36,-877.02]; weak -255.94 [-377.22,-134.65].
KL directed minus Gaussian directed cost: moderate -23.75 [-66.35,18.85]; favourable -2.81 [-9.02,3.39]; adverse -81.88 [-151.25,-12.50]; negative -17.50 [-50.87,15.87]; weak +24.06 [-34.38,82.51]. Only adverse shows a clearly negative unadjusted interval. Directional evidence dominates the observed improvement, not KL allocation alone.

Correct-count frontiers for budgets 1000/2000/4000/6000/8000/12000 (out of 160 each):
| World | KL directed | KL uniform Beta | KL Jeffreys | matched PEAK Gaussian |
|---|---|---|---|---|
| moderate |79,139,159,160,160,160|15,73,149,160,160,160|9,60,147,160,160,160|0,2,52,125,153,160|
| favourable |160,160,160,160,160,160|157,160,160,160,160,160|154,160,160,160,160,160|81,159,160,160,160,160|
| adverse |25,52,116,149,155,160|2,7,37,86,120,153|1,6,33,79,115,152|3,8,27,53,77,122|
| negative |71,132,159,160,160,160|19,69,147,160,160,160|13,49,144,160,160,160|0,2,31,113,152,160|
| weak |4,13,22,37,56,95|0,0,0,2,3,9|0,0,0,2,2,8|0,0,0,0,0,0|

At cap 12000 KL directed capped mean costs moderate 1173.125, favourable 367.8125, adverse 3093.75, negative 1274.6875, weak 8903.4375. Weak effect 0.015 power only 59.375%; Stage 7 information bound >=5719 labels for 95% power is a necessary, not sufficient condition. This efficiency gap remains unresolved. Adverse first crosses empirical 95% power at cap 8000, not a certified population power guarantee. At 4000-label look mixture regret averages near 9.0–9.75 (uniform) vs 9.66–11.01 (Jeffreys) under KL, illustrating overhead beyond log(20)=2.996; not a universal prior ranking.

False certification: at cap 12000, directed evidence 2/160 risk_null and 1/160 audit_null, for both designs; all other method-world cells zero observed false certificates. Exact two-sided 95% CP upper limits for 2/160 and 1/160 are 0.0444230 and 0.0343293 respectively; zero observed errors upper limit 0.0227917. These are individual cell intervals, not simultaneous coverage or evidence of uniformly controlled type I error. Null costs shortened by false stopping are not efficiency gains. A matched comparison with Gaussian directed vs Gaussian PEAK yields 160 vs 52 correct in moderate, 105 vs 27 adverse, 159 vs 31 negative and 19 vs 0 weak at cap 4000; same allocation histories, but PEAK numerical grid is conservative and Bernoulli model favours likelihood-based methods. Cannot extrapolate ranking to general bounded observations or all PEAK implementations.

## 6. Decision and blockers

Promote directed evidence and continuous KL projection to primary candidate for existing certification objective; retain Gaussian as inexpensive default allocation, KL as optional improvement especially at structural bottlenecks; do not promote Jeffreys based on these scenarios. No new theoretical subsystem. Evidence efficiency improved within independent Bernoulli simulations, not demonstrated in BOF. Weak effects remain underpowered; near-boundary optimization gap, unknown physically justified tolerance, bounded non-Bernoulli response, dependent/repeated frames, independent heat-block sampling, assay costs and final literature novelty audit remain unresolved. Next prioritize real-data feasibility and falsification of the assumptions rather than proliferating generic theorems.
