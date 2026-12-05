# Stage 7 — Matched-objective finite-sample falsification (exploratory)

Date: 2026-12-06. This is a synthetic independent-Bernoulli benchmark, not BOF validation, not a preregistered confirmatory study, and not a new optimality theorem. Read together with the Stage 6 and Stage 7 entry notes. All numerical scenarios, tolerances, equal unit costs, and approximate designs are research choices; industrial justification remains open.

## 1. Common objective and error control

P=[.05,.95]^3, w=(.1,.2,.7), b=-.5, Delta=w.p-.5; nominal l=(.3,.49,.495), u=1-l. V_+(p)=sum w_j(l_j-p_j)_+ and V_-(p)=sum w_j(p_j-u_j)_+. Primary null H_s={s Delta<=0} union {V_s>=.04}. Native sign-only and full coordinatewise audit (.04 per coordinate) are secondary, distinct objectives. Every primary method must exclude the same union, at alpha=.05 and cap 4000 labels. A certificate requires a nonempty confidence set and exclusion of all null components. Check every 50 labels; otherwise abstain at cap.

Beta mixture: M_t(q)=prod Beta(k_j+1,n_j-k_j+1)/[q_j^k_j(1-q_j)^(n_j-k_j)]. Under true q it is a nonnegative martingale for predictable sampling. T_s=inf_{q in H_s} sum n_j kl(phat_j,q_j); log inf M=T_s-R, R=sum log[(n_j+1) BinPMF(k_j;n_j,phat_j)]. Certify when T_s>=log(1/alpha)+R.
PEAK: K_{j,n}(q)=prod_i [1+ (phat_{j,i-1}-q)(B_{j,i}-q)/c], c=.26, initial mean .5; E(q)=sum_j K_j(q)/3. Reference Cho, Gan, Kallus, ICML 2024, https://proceedings.mlr.press/v235/cho24a.html and https://arxiv.org/html/2402.06122v3 . Adapt original capital averaging to identical union nulls, not an exact replication of the paper's sampling policy or experiments. At true p both shared processes are martingales; any false certificate at any look implies corresponding shared process at p >=1/alpha. No direction-wise alpha split. This is a mathematical validity statement under independent representative observations, not verified by a finite simulation alone.

## 2. Conservative numerical oracle and sampling policies

For each halfspace a.q<=h, weak duality gives inf sum f_j(q_j) >= sum min_{q_j}[f_j(q_j)+lambda a_j q_j]-lambda h for lambda>=0. Grid partitions [eps,1-eps] into 180 cells. For mixture, per-cell exact minimum of n_j kl is at empirical mean clipped to cell. For PEAK, use convexity of K_j (PEAK Proposition 1): if endpoint derivative signs imply monotonicity, minimum at appropriate endpoint; otherwise use zero as lower bound. Capital lower bounds capped at 6000 to avoid overflow; this only decreases lower bounds. Bound linear term by favorable cell endpoint. Discrete minima over cells and any dual multiplier give a lower bound; search multipliers by bisection. Compare to threshold plus 1e-8. Nonempty confidence check: exact clipped empirical minimizer for mixture, a feasible grid witness for PEAK. No interval-arithmetic guarantee against floating point error; grid conservatism may delay certificates. Negative direction uses complement transformation; symmetric nominal box permits shared constraints.

Cross two evidence processes with four acquisition rules:
- uniform;
- risk-directed q proportional to w_j sqrt(max(phat_j(1-phat_j),.04));
- direction-directed: for halfspaces (a,h) in primary null maximize over a positive simplex grid (step .05) the minimum [max(a.phat-h,.008)^2/(2 sum a_j^2 max(phat_j(1-phat_j),.04)/q_j)];
- full-audit-directed: same proxy for risk and coordinatewise full nulls.
Complement estimated means for negative candidate direction; use smoothed mean (k+.5)/(n+1) for design, not for evidence. All start with 150 uniform labels; update design every 50; nonuniform rules mix 5% uniform exploration. Local Gaussian proxy is NOT exact Stage 6 KL optimal allocation, and PEAK uses the same policies for matched comparisons, not its own optimized design. All labels cost one. Native objective stopping times are recorded on the same virtual trajectory without letting earlier alternative objectives affect later acquisition. Report capped mean cost, not success-conditional cost.

## 3. Reproduction and executed results

Script scripts/stage7_finite_sample.py (commit 83de2ecaca26553fd4ebeaaa544c50508bf956b6; exact local SHA256 3f59b84f6915414e85d09b7c53ad87fc9be3c22001f2a1dcbc5c642ea7977bcd). Python dependencies NumPy 2.3.5, SciPy 1.17.0, Numba 0.65.1. Run from repository root:
```bash
python scripts/stage7_finite_sample.py --rep 200 --cap 4000 --step 50 --out scripts/stage7_results.csv --paths scripts/stage7_paths.npz
python scripts/stage7_grid_check.py
```
Seed 20261206. Each of seven scenarios uses 200 independent paths; each method sees common per-stratum potential independent Bernoulli streams and sampling uniforms within replicate. Eight methods, 11,200 algorithm-path runs (not independent across methods), three objective-level stopping records per run. Raw generated CSV SHA256 a37cf9866ba20cea95148785cbc5c57a2748052834f1b14872d1b102fe66aaf7; NPZ SHA256 24d05202852e80b390af81b830671528359b585ad49082cc1c40e26f0bde50dd (NPZ archive hashes can depend on environment). Raw per-path output is regenerated by the script; not stored as a binary blob here.

Scenarios in exact RNG order: moderate_safe (.68,.54,.535); favourable_shift (.65,.60,.60); adverse_but_safe (.85,.85,.47); negative_safe (.32,.46,.465); risk_null (.5,.5,.5); audit_null (.85,.85,.495-.04/.7); weak_safe (.595,.51,.505). Directional risk effects respectively .0505,.105,.084,-.0505,0,.0615,.015. In adverse_but_safe V_+=.0175; in audit_null V_+=.04 (boundary, must abstain). These are hypothetical fixed means, not measured industrial parameters.

Each table entry = correct certificates out of 200 / capped mean cost. All observed false certificates zero in every objective/method/scenario cell. Thus abstentions=200-correct. Per-cell two-sided 95% Clopper-Pearson upper bound for zero errors is 1.8275%; no multiplicity correction or pooling, not a uniform empirical guarantee.

| scenario | mix dynamic | mix uniform | mix risk | mix full | PEAK dynamic | PEAK uniform | PEAK risk | PEAK full |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| moderate_safe |169/2695|69/3543.75|170/2675.25|86/3360|58/3769.75|31/3848.25|58/3774.50|27/3887|
| favourable_shift |200/573.50|200/916.50|200/575|200/768.75|200/1037.25|200/1324|200/1040.75|200/1247.25|
| adverse_but_safe |13/3915.50|0/4000|6/3950.25|0/4000|30/3818|6/3950.50|21/3854.25|2/3977.75|
| negative_safe |170/2689.75|76/3527.50|170/2679.25|100/3311.50|47/3783|36/3825.25|53/3786.50|27/3914.75|
| risk_null |0/4000|0/4000|0/4000|0/4000|0/4000|0/4000|0/4000|0/4000|
| audit_null |0/4000|0/4000|0/4000|0/4000|0/4000|0/4000|0/4000|0/4000|
| weak_safe |0/4000|0/4000|0/4000|0/4000|0/4000|0/4000|0/4000|0/4000|

Native objectives (Beta risk design with sign-only / Beta dynamic with directional / Beta full design with full audit): moderate 170/2675.25 vs 169/2695 vs 0/4000; favourable 200/572.75 vs 200/573.5 vs 0/4000; adverse 200/807.75 vs 13/3915.5 vs 0/4000; negative 170/2679.25 vs 170/2689.75 vs 0/4000; audit_null 200/1592.25 vs 0/4000 vs 0/4000; risk_null and weak all 0/4000. Native successes are scored against their OWN objectives. In audit_null the positive sign is true but directional safety false; sign-only certificate is not wrong on sign-only task and cannot be substituted for safety. Full safety is false in favourable/adverse scenarios, so full abstention there is desirable.

Paired cost differences (mix dynamic minus mix risk, approximate 95% t intervals, unadjusted): moderate +19.75 [0.84,38.66]; favourable -1.50 [-8.27,5.27]; adverse -34.75 [-57.99,-11.51]; negative +10.50 [-15.39,36.39]. Against PEAK dynamic: adverse +97.50 [49.42,145.58] with correct-power difference -8.5 percentage points [-12.4,-4.6]; moderate -1074.75 [-1190.64,-958.86]; favourable -463.75 [-496.11,-431.39]; negative -1093.25 [-1213.91,-972.59]. Descriptive Monte Carlo error only, not confirmatory multiplicity-adjusted inference. In favourable case all methods have 100% success, mixture dynamic uses 37.4% fewer labels than mixture uniform, 44.7% fewer than PEAK dynamic, but 0.26% fewer than mixture risk.

Fine grid check (first 100 paired paths, 181 vs 361 nodes, 600 additional algorithm runs):
| scenario | method | coarse correct/fine correct | coarse/fine mean cost |
|---|---|---:|---:|
| moderate | mix dynamic |88/90|2675.5/2420.5|
| moderate | PEAK dynamic |29/36|3742.5/3648.5|
| favourable | mix dynamic |100/100|549.5/524|
| favourable | PEAK dynamic |100/100|1008.5/973.5|
| adverse | mix dynamic |4/9|3955.5/3921|
| adverse | PEAK dynamic |11/18|3871.5/3813.5|
Same ranking for these selected comparisons, not proof of grid convergence; further exact projection and larger independent replication needed.

## 4. Finite-cap impossibility at weak effect

For p=(.595,.51,.505), Delta=.015, choose q=p-.015=(.58,.495,.49), Delta=0 in P. Any valid policy with correct certification probability >=.95 at p and false positive <=.05 at q satisfies sum E_p N_j kl(p_j,q_j)>=kl(.95,.05), by stopped likelihood change of measure. max KL=.0004634188038687, hence cap>=5718.3589857 (integer >=5719). At cap 4000, for power P>=.05, kl(P,.05)<=4000 max KL, giving P<=.7877083268. Applies to all adaptive procedures in this independent Bernoulli experiment. The zero observed power is not fully explained by this ceiling; finite-sample efficiency remains poor. This one-null lower bound need not be tight.

## 5. Scientific decision and limitations

Reject universal superiority of direction-aware sampling and of the Beta method over PEAK for the tested implementations. When sign constraints dominate, risk allocation is already near the observed efficiency of directional allocation. In adverse structural bottleneck, directional allocation improves power over risk-only allocation under same primary objective, but absolute power remains unacceptable; PEAK is better than Beta there. Distinguish evidence mechanism from allocation, and weaker objectives from stronger ones. No evidence yet of 95% power for meaningful weak effects at available cap, exact optimality, new general statistical theory, or BOF applicability. Fixed K=3, symmetric intervals, independent Bernoulli, equal costs, one alpha/cap/tolerance, 200 replications, proxy sampling and conservative numerical grid restrict generalization. PEAK is nonparametric; this experiment favors a correctly specified Bernoulli likelihood and is not a general method ranking. No heat correlation stress, non-Bernoulli experiments or industrial tolerance calibration in this run. Next: predefine realistic effect/cost/power targets, exact null projection with numerical certificates, compare exact KL design to Gaussian proxy, multiple seeds and power-cost curves, bounded continuous and dependent heat-block stress with valid inference, and compare against independently justified simple sign-only and split-stream baselines. Do not add new theoretical stages solely to rescue unfavorable results. Competition repository unchanged.
