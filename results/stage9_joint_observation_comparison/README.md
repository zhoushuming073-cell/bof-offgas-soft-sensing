# Stage 9 — Joint-observation acquisition comparison

Date: 2026-12-06  
Reproduction: \`python scripts/stage9_joint_observation_comparison.py\`  
Dependencies: NumPy, SciPy.  
Data: fully synthetic binary endpoint model; no BOF data.

## Same underlying joint law

The good law P(C,V,Z) is defined by P(V,Z)=(.10,.30,.20,.40) in (00,01,10,11) order and P(C=1|V,Z)=(.10,.30,.70,.90). It has m=.60, q=.60, P(Z=1)=.70, Delta=.40 for D=2Z-1, and mu0=.50. The structural limits are qmax=.70 and s=.12, so |mu0-m|=.10.

Three alternatives are used:
- Q1 risk null: P(V,Z)=(.20,.20,.30,.30), same P(C|V,Z); Delta=0.
- Q2 structural failure: P(V,Z)=(.02,.38,.28,.32), same P(C|V,Z); all univariate marginals C,V,Z are unchanged, but mu0=.90 and |mu0-m|=.30.
- Q3 calibration/structure failure: P(C=1)=.65 and P(V,Z|C) is held equal to its P value; |mu0-m|=.13315.

## KL matrix

Rows are Q1, Q2, Q3; columns are actions. Entries are D_KL(P_good^a || P_alternative^a).

| Alternative | C | V | D | V,D | C,V,D |
|---|---:|---:|---:|---:|---:|
| Q1 | .00327165 | 0 | .08228288 | .08630462 | .08630462 |
| Q2 | 0 | 0 | 0 | .11199013 | .11199013 |
| Q3 | .00538693 | .00180481 | .00009376 | .00198794 | .00538693 |

For Q2 the sum of univariate KLs is zero while the joint KL is .11199013. For Q3 the joint KL (.00538693) is below the sum of univariate KLs (.00728550). This confirms that joint KL must be calculated from the joint law and cannot be replaced by a sum of marginal KLs.

## Finite-alternative information LP

Costs are hypothetical: c_C=.20, c_V=.10, c_D=1.00, c_VD=1.00, c_CVD=.20. The LP imposes one unit of information against each of Q1–Q3.

| Scheme | Actions | Feasibility | LP coefficient | Allocation |
|---|---|---|---:|---|
| I — disjoint | C,V,D | Infeasible | infinity | Q2 is invisible to all actions |
| II — risk label also audits | C,VD | Feasible | 45.397199 | (182.339204 C, 8.929358 VD) |
| III — full bundle | CVD | Feasible | 37.126881 | 185.634405 CVD |

At c_CVD=.20, Scheme III is 18.22% below Scheme II. The break-even bundle cost is .2445516; above it, Scheme II is cheaper in this finite-alternative model.

These coefficients are exact for the three-alternative LP. A full continuous false-certificate set adds constraints and can only increase the optimal coefficient. The values are therefore not global minimax costs, measured sample counts, or industrial savings.

## Interpretation

1. Scheme I is not merely less efficient: it cannot certify the conditional structural restriction without a dependence model. Q2 has exactly the same C, V and D marginals as P.
2. Scheme II observes the necessary (V,D) pairing while allowing C calibration on a separate stream. It is the natural minimum pairing needed for mu0=E[D|V=0].
3. Scheme III can be cheaper if one physical acquisition returns all channels at a sufficiently low marginal cost. The relevant cost must be measured, not assumed.
4. The full CVD action has KL at least as large as either C or VD marginal, but not their sum. Extra joint dependence may be informative, irrelevant nuisance, or redundant; the least-favourable alternative set decides.

## Limitations

The example is one stratum, binary, iid, and deliberately chosen to expose a dependence-based non-identification. It assumes exact V, a physically calibrated C on the same scale as D, known costs, and independent experimental units. No furnace/heat data or industrial acquisition workflow was used. Multi-stratum deployment must retain audit-only V actions in strata not receiving paired/full-bundle risk labels. No claim of publication novelty or BOF validation.
