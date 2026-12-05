# Stage 5 action-bundle LP — synthetic comparison

Date: 2026-12-06
Script: [stage5_action_bundle_lp.py](../../scripts/stage5_action_bundle_lp.py)
Dependencies: NumPy, SciPy. No BOF data.

## Model
A good parameter has three independent Bernoulli channels:
- risk parameter p=.65; risk-null boundary p=.50;
- structural violation rate q=.10; audit-null boundary q=.20;
- calibration center m=.50; calibration-null boundary m=.35.

Per-observation KL information:
- risk: 0.0457005415;
- audit: 0.0366900140;
- calibration: 0.0471553397.

Actions are calibration-only C (cost .05), audit-only A (cost .01), risk-only R (cost 1), and a joint bundle B=(C,A,R) with variable cost. The bundle channels are conditionally independent in this toy example, so its KL against each one-coordinate null equals that channel's KL. The LP minimizes total action cost subject to information >=1 against each null. Coefficients are instance-wise asymptotic information-cost lower bounds, not finite sample counts.

## Results

Separate actions only:
- cost coefficient: 23.21445782;
- allocation (C,A,R): (21.206506, 27.255373, 21.881579);
- all three information constraints bind at 1.

| Bundle cost | Joint LP cost | Allocation (C,A,R,B) | Saving vs separate |
|---:|---:|---|---:|
| 0.50 | 10.994527 | (0, 5.373794, 0, 21.881579) | 52.64% |
| 0.80 | 17.559001 | (0, 5.373794, 0, 21.881579) | 24.36% |
| 1.06 | 23.214458 | (21.206506, 27.255373, 21.881579, 0) | 0% |
| 1.50 | 23.214458 | (21.206506, 27.255373, 21.881579, 0) | 0% |

At bundle cost .8, the optimizer uses the bundle for risk and calibration information, then adds a small audit-only allocation. At higher bundle costs it reverts to separate actions. This demonstrates that reuse is conditional on the bundle's acquisition cost and joint information, not automatically beneficial.

## Limitations
This is a deliberately small independent-channel example. For correlated bundle outputs, the joint KL must be calculated from the joint law; summing marginal KLs is invalid in general. The example is not a BOF sensor model, not a measured cost study, and not evidence of publication novelty. The next empirical task is to construct realistic acquisition actions and joint observation laws from actual industrial workflows.
