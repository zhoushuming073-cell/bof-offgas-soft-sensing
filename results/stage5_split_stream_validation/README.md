# Stage 5 split-stream design — synthetic validation

Date: 2026-12-06
Script: [stage5_split_stream_validation.py](../../scripts/stage5_split_stream_validation.py)
Seed: 20261206. Replications: 5,000 per world. Synthetic only.

## Design
K=3, target masses (0.1,0.2,0.7), paired-loss support [-0.5,0.5] in every stratum, base non-violating mean radius 0.02, violation probabilities (0.01,0.01,0.50), calibration range width 0.20. Each stratum receives 10,000 independent calibration observations and 10,000 random audit flags. Error split delta_C=delta_A=.01, alpha=beta=.05, hence alpha_R=beta_R=.03. Minimum effect gamma=.175; planning margin gamma_design=.170. Calibration and audit unit costs are hypothetical 0.0001 each; full risk-label cost is 1. The cost ratios are assumptions chosen to illustrate the break-even condition, not measured industrial costs.

Worlds:
- Null: all non-violating and violating conditional means are zero, Delta=0.
- Positive: violation means (0,0,+0.5), non-violating means zero, giving Delta=+0.175.
- Negative: violation means (0,0,-0.5), non-violating means zero, giving Delta=-0.175.

## Results

| Metric | Null | Positive | Negative |
|---|---:|---:|---:|
| False positive | 0.06% | 0% | 0% |
| False negative | 0% | 0% | 0% |
| Correct certificate | — | 99.98% | 99.98% |
| Abstention | 99.94% | 0.02% | 0.02% |
| Structural interval coverage | 100% | 100% | 100% |
| Final interval coverage | 99.94% | 99.98% | 99.98% |
| Mean selected full-label strata | 1.00 | 1.00 | 1.00 |
| Mean full risk labels | 172.834 | 172.833 | 172.819 |

Null false certificates: 3/5,000; 95% Wilson interval approximately [0.0204%,0.1763%]. Positive and negative correct certificates: 4,999/5,000 each; 95% Wilson lower bound approximately 99.8868%. No simulation result replaces the analytic coverage proof or establishes a universal finite-sample rate.

## Cost illustration
- Calibration: 3 strata x 10,000 x 0.0001 = 3.00.
- Random audit: 3 strata x 10,000 x 0.0001 = 3.00.
- Full risk labels: mean 172.833.
- Split-stream total: approximately 178.833.
- Direct label-only continuous upper bound with all strata sampled: 266.112.
- Illustrative saving: 32.8%.

This saving exists only because calibration/audit proxies are assumed to cost 0.0001 relative to a full label costing 1. Break-even requires calibration plus audit cost below about 93.28 in this example. If calibration/audit observations cost the same as full labels, the split-stream design is vastly more expensive. The existing canonical Stage 5 shared-information design may reuse labels and should be compared on an identical data model before choosing a main method.

## Interpretation and limitations
The threshold selected only stratum 3 for expensive full risk labels; strata 1 and 2 still received random audits and contributed their audit-inflated intervals. This is the intended distinction between "not full-label sampled" and "permanently ignored."

The audit flag is assumed exact, calibration observable has a known mean equation, strata masses and supports are known, and the three data streams are independent. The experiment uses iid bounded observations, not time-correlated furnace frames. No BOF observations were used. The hypothetical proxy/full-label cost ratio is the dominant determinant of the apparent saving. No statistical or industrial superiority claim is made.
