# Same risk, different cost: a post-lock quota example

This is an exploratory design comparison on the 24-week Air panel. It does not change the original h=8, k=4, .20 primary design or establish the actual cost of future label acquisition. Seven weeks have at most 144 retained hourly records, with mean 736/7=105.14; the other 17 have mean 2763/17=162.53. Using the retained reference-pair count as a cost proxy assumes that our archive eligibility mask is available before choosing the draw. Neither cutoff nor lottery is declared prospective. The original outcome that all A_i>0 is known: 1112 and 1111 actually coincide on every draw here.

A lottery first picks j∈{0,1,2,3,4} low-record weeks to sample (4−j from the high group), then samples uniformly and independently within the two groups. Denote the aggregate probability of quota j by p_j; the **per-named-draw** probability is p_j/Z_j with Z_j=C(7,j)C(17,4−j). Risk averages over both quota and within-quota draws; it is not conditional on the chosen quota. Design constraints use one feasible ordered signed panel at a time, not a different maximizing panel for each j. For any fixed table, expected reference records equal m_L E[j]+m_H(4−E[j]); minimizing this is equivalent to maximizing E[j].

| Policy | Risk budget (actual exact worst) | Expected paired hourly records | Both bands always sampled? |
|---|---:|---:|---|
| Pooled SRS rank 1 | .20 (17.13%) | 583.17 | No |
| Optimized quota lottery, rank 1 | .20 (.20) | 561.65 | Yes |
| Pooled SRS 1112 | 1/3 (32.20%) | 583.17 | No |
| Optimized quota lottery, 1112 | 1/3 (1/3) | 579.66 | No |
| Optimized quota lottery, rank 1 | 1/3 (1/3) | 520.47 | Yes |

The 1112 quota lottery saves only 3.51 expected records compared to pooled 1112, and spends the larger bound. At the same 1/3 risk budget it uses **59.19 more** expected records than the fixed-rank lottery. At .20 every label-independent size-four design has worst 1112 risk at least the pooled 32.20% by relabeling the extremal panel, so randomizing quotas cannot rescue the original relaxation. A decision to spend risk for higher permitted rank is not evidence of better calibration. Treat the cost as an hourly-pair count, not demonstrated labor, billed hours, forecast or operational policy.

## Exact fixed-rank proof and independent adaptive check

With constant first-rank, assign the first h=8 cap positions any split between the two groups. For the constraint putting all eight in the high group, the five avoidance risks j=0,…,4 are (9,21,45,90,170)/170. These have strictly increasing differences, so the piecewise-linear interpolant is convex; the supporting line on the relevant adjacent quotas supplies an exact upper bound on achievable E[j] given alpha. At alpha=.20 the support j=1,2 with probabilities 11/24,13/24 attains this bound; at alpha=1/3 its support is j=2,3 with probabilities 20/27,7/27. For both mixtures the remaining seven allocations satisfy the risk budget, verified exactly by hypergeometric counts. The two-point support also guarantees both bands are represented. [Code](verify_fixed_lottery.py) · [Exact primal and dual data](fixed_lottery_check.json).

For 1112 at alpha=1/3, [verify_lottery.py](verify_lottery.py) reconstructs all four active constraints from direct integer quadratic losses, independently of the design optimizer. The dual multipliers are nonnegative for the risk inequalities and match the primal objective in rational arithmetic. Both the full DP and the smaller composition shortcut give worst risk 345474347540/1036423042620=1/3, with direct draw replays matching both proposed attaining words. [Exact results](lottery_check.json).
