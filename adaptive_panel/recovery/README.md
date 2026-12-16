# Choosing a week lottery before revealing the responses

This directory supports §§6.1, 8.1, 11 and Appendix D. All costs count **known, paired hourly records** on panel A. They are neither actual expenditure nor person-hours. We label four of 24 eligible weeks. A breach means a week's MSE **increases** by strictly more than 1% of its baseline MSE. The batch event requires eight or more of the remaining 20 to breach. The fitted minimax action is capped at the first sampled safe limit. Worst risk is at most 1/5 unless explicitly labeled otherwise.

These comparisons are retrospective. We knew the earlier results. Optimizers take record counts, not fitted errors, as input. [The design note](../RECOVERY_DESIGN.md) covered inverse counts and nonincreasing weighting by total workload before computation, not all later optimizations.

## What the three working designs do

| Argument to the sampler | Nonzero draws | Max rows | Mean rows | Worst batch risk | Measured any breach |
|---|---:|---:|---:|---:|---:|
| `min-mean` | 10,626 | 664 | 552.150 | ≤20% | 85.63% |
| `min-max` | 2,122 | 573 | 556.591 | ≈19.901% | 85.91% |
| `max-then-mean` | 2,415 | 573 | 554.579 | ≤20% | 85.94% |

The middle design witnesses feasibility at the smallest possible hard cap. It nearly minimizes worst risk at that cap, not mean cost. The third uses the remaining risk budget to lower mean cost. Both mean objectives are certified to small intervals; these are **not** claims of exact real-valued LP optima. Exactly 573 is the minimum **ceiling** at the prescribed risk: draws need not use 573 rows. By contrast, sampling uniformly over every affordable set requires a limit of at least 646. A lower limit can work with deliberately unequal probabilities.

### Use the sampler

Run from the directory above this one. This command reads [only the observed mask](air_mask.csv) and the selected certificate. It never loads any sensor predictions, outcomes or scores, makes no network request and accesses no university or plant system.

```sh
python -B draw_reference.py max-then-mean
python -B draw_reference.py max-then-mean --ticket 0
python -B draw_reference.py max-then-mean --random
```

Without an option it prints a support summary. An integer ticket selects one named four-week subset in lexicographic order. Ticket zero is a deterministic example, **not** a random draw. For an actual random selection use `--random` once after fixing the law and save the result. The sampler uses Python's `secrets.randbelow(Z)`. The largest ticket space has Z = 10,000,000,099,999,254 > 2⁵³. Keep IDs and counts as exact integers: do not compute `floor(random()*Z)`, or send large tickets through spreadsheets or JavaScript Number. A chosen ticket, reroll or stopping rule may not have the certified law. These weights are specific to the supplied mask; they cannot be transferred unchanged to a different archive.

### Verify without an LP package or network

```sh
python -B recovery.py
python -B hard_budget.py
python -B qa/zeta_audit.py
python -B qa/draw_checks.py
python -B band_lottery.py
```

The complete command `python -B verify.py --audit` also covers the original study, exact mixed-quota checks, paired historical heat outcomes and typeset inputs. Run without `-O`. The numerical summaries are in [summary.json](summary.json), [hard_summary.json](hard_summary.json), [band.json](band.json) and [ceilings.csv](ceilings.csv). All counts and risk inequalities are checked as integers or fractions. Empirical gains use fitted floating-point moments.

## How to read the witnesses

For rank one, the worst assignment puts an arbitrary set J of eight weeks first in cap order, all signs favorable. Failing to sample any element of J is then necessary and sufficient, simultaneously for all draws. This reduces the fixed-rank-one problem to the optimal audit game of [Aslam, Popa and Rivest, §12](https://www.usenix.org/legacy/event/evt08/tech/full_papers/aslam/aslam_html/), with unit error capacities, threshold eight and samples of size four. The inspection LP itself is prior work.

**Nonincreasing weights.** For probabilities nonincreasing in the total number of rows, a fixed J containing the eight costliest weeks is extremal at every ceiling, by the exchange proof on p. 13. [ceilings.csv](ceilings.csv) lists each distinct threshold, affordable draw count, worst failure count, sum of rows and exact ratios. Risk is not assumed monotone across thresholds. Mixtures are linear in this common worst set. The supporting inequality in Appendix D.1 holds for all 253 rows, and weighting ceiling 597 by 342587/784325 and ceiling 664 by the complement attains the bound 890165143/1568650. The number 646 applies only to uniform-affordable laws, not to arbitrary weights.

**All sampling laws.** Group equal row costs in increasing order, with group sizes n_g. A draw type s lists counts in each group summing to four, and a bad-set type t counts eight. Enumerate each set of feasible count vectors in ascending lexicographic order starting at zero. Relabeling units within each cost group and averaging cannot raise worst risk or change costs. The same invariance applies under a hard ceiling. Write

    D_s  = product_g choose(n_g, s_g)
    M_ts = product_g choose(n_g − t_g, s_g)
    W_s  = sum_g w_g s_g

1. [primal_dual.json](primal_dual.json) and [limited_primal_dual.json](limited_primal_dual.json) contain sparse pairs of index and integer weight. Unlisted weights are zero. A `per_subset` value a_s is the weight for **each named draw**, not the total mass of the type. Normalize by Z = sum_s D_s a_s. A bad set of type t is missed with probability sum_s M_ts a_s / Z. Each inequality 5 × numerator ≤ Z must hold. Feasible mean cost gives an upper bound on the minimum.
2. A `dual` value divided by `dual_divisor` is the multiplier y_t for that bad-set type. A lower bound is min_s (W_s + sum_t y_t M_ts / D_s) − sum_t y_t/5. For the hard-capped optimization take the minimum only over W_s ≤ 573, and require zero primal mass elsewhere. The two intervals, rounded outwards, are [552.14966655, 552.14966794] and [554.57949648, 554.57949651] records. Enforcing the minimum possible ceiling therefore adds about 2.43 expected records, at the same risk requirement.
3. [hard_game.json](hard_game.json) has separate candidate games at 572 and 573 rows. Its `adversary` weights are normalized to **probabilities over types**, then spread uniformly over named bad sets of those types. The probability of missing a randomly assigned bad set for the least vulnerable affordable draw lower-bounds the minimax risk. At 572 this lower bound is 1200815671415/5999999999994 > 1/5. At 573 the primal's worst miss probability is 1658399051/8333333333 < 1/5. Smaller ceilings offer a subset of the draws, so the crossover is exact.
4. [The independent subset transform](../qa/zeta_audit.py) sums weights directly on named subsets of the 24-week population, without importing the optimization code. Complement queries cover 735,471 named bad sets and 10,626 draws per game. A 2²⁴-cell signed integer table needs 128 MiB; bounds are checked before additions. The [sampler checks](../qa/draw_checks.py) compare the mask, positive supports, exact total weights, limiting tickets and inclusion probabilities to the observed summaries.

**Optional solver search.** The bundled witnesses are sufficient to prove the stated inequalities. To search afresh, use SciPy 1.17.0 in addition to the pinned packages and a machine with several GB of available memory. The dense unrestricted matrix alone is about 251 MiB before conversion by the solver. Do not overwrite a release witness.

```sh
python -B hard_budget.py --search new-game.json
python -B hard_budget.py --certificate new-game.json
python -B search_recovery.py new-mean.json
python -B search_recovery.py --limited new-limited.json
```

The exploratory search bisected over integer limits starting with 576; only the adjacent games are necessary for certification. Solver and platform choices may change weights. The uncapped search repairs rounding with a small uniform component. The capped search instead uses a small component of the archived strictly feasible 573 game; uniform sampling on all weeks would violate the hard cap. The proof checks the resulting rational design, never the LP solver's success status as a certificate.

**Sign-adaptive exception.** The above cost bounds do not apply to the relaxed rank map. The [two-band comparison](../stratified/LOTTERY_NOTE.md) explicitly optimizes over lotteries that are uniform conditional on the number of low-burden weeks selected, not over all laws. Equal risk limits of 1/3 give mean costs 579.66 for 1112 versus 520.47 for fixed rank one. The relaxed map cannot meet the original 1/5 limit. There is no evidence here that changing rank improves prediction on the urban panel.
