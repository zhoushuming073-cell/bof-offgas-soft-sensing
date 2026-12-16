# Post-lock extension: an exact randomized design frontier

**Scope.** This is a mathematical sensitivity study after the deterministic
analysis lock, not a change to the primary procedure. It uses only (n,k,h),
not the 24 weekly labels. It optimizes expected **sum of permitted ranks**,
not predictive utility, accuracy, gain, safety or observed frequency of adapting.
It is not a guarantee conditional on the random seed, on the selected map or
on the observed sample sign count.

## Game

Commit before sampling to a probability vector p over a finite class of maps
r. Sample one map independently of the data and the uniformly sampled calibration
subset, and act using that map. At fixed positive tolerance let M(w,r) be the
worst count on cap-ordered sign word w for at least h breaches, with the usual
minimax-regret selector. The geometric panel for w realizes the extremal event
**for every map on the same panel and every draw**. Thus the worst risk over
words and feasible moments, averaged over the seed and draw, is exactly

    max_w Σ_r p(r) M(w,r) / N,     N = choose(n,k).

Taking the separate supremum *before* averaging over maps can overstate risk.
For value v(r)=Σ_{a=0}^{k−1} r(a) and count budget t=αN, the maximum permitted
value is the finite linear program

    max vᵀp    subject to Mp ≤ t·1,  1ᵀp = 1,  p ≥ 0.

For any β real and y≥0 satisfying β + Σ_w y(w)M(w,r) ≥ v(r) for all r,
the objective is at most β + t Σ_w y(w). Thus feasible matching primal and
dual numbers suffice to verify global optimality over this map class.

For nondecreasing r the adversarial words reduce to D in positions 1,…,h,
arbitrary signs at h+1,…,h+k−1, then a block of j D and the remaining P.
Indeed a contributing subset has some selected P strictly *after* the h-th
omission U≥h. Replacing earlier signs through position h by D cannot remove
that P and can only increase the rank. The all-D exception never affects
such a contributing subset. A permutation strictly after h+k−1 preserves
counts by mapping each sample to its permuted version: a, U and the presence
of a sampled P after U are preserved for potentially contributing samples.
This reduction works simultaneously for all maps in the class, not just one
selected worst word. It is for positive tolerance with **unknown** d.

## Rational solution for n=24, k=4, h=8

The 35 nondecreasing maps with entries from {1,2,3,4} face 112 reduced
words. Always switch off if all k samples are D. The deterministic primary
choice at α=1/5 is 1111. For the randomized problem an optimal distribution
puts the following weights on three of those 35 maps and zero on the rest:

| map | probability at α=1/5 | numerator as a function of t (divide by 586960) |
|:----|---------------------:|----------------------------------------------:|
| 1111 | 2687213/2934800 | 828595 − 137t |
| 1112 | 6353/127600 | 69t − 117415 |
| 4444 | 25367/733700 | 68t − 124220 |

Here t=10626α; do not round a risk budget down before considering mixtures.
Take β=147957/117392 and the following two positive dual weights:

| sign word | y | M(1111) | M(1112) | M(4444) |
|:----------|--:|--------:|--------:|--------:|
| D⁸ P D⁴ P¹¹ | 89/117392 | 1819 | 2347 | 9915 |
| D⁸ P D⁵ P¹⁰ | 1/1334    | 1815 | 2615 | 9635 |

The companion script calculates all 3,920 entries from integer quadratic
comparisons, verifies every primal and dual inequality with rational
arithmetic, and checks attained equality. It does not trust an optimizer.
The same affine primal and constant dual certificates are optimal over the
entire interval

    31055/180642 ≤ α ≤ 828595/1455762  (approximately .171915 to .569183).

At α=1/5, the optimal expected sum is **2620587/586960 ≈ 4.464677**. As a
comparator, mixtures of *constant* ranks use the four counts 1820, 5460,
8736, 10296, simultaneously attained by an all-positive geometric panel.
The chord from the first to the fourth constant point majorizes both
intermediate values. Thus the best randomized constant-rank objective is

    4 + 12(t−1820)/(10296−1820) = 46958/10595 ≈ 4.432091  at α=1/5.

The gain in the chosen design objective is only about **0.03259** of one
summed rank. It is strictly positive throughout the displayed interval,
as follows by comparing affine values at its endpoints. This small gap
is a property of a prespecified scoring convention, not a reason to prefer
these random actions in a plant. In particular, the rank-four map alone
would have very high worst-case risk and is not separately certified.
On an all-positive empirical panel the 1111 and 1112 maps act identically.

## Special case: relaxing only one branch

Mix the first-rank map with (1,…,1,2), assigning the latter probability p.
Let L=n−h. With D in the first h positions the baseline event misses exactly
the samples selecting k D after position h. Taking P at h+1 minimizes this
loss without changing the extra event, which requires h+1 omitted and
exactly one of the first h sampled. For j D after h+1, the sharp worst
count averaged over the coin is

    choose(L,k) + max_{0≤j≤L−1}
      {p h choose(j,k−2)(L−1−j) − choose(j,k)}.

At α=1/5 the largest feasible p is 67/280 ≈ .23929 attained at j=8.
Interpolating only the two separate worst counts gives 763/4005 ≈ .19051.
This explains one source of slack in the simpler conservative calculation.
No saturation claim for a general b>1 fractional relaxation is being used.

## Reproduction

Run `python -B randomized_policy.py` with assertions enabled. For each of
the 112 words and 10,626 possible samples (1,190,112 combinations), the script
computes the scaled integer minimax midpoint and evaluates the strict
quadratic at the h-th omitted cap for every distinct rank. The witness uses
c=.01, A_i=8^i for P or 0 for D, and s_i=3·8^i, all divided by 3·8^n with
zero-based indexing. Set Q_i=1 and c B_i=s_i(s_i−2 A_i), so B_i ≥ A_i².
The combinatorial result extends to each fixed c>0 via a geometric witness
with an appropriate ratio. The initial basis search used floating-point LP;
the supplied certificate verifies optimality independently with exact numbers.

