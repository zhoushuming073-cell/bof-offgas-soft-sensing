# A full-price criterion for nondecreasing rank maps

This is a supplementary analytical check. The price is the worst **probability
of at least h breaches**, not a prediction error or an economic cost. It is over
all feasible finite panels, including all possible population sign counts. It
does not assert simultaneous sharpness across different h. Assume 1 ≤ k < n,
1 ≤ h ≤ n−k, a fixed nondecreasing integer rank map r(0),…,r(k−1) in [0,k],
and an all-adverse sample switches off. Write b = r(k−1) > 0. A rank of zero
switches off too. "D" means nonpositive alignment and "P" means positive.

## Claim

The uniform worst count equals the full ordinary b-th rank count

    T(n,k,b,h) = Σ_{t=0}^{b−1} choose(h+t−1,t) choose(n−h−t,k−t)

**if and only if** r(a)>a for every integer H ≤ a < b, where

    H = max(0, 2k+h−n−1)      for strictly positive tolerance,
    H = max(0, k+b+h−n−1)     at zero tolerance.

An empty test interval passes. Equivalently, for all t<b, r(max(t,H))>t.
The normalized probability divides T by choose(n,k). If the test fails, the
sharp count is **strictly smaller** and still requires calculation. For b=0
all counts vanish.

## Proof

Order the n records by cap with a fixed tie rule. Let U be the h-th omitted
position, t the number selected before it, so U=h+t. The full rank-b count
includes every sample with t<b, no others. For the upper-envelope construction
to cover such a sample, the sampled D count a must satisfy r(a)>t, and at
least one sampled P must follow U. At zero tolerance, all D positions precede
the positive caps and r(a)>a is additionally necessary. These conditions are
sufficient **simultaneously** on one geometric extremal panel for any feasible
word (D-first at zero), by the geometric spacing construction in the main
argument. This proof needs the construction only for D-first words.

Necessity. Equality requires coverage of *every* sample with t<b, since
no other sample can breach h times. Fix t and j=h+t. In the positive regime,
the suffix after j has at most k−t−1 D positions: otherwise one can select
k−t D there and any t positions before j, failing the sampled-P condition.
Thus the suffix has at least n−h−k+1 P. Taking as many of these as possible
among the k−t suffix selections gives a ≤ t + max(0,k−t−(n−h−k+1))
= max(t,H). Monotonicity yields r(max(t,H))>t. At zero, the total D count
must be at most h+b−1. Otherwise set U=h and take at least b D from its
suffix, forcing an inactive draw. With all D first, at j=h+t the suffix
therefore contains at least n−h−b+1 P. Repeating the selection argument
replaces 2k by k+b and proves necessity.

Sufficiency. Put D first, d=h+k−1 at positive tolerance or d=h+b−1 at zero.
Since j=h+t≤d, the t selections before j are D. The k−t suffix selections
must include a P, because d−j≤k−t−1. They contain at most n−d P, so
a≥max(t,k−(n−d))=max(t,H) and r(a)>t. At zero, at least h D positions were
omitted and hence a≤d−h=b−1. Consequently r(a)>a as well. The D-first
geometric witness attains T. □

## Consequences

* At positive tolerance and h=n−k, H=k−1. Every nondecreasing rule pays
  the full b-th rank cost for that extreme event, even if most sampled
  sign counts lead to smaller actions.
* At positive tolerance with n≥2k+h−1, H=0. Any table with r(a)>a for all
  a<b has the full b-th rank risk. For k=4 and n=24, h=8, (1,2,3,4)
  has exactly the fixed fourth-rank worst tail, while (1,1,1,2) does not.
* n=5, k=3 and map (1,1,2) has positive-tolerance count 6 rather than
  the fixed-second-rank 7 at h=1; at h=2 it attains the full 3. Risk
  discounts at one tail do not extrapolate to another.
* Independent enumeration can be reduced for **one** positive-tolerance
  tail when r is nondecreasing and d is unknown. Replace every position
  1,…,h with D. For contributing samples those positions are no later
  than U; flipping P to D never removes a P after U and can only increase
  the rank. The all-D sample exception is impossible on a contributing
  sample, as it necessarily retains a later P. Positions after h+b−1
  affect the count only via their total D number by a suffix permutation
  bijection. Thus it suffices to check at most
  2^(b−1) (n−h−b+2) words instead of 2^n, independent of the DP. The
  reduction is not valid as stated for fixed d or for a joint mean.
* The sign-adaptive extension is not a license to choose the map after
  observing the current draw. The geometric witness uses a different
  feasible panel when the target tolerance regime or h changes.

Run `python -B monotone_ceiling.py` in this directory. Exhaustive direct
quadratic checks, n=2,…,9 and k≤5, include zero/off ranks and verify
4,230 comparisons per tolerance regime, 5,094 nonzero-rank equality
witnesses, and 4,120 positive-tolerance short-word reductions. These
tests support the derivation; they are not its proof.

