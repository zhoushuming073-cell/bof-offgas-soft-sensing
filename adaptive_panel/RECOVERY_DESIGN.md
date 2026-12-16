# Round two: what if some reference records are cheaper?

**Design note before computing the round-two cost frontier.** The revision is
retrospective: all first-round data, unit record counts and outcomes have
already been seen. This document does not change the original analysis lock.
The new decision is about *which* four units to label, not about using more
target labels to pick a model.

## A risk law for nonuniform reference recovery

Take the event, strict inequality, fitted action and fixed rank table in
Theorem 1 of the first-round manuscript. Let p be a probability distribution
on k-subsets of the n fixed units. It may use known row costs, but not
unobserved references. Keep the same policy on every draw. Take the
supremum over all feasible panels, including all assignments of signs and
cap ranks to named units; no bound on the unknown response is imposed.

1. Let one panel attain the worst tail for the uniform design. If its
   assignment is permuted uniformly over named units, any fixed subset
   samples a uniform k-subset of the original. Its *average* risk under
   any p is the original uniform optimum. Its maximum over assignments
   is at least this average. Thus uniform sampling minimizes worst risk,
   including for the sign-adaptive table. The same argument applies under
   fixed prediction vectors once the fixed-vector witness is established.
2. For constant rank b (with the all-adverse exception), put m=h+b−1.
   The exact risk for p is

       max over sets H of size m:  sum_{C: |C ∩ H| < b} p(C).

   At least h omissions before the b-th sample are necessary. Conversely,
   put H first, take every sign favorable and use geometric spacing. This
   realizes the condition simultaneously for every C at any c≥0. This
   formula does not assume exchangeability of the realized sample.
3. At b=1 the uniform law is the *only* minimizer if h≥k or h=n−k.
   Equality requires all avoidance probabilities to be equal by averaging
   over H. With f(C) the deviation from uniform, sums of f over k-subsets
   of every set of size l=n−h then vanish. For l=k this is immediate.
   For k≤l≤n−k, compare two l-sets obtained by adding i or j to the
   same (l−1)-set avoiding both. The (k−1)-subset function
   f(T+i)−f(T+j) sums to zero on all those (l−1)-sets. Induct on k
   in a universe of size n−2, starting with the empty set. It follows
   that all swap differences are zero; all f are equal and sum to zero.
   Conversely if h<min(k,n−k), there are strictly fewer avoidance
   equations than unknowns. A nonzero null vector sums to zero by adding
   the equations. A small perturbation along it preserves probabilities.
   This is an application of the classical inclusion-matrix rank property,
   not a claim of a new matrix theorem.

## Cost-tilted designs

Let w_i be a known nonnegative cost and W(C)=sum_{i in C} w_i.
Give each C probability proportional to any nonincreasing, nonnegative
function g(W(C)) of *total* cost. With unrestricted signs and fixed b,
a worst H is the m most expensive units. To see this, swap cheap i in H
for expensive j outside. The only changed contributions arise from draws
with b−1 hits among the other members, selecting just one of i,j. A draw
with i now enters, a matched draw with j leaves. Its mass cannot be larger
than the mass entering. Repeated swaps prove the assertion, ties included.

Every such design is a mixture of uniform draws under hard total-cost
ceilings. For distinct W-levels t_1<...<t_J, let N_j count eligible
draws at level t_j or below. Normalize g so its masses sum to one and
set g(t_{J+1})=0. The weight on ceiling j is
N_j [g(t_j)−g(t_{j+1})]. Telescoping verifies the representation.
The expensive H is common to every ceiling, so risk as well as expected
cost is affine in these mixture weights. The exact least expected cost
subject to a risk budget is found among single feasible ceilings and
two-ceiling segments crossing the budget. This uses an elementary
two-constraint LP; it does not optimize over arbitrary subset designs.

## Retrospective computation plan

- Population A (n=24). Cost proxy w_i: available paired hourly rows in
  each week, assumed known from the record mask before recovering values.
  This is not personnel time, money or a deployment cost estimate.
- Freeze k=4, b=1, h=8, c=.01, risk ceiling 1/5 as in the first design.
  Enumerate every 4-subset exactly. Compare equal sampling, a ceiling
  of 576 rows (=4 × 6 × 24), and the least expected burden over the
  monotone-total-cost class above. Also report the lightest feasible
  hard ceiling if one exists; no monotonicity in ceiling risk is assumed.
- Calculate all exact frontier counts, verify optimality with a rational
  supporting inequality and test the exchange rule against arbitrary
  small subset designs. Report observed single-breach frequency, gain
  and batch tail separately from the extremal risk. Keep negative results.
- Invert the uniform rank-one design for h fixed in {1,2,4,8} at the
  same budget; changing k changes the number of omitted units.
- The cost and inverse analyses, plus a separate research-team study
  of fixed quotas, are extensions motivated by first-round limitations.
  None is a new BOF dataset or a replacement primary endpoint.
