# How the independent integer certificate works

## Object of the audit

For unit i of a **fixed** panel, let e be baseline residual and u the difference
between augmented and baseline predictions, paired on each record. Write
B = average(e²), A = average(eu), Q = average(u²)>0. A correction fraction
x∈[0,1] improves mean squared error by g(x)=2Ax−Qx². For c≥0 its strict harm
criterion is g(x)<−cB. Equality does not count. The upper end of the safe
interval is s=min(1,(A+sqrt(A²+cBQ))/Q). For Q=0 the formal root is undefined;
the audits assume positive energy and do not silently discard such units.

On the k calibration units, minimize the largest unit regret
max_i [max_{z∈[0,1]} g_i(z) − g_i(x)]. Each regret is a positive-curvature
quadratic, the maximum is strongly convex, and its unique minimizer lies
between the minimum and maximum unit optima. The upper cap on x is the
r(a)-th smallest calibration s, where a is the number of calibration A≤0,
and r is fixed before the uniform subset draw. Rank zero means x=0.
Intersecting the feasible interval clips the unconstrained optimum at the
cap. For an all-adverse sample the unconstrained optimum was already zero.
The audited risk is over size-k subsets of this fixed panel. It is not over
future time, new factories, the formation of the panel, or the training fit.

## Counting upper paths

Order by s, breaking ties deterministically. Letters D and P mean A≤0 and
A>0 respectively. Conditional on a word, a sample with at least h breaches
must have fewer than r(a) sampled positions strictly before the h-th omitted
position j and at least one sampled P strictly after j. The second condition
follows from the upper range bound on the unconstrained minimizer. It is
essential. At positive c these conditions can be attained simultaneously
for every subset of that word: take geometrically increasing s below one,
Q=1, A=0 and B=s²/c on D, A=s/(1+sqrt(1+c)) and B=A² on P. If the adjacent
ratio exceeds 2(1+sqrt(1+c)), the equal-curvature unconstrained midpoint
lies strictly above s_j whenever a later P was sampled. These moment triples
are feasible (two records with u=1 and e=A±sqrt(B−A²) suffice). This
attainment is mathematical, not a claim that any particular observed
instrument realizes the geometry.

Fix d, the total D count. Number letters from one. On appending position j
to a prefix containing x D letters, write z=x+1 for D and z=x for P. For a
single tail take t=j−h selected positions before j. For the numerator of the
mean fraction consider each omitted position j and **sum** over all feasible
t; this is an additive number of breaches per draw, not a sum of individually
optimized tails. For m=k−t the edge weight at t is

    Σ_{l,q} C(x,l) C(j−1−x,t−l) C(d−z,q) C(n−j−d+z,m−q)
            · 1{q<m, t<r(l+q)}.

Here C is a binomial coefficient, zero outside the feasible range; l and q
are the sampled D counts before and after j. If also conditioning on an
observed a, add 1{l+q=a}. For one tail only j=h,…,h+max(r)−1 are needed.
For a mean use j=1,…,n−1. Any sequence of feasible transitions can be
completed to a full word because every retained prefix of length i has D
count between max(0,d+i−n) and min(i,d). Every sample for a tail contributes
on just one edge; every breach for a mean contributes on just one edge.

A candidate bound is verified by nonnegative terminal potentials and
inequalities on **both** possible edges from every feasible state,

    F(j−1,x) ≥ weight(j,x,z) + F(j,z).

Summing along a path shows that no word exceeds its starting potential.
Check the bound against every possible start, and against every possible
total d if unknown. The witness is the separate lower proof, replayed by
integer quadratic comparisons on small panels. The solver constructs tight
potentials backwards. The verifier recomputes weights by a different sum:
condition on the total a first, then subtract all cases with no sampled P
in the suffix. It never calls the optimizer. For a single tail, across
unknown d, there are O(n²k) edges and at most O(k²) direct terms per edge;
for the mean there are O(n³) edges and at most O(k³) terms per edge.
These loose upper bounds count arithmetic operations, not integer bit cost.

Normalize by N=C(n,k), or by C(d,a)C(n−d,k−a) for conditional questions;
multiply either denominator by n−k for the mean fraction. Conditional
maxima over d therefore compare **ratios**, not raw numerators. The upper
proof and lower witness are for one target functional at a time.

## Zero tolerance, ties and the lower endpoint

At c=0 all D caps equal zero. Given a, the correction is zero if a≥r(a).
Otherwise there is a sampled P and minimax regret necessarily chooses a
strictly positive action before and after capping: at x=0 all active
regrets are from favorable units and have negative right derivative. All
d−a unsampled D therefore breach. Among the N=n−d positive units, K=k−a
are selected and the positive cap rank is R=r(a)−a. The maximum additional
count for a draw is the number of unsampled P before the R-th sampled P.
This is sharp by geometric spacing of the positive optima (ratio >4).
The corresponding mean numerator in this stratum, summed over draws, is

    C(d,a) [(d−a) C(N,K) + R C(N,K+1)].

The tail for h≤d−a counts every calibration sample in the active stratum.
Otherwise it counts the favorable rank tail for h−(d−a) additional omissions,
times C(d,a). Sum across permitted active strata. The exact lower endpoint
keeps only the forced adverse count: take A=0 on D and A=1 on every P at
unit energy. At strictly positive tolerance the minimum is zero for every
map: take sufficiently large finite B so all caps are one. These lower
endpoint statements concern minimax regret; a pooled-error rule can be
zero even when a favorable observation was sampled.

## Tests and limitations

- **dual_certificate.py** is the independent reference certifier. Its demo
  checks 16 positive/zero × tail/mean cases, including a noncontiguous
  worst word. It is a research check, not the repository's production API.
- **dp_crosscheck.py --reference** compares to unrestricted enumeration on
  small panels and an independent sign-mask oracle at the locked design.
  Without that option it expects an external module named certificate
  exposing the specified sharp API. Do not interpret the reference run as
  an audit of a particular future production commit.
- **marginal_crosscheck.py** independently evaluates a first-relaxation
  boundary by exchange, direct integer draws and potentials. In the
  supplemental test the analyst's callable matched 2,380 parameter cells,
  including the smallest maximizer j. Its SHA-256 at this comparison was
  ad69bf8c28f9907ac7258638cbdfbf9d2f9c5fbed3997bad948dc7209092b508.
