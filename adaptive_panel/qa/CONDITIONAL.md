# Conditional counts: a stress test for optimizer shortcuts

A small marginal guarantee is not necessarily a small guarantee given the
nonpositive count in the calibration sample. This note concerns an unknown
total sign count d, conditioned on seeing exactly a adverse records among
k draws. Let p=k−a and m=n−k, with a positive and p positive. The policy
is fixed; write r=r(a). Only strictly positive tolerance is considered unless
noted. This is a supplementary mathematical audit of the conditional API.

1. If r=0 the action is off. If r>a the supremal conditional risk is one
   for every h from 1 through m: set d=a+m, put D first, and condition on a.
   Every P is sampled and every omission is D, so the geometric witness
   breaches all m held-out records. The same argument works at zero.
2. If 1≤r≤q=min(a,p), the exact worst conditional law is the ordinary r-th
   sampled rank among q draws from q+m positions, minus r. Its tail is
   T(q+m,q,r,h)/C(q+m,q); the mean breach fraction is r/(q+1).
   This particular calculation does **not** hold at zero: the decision
   is then off whenever r≤a.
3. For p<r≤a both population-count endpoints can be strictly suboptimal.
   Searching only the smallest and largest d compatible with a is unsafe.

## Coupling proof for case 2

Given a, independently sample a of the d adverse units and p of n−d favorable
ones. Reveal sample indicators from left to right in cap order. After t<r
selections and j omissions, each sign still has at least q−t selected units
and at most m−j omitted units. The next position's conditional probability
of being selected is therefore at least (q−t)/(q−t+m−j). This is precisely
the ordinary q-of-(q+m) probability at the same history of counts. Couple
using a single uniform variate per position. Whenever the selected counts
are equal below r, the actual scan cannot fall behind on the next step.
When strictly ahead it can at worst tie. Hence it reaches r at least as
early as the reference scan, bounding every breach tail.

If a≤p, take d=a+m with all D first. All p P are sampled and the first
a+m positions have the reference law; every omission before the r-th
selected D satisfies the favorable-after condition. If p<a, take d=a and
put the p+m P first. Once again the first block has the reference law, and
every omission before the r-th selected P has a later sampled P. In either
case one geometric word attains all tails, and the ordinary expected fraction
is r/(q+1) by symmetry of the q+1 gaps.

## Counterexample for case 3

Let n=20, k=18, a=17, p=1, r=8, h=1. Possible totals are d=17,18,19.
Exhausting every compatible sign ordering and every pair of omitted records
by independent quadratic comparisons gives respective maximal probabilities

    2/3 ,  25/36 ,  116/171.

For d=18 the word D⁷ P² D¹¹ attains 25/36. Conditioning requires exactly
one D and one P omitted. Omitting one of the first seven D works with either
P omission (14 pairs). Omitting a later D works only if the first P is
omitted (11 pairs). Thus the interior optimum exceeds both endpoint values.
The reference DP uses a denominator specific to each d and must not optimize
the numerator alone. Run `python -B conditional_counts.py` to verify the
example and the small-parameter coupling-law checks using integer arithmetic.

