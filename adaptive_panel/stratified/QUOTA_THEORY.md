# Design-exact fixed-quota extension for a shared rank-capped action

Notation and loss match the companion manuscript. For unit i, frozen paired moments (B_i,A_i,Q_i) yield gain g_i(x)=2A_ix-Q_ix² and largest safe mixture s_i at tolerance c≥0. Q_i>0 and A_i²≤B_iQ_i. Label D if A_i≤0 and P otherwise. Select x by clipping unique sample minimax regret at the r(a)-th smallest sampled s, where a is the total sampled D count; r(k)=0 and rank zero means off. All k labels are entire calibration units.

## Count, recurrence and sharpness

Let the known metadata partition n units into G groups of sizes n_g. Independently draw k_g units without replacement in each group. Allow k_g=0 or n_g, with total 1≤k<n. Every admissible subset has weight 1/Z where Z=∏_g C(n_g,k_g). No independence of model residuals or chronology within/between strata is required. Both the fixed quotas and the rank map are stipulated before labels and the random draw. The cap ordering and signs are unrestricted across strata; if additional restrictions on a fitted model exist, the bound may be conservative.

Fix the unknown population vector d=(d_g) of D counts by stratum. An order is a word in (g,D)/(g,P), totals T=(d_g,n_g−d_g)_g. At zero allowance all D caps are zero and hence globally first, with arbitrary admissible group tags within the D and P blocks. For positive allowance all cap orders are feasible by the moment construction of the companion Theorem 1, independently of which unit labels carry group tags.

For an omitted pivot at position i with prefix state p=(p_{gD},p_{gP}) before it and successor z=p+one(g,sign), suffix T−z=s. For each group choose integers u_g,v_g,w_g,y_g ≥0 summing to k_g: respectively sampled before-D, before-P, after-D, after-P. The number is

    W(p,z;t) = Σ ∏ C(p_gD,u_g) C(p_gP,v_g) C(s_gD,w_g) C(s_gP,y_g),

summing only tuples with t=Σ(u_g+v_g), y=Σy_g≥1, a=Σ(u_g+w_g), t<r(a), and either c>0 or a<r(a). Impossible terms count zero. For the tail use t=i−h. Set F(0)=0, propagate F(z)=max over admissible predecessors p of F(p)+W(p,z;i−h), and read at z=T. At c=0, a P edge may only follow a prefix with all D units placed. For the expected breached fraction replace each edge weight by Σ_t W and use Z(n−k) instead of Z. If d is unknown, maximize these integers over all d; denominators do not depend on d.

Each calibration subset has exactly one h-th omitted unit. Passing (not just satisfying the rank inequality) requires some sampled P later than the pivot; at c=0 a rank within the D tie forces the action off. Therefore the summed count over pivots is an upper bound on that one complete word. A single geometric panel attains the sign/ordering criterion at every draw, regardless of its group tag. Every feasible prefix vector has a completion and the suffix reward depends on p,z,T, not the previous order, so the additive recursion gives the optimum. These arguments also prove sharpness for cases with known d; any post-hoc measured d is not a selectable guarantee.

For a direct implementation, the number of states at fixed d is ∏_(g)(d_g+1)(n_g−d_g+1), with ≤2G outgoing transitions; local sums involve ≤C(k_g+3,3) tuples and a convolution of the before/total-adverse indexes and later-favorable flag. The number of admissible states can grow rapidly with many strata. The guarantee is for the exact reveal design, not for arbitrarily stratified or adaptively chosen calendar periods.

## Fixed-rank cross-check

Let r(a)=b for a<k and 0 otherwise. For the h-th omission at i=h+t, t<b is equivalent to at most b−1 labels among the first H=h+b−1 cap positions: these H must contain at least h omissions. Once all signs are P, the h-th omission is necessarily followed by a sampled P because t<b≤k, so this ordinary rank bound is sharp at c≥0. For the first H positions allocate H_g to group g with 0≤H_g≤n_g and ΣH_g=H. Maximize over allocations the probability that the sum of independent X_g∼Hypergeom(n_g,H_g,k_g) is ≤b−1. This does not require the adverse DP. All-P need not attain the bound for adaptive tables. In particular for b=1 the counts are max_Hg ∏C(n_g−H_g,k_g).

### One rank-one word attains the entire profile

For b=1 and unknown signs, the h-tail is the product of the avoidance factors for the first h cap positions. A stratum of size n_g and quota k_g contributes the n_g−k_g successive factors (n_g−k_g−j)/(n_g−j), 0≤j<n_g−k_g. Each sequence is nonincreasing. Merge the sequences in descending order, keeping the original order of within-stratum ties, and assign their stratum tags to an all-P word. Its first h positions maximize the product over every permissible allocation: the h largest factors are themselves available as prefixes of the strata's lists. Append the remaining cap positions arbitrarily. This **single** word attains all h-tail maxima, so summing them and dividing by n−k gives the sharp mean. This property is not assumed for nonconstant ranks or known adverse compositions.

## A smaller shortcut for the first relaxation from rank one

At positive allowance and total k≥2, let r(a)=1+1{a=k−1} for a<k; all-D is off. Put h low-cap positions before a pivot of stratum p at position h+1. Let H_g allocate those positions, L_g=n_g−H_g−1{g=p}, and j_g be the number of D labels in the suffix of length L_g. An optimal word may take the first h signs all D and the pivot P. This preserves or increases the baseline contribution (a baseline success samples none of the first h and needs some P after them) and the relaxation contribution (one sampled D before the pivot, pivot omitted). Thus the score at this fixed structure is

    ∏ C(n_g−H_g,k_g) − ∏ C(j_g,k_g)
    + Σ_(g,s) H_g (L_s−j_s) ∏_i C(j_i,k_i−1{i=g}−1{i=s}).

The first line counts samples with no hit among the first h, excluding all-D after them. The second chooses one earlier D in g and one later P in s, with all remaining sampled units D in the suffix. It also includes g=s with both quota decrements. The two sets are disjoint; maximize over H,p,j. This is a positive-tolerance result; at c=0 with k=4 the extra rank at a=3 still sits in the D tie. Its weighted sum across quota types uses one common (H,p,j) and applies when a quota is randomized ex ante, not adapted after reading labels.

## Why no worst-case insurance for earlier-only labels

For deterministic C, c>0, if any a<k has r(a)>0, choose that many D among the known sampled indexes. Assign every omitted index a lower cap than every sampled index. Place a sampled P at the end and realize these caps geometrically. The t=0 criterion is satisfied at the last omission and all n−k omitted units can breach. The worst probability is therefore one for every h. At c=0, if r(a)>a for some a<k, choose a sampled D, make every omitted unit D, and put sampled P after D. The same conclusion holds. Otherwise ranks never escape the zero tie and the rule always switches off. A chronological prefix is a useful empirical stress test, but temporal predictability/stability is additional structure, not a consequence of the finite-population bound.

## Relation to existing work

- [Wieczorek, Design-based conformal prediction, Survey Methodology 49 (2023), 443–473](https://www150.statcan.gc.ca/n1/pub/12-001-x/2023002/article/00007-eng.htm) uses survey-design probability and strata/weights for predictive coverage. It motivates making the random design explicit. Our event is the number of omitted losses of a single common action obtained from the sample, not coverage of an individual random test response.
- [Lee, Tchetgen Tchetgen and Dobriban, Batch predictive inference, Annals of Statistics 54 (2026), 3000–3027](https://doi.org/10.1214/26-AOS2678), [arXiv v5](https://arxiv.org/abs/2409.13990v5), applies DP to batch functions of ordered scores. What differs here is one least-favorable sign/stratum word and optimizer attainability for all quota draws, not DP or batch inferential targets in general.
- [Ottoboni, Stark, Lindeman and McBurnett, SUITE, E-Vote-ID 2018](https://doi.org/10.1007/978-3-030-00419-4_12), [open preprint](https://arxiv.org/abs/1809.04235) is prior work on nuisance results across strata. An audit tests a preexisting discrepancy/total; the correction in this paper is chosen from sampled alignments and itself changes the number of violating units. Hypergeometric convolution and allocation by strata are standard tools, not original claims.

For an unrestricted class, a uniform label-independent size-k draw is weakly minimax by permuting any extremal witness and averaging over named units. Fixed quotas may be required to ensure access or coverage, not because they lower the distribution-free worst-case bound versus pooled SRS. Empirically either design can be better on a particular panel; the same calibration-label count does not imply the same number of reference records or deployment cost.
