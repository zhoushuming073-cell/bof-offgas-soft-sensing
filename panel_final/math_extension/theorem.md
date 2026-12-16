# Research note: exact bounded-range phase diagram for the first relaxation

**Status.** New, separate derivation for independent checking. It is not a result from the reviewed snapshot, an empirical inference, or a publication-priority claim. The formal decision on the original paper does not depend on this note.

## Setting and statement

Use the same minimax-regret fit, one correction \(x\in[0,1]\), and the first relaxation of rank one:
\(r(a)=1+\mathbf1\{a=k-1\}\) for \(a<k\), \(r(k)=0\). Let \(n>k\ge2\) and \(1\le h\le n-k\), and sample a uniform size-\(k\) subset. Fix **equal** \(Q_i=Q>0\). Assume exact parallel residuals \(e_i=\theta_i u_i\), automatic for one nonzero scalar prediction difference per unit. Require
\[
 \theta_i\ne0,\qquad \max_i|\theta_i|/\min_i|\theta_i|\le R,\quad R\ge1.
\]
There is no restriction on the common scale. The sign total is unknown. These are assumptions on the unknown labels, not observables inferred from the unlabelled mask.

Write
\[
 \beta=\sqrt{1+c}-1,\ \gamma=\beta+2,\ 
 \rho=\beta+\sqrt{\beta^2+2\beta},\
 M=\max(1,\rho),\
 K=\frac{2\gamma(\beta+\gamma)}{\beta}M,\quad c>0.
\]
Then \(0<\beta<\rho\le M<K\). Define \(T=\binom{n-h}{k}\), \(L=n-h-1\) and
\[
 B_\delta=T+\max_{k-2\le j\le L}
 \left[h\binom j{k-2}(L-j)-\binom{j+\delta}k\right],
 \quad\delta\in\{0,1\}.
\]
The exact maximum number of draws with at least \(h\) strict breaches, over the whole restricted class, is, for \(k\ge3\),
\[
 \boxed{
  \begin{cases}
 0 & R\le\beta,\\
 T & \beta<R\le M,\\
 B_1 & M<R\le K,\\
 B_0 & R>K .
 \end{cases}}
\]
Read each interval only on \(R\ge1\). The two upper plateaus can coincide (e.g., \(L=k-1\)); strict separation is not asserted universally. For \(k=2\) replace the rule above by \(0\) if \(R\le\beta\), \(T\) if \(\beta<R\le \rho\), and \(T+hL\) if \(R>\rho\). Divide counts by \(\binom nk\). The thresholds are one-sided because crossing the cap is strict, and the shape at \(R=1\) can matter.

## Proof

Divide regrets by the common \(Q\). The cap of a positive residual \(P\) is \(\min(1,\gamma\theta)\); that of a negative residual \(D\) is \(\min(1,\beta|\theta|)\). For \(v=[\theta]_0^1\),
\[
 R_\theta(x)=(x-\theta)^2-(v-\theta)^2.
\]
An adverse residual of magnitude \(d\) has regret \(x^2+2dx\). In a mixed sample, if the unconstrained fit exceeds \(x\ge0\), every active regret at \(x\) has negative derivative. At least one positive residual \(z>x\) therefore satisfies
\[
 z^2>2x(z+d) \tag{1}
\]
for **every** sampled adverse magnitude \(d\), since its regret is at most \((z-x)^2\) while the adverse regret has positive derivative. This is necessary even if \(z>1\). For our constructions all residual magnitudes can be made smaller than one and all caps unsaturated. In that case a positive residual \(z>x\) satisfying (1) for the largest adverse magnitude suffices: positive terms with nonnegative slope have regret at most \(x^2\). If every sampled residual is positive and exceeds \(x\), the fit also exceeds \(x\).

### Low ranges

Let \(m=\min|\theta_i|\). Every cap is at least \(\min(1,\beta m)\), whereas the fit is at most \(\min(1,Rm)\). Thus \(R\le\beta\) gives zero. For \(R>\beta\), \(h\) adverse residuals of magnitude \(m\) and \(n-h\) positive residuals of magnitude \(Rm\), with \(m\) sufficiently small, attain at least \(T\) draws (all positive samples).

If any mixed sample breaches, (1) implies \(R^2>2\beta(R+1)\), or \(R>\rho\). For this deduction a breached cap is strictly below 1, so \(x\ge\beta m\); divide (1) by \(m^2\) and use that \(z^2/(z+m)\) increases in \(z>0\). If mixed samples cannot breach, positive-only draws can contribute at most \(T\), since rank one must avoid the first \(h\) cap positions. When \(k\ge3\) and \(R=1\), any mixed sample is capped at the common adverse cap: even an elevated rank two leaves at least two adverse units sampled. There is no lower omitted cap. These arguments establish both low branches.

### Universal counting envelope

Order by cap, breaking ties deterministically. Let \(x_0\) be the count of D in the first \(h\), let \(p\) be the cap of position \(h+1\) (the pivot), let \(\delta\) indicate that this pivot is D, and let \(j\) be the number of D strictly in the \(L\)-position suffix. Two disjoint classes can attain the event:

1. No draw from the first \(h\). There are at most \(T-\binom{j+\delta}{k}\) contributors, since all-adverse samples turn off.
2. Exactly one draw before the \(h\)-th omission, so that the pivot is omitted. The fitted action must exceed \(p\). The sampled rank must be two, and the unique sampled P must lie strictly after the pivot: the fit never exceeds the largest sampled individual optimum and each individual optimum is bounded by its cap. Thus the selected prefix unit is D, and the count is at most \(x_0\binom j{k-2}(L-j)\).

This proves the upper bound \(B_0\) using \(x_0\le h\) and \(\delta\ge0\). If \(j<k-2\) or there is no second-class success, the count is at most \(T\), while each \(B_\delta>T\) by \(j=k-2\).

For \(k=2\) the second class requires no suffix D, and the universal bound simplifies to \(T+hL\). If \(R>\rho\), take \(h+1\) adverse residuals of magnitude \(m\) and \(L\) positive residuals of magnitude \(Rm\) at small scale. All positive-only samples and every mixed sample attain the event by (1) at \(\beta m\), since rank two selects the positive cap. Their total is \(\binom L2+(h+1)L=T+hL\). This completes the two-unit case.

### The extra unavoidable deficit when \(k\ge3\)

If the pivot is D, the first-class deficit is at least \(\binom{j+1}k\) already. Suppose instead it is P and there is some success of the second class. Then \(0<p<1\), its residual is exactly \(p/\gamma\), and the successful second-class sample includes a suffix D of magnitude at least \(p/\beta\) because \(k-2\ge1\). Applying (1) at \(p\) shows a sampled P of magnitude strictly above \(p(1+\sqrt{1+2/\beta})\). Therefore
\[
 \max|\theta_i|\ge p\max(1/\beta,1+\sqrt{1+2/\beta})=pM/\beta. \tag{2}
\]

Now consider a first-class sample drawing the pivot P and \(k-1\) suffix D. If it achieves \(h\) breaches, the action must exceed the largest cap \(t\) in the first \(h\). Each suffix D in it has magnitude at least \(p/\beta\). Inequality (1) applied to the only P requires
\[
 t<\frac{\beta p}{2\gamma(\beta+\gamma)},\qquad
 \min|\theta_i|\le t/\beta < \frac{p}{2\gamma(\beta+\gamma)}. \tag{3}
\]
The first inequality implies \(t<1\), so the second follows whether or not the first \(h\) include P units. Combining (2) and (3) demands \(R>K\). Consequently, when \(R\le K\), **all** \(\binom j{k-1}\) pivot-only-positive first-class samples fail if any second-class sample succeeds. Together with the all-adverse failure count \(\binom jk\), this gives \(\binom{j+1}k\), exactly the deficit needed for \(B_1\).

### Attainment of the middle and upper branches

For \(R>M\), fix a maximizing \(j\) of \(B_1\). Assign successive blocks of lengths \(h,1,j,L-j\) the residuals
\[
 -m,\quad-\lambda m,\quad-\lambda^2m,\quad Rm,
\]
where \(1<\lambda\) is sufficiently near 1 that \(\lambda^2<R\) and \(R^2>2\beta\lambda(R+\lambda^2)\). Such \(\lambda\) exists by \(R>\rho\) and \(R>1\). Take \(m>0\) small enough to avoid clipping. The four blocks are in strict cap order across blocks. Inequality (1) at pivot \(p=\beta\lambda m\) guarantees the fit of every mixed sample containing a P exceeds that pivot. In the first class, all samples except all-adverse samples therefore cross the first \(h\) caps. In the second class, the only earlier selected cap lies in the first D block; rank two clears the pivot. Thus the count is exactly \(B_1\).

For \(R>K\), fix a maximizing \(j\) of \(B_0\), select \(\lambda>1\) with \(K\lambda^2<R\), and use the same four block lengths with residuals
\[
 -\frac{p}{2\gamma(\beta+\gamma)\lambda},\qquad
 \frac p\gamma,\qquad
 -\frac{\lambda p}\beta,\qquad
 \frac{\lambda p M}\beta .
\]
Here \(p>0\) is sufficiently small to avoid all clipping. The maximum-to-minimum ratio is \(K\lambda^2\); the four caps are in strict block order. For first-class samples containing only the pivot as a positive, its squared residual beats \(2t(p/\gamma+\lambda p/\beta)\) because
\((\beta+\gamma)\lambda>\beta+\lambda\gamma\). For a sampled final-block P, its magnitude \(z=\lambda p M/\beta\) beats (1) at \(p\) even against the largest adverse residual: put \(H=M/\beta\), note \(H^2\ge2(H+1/\beta)\), and use \(\lambda>1\). In a first-class sample containing the pivot and another P, use this last comparison at the lower level \(t\) (not at \(p\)); all sampled positives lie above \(t\). Second-class samples omit the pivot. Both counts are attained. This completes the proof.

## Numerical implications and limits

At \((n,k,h,c)=(24,4,8,0.01)\), \(\rho\approx0.10498756\), \(M=1\), \(K\approx1616.00999993812\). The diagram is

| Allowed ratio | Sharp numerator | Probability, denominator 10,626 |
|---|---:|---:|
| \(R=1\) | 1,820 | 17.13% |
| \(1<R\le K\) | 3,338 | 31.41% |
| \(R>K\) | 3,422 | 32.20% |

For \(B_0\) the unique maximizing \(j=9\) gives 3,422; the runner-up \(j=10\) gives 3,410. For \(B_1\), \(j=9\) gives 3,338 and \(j=10\) gives 3,290. Hence reaching 3,422 requires all first eight positions D (otherwise the strictly positive extra term shrinks), a P pivot (otherwise 84 further baseline draws fail), nine suffix D and six suffix P. Within-suffix order need not be unique. Every pivot-only-positive plus three suffix D draw and every second-class draw must then succeed. This gives the necessary ratio bound without assuming the construction is unique.

For the same endpoint, rational witnesses after common division by 5,000 are:

- \(R=1:\) eight \(-1\), sixteen \(+1\).
- \(R=1.1:\) eight \(-1\), one \(-1.01\), nine \(-1.02\), six \(+1.1\).
- \(R=1617:\) eight \(-1\), one \(+4.022\), nine \(-1617\), six \(+1617\).

They were verified at the exact rational \(c=1/100\) without floating comparisons. A near-neighbor change \(4.022\to4.021\) in the last witness loses all 84 pivot-only-positive cases: large range alone does not force the high count on a given panel; it permits an attaining panel.

As \(c\downarrow0\), \(K\sim16/c\). For fixed finite \(R>1\) and \(k\ge3\), the worst count is eventually \(B_1\), the D-first limit. Unrestricted labels can produce \(B_0\), strictly larger in this example. This does **not** imply that a particular bounded panel attains the bound, or that original sensor series satisfy equal \(Q\), parallel residuals or a known ratio. For unequal \(Q\), one-record formulas change; for nonparallel residuals, the cap can depend on energy orthogonal to the prediction difference. A bound on \(|\theta|\) then does not control the cap in the same way.

The companion script checks 1,960 exact constructive parameter cases and 322,135 grid comparisons across 39,710 signed multisets. These finite checks support, but do not replace, the proof.
