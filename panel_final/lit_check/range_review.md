# Independent review: bounded-range staircase and the first-relaxation proof

**Assessment:** Mathematically supported under the stated restrictions. This is a separate methods extension, not the basis for passing the original manuscript and not evidence about real BOF data. I checked the proof in math_extension/theorem.md before running the independent checks below. I found no theorem-level contradiction. Keep the physical assumptions and the one-sided inequalities visible.

## 1. The phase diagram survives adversarial checks

The hypothesis is a bound on the ratio \(\max_i|\theta_i|/\min_i|\theta_i|\), where \(\theta_i=A_i/Q_i\) and the residual vector must be \(\theta_i u_i\). It is **not** a bound on the hardware’s raw concentration range; it implies \(B_i/Q_i=\theta_i^2\). The \(Q_i\)'s really must be equal to derive the stated thresholds. Dividing each unit's regret by its own \(Q_i\) would generally change the fitted minimax action. The common magnitude scale is allowed to be arbitrarily small for the witnesses. An absolute noise/resolution floor, a fixed adverse total, a known nonparallel component, a nonuniform draw, or a different rank rule is a different problem. No claim is made for \(c=0\) by evaluating a formula with \(\beta=0\).

**Derivative and saturation.** For a mixed sample, if \(m_C>x\) in \([0,1)\), each active regret has strictly negative slope. Any such active positive unit has residual \(z>x\) and regret at most \((z-x)^2\), even when \(z>1\); every adverse regret is \(x^2+2dx\), with strictly positive slope. Thus \(z^2>2x(z+d)\) is necessary. For unsaturated witnesses it is sufficient when checked against the largest adverse magnitude: the only other nonnegative-slope positive terms are bounded by \(x^2\). This is why the upper bounds cover clipped \(v_i,s_i\) even though all extremal witnesses are deliberately small enough to avoid clipping.

**Boundary cases.**
- At \(R\le\beta\) every possible fitted optimum is below or equal to every cap; equality is harmless. When \(R>\beta\), samples taking only positives attain the baseline \(T\) on an appropriate panel. Mixed samples cannot cross a cap when \(R\le\rho\).
- With \(k\ge3,\ R=1\), a rank-two mixed draw has at least two equally small adverse caps in the sample. It still cannot strictly cross an adverse cap; positives have no smaller caps. So the maximum is \(T\) for \(0<c<3\), and zero for \(c\ge3\).
- With \(k=2,\ R=1\), the only adverse draw in a mixed sample is bypassed by rank two. The maximum is \(T+hL\) for \(0<c<9/16\), \(T\) for \(9/16\le c<3\), and zero for \(c\ge3\). Indeed \(\rho=\beta+\sqrt c\), and \(\rho<1\) exactly when \(4\beta<1\). The endpoints \(9/16\) and \(3\) belong to the lower-risk branches by strictness.
- The pivot-\(\mathrm P\) deficit for \(R\le K\) is genuinely joint: a successful extra-class sample forces a high late positive relative to the positive pivot by (2), while a first-class sample with that pivot as its only positive forces a low cap in the first \(h\) by (3). Combining these needed inequalities yields strictly \(R>K\). They need not hold in the *same* draw, but must hold on the same panel. If there is no extra class, the count is at most \(T<B_1\). If the pivot is \(\mathrm D\), its extra missing baseline draws already produce the \(\binom{j+1}{k}\) deficit. Both large-range witnesses meet all inequalities with strict slack and use the same panel for all draws.
- \(B_1>T\) universally for \(k\ge3\), by \(j=k-2\). The two upper plateaus coincide exactly when \(L=k-1\), or when \(k=3,L=3\). Indeed their per-\(j\) objectives differ by \(\binom{j}{k-1}\). Equality requires \(j=k-2\) to maximize the \(B_0\) objective, and then also suffices. With \(\ell=k-2\), the \(B_0\) forward difference divided by \(\binom j\ell\) is
\[
 h\left[\frac{\ell(L-j-1)}{j-\ell+1}-1\right]-\frac{j-\ell}{\ell+1},
\]
strictly decreasing on \(\ell\le j<L\). Its first sign is that of \(\ell(L-\ell)-(\ell+1)\), yielding the criterion.

### Counterexamples to dropping the restrictions

1. **Dropping parallelism while retaining equal \(Q\) and \(R=1\).** Take \(n=4,k=3,h=1,c=.01,Q_i=1\), \(u_i=(1,1)\), and residual vectors \(e_i=(\theta_i+\sigma_i,\theta_i-\sigma_i)\) with \(\theta=(-.1,-.1,-.1,.1)\), \(\sigma=(0,.05,.1,0)\). The three adverse caps are distinct, strictly ordered and below .001, though the projected magnitudes are identical. The positive cap exceeds .2. Every mixed fit has \(m_C=.025\): orthogonal energy vanishes from regret but not from the tolerance cap. Two of the four draws (omitting one of the first two adverse units) breach under rank two, above the parallel-model \(T=1\).
2. **Dropping equal \(Q\) while retaining parallelism and \(R=1\).** Take \(n=3,k=2,h=1,c=1.25\) so \(\beta=1/2\); \(\theta=(-1/4,-1/4,1/4)\), \(Q=(1,1,6)\). Both mixed draws choose the positive cap at rank two. At the adverse cap \(x=1/8\) the positive regret is \(6/64\) whereas the adverse regret is \(5/64\); hence the fit is strictly above the adverse cap in both draws. There are two breaches among three draws, above the equal-\(Q\) prediction \(T=1\). This is not a consequence of measurement clipping.

The independent standard-library script range_check.py uses an integer-coordinate right derivative at each omitted cap, including saturated observed optima and caps. It does not invoke the bounded-range writer's grid implementation or the sign-order count to compute true breach events. Output range_results.json records 515,416 checks across 63,536 bounded signed multisets (481,958 checks with cap clipping), 280 constructive strict threshold cases including \(9/16\) and \(3\), and 5,456 equality-of-plateaus comparisons. No tested panel exceeded the predicted bound. These grids cannot prove global sharpness; the exact witnesses do.

### Additional corollary: changing the permitted allowance is not monotone even for the worst panel

Let \(K=K(c)\) for \(c>0\). Up to \(c=9/16\), \(M=1\), hence \(K=4(\beta+3+2/\beta)\), strictly decreasing there. For \(c\ge9/16\), write \(s=1+\rho\ge2\) and \(\beta=(s-1)^2/(2s)\). Simplifying gives
\[
 K/2=s^2+3s+5+\frac{8}{s-1}-\frac1s .
\]
The derivative is \(2s+3-8/(s-1)^2+1/s^2\); it is strictly increasing on \([2,\infty)\), negative at 2 and eventually positive. The unique global minimum is about 44.96706 at \(c\approx0.60509\). For fixed \(R\) above this minimum and distinct \(B_0>B_1\), the exact worst count as positive \(c\) increases has the consecutive branches
\[
 B_1 \ \to\ B_0\ \to\ B_1\ \to\ T\ \to\ 0.
\]
At either root of \(K(c)=R\) the lower \(B_1\) applies; \(\rho(c)\) and \(\beta(c)\) are strictly increasing with \(K(c)>M(c)\ge\rho(c)>\beta(c)\), so their crossings of \(R\) occur in the stated order. For \(R\) exactly the minimum there is no \(B_0\) interval. This is a property of the rule that changes its realized action with \(c\), not a claim that making a fixed loss test more permissive increases violations.

## 2. Nearby primary work; no matching range threshold found

- [Aronow & Lopatto, 2026 preprint, Theorems 1–3](https://arxiv.org/pdf/2605.20572) is a close general finite-population precedent for bounded outcomes. It derives sharp worst-MSE lower bounds on a product of known intervals, with design-unbiased totals and optimal choice of estimator/design. Here the range is a coupled ratio condition on residual slopes, the specified fitted selector is retained, and the object is the exact draw-based violation tail. Their endpoint minimax argument has no pivot-only-positive deficit.
- [Guggenberger, Mehta & Pavlov, 2026, §2.2, Proposition 1 and Comment 1](https://doi.org/10.1017/S0266466626100498) also combines bounded outcomes, finite samples and minimized worst regret. The result optimizes treatment decisions under possible bounded potential-outcome distributions for a target quantile, and in its principal setting the criterion does not prefer data-driven rules. It does not evaluate a sample-adaptive rank cap for scalar quadratic regrets or yield a stagewise count.
- [Seichter et al., 2017, abstract and calibration-model setup](https://doi.org/10.1016/j.aca.2016.11.025) already derive calibration-transfer error bounds with a fluorescence oxygen sensor and small numbers of standards, by assuming across-run normal calibration coefficients and propagating measurement uncertainty with a hierarchical Bayesian construction. This is not a design-based sharp finite-panel tail, nor a source for the rank and dynamic-range thresholds. [O’Neill 2025, Theorem 4](https://doi.org/10.1007/s44199-025-00125-y) handles the fixed rank law, and [Calafiore 2026, Assumptions 3.2–3.3 and Theorem 4.1](https://arxiv.org/pdf/2609.01355) requires projective acceptance (independently obstructed for the original selector). Neither numeric range nor calibration uncertainty should be claimed new as broad concepts.

This is a targeted literature screen, not a proof of priority. Scope: public scholarly search as of 2026-12-16 for bounded finite-population minimax, sample-discard, tolerance ranks, physical sensitivity and calibration-transfer uncertainty. The closest overlapping claims cited above were checked by primary theorem text or identified abstract. No prior formula with this specific combination of thresholds, sample composition and restricted realizability was found. Unindexed engineering papers, textbooks under other terminology, and alternatives with stronger distributional assumptions remain possible.

## 3. Short proof for the original first-relaxation formula

**What can be replaced.** The short-window algorithm replaces the computation of the optimum, including the general map with initial rank \(b\), by finite exact integer polynomial optimizations. It does *not* alone show the monotonicity \(x=H\); the additional geometric bound below does. It replaces Appendix A.1's longer chain, without new assumptions or weakening the analytical formula. This proof is for \(c>0\), arbitrary adverse total and \(r_*(a)=b+\mathbf1\{a=k-1\}\) for \(a<k\). Other deterministic positive nondecreasing rank maps starting at \(b\) dominate \(r_*\); that separate pointwise monotonicity argument is unchanged.

Let \(H=h+b-1,\ L=n-h-b,\ \ell=k-b-1\). Put \(x\) adverse positions in the first \(H\) and \(j\) in the suffix following position \(H+1\). We may choose that pivot favorable because it is omitted in the extra event, while making it favorable cannot harm the fixed-rank baseline. Move the \(x\) adverse prefix positions to the beginning, which weakly reduces every baseline pivot's adverse suffix count without changing extra cases. Thus the word is
\[
 \mathrm D^x \mathrm P^{H-x+1} [\text{suffix with }j\text{ adverse}],
 \qquad
 E(x,j)=\binom xb\binom j\ell(L-j).
\]
The total optimum exceeds \(T_b\) since \(x=H,j=\ell\) has no baseline loss and \(E(H,\ell)>0\). In any maximizer therefore \(x\ge b,\ j\ge\ell,\ P=L-j>0\).

Take a maximizer with largest \(x\). Suppose \(x<H\). Exchange the next favorable prefix position for an adverse one, and one suffix adverse position for a favorable one. The baseline cannot decrease: no adverse suffix count at a baseline pivot increases. The extra term must strictly decrease, since otherwise \(x+1\) also maximizes with a larger \(x\). Set \(J=x+1-b>0\), \(z=j-\ell\). If \(z=0\), changing the prefix position alone loses no baseline draw (a lost draw would need at least \(\ell+2>j\) other suffix adverse draws) and increases \(E\), contradiction. Otherwise the ratio for the exchange gives
\[
 \frac{E(x+1,j-1)}{E(x,j)}
   =\frac{x+1}{J}\frac{z}{j}\frac{P+1}{P}<1,
 \qquad
 q+\frac vP<1,\quad q=\frac{bz}{J(\ell+1)},\quad v=\frac{z}{\ell+1}.
\]
For the last inequality, the ratio first gives \(z[bP+(x+1)]<J\ell P\); now divide by \(J(\ell+1)P\) and use \(x+1\ge J\).

Instead change the prefix position **only**. A lost baseline draw sampled that former favorable as its only favorable after its pivot. With \(s\) earlier selections, it picks \(s\) of the first \(x\) adverse units and \(k-1-s\) suffix adverse units, for \(s\le x-h\le b-2\). Put \(w_s=\binom xs\binom j{k-1-s}\). On its positive support through \(b-1\), the ratio
\[
 \frac{w_{s-1}}{w_s}
   =\frac{s}{x-s+1}\frac{j-k+1+s}{k-s}\le q.
\]
Consequently the entire loss is at most \(\sum_{s\le b-1}w_s\le w_{b-1}/(1-q)\), strictly below the exact extra gain \(w_{b-1}P/v\) by \(q+v/P<1\). This is a contradiction, so \(x=H\).

When \(x=H\), the baseline loses exactly the all-adverse draws with \(s<b\) among the first \(H\) positions, since every favorable is after every baseline pivot. There are \(\sum_{s<b}\binom Hs\binom j{k-s}\) of these draws. Thus the total is
\[
 T_b+\max_{\ell\le j\le L}
      \left[\binom Hb\binom j\ell(L-j)
         -\sum_{s<b}\binom Hs\binom j{k-s}\right].
\]
Neither the exchange nor the final change is justified for fixed total \(d\) without an additional argument. Likewise the more general \(1\to2\) formula in short_window.md does not prove the analogous reduction for arbitrary \(b\to b+1\) switch points.

