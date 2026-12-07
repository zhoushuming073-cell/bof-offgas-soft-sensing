# Stage 3 extensions — asymmetric certification, robustness, dependence, and cost-aware sampling

**Date:** 2026-12-06  
**Status:** Conditional derivations and proofs. T14–T18 are mathematical results under explicit assumptions; no BOF empirical validation or novelty claim is made. This note extends the existing Stage 3 working note rather than replacing it.

## 0. Audit of the existing T9–T13 note

The existing note 2026-12-06_honest_risk_certification.md was checked against the Stage 1–2 notation and its key algebra was independently re-derived.

- **T9:** The fixed-look interval and power bound are valid for independent representative observations, known structural intervals, known individual loss ranges, and a preselected sampled-stratum set. The condition \(2B<\gamma\) is a sufficient uniform-power condition for the midpoint-based interval.
- **T10:** The null/alternative indistinguishability construction and KL lower bound are valid in the stated endpoint-realizable Bernoulli submodel. The interior-probability condition and the requirement that no additional label-side information distinguishes the two worlds are essential.
- **T11:** The Hoeffding-supermartingale construction gives anytime false-certification control and the stated finite cap under the stated iid stream. It is a valid baseline, not a new sequential-testing principle.
- **T12:** The Cauchy–Schwarz allocation is optimal for the stated Hoeffding variance proxy under continuous allocations. Integer rounding and actual sequential cost optimality are separate issues.
- **T13:** Independent calibration data can protect against estimation error in a structural envelope by a union bound. This does not protect against an unboundedly misspecified transfer assumption.
- **Missing:** A general endpoint-based asymmetric-box obstruction, a finite-cap three-action confidence-sequence formulation, explicit bounded-misspecification/violation-mass robustness, and a valid temporal-dependence correction.

The T9–T13 results should therefore remain conditional. In particular, the multiple-stream sequential test literature is substantially more developed than the simple union-bound construction used in T11.

## 1. Setup for asymmetric structural intervals

For each stratum \(j=1,\ldots,K\), let
\[
\theta_j=\mathbb E_T[D\mid H_j],\qquad
\theta_j\in[a_j,b_j],\qquad
D_{j,k}\in[\underline d_j,\overline d_j],
\]
where \(r_j=\overline d_j-\underline d_j\) is the individual-observation range width and \(\pi_j=P_T(H_j)>0\), \(\sum_j\pi_j=1\). The estimand is
\[
\Delta=\sum_{j=1}^K\pi_j\theta_j.
\]
No symmetry around zero is assumed. Define aggregate structural endpoints
\[
A_0=\sum_j\pi_ja_j,\qquad B_0=\sum_j\pi_jb_j.
\]
A positive alternative \(\Delta\ge\gamma_+>0\), a negative alternative \(\Delta\le-\gamma_-<0\), and the null value zero are assumed feasible whenever the corresponding power or lower-bound statement is invoked.

For a sampled subset \(S\), write \(O=S^c\) and
\[
W_O=\sum_{j\in O}\pi_j(b_j-a_j).
\]
This is the total unresolved structural width left by never sampling strata in \(O\).

## 2. T14 — Exact fixed-subset obstruction for asymmetric boxes

**Theorem 14 (fixed-subset asymptotic identifiability).** Suppose the admissible law class permits every stratum mean in \([a_j,b_j]\) to be realized, and two worlds with identical observation laws on sampled strata can be constructed whenever their sampled-stratum means agree. Assume zero and \(+\gamma_+\) are both feasible in the aggregate box \([A_0,B_0]\). Then:

1. If \(W_O<\gamma_+\), sampling every stratum in \(S\) consistently is sufficient for eventual positive certification at any threshold \(\delta_+<\gamma_+-W_O\).
2. If \(W_O\ge\gamma_+\), no policy that samples only strata in \(S\) can uniformly have false-positive probability at most \(\alpha\) under \(\Delta=0\) and positive-certification probability at least \(1-\beta\) under \(\Delta=\gamma_+\), whenever \(1-\beta>\alpha\).

The analogous negative statement holds with \(\gamma_-\). To obtain asymptotic power in both directions, the exact structural requirement for a fixed sampled subset is
\[
\boxed{W_O<\min(\gamma_+,\gamma_-).}
\]

**Proof (sufficiency).** If the means in \(S\) are learned consistently, the limiting sharp identified interval is
\[
I_S(\theta_S)=
\left[
\sum_{j\in S}\pi_j\theta_j+\sum_{j\in O}\pi_ja_j,\;
\sum_{j\in S}\pi_j\theta_j+\sum_{j\in O}\pi_jb_j
\right].
\]
Its lower endpoint \(L_S\) obeys
\[
\Delta-L_S=\sum_{j\in O}\pi_j(\theta_j-a_j)\le W_O.
\]
Thus \(\Delta\ge\gamma_+\) implies \(L_S\ge\gamma_+-W_O>\delta_+\). The negative direction is symmetric.

**Proof (necessity).** Let
\[
A_S=\sum_{S}\pi_ja_j,\quad B_S=\sum_{S}\pi_jb_j,\quad
A_O=\sum_{O}\pi_ja_j,\quad B_O=\sum_{O}\pi_jb_j.
\]
We need a common sampled-stratum aggregate \(x_S\) and an omitted-stratum aggregate \(x_O^0\) such that
\[
x_S+x_O^0=0,\qquad x_S+x_O^0+\gamma_+=\gamma_+,
\]
with \(x_S\in[A_S,B_S]\), \(x_O^0\in[A_O,B_O-\gamma_+]\). Such a choice exists exactly when
\[
[A_S,B_S]\cap[\gamma_+-B_O,-A_O]\ne\varnothing.
\]
The intersection is nonempty because (i) zero is feasible, so \(A_S\le -A_O\); (ii) \(+\gamma_+\) is feasible, so \(\gamma_+-B_O\le B_S\); and (iii) \(W_O=B_O-A_O\ge\gamma_+\), so \(\gamma_+-B_O\le-A_O\). Choose stratum means realizing these aggregates. Make the complete observation laws identical on \(S\); vary only the unobserved strata. The policy then has the same transcript law under a null world and a \(+\gamma_+\) world, which contradicts \(1-\beta>\alpha\). The negative result follows by reflection. \(\square\)

This theorem is a sharp structural obstruction for a fixed sampled subset. It is not a finite-sample minimax theorem for adaptive policies that may later sample outside \(S\).

### One-sided asymmetry relative to a chosen reference center

A useful reference center \(c_j\in[a_j,b_j]\) need not be the interval midpoint. Define
\[
\rho_j^-=c_j-a_j,\qquad \rho_j^+=b_j-c_j.
\]
For reference-center imputation on unobserved strata,
\[
\widehat\Delta_S=
\sum_{j\in S}\pi_j\bar D_j+\sum_{j\in O}\pi_jc_j,
\]
the omitted-stratum bias satisfies
\[
\mathbb E[\widehat\Delta_S]-\Delta
=\sum_{j\in O}\pi_j(c_j-\theta_j)
\in[-B_O^+,B_O^-],
\]
where
\[
B_O^+=\sum_{j\in O}\pi_j\rho_j^+,\qquad
B_O^-=\sum_{j\in O}\pi_j\rho_j^-.
\]
Consequently, if the sampling error is bounded by \(\varepsilon\),
\[
\boxed{
\Delta\in
[\widehat\Delta_S-B_O^--\varepsilon,\;
 \widehat\Delta_S+B_O^++\varepsilon].
}
\]
The lower and upper corrections differ when the reference center is not the midpoint. This is useful when \(c_j\) is a source-device conditional-mean estimate; it must not be confused with a symmetric interval around zero.

## 3. T15 — Anytime-valid three-action certification

Assume independent representative draws within each stratum. Cross-stratum independence is not needed for the following union-bound construction. Let \(\alpha_+,\alpha_->0\) with \(\alpha_++\alpha_-\le\alpha\). For \(n\ge1\), define
\[
e^+_{j,n}=r_j\sqrt{\frac{\log(Kn(n+1)/\alpha_+)}{2n}},
\qquad
e^-_{j,n}=r_j\sqrt{\frac{\log(Kn(n+1)/\alpha_-)}{2n}}.
\]
The one-sided Hoeffding inequalities and
\(\sum_{n\ge1}1/[n(n+1)]=1\) imply
\[
P\{\exists j,n:\bar D_{j,n}-e^+_{j,n}>\theta_j\}\le\alpha_+,
\]
\[
P\{\exists j,n:\bar D_{j,n}+e^-_{j,n}<\theta_j\}\le\alpha_-.
\]
Intersect the running bounds with the structural intervals:
\[
\ell_j(n)=
\max\left\{a_j,\max_{1\le k\le n}
(\bar D_{j,k}-e^+_{j,k})\right\},
\]
\[
u_j(n)=
\min\left\{b_j,\min_{1\le k\le n}
(\bar D_{j,k}+e^-_{j,k})\right\},
\]
with \([\ell_j(0),u_j(0)]=[a_j,b_j]\). If any interval becomes empty, flag incompatibility between the data and structural assumptions; do not force a decision.

At global look \(t\), with counts \(n_j(t)\), set
\[
L_t=\sum_j\pi_j\ell_j(n_j(t)),\qquad
U_t=\sum_j\pi_ju_j(n_j(t)).
\]
For practical-value thresholds \(\delta_+,\delta_-\ge0\), use
\[
\widehat d_t=
\begin{cases}
+1,&L_t>\delta_+,\\
-1,&U_t<-\delta_-,\\
0,&\text{resource/time cap reached and neither boundary crossed},\\
\text{continue},&\text{otherwise}.
\end{cases}
\]
On the simultaneous coverage event, \(\Delta\in[L_t,U_t]\) at every look. Therefore
\[
\boxed{
P_\theta(\exists t:\widehat d_t=+1,\Delta\le\delta_+
\ \text{or}\ 
\widehat d_t=-1,\Delta\ge-\delta_-)
\le\alpha_++\alpha_-\le\alpha.
}
\]
At \(\Delta=0\), the probability of either non-abstaining decision is at most \(\alpha\). With a finite cap, the procedure always returns positive, negative, or abstain.

**Finite-cap power.** Pre-specify maximum counts \(n_j\) for \(j\in S\), and let \(O=S^c\). For \(\beta_+,\beta_->0\), define one-sided power radii
\[
v^+_{j,n}=r_j\sqrt{\frac{\log(Kn(n+1)/\beta_+)}{2n}},
\quad
v^-_{j,n}=r_j\sqrt{\frac{\log(Kn(n+1)/\beta_-)}{2n}}.
\]
A second alpha-spending argument gives simultaneous lower and upper sample-mean deviations with failure probabilities \(\beta_+\) and \(\beta_-\). On those events,
\[
L_{\rm cap}\ge
\Delta-W_O-\sum_{j\in S}\pi_j(e^+_{j,n_j}+v^+_{j,n_j}),
\]
\[
U_{\rm cap}\le
\Delta+W_O+\sum_{j\in S}\pi_j(e^-_{j,n_j}+v^-_{j,n_j}).
\]
Hence positive power at least \(1-\beta\) follows if
\[
W_O+\sum_{j\in S}\pi_j(e^+_{j,n_j}+v^+_{j,n_j})
<\gamma_+-\delta_+,
\]
and \(\alpha_++\alpha_-+\beta_+\le\beta\). The full simultaneous coverage event is needed here because an empty running intersection triggers abstention; controlling only the wrong-sign stop does not control this additional failure. Negative power follows analogously if
\[
W_O+\sum_{j\in S}\pi_j(e^-_{j,n_j}+v^-_{j,n_j})
<\gamma_--\delta_-,
\]
and \(\alpha_++\alpha_-+\beta_-\le\beta\). A convenient symmetric choice is
\[
\alpha_+=\alpha_-=\delta:=\min(\alpha/2,\beta/4),
\qquad \beta_+=\beta_-=\beta-2\delta.
\]
This is an anytime-valid three-action rule with explicit finite-cap power conditions. It is conservative because it spends error probability across strata and looks; PEAK is a mandatory stronger baseline for multi-stream testing.

## 4. T16 — Unequal label costs and continuous allocation

Let a label from stratum \(j\) cost \(c_j>0\). For a fixed sampled set \(S\), fixed counts \(n_j\), and independent stratified samples, define
\[
\widehat\Delta_S=
\sum_{j\in S}\pi_j\bar D_j+
\sum_{j\in O}\pi_jm_j,\quad
m_j=(a_j+b_j)/2,\quad
B_O=\frac12W_O,
\]
and
\[
V(n)=\sum_{j\in S}\frac{(\pi_jr_j)^2}{n_j}.
\]
Weighted Hoeffding gives one-sided statistical radii
\[
\varepsilon_{\alpha_+}=\sqrt{\frac{V(n)}2\log\frac1{\alpha_+}},
\qquad
\varepsilon_{\alpha_-}=\sqrt{\frac{V(n)}2\log\frac1{\alpha_-}}.
\]
The valid interval is
\[
L=\widehat\Delta_S-B_O-\varepsilon_{\alpha_+},\qquad
U=\widehat\Delta_S+B_O+\varepsilon_{\alpha_-}.
\]
The structural contribution to its full width is \(2B_O=W_O\).

For total label budget \(C=\sum_{j\in S}c_jn_j\), Cauchy–Schwarz yields
\[
V(n)C\ge
\left(\sum_{j\in S}\pi_jr_j\sqrt{c_j}\right)^2
=:Q(S)^2.
\]
Equality in the continuous relaxation occurs at
\[
\boxed{
n_j^*=
\frac{C\,\pi_jr_j}
{\sqrt{c_j}\,Q(S)}.
}
\]
Thus \(V_{\min}=Q(S)^2/C\). With power budgets \(\beta_+,\beta_-\), a sufficient positive-certification condition is
\[
W_O+\frac{Q(S)}{\sqrt{2C}}
\left[
\sqrt{\log(1/\alpha_+)}
+\sqrt{\log(1/\beta_+)}
\right]
<\gamma_+-\delta_+,
\]
and analogously for negative certification with \(\alpha_-,\beta_-\).

For a symmetric two-direction design, let
\[
K_{\alpha,\beta}=
\sqrt{\log(1/\alpha_+)}+\sqrt{\log(1/\beta_+)}
\]
with the same value for the negative direction. Minimizing the sufficient uncertainty bound at fixed \(C\) reduces to
\[
\min_{S\subseteq\{1,\ldots,K\}}
\left\{
\sum_{j\notin S}\pi_j(b_j-a_j)
+\frac{K_{\alpha,\beta}}{\sqrt{2C}}
\sum_{j\in S}\pi_jr_j\sqrt{c_j}
\right\}.
\]
This objective is separable. Include stratum \(j\) precisely when
\[
\boxed{
\frac{b_j-a_j}{r_j\sqrt{c_j}}>
\frac{K_{\alpha,\beta}}{\sqrt{2C}}.
}
\]
This threshold is exactly optimal for the displayed continuous Hoeffding-width proxy, not for all possible sequential policies. Integer counts require rounding (with additive cost at most \(\sum_{j\in S}c_j\) under ceiling) or an integer program.

A separate structural feasibility constraint is \(W_O<\min(\gamma_+,\gamma_-)\), from T14. If this fails, no amount of precision on the already sampled strata can give uniform two-direction power. The Stage 3 T12 information lower bound remains conditional on its endpoint-realizable interior-Bernoulli submodel; it is not a general lower bound for arbitrary industrial label laws.

## 5. T17 — Robustness when the transfer constraint is misspecified

### 5.1 Bounded additive misspecification

Return to the Stage 1 conditional-mean transfer assumption
\[
|\mu_T(w)-\mu_S(w)|\le\eta(w).
\]
Suppose it may fail by an unknown additive amount, but a defensible bound is available:
\[
|\mu_T(w)-\mu_S(w)|\le\eta(w)+\kappa(w),
\qquad 0\le\kappa(w)\le\bar\kappa(w).
\]
Let
\[
A_{\bar\kappa}(w)=
\max\{a(w),\mu_S(w)-\eta(w)-\bar\kappa(w)\},
\]
\[
B_{\bar\kappa}(w)=
\min\{b(w),\mu_S(w)+\eta(w)+\bar\kappa(w)\}.
\]
If \(A_{\bar\kappa}\le B_{\bar\kappa}\) target-almost-surely, replace the original conditional-mean interval by this enlarged interval and recompute the Stage 1 pointwise bounds \(q^-_{\bar\kappa},q^+_{\bar\kappa}\). Then
\[
L_{\bar\kappa}=\mathbb E_T[q^-_{\bar\kappa}(W)]
\le\Delta\le
\mathbb E_T[q^+_{\bar\kappa}(W)]=U_{\bar\kappa}.
\]
As \(\bar\kappa\) increases, \(L_{\bar\kappa}\) is nonincreasing and \(U_{\bar\kappa}\) is nondecreasing. Because the squared-loss conditional risk difference is \(2h(W)(\mu_T-c(W))\), it is \(2|h(W)|\)-Lipschitz in the conditional mean. For scalar \(\kappa\),
\[
\boxed{
L_\kappa\ge L_0-2\kappa\mathbb E_T|h(W)|,\qquad
U_\kappa\le U_0+2\kappa\mathbb E_T|h(W)|.
}
\]
Thus \(L_{\bar\kappa}>0\) or \(U_{\bar\kappa}<0\) is a robust certificate. The exact robustness radius can be reported as
\[
\kappa_+^*=\sup\{\kappa:L_\kappa>0\},\qquad
\kappa_-^*=\sup\{\kappa:U_\kappa<0\}.
\]
The Lipschitz expressions give conservative closed-form lower bounds on these radii; recomputing the clipped intervals gives sharper values.

If \(\mu_S\) is estimated and a simultaneous source-mean error envelope \(|\widehat\mu_S-\mu_S|\le e_S(W)\) is valid, replace \(\eta+\bar\kappa\) by \(\eta+\bar\kappa+e_S\). This is a deterministic sensitivity guarantee conditional on the stated envelope, not a way to infer \(\kappa\) from unlabeled target features.

### 5.2 A bounded fraction of transfer-violating target states

A different model allows the transfer restriction to fail on an unknown fraction of target feature mass. Let \(q^-_{\rm tr},q^+_{\rm tr}\) be the transfer-based bounds and \(q^-_{\rm phy},q^+_{\rm phy}\) the physical-support-only bounds. Then
\[
d_-(w)=q^-_{\rm tr}(w)-q^-_{\rm phy}(w)\ge0,\quad
d_+(w)=q^+_{\rm phy}(w)-q^+_{\rm tr}(w)\ge0.
\]
Represent the unknown violation propensity by a measurable \(g(W)\in[0,1]\), with \(\mathbb E_Tg(W)\le\rho\). On the violating fraction, only physical bounds are trusted. The sharp worst-case risk interval under this contamination class is
\[
\boxed{
L_\rho=\mathbb E_Tq^-_{\rm tr}
-\mathcal R_\rho(d_-),\qquad
U_\rho=\mathbb E_Tq^+_{\rm tr}
+\mathcal R_\rho(d_+),
}
\]
where
\[
\mathcal R_\rho(d)=
\sup_{\substack{0\le g\le1\\\mathbb E_Tg\le\rho}}
\mathbb E_T[g\,d(W)].
\]
Its dual representation is
\[
\boxed{
\mathcal R_\rho(d)=
\inf_{\lambda\ge0}
\left\{\rho\lambda+\mathbb E_T[(d(W)-\lambda)_+]\right\}.
}
\]
**Proof.** For every \(\lambda\ge0\) and \(0\le g\le1\),
\(g d\le g\lambda+(d-\lambda)_+\). Taking expectations and using \(\mathbb E g\le\rho\) gives the upper bound. Equality is attained by assigning violation mass first to states with the largest \(d(W)\), with fractional assignment at the threshold if necessary. This is the upper-tail allocation problem over an unknown bad-state set.

If \(L_\rho>0\) or \(U_\rho<0\), the sign is certified uniformly over every transfer-violation pattern of mass at most \(\rho\). At \(\rho=0\) this reduces to the transfer bound; at \(\rho=1\) it reduces to physical-support-only identification. If no finite \(\bar\kappa\) or \(\rho\) is defensible, the only honest fallback is the physical-only interval. Arbitrary structural misspecification cannot be repaired by a statistical confidence level.

The same robust interval can be used as the structural input \([a_j,b_j]\) in T14–T16. Statistical label uncertainty and structural misspecification must receive separate error/uncertainty budgets.

## 6. T18 — Temporal dependence and industrial sampling

### 6.1 Fixed-horizon block-spacing guarantee

For each stratum \(j\), suppose the heat-level paired-loss sequence \((D_{j,t})\) is strictly stationary, bounded in an interval of width \(r_j\), has mean \(\theta_j\), and is absolutely regular (\(\beta\)-mixing) with a known upper envelope \(\beta_j(g)\). Define the coefficient convention so that Berbee coupling of \(M_j\) observations separated by at least \(g_j\) time units to iid copies fails with probability at most
\[
(M_j-1)\beta_j(g_j).
\]
This requires the stratum-specific sampled sequence to retain the stated mixing property; arbitrary outcome-dependent selection of times is not allowed.

Choose a finite cap \(M_j\) and a gap \(g_j\) satisfying
\[
(M_j-1)\beta_j(g_j)\le\delta_j.
\]
For \(1\le n\le M_j\), spend statistical error
\[
\alpha_{j,n}=\frac{\alpha_j}{n(n+1)},\qquad
e_{j,n}=r_j\sqrt{\frac{\log(2n(n+1)/\alpha_j)}{2n}}.
\]
Couple the full \(M_j\)-sample sequence to iid copies. On the coupling-success event, Hoeffding plus a union bound over all looks applies. Hence
\[
\boxed{
P\{\exists n\le M_j:|\bar D_{j,n}-\theta_j|>e_{j,n}\}
\le\alpha_j+\delta_j.
}
\]
If \(\sum_j(\alpha_j+\delta_j)\le\alpha\), the stratified aggregate intervals have simultaneous coverage at least \(1-\alpha\) across all strata and all looks up to their caps. This supports the T15 three-action rule with a finite time horizon.

**Infinite-horizon variant.** Choose gaps \(g_{j,k}\) for the \(k\)-th sampled heat such that
\[
\sum_{k=2}^\infty\beta_j(g_{j,k})\le\delta_j.
\]
Sequential Berbee coupling then gives an iid sequence except on an event of probability at most \(\delta_j\); combine it with the usual summable alpha-spending confidence sequence. For geometric mixing \(\beta_j(g)\le C_j e^{-g/\tau_j}\), one valid schedule is
\[
g_{j,k}\ge\tau_j\log\frac{C_jk(k-1)}{\delta_j}.
\]
This produces logarithmically increasing separation and potentially large calendar-time cost.

For a finite cap and geometric mixing, it suffices to choose
\[
g_j(M_j)\ge
\tau_j\log\frac{C_j(M_j-1)}{\delta_j}.
\]
The approximate serial calendar-time requirement is
\[
T_{\rm serial}\le\sum_j M_j(g_j+1),
\]
whereas parallel independent acquisition streams may be governed by the maximum rather than the sum. The actual plant's sampling schedule determines which resource model is appropriate.

### 6.2 Joint cost, dependence, and power design

For a finite cap, a defensible design problem is
\[
\min_{S,\{M_j,g_j\}}
\sum_{j\in S}c_jM_j
\]
subject to the T15 power inequalities, the mixing constraints
\[
(M_j-1)\beta_j(g_j)\le\delta_j,
\]
and a calendar-time constraint such as
\[
\sum_{j\in S}M_j(g_j+1)\le T_{\max}.
\]
The power inequalities include the unresolved structural width \(W_O\) and the alpha/beta sampling radii. This is a mixed-integer design problem. If money and time are both important, retain a Pareto frontier; replacing them by one scalar effective cost requires an explicit exchange rate.

For geometric mixing, \(g_j(M_j)\) is available in closed form, so the problem reduces to a discrete allocation over \(M_j\) and \(S\). When \(\beta_j=0\), the time-dependent construction reduces to independent sampling and the cost-aware allocation in T16.

**Heat aggregation and estimand warning.** If heat \(i\) contains \(T_i\) frames and \(H_i=\sum_{t=1}^{T_i}D_{i,t}\), then the equal-heat estimand is \(\mathbb E[H_i/T_i]\), whereas the long-run frame-weighted estimand is
\[
\Delta_{\rm frame}=\frac{\mathbb E[H_i]}{\mathbb E[T_i]}.
\]
They are generally different. Since \(\mathbb E[T_i]>0\), the sign of the frame-weighted estimand is the sign of \(\mathbb E[H_i]\). Therefore, to preserve frame-weighted sign certification, apply the bounded sequential method to heat totals \(H_i\), provided \(T_i\) has a defensible upper bound and hence \(H_i\) has a known finite range. Applying it to heat averages \(H_i/T_i\) instead certifies the equal-heat estimand. The target estimand must be fixed before aggregation; changing from frame rows to heat averages is not a harmless variance correction.

**Nonstationarity warning.** A mixing bound is not a drift bound. If the target process changes over the certification horizon, assume and justify a bound \(d_j\) between the historical and target-horizon stratum means, then widen the confidence interval by \(d_j\) on each side. Without stationarity or a defensible drift envelope, historical labels do not certify future furnace risk. Repeated sensor samples within one heat should be clustered into a heat-level unit; treating them as independent labels is pseudoreplication.

## 7. Synthetic asymmetric-box example

Take
\[
\pi=(0.40,0.35,0.25),
\]
and structural intervals
\[
[a_1,b_1]=[-0.03,0.08],\quad
[a_2,b_2]=[-0.01,0.01],\quad
[a_3,b_3]=[-0.06,0.02].
\]
Then the aggregate structural interval is
\[
[A_0,B_0]=[-0.0305,0.0405].
\]
Both zero and \(\pm0.02\) are feasible. If \(S=\{1,3\}\), the omitted width is
\[
W_O=0.35(0.02)=0.007<0.02,
\]
so the fixed-subset obstruction is cleared in both directions. If \(S=\{1\}\), then
\[
W_O=0.35(0.02)+0.25(0.08)=0.027>0.02,
\]
so no method that labels only stratum 1 can uniformly distinguish the null from a \(+0.02\) alternative under the endpoint-realizable model.

For illustration, let observation ranges \(r=(0.2,0.1,0.3)\) and costs \(c=(1,2,3)\). The cost-aware structural-to-measurement scores are
\[
\frac{b_j-a_j}{r_j\sqrt{c_j}}
=(0.550,\;0.141,\;0.154).
\]
A threshold between 0.141 and 0.154 selects strata 1 and 3, matching the structural feasibility calculation. This is an illustrative design, not BOF data.

## 8. Literature positioning and novelty gate

- **PEAK** (Cho, Gan & Kallus, ICML 2024) already provides nonparametric, time-uniform composite tests for means across multiple streams, with a betting-based construction that avoids some wasteful union bounds. It is a mandatory baseline for T11/T15; our union-bound confidence-sequence rule is a transparent reference implementation, not a claimed novelty. https://proceedings.mlr.press/v235/cho24a.html
- **Controlled sensing with non-uniform costs** predates this project; Nitinawarat and Veeravalli studied sequential multihypothesis testing with non-uniform sensing costs and asymptotic optimality. https://doi.org/10.1109/ACSSC.2013.6810462
- **Cost-aware sequential testing** remains active, including work on minimizing expected total sampling cost for random-vector tests with subset-dependent costs (Xing, 2026, DOI: 10.1016/j.jmva.2026.105640). This makes a generic cost-aware sequential test claim untenable.
- **Berbee coupling and beta-mixing block arguments** are standard tools in dependent-data inference. The present bound is a transparent reduction, not a new dependence inequality. A recent example states the same block-coupling mechanism explicitly: https://www.aimspress.com/aimspress-data/math/2026/5/PDF/math-11-05-542.pdf
- **Conditional shift/domain adaptation** and contamination-robust mean estimation are mature literatures. The additive slack and violation-mass bounds here are sensitivity/partial-identification constructions; they are not novel solely because they are applied to BOF.

Candidate contribution after this stage: a unified structural-risk certification problem in which (i) the sharp residual interval width determines which strata must be labeled, (ii) transfer misspecification is represented by explicit additive or mass-contamination budgets, and (iii) the remaining labels are allocated under cost and temporal-dependence constraints. This candidate still requires a theorem-level comparison with PEAK, controlled sensing, partial-identification and robust domain-adaptation methods. No new paradigm or SCI novelty claim is justified yet.

## 9. Open blockers and next experiments

1. Verify that BOF labels can be paired with the exact predictor inputs and prediction horizon without leakage.
2. Establish the correct independent unit: likely furnace heat or a heat-level block, not individual high-frequency sensor rows.
3. Determine whether stratum-specific sampling streams can be treated as stationary and beta-mixing, and obtain a defensible upper envelope for \(\beta_j(g)\).
4. Calibrate \(\eta\), source-mean uncertainty, additive slack \(\kappa\), and any violation-mass cap \(\rho\) using independent calibration data. If these are not defensible, fall back to physical-only bounds.
5. Compare T15 directly with PEAK on the same multi-stream composite hypotheses; compare T16 with established controlled-sensing and cost-aware designs.
6. Simulate false-certification, power, abstention, cost and calendar delay under asymmetric boxes, transfer misspecification, dependent heats and nonstationary drift. Simulation is not a proof.
7. Only then test on the actual BOF and external sensor/spectral datasets.

**Research decision:** retain T14–T18 as conditional theory and design results. Continue, but do not yet claim general minimax optimality, temporal robustness without a known mixing envelope, or empirical BOF validity.
