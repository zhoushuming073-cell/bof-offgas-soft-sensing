# Stage 24 — A one-point global saddle certificate and the route to validated bounds

**Date:** 2026-12-06  
**Status:** proof reduction established; numerical global certificate not yet established. This note records the current proof route and audits the interval branch-and-bound implementation. No BOF validation or SCI novelty claim.

## 1. The global game

Fix a safe data-generating parameter \(\theta\), five acquisition actions \(a=1,\ldots,5\), positive costs \(c_a\), and the composite unsafe set \(\Theta_0\). Write
\[
g_a(\eta)=\frac{1}{c_a}D_{\rm KL}(P_\theta^a\Vert P_\eta^a),
\qquad \eta\in\Theta_0.
\]
For expenditure shares \(w\in\Delta_5\), define
\[
\phi(w)=\inf_{\eta\in\Theta_0}\sum_{a=1}^5w_ag_a(\eta),
\qquad
\Gamma=\sup_{w\in\Delta_5}\phi(w).
\tag{24.1}
\]
The alternative family need not be convex. The result below does not use a minimax interchange.

## 2. One-point saddle certificate

**Theorem 24.1 (one-point global saddle certificate).**  
Suppose there exist \(\bar w\in\Delta_5\), \(\bar\eta\in\Theta_0\), and \(\gamma\geq0\) such that
\[
\sum_{a=1}^5\bar w_ag_a(\eta)\geq\gamma
\quad\text{for every }\eta\in\Theta_0,
\tag{24.2}
\]
and
\[
g_a(\bar\eta)\leq\gamma
\quad\text{for every }a=1,\ldots,5.
\tag{24.3}
\]
Then
\[
\boxed{\Gamma=\gamma.}
\tag{24.4}
\]
Moreover, \((\bar w,\bar\eta)\) is a saddle pair for the max–min game.

**Proof.** From (24.2),
\[
\phi(\bar w)=\inf_{\eta\in\Theta_0}
\sum_a\bar w_ag_a(\eta)\geq\gamma,
\]
so \(\Gamma\geq\gamma\). On the other hand, for every \(w\in\Delta_5\), the particular feasible alternative \(\bar\eta\) gives
\[
\phi(w)
\leq\sum_aw_ag_a(\bar\eta)
\leq\sum_aw_a\gamma
=\gamma.
\]
Taking the supremum over \(w\) yields \(\Gamma\leq\gamma\). Hence equality holds. \(\square\)

This is the key structural route: **one globally least-favourable alternative plus a globally certified fixed-design minimum is enough.** No convexity of the shared-channel observable family, no Sion theorem, and no general minimax interchange are required.

If all five expenditure shares are strictly positive and (24.2) is attained at \(\bar\eta\), then
\[
\sum_a\bar w_ag_a(\bar\eta)=\gamma
\quad\text{and}\quad
g_a(\bar\eta)=\gamma\ \text{for every }a.
\]
Thus the observed equalization of the five cost-normalized KL divergences is exactly the complementary-slackness pattern expected at an interior saddle. Equalization by itself is not sufficient: the fixed-design global-minimum condition (24.2) remains the missing proof obligation.

## 3. A validated interval certificate is enough for a rigorous global bracket

Exact equality is not necessary to obtain a useful theorem-backed numerical result. Let \(\bar w\in\Delta_5\) and a feasible \(\bar\eta\in\Theta_0\) be fixed. Suppose a validated computation proves
\[
L\leq \inf_{\eta\in\Theta_0}
\sum_a\bar w_ag_a(\eta)
\tag{24.5}
\]
and outward-rounded evaluation proves
\[
\max_a g_a(\bar\eta)\leq U.
\tag{24.6}
\]
Then
\[
\boxed{L\leq\Gamma\leq U.}
\tag{24.7}
\]

The lower inequality follows by evaluating the outer supremum at \(\bar w\). For the upper inequality, every design \(w\) can be tested against the same feasible alternative \(\bar\eta\):
\[
\phi(w)\leq\sum_aw_ag_a(\bar\eta)
\leq\max_ag_a(\bar\eta)\leq U.
\]
Taking \(\sup_w\) proves the result. If \(L=U\), Theorem 24.1 is recovered. If \(U-L\) is small, (24.7) is a rigorous global enclosure even without an exact symbolic saddle.

This distinction matters: a lower bound for one fixed design is a lower bound on the max–min value, while one feasible unsafe alternative supplies an upper bound valid for **every** design.

## 4. Why the current interval relaxation is valid in exact arithmetic

Use \(\eta=(q',f',\kappa',\pi_-',\pi_+')\), with
\[
q'\in[q_0,1],\quad f'\geq0,\quad\kappa'\geq0,\quad
f'+\kappa'\leq1,
\]
\[
\pi_-'\in[0,\bar\pi_-],\qquad
\pi_+'\in[\underline\pi_+,1].
\]
The three proxy probabilities are
\[
x_T=f'+\kappa'q',\quad
x_-=f'+\kappa'\pi_-',\quad
x_+=f'+\kappa'\pi_+'.
\]
For a paired anchor action, the exact chain rule is
\[
D_{\rm KL}(P_{\pi,f,s}^{VG}\Vert P_{\pi',f',s'}^{VG})
=\operatorname{kl}(\pi\Vert\pi')
+\pi\operatorname{kl}(s\Vert s')
+(1-\pi)\operatorname{kl}(f\Vert f').
\tag{24.8}
\]

For fixed \(p\in(0,1)\), the derivative
\[
\frac{\partial}{\partial x}\operatorname{kl}(p\Vert x)
=\frac{x-p}{x(1-x)}
\]
shows that the minimum of \(\operatorname{kl}(p\Vert x)\) over \(x\in[\ell,u]\subset(0,1)\) is
\[
m_p([\ell,u])=
\begin{cases}
\operatorname{kl}(p\Vert u),&u<p,\\
\operatorname{kl}(p\Vert \ell),&\ell>p,\\
0,&\ell\leq p\leq u.
\end{cases}
\tag{24.9}
\]
For a parameter box \(B\), enclose each alternative probability by an interval \(X_{a,B}\). Replacing each KL term by its minimum over the corresponding interval and summing with nonnegative coefficients gives a lower bound for the objective throughout \(B\). This is conservative because it discards dependencies among the probabilities, but it is valid in exact real arithmetic.

A branch-and-bound proof follows if the boxes cover the entire feasible parameter set, every discarded box has a rigorously valid lower bound above the incumbent threshold, and every elementary interval operation is outward-rounded.

## 5. Audit of the existing numerical certificate

The Stage 22 and Stage 23 solvers use ordinary IEEE floating-point arithmetic and the standard math logarithm routine; subtracting a fixed \(10^{-10}\) safety margin does not turn these calculations into directed-rounding interval arithmetic. Their reported lower bounds are therefore **preliminary numerical relaxations, not formal certificates**.

There is also a termination-bookkeeping point to preserve in the next implementation. A box discarded because its lower bound exceeds the incumbent minus tolerance is only known to exceed that threshold. If the algorithm terminates because the frontier gap is within tolerance, returning only the smallest frontier bound can overstate the global lower bound: previously discarded boxes may have lower bounds between the incumbent minus tolerance and the frontier minimum. A safe returned bound is
\[
L_{\rm global}=\min\{L_{\rm frontier},\ \text{best}-\text{tolerance}\},
\tag{24.10}
\]
or, preferably, the algorithm should retain the minimum lower bound among all discarded boxes and the active frontier. The current Stage 22/23 runs exhausted their node budgets rather than terminating on the tolerance condition, but the next solver must fix this bookkeeping before any certificate is claimed.

The candidate upper bound also needs outward-rounded evaluation. The candidate must be represented as an exactly feasible point (for example, rational decimal inputs satisfying the closed constraints), and each of the five KL values must be enclosed from above.

## 6. Validated-computation plan

The next implementation should use an arbitrary-precision ball/interval library with directed rounding (e.g. Arb/FLINT or MPFI), not ordinary NumPy floats.

1. Represent all input decimals, costs, expenditure shares, and initial box endpoints as exact rationals or dyadic rationals.
2. Evaluate logarithms and KL expressions with outward-rounded interval arithmetic. For each box, retain a certified lower endpoint for the sum of the interval-minimum KL terms.
3. Preserve a proof ledger: each terminal box, its exact dyadic bounds, its certified lower bound, and the reason it was pruned. The ledger must cover the full original domain without gaps.
4. Use a certified feasible alternative and outward-rounded KL upper bounds for \(U\).
5. Report \(L\), \(U\), the absolute and relative gap, node count, precision, and a hash of the proof ledger. Independently verify the ledger and the box partition.
6. If a narrow interval is found, optionally use interval Newton/Krawczyk methods to certify the equalizer/KKT root and local uniqueness. This is useful for interpreting the candidate, but the global interval (24.7), not local KKT uniqueness, is what certifies the global game value.

The first target is a validated bracket for the existing \(q_0=0.32\) benchmark. The \(q_0=0.35\) Stage 22 benchmark remains a separate stress point.

## 7. Current numerical status and decision

For \(q_0=0.32\), Stage 23 reports
\[
L_{\rm float}=0.00032881668,\qquad
U_{\rm float}=0.00036635559,
\]
a relative rate gap of approximately 10.25%. The corresponding reciprocal-cost interval is approximately \([2729.59,3041.21]\). These numbers are useful diagnostics but are not validated because the lower and upper calculations are not directed-rounded.

For \(q_0=0.35\), Stage 22 reports a separate preliminary interval
\[
[0.00194132,0.00227294],
\]
also using ordinary floating-point arithmetic.

**Decision:** the one-point saddle theorem reduces global optimality to a fixed-design global lower bound and a feasible-alternative upper bound. The proof reduction is complete; the numerical certificate is not. Do not yet claim an exact five-action information rate, SCI Q2 novelty, or BOF validation. Sensitivity analysis over purity widths, costs and channel heterogeneity is deferred until a validated bound is available.
