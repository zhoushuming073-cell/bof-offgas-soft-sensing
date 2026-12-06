# Stage 25 supplement — Localization and a sandwich route to the global quadratic law

**Date:** 2026-12-06  
**Status:** proof architecture established under an explicit local-saddle condition; numerical instance not yet rigorously certified. No BOF validation and no novelty claim.

## 1. The key observation: a fixed positive design is enough

Let \(\delta_c=0.04\), \(\varepsilon=\delta_c-\delta\downarrow0\), and let \(w^*\) be a fixed expenditure design with all five coordinates strictly positive. Write
\[
J_\varepsilon(w,\eta)=
\sum_{a=1}^5\frac{w_a}{c_a}
D_{\rm KL}(P_0^a\Vert P_\eta^a).
\]
At \(\varepsilon=0\), the five-action observational-equivalence set contains exactly one unsafe alternative under the stated common anchor channel and symmetric target heterogeneity constraints:
\[
q'=q_{\rm th},\quad (f',s',\pi_-',\pi_+')=(f_0,s_0,\pi_-^0,\pi_+^0),
\quad u_f=u_s=-\delta_c.
\]
Reason: equality of either paired \((V,G)\) anchor law identifies its interior prevalence and both channel rates; equality of the target proxy rate then requires
\[
(1-q_{\rm th})u_f+q_{\rm th}u_s=-\delta_c,
\]
while \(u_f,u_s\geq-\delta_c\). Since both coefficients are strictly positive, equality forces both lower bounds to bind. The target-rate equation also forces \(q'=q_{\rm th}\).

This uniqueness is the foundation for localization. It is not enough to inspect a single optimizer: it excludes remote zero-information alternatives at the critical radius.

## 2. Localization lemma

**Lemma (localization of near-minimizers).** Fix \(w^*\in\operatorname{int}\Delta_5\). Suppose the five-action model is the one specified in Stage 25, with \(\pi_-^0,\pi_+^0\in(0,1)\) and all true observable probabilities interior. If a feasible sequence \(\eta_\varepsilon\) satisfies
\[
J_\varepsilon(w^*,\eta_\varepsilon)=O(\varepsilon^2),
\]
then, in the local coordinates of Stage 25,
\[
x_f,x_s,r_-,r_+,a_f,a_s,t=O(1).
\]
Equivalently, the anchor parameters, target-channel offsets from their critical values, and threshold excess \(q'-q_{\rm th}\) are all \(O(\varepsilon)\).

**Proof.** Since every \(w_a^*/c_a>0\), each of the five action KL divergences is \(O(\varepsilon^2)\). Pinsker's inequality makes the corresponding action-law total-variation distances \(O(\varepsilon)\). For either paired anchor, the map
\[
(\pi,f,s)\mapsto
(\pi s,\pi(1-s),(1-\pi)f,(1-\pi)(1-f))
\]
has a locally Lipschitz inverse around an interior \((\pi^0,f_0,s_0)\): recover \(\pi\) by marginalization, then recover \(s\) and \(f\) by conditional probabilities. Hence
\[
f'-f_0,\ s'-s_0,\ \pi'_\pm-\pi^0_\pm=O(\varepsilon).
\]
The target Bernoulli KL and interiority of \(p_T^0\) imply \(p_T'-p_T^0=O(\varepsilon)\).

Feasibility gives \(u_f,u_s\geq-\delta=-\delta_c+\varepsilon\). Therefore
\[
p_T'\geq (1-q')f'+q's'-\delta
=p_T^0+\kappa_0(q'-q_{\rm th})+\varepsilon+O(\varepsilon),
\]
where \(\kappa_0=s_0-f_0>0\). Combining this with \(p_T'-p_T^0=O(\varepsilon)\) yields \(q'-q_{\rm th}=O(\varepsilon)\). Finally, writing \(u_f=-\delta_c+\varepsilon a_f\) and \(u_s=-\delta_c+\varepsilon a_s\), the target-rate equation shows
\[
(1-q')a_f+q'a_s=O(1).
\]
Since \(a_f,a_s\geq1\) and \(q'\to q_{\rm th}\in(0,1)\), each is bounded. This proves the claim. \(\square\)

The lemma is for near-minimizers under a fixed strictly positive design. It does not assert localization uniformly over designs on the boundary of the simplex; the sandwich argument below avoids needing that stronger statement.

## 3. Conditional quadratic asymptotic theorem

Let \(Q_a(y)\) be the five Fisher quadratic forms defined in the Stage 25 note, and define
\[
K(w)=\inf_{y\in\mathcal C}
\frac12\sum_{a=1}^5\frac{w_a}{c_a}Q_a(y),
\quad
\mathcal C=\{a_f\geq1,a_s\geq1,t\geq0\}.
\]
Suppose there exist \(w^*\in\operatorname{int}\Delta_5\), \(y^*\in\mathcal C\), and \(K>0\) such that:

1. \(y^*\) globally minimizes the local quadratic objective for \(w^*\), with value \(K\);
2. all five local action costs equalize:
\[
\frac{Q_a(y^*)}{2c_a}=K,\qquad a=1,\ldots,5.
\]

Then, under the compact parameter restrictions and smooth interior observable laws stated in Stage 25,
\[
\boxed{\lim_{\varepsilon\downarrow0}
\frac{\Gamma_c(\delta_c-\varepsilon)}{\varepsilon^2}=K.}
\]

**Lower bound.** Evaluate the outer supremum at \(w^*\). Any sequence approaching the fixed-design inner infimum has objective \(O(\varepsilon^2)\), because the feasible local point \(y^*\) supplies such an upper bound. The localization lemma makes its scaled coordinates bounded. Along any subsequence, extract a convergent scaled-coordinate subsequence; the heterogeneity constraints imply the limit belongs to \(\mathcal C\). Uniform Taylor expansion on bounded scaled sets gives
\[
\liminf_{\varepsilon\downarrow0}
\varepsilon^{-2}\inf_{\eta\in\Theta_\varepsilon}
J_\varepsilon(w^*,\eta)\geq K.
\]

**Upper bound.** Construct the feasible alternative \(\eta_\varepsilon^*\) from the fixed scaled vector \(y^*\). For every expenditure design \(w\),
\[
\inf_\eta J_\varepsilon(w,\eta)
\leq J_\varepsilon(w,\eta_\varepsilon^*)
\leq\max_a\frac{D_{\rm KL}(P_0^a\Vert P_{\eta_\varepsilon^*}^a)}{c_a}.
\]
Taylor expansion and action equalization make the right side \(K\varepsilon^2+o(\varepsilon^2)\), uniformly in \(w\). Taking the supremum proves the matching limsup.

This argument does not exchange max and min. It uses one fixed positive design for the lower bound and one feasible least-favourable alternative for the upper bound.

## 4. Numerical KKT evidence for the Stage 25 candidate

The current nested SLSQP candidate has:
- \(w^*\approx(0.43901048,0.10311074,0.04527542,0.24784148,0.16476187)\);
- \(y^*\approx(-0.5346005,-0.6099979,0.3447610,0.3896843,1,1,0)\);
- local value \(K\approx1.4314481421\);
- all five values \(Q_a(y^*)/(2c_a)\) equal to about 1.431448.

A finite-difference KKT diagnostic gives near-zero gradients for the four unconstrained coordinates and positive gradients at the three active lower bounds \(a_f=1,a_s=1,t=0\). These are numerical diagnostics only. They do not certify global minimization of the local quadratic program or exact equalization.

## 5. Consequence for the next proof task

The global asymptotic theorem has now been reduced to a finite list of verifiable obligations:
1. certify the local quadratic primal-dual saddle and exact action equalization (preferably by rational/interval KKT bounds);
2. verify the compactness and interiority conditions for the original alternative set;
3. audit that the critical observational-equivalence set is unique under every allowed boundary configuration;
4. independently reproduce the nonlinear fixed-design convergence with stable KL evaluation.

If these hold, the localization-plus-sandwich proof can establish the \(\varepsilon^{-2}\) blow-up for this stated model without solving the full nonlinear global game at every \(\delta\). The result would remain model-specific; a separate literature audit is required before making an originality claim.
