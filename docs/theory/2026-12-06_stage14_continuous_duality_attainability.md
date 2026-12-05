# Stage 14 Supplement — Compact minimax proof, exact threshold benchmark, and matched literature comparison

**Date:** 2026-12-06  
**Status:** supplementary theorem proof and benchmark audit for the existing Stage 14 note ([main note](2026-12-06_stage14_continuous_duality_asymptotics.md)). The numerical example here is independent of the earlier Stage 14 synthetic example. No BOF validation and no claim that generic controlled-sensing optimality is new.

## Executive conclusions

1. Under compactness and continuity assumptions, the Stage 13 continuous-covariate joint calibration problem has **strong duality and attained primal and dual optima**. The proof is a compact zero-sum minimax argument, not a finite-grid extrapolation.
2. The dual has an explicit pointwise positive-part form. Its complementary-slackness condition yields a **bang-bang conditional verification rule**: verify at x when the least-favourable dual information value exceeds the incremental verification cost.
3. Under a regular finite-dimensional pilot model, a pilot of order \(L^{2/3}\), where \(L=\log(1/\alpha)\), plus a fresh confirmatory e-process attains
   \[
   \mathbb E_\theta C_T=LJ(\theta)+O(L^{2/3}\log L)
   \]
   as \(\alpha\to0\) and the type-II error \(\beta\to0\). The pilot cost is included. This is a conditional extension of established controlled-sensing results, not a new general sequential-testing principle.
4. In a continuous synthetic example, the exact optimal verification rule is a threshold \(r^*(x)=1\{x>0.71935694\}\), and the total information-cost coefficient is 2513.98318. An 80-bin LP gives 2514.31919 with zero numerical primal-dual gap.
5. The finite-action problem reduces exactly to the information-per-cost design used in Xing (2026) and the controlled-sensing literature when the same action family and error objective are imposed. The paper must not claim a new generic KL allocation or asymptotic optimality theorem.

---

## 1. Continuous conditional-action model

Let \(\mathcal X\) be a compact metric space, \(P\) the true law of the cheap covariate X, and \(\mathcal H\) a compact metric set of false parameter values \(\theta'\). The true parameter is
\[
\theta=(P,\eta(\cdot),s,f),\qquad
h_\theta(x)=f+(s-f)\eta(x),
\]
where \(V\in\{0,1\}\) is latent, \(G\in\{0,1\}\) is an imperfect reference measurement, \(s=P(G=1\mid V=1)\), and \(f=P(G=1\mid V=0)\).

For \(\theta'=(Q_{\theta'},\zeta_{\theta'}(\cdot),s_{\theta'},f_{\theta'})\), write
\[
h_{\theta'}(x)=f_{\theta'}+
(s_{\theta'}-f_{\theta'})\zeta_{\theta'}(x),
\]
\[
d_X(\theta')=D_{\rm KL}(P\Vert Q_{\theta'}),\quad
k_{\theta'}(x)=\operatorname{kl}(h_\theta(x),h_{\theta'}(x)),
\]
\[
k^-_{\theta'}=\operatorname{kl}(f,f_{\theta'}),\qquad
k^+_{\theta'}=\operatorname{kl}(s,s_{\theta'}).
\]

A target unit first reveals X. Conditional on X=x, a predictable policy may buy G with probability \(r(x)\). Let
\[
\mathcal R=\{r\in L^\infty(P):0\le r\le1\}.
\]
The target-policy action \(r\) has expected cost and KL information
\[
c(r)=c_0+\int r(x)c_G(x)P(dx),
\]
\[
i_\theta(r,\theta')=d_X(\theta')
+\int r(x)k_{\theta'}(x)P(dx).
\]
There are two additional actions: a negative known-status anchor, with cost \(c_-\) and information \(k^-_{\theta'}\), and a positive known-status anchor, with cost \(c_+\) and information \(k^+_{\theta'}\).

The admissible action space is the disjoint union
\[
\mathcal A=\mathcal R\sqcup\{-,+\}.
\]
The target-policy representation preserves the nested availability constraint. It is not legitimate to buy a verification at x before the cheap X observation has revealed that stratum.

## 2. S14-T1 — Strong duality and existence in the continuous model

### Assumptions

(B1) \(\mathcal X\) is compact metric, P is a Borel probability measure, and \(L^1(P)\) is separable. Hence \(\mathcal R\), equipped with the weak-* topology \(\sigma(L^\infty,L^1)\), is compact and metrizable.

(B2) \(\mathcal H\) is compact metric. The maps \(\theta'\mapsto d_X(\theta')\), \((x,\theta')\mapsto k_{\theta'}(x)\), and \(\theta'\mapsto k^\pm_{\theta'}\) are continuous and bounded. A sufficient condition is that all Bernoulli probabilities lie in \([\epsilon,1-\epsilon]\), and the covariate likelihood ratios are uniformly bounded with continuous parameter dependence.

(B3) \(c_G\in L^1(P)\), and \(c_0,c_-,c_+>0\). All action costs are bounded above and bounded away from zero.

(B4) Every false state is distinguishable by at least one available action:
\[
\forall\theta'\in\mathcal H,\quad
\exists a\in\mathcal A:\ i_\theta(a,\theta')>0.
\]
This is the decision-specific identifiability condition.

### Primal program

Let \(\Lambda\) be a finite nonnegative measure on \(\mathcal A\). It represents expected action counts per unit log-evidence threshold. Define
\[
J(\theta)=\inf_{\Lambda\in\mathcal M_+(\mathcal A)}
\left\{\int c(a)\Lambda(da):
\int i_\theta(a,\theta')\Lambda(da)\ge1
\quad\forall\theta'\in\mathcal H\right\}.
\tag{P}
\]
This is exactly the Stage 13 measure formulation. If \(\Lambda_T\) is its restriction to target policies, set
\[
x=\Lambda_T(\mathcal R),\qquad
\nu(dx)=\int_{\mathcal R}r(x)\Lambda_T(dr)P(dx).
\]
Then \(0\le\nu\le xP\), and the target cost/information become
\[
c_0x+\int c_G\,d\nu,\qquad
x\,d_X(\theta')+\int k_{\theta'}\,d\nu.
\]
Conversely, for x>0 and \(\nu\le xP\), the Radon–Nikodym derivative \(r=d\nu/(x\,dP)\in[0,1]\) gives a single target policy with mass x. Thus the action-measure and nested \((x,\nu)\) formulations are equivalent.

### Dual program

The dual is
\[
\boxed{
J(\theta)=
\sup_{\mu\in\mathcal M_+(\mathcal H)}\mu(\mathcal H)
}
\tag{D0}
\]
subject to
\[
\int_{\mathcal H}i_\theta(a,\theta')\mu(d\theta')
\le c(a),\qquad \forall a\in\mathcal A.
\]
For the target policies, define
\[
D_\mu=\int_{\mathcal H}d_X(\theta')\mu(d\theta'),\qquad
K_\mu(x)=\int_{\mathcal H}k_{\theta'}(x)\mu(d\theta').
\]
The infinitely many constraints over \(r\in\mathcal R\) are equivalent to one scalar inequality:
\[
\boxed{
D_\mu+\int_{\mathcal X}
[K_\mu(x)-c_G(x)]_+P(dx)\le c_0.
}
\tag{D1}
\]
The anchor constraints are
\[
\boxed{
\int k^-_{\theta'}\mu(d\theta')\le c_-,
\qquad
\int k^+_{\theta'}\mu(d\theta')\le c_+.
}
\tag{D2}
\]

### Theorem 1

Under (B1)–(B4), the primal and dual values are equal, finite, and attained.

### Proof

Let
\[
g_\theta(a,\theta')=\frac{i_\theta(a,\theta')}{c(a)}.
\]
By (B1)–(B3), \(g_\theta\) is bounded and jointly continuous on the compact space \(\mathcal A\times\mathcal H\). Define
\[
\rho_\theta=
\max_{\pi\in\mathcal P(\mathcal A)}
\min_{\theta'\in\mathcal H}
\int g_\theta(a,\theta')\pi(da).
\tag{1}
\]
The probability-measure space \(\mathcal P(\mathcal A)\) is compact and convex. Joint continuity implies that the objective in (1) is continuous in \(\pi\), so a maximizer \(\pi^*\) exists.

(B4) and compactness imply \(\rho_\theta>0\). Indeed, for each \(\theta'\), choose an action a with \(g_\theta(a,\theta')>0\). Continuity gives a neighborhood of \(\theta'\) on which that action has a positive information rate. A finite subcover of \(\mathcal H\), followed by a positive mixture of the corresponding finite actions, gives a single design with uniformly positive worst-case information.

For any feasible \(\Lambda\), let \(C=\int c\,d\Lambda\) and define its cost-share probability measure
\[
\pi_\Lambda(da)=\frac{c(a)\Lambda(da)}{C}.
\]
Then
\[
1\le\min_{\theta'}\int i_\theta(a,\theta')\Lambda(da)
=C\min_{\theta'}\int g_\theta(a,\theta')\pi_\Lambda(da)
\le C\rho_\theta.
\]
Hence \(J(\theta)\ge1/\rho_\theta\). Conversely, define
\[
\Lambda^*(da)=\frac{1}{\rho_\theta c(a)}\pi^*(da).
\]
It is feasible and has cost \(1/\rho_\theta\). Therefore
\[
\boxed{J(\theta)=1/\rho_\theta.}
\tag{2}
\]
This constructs a primal optimizer.

For the dual, let \(\mathcal P(\mathcal H)\) denote probability measures on H. Sion's minimax theorem applies to the continuous bilinear payoff
\[
(\pi,\nu)\mapsto
\int_{\mathcal A}\int_{\mathcal H}
g_\theta(a,\theta')\nu(d\theta')\pi(da).
\]
Thus
\[
\rho_\theta
=\min_{\nu\in\mathcal P(\mathcal H)}
\max_{a\in\mathcal A}
\int g_\theta(a,\theta')\nu(d\theta').
\tag{3}
\]
Compactness gives a minimizing \(\nu^*\). Set
\[
\mu^*=\rho_\theta^{-1}\nu^*.
\]
Equation (3) implies
\[
\int i_\theta(a,\theta')\mu^*(d\theta')\le c(a)
\quad\forall a,
\]
and \(\mu^*(\mathcal H)=1/\rho_\theta=J(\theta)\). Weak duality gives the reverse inequality for every dual-feasible measure, proving strong duality and dual attainment.

Finally, for a target policy r, dual feasibility reads
\[
D_\mu+\int r(x)[K_\mu(x)-c_G(x)]P(dx)\le c_0
\quad\forall\,0\le r\le1.
\]
Taking the supremum over r gives (D1), because
\[
\sup_{0\le r\le1}\int r\,u\,dP=\int[u]_+\,dP.
\]
The anchor constraints give (D2). □

### Identifiability boundary

Under the compactness/continuity assumptions,
\[
J(\theta)<\infty
\iff
\forall\theta'\in\mathcal H,\ \exists a\in\mathcal A:
i_\theta(a,\theta')>0.
\]
If a false state has zero KL under every target and anchor action, then the transcript laws are identical under that state and the true state for every adaptive policy. No finite-cost uniformly reliable certificate exists. Conversely, pointwise separation plus compactness gives a finite mixture of actions with positive worst-case information, hence finite J.

This is a decision-specific identifiability statement. It does not identify the latent channel without the required anchor actions.

## 3. S14-T2 — Complementary slackness and the optimal verification region

Let \(\mu^*\) be a dual optimizer and define \(K_{\mu^*}(x)\) as above. For each target observation x, the marginal dual information value of buying G is \(K_{\mu^*}(x)\), while its incremental cost is \(c_G(x)\).

An optimal conditional verification policy can be chosen as
\[
\boxed{
r^*(x)=
\begin{cases}
1,&K_{\mu^*}(x)>c_G(x),\\
0,&K_{\mu^*}(x)<c_G(x),\\
[0,1],&K_{\mu^*}(x)=c_G(x).
\end{cases}}
\tag{4}
\]
Proof: after fixing the dual least-favourable measure, the target part of the Lagrangian is pointwise linear in r:
\[
\int r(x)[c_G(x)-K_{\mu^*}(x)]P(dx).
\]
Its minimum over \(0\le r\le1\) is attained at the endpoints in (4). The equality region permits randomization. This is a bang-bang result, not a universal monotone-threshold result. If \(K_{\mu^*}(x)-c_G(x)\) has a single crossing, (4) becomes a threshold policy.

The dual measure is supported on least-favourable false states. The verification region is therefore not determined by an arbitrary score or by the marginal uncertainty of eta(x): it is determined by the false states that bind the global certification problem.

## 4. S14-T3 — High-power first-order attainability with pilot cost included

### Certification objective

For \(\theta\) in a compact safe set \(\mathcal G\), separated from \(\mathcal H\), require
\[
\sup_{\theta'\in\mathcal H}
P_{\theta'}(\text{certify safe})\le\alpha,
\qquad
P_\theta(\text{certify safe})\ge1-\beta.
\tag{5}
\]
Let \(L=\log(1/\alpha)\).

### Lower bound

For any adaptive policy with stopping time T and any fixed \(\theta'\in\mathcal H\), the stopped change-of-measure inequality gives
\[
\mathbb E_\theta\sum_{t\le T}
i_\theta(A_t,\theta')
\ge\operatorname{kl}(1-\beta,\alpha).
\]
Define the expected action-count measure
\[
\Lambda_\theta(B)=
\mathbb E_\theta\sum_{t\le T}1\{A_t\in B\}.
\]
It is feasible for the primal after scaling by \(\operatorname{kl}(1-\beta,\alpha)\). Therefore
\[
\boxed{
\mathbb E_\theta C_T
\ge\operatorname{kl}(1-\beta,\alpha)J(\theta).
}
\tag{6}
\]
If beta is fixed, the leading coefficient is \(1-\beta\), not 1. Matching J requires the high-power regime \(\beta\to0\).

### Upper-bound construction

Assume additionally:

(C1) The true model is finite-dimensional regular, with a compact safe set \(\mathcal G\). A full-information pilot that observes target X,G and both anchor types yields an estimator satisfying
\[
\|\widehat\theta_m-\theta\|=O_p(m^{-1/2}),
\]
uniformly on \(\mathcal G\). The pilot Fisher information is uniformly nonsingular.

(C2) The normalized information kernels \(i_\vartheta(a,\theta')/c(a)\) are uniformly Lipschitz in \(\vartheta\), and the optimal design value is uniformly bounded below by \(\rho_0>0\).

(C3) Confirmatory log-likelihood ratios have a uniformly bounded envelope and a uniform law of large numbers over \(\theta'\in\mathcal H\), with stochastic error \(O_p(n^{-1/2})\). The parameter family is dominated and regular, so
\[
\sup_{a}D(P_\theta^a\Vert P_{\widehat\theta_m}^a)
=O_p(m^{-1}).
\]

(C4) A measurable \(\varepsilon\)-optimal design selector exists. Costs are bounded above and below. Uniform integrability (or sub-Gaussian pilot tails plus a capped fallback design) controls expected cost on rare bad-pilot events.

Take an independent pilot of size
\[
m_L=\lceil L^{2/3}\rceil,
\]
using full target reference measurements and both anchor classes. Its total cost is \(O(L^{2/3})\). Compute a plug-in optimal action distribution \(\widehat q_L\) from \(\widehat\theta_{m_L}\). Uniform Lipschitzness gives the design-regret bound
\[
\frac{I_\theta(\widehat q_L)}{C(\widehat q_L)}
\ge \rho_\theta-O_p(m_L^{-1/2})
=\rho_\theta-O_p(L^{-1/3}).
\tag{7}
\]
Let
\[
\widehat I_L=
\inf_{\theta'\in\mathcal H}
\int i_{\widehat\theta_{m_L}}(a,\theta')\widehat q_L(da),
\quad
\delta_L=L^{-1/3}\log L,
\]
and take
\[
n_L=\left\lceil
\frac{(1+\delta_L)L}{\widehat I_L}
\right\rceil
\]
fresh confirmatory actions from \(\widehat q_L\). On rare pilot events where \(\widehat I_L\) is too small, use a fixed uniformly informative fallback design and cap the sample size at a constant multiple of L.

Use the fixed pilot estimate as the numerator parameter in
\[
E_t=
\frac{L_t(\widehat\theta_{m_L})}
{\sup_{\theta'\in\mathcal H}L_t(\theta')}.
\tag{8}
\]
Conditional on the pilot, for every \(\theta_0\in\mathcal H\),
\[
E_t\le
\frac{L_t(\widehat\theta_{m_L})}{L_t(\theta_0)}.
\]
The right side is a nonnegative likelihood-ratio martingale under \(\theta_0\), because predictable action kernels cancel. Ville's inequality therefore controls the probability of ever certifying by alpha. A numerical implementation must upper-bound the null likelihood supremum; an approximation from below is anti-conservative.

Under the true safe theta, the expected log-likelihood ratio against \(\theta'\) for one confirmatory action equals
\[
i_\theta(a,\theta')-
D(P_\theta^a\Vert P_{\widehat\theta_{m_L}}^a).
\]
The second term is \(O_p(m_L^{-1})\), uniformly in a. Combining (7), the pilot estimation rate, and the uniform law of large numbers gives
\[
\inf_{\theta'\in\mathcal H}
\log\frac{L_{n_L}(\widehat\theta_{m_L})}{L_{n_L}(\theta')}
\ge L(1+\delta_L)\{1-O_p(L^{-1/3})\}
-O_p(\sqrt L).
\]
Since \(\delta_L=L^{-1/3}\log L\), the right side exceeds L with probability tending to one. Hence power tends to one.

The expected total cost is
\[
\boxed{
\mathbb E_\theta C_T
=LJ(\theta)+O(L^{2/3}\log L)
}
\tag{9}
\]
under (C1)–(C4), with the pilot cost explicitly included. Combining (6) and (9), and taking \(\beta\to0\), gives first-order high-power asymptotic optimality.

For a nonparametric eta(x), root-m estimation is not asserted. If the pilot has error rate \(r_m\) in a norm controlling the information kernels, the excess-cost balance is \(Lr_m+m\). For \(r_m\asymp m^{-\gamma}\), this gives pilot size \(m\asymp L^{1/(1+\gamma)}\) and excess \(O(L^{1/(1+\gamma)})\), subject to uniform entropy and integrability conditions.

**Scope warning:** this is a constructive specialization/extension of controlled sensing and universal likelihood testing. It is not a claim that pilot-based KL allocation or high-power sequential optimality is new.

## 5. S14-T4 — Exact continuous threshold example

Let \(X\sim\mathrm{Unif}[0,1]\), true
\[
\eta(x)=0.08+0.68x,\quad f=0.1,\quad s=0.9,
\]
so the true violation probability is \(q=0.42\). The unsafe threshold is \(q_{\max}=0.425\). Let \(c_0=0.2\), \(c_G(x)=0.5+1.5x\), and both anchor costs equal 1.

The continuous false set has three branches:

- \(H_-\): \(t\in[0.3,0.5]\), \(f_t=0.1-0.1t\), \(s_t=0.9\), and \(\zeta_t(x)=(h(x)-f_t)/(s_t-f_t)\). The entire target (X,G) distribution is unchanged; only negative anchors distinguish this branch.
- \(H_+\): \(t\in[0.3,0.5]\), \(f_t=0.1\), \(s_t=0.9-0.2t\), and \(\zeta_t(x)=(h(x)-f_t)/(s_t-f_t)\). Again the target distribution is unchanged; only positive anchors distinguish this branch.
- \(H_T\): \(u\in[0.2,1]\), \(f,s\) unchanged and \(\zeta_u(x)=\eta(x)+0.16ux\). This changes target G|X but not anchor distributions.

All three branches are unsafe: their smallest endpoint violation probabilities are 0.44096, 0.45405, and 0.436, respectively, all above 0.425.

For each branch the least informative point is its lower endpoint: Bernoulli KL increases monotonically as the relevant f, s, or h_u moves away from the true value. Thus the continuous composite constraints reduce exactly to three endpoint constraints, not merely to a grid approximation.

The negative- and positive-anchor coefficients are
\[
k_-=\operatorname{kl}(0.1,0.07)=0.00615665385,
\]
\[
k_+=\operatorname{kl}(0.9,0.84)=0.01509322141.
\]
Their exact counts per unit log-evidence are \(1/k_-=162.4258930\) and \(1/k_+=66.2549083\).

For the target branch,
\[
k_T(x)=\operatorname{kl}(h(x),h(x)+0.0256x).
\]
The target-only problem is
\[
J_T=\inf_{x\ge0,\,0\le\nu\le xP}
\left\{c_0x+\int c_G\,d\nu:
\int k_T\,d\nu\ge1\right\}.
\]
Write \(\nu(dx)=xr(x)P(dx)\). Then
\[
J_T^{-1}=
\max_{0\le r\le1}
\frac{\int r(x)k_T(x)P(dx)}
{c_0+\int r(x)c_G(x)P(dx)}.
\]
Let rho be this maximum. Dinkelbach's identity gives the scalar equation
\[
\boxed{
\int_0^1[k_T(x)-\rho c_G(x)]_+dx=\rho c_0.
}
\tag{10}
\]
The optimizer is \(r^*(x)=1\{k_T(x)>\rho c_G(x)\}\). Since there is one crossing, it is a threshold rule.

Numerical root solution:
- \(\rho=0.0004375788556\);
- threshold \(x^*=0.7193569410\);
- target units per log-evidence \(=3254.41642\);
- verified target units \(=913.32938\);
- target cost coefficient \(J_T=2285.30238\);
- negative-anchor coefficient \(=162.42589\);
- positive-anchor coefficient \(=66.25491\).

Therefore the exact continuous total coefficient is
\[
\boxed{J=2513.98318.}
\]
The dual target mass is \(J_T\), and
\[
\int_0^1[J_Tk_T(x)-c_G(x)]_+dx=0.2=c_0,
\]
which verifies the active base-cost dual constraint.

Midpoint-discretized primal/dual LPs give:

| X bins | Primal = dual cost | Target units | First verified bin |
|---:|---:|---:|---:|
| 10 | 2525.82039 | 3136.03 | 0.7500 |
| 20 | 2518.39858 | 3125.89 | 0.7250 |
| 40 | 2514.79107 | 3297.52 | 0.7375 |
| 80 | 2514.31919 | 3296.84 | 0.73125 |

The 80-bin value is 0.0134% above the exact integral solution. Every discrete LP has a numerical primal-dual gap below \(10^{-9}\). The finite-grid solver is a numerical check; the continuous theorem and scalar equation establish the exact model result.

## 6. S14-T5 — Strict comparison under the same certification objective

The objective used here is one-sided composite certification:
\[
\sup_{\theta'\in\mathcal H}P_{\theta'}(\text{certify safe})\le\alpha,
\qquad
P_\theta(\text{certify safe})\ge1-\beta.
\]
The comparison must preserve the same false-certificate event, action set, costs, and error levels.

### Xing (2026): finite simple hypotheses and subset sampling

Xing studies i.i.d. random vectors, chooses a subset of coordinates at each sampling time, assigns a cost to each subset, and controls pairwise misclassification probabilities. Its universal lower bound has the structure
\[
\inf_{q\in\mathcal Q}\max_{j\ne i}
\left\{
\varphi_{j,i}(\alpha)
\frac{\sum_Bq(B)C(B)}
{\sum_Bq(B)I_{i,j}(B)}
\right\},
\]
where \(\varphi_{j,i}(\alpha)\sim\log(1/\alpha_{j,i})\) as the error levels vanish. When H is finite and the same action family is used, our coefficient is exactly
\[
J(\theta)=
\inf_{q\in\mathcal Q}
\max_{\theta'\in\mathcal H}
\frac{C(q)}{I_\theta(q,\theta')}.
\]
Thus the finite-alternative leading constant is the same information-per-cost design. We do not claim an improvement over Xing. His original actions are subsets of a common random vector; external positive/negative control populations require an expanded action family and are not literally the same observation architecture.

### Deshmukh, Bhashyam and Veeravalli (2021): composite controlled sensing

Their finite-control model uses composite hypotheses and a controlled observation from a single-parameter exponential family. Its information rate is
\[
D^*(\theta)=
\sup_{q\in\mathcal P(\mathcal U)}
\inf_{\theta'\in\text{other hypotheses}}
\sum_{u\in\mathcal U}q_uD_u(\theta\Vert\theta'),
\]
with a matching asymptotically optimal sequential policy. This is the unit-cost finite-control analogue of our max-min information rate. Our finite-stratum/finite-anchor submodels overlap with this controlled-sensing formulation whenever the action-specific observation laws satisfy its assumptions. Their result already establishes high-power asymptotic attainability in that setting.

### Nitinawarat and Veeravalli (2015): non-uniform control costs

They consider controlled Markovian observations and an arbitrary accumulated control-cost function, and establish asymptotically optimal tests. Consequently, unequal costs and adaptive sequential sensing are also established ingredients. Our distinction is not “cost-aware sensing” by itself; it is the nested conditional action \(r(x)\), the continuous compact action space, and the explicit calibration-anchor dual constraints.

### Amorim et al. (2021): two-phase validation sampling

They optimize validation subsampling in measurement-error settings for estimator efficiency. That is relevant to the pilot/validation architecture, but the target is estimator efficiency, not uniform false-certificate control against a composite unsafe set with unknown reference sensitivity/specificity and paid anchor actions.

### Matched finite-action numerical benchmark

Take two strata with \(p=(0.8,0.2)\), \(\eta=(0.1,0.9)\), \(f=0.1,s=0.9\), \(q=0.26\), and \(q_{\max}=0.275\). Three false states Q2,Q3,Q4 have violation probabilities 0.28493, 0.30353, and 0.34. Q2 is distinguishable only by a positive anchor, Q3 only by a negative anchor, and Q4 by reference verification in stratum 1.

Costs are \(c_0=0.2\), \(c_G=(0.5,2)\), and \(c_-=c_+=1\). The nested LP and a finite-action LP over the four deterministic policies \(r\in\{0,1\}^2\), plus the two anchors, give exactly the same coefficient:
\[
J=140.59674324.
\]
The optimum uses 69.49871 target units, verifies only stratum 1 (55.59897 expected verifications), and takes 48.41626 negative plus 50.48126 positive anchors. The finite-action policy LP has zero coefficient difference from the nested LP. This is the expected controlled-sensing equivalence, not a novelty claim.

For the same nulls and costs:
- full target reference audit plus required anchors: 168.39623;
- uniform 50% target audit plus anchors: 182.29597;
- optimal selective policy: 140.59674.

The selective design saves 16.51% versus full target auditing and 22.87% versus the 50% random-audit benchmark. Without anchors the problem is infeasible because Q2/Q3 match the target stream; without target verification it is infeasible because Q4 changes target G|X but not the anchor laws.

### Oracle high-power scaling check

With the finite toy's optimal action proportions and slack \(\delta_L=L^{-1/4}\), a fixed-look likelihood-ratio certificate was simulated under the safe world. The pilot is omitted in this simulation; the theorem above adds an independent \(o(L)\)-cost pilot. Power rises from 59.91% at L=10 to 99.81% at L=640, while cost per L falls from 219.76 to 168.55 toward the oracle coefficient 140.60. Replication counts and Wilson intervals are stored in the result JSON. This supports the scaling argument but is not a proof, a null calibration study, or a non-oracle pilot experiment.

## 7. Novelty decision and remaining blockers

The following are **not** claimed as new:
- the generic max-min KL information rate;
- a finite-action cost allocation LP;
- asymptotic optimality of controlled sensing;
- pilot-based validation allocation;
- latent-class non-identification without a gold standard.

The possible incremental contribution is narrower: an explicit continuous conditional-verification and anchor-calibration cost frontier, its pointwise positive-part dual, and a least-favourable-state characterization of the verification region, with finite-sample composite-null e-process certification.

Before claiming originality, compare this exact action model against the infinite-control/continuous-state extensions of classical sequential design (Chernoff 1959; Albert 1961), controlled sensing with arbitrary costs, and modern universal inference. The strong-duality theorem above is a standard compact minimax argument applied to this architecture; it is not by itself a Q2-level novelty result.

**Decision:** mathematically coherent and reproducible conditional extension; publication novelty remains unproven. BOF feasibility remains blocked until the positive/negative anchor populations and the target reference measurement are physically available, stable, and independently validated.

## References

1. Xing, Y. (2026). *To minimize the expected total sampling cost in sequential testing about a random vector*. Journal of Multivariate Analysis, 215, 105640. DOI: [10.1016/j.jmva.2026.105640](https://doi.org/10.1016/j.jmva.2026.105640).
2. Deshmukh, A., Bhashyam, S., & Veeravalli, V. V. (2021). *Sequential controlled sensing for composite multihypothesis testing*. Sequential Analysis. DOI: [10.1080/07474946.2021.1912525](https://doi.org/10.1080/07474946.2021.1912525).
3. Nitinawarat, S., & Veeravalli, V. V. (2015). *Controlled sensing for sequential multihypothesis testing with controlled Markovian observations and non-uniform control cost*. Sequential Analysis, 34(1), 1–24. DOI: [10.1080/07474946.2014.961864](https://doi.org/10.1080/07474946.2014.961864).
4. Amorim, G., Tao, R., Lotspeich, S., Shaw, P. A., & Lumley, T. (2021). *Two-phase sampling designs for data validation in settings with covariate measurement error and continuous outcome*. JRSS Series A, 184(4), 1368–1389. DOI: [10.1111/rssa.12689](https://doi.org/10.1111/rssa.12689).
5. Chernoff, H. (1959). *Sequential design of experiments*. Annals of Mathematical Statistics, 30(3), 755–770.
6. Albert, A. E. (1961). *The sequential design of experiments for infinitely many states of nature*. Annals of Mathematical Statistics.
