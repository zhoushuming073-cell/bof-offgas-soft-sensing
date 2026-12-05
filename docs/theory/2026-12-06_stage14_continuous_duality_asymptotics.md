# Stage 14 — Continuous composite-null duality and first-order asymptotic attainability

**Date:** 2026-12-06  
**Status:** conditional theorem package, exact continuous synthetic example, and finite-grid primal/dual checks. No BOF validation. This note closes the Stage 13 continuous-composite research gate under explicit regularity assumptions.

## Executive summary

This stage establishes:

1. Strong duality and primal/dual attainment for the joint calibration-cost problem with a continuous covariate and a compact continuous composite false set.
2. A positive-part dual that eliminates the pointwise multiplier for the verification-availability constraint.
3. Complementary slackness and a bang-bang structure for optimal target verification: verify all units in regions where the least-favourable information value exceeds marginal cost, none where it is below cost, and allow randomization only on ties.
4. A sequential KL lower bound for every adaptive procedure and a pilot-plus-confirmatory e-process construction attaining the same first-order coefficient as alpha tends to zero and power tends to one.
5. An exact continuous synthetic example with three continuous false-state branches, two indispensable anchor types, and a threshold verification region. The continuous primal and dual values agree at 2257.1793116. Discretized LPs have numerical primal-dual gaps below 4e-12.

The strong-duality and first-order asymptotic arguments use standard convex analysis and controlled-sensing ideas. They are not claimed as new general mathematical principles. The candidate application-specific contribution remains joint certification when both the target reference channel and the latent risk state are imperfect, with the calibration controls treated as paid information actions.

---

## 1. Continuous action model

Let \(\mathcal X\) and \(\mathcal H\) be compact metric spaces. The true cheap-observation law is \(P_X\). A false parameter \(\theta'\in\mathcal H\) induces a cheap-observation law \(Q_X\), a conditional reference-measurement probability \(h_{\theta'}(u)\), and reference-channel error parameters \(f',s'\).

At the true parameter \(\theta\),
\[
h_\theta(u)=f+(s-f)\eta(u),
\]
where \(\eta(u)=P_\theta(V=1\mid X=u)\), \(s=P(G=1\mid V=1)\), and \(f=P(G=1\mid V=0)\).

There are four acquisition types:
- cheap target X, unit cost \(c_0>0\);
- target reference G after observing X=u, incremental cost \(c_G(u)>0\);
- negative anchor with known V=0, cost \(c_->0\), yielding Bernoulli(f);
- positive anchor with known V=1, cost \(c_+>0\), yielding Bernoulli(s).

For each false parameter define
\[
a(\theta')=D_{\rm KL}(P_X\Vert Q_X),
\]
\[
b(\theta',u)=\operatorname{kl}(h_\theta(u),h_{\theta'}(u)),
\]
\[
d_-(\theta')=\operatorname{kl}(f,f'),\qquad
d_+(\theta')=\operatorname{kl}(s,s').
\]

Let x be the expected number of cheap target observations per unit log-evidence scale. Let v(u) be the density, with respect to P_X, of target units receiving G. The availability restriction is \(0\le v(u)\le x\). Let z_-,z_+ be the corresponding anchor counts.

The primal semi-infinite LP is
\[
\begin{aligned}
J(\theta)=\inf_{x,v,z_-,z_+}\quad&
c_0x+\int c_G(u)v(u)P_X(du)+c_-z_-+c_+z_+\\
\text{s.t.}\quad&
x a(\theta')+\int b(\theta',u)v(u)P_X(du)\\
&\quad+z_-d_-(\theta')+z_+d_+(\theta')\ge1,
\quad\forall\theta'\in\mathcal H,\\
&x\ge0,\quad 0\le v\le x,\quad z_-,z_+\ge0.
\end{aligned}
\tag{P}
\]

The function v is an element of \(L^\infty(P_X)\). This is the exact continuous-covariate analogue of the finite-stratum action LP. The availability condition is not optional: it records that G can only be purchased after the corresponding target X has arrived.

## 2. S14-T1 — Strong duality and attainment

### Assumptions

(B1) \(\mathcal X,\mathcal H\) are compact metric spaces and \(P_X\) is a Borel probability measure.

(B2) \(a,d_-,d_+\) are continuous bounded functions on \(\mathcal H\); \(b\) is jointly continuous and bounded on \(\mathcal H\times\mathcal X\).

(B3) \(c_G\in C(\mathcal X)\) and \(0<\underline c_G\le c_G(u)\le\overline c_G<\infty\). Also \(c_0,c_-,c_+>0\).

(B4) The primal is feasible with finite cost. Equivalently, there is a finite acquisition allocation whose information is uniformly positive over \(\mathcal H\). By scaling that allocation, there is a strict feasible point \(\bar w\) and \(\rho>0\) such that
\[
\inf_{\theta'\in\mathcal H}\mathcal I_{\theta,\theta'}(\bar w)\ge1+\rho.
\]

(B4) is the uniform identifiability condition. If some false state is observationally identical under every available target and anchor action, no finite-cost uniform certificate exists.

Define
\[
B_\mu(u)=\int_{\mathcal H}b(\theta',u)\,\mu(d\theta'),
\]
for a finite nonnegative Borel measure \(\mu\) on \(\mathcal H\).

### Theorem 1 — Continuous composite-null strong duality

Under (B1)–(B4), the primal problem (P) and the following dual both attain their optima, and their values are equal:
\[
\boxed{
\begin{aligned}
J(\theta)=\max_{\mu\in\mathcal M_+(\mathcal H)}\quad&
\mu(\mathcal H)\\
\text{s.t.}\quad&
\int_{\mathcal H}a(\theta')\,\mu(d\theta')\\
&+\int_{\mathcal X}[B_\mu(u)-c_G(u)]_+P_X(du)
\le c_0,\\
&\int_{\mathcal H}d_-(\theta')\,\mu(d\theta')\le c_-,\\
&\int_{\mathcal H}d_+(\theta')\,\mu(d\theta')\le c_+.
\end{aligned}}
\tag{D}
\]

The notation \([r]_+=\max(r,0)\) denotes the positive part.

### Proof — weak duality and elimination of the availability multiplier

For any nonnegative finite measure \(\mu\) on \(\mathcal H\), define the Lagrangian
\[
\mathcal L(w,\mu)
=C(w)+\int_{\mathcal H}(1-\mathcal I_{\theta,\theta'}(w))\,\mu(d\theta').
\]
Collecting terms gives
\[
\begin{aligned}
\mathcal L
={}&\mu(\mathcal H)
+x\left(c_0-\int a\,d\mu\right)\\
&+\int v(u)\{c_G(u)-B_\mu(u)\}P_X(du)\\
&+z_-\left(c_--\int d_-\,d\mu\right)
+z_+\left(c_+-\int d_+\,d\mu\right).
\end{aligned}
\]
For fixed x, the pointwise constraint \(0\le v(u)\le x\) implies
\[
\inf_{0\le v(u)\le x}
v(u)\{c_G(u)-B_\mu(u)\}
=x\min\{0,c_G(u)-B_\mu(u)\}.
\]
Therefore the infimum over x,v,z is finite exactly when
\[
\int a\,d\mu+\int[B_\mu-c_G]_+dP_X\le c_0,
\]
and the two anchor inequalities in (D) hold. The resulting dual objective is \(\mu(\mathcal H)\). This proves weak duality.

Equivalently, the multiplier \(\lambda(u)\) in the Stage 13 dual can be eliminated exactly:
\[
\lambda^*(u)=[B_\mu(u)-c_G(u)]_+.
\]
Joint continuity of b makes \(B_\mu\) continuous, so this is a valid measurable multiplier.

### Proof — strong duality

Let \(\mathcal K=\{(x,v,z_-,z_+):x\ge0,\,0\le v\le x,\,z_-,z_+\ge0\}\), and let \(A:\mathcal K\to C(\mathcal H)\) map an allocation to its information function. Joint continuity and boundedness of the kernels imply \(Aw\in C(\mathcal H)\).

Define the perturbed value function
\[
\mathcal V(g)=\inf\{C(w):w\in\mathcal K,\ Aw\ge g\},
\qquad g\in C(\mathcal H).
\]
It is convex and coordinatewise nondecreasing. By (B4), there is \(\bar w\) with \(A\bar w\ge(1+\rho)\mathbf1\). Thus \(\bar w\) is feasible for every g in an open sup-norm neighborhood of \(\mathbf1\). In that neighborhood, \(\mathcal V\) is finite and bounded above by \(C(\bar w)\), and below by zero. A convex function finite on an open neighborhood is continuous there and has a continuous supporting subgradient at \(\mathbf1\).

By the Riesz representation theorem, this subgradient is a finite signed Borel measure \(\mu\). Monotonicity of \(\mathcal V\) implies \(\mu\ge0\). The subgradient inequality gives, for every \(w\in\mathcal K\),
\[
C(w)\ge \mathcal V(\mathbf1)+\langle\mu,Aw-\mathbf1\rangle.
\]
Since \(\mathcal V(\mathbf1)=J(\theta)\), scaling w along the cone \(\mathcal K\) yields
\[
C(w)-\langle\mu,Aw\rangle\ge0
\quad\text{for every }w\in\mathcal K.
\]
This is exactly the dual feasibility condition derived above. Taking w=0 in the supporting inequality also gives \(\mu(\mathcal H)\ge J(\theta)\). Weak duality gives the reverse inequality. Hence
\[
J_{\rm D}=J_{\rm P}.
\]
This proves strong duality. \(\square\)

### Primal and dual attainment

For primal attainment, a cost-bounded minimizing sequence has bounded x,z_-,z_+ and \(0\le v\le x\). The corresponding v sequence is bounded in \(L^\infty(P_X)\), hence has a weak-star convergent subnet. Every information constraint is weak-star closed because \(b(\theta',\cdot)\in L^1(P_X)\); the objective is weak-star continuous because \(c_G\in L^1(P_X)\). Thus a primal minimizer exists.

For dual attainment, the strict feasible point \(\bar w=(\bar x,\bar v,\bar z_-,\bar z_+)\) bounds the total mass of every dual feasible measure:
\[
(1+\rho)\mu(\mathcal H)\le C(\bar w).
\]
To verify this, use \(0\le\bar v\le\bar x\) and the pointwise inequality
\[
\bar v B_\mu-\bar x(B_\mu-c_G)_+
\le \bar v c_G.
\]
The dual feasible measures are therefore weak-star bounded. Joint continuity of b makes \(\mu\mapsto B_\mu\) continuous into \(C(\mathcal X)\); the positive-part map is continuous in the sup norm. Hence the dual feasible set is weak-star closed and compact, and the maximum is attained. \(\square\)

## 3. S14-T2 — Complementary slackness and the continuous audit structure

Let \(w^*=(x^*,v^*,z_-^*,z_+^*)\) and \(\mu^*\) be primal and dual optima. Define
\[
B^*(u)=\int_{\mathcal H}b(\theta',u)\,\mu^*(d\theta').
\]

The primal-dual gap decomposes into nonnegative terms:
\[
\begin{aligned}
0={}&
\int_{\mathcal H}(\mathcal I_{\theta,\theta'}(w^*)-1)\,\mu^*(d\theta')\\
&+x^*\left[c_0-\int a\,d\mu^*-\int(B^*-c_G)_+dP_X\right]\\
&+z_-^*\left[c_--\int d_-d\mu^*\right]\\
&+z_+^*\left[c_+-\int d_+d\mu^*\right]\\
&+\int_{\mathcal X}
\left[v^*(c_G-B^*)+x^*(B^*-c_G)_+\right]dP_X.
\end{aligned}
\]

Consequently:

1. **Least-favourable states:** \(\mu^*\) is supported on false states satisfying \(\mathcal I_{\theta,\theta'}(w^*)=1\).
2. **Anchor activation:** if \(z_-^*>0\), then \(\int d_-d\mu^*=c_-\); if \(z_+^*>0\), then \(\int d_+d\mu^*=c_+\).
3. **Cheap-observation activation:** if \(x^*>0\), the first dual budget binds.
4. **Bang-bang target verification:**
   \[
   \boxed{
   \begin{cases}
   v^*(u)=x^*,&B^*(u)>c_G(u),\\
   v^*(u)=0,&B^*(u)<c_G(u),\\
   0\le v^*(u)\le x^*,&B^*(u)=c_G(u).
   \end{cases}}
   \quad P_X\text{-a.e.}
   \]

Thus an optimal target verification policy is deterministic almost everywhere: verify all units in covariate regions where least-favourable information value exceeds incremental cost, and verify none where it does not. Randomization is needed only on the tie set. This is a structural consequence of the linear acquisition model, not a universal property of nonlinear or capacity-constrained audit designs.

## 4. S14-T3 — Sequential information lower bound

Let \(\mathsf C\) denote the event that a procedure issues a positive safety certificate. Suppose
\[
P_\theta(\mathsf C)\ge1-\beta,\qquad
\sup_{\theta'\in\mathcal H}P_{\theta'}(\mathsf C)\le\alpha,
\quad 1-\beta>\alpha.
\]
Let N be the number of cheap target units, M(du) the random measure counting target reference verifications at covariate values in du, and \(N_-,N_+\) the anchor counts.

For any \(\theta'\in\mathcal H\), the stopped change-of-measure identity gives
\[
\begin{aligned}
D_{\rm KL}(\mathbb P_\theta^\pi\Vert\mathbb P_{\theta'}^\pi)
={}&E_\theta[N]a(\theta')\\
&+\int b(\theta',u)E_\theta[M(du)]\\
&+E_\theta[N_-]d_-(\theta')
+E_\theta[N_+]d_+(\theta').
\end{aligned}
\tag{1}
\]
The predictable action-selection kernels cancel from the likelihood ratio. The identity requires finite expected counts and integrable log-likelihood increments.

By data processing applied to the certificate event,
\[
D_{\rm KL}(\mathbb P_\theta^\pi\Vert\mathbb P_{\theta'}^\pi)
\ge \operatorname{kl}(1-\beta,\alpha).
\tag{2}
\]
Moreover, for every measurable A,
\[
E_\theta[M(A)]
\le E_\theta\left[\sum_{j=1}^{N}1\{X_j\in A\}\right]
=P_X(A)E_\theta[N],
\]
where the last equality follows from the iid arrival law and optional-sampling/Wald argument. Thus
\[
E_\theta[M(du)]\le E_\theta[N]P_X(du).
\]

Set \(K_{\alpha,\beta}=\operatorname{kl}(1-\beta,\alpha)\) and normalize all expected action counts by \(K_{\alpha,\beta}\). Equations (1)–(2) show that the normalized counts are feasible for (P). Therefore every adaptive policy satisfies
\[
\boxed{
E_\theta[\operatorname{TotalCost}]
\ge J(\theta)\operatorname{kl}(1-\beta,\alpha).
}
\tag{LB}
\]

This lower bound covers adaptive verification and adaptive anchor selection; it is not restricted to fixed sampling proportions.

## 5. S14-T4 — Pilot-based high-power attainability

The lower bound alone does not establish optimality. We now construct a matching first-order procedure under explicit regularity conditions.

### Additional assumptions

(C1) The continuous covariate model is embedded in a fixed-dimensional compact parametric family \(\Theta\subset\mathbb R^d\). The false set \(\mathcal H\) is fixed for the one-sided safety decision.

(C2) All target density ratios and Bernoulli probabilities are bounded away from zero and infinity uniformly. Log-likelihood increments and their first derivatives in the parameter are uniformly bounded.

(C3) The pilot uses a fixed exploration design with positive sampling fractions for target-reference observations and both anchor types. An independent pilot estimator satisfies
\[
E_\theta\|\widehat\theta_m-\theta\|=O(m^{-1/2})
\]
uniformly over a compact safe parameter subset \(\Theta_0\).

(C4) Uniform strict feasibility holds over \(\Theta_0\); optimal allocations and the value function are uniformly bounded. The information kernels are uniformly Lipschitz in the true parameter, and \(J(\theta)\) is locally Lipschitz.

(C5) The compact finite-dimensional likelihood-ratio class has polynomial covering numbers and a uniform bounded-increment concentration bound. Consequently, its empirical log-likelihood ratios obey a uniform deviation of order \(O_P(\sqrt{L\log L})\) for O(L) confirmatory observations.

These conditions allow continuous X but do not cover arbitrary nonparametric \(\eta(x)\). A nonparametric extension requires explicit smoothness/entropy assumptions and a corresponding pilot rate.

### Construction

Let \(L=\log(1/\alpha)\). Choose
\[
m_L=\lceil L^{2/3}\rceil,\qquad
\delta_L=L^{-1/8}.
\]
The independent pilot costs O(m_L), estimates \(\theta\), and is excluded from the confirmatory likelihood.

Solve (P) at \(\widehat\theta_{m_L}\), obtaining
\[
\widehat w=(\widehat x,\widehat v,\widehat z_-,\widehat z_+).
\]
Scale all confirmatory rates by \(1+2\delta_L\). In particular, if \(\widehat x>0\), the target audit propensity is
\[
\widehat r(u)=\widehat v(u)/\widehat x\in[0,1].
\]
Take
\[
n=\lceil(1+2\delta_L)L\widehat x\rceil
\]
cheap target units, audit each with predictable probability \(\widehat r(X)\), and take the corresponding rounded-up positive and negative anchor counts.

Use the confirmatory e-process
\[
E_t=
\frac{L_t(\widehat\theta_{m_L})}
{\sup_{\theta'\in\mathcal H}L_t(\theta')}.
\tag{3}
\]
Conditional on the independent pilot, the numerator is a fixed valid likelihood. For any fixed null \(\theta_0\in\mathcal H\),
\[
E_t\le
\frac{L_t(\widehat\theta_{m_L})}{L_t(\theta_0)},
\]
and the right side is a nonnegative likelihood-ratio martingale under \(\theta_0\), because the predictable acquisition kernels cancel. Ville's inequality therefore gives
\[
\sup_{\theta_0\in\mathcal H}
P_{\theta_0}\left(\sup_tE_t\ge1/\alpha\mid\text{pilot}\right)
\le\alpha.
\]
Integrating over the pilot preserves the level. The pilot is not reused in (3); reusing it would require a mixture numerator or another valid conditional construction.

### Theorem 2 — First-order asymptotic attainability

Under (C1)–(C5), for every \(\theta\in\Theta_0\), the construction above has type-I error at most \(\alpha\), power tending to one, and
\[
\boxed{
\frac{E_\theta[\operatorname{TotalCost}]}
{\log(1/\alpha)}
\longrightarrow J(\theta)
}
\qquad\text{as }\alpha\downarrow0.
\]

### Proof

Let \(e_L=\|\widehat\theta_{m_L}-\theta\|\). By (C3),
\[
e_L=O_P(L^{-1/3}),\qquad
E[e_L]=O(L^{-1/3}).
\]
Uniform Lipschitzness of the information kernels and boundedness of the estimated optimal allocation imply
\[
\inf_{\theta'\in\mathcal H}
\mathcal I_{\theta,\theta'}(\widehat w)
\ge1-O_P(e_L).
\]
After scaling by \(1+2\delta_L\), the true information against every false state is at least \(1+\delta_L\) with probability tending to one, because
\[
e_L=o_P(\delta_L).
\]

For the true parameter \(\theta\), decompose the log e-process:
\[
\log E_n
=\inf_{\theta'\in\mathcal H}
\left\{\log\frac{L_n(\theta)}{L_n(\theta')}
+\log\frac{L_n(\widehat\theta_{m_L})}{L_n(\theta)}
\right\}.
\]
The first term has uniform mean at least \(L(1+\delta_L)\), up to integer-rounding error. By (C5), its uniform empirical deviation is \(O_P(\sqrt{L\log L})\). The second term is bounded in probability by
\[
O_P(Le_L)=O_P(L^{2/3})
\]
using the bounded parameter score in (C2). Hence
\[
\log E_n
\ge L+L\delta_L
-O_P(L^{2/3}+\sqrt{L\log L}).
\]
Since
\[
L\delta_L=L^{7/8}
\gg L^{2/3}+\sqrt{L\log L},
\]
we have \(P_\theta(E_n\ge1/\alpha)\to1\).

For cost, the pilot contributes O(L^{2/3}). The confirmatory cost is
\[
(1+2\delta_L)LJ(\widehat\theta_{m_L})+O(1).
\]
By (C3)–(C4),
\[
E_\theta[J(\widehat\theta_{m_L})]
=J(\theta)+O(L^{-1/3}).
\]
Therefore
\[
\frac{E_\theta[\operatorname{TotalCost}]}L
=J(\theta)+O(L^{-1/8})+O(L^{-1/3})
\longrightarrow J(\theta).
\]

Finally, for any sequence \(\beta_L\to0\),
\[
\frac{\operatorname{kl}(1-\beta_L,\alpha)}{\log(1/\alpha)}
\longrightarrow1.
\]
The universal lower bound (LB) and the construction's upper bound coincide to first order. \(\square\)

**Scope:** This is first-order asymptotic optimality in the high-power regime \(\alpha\downarrow0,\ \beta\downarrow0\). It does not claim second-order optimality, optimal finite-budget power, or a uniform root-m pilot rate in arbitrary nonparametric models.

## 6. S14-T5 — Exact continuous synthetic example

We construct a continuous false set with three branches, each requiring a different information channel.

Let
\[
X\sim U[0,1],\qquad h(x)=0.2+0.2x,\quad f=0.1,\quad s=0.9.
\]
The true violation regression is
\[
\eta(x)=\frac{h(x)-0.1}{0.8}=0.125+0.25x,
\]
so the true violation prevalence is \(q=E[\eta(X)]=0.25\). Set the safety threshold \(q_{\max}=0.252\).

Let t range continuously over [0.2,1]. The false set is the union of:

**Branch A — negative-anchor alternatives**
\[
f'_t=0.1-0.08t,\quad s'_t=0.9,\quad
\zeta_{A,t}(x)=\frac{h(x)-f'_t}{s'_t-f'_t}.
\]
This changes latent prevalence but leaves \(P(G=1\mid X=x)=h(x)\) unchanged. Only negative anchors distinguish it.

**Branch B — positive-anchor alternatives**
\[
f'_t=0.1,\quad s'_t=0.9-0.08t,\quad
\zeta_{B,t}(x)=\frac{h(x)-0.1}{s'_t-0.1}.
\]
Again the target (X,G) law is unchanged. Only positive anchors distinguish it.

**Branch C — target-reference alternatives**
\[
f'_t=0.1,\quad s'_t=0.9,\quad
\zeta_{C,t}(x)=
\frac{h(x)+(0.04+0.04x)t-0.1}{0.8}.
\]
Here the anchor channel is unchanged, but the target G|X law differs.

All probabilities remain in the interior. The three false-branch violation prevalences at t=0.2 are:
\[
q_A=0.26470588,\quad
q_B=0.25510204,\quad
q_C=0.265,
\]
all strictly above 0.252. They increase with t. For each branch, the corresponding KL information is also increasing in t, so the worst false state is its t=0.2 endpoint. Thus the infinite continuous constraint set reduces exactly to three binding boundary alternatives in this particular example; this reduction is proved by monotonicity, not by grid approximation.

Set
\[
c_0=0.05,\quad c_G(x)=0.2+0.1x,\quad c_-=c_+=1.
\]
The exact primal becomes
\[
\begin{aligned}
\min\quad&0.05x+\int_0^1(0.2+0.1u)v(u)\,du+z_-+z_+\\
\text{s.t.}\quad&
z_-\operatorname{kl}(0.1,0.084)\ge1,\\
&z_+\operatorname{kl}(0.9,0.884)\ge1,\\
&\int_0^1b_C(u,0.2)v(u)\,du\ge1,\quad0\le v\le x.
\end{aligned}
\]

For the target-reference branch, the dual multiplier \(\mu_C\) solves
\[
\int_0^1[\mu_C b_C(u,0.2)-c_G(u)]_+du=c_0.
\]
Writing h=0.2+0.2u, one has \(b_C(u,0.2)=\operatorname{kl}(h,1.04h)\) and \(c_G(u)=0.1+0.5h\). Direct differentiation gives
\[
\frac{d}{dh}\frac{\operatorname{kl}(h,1.04h)}{0.1+0.5h}
=\frac{(0.1+0.5h)b'(h)-0.5b(h)}{(0.1+0.5h)^2},
\]
where
\[
b'(h)=-\log(1.04)+\log\frac{1-1.04h}{1-h}-1+
\frac{1.04(1-h)}{1-1.04h}.
\]
This derivative is positive for \(h\in[0.2,0.4]\) (its minimum is approximately 0.0036726), so the active region is [u*,1], where
\[
\mu_C b_C(u^*,0.2)=c_G(u^*).
\]
Numerical quadrature and scalar root finding give:

- Threshold \(u^*=0.2573406212\).
- Target acquisition rate \(x_0^*=3484.7384633\).
- Optimal audit probability \(r^*(u)=1\{u\ge u^*\}\).
- Negative-anchor rate \(z_-^*=634.5590371\).
- Positive-anchor rate \(z_+^*=768.0903877\).
- Dual masses at the three least-favourable alternatives:
  \[
  \mu_A=634.5590371,\quad
  \mu_B=768.0903877,\quad
  \mu_C=854.5298867.
  \]

The cost breakdown is:
| Component | Cost coefficient |
|---|---:|
| Cheap target observations | 174.2369232 |
| Target reference verification | 680.2929636 |
| Negative anchors | 634.5590371 |
| Positive anchors | 768.0903877 |
| **Primal total** | **2257.1793116** |
| **Dual total** | **2257.1793116** |

All three information constraints equal one. The positive-part dual budget equals 0.05. The primal-dual difference from quadrature is below \(6\times10^{-9}\).

### Finite-grid LP check

The same problem was discretized on equally spaced midpoint bins and solved independently as primal and dual linear programs. Results:

| Covariate bins | Primal value | Dual value | Absolute gap |
|---:|---:|---:|---:|
| 20 | 2257.243884 | 2257.243884 | 4.55e−13 |
| 40 | 2257.205365 | 2257.205365 | 0 |
| 80 | 2257.189149 | 2257.189149 | 0 |
| 160 | 2257.180408 | 2257.180408 | 4.55e−13 |
| 320 | 2257.179806 | 2257.179806 | 9.09e−13 |
| 640 | 2257.179417 | 2257.179417 | 3.18e−12 |

The grid objective converges to the continuous quadrature value. The optimal audit region's lower boundary converges to u*=0.25734. These are synthetic numerical checks, not BOF evidence.

## 7. Pilot scaling and the exact asymptotic regime

The construction uses
\[
m_L=L^{2/3},\qquad \delta_L=L^{-1/8}.
\]
Then
\[
m_L/L=L^{-1/3}\to0,\quad
m_L^{-1/2}=L^{-1/3}=o(\delta_L),
\]
and
\[
\frac{L\delta_L}{\sqrt{L\log L}}
=\frac{L^{3/8}}{\sqrt{\log L}}\to\infty.
\]
Thus the pilot cost is first-order negligible, pilot error is dominated by the safety slack, and the slack dominates confirmatory stochastic fluctuations. The \(L^{2/3}\) pilot size balances the generic plug-in design regret \(L m^{-1/2}\) against pilot cost m. It is a convenient second-order balance, not a universal optimal pilot schedule.

## 8. Literature comparison and novelty boundary

The generic information-cost and asymptotic active-sampling ideas are established.

- **Xing (2026), Journal of Multivariate Analysis 215, 105640, DOI 10.1016/j.jmva.2026.105640.** Studies sequential sampling of subsets of coordinates from iid random vectors under multiple simple hypotheses and unequal subset costs. It derives a universal information lower bound and a procedure attaining the bound asymptotically, using an optimal sampling distribution and exploration. Its action set is a finite powerset of coordinates and its hypotheses are simple distributions. Our model instead has a continuous covariate-dependent verification action constrained by \(v\le x\), a continuous composite false set, latent-risk decision constraints, and two separately priced anchor channels for an unknown measurement-error mechanism. We must not claim that KL lower bounds, optimal sampling mixtures, or first-order sequential cost optimality are new.
- **Deshmukh, Bhashyam and Veeravalli (2021), Sequential Analysis 40, 259–289, DOI 10.1080/07474946.2021.1912525.** Treats sequential controlled sensing for composite multihypothesis testing in a single-parameter exponential-family setting and establishes asymptotic optimality. Thus generic composite controlled sensing is also not new.
- **Amorim et al. (2021), JRSS Series A 184, 1368–1389, DOI 10.1111/rssa.12689.** Develops optimal and nearly optimal two-phase validation sampling under covariate measurement error. Its objective is estimator precision, rather than sequential error-controlled risk certification with paid positive/negative anchor calibration.

The narrow candidate contribution is therefore the **joint continuous-covariate information-cost frontier for decision-specific risk certification when the reference channel is itself imperfect and its positive/negative calibration controls are selectable actions**, together with the positive-part dual and active-region characterization. This is a candidate distinction, not yet an established novelty claim. The strong-duality proof itself is an application of convex value-function separation, not a new general theorem.

## 9. Limitations and next gates

1. The asymptotic attainability theorem uses a fixed-dimensional regular parametric family and a root-m independent pilot. It does not cover arbitrary nonparametric \(\eta(x)\), weak identification \(s-f\to0\), or unbounded likelihood ratios.
2. The exact composite-null likelihood supremum must be computed or conservatively upper-bounded. A numerical lower approximation to the supremum can invalidate the e-process.
3. The result is first-order and high-power. Second-order expected-cost optimality, finite-budget power, and fully adaptive policies remain open.
4. The mathematical model requires independently known-status positive and negative anchor populations. The current BOF measurement audit did not identify such validated controls or a general exact structural-failure label. Industrial feasibility remains blocked.
5. The comparison with Xing (2026) and controlled-sensing literature is based on accessible article text/abstract and model statements. A full theorem-by-theorem manuscript comparison is still required before making any originality claim.

**Decision:** CONTINUE, with a narrow and explicitly conditional contribution. No SCI Q2 readiness claim. No changes to the old competition repository.

## References

1. Xing, Y. (2026). To minimize the expected total sampling cost in sequential testing about a random vector. *Journal of Multivariate Analysis*, 215, 105640. https://doi.org/10.1016/j.jmva.2026.105640
2. Deshmukh, A., Bhashyam, S., & Veeravalli, V. V. (2021). Sequential controlled sensing for composite multihypothesis testing. *Sequential Analysis*, 40, 259–289. https://doi.org/10.1080/07474946.2021.1912525
3. Amorim, G., Tao, R., Lotspeich, S., Shaw, P. A., Lumley, T., & Shepherd, B. E. (2021). Two-phase sampling designs for data validation in settings with covariate measurement error and continuous outcome. *Journal of the Royal Statistical Society: Series A*, 184(4), 1368–1389. https://doi.org/10.1111/rssa.12689
