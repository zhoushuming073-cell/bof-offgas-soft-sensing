# Stage 13 — Joint calibration-cost duality and finite-sample certification with an imperfect reference

**Date:** 2026-12-06  
**Status:** conditional finite-action theory and synthetic demonstration. No BOF validation. This continues Stage 12 after its theory/code/results checkpoint was committed.

## 1. Augmented action model

Let the target parameter be
\[
\theta=(P_X,\eta(\cdot),s,f),
\]
where \(X\) is the cheap target observation, \(V\) is the latent true violation state, and the purchased reference output \(G\) has unknown sensitivity \(s=P(G=1\mid V=1)\) and false-positive rate \(f=P(G=1\mid V=0)\). Write
\[
h_\theta(x)=P_\theta(G=1\mid X=x)
=f+(s-f)\eta(x).
\]
A false state is \(\theta'=(Q_X,\zeta(\cdot),s',f')\) in a prespecified composite set \(\mathcal H\).

There are four acquisition types:
1. cheap target observation X, cost \(c_0\);
2. target reference G after X=x, incremental cost \(c_G(x)\);
3. negative anchor with externally known V=0, yielding G~Bernoulli(f), cost \(c_-\);
4. positive anchor with externally known V=1, yielding G~Bernoulli(s), cost \(c_+\).

Let x be expected cheap target units, \(\nu(dx)\) the expected measure of target G-verifications, and z_-,z_+ the anchor counts, all normalized by the desired log-evidence scale. The availability constraint is \(\nu\le xP_X\).

For an alternative \(\theta'\), the per-unit information is
\[
\mathcal I_{\theta,\theta'}(x,\nu,z_-,z_+)
=xD_{\rm KL}(P_X\Vert Q_X)
+\int\operatorname{kl}(h_\theta(u),h_{\theta'}(u))\,\nu(du)
+z_-\operatorname{kl}(f,f')
+z_+\operatorname{kl}(s,s').
\]
The joint calibration-cost lower-bound program is
\[
J_{\rm cal}(\theta)=\inf
\left\{
c_0x+\int c_G(u)\nu(du)+c_-z_-+c_+z_+:
\inf_{\theta'\in\mathcal H}\mathcal I_{\theta,\theta'}\ge1,\ 
\nu\le xP_X
\right\}.
\]
This is the action-level stopped-KL lower bound with the unknown reference channel included as a nuisance parameter. The anchor terms are essential: they are not optional post-hoc standard-error corrections.

## 2. S13-T1 — Dual of the joint calibration-cost LP

Assume the target and anchor alphabets are finite, or that the relevant measures are tight and the KL kernels are continuous and integrable. Let \(\mu\) be a finite nonnegative measure over \(\mathcal H\), and let \(\lambda(u)\ge0\) be the multiplier for the domination constraint \(\nu\le xP_X\).

The dual is
\[
\boxed{
\max_{\mu\ge0}\mu(\mathcal H)
}
\]
subject to
\[
\int D_{\rm KL}(P_X\Vert Q_X)\,\mu(d\theta')
+\int\lambda(u)P_X(du)\le c_0,
\]
\[
\int\operatorname{kl}(h_\theta(u),h_{\theta'}(u))\,\mu(d\theta')
-\lambda(u)\le c_G(u)
\quad P_X\text{-a.e. }u,
\]
\[
\int\operatorname{kl}(f,f')\,\mu(d\theta')\le c_-,
\qquad
\int\operatorname{kl}(s,s')\,\mu(d\theta')\le c_+.
\]

### Proof

Use nonnegative multipliers \(\mu\) for the information constraints and \(\lambda\) for \(xP_X-\nu\ge0\). The Lagrangian is
\[
\begin{aligned}
\mathcal L={}&c_0x+\int c_G\,d\nu+c_-z_-+c_+z_+\\
&+\int_{\mathcal H}(1-\mathcal I_{\theta,\theta'})\,\mu(d\theta')
+\int\lambda(u)(\nu(du)-xP_X(du)).
\end{aligned}
\]
Collect coefficients of the nonnegative primal variables:
- coefficient of x is \(c_0-\int D(P_X\Vert Q_X)d\mu-\int\lambda dP_X\);
- coefficient of \(\nu(du)\) is \(c_G(u)-\int\operatorname{kl}(h_\theta(u),h_{\theta'}(u))d\mu+\lambda(u)\);
- coefficients of z_- and z_+ are the corresponding costs minus their integrated anchor KL terms.

The infimum over nonnegative x,nu,z is finite exactly when all four dual inequalities hold. The remaining constant is \(\mu(\mathcal H)\), proving weak duality. Under the stated finite-dimensional/compactness and strict-feasibility conditions, standard LP duality gives equality. □

### Complementary slackness

At a primal-dual optimum:
- \(\mu\) is supported on least-favourable false states for which the total information constraint is tight;
- target verification is used only where
  \[
  \int\operatorname{kl}(h_\theta(u),h_{\theta'}(u))\,\mu(d\theta')
  =c_G(u)+\lambda(u);
  \]
- if z_->0, the negative-anchor dual budget binds;
- if z_+>0, the positive-anchor dual budget binds;
- if x>0, the cheap-observation budget binds.

As c0 decreases to zero, the first dual inequality forces the least-favourable measure onto alternatives with \(Q_X=P_X\), and \(\lambda=0\) P_X-almost everywhere. The residual dual constraints still include both anchor budgets. Thus calibration has its own irreducible information cost even when target covariates become free.

## 3. S13-T2 — Observational equivalence makes certification impossible without an anchor

Suppose there is a false \(\theta'\in\mathcal H\) such that
\[
P_X=Q_X,\qquad
h_\theta(x)=h_{\theta'}(x)\quad P_X\text{-a.e. }x.
\]
If no anchor actions are available, every permitted target observation has the same distribution under theta and theta'. The full adaptive transcript distributions are therefore identical by induction on the sampling time. A procedure cannot have false-certification probability at most alpha under theta' and correct-certification probability at least 1-beta under theta when alpha+beta<1. Equivalently, the action-level information is zero for this alternative, so \(J_{\rm cal}=\infty\).

If the anchor actions jointly separate every false alternative and the parameter set is compact, the minimum information rate is positive and the lower-bound LP can be finite. This is a decision-specific identifiability condition; it is stronger than merely requiring that the proxy and reference measurements be correlated.

## 4. Three unsafe latent worlds with one identical target table

Take a target observable table (rows W=0,1; columns G=0,1)
\[
P(W,G)=
\begin{pmatrix}
0.468&0.192\\
0.132&0.208
\end{pmatrix}.
\]
Then P(W=0)=0.66, P(W=1)=0.34, and
\[
P(G=1\mid W=0)=0.29090909,\quad
P(G=1\mid W=1)=0.61176471.
\]

World A has \(P(V=1)=0.40\), reference channel \((f,s)=(0.20,0.70)\), and
\[
P(V=1\mid W=0)=0.18181818,\quad
P(V=1\mid W=1)=0.82352941.
\]
For \(q_{\max}=0.45\), A is safe.

Construct two unsafe alternatives by preserving the same observable conditional probabilities:
- Q2 keeps f'=0.20 but changes s'=0.62. Then
  \[
  \zeta_0=0.21645022,\quad \zeta_1=0.98039216,\quad
  P_{Q2}(V=1)=0.47619048>0.45.
  \]
  Target (W,G) data are unchanged. Only a positive anchor distinguishes Q2 from A, with
  \[
  \operatorname{kl}(0.70,0.62)=0.0140359665.
  \]
- Q3 keeps s'=0.70 but changes f'=0.04. Then
  \[
  \zeta_0=0.38016529,\quad \zeta_1=0.86631016,\quad
  P_{Q3}(V=1)=0.54545455>0.45.
  \]
  Target (W,G) data are unchanged. Only a negative anchor distinguishes Q3 from A, with
  \[
  \operatorname{kl}(0.20,0.04)=0.1760303371.
  \]

Thus neither anchor type alone suffices for this three-world false set. With unit anchor costs, the finite-alternative lower-bound subproblem requires
\[
z_+\ge\frac1{0.0140359665}=71.24554,\qquad
z_-\ge\frac1{0.1760303371}=5.68084,
\]
so the joint calibration coefficient is at least 76.92638 per unit log-evidence threshold. This is exact for the two binding alternatives Q2 and Q3; additional false states can increase the full cost.

## 5. S13-T3 — Finite-sample e-process with unknown channel parameters

Use an independent pilot only to choose the predictable acquisition policy and a fixed reference parameter \(\widetilde\theta\). The confirmatory likelihood includes:
- every cheap target X;
- every selected target G conditional on X;
- every negative-anchor G;
- every positive-anchor G.

For a fixed false \(\theta_0\in\mathcal H\), the likelihood ratio
\[
M_t(\theta_0)=\frac{L_t(\widetilde\theta)}{L_t(\theta_0)}
\]
is a nonnegative martingale under \(\theta_0\): the action-selection kernels are predictable and identical under both parameter values, so they cancel in the conditional likelihood ratio. Define
\[
E_t=\frac{L_t(\widetilde\theta)}
{\sup_{\theta'\in\mathcal H}L_t(\theta')}.
\]
Since \(E_t\le M_t(\theta_0)\) for every \(\theta_0\in\mathcal H\), Ville's inequality gives
\[
\boxed{
\sup_{\theta_0\in\mathcal H}
P_{\theta_0}\left(\sup_t E_t\ge1/\alpha\right)\le\alpha.
}
\]
The nuisance channel is profiled over in the null likelihood; it is not plugged in as known. The pilot is independent and excluded from the confirmatory likelihood, so conditioning on it leaves the e-process valid. Reusing the pilot observations in the likelihood while choosing \(\widetilde\theta\) from them requires a mixture numerator or a separate sample-splitting argument; a plug-in numerator on the same data is not claimed valid.

A numerical implementation must upper-bound the null likelihood supremum. A numerical approximation from below can inflate E_t and invalidate the error guarantee.

## 6. Fixed-look synthetic e-process check

For the three unsafe worlds B, Q2 and Q3 (B is the earlier prevalence-0.60 world), use 18 negative and 214 positive anchor observations. This rounds up the per-log-evidence allocation required by the Q2 and Q3 KL constraints. Target likelihood factors cancel because all four worlds have the same target table.

For each world, 20,000 Monte Carlo paths were generated (seed 3). The test certifies A when
\[
\min_{Q\in\{B,Q2,Q3\}}\log\frac{L_A}{L_Q}\ge\log20.
\]

| True world | Certificates / 20,000 | Rate |
|---|---:|---:|
| A (safe) | 5,177 | 25.885% |
| B (unsafe) | 1 | 0.005% |
| Q2 (unsafe) | 68 | 0.340% |
| Q3 (unsafe) | 41 | 0.205% |

The empirical false-certification rates are below 5%; the finite-sample guarantee comes from the e-process argument, not from these Monte Carlo counts. Power is intentionally modest at the near-minimum information allocation. This experiment is a finite three-alternative illustration, not a full composite-null power study.

## 7. Novelty boundary and next research gate

The latent-class non-identification result is established literature, and generic sequential action-cost minimization is close to Xing (2026). The candidate incremental contribution is the **joint decision-certification cost frontier when the verification channel is itself unknown and calibration anchors are selectable, with a dual characterization of which anchor classes are indispensable**. This remains a candidate, not a proven originality claim.

Next:
1. extend the finite-alternative dual to a continuous composite false set with rigorous strong duality;
2. establish high-power attainability for the joint target/anchor action LP;
3. compare the joint anchor-cost frontier against the best two-phase validation and sequential subset-sampling baselines under identical error objectives;
4. determine whether BOF has independently known positive/negative control states. Without them, broad structural certification remains blocked.

No SCI Q2 readiness claim. No old competition repository changes.
