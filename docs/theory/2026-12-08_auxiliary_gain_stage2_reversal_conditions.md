# Stage 2 — Exact fixed-size composition reversal conditions
2026-12-08. Sole active topic; builds on c9600e0 and docs/theory/2026-12-08_auxiliary_gain_stage1_definitions.md. Conditional mechanism theory and synthetic algebra checks, not new BOF evidence. The matched-size protocol and empirical gate remain open. No changes to historical branches.

## 1. Controlled model and assumptions
Use the Stage 1 fixed k units, m rows per unit, n=km, common independent-of-fitting source validation panel and fixed target panel. Define b(X) and z=phi(X,Z) in R^q to be fixed across all compared compositions, using a prespecified feature map or an independent source-only calibration set excluded from the composition and validation panels. This diagnostic is distinct from the primary full-refit comparison. No clipping in the following linear diagnostic (or clipping inactive); if clipping changes outputs use the actual-prediction identity in section 6. All moments finite. No iid frame assumptions. e=Y-b(X). For candidate training unit j, M_j=E_j^tr[zz^T] and v_j=E_j^tr[ze] under its fixed m-row empirical distribution. For evaluation domain d in {S,T} use M_d=E_d[zz^T], v_d=E_d[ze] with Stage 1 equal-unit weighting; these moments need not equal training moments. M is a second moment, v a cross moment, not necessarily centered covariance. Fixed lambda>0.
For w_j=1(j in C)/k, let H=sum w_j M_j+lambda I, v=sum w_j v_j. Minimize sum w_j E_j^tr[(e-z^T beta)^2]+lambda||beta||^2. Differentiating and solving gives unique beta=H^{-1}v; f=b+z^T beta. H is SPD. Delta_d(beta)=2 v_d^T beta-beta^T M_d beta.

## 2. Theorem 1: exact unit exchange and reversal criterion
For i in C, j outside C, swap i for j, keeping k,m fixed. H'=H+(M_j-M_i)/k and v'=v+(v_j-v_i)/k. Then
  u=beta'-beta=H'^{-1}[v_j-v_i-(M_j-M_i)beta]/k.
Proof: H'(beta'-beta)=v'-H'beta=(v'-v)-(H'-H)beta. Invert. The same formula holds for any finite composition change by replacing the two differences divided by k with sum_l (w'_l-w_l) M_l and sum_l (w'_l-w_l) v_l.
Expansion gives exactly
  Delta_d(C')-Delta_d(C)=L_d-E_d,
  L_d=2(v_d-M_d beta)^T u, E_d=u^T M_d u>=0.
Here E_d in this formula denotes exchange energy, not expectation; equivalently call it E_swap,d. Assuming Delta_S(C)>0 and Delta_T(C)>0, C' is a source-beneficial reversal iff
  E_swap,S-L_S < Delta_S(C)
  E_swap,T-L_T > Delta_T(C).
Equality is zero gain, not strict reversal. This is a finite exchange condition, no Taylor approximation. The source exchange signal v_j-v_i-(M_j-M_i)beta equals the change in residual-feature cross moment after the old correction. H' maps that signal to coefficient change. The target gradient and exchange energy determine sign crossing. This is a diagnostic requiring target outcomes unless v_T is identified by additional assumptions. No claim of a physical causal effect.

## 3. Theorem 2: exact geometry and composition reachability
For M_d positive semidefinite, v_d lies in range(M_d): any a in ker(M_d) has E[(a^T z)^2]=0, hence a^T v_d=0 by Cauchy-Schwarz. Set beta_d^*=M_d^+ v_d and G_d^*=v_d^T M_d^+ v_d (use new notation J_d^* below to avoid collision with Stage 1 relative gain G_d). Then
  Delta_d(beta)=J_d^*-(beta-beta_d^*)^T M_d(beta-beta_d^*),
  J_d^*=v_d^T M_d^+ v_d.
Proof by completing the square using M_d beta_d^*=v_d. Thus positive gain is the interior of an ellipsoid for SPD M_d, or an ellipsoidal cylinder in the rank-deficient case; if J_d^*=0 positive gain is impossible. Negative gain is strictly outside the closed zero contour. Define B_k={beta(w(C)): |C|=k}, and B_k^S={beta in B_k: Delta_S(beta)>0}. Strict composition-induced reversal exists iff B_k^S is nonempty and min_{B_k^S} Delta_T<0<max_{B_k^S} Delta_T. Equivalently B_k intersects both the source-positive/target-positive region and the source-positive/target-negative region. This is exact but not a shortcut to combinatorial enumeration. A continuous mixture of w is a diagnostic relaxation and not necessarily a feasible k-unit composition.

## 4. Theorem 3: reversal without conditional-mean drift
Additional restrictive mechanism hypothesis: for each training unit v_j=M_j theta with the same theta, and for both evaluation domains v_d=M_d theta. A sufficient population model is e=z^T theta+epsilon with E[epsilon|z]=0 in each domain, and training moments satisfying the stated equality exactly (not automatic for finite random samples). Define R(w)=lambda H(w)^{-1}, symmetric with eigenvalues in (0,1]. Then beta=(I-R)theta and
  Delta_d(w)=theta^T [M_d-R M_d R] theta.
Proof: beta=H^{-1}(H-lambda I)theta; expand the square relative to theta, or substitute v_d=M_d theta. Thus for fixed theta a source-beneficial reversal occurs iff theta^T(M_S-R M_S R)theta>0 and theta^T(M_T-R M_T R)theta<0. Fixed-size composition changes R through the training second moments alone.
If M_d is SPD, uniform nonnegative gain over all theta is equivalent to
  ||M_d^{1/2} R M_d^{-1/2}||_2 <= 1.
Proof: put x=M_d^{1/2}theta, then Delta_d=||x||^2-||M_d^{1/2} R M_d^{-1/2} x||^2. A norm>1 is necessary and sufficient for some theta with negative gain, not for every fixed theta, nor sufficient alone for source positivity. For PSD singular M_d use matrix condition M_d-R M_d R >=_PSD 0 rather than inverse square root.
If M_d and R commute (e.g. scalar q=1, or simultaneous diagonalization), diagonalization shows M_d-R M_d R PSD, so gain cannot be negative. Commutation is sufficient, not necessary. Euclidean shrinkage does not imply contraction in a different target metric.

Two-dimensional sharp criterion. In an orthonormal eigenbasis of R, let R=diag(r1,r2), 0<r_i<1, and M_T=[[a,c],[c,b]], a,b>0, c^2<ab. Let rho=c/sqrt(ab) be a normalized uncentered cross moment (correlation only when centered). Then B=M_T-R M_T R has positive diagonal a(1-r1^2), b(1-r2^2) and offdiagonal c(1-r1*r2). B has a negative eigenvalue iff
  rho^2 > (1-r1^2)(1-r2^2)/(1-r1*r2)^2.
Proof: with positive diagonal, B is indefinite iff determinant<0. At equality B PSD singular. Threshold <=1 since (1-r1*r2)^2-(1-r1^2)(1-r2^2)=(r1-r2)^2. Unequal shrinkage creates the possibility of negative target gain in a sufficiently correlated target eigencoordinate system even with invariant outcome law. The criterion is for existence of a harmful signal, not identification of harm for a particular theta. If r_i=1 use original PSD condition, not the strict-diagonal proof. No causal attribution to actual instrument changes.

## 5. Constructive fixed-size counterexample with no concept drift
Let X constant, b=0, theta=(1,1)^T, Y=z^T theta exactly across all domains, lambda=1. All groups centered. Three training groups with moment matrices M0=diag(1,1/9), M1=diag(1,17/9), M2=diag(17,1/9). For a diagonal group diag(a,b), take four rows z=+/-sqrt(2a)e1,+/-sqrt(2b)e2, with Y=z^T theta. Each has exactly m=4 rows. Compare C1={0,1}, C2={0,2}; both k=2,n=8, same common group and identical outcome relation, algorithm and lambda.
Their training moments are I and diag(9,1/9). Hence beta1=(.5,.5), beta2=(.9,.1). Fix independent evaluation distributions with M_S=I and M_T=aa^T+.01 I, a=(1,-.9)^T; e=z^T theta in both. These SPD moments may be realized by centered Gaussian covariates (same full support) with deterministic Y|z, or equal finite symmetric evaluation panels using covariance factors. They are mathematical constructions, not industrial data. Evaluation Y|z is identical, and a source population mixing the candidate training group regimes can also use that same conditional law. Calculated gains:
  C1: Delta_S=1.50, Delta_T=.0225.
  C2: Delta_S=1.18, Delta_T=-.4823.
For target, Delta=2(beta^T a)(theta^T a)-(beta^T a)^2+.01[2 beta^T theta-||beta||^2]. Thus the exact target values are 9/400 and -4823/10000. Source remains beneficial while target reverses, despite fixed training size and invariant linear conditional relation. In this case baseline zero is also optimal given constant X and centered outcomes. The construction is unclipped; can realize finite bounded outcomes by scaling all outcomes and predictions together (and adding a common constant to baseline and outcomes if needed). No claim that the mechanism describes BOF.

## 6. Full-refit scope bridge
For arbitrary actual frozen pairs with b_C changing, set s=b_C'-b_C, t=f_C'-f_C, e=Y-b_C, h=f_C-b_C. Direct expansion yields
  Delta_d(C')-Delta_d(C)=E_d[2(e-h)t-t^2-2es+s^2].
Equivalently if u=h_C'-h_C=t-s,
  Delta_d(C')-Delta_d(C)=E_d[2(e-h)u-u^2-2s(h+u)].
This remains true after clipping and nonlinear refits, with actual prediction differences, and isolates a baseline-change cross term. Proof follows from subtracting the two squared loss differences. It prevents falsely applying the fixed-baseline ridge exchange formula to the primary full-refit experiment. For fixed b and unclipped linear correction, s=0 and u=z^T delta_beta, recovering Theorem 1.

## 7. Numerical falsification performed in this session
Python NumPy, RNG seed 20261208, float64. Explicit four-row training group construction, fit two eight-row sets and compute source and target gains: exactly as section 5 up to floating roundoff. 1000 seeded random cases of four candidate groups with 7 rows each and q=4, swap one of three selected groups, lambda=.3: compare direct ridge refit to exchange formula and direct gain change to formula. Maximum absolute residual 8.881784197001252e-16. Also 1000 randomly drawn r1,r2 in (0,1), rho in (-1,1): compare smallest eigenvalue of M_T-R M_T R to the two-dimensional threshold; zero sign mismatches. These are algebra checks, not statistical validation. Reproduction code appended below (same RNG and loops). No source/target industrial files were fitted.

~~~python
import numpy as np
rng=np.random.default_rng(20261208)
M=[np.diag([1,1/9]),np.diag([1,17/9]),np.diag([17,1/9])]
theta=np.ones(2); MT=np.outer([1,-.9],[1,-.9])+.01*np.eye(2)
for ids in [(0,1),(0,2)]:
    z=np.concatenate([np.vstack([np.diag(np.sqrt(2*np.diag(M[j]))),
                                 -np.diag(np.sqrt(2*np.diag(M[j])))]) for j in ids])
    e=z@theta
    beta=np.linalg.solve(z.T@z/len(z)+np.eye(2),z.T@e/len(z))
    print(ids,len(z),beta,[2*beta@Q@theta-beta@Q@beta for Q in [np.eye(2),MT]])
maxerr=0.; mismatch=0
for _ in range(1000):
    d=4; k=3
    G=rng.normal(size=(4,7,d)); E=rng.normal(size=(4,7))
    M=np.einsum('jnp,jnq->jpq',G,G)/7; v=np.einsum('jnp,jn->jp',G,E)/7
    H=M[:3].mean(0)+.3*np.eye(d); Hp=M[[0,1,3]].mean(0)+.3*np.eye(d)
    b=np.linalg.solve(H,v[:3].mean(0)); bp=np.linalg.solve(Hp,v[[0,1,3]].mean(0))
    db=np.linalg.solve(Hp,(v[3]-v[2]-(M[3]-M[2])@b)/k)
    maxerr=max(maxerr,np.max(abs(bp-b-db)))
    Z=rng.normal(size=(10,d)); Q=Z.T@Z/10; t=Z.T@rng.normal(size=10)/10
    gain=lambda b:2*t@b-b@Q@b
    maxerr=max(maxerr,abs(gain(bp)-gain(b)-(2*(t-Q@b)@db-db@Q@db)))
    r=rng.uniform(0,1,2); rho=rng.uniform(-1,1); R=np.diag(r)
    Q=np.array([[1,rho],[rho,1]]); B=Q-R@Q@R
    crit=(1-r[0]**2)*(1-r[1]**2)/(1-r.prod())**2
    mismatch+=int((np.linalg.eigvalsh(B)[0]<0)!=(rho*rho>crit))
print(maxerr,mismatch)
~~~

## 8. Originality boundary and next gate
Targeted literature search this session: Patil, Du & Tibshirani (ICML 2024), Optimal Ridge Regularization for Out-of-Distribution Prediction, https://proceedings.mlr.press/v235/patil24a.html explicitly studies OOD ridge risk and train/test covariance-signal alignment; very close to section 4. Eyre et al. (ICML 2024), Out of the Ordinary: Spectrally Adapting Regression for Covariate Shift, https://proceedings.mlr.press/v235/eyre24a.html analyzes OLS OOD risk via source/target eigenspectra. Pesaran & Timmermann (2007), Selection of estimation window in the presence of breaks, https://www.sciencedirect.com/science/article/pii/S0304407606000418 already studies estimation sample choices and forecast bias/variance. Chen et al. (2016), Robust Covariate Shift Regression, https://proceedings.mlr.press/v51/chen16d.html addresses sample-selection-induced regression shift. Search result abstracts/metadata inspected, not full theorem-level mapping. Standard ridge normal equations, finite exchange identity, square completion and spectral norm/2x2 determinant test are elementary; no claim of original mathematical priority. The fixed-size composition contrast conditioned on positive source gain and the explicit invariant-law counterexample motivate the empirical mechanism test, but may follow from existing risk results. Need full-text theorem-level comparison before any originality claim. Do not claim a new unlabeled prediction criterion under arbitrary shifts: v_T is not identified by unlabeled features. Under common theta and exact moment model, the contraction condition is a sufficient no-harm rule using target second moments, but common theta is a substantive, not source-verifiable assumption. 
Next: freeze and execute exact-row matched-size BOF protocol on both directions and gases, preserve all compositions and source eligibility, compare full refits with the fixed-representation residual model. Test whether target sign changes survive strong preprocessing and whether the moment/metric mechanism explains them; retain negative results. Independent industrial data gate and E verdict remain unresolved. No other topic expanded.
