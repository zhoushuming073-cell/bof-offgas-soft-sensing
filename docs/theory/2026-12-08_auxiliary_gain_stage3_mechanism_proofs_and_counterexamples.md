# Stage 3 — Sharp mechanism bounds, finite-sample counterexamples and identification obstruction
2026-12-08. Sole active research topic. Builds on c9600e0 and 086857f. Fixed k,m,n=km, fixed source/target evaluation panels, fixed baseline and auxiliary representation, unclipped linear ridge diagnostic, lambda>0. This is conditional mathematical work, not confirmation of BOF mechanism, no new industrial fitting. The E verdict remains. Stage 2 counterexample gains independently verified with exact fractions.

## 1. Sharp uniform spectral boundary (conditional theorem)
Use M_C=mean_{j in C} M_j and H=M_C+lambda I. Assume exact shared signal moments v_j=M_j theta and v_d=M_d theta for all training units and both evaluation domains; empirical equality is stronger than population E[epsilon|z]=0. R=lambda H^{-1}. Then beta=(I-R)theta and Delta_T=theta^T B theta, B=M_T-R M_T R.
Define F=(I-R)(I+R)^{-1}=M_C(M_C+2lambda I)^{-1}; the letter F avoids confusing the gain random variable D_C or the baseline b. Let a=lambda_min(F)>0, b=lambda_max(F). Let K>=1 bound the SPD target moment matrix spectral condition number. Then B is PSD for EVERY SPD M_T with kappa(M_T)<=K iff
(K-1)/(K+1) <= 2 sqrt(ab)/(a+b).
When a<b the exact threshold is Kcrit=((sqrt(b)+sqrt(a))/(sqrt(b)-sqrt(a)))^2; a=b>0 gives Kcrit=infinity. The statement is uniform over both M_T and theta, not a claim that actual harm occurs whenever K>Kcrit.

Proof. Congruence by (I+R)^{-1} yields (F M_T+M_T F)/2. Scale target matrices so that I<=M_T<=K I, exactly the relevant cone up to positive scaling. Write M_T=I+(K-1)P with 0<=P<=I. For unit x, let y=F x, mu=x^T y, nu=||y||. Then x^T F M_T x=mu+(K-1) tr(P G), G=(xy^T+yx^T)/2. The two potentially nonzero eigenvalues of G are (mu+nu)/2 and (mu-nu)/2 (if x,y are collinear interpret the zero eigenvalue accordingly). The minimum tr(P G) equals the sum of negative eigenvalues, attained by the orthogonal projector onto the negative eigenspace. Hence the minimum is ((K+1)mu-(K-1)nu)/2.
From F^2<=(a+b)F-ab I, nu^2<=(a+b)mu-ab. Minimize mu^2/[(a+b)mu-ab] for mu in [a,b]; minimum 4ab/(a+b)^2 at mu=2ab/(a+b). Equality attained with squared eigenvector weights b/(a+b) on a and a/(a+b) on b. Thus inf mu/nu=2sqrt(ab)/(a+b). Substitution proves necessity and sufficiency; for K>Kcrit the specified projection P gives an explicit negative direction theta=(I+R)^{-1}x. At equality uniform PSD holds, with a zero direction for an extremal matrix. If F=aI then R scalar, direct B=(1-r^2)M_T. If M_C singular but nonzero, a=0<b, take x with arbitrarily small nonzero component in the b-eigendirection and remainder in ker(F); mu/nu tends to zero. Every K>1 admits harm, K=1 is safe. If M_C=0 then R=I, beta=0 and Delta=0. If M_T singular, the condition-number formulation does not apply; use B directly. In particular q>n may make the uniform rule vacuous. Do not regularize target M_T and claim the same estimand.

Composition implication: changing C changes F and Kcrit without changing n. If C1 has M_C1=cI, c>0, and C2 has SPD anisotropic M_C2, and source evaluation M_S=I, then for K>Kcrit(C2) there exist one common theta and one fixed M_T with kappa<=K such that both source gains are strictly positive, target C1 gain strictly positive, target C2 gain negative. Proof: use extremal construction for C2, theta nonzero; source I commutes with both R and R has eigenvalues <1; C1 R scalar, so target gain positive. Both train moment matrices can be realized by equal-row symmetric designs; exact one-unit exchange example already in Stage 2. For arbitrary actual fixed compositions/target/signal, exceeding the bound is only a possibility statement. Counterexample to sufficiency: pick M_T diagonal in R's eigenbasis with arbitrarily large condition number. B remains PSD. Even for indefinite B, a fixed theta in its positive eigenspace yields positive gain. Neither a large condition number nor noncommutation alone suffices. For example F=diag(1/4,1/2), M_T=[[1,1/10],[1/10,1]] do not commute but F M_T+M_T F is positive definite (determinant 1/2-9/1600>0).

## 2. Exact finite-sample residual-moment theorem
Maintain the fixed baseline/map and shared evaluation moments v_d=M_d theta, but do NOT assume exact training moments. Write xi_C=v_C-M_C theta, u_C=H^{-1}xi_C. Then exactly
beta=(I-R)theta+u_C,
Delta_d=||theta||_{M_d}^2-||R theta-u_C||_{M_d}^2
=Delta_d^0+2(R theta)^T M_d u_C-||u_C||_{M_d}^2.
Proof: normal equations and completion of squares. ||x||_M=sqrt(x^T M x), a seminorm if PSD. This decomposition separates deterministic shrinkage and empirical residual-moment deviation relative to a specified common theta. xi may include actual training heterogeneity or misspecification rather than sampling noise; it is not a statistically identified noise variable without the model.

If a defensible bound ||u_C||_{M_d}<=eta_d is given, put t=||theta||_M, s=||R theta||_M. Then
t^2-(s+eta_d)^2 <= Delta_d <= t^2-(max(0,s-eta_d))^2.
Proof: triangle and reverse triangle. Bounds are sharp separately over a full perturbation ball in the M seminorm (if rank>0; for zero M the gain is identically zero). For s>0, choose u collinear with R theta: u=-(eta/s)R theta attains the lower bound, u=min(eta/s,1) R theta attains upper bound. For s=0 choose any direction of M-norm eta for lower bound and zero for upper bound. In the actual training model xi is constrained by data and may not fill the ball; bounds remain valid but no claim of jointly sharp source-target attainability or feasible perturbations. Sufficient robust source benefit: s_S+eta_S<t_S. Sufficient robust target harm: s_T-eta_T>t_T. To certify composition-induced reversal require robust source benefit for C1,C2 and robust target benefit for C1, robust harm for C2. No unconditional high-probability eta follows from k,m because within-unit dependence and unknown common theta are unresolved. If target v_T differs from M_T theta by delta, add exactly 2 beta^T delta to target gain; cannot bound from unlabeled target moments alone.

## 3. Strict finite-sample counterexample to necessity of nonuniform shrinkage
Fix theta=(1,1), lambda=1, b=0, X constant. Each of three candidate training units has exactly the four z rows (1,1),(1,-1),(-1,1),(-1,-1); hence every M_j=I. Outcomes e=z^T theta+epsilon with noise independent of z and uniform on {-16/5,0,16/5}, same conditional law in all domains. Independent draws are one admissible submodel, not an assumption about BOF frames.
Consider realized training noise vectors in units 0 and 1 all zero, and unit 2 (0,16/5,-16/5,0). The joint event has positive probability 3^-12. Take C1={0,1}, C2={0,2}, both k=2,m=4,n=8. Fixed evaluation source M_S=I, target M_T=[[1.01,-.9],[-.9,.82]] SPD; centered covariates with these second moments and the same independent noise law. Then v_C1=theta, v_C2=theta+(.8,-.8), and H=2I, R=.5I for BOTH compositions. beta1=(.5,.5), beta2=(.9,.1). Exact source/target gains:
C1 3/2, 9/400; C2 59/50, -4823/10000.
The noise variance cancels in paired expected risk. No conditional-mean drift, no training second-moment change, no anisotropic shrinkage. Strict composition-induced reversal still occurs because empirical residual-feature moments change. Thus the noiseless mechanism is sufficient for some reversals, not necessary for actual finite-sample reversals. The exact-moment theorem is not contradicted, since xi_C2 is nonzero. The construction is mathematical, not industrial evidence. For fixed finite panels matching moments, the evaluation noise can also be balanced; population evaluation suffices for this example.

## 4. Impossibility theorem: source labels plus unlabeled target do not identify reversal
Assume arbitrary conditional shift allowed, fixed known source data/validation law and target feature law. X constant, b=0, scalar z uniform on {-1,+1}, ridge lambda=1. Three source training units each two rows z=+/-1, y=c_j z with c_0=c_1=1, c_2=5. Choose C1={0,1}, C2={0,2} (k=2,m=2,n=4). H=2 in both; beta1=1/2, beta2=3/2. Source validation law y=z yields both Delta_S=3/4.
World A: target y=z. World B: target y=z/2. Both have identical target covariate distributions, all source labels/validation and algorithms identical; all available unlabeled statistics, feature distances and training composition information coincide. In A target gains (3/4,3/4), no switch. In B target gains (1/4,-3/4), strict composition-induced reversal. All variables bounded. Therefore the event is not identified by source labels plus target feature law under the Stage 1 unrestricted shift class. For a randomized classifier on the common observations, let p be probability of predicting reversal. Errors in A,B are p,1-p, so worst error >=1/2; abstention may avoid wrong classification but cannot guarantee nontrivial complete decisions. This is an exact obstruction, not a finite-sample insufficiency. Need independently justified conditional invariance and signal identification, bounded target moment deviations, or target outcomes. Even under common theta in a rank-deficient training design, identifying theta in directions unseen by source requires separate support/rank restrictions. No general no-label criterion is established.

## 5. Executed verification and reproducibility
Companion verify.py in this note (below). Python NumPy 2.3.5, seed 20261208. Stage 2 rational example rechecked exactly. 7768 spectral checks (extremal target and below/equal/above boundary, random dimensions 2..12, arbitrary target orientation below threshold); zero mismatches, max scaled equality residual 1.9974632332421577e-16. 2000 random finite-sample identities/bounds, zero violations, max identity residual 7.105427357601002e-14. Explicit training-row fit of noise counterexample reproduced gains. No-label example exact rational evaluation. Initial test implementation used inverse congruence in wrong direction and missed factor 1/2, and reused the target matrix variable in the noise example; corrected before final run. This is numerical falsification, not formal proof or industrial verification. Numerical checks do not cover singular boundary cases; those follow from the analytic argument.

~~~python
import numpy as np
from fractions import Fraction as F
rng=np.random.default_rng(20261208)
M=[[F(101,100),F(-9,10)],[F(-9,10),F(82,100)]]
def gain(beta, M):
    return sum(M[i][j]*(2*beta[i]-beta[i]*beta[j]) for i in range(2) for j in range(2))
I=[[F(1),F(0)],[F(0),F(1)]]
for beta in ([F(1,2),F(1,2)],[F(9,10),F(1,10)]):
    print('stage2',beta,gain(beta,I),gain(beta,M))
errs=[]; wrong=0; checks=0
for _ in range(2000):
    q=int(rng.integers(2,13)); a,b=sorted(rng.uniform(.01,.95,2))
    if b-a<.015: continue
    d=np.r_[a,rng.uniform(a,b,q-2),b]; D=np.diag(d); R=np.diag((1-d)/(1+d))
    x=np.zeros(q); x[0]=np.sqrt(b/(a+b)); x[-1]=np.sqrt(a/(a+b)); y=D@x
    G=(np.outer(x,y)+np.outer(y,x))/2; ev,U=np.linalg.eigh(G); P=np.outer(U[:,0],U[:,0])
    K=((np.sqrt(b)+np.sqrt(a))/(np.sqrt(b)-np.sqrt(a)))**2
    theta=np.linalg.solve(np.eye(q)+R,x)
    for fac in [.8,1.,1.2]:
        k=1+fac*(K-1); M=np.eye(q)+(k-1)*P
        B=M-R@M@R; actual=theta@B@theta
        expected=((k+1)*(x@y)-(k-1)*np.linalg.norm(y))/2
        errs.append(abs(actual-expected)/max(1,abs(expected),k))
        if fac!=1: wrong+=int((actual<0)!=(fac>1))
        else: wrong+=int(abs(actual)>1e-8*max(1,k))
        checks+=1
    U,_=np.linalg.qr(rng.normal(size=(q,q))); k=1+.9*(K-1)
    M=(U*rng.uniform(1,k,q))@U.T
    wrong+=int(np.linalg.eigvalsh(M-R@M@R)[0]<-1e-9*max(1,k));checks+=1
print('spectral checks',checks,'mismatch',wrong,'max scaled residual',max(errs))
assert wrong==0
Z=np.array([[1,1],[1,-1],[-1,1],[-1,-1]],dtype=float)
theta=np.ones(2); eps=[np.zeros(4),np.zeros(4),np.array([0,3.2,-3.2,0])]
for ids in [(0,1),(0,2)]:
    zz=np.concatenate([Z for j in ids]); e=np.concatenate([Z@theta+eps[j] for j in ids]); H=zz.T@zz/len(zz)+np.eye(2)
    beta=np.linalg.solve(H,zz.T@e/len(zz)); print('noise',ids,beta,[2*beta@Q@theta-beta@Q@beta for Q in [np.eye(2),np.array([[1.01,-.9],[-.9,.82]])]])
err=0; viol=0
for _ in range(2000):
    q=4; Z=rng.normal(size=(8,q)); M=Z.T@Z/8; H=M+.5*np.eye(q); R=.5*np.linalg.inv(H)
    theta=rng.normal(size=q); xi=rng.normal(size=q); u=np.linalg.solve(H,xi); beta=(np.eye(q)-R)@theta+u
    W=rng.normal(size=(6,q)); Q=W.T@W/6
    norm=lambda x:np.linalg.norm(W@x)/np.sqrt(len(W))
    t,s,h=norm(theta),norm(R@theta),norm(u)
    gain=2*beta@Q@theta-beta@Q@beta
    err=max(err,abs(gain-(t*t-norm(R@theta-u)**2)))
    lo=t*t-(s+h)**2; hi=t*t-max(0,s-h)**2
    viol+=int(gain<lo-1e-10 or gain>hi+1e-10)
print('finite sample checks',2000,'violations',viol,'max identity error',err)
assert viol==0
for t in [F(1),F(1,2)]: print('world',t,[2*t*b-b*b for b in [F(1,2),F(3,2)]])
~~~

## 6. Originality and research decision
Targeted web verification: Gustafson (1968), The angle of an operator and positive operator products, DOI https://doi.org/10.1090/S0002-9904-1968-11974-3; existing Jordan product/antieigenvalue work directly overlaps section 1 (operator angle variational expression and positivity). Strang, Eigenvalues of Jordan products (1962) and Alikakos/Bates (1984), Estimates for the eigenvalues of the Jordan product of Hermitian matrices, https://www.sciencedirect.com/science/article/pii/0024379584901757. Patil, Du, Tibshirani (2024), https://proceedings.mlr.press/v235/patil24a.html, OOD ridge risk and train/test covariance-signal alignment. The spectral criterion is an application/derived corollary of classical matrix positivity, NOT a defensible new general mathematical theorem. Finite-sample square completion, triangle bounds and indistinguishable-world argument are also elementary; the specific paired composition counterexamples make mechanism claims falsifiable but do not establish priority. Search covered indexed abstracts/excerpts, not exhaustive full-text theorem audit.
Remaining blocker is empirical/identification: fixed-size BOF contrasts need execution under locked matched-row protocol; distinguish shrinkage and finite residual-moment error with a defensibly fixed baseline/map and a source-only reference theta or acknowledge nonidentification. No target labels for mechanism fitting used as prospective performance. Independent industrial qualification remains necessary. No other theory branches advanced. The criterion may be useful as a mechanism diagnostic, not an unrestricted warning tool. No SCI Q2 readiness or novelty claim.
