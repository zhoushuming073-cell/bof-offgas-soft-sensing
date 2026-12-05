# Stage 24 — Global saddle certificate for the five-action characteristic-cost game

**Date:** 2026-12-06  
**Status:** globally certified for one synthetic interior benchmark under the common-channel model. Cost and purity sensitivities are numerical unless explicitly marked otherwise. No BOF validation and no universal Q2 novelty claim.

## Executive result

Stage 22 correctly identified a nonconvex five-action alternative family and therefore could not invoke a minimax interchange. This stage resolves the benchmark global-optimality problem without assuming convexity.

For Bernoulli KL, let
\[
h_p(x)=\operatorname{kl}(p\Vert x),\qquad
h_p''(x)=\frac{p}{x^2}+\frac{1-p}{(1-x)^2}.
\]
Its global minimum over \(x\in(0,1)\) is
\[
m(p)=\left(p^{1/3}+(1-p)^{1/3}\right)^3.
\]
This yields a global quadratic support inequality. Expanding the bilinear proxy rates around the candidate leaves one potentially negative cross term, which is controlled by a positive-definite quadratic form supplied by the paired-channel and anchor-prevalence KL remainders.

For
\[
\theta^0=(q^0,f^0,s^0,\pi_-^0,\pi_+^0)
=(0.30,0.10,0.90,0.05,0.90),
\]
\[
q_{\rm th}=0.35,\quad
\pi_-\in[0,0.10],\quad
\pi_+\in[0.85,1],\quad
c=(0.30,0.20,0.20,2,2),
\]
an outward-rounded Decimal interval Krawczyk calculation encloses a unique root of the nine saddle equations. The global sufficient-condition margin is strictly positive throughout that root box. Consequently,
\[
\boxed{\Gamma_c(\theta^0)=
0.002272936131164914712133345807\ldots}
\]
and
\[
\boxed{\Gamma_c(\theta^0)^{-1}
=439.9595687220144745782555432\ldots}
\]
per unit \(\log(1/\alpha)\), for the stated model and benchmark.

This is an exact global saddle result for this benchmark, not a universal formula for arbitrary parameters or an empirical BOF result.

---

## 1. Model and cost-normalized game

The five actions are
\[
\mathcal A=\{T_G,-_G,+_G,-_{VG},+_{VG}\}.
\]
The first three observe Bernoulli proxy outcomes with rates
\[
p_T=f+(s-f)q,\quad
p_-=f+(s-f)\pi_-,\quad
p_+=f+(s-f)\pi_+.
\]
The last two observe paired status/proxy outcomes \((V,G)\) in the two calibration cohorts. For a cohort with prevalence \(\pi\),
\[
P(V=1,G=1)=\pi s,\quad P(V=1,G=0)=\pi(1-s),
\]
\[
P(V=0,G=1)=(1-\pi)f,\quad
P(V=0,G=0)=(1-\pi)(1-f).
\]
The target population is not directly adjudicated. The common-channel restriction is \(0\leq f'\leq s'\leq1\).

For a paired action, the KL chain rule gives
\[
D_{\rm KL}(P_{\pi,f,s}^{VG}\Vert P_{\pi',f',s'}^{VG})
=
\operatorname{kl}(\pi\Vert\pi')
+\pi\operatorname{kl}(s\Vert s')
+(1-\pi)\operatorname{kl}(f\Vert f').
\tag{24.1}
\]

Let \(w\in\Delta_5\) be expenditure shares, not sample-count shares. Define
\[
J(w,\theta')=
\sum_{a=1}^5\frac{w_a}{c_a}
D_{\rm KL}(P_{\theta^0}^a\Vert P_{\theta'}^a),
\]
and
\[
\Gamma_c(\theta^0)=
\sup_{w\in\Delta_5}\inf_{\theta'\in\Theta_U}J(w,\theta'),
\quad
\Theta_U=\{\theta':q'\geq q_{\rm th}\}.
\tag{24.2}
\]
The alternative parameter space also imposes the stated purity bounds and \(0\leq f'\leq s'\leq1\).

Write \(\lambda_a=w_a/c_a\). For compactness, use
\[
h_p(x)=\operatorname{kl}(p\Vert x).
\]

## 2. A global curvature inequality for Bernoulli KL

**Lemma 24.1.** For every \(p\in(0,1)\) and \(x,x^*\in(0,1)\),
\[
h_p(x)\geq h_p(x^*)+h_p'(x^*)(x-x^*)
+\frac{m(p)}2(x-x^*)^2,
\tag{24.3}
\]
where
\[
m(p)=\left(p^{1/3}+(1-p)^{1/3}\right)^3.
\]

**Proof.** Direct differentiation gives
\[
h_p''(x)=p x^{-2}+(1-p)(1-x)^{-2}.
\]
The unique stationary point of this expression satisfies
\[
\frac{p}{x^3}=\frac{1-p}{(1-x)^3},
\]
hence
\[
x_{\min}=
\frac{p^{1/3}}{p^{1/3}+(1-p)^{1/3}}.
\]
Substitution gives \(\inf_{x\in(0,1)}h_p''(x)=m(p)\). Taylor's theorem with integral remainder proves (24.3). \(\square\)

This inequality is global on the entire Bernoulli probability interval; it is not a local Fisher approximation.

## 3. Fixed-design global-minimum theorem

Let
\[
\theta^*=(q_{\rm th},f^*,s^*,\pi_-^*,\pi_+^*),
\qquad \kappa^*=s^*-f^*>0,
\]
and suppose \(\theta^*\) is interior in the nuisance/purity constraints. Assume the four nuisance first-order conditions hold:
\[
\nabla_{(f,s,\pi_-,\pi_+)}J(w^*,\theta^*)=0.
\tag{24.4}
\]

Define
\[
\alpha_T=\lambda_T h_{p_T^0}'(p_T^*),\quad
\alpha_-=\lambda_- h_{p_-^0}'(p_-^*),\quad
\alpha_+=\lambda_+ h_{p_+^0}'(p_+^*).
\tag{24.5}
\]
Define
\[
B_-=\lambda_{-V}m(\pi_-^0),\qquad
B_+=\lambda_{+V}m(\pi_+^0),
\tag{24.6}
\]
\[
A_s=(\lambda_{-V}\pi_-^0+\lambda_{+V}\pi_+^0)m(s^0),
\tag{24.7}
\]
\[
A_f=(\lambda_{-V}(1-\pi_-^0)+
\lambda_{+V}(1-\pi_+^0))m(f^0),
\tag{24.8}
\]
and
\[
H=\frac{A_sA_f}{A_s+A_f}.
\tag{24.9}
\]

**Theorem 24.2 (global inner minimizer).** If
\[
\alpha_T\geq0,\qquad
H\geq\frac{\alpha_-^2}{B_-}+\frac{\alpha_+^2}{B_+},
\tag{24.10}
\]
then
\[
J(w^*,\theta')\geq J(w^*,\theta^*)
\]
for every alternative satisfying \(q'\geq q_{\rm th}\) and \(s'\geq f'\).

**Proof.** Put
\[
\Delta f=f'-f^*,\quad \Delta s=s'-s^*,\quad
\Delta\kappa=\Delta s-\Delta f,
\]
\[
\Delta q=q'-q_{\rm th}\geq0,\qquad
\Delta\pi_\pm=\pi_\pm'-\pi_\pm^*.
\]
For \(u_T=q\), \(u_-=\pi_-\), \(u_+=\pi_+\), every proxy rate has the exact expansion
\[
p_j'-p_j^*=
(1-u_j^*)\Delta f+u_j^*\Delta s
+\kappa^*\Delta u_j+\Delta\kappa\,\Delta u_j.
\tag{24.11}
\]
Apply Lemma 24.1 to all five KL components. The proxy quadratic remainders are nonnegative and may be discarded. The linear terms in \(\Delta f,\Delta s,\Delta\pi_-,\Delta\pi_+\) cancel by (24.4). The target \(q\)-direction is at its lower boundary and leaves
\[
\alpha_T\kappa^*\Delta q+
\Delta\kappa(\alpha_T\Delta q+
\alpha_-\Delta\pi_-+\alpha_+\Delta\pi_+).
\]
Since \(\kappa'=\kappa^*+\Delta\kappa\), this equals
\[
\alpha_T\kappa'\Delta q+
\Delta\kappa(\alpha_-\Delta\pi_-+\alpha_+\Delta\pi_+).
\tag{24.12}
\]
The first term is nonnegative because \(\alpha_T\geq0\), \(\kappa'\geq0\), and \(\Delta q\geq0\).

The paired-action quadratic remainders are bounded below by
\[
\frac12 A_s(\Delta s)^2+\frac12 A_f(\Delta f)^2
+\frac12 B_-(\Delta\pi_-)^2
+\frac12 B_+(\Delta\pi_+)^2.
\tag{24.13}
\]
For fixed \(\Delta\kappa=\Delta s-\Delta f\), minimizing the first two terms over \(\Delta f\) gives
\[
A_s(\Delta s)^2+A_f(\Delta f)^2
\geq H(\Delta\kappa)^2.
\tag{24.14}
\]
Combining (24.12)–(24.14), the potentially negative part is bounded below by
\[
\begin{aligned}
&\frac12H(\Delta\kappa)^2
+\frac12B_-(\Delta\pi_-)^2
+\frac12B_+(\Delta\pi_+)^2\\
&\quad+\Delta\kappa(\alpha_-\Delta\pi_-+
\alpha_+\Delta\pi_+)\\
={}&\frac12B_-\left(\Delta\pi_-+
\frac{\alpha_-}{B_-}\Delta\kappa\right)^2\\
&+\frac12B_+\left(\Delta\pi_++
\frac{\alpha_+}{B_+}\Delta\kappa\right)^2\\
&+\frac12\left(H-\frac{\alpha_-^2}{B_-}
-\frac{\alpha_+^2}{B_+}\right)(\Delta\kappa)^2
\geq0.
\end{aligned}
\]
The last inequality is (24.10). Thus \(J(w^*,\theta')\geq J(w^*,\theta^*)\) globally. \(\square\)

The proof does not use convexity of the joint action-law family and does not exchange max and min.

## 4. Global saddle corollary

Suppose, in addition to Theorem 24.2, that \(w^*\in\Delta_5\) has strictly positive coordinates and
\[
\frac{D_{\rm KL}(P_{\theta^0}^a\Vert P_{\theta^*}^a)}{c_a}
=\gamma^*,\qquad a=1,\ldots,5.
\tag{24.15}
\]
Then
\[
\inf_{\theta'\in\Theta_U}J(w^*,\theta')
=J(w^*,\theta^*)=\gamma^*.
\]
For any \(w\in\Delta_5\),
\[
\inf_{\theta'\in\Theta_U}J(w,\theta')
\leq J(w,\theta^*)
=\sum_aw_a\gamma^*=\gamma^*.
\]
Therefore
\[
\boxed{\Gamma_c(\theta^0)=\gamma^*.}
\tag{24.16}
\]
This proves global max–min optimality directly, despite nonconvexity.

## 5. Interval verification of the saddle equations

The unknown vector is
\[
z=(f,s,\pi_-,\pi_+,w_T,w_-,w_+,w_{-V},\gamma),
\]
with \(w_{+V}=1-w_T-w_--w_+-w_{-V}\). The nine equations are five equalizer equations \(D_a(\theta^*)/c_a-\gamma=0\) and four nuisance stationarity equations (24.4).

The numerical root is used only to construct a centre and a preconditioner. The certificate uses:
1. a rational-decimal preconditioner \(C\), whose determinant is checked exactly as a nonzero rational;
2. outward-rounded Decimal intervals for arithmetic;
3. correctly rounded Decimal logarithm/exponential endpoints expanded by one representable Decimal in each direction;
4. forward-mode interval automatic differentiation to enclose the Jacobian \(J(X)\);
5. the Krawczyk operator
\[
K(X)=z_c-CF(z_c)+(I-CJ(X))(X-z_c).
\]

The root box has radius \(10^{-30}\) in each coordinate. The computed checks are
\[
K(X)\subset\operatorname{int}(X),\qquad
\|I-CJ(X)\|_\infty\leq1.86\times10^{-26}.
\]
The exact rational determinant of \(C\) is nonzero. Hence the Krawczyk inclusion/contraction test certifies a unique root in \(X\).

| Quantity | Certified centre |
|---|---:|
| \(f^*\) | 0.0789646312384155317449 |
| \(s^*\) | 0.8751611322585647419629 |
| \(\pi_-^*\) | 0.0637935588484571824256 |
| \(\pi_+^*\) | 0.9159285049006238370109 |
| \(w_T^*\) | 0.4445227453587881220259 |
| \(w_-^*\) | 0.0817073400363840183339 |
| \(w_+^*\) | 0.0556147213675111843259 |
| \(w_{-V}^*\) | 0.2555150921214179436084 |
| \(w_{+V}^*\) | 0.1626401011158987317058 |
| \(\gamma^*\) | 0.00227293613116491471213 |

The interval coefficient checks give
\[
\alpha_T\in[0.1137333753341154,\ 0.1137333753341155],
\]
and
\[
H-\frac{\alpha_-^2}{B_-}-\frac{\alpha_+^2}{B_+}
\in[0.1377911877137709,\ 0.1377911877137710].
\]
The latter is strictly positive. All five expenditure shares and all candidate probabilities are strictly inside their constraints. The five cost-normalized action divergences equal \(\gamma^*\) by the certified equalizer equations.

The interval enclosure is
\[
\gamma^*\in[
0.0022729361311649147121333458060,\
0.0022729361311649147121333458081],
\]
and
\[
(\gamma^*)^{-1}\in[
439.959568722014474578255543015,\
439.959568722014474578255543403].
\]

Reproduction files:
- scripts/stage24_interval_saddle_certificate.py
- results/stage24_global_saddle_certificate/summary.json

## 6. Sensitivity analysis

### 6.1 Purity boundaries

The global inequality in Theorem 24.2 does not use the narrow purity bounds except to ensure that the candidate belongs to the alternative set. Therefore the exact benchmark rate is unchanged whenever the allowed purity intervals continue to contain
\[
(\pi_-^*,\pi_+^*)=(0.06379356,0.91592850).
\]
Widening the original bounds does not change \(\gamma^*\). Tightening an upper bound below either candidate prevalence excludes the certified minimizer.

The following are fixed-\(w^*\) inner-profile brackets, not reoptimized outer-game values. The lower endpoint is the certified baseline \(\gamma^*\); the upper endpoint is a feasible SLSQP witness in the restricted set.

| Restricted bound | Fixed-design inner-rate bracket |
|---|---:|
| \(\pi_-'\leq0.05\) | [0.00227294, 0.00258280] |
| \(\pi_-'\leq0.055\) | [0.00227294, 0.00239507] |
| \(\pi_-'\leq0.060\) | [0.00227294, 0.00229506] |
| \(\pi_-'\leq0.063\) | [0.00227294, 0.00227389] |
| \(\pi_-'\leq0.0638\) | exactly 0.00227294 |
| \(\pi_+'\leq0.90\) | [0.00227294, 0.00247701] |
| \(\pi_+'\leq0.905\) | [0.00227294, 0.00237089] |
| \(\pi_+'\leq0.91\) | [0.00227294, 0.00230237] |
| \(\pi_+'\leq0.915\) | [0.00227294, 0.00227367] |
| \(\pi_+'\leq0.91593\) | exactly 0.00227294 |

The positive-anchor lower bound can vary over \([0.70,0.90]\) without excluding the candidate; the true positive-anchor prevalence remains feasible throughout.

### 6.2 Paired-adjudication cost scale

The next table scales both paired-action costs by the same factor while holding proxy-action costs fixed. These are numerical saddle roots; the analytic sufficient-condition margin is positive in every row, but the non-baseline rows have not each received an independent interval Krawczyk certificate.

| Paired-cost multiplier | \(\gamma\) | Cost coefficient \(1/\gamma\) | Paired expenditure share |
|---:|---:|---:|---:|
| 0.5 | 0.00296944 | 336.76 | 35.63% |
| 1 | 0.00227294 | 439.96 | 41.82% |
| 2 | 0.00165791 | 603.17 | 49.37% |
| 4 | 0.00114510 | 873.29 | 57.43% |
| 8 | 0.00074811 | 1336.70 | 65.32% |

As paired adjudication becomes expensive, the optimal design shifts a larger expenditure share toward paired observations. This does not mean the number of paired observations rises; expenditure shares and sample-count shares are different objects.

Asymmetric paired costs were also checked numerically:
- \(c_{-V}/c_{+V}=0.25\): \(\gamma=0.00233898\), cost coefficient 427.54;
- ratio \(1\): \(\gamma=0.00227294\), cost coefficient 439.96;
- ratio \(4\): \(\gamma=0.00205572\), cost coefficient 486.45.

### 6.3 Target-channel heterogeneity: exact breakdown threshold

The common-channel assumption is structurally important. Consider an extension in which the calibration cohorts retain channel \((f,s)\), but the target cohort may have
\[
|f_T-f|\leq\delta_f,\qquad |s_T-s|\leq\delta_s.
\]
At the safe truth,
\[
p_T^0=0.10+(0.90-0.10)(0.30)=0.34.
\]
Take the unsafe prevalence \(q'=0.35\), and leave both anchor cohorts unchanged. If
\[
f_T'=0.06,\qquad s_T'=0.86,
\]
then
\[
p_T'=0.06+(0.86-0.06)(0.35)=0.34=p_T^0.
\]
All three proxy-action laws and both paired-anchor laws are therefore identical under the safe and unsafe parameters. Every action KL is zero.

The required symmetric deviation is
\[
\boxed{\delta_{\rm crit}
=(q_{\rm th}-q^0)(s^0-f^0)
=0.05\times0.80=0.04.}
\]
Thus, if \(\delta_f=\delta_s=\delta\geq0.04\), the five-action characteristic rate collapses to zero. No allocation or sequential policy can certify the target prevalence uniformly under that enlarged model.

For asymmetric heterogeneity bounds, an exact same-law unsafe alternative exists whenever there is some \(q'\in[q_{\rm th},1]\) such that
\[
(1-q')\delta_f+q'\delta_s
\geq(q'-q^0)(s^0-f^0).
\tag{24.17}
\]
The difference between the two sides is affine in \(q'\), so existence can be checked at \(q'=q_{\rm th}\) and \(q'=1\).

For symmetric \(\delta<0.04\), this exact same-law construction is impossible. Under the compact parameter space and positive weights on all five actions, absence of an equal-law unsafe alternative implies positive fixed-design separation. Its numerical decay as \(\delta\uparrow0.04\) remains to be computed.

Reproduction files:
- scripts/stage24_sensitivity.py
- results/stage24_sensitivity/summary.json

## 7. Interpretation and next gates

Established:
1. A model-specific global sufficient condition for the fixed-design inner minimum.
2. An interval-certified unique root of the five-action equalizer and nuisance-stationarity equations.
3. A strictly positive interval enclosure of the global PSD margin.
4. An exact max–min saddle proof for the stated synthetic benchmark.
5. A sharp non-identifiability witness at 4-percentage-point symmetric target-channel heterogeneity.

Not established:
- a universal closed-form solution for arbitrary true parameters, costs or purity rectangles;
- interval-certified saddle roots for every cost-sensitivity scenario;
- a full reoptimized outer-game sensitivity map for active purity boundaries;
- a numerical rate curve for bounded heterogeneity below the 4-point threshold;
- a physically validated BOF definition of direct adjudication, sampling unit or cost;
- prospective independent-heat validation, industrial robustness or superiority over established soft-sensing methods.

**Research decision:** the benchmark's global information game is now solved rigorously under its assumptions. The next gate is to quantify the loss of information under small target-channel heterogeneity, certify the cost-sensitivity cases, and establish whether the common-channel model is physically defensible for BOF off-gas data. No SCI Q2 readiness claim is made.
