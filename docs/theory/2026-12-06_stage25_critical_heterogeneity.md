# Stage 25 — Critical heterogeneity and a candidate quadratic information-cost frontier

**Date:** 2026-12-06  
**Status:** local asymptotic reduction and numerical evidence only. The global asymptotic theorem, uniform localization, and SCI novelty are not established. No BOF validation.

## 1. Question

Stage 24 identified a sharp non-identification threshold under symmetric target-versus-anchor channel heterogeneity. The next question is how quickly the cost-normalized information rate vanishes as the heterogeneity radius approaches that threshold from below.

Use the Stage 24 synthetic benchmark
\[
(q_0,f_0,s_0,\pi_-^0,\pi_+^0)=(0.30,0.10,0.90,0.05,0.90),
\quad q_{\rm th}=0.35,
\]
with costs
\[
c=(0.30,0.20,0.20,2,2).
\]
The target channel has rates \((f_T,s_T)\), while both anchor cohorts share \((f,s)\), with
\[
|f_T-f|\leq\delta,\qquad |s_T-s|\leq\delta.
\]
At
\[
\delta_{\rm crit}=(q_{\rm th}-q_0)(s_0-f_0)=0.04,
\]
the unsafe boundary point \(q'=q_{\rm th}\), \(f'=f_0\), \(s'=s_0\), \(\pi'_\pm=\pi^0_\pm\), and target-channel shifts \(f_T-f=-0.04\), \(s_T-s=-0.04\) reproduces the safe target proxy rate exactly. All five action laws then coincide. Thus \(\Gamma_c(\delta)=0\) for \(\delta\geq0.04\).

Set
\[
\varepsilon=\delta_{\rm crit}-\delta\downarrow0.
\]

## 2. Local parameterization

Consider unsafe alternatives near the indistinguishable boundary point:
\[
\begin{aligned}
q'&=q_{\rm th}+\varepsilon t, &
f'&=f_0+\varepsilon x_f, &
s'&=s_0+\varepsilon x_s,\\
\pi'_j&=\pi_j^0+\varepsilon r_j, &
u_f&=-\delta_{\rm crit}+\varepsilon a_f, &
u_s&=-\delta_{\rm crit}+\varepsilon a_s,
\end{aligned}
\]
where \(u_f=f_T-f'\), \(u_s=s_T-s'\), and feasibility gives
\[
t\geq0,\qquad a_f\geq1,\qquad a_s\geq1.
\]
The upper heterogeneity bounds and ordinary probability bounds are locally inactive at this boundary point.

Write \(\kappa_0=s_0-f_0=0.8\), and define the first-order perturbations of the five observed Bernoulli proxy rates:
\[
d_T=(1-q_{\rm th})(x_f+a_f)+q_{\rm th}(x_s+a_s)+\kappa_0t,
\]
\[
d_j=(1-\pi_j^0)x_f+\pi_j^0x_s+\kappa_0r_j,
\qquad j\in\{-,+\}.
\]
The true proxy rates are \(p_T^0=0.34\), \(p_-^0=0.14\), and \(p_+^0=0.82\).

## 3. Candidate local quadratic game

For Bernoulli KL,
\[
\operatorname{kl}(p\Vert p+\varepsilon d)
=\frac{\varepsilon^2d^2}{2p(1-p)}+o(\varepsilon^2).
\]
For a paired anchor observation \((V,G)\), the KL chain rule gives
\[
D_{\rm KL}(P_{\pi,f,s}^{VG}\Vert P_{\pi',f',s'}^{VG})
=\operatorname{kl}(\pi\Vert\pi')
+\pi\operatorname{kl}(s\Vert s')
+(1-\pi)\operatorname{kl}(f\Vert f').
\]
Its local Fisher quadratic form is therefore
\[
Q_{j,V}=\frac{r_j^2}{\pi_j^0(1-\pi_j^0)}
+\frac{\pi_j^0x_s^2}{s_0(1-s_0)}
+\frac{(1-\pi_j^0)x_f^2}{f_0(1-f_0)}.
\]

Let
\[
Q_T=\frac{d_T^2}{p_T^0(1-p_T^0)},\qquad
Q_j=\frac{d_j^2}{p_j^0(1-p_j^0)}.
\]
The candidate second-order coefficient is the value of
\[
K_{\rm loc}=\sup_{w\in\Delta_5}\ 
\inf_{\substack{x_f,x_s,r_-,r_+\in\mathbb R,\ a_f,a_s\geq1,\ t\geq0}}
\frac12\left[
\frac{w_T}{c_T}Q_T+
\frac{w_-}{c_-}Q_-+
\frac{w_+}{c_+}Q_++
\frac{w_{-V}}{c_{-V}}Q_{-,V}+
\frac{w_{+V}}{c_{+V}}Q_{+,V}
\right].
\]
This is a finite-dimensional convex quadratic inner problem for fixed \(w\), followed by a concave maximization over expenditure shares. It is a local tangent problem, not yet a proof that all global least-favourable alternatives localize to this scaling.

## 4. Numerical candidate

The nested SLSQP calculation gives
\[
K_{\rm loc}\approx1.43144814.
\]
The candidate expenditure shares are
\[
w^*\approx(0.43901048,\ 0.10311074,\ 0.04527542,\
0.24784148,\ 0.16476187).
\]
The local nuisance/heterogeneity coordinates are
\[
(x_f,x_s,r_-,r_+,a_f,a_s,t)
\approx(-0.5346005,-0.6099979,0.3447610,0.3896843,1,1,0).
\]
Both heterogeneity lower constraints bind, and the unsafe prevalence remains at its threshold to first order. The five local cost-normalized action divergences are equal, approximately
\[
D_a^{(2)}/c_a\approx1.431448
\]
for all five actions, consistent with an interior equalizer saddle.

The resulting **candidate** asymptotic statements are
\[
\Gamma_c(0.04-\varepsilon)\sim1.43144814\,\varepsilon^2,
\qquad
\Gamma_c^{-1}\sim0.698594\,\varepsilon^{-2}.
\]
The reciprocal coefficient is approximately \(1/K_{\rm loc}\).

## 5. Nonlinear KL check

Holding the candidate local expenditure design fixed, the original nonlinear inner KL problem was solved at several radii. The normalized objective approaches the local coefficient:

| \(\varepsilon\) | Nonlinear fixed-design inner value divided by \(\varepsilon^2\) |
|---:|---:|
| 0.0100 | 1.42577102 |
| 0.0050 | 1.42852399 |
| 0.0020 | 1.43025850 |
| 0.0010 | 1.43085004 |
| 0.0005 | 1.43114827 |

This is a consistency check for one fixed design, not a global computation of \(\Gamma_c\), a uniform convergence proof, or a confidence guarantee. The script uses floating-point SLSQP and must not be described as a validated interval certificate.

## 6. What is established and what remains open

**Established algebraically:** the critical indistinguishable construction at \(\delta=0.04\); the first-order observable perturbations under the stated local parameterization; the Fisher quadratic forms; and the reduction of the candidate second-order coefficient to the displayed constrained quadratic game.

**Numerically supported:** the candidate local saddle, active constraints, action equalization, and convergence of the nonlinear fixed-design inner objective toward the local coefficient.

**Not established:** (i) that every global least-favourable sequence is \(O(\varepsilon)\) from the critical equivalence set; (ii) that no alternative scaling or boundary stratum yields a smaller rate; (iii) convergence of the outer maximizing designs; (iv) a rigorous value of \(K_{\rm loc}\); (v) a matching sequential procedure; (vi) novelty relative to the complete literature; and (vii) applicability to BOF data.

## 7. Required next falsification gates

1. Derive a uniform lower bound on the observable KL distance in terms of distance to the critical observational-equivalence set.
2. Enumerate all critical equality constructions, including probability and purity-boundary strata; rule out other critical alternatives.
3. Prove epi-convergence / second-order variational convergence of the global max-min game to the local quadratic game.
4. Independently solve the convex quadratic inner problems and certify the outer saddle (interval KKT or primal-dual bounds).
5. Compare the predicted \(\varepsilon^{-2}\) cost blow-up against direct nonlinear optimizations over a wider grid and adversarial multistart.
6. Only after these gates, derive a finite-sample sequential policy and test its error control and expected cost.

**Decision:** continue Stage 25 as a promising local asymptotic candidate. Do not yet promote the candidate to a theorem, claim a universal quadratic law, or infer SCI Q2 readiness.
