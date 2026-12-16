# Three distinct zero-tolerance envelopes

**Scope.** New derivation for the methods paper; not a claim already present in the reviewed snapshot. Use the original finite fixed panel, unrestricted real reference vectors, fixed paired predictions with all \(Q_i>0\), uniform size-\(k\) draw, \(1\le h\le n-k\), deterministic precommitted rank table \(r\) with \(r(k)=0\), and capped minimax regret as in §§2–3. No monotonicity of the rank table is needed. A breach is strict. Let \(N=\binom nk\), \(\mathcal Y_d=\{Y:\#\{i:A_i\le0\}=d\}\), and \(R(c,Y)=\Pr_C\{V_c(C;Y)\ge h\}\).

## Proposition: Pointwise versus reoptimized right limits

Define **counts**, not probabilities, by
\[
 Z_d=N\sup_{\mathcal Y_d}R(0,Y),\qquad
 L_d=N\sup_{\mathcal Y_d}\lim_{c\downarrow0}R(c,Y),\qquad
 U_d=N\lim_{c\downarrow0}\sup_{\mathcal Y_d}R(c,Y).
\]
For \(0\le a<k\) write \(b=r(a)\). Set \(K_{a,d}=0\) if \(b=0\); otherwise let \(M=h+b-1\) and put
\[
 K_{a,d} =
 \begin{cases}
 \displaystyle \binom{n-d}{k-a}
      \sum_{u=0}^{b-1}\binom M u\binom{d-M}{a-u},&d\ge M,\\[4pt]
 \displaystyle \binom da
      \sum_{v=0}^{b-a-1}\binom{M-d}v\binom{n-M}{k-a-v},&d<M.
 \end{cases}
\]
Use zero for impossible binomials and empty sums. Then
\[
 Z_d=\sum_{a<k:\,a<r(a)}K_{a,d},\qquad
 L_d=\sum_{a<k}K_{a,d},\qquad
 Z_d\le L_d\le U_d .
\]
Here \(U_d\) is the Theorem 2 positive-tolerance maximum over sign words at total \(d\). In particular
\[
 L_d>Z_d
 \quad\Longleftrightarrow\quad
 \exists a<k:\quad 1\le r(a)\le a,\qquad h+a\le d\le n-k+a .
\]
With unknown total take the maximum over \(d\) separately for each envelope. The strictness criterion is for **fixed** \(d\); a strict gap for one \(d\) does not imply a gap between global maxima.

### Proof

1. **The pointwise limit exists, including degenerate labels.** Write \(z=\sqrt c\). If \(A_i\ne0\), the uncapped root \((A_i+\sqrt{A_i^2+z^2B_iQ_i})/Q_i\) is analytic near zero. If \(A_i=0\), on \(z\ge0\) it is exactly \(z\sqrt{B_i/Q_i}\), identically zero for \(B_i=0\). Each difference among these finitely many analytic germs, 1 and the finitely many fixed unconstrained minimizers \(m_C\), is eventually of constant strict sign or identically zero. Clipping, ordering with fixed tie rules and all strict breach tests therefore stabilize on a sufficiently small positive interval. Every adverse cap tends to zero and every favorable cap has a positive limit. Thus for each fixed panel, all adverse units come first throughout some punctured right neighborhood. Its width need not be uniform over possible labels.

2. **The upper count.** Under adverse-first order and \(a<k\), the criterion \(t<r(a)\) guarantees a favorable sample strictly after the omitted pivot: if the pivot is adverse then every sampled favorable follows it; if the pivot is favorable, there is at least one remaining selection and all such selections are favorable. The criterion is equivalent to fewer than \(b\) hits among the first \(M=h+b-1\) positions. If \(d\ge M\), that prefix is adverse; if \(d<M\), it contains every adverse unit. Counting the two cases gives exactly \(K_{a,d}\). At \(c=0\) the tied adverse caps impose the additional condition \(a<b\). These are upper counts whether or not the given panel has ties.

3. **One fixed witness.** For arbitrary fixed prediction differences \(u_i\), set each residual vector equal to \(\theta_i u_i\). On the adverse block take \(\theta_i=-i/(d+1)\), \(1\le i\le d\), omitting this block for \(d=0\). On the favorable block use the positive part of the zero-tolerance construction of Theorem 1, taking \(\gamma=2,\beta=1\). The same strict derivative proof holds because every adverse \(|\theta_i|<1\). At zero the favorable caps are distinct and the adverse caps coincide. Every crossing of a favorable pivot licensed by the criterion is strict at zero: such a pivot forces \(t\ge a\), hence \(r(a)>a\). These crossings persist for sufficiently small positive \(c\). For an adverse pivot, any mixed or favorable sample has \(m_C>0\) since all active regrets at zero have negative derivative. For \(c>0\) adverse caps are \(|\theta_i|(\sqrt{1+c}-1)\) near zero, strictly ordered, and tend to zero. They all lie below every one of the finitely many positive \(m_C\) once \(c\) is small enough. The cap rank therefore crosses exactly the licensed adverse pivots. When \(d=n\), no action is permitted and all counts vanish. These same references work at zero and throughout one punctured right neighborhood. This is an existence argument, not a requirement that every panel have strictly negative adverse scores. Fixing additional structural zeros or a quantized label grid can invalidate attainment.

4. **Strictness.** A contributing count omitted by \(Z_d\) must satisfy \(1\le b\le a\). If \(d-a<h\), the \(h\)-th omission is favorable, so all \(a\) adverse selections precede it; that makes \(t<b\) impossible. Also \(n-d\ge k-a\) is necessary. Conversely if \(d\ge h+a\) and \(n-d\ge k-a\), one can omit the first \(h\) adverse units and sample \(a\) other adverse and \(k-a\) favorable units. Then \(t=0<b\). This proves the equivalence. The final inequality follows from the distinction between choosing one fixed panel and choosing a different panel for each positive tolerance. Theorem 1 shows the latter envelope is constant for \(c>0\). ∎

### A noncommuting example

For \(n=24,k=4,h=8,r=1112\), the counts with unknown \(d\), on denominator 10,626, are
\[
 \max_d Z_d=1820\;(17.1278\%),\qquad
 \max_d L_d=3338\;(31.4135\%),\qquad
 \max_d U_d=3422\;(32.2040\%).
\]
The first value occurs at \(d=0,\ldots,8\). For the second, \(d\le8\) gives 1820; for \(d\ge9\) put \(j=d-9\). The count is
\[
 1820+8\binom j2(15-j)-\binom{j+1}4,\qquad 0\le j\le15,
\]
maximized at \(j=9\), i.e. \(d=18\). In contrast, a freely reoptimized positive-tolerance ordering can use a favorable ninth position before nine additional adverse positions. The subtraction becomes \(\binom j4\), giving 3422 at \(j=9\). The final difference is \(\binom 93=84\) draws. The second and third numbers differ **because the adversary in the third case can change labels with the tolerance**, not because the fitted unconstrained minimizer varies with \(c\). This table is a diagnostic, not the design selected at the 20% budget.

### A quantitative boundary for physical restrictions

Suppose a nonempty restricted label class has \(B_i/Q_i\le M_0<\infty\) for every unit and \(A_i/Q_i\ge\eta>0\) whenever \(A_i>0\), uniformly over the class. Then adverse caps are at most \(\sqrt{cM_0}\): for \(A_i\le0\), use \(\sqrt{A_i^2+cB_iQ_i}\le |A_i|+\sqrt{cB_iQ_i}\). Favorable caps are at least \(\min(1,2\eta)\). Consequently \(cM_0<\min(1,2\eta)^2\) forces adverse-first order **uniformly** and the restricted supremum is at most \(L_d/N\) for each fixed total. No restricted-class attainment is claimed. For a finite label grid, the maximum and right limit commute by finiteness; the common value can be smaller than \(L_d/N\). Mere boundedness of labels does not give a uniform positive slope margin. This distinction matters more for finite-resolution sensors than an unrestricted extremal construction.

### Independent checks and priority boundary

- The accompanying zero_limits.py uses rational caps and the right derivative of the maximum of actual regret functions at each omitted cap, not the path DP. In its constructive checks, \(u=(1,1)\), residuals have mean \(\theta\) and orthogonal component \((\sigma,-\sigma)\); \(c=(2e/(1-e^2))^2\) makes both square roots rational for the tested labels. On \(2\le n\le7,1\le k\le\min(4,n-1)\) it checked 2,586 composition/rank/threshold cells at zero and one sufficiently small positive value for both strictly signed witnesses and extra tied examples with \(A=0\), including \(B=0\). It checked the gap criterion on 33,146 map/total/threshold cases. These finite calculations are sanity checks, not the limit proof. See zero_results.json.
- Literature screen as of 2026-12-16: [Marques, Definition 2 and Theorem 1](https://arxiv.org/pdf/2303.02770) uses almost-surely untied regular scores or auxiliary tie handling; [Calafiore, §2 and Assumptions 3.2–3.3](https://arxiv.org/pdf/2609.01355) resolves/excludes ties and imposes projective acceptance. Randomly breaking ranks does not release the actual zero cap of a strict loss test. [Firpo & Ridder (2019), publisher abstract and section on Makarov bounds](https://doi.org/10.1016/j.jeconom.2019.04.012) already distinguish pointwise and simultaneous sharpness in a different class of unknown couplings. Neither the general distinction between pointwise and uniform sharpness nor noncommutation of a supremum with a limit is a novel principle. The candidate contribution is this particular analytic stabilization, exact pair of counts and iff criterion for the stated fitted rule. No matching theorem identified in the screened sources; no claim of exhaustive priority.

