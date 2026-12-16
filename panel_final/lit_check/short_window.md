# Short-window exact maximization for a single positive-tolerance tail

New mathematical extension to the reviewed finite-panel methods draft. This is an algorithmic reduction of its sign-order theorem, not new measurement evidence. All counts below are for uniform size-\(k\) sampling without replacement and one fixed \(h\), not the mean over all tails. Use the same rank table and real label class as Theorem 1; \(c>0\).

## 1. Window theorem

Write \(m=\max_{a<k}r(a)\). If \(m=0\) the answer is zero. Otherwise, every successful sample's \(h\)-th omitted pivot is one of positions \(h,\ldots,h+m-1\), since its number of preceding selections is \(t<r(a)\le m\). Given the \(m\)-letter window \(w\), let \(x\) be the adverse count before it, \(j\) the adverse count after it, and \(S=n-h-m+1\) the suffix size. Only these **two counts** outside the window affect the numerator. Indeed, at pivot \(h+t\) the numbers of adverse positions strictly to its left and right are respectively
\[
 A=x+\#D(w_{1:t}),\qquad B=j+\#D(w_{t+2:m}).
\]
The contribution is
\[
 \sum_{p=0}^t\sum_{q=0}^{k-t-1}\mathbf1\{t<r(p+q)\}
 \binom Ap\binom{h+t-1-A}{t-p}
 \binom Bq\binom{n-h-t-B}{k-t-q}.
\]
Call the sum over \(0\le t<m\) \(F_w(x,j)\). Each binomial in this display, on feasible integer counts, is a falling factorial divided by a factorial; hence \(F_w\) is an integer-valued polynomial of total degree at most \(k\).

**Known \(d\), arbitrary table.** Put \(R=d-\#D(w)\). Substituting \(j=R-x\) leaves one polynomial on
\[
 \max(0,R-S)\le x\le\min(h-1,R).
\]
Skip empty intervals. Enumerating all \(2^m\) windows and maximizing this univariate polynomial on its integer interval is exact.

**Unknown \(d\), nondecreasing table on \(a=0,\ldots,k-1\).** Some worst word has the first \(h\) letters all adverse. To see this, replace each favorable letter there by an adverse one. For every formerly successful draw a sampled favorable remains strictly after the pivot \(U\ge h\), so \(a\) cannot become \(k\), \(t\) stays fixed and the permitted rank cannot decrease. This is a comparison of attainable sign events, not a statement of monotonicity of actions on an observed panel. Set \(x=h-1,w_1=D\) and maximize over \(0\le j\le S\) for each of the \(2^{m-1}\) remaining windows. This step does not apply to fixed totals or a nonmonotone table. The original DP remains a fallback for unknown total and arbitrary tables.

**Exact integer search.** A degree-\(k\) polynomial has forward difference of degree at most \(k-1\). Recursively obtain all maximal constant-sign runs of this difference; the polynomial is monotone on each such run extended by one endpoint. Evaluate those endpoints for extrema. To construct the polynomial's own sign runs from those of its difference, binary-search any zero/sign transition on each monotone piece and merge adjacent equal signs, retaining exact zeros. Constant polynomials and singleton intervals terminate the recursion. At any depth the number of integer sign runs is \(O(k+1)\), since there are at most \(k\) real roots for a nonzero polynomial and an identically zero polynomial has one run. Use the binomial basis centered at the feasible left endpoint: coefficients are successive forward differences of at most \(k+1\) consecutive feasible values; if the integer interval is shorter, just interpolate all its points. The difference operator then removes the first coefficient. Thus for fixed \(k\) the work per window is polynomial in \(\log(n+1)\) in bit complexity (input integers and intermediate coefficients have \(O_k(\log(n+1))\) bits). The exponential dependence on \(m\) is explicit, so this is not a universal improvement for large \(k\). No computation of extremely separated physical response vectors is required. A compact witness reports \(x,w,j\); the signs within the two outer blocks can be arranged arbitrarily.

## 2. Every nondecreasing single step \(1\to2\)

Let \(k\ge2\), \(1\le \tau\le k-1\), \(r(a)=1+\mathbf1\{a\ge\tau\}\) for \(a<k\); set \(r(k)=0\). The preceding proof makes the first \(h\) positions adverse. Position \(h+1\) may be made favorable: the extra event omits it, and in the baseline event a favorable sign can only help because at least one positive rank is always allowed on a non-all-adverse draw. Let \(L=n-h-1\) and \(j\) be the adverse count in the suffix of length \(L\). The sharp count is
\[
 \max_{0\le j\le L} G_\tau(j),\qquad
 G_\tau(j)=\binom{n-h}{k}-\binom jk+
 h\sum_{q=\tau-1}^{k-2}\binom jq\binom{L-j}{k-1-q}.
\]
The baseline avoids the prefix and excludes all-adverse samples. The extra case selects one of the first \(h\) adverse positions, omits the pivot, and selects \(q\) adverse and at least one favorable suffix position. This proves the count without using any maximizer computed by DP.

Changing one suffix favorable to adverse produces
\[
 G_\tau(j+1)-G_\tau(j)=
 h\left[\binom j{\tau-2}\binom{L-1-j}{k-\tau}
          -\binom j{k-2}\right]-\binom j{k-1}
\]
with negative lower index interpreted as zero. For \(\tau=1\) a maximum is at \(j=0\). Otherwise differences are nonnegative for \(j<k-2\). On \(j\ge k-2\), divide by \(\binom j{k-2}\): the positive term is nonincreasing (both the binomial ratio and remaining factor are nonincreasing), while \(\binom j{k-1}/\binom j{k-2}=(j-k+2)/(k-1)\) increases strictly. Binary search for the first nonpositive difference on this interval, with \(L\) as endpoint, returns a maximizer. This extends the paper's \(b=1,\tau=k-1\) calculation to all such switch thresholds, without claiming a replacement for general starting rank \(b\).

For \(n=24,k=4,h=8\), exact counts are 1,820 for 1111, 3,422 for 1112, 4,697 for 1122, and 5,460 for both 1222 and 2222. These are mathematical maxima, not observations.

## 3. Reproducibility and boundaries

Run short_window.py with Python 3 standard library. The saved results.json records 1,710 comparisons against uncompressed sign-word/subset enumeration for unknown totals and nondecreasing maps up to \(n=9,k=4\), 5,646 for fixed totals and arbitrary maps up to \(n=7,k=3\), 13,062 direct step-versus-polynomial checks up to \(n=36,k=8\), and 1,100 seeded checks on integer polynomial maxima. The first two verify the optimizer conditional on the sign criterion; they do not independently establish the original realizability theorem. The trillion-unit input is a synthetic arithmetic demonstration only.

Nothing above interchanges a maximum over panels with a sum of different tail maxima, or applies a uniform-draw calculation to a quota lottery. This note uses elementary finite differences; the candidate contribution is the exact compression to a short sign window in this setting. No independent novelty claim about polynomial root finding or combinatorial dynamic programming is made.

