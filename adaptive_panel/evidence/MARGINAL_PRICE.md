# The first price of relaxing a fixed rank

[Typeset PDF](marginal_price.pdf) · [Source](marginal_price.tex) · [Exact arithmetic check](marginal_price.py)

## Result

Let $1\le b<k<n$, $1\le h\le n-k$, and let the event of interest be **at least $h$ strict breaches** among the $n-k$ units not sampled. The calibration set is uniform among the $\binom nk$ size-$k$ subsets. The two predictors and all unit-level moments are fixed; the supremum is over feasible panels with **no restriction on the population sign count**. The positive tolerance $c$ is fixed. A rank map, chosen before sampling, uses the number $a$ of sampled nonpositive cross moments. A sample with $a=k$ always switches the correction off.

Among all nondecreasing maps into $\{1,\ldots,k\}$ on $a=0,\ldots,k-1$ with first value $b$ and at least one larger value, the smallest possible worst-case tail is attained by
$$
r_*(a)=b+\mathbf 1\{a=k-1\}.
$$
Put $H=h+b-1,\ L=n-h-b,\ \ell=k-b-1$ and take impossible binomial coefficients as zero. Define
$$
\begin{aligned}
T_b&=\sum_{t=0}^{b-1}\binom{h+t-1}{t}\binom{n-h-t}{k-t},\\
G(j)&=\binom{H}{b}\binom{j}{\ell}(L-j)
-\sum_{s=0}^{b-1}\binom{H}{s}\binom{j}{k-s}.
\end{aligned}
$$
The minimum worst-case probability is exactly
$$
\boxed{\displaystyle\frac{T_b+\max_{\ell\le j\le L}G(j)}{\binom nk}}.
$$
The unrestricted fixed-$b$ numerator is $T_b$. Since $L\ge\ell+1$, choosing $j=\ell$ proves a **strict price** of at least $\binom{H}{b}(n-h-k+1)/\binom nk$. This is a price in worst-case tail probability, not an increase in empirical harm on every panel. Any stronger rank in this map class must pay at least as much. The result does not require an optimizer over the entire family of maps.

## Proof

**Reduction to an ordered word.** Write baseline error $e$, increment $u$, and unit moments $B=E(e^2), A=E(eu), Q=E(u^2)>0$, where $E$ averages records in one unit. Gain at $\theta\in[0,1]$ is $g_i(\theta)=2A_i\theta-Q_i\theta^2$. A unit breaches if $-g_i(\theta)>cB_i$; equality is harmless. Thus a breach is equivalent to $\theta>s_i$. Order units by increasing cap $s_i=\min\{1,(A+\sqrt{A^2+cBQ})/Q\}$, breaking ties by a fixed order. Mark a unit D if $A\le0$, P otherwise. Calibrate by minimizing the maximum unit regret relative to the best unit-specific $\theta\in[0,1]$, constrained not to exceed the sampled cap of rank $r(a)$.

Let $U=h+t$ be the position of the $h$-th omitted unit; $t$ units before it were sampled. For a breach at this position, $t<r(a)$ and **some sampled P must lie strictly after $U$**. Indeed the unconstrained minimizer is at most the largest sampled unit optimum; nonpositive units have optimum zero and a positive optimum is at most its own cap. Ties cannot create a strict breach. Since the breach set is an initial segment of omitted caps, these conditions are necessary for the tail event.

For each word they are simultaneously sufficient on one panel. Set $g=1+\sqrt{1+c}$, choose $\rho>2g$ and $s_i=\rho^{\,i-n-1}$ for $i=1,\ldots,n$. Use $Q_i=1$; on P take $A_i=s_i/g,\ B_i=A_i^2$, on D take $A_i=0,\ B_i=s_i^2/c$. These moments realize the prescribed caps and obey $A_i^2\le B_i Q_i$: for example take two records with unit increment and errors $A_i\pm\sqrt{B_i-A_i^2}$. Each regret is $(\theta-A_i)^2$, so the unconstrained minimizer is the midpoint of the extreme sampled $A_i$'s. With a sampled P after $U$ this midpoint exceeds $s_U$, as does the sampled rank cap when $t<r(a)$. Thus maximizing the event count over words is exact. Increasing a map pointwise only enlarges its allowed event; every proposed relaxation dominates $r_*$.

**Baseline and one extra event.** For $t<b$, all samples count except those with no later sampled P. Write $d_i$ for the number of D strictly after position $i$. Their total contribution is
$$
T_b-\sum_{t=0}^{b-1}\binom{h+t-1}{t}\binom{d_{h+t}}{k-t}. \tag{1}
$$
The all-P panel attains $T_b$ for fixed rank. With $r_*$, an extra event requires $t=b,\ U=H+1,\ a=k-1$, so every one of the $b$ earlier sampled units is D and exactly one later sampled unit is P. Write $x$ for the number of D in positions $1,\ldots,H$, $j$ for the number of D strictly after $H+1$. The extra count is
$$
E(x,j)=\binom{x}{b}\binom{j}{\ell}(L-j). \tag{2}
$$
At fixed $x,j$, put the $x$ D first and put P at $H+1$. This weakly decreases every $d_{h+t}$ in (1) while preserving (2). Thus an optimum has prefix $\mathrm D^x\mathrm P^{H+1-x}$; the order of the last $L$ symbols does not matter. For $x=H$, the missed cases in (1) are exactly the all-D samples with at most $b-1$ units in the first $H$ positions. This gives $T_b+G(j)$, in particular the strict improvement of the worst-case count at $j=\ell$.

**Why some optimum saturates the prefix.** Among maximizing words in this form take one with largest $x$. Its extra term is positive by the preceding construction, so $x\ge b,\ \ell\le j<L$. Suppose $x<H$. Turn the next prefix P into D. With $j$ unchanged, the gain in (2) is
$$
D_+=\binom{x}{b-1}\binom{j}{\ell}(L-j).
$$
The loss from (1) is
$$
D_-=\sum_{s=0}^{x-h}\binom{x}{s}\binom{j}{k-1-s}. \tag{3}
$$
To see this, the changed position must be the unique sampled P after $U$. All earlier prefix positions are D, so the other $k-1$ selections are D. If $s$ of these lie in the first $x$, $U<x+1$ is equivalent to $s\le x-h\le b-2$. Formula (3) follows. Empty sums vanish. If $j=\ell$, (3) vanishes, a contradiction. Hence $z=j-\ell>0$.

An alternative move is to turn the next prefix P into D **and** a suffix D into P. This weakly increases (1) because no suffix D count increases. By maximality of $x$, this move must strictly decrease (2). With $R=L-j$ and $M=x+1-b>0$, comparison of $E(x+1,j-1)$ with $E(x,j)$ gives
$$
(x+1)z(R+1)<M j R,\quad\text{or}\quad z(bR+x+1)<M\ell R. \tag{4}
$$
This also rules out $\ell=0$. Put $v=z/(\ell+1)>0$, $q=bv/M$. Equation (4) implies $q<1$ and $v/(1-q)<R$, since $v(bR+M)<MR$.

Now let $w_s=\binom{x}{s}\binom{j}{k-1-s}$. Here $w_{b-1}>0$. For $1\le s\le b-1$ on the positive support,
$$
\frac{w_{s-1}}{w_s}
=\frac{s}{x-s+1}\frac{j-k+1+s}{k-s}
\le \frac{b}{M}\frac{z}{\ell+1}=q.
$$
All unsupported smaller terms are zero. It follows from (3) that
$D_-\le w_{b-1}q/(1-q)<w_{b-1}/(1-q)<w_{b-1}R/v=D_+$.
The unchanged-$j$ move strictly improves the count, another contradiction. Therefore $x=H$ is attainable at an optimum. This completes the proof.

## Evaluation and boundary cases

For $j\ge\ell$, the forward difference of $G$, normalized by $\binom j\ell>0$, is
$$
\binom{H}{b}\left[\frac{\ell(L-j-1)}{j-\ell+1}-1\right]
-\sum_{s=0}^{b-1}\binom Hs\frac{\binom{j}{k-s-1}}{\binom{j}{\ell}}.
$$
It decreases strictly over $j=\ell,\ldots,L-1$: each ratio is nondecreasing, and the term with $s=b-1$ has ratio $(j-\ell)/(\ell+1)$. The first nonpositive difference gives the smallest maximizing index; exact integer binary search requires $O(b\log(L-\ell+2))$ binomial-coefficient operations, not counting integer bit costs.

For $b=1$ the formula reduces to $T_1=\binom{n-h}k$ and $G(j)=h\binom{j}{k-2}(n-h-1-j)-\binom jk$. With $n=24,\ k=4,\ h=8$, the maximizer $j=9$ gives $1820+1602=3422$ of $10626$ draws. The first-rank bound is below 20%; the smallest nonconstant nondecreasing positive rank map already exceeds 32%. This conclusion comes from the design, not the observed sensor outcomes. It does not cover maps that can switch off at some $a<k$, or nonmonotone maps.

At $c=0$, the positive-tolerance formula is not the correct general derivation. All D caps are zero. For $b\le k-2$ the extra rank at $a=k-1$ is at most the size of this tie block and still forces a zero decision: $r_*$ coincides with the fixed rule on every panel. For $b=k-1$, a word with $h+k-1$ D followed by P attains the entire ordinary $k$-rank tail at zero: whenever $t<k$ the sample includes at least $t$ but at most $k-1$ adverse units and at least one P after $U$, so $r_*(a)>a\ge t$. Choose zero adverse optima and geometrically spaced positive optima with adjacent ratio greater than four, all $Q_i=1$, to attain every such event with strict breaches.
