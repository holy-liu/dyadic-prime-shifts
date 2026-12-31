# A maximal bound for walks of length at least $(\log X)^3$

Keep the notation $R,M,m,F_*,H_b$ from [Positive Spectrum](POSITIVE_SPECTRUM.md). A step here can be **any** convolution average on the integers with nonnegative weights of sum one, shifts of absolute value at most $\sqrt X$ and Fourier multiplier bounded in modulus by $m$. This includes all the signed steps of [Long Walks](LONG_WALKS.md).

Fix $0<\delta<1/2$. Write $\mathcal W_k$ for the family of all compositions of $k$ such steps. Put $I^\circ=\{n\in I\mid\operatorname{dist}(n,\{X,2X\})>3X^{1-\delta}\}$. For every fixed $C>0$ we have
$$
 \boxed{\displaystyle
 \frac1X\sum_{n\in I^\circ}
  \sup_{\substack{Y^3\le k\le X^{1/2-\delta},\ W\in\mathcal W_k\\
                    h\in\mathbb Z,\ |h|\le\sqrt X}}
    |W(F_*-H_b)(n+h)|^2
               \ll_{b,C,\delta}Y^{-C}.}                             \tag{1}
$$
The supremum is inside the sum. In particular the starting translation, length and all step laws may be selected after the starting integer is given. Within an individual convolution the increments are independent.

## 1. Localization

Take a fixed smooth function $v$, equal to one on $[1,2]$ and supported on $[1/2,3]$. Use this function of $n/X$ in place of $\mathbf1_I$ in both terms. This makes no difference at the arguments sampled in (1). All sums over integers below have squared norm normalized by $1/X$.

There are positive constants $c,c'$ depending on $b$ such that
$$
 \begin{array}{ll}
 m\le1-c'/Y&
   \text{outside }|\xi-a/R|\le c/\sqrt X\quad(a\bmod R),\\
 m\le1-c'X|\xi-a/R|^2/Y&
   \text{inside }|\xi-a/R|\le 2c/\sqrt X .
 \end{array}                                                        \tag{2}
$$
Use circular distances. The consecutive differences in [Positive Spectrum (4)](POSITIVE_SPECTRUM.md#3-the-remaining-poles) have phases $2^{i-1}R\xi$ for $1\le i\le L-b$ except when the step of length $b$ crosses the band boundary. If every tested phase has distance less than $d$ to the integers, then every phase in the full run has distance at most $2^b d$ by doubling over the missing positions. For $2^b d<1/4$ there is no wrap in doubling these distances. It follows that $\|R\xi\|\ll_b d/\sqrt X$. Choose $c$ small and then $d$ sufficiently small. A single tested distance at least $d$ costs $\gg_b1/Y$ by (4) there. Inside the larger arcs use the last pair $i=L-b$ in the high band. Its distance is comparable to $\sqrt X|\xi-a/R|$ by the small choice of $c$. This proves (2).

Use smooth cutoffs $\psi(\sqrt X(\xi-a/R))$ equal to one on the smaller arcs and supported in the larger ones. Off these cutoffs the output has supremum norm
$$
              \ll_b (XY)^{1/2}\exp(-c'Y^2)
$$
by Fourier inversion, Cauchy and (2). Inside the cutoffs we can replace the prime log weight by $\Lambda/2$. Indeed the kernel of each cutoff is bounded by $O_N(X^{-1/2}(1+|n|/\sqrt X)^{-N})$ by Fourier inversion. Each interval of length $\sqrt X$ in the support of $v$ has at most $O(Y)$ higher prime powers, by spacing at each exponent. The replacement costs $O_b(X^{-1/2}Y^2)$ in supremum norm even before the averaging.

## 2. Zeros at fixed conductors

Reduce $a/R$ to $a'/q$, put $\xi=a'/q+t/X$, and use the [smoothed explicit formula](RATIONAL_TAIL.md#2-the-two-density-estimates) at height $T=X^{0.501}$. Here $|t|\le 2c\sqrt X$. The Fourier error is $O_b(Y^{O(1)})$ by the contour estimate there and fixed $q$, hence negligible after integration in $\xi$. The principal pole cancels the smooth periodic term as in [Positive Spectrum, §3](POSITIVE_SPECTRUM.md#3-the-remaining-poles), since a divisor of $R$ is squarefree exactly when it divides $M$. The contribution per nontrivial zero $\rho=\beta+i\gamma$ is, up to fixed bounded coefficients, the inverse transform of
$$
               X^\rho B_\rho(t)\psi(t/\sqrt X),\qquad
               B_\rho(t)=\int v(y)y^{\rho-1}e(ty)\,dy .
$$
Its supremum norm is $O_b(X^{\beta-1})$ by convolution on the real line, since the inverse transform of $\psi(t/\sqrt X)$ has bounded integral of its absolute value. Every $W$ contracts the supremum norm.

Choose a fixed $0<\eta<0.01$ small enough for [the near-zero bound](POSITIVE_SPECTRUM.md#2-a-uniform-bound-for-the-nonprincipal-terms), then put $\tau=\eta/100$. The sum of $X^{\beta-1}$ is $O_{b,C}(Y^{-C})$ over the union of the following three sets, always with $|\gamma|\le T$.

1. For $\beta>1-\eta$ use (3) of that note and its log-free exponential tail.
2. For $|\gamma|\le X^{0.4}$ and $\beta\le1-\eta$ use the zero count up to $\beta=1/2$ and the [hybrid density bound following (1.2)](https://arxiv.org/pdf/1405.6592#page=2) above it. The exponent $2.40001\cdot0.4$ is less than one.
3. For $0.86\le\beta\le1-\eta$ and $|\gamma|\le X^{1/2-\tau}$ use [Iwaniec and Kowalski, Grand Density Theorem 10.4, (10.72)–(10.73)](https://wiki.math.ntnu.no/_media/ma3001/2025h/analyticnumbertheory/ik_chapter_10.pdf#page=12). At each fixed $\sigma\ge0.86$ and fixed conductor the number with $\beta\ge\sigma$ up to height $V$ is
$$
       \ll_{b,\sigma,\epsilon}
       \left(V^{(2+\epsilon)(1-\sigma)}
          +V^{3(1-\sigma)/(3\sigma-1)}\right)(\log(2V))^{O_{\sigma,\epsilon}(1)} .
$$
Here $3/(3\sigma-1)<2$. Retain the first term, taking $\epsilon=\tau$. Then $(1/2-\tau)(2+\tau)\le 1-\tau$. Use a **fixed** finite partition in $\beta$ of mesh at most $\tau\eta/4$. Applying the estimate at the left end and the weight bound at the right end saves a power even with constants depending on the partition points.

Two groups remain. Each has a small squared norm over all integers. Indeed the bounded variation argument in [Rational Tail, §2](RATIONAL_TAIL.md#2-the-two-density-estimates) bounds that norm by $O_b(Y^2\sum X^{2\beta-2})$ by Plancherel and the Gram matrix, even with the cutoff in $t$. We may also restrict the resulting transform to smaller frequency sets. Write $a_0=2-2.40001\cdot 0.501>0.797$. By the same hybrid bound, counting in intervals of width $1/Y$, we obtain
$$
 \begin{array}{c|c|c}
 \text{group}&\text{range of the remaining zeros}&
                         \text{squared norm}\\ \hline
 1&\beta<0.86,\quad |\gamma|>X^{0.4}
          &\ll_b X^{-0.110}\\
 2&0.86\le\beta\le1-\eta,\quad |\gamma|>X^{1/2-\tau}
          &\ll_b X^{-0.79\eta}.
 \end{array}                                                        \tag{3}
$$
For the first group use $0.14a_0>0.110$, and below $1/2$ use $O_b(TY)$ zeros with squared weight at most $X^{-1}$. For the second use $a_0>0.79$. The strict margins absorb all logarithms.

## 3. A maximal estimate on each band

For a sequence $w$ with Fourier support within $D$ of a single frequency and for integer $H\ge1$ we have
$$
         \sum_n\sup_{|r|\le H}|w(n+r)|^2
                     \ll (1+HD)\sum_n|w(n)|^2.                       \tag{4}
$$
Demodulate to frequency zero without changing absolute values. Telescope the differences of $|w|^2$ from $n$ over the interval, bounding by their absolute sum. Each difference is used at most $2H+1$ times on summing in $n$. Now use Cauchy and $\|\Delta w\|_2\le2\pi D\|w\|_2$ from Plancherel.

For group 1 the region $|t|<X^{0.399}$ has arbitrary power decay by integration by parts in $\log y$, since $|\gamma|>X^{0.4}$. Split the rest of its support into bands $X^s\le |t|\le X^{s+d}$ with $d=0.001$ starting at $s=0.399$ and ending at $s=0.5$ or earlier. For group 2 discard $|t|<X^{1/2-2\tau}$ in the same way and take $d=\tau$, starting at $s=1/2-2\tau$. The number of bands is bounded independently of $X$.

In a band, (2) gives a multiplier bound $\exp(-c' k X^{2s-1}/Y)$. For $k\ge X^{1-2s+2d}$ this gives arbitrary power decay in supremum norm, by Cauchy and (3). At smaller $k$ bound the average by the maximum over all displacements of size at most
$$
                   H=\lceil2X^{1.5-2s+2d}\rceil ,
$$
including the starting shift. In (4) use $D=X^{s+d-1}$. The loss exponent $0.5-s+3d$ is at most $0.104$ in group 1 and $5\tau$ in group 2. Each is strictly smaller than the corresponding saving in (3). Thus the sum of the squared suprema still saves a fixed power after normalization. Combining the pieces proves (1).
