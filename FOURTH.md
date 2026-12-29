# A signed test on four distinct powers

This criterion for the fixed split involves only $O((\log X)^4)$ displacements and no prime counts at differences of two powers. The local products for the allowed displacements make a total signed contribution tending to zero. The remaining upper bound concerns actual prime-pair errors.

[The residue-class refinement](CENTER_CELLS.md#4-four-distinct-exponents) improves the threshold below to $0.432085$ by changing the estimate for the first moment of the unsigned band sum. We keep the original argument here to show the effect of that change.

## 1. A sufficient estimate

Use [the prime-pair normalization](README.md#the-question) and $m(h)=Y^2/(2X)$ times the number of pairs in $I$ at difference $h$. Set $N=2K$, let $\sigma_i=1$ for $1\le i\le K$ and $\sigma_i=-1$ for $K<i\le N$, and put

$$
 h=h(i,j,k,l)=2^i+2^j-2^k-2^l,\qquad
 \mathcal A=\{2^a-2^b:1\le a,b\le L,\ a\ne b\}.
$$

For even $h\ne0$ let

$$
 B(h)=\prod_{p>2}\left(1-\frac1{(p-1)^2}\right)
              \prod_{\substack{p\mid h\\p>2}}\left(1+\frac1{p-2}\right).
$$

In the following sum the four indices are ordered, pairwise distinct and lie in $[1,N]$. Omit $h=0$ and all $h\in\mathcal A$.

$$
 \boxed{\displaystyle
 T_X^\circ=\frac{2}{YN^2}\sum_{i,j,k,l}^{*}
       \sigma_i\sigma_j\sigma_k\sigma_l\big(m(h)-B(h)\big).}
$$

**Theorem.** On any sequence along which $P\to0$,

$$
 \liminf T_X^\circ
 \ge 2\left(\frac{\beta_W}{\log 2}-1\right)^2-1
 > 0.42618185,\qquad W=\prod_{p\le50000}p. \tag{1}
$$

In particular, $\limsup T_X^\circ\le0.426$ would give $\liminf P>0.0000373$. The same statements hold if $B(h)$ is dropped. Neither version of the upper bound is proved here.

The normalizing factor matters. With divisor $N^4$ instead of the displayed prefactor the required error is of order $1/Y$. Mere convergence of that signed average to zero would be insufficient.

## 2. Extracting a fourth moment

Put

$$
 Z_+=\frac1{\sqrt N}\sum_{i=1}^N e(2^i\xi),\quad
 Z_-=\frac1{\sqrt N}\sum_{i=1}^N \sigma_i e(2^i\xi),
 \quad V=|Z_+|^2,\quad U=|Z_-|^2.
$$

Use $d\omega_F=2\,d\mu_F/Y$. The [two-position sieve and order count](DELETION.md#2-elementary-bounds-on-the-removed-data) give $\int(U+V)\,d\omega_F=O(1)$ and $m(h)\ll1+\log Y$ for $0<|h|\le4\sqrt X$. Dropping the last exponent if $L$ is odd changes the original cross average by $O((1+\log Y)/Y)$. Since $V-U$ is $N$ times the cross phase mean for the two equal bands,

$$
 P=\frac{Y}{2N}\int(V-U)\,d\omega_F+o(1),\qquad \frac{Y}{2N}\to\log 2 .
 \tag{2}
$$

First allow repeated indices in the sum, omitting only $h=0$ and $h\in\mathcal A$, and replace $m(h)-B(h)$ by $m(h)$. Denote this intermediate expression by $T_X$. We claim

$$
 T_X=\int(U^2-4U+2)\,d\omega_F+o(1). \tag{3}
$$

The constant coefficient of $U^2$ is $2-1/N$ by uniqueness of an unordered sum of two powers, including repeats. For a given difference $2^a-2^b$ with $a,b\le N$, all tuples having a cancellation across the two sides give signed weight $(4N-4)\sigma_a\sigma_b$. The common exponent may be different from both $a,b$ in $4(N-2)$ ways, or one of them in two ways each. Dividing by $N^2$ and summing against the measure gives $(4-4/N)\int(U-1)\,d\omega_F$.

There are only $O(N^2)$ additional tuples mapping into $\mathcal A$. To check this, apply [the group count for four signed powers](DELETION.md#3-counting-signed-powers) with opposite-side cancellations forbidden. A zero group would need at least three positions and would leave a single power, so the target would be a signed power of two. There are $O(N)$ such targets and $O(N)$ choices per target. With no zero group there are $O(1)$ choices per target, including targets involving the unused exponent $L$ if $L>N$. Thus the additional normalized contribution is $O((1+\log Y)/Y)$. This proves (3).

## 3. An arithmetic lower bound

Use the [half-Gaussian comparison](RESIDUAL.md#2-half-of-the-gaussian-law). It applies to the equal bands as well, since the same moment count uses only their lengths and the bound on the largest exponent. In the Gaussian law the limiting $U,V$ are independent exponentials of mean one. In particular $U^2-4U+2$ has mean zero. Writing $G=F-Z$ as in that comparison gives

$$
 T_X=\int(U-2)^2\,d\omega_G-1+o(1).
$$

In (2) one may also replace $\omega_F$ by $\omega_G$ since the limiting means of $V,U$ agree. The positive quantity $\int V\,d\omega_G$ is at least $\beta_W/\log 2-o(1)$. Indeed on any fixed arcs $k/W+v/X$ the mean of all $N$ phases tends uniformly for bounded $v$ to the same periodic mean as each half. Hence $(Y/(2N))\int V\,d\omega_G$ has the [major-arc lower bound](ALL_DIFFERENCES.md#4-returning-to-primes) $\beta_W-o(1)$.

It follows that $\int U\,d\omega_G\ge(\beta_W-P)/\log 2-o(1)$. This integral is bounded, and the measure has mass $1/2+o(1)$. Cauchy–Schwarz now implies

$$
 T_X\ \ge\ 2\left(\frac{\beta_W-P}{\log 2}-1\right)_+^2-1-o(1).
 \tag{4}
$$

Keeping the half-Gaussian component separate is essential to this particular bound. The full mass in Cauchy–Schwarz would give a weaker conclusion.

## 4. Removing the last repetitions and the local term

Let $T_X^{\rm dist}$ be the expression with distinct indices and $m(h)$ alone. To control equal exponents on the same side put

$$
 D_2=\frac1N\sum_{i=1}^N e(2^{i+1}\xi).
$$

The terms with $i=j$ or $k=l$ before frequency deletion have sum
$2\Re\int D_2\overline{Z_-^2}\,d\omega_F-\int|D_2|^2d\omega_F$.
By the pointwise sieve bound $\int|D_2|^2d\omega_F\ll(1+\log Y)/Y$. Of the repeated tuples, only $N$ have $h=0$, and $O(N^2)$ have $h\in\mathcal A$ by the count in §2 and the explicit common-exponent cases. Therefore

$$
 |T_X-T_X^{\rm dist}|\le o(1)\left(1+\sqrt{\int U^2\,d\omega_F}\right).
$$

By (3) and the first moment bound the square root is $\sqrt{T_X+O(1)}$. Along subsequences with $T_X$ bounded the change tends to zero. Along those with $T_X\to+\infty$, the distinct-index statistic also tends to $+\infty$. This transfers the lower bound (4) to $T_X^{\rm dist}$.

Finally [the local product estimate](LOCAL_PRODUCT.md) proves $T_X^{\rm dist}-T_X^\circ=o(1)$. This is a cancellation result over all moduli for $B(h)$, with no prime-pair conjecture assumed. Applying [the periodic lower bound](check_clipping.py) to (4) proves (1). The stated sufficient condition follows since

$$
 1.2784733159593-(\log 2)\big(1+\sqrt{1.426/2}\big)>0.0000373.
$$

The hard part is now to rule out a coherent signed error across the remaining prime displacements. Bounds on individual pairs from the upper sieve are too large at this normalization.
