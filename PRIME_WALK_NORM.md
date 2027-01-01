# Sampling several walk averages at the same prime

This note proves a bound for the **joint** covariance of walks of different lengths and signs, sampled at one true prime. We keep the component of a long divisor sum supported on composites in the projection. This gives a subtraction involving the means at the prime. The resulting matrix inequality is used in [Common lengths](COMMON_LENGTHS.md).

Use $X,Y,I,J,b,W,R,r,F,H,F_0,\mu_{F_0},U,z=u+iv$ and the scalar product of [Divisor projection](DIVISOR_PROJECTION.md). Thus $F=(Y/R)H\mathbf1_{\mathbb P}$ and $H$ indicates the unit class $r$ modulo $W$ on $I$, with $b=\operatorname{lcm}(1,\ldots,J)$ and $W=2\operatorname{rad}(2^b-1)$. Also put $m$ equal to the mean squared phase length over the two bands in [Coupled phases](COUPLED_PHASES.md), so $|z|\le m$. The prime probability measure gives mass proportional to $F$. Write $\mathbb E_P$ for its expectation. The limits are in $X$ first, then $J$, allowing the worst choice of $r$.

## 1. Two matrices from the same measure

Let $t$ be a finite column of monomials in $z,\bar z$ of total degrees at least three. Set
$$
       G=t(U,U^*)F_0,\qquad s=4.37,\qquad C=8.001 .
$$
There is a subsequence formulation of the bound. Take limiting values of the first and second moments under $\mathbb E_P$ in the indicated order. After passage to further subsequences there is a **single** positive measure $\nu$ of mass $s$, invariant under complex conjugation, supported on
$$
 \begin{split}
 \mathcal K=\{z\mid\quad &|z|\le0.638,\quad u\ge-0.3672,\\
 &|v|\le\min(0.442+0.08u,\ 0.6034+0.95u,\\
 &\hspace{61pt}0.5126-0.22u,\ 0.6149-0.52u)\},
 \end{split}                                                         \tag{1}
$$
such that the limiting values satisfy, in the order of real symmetric matrices,
$$
 \boxed{\qquad
       M=\lim\mathbb E_P G=\int t\,d\nu,\qquad
       \lim\operatorname{Cov}_P(G)
          \preceq C\left(\int tt^*\,d\nu-\frac{MM^\top}{s}\right).
 \qquad}                                                             \tag{2}
$$
Here $t^*$ is conjugate transpose. One may include arbitrarily many fixed lengths in the same passage to the limit, by diagonal selection. In particular for any real column $c$ of the same size,
$$
 \lim\mathbb E_P (G-sc)(G-sc)^\top
       \preceq C\int(t-c)(t-c)^*\,d\nu .                              \tag{3}
$$
Indeed subtracting the left side from the right gives at least $(C/s-1)(M-sc)(M-sc)^\top$.

### The prime and composite pieces

Use the last row of the table in [Divisor projection, §2](DIVISOR_PROJECTION.md#2-the-projection), with short length $a=0.12499$, long sum $Z$ of §6 and short sum $A$. Retain the notation $V,\langle\ ,\ \rangle_c,P,\alpha,\theta$ there, using a separate small sieve parameter in place of the letter $c$ when necessary. In this argument $P$ as a function is the prime indicator. The extra limit in the small parameter comes last. In these limits $\alpha\to a$ and $\liminf\theta>0.45434$.

For any fixed real linear combination $h$ of the coordinates of $G$, we will use
$$
 \|Ah\|_c^2=\alpha\|h\|_2^2+o(1),\qquad
 \langle Z,Ah\rangle_c=\alpha\langle H,h\rangle+o(1).                \tag{4}
$$
More precisely one can first apply these identities to bounded inner tests as below. In the rough inner product the prime part of $Ah$ is $\alpha P h$, and $Z-\theta P$ is supported on composites in the interval with squared norm $\theta(1-\theta)+o(1)$. Thus Cauchy on the **composite part alone** gives
$$
 |\alpha\langle H,h\rangle-\theta\alpha\langle F,h\rangle|^2
 \le \theta(1-\theta)
      \big(\alpha\|h\|_2^2-\alpha^2\langle F,h^2\rangle\big)+o(1).
                                                                         \tag{5}
$$
The limiting bracket is nonnegative. Also $\langle H,h\rangle=o_X(1)$ by the means and the boundary estimate. Bounding $\theta$ below in (5), and using
$$
             1/a<C,\qquad C(1-0.45434)<s,
$$
gives
$$
 \lim\operatorname{Var}_P(h)
           \le C\left(\lim\|h\|_2^2-\frac{(\lim\mathbb E_P h)^2}{s}\right).
                                                                         \tag{6}
$$
For clarity, divide (5) by $\theta\alpha^2$, bound $(1-\theta)$ above and $\theta$ below, and subtract the squared prime mean. The divisor estimates only enter through (4), the norm of $Z-\theta P$ and the two constants.

### The tests used in (4)

Each term in $h$ is a pair of signed steps applied to an inner walk of at least one step on $F_0$. Restrict the inner walk to $H$ and truncate it to $[-D,D]$ with $D$ fixed. For the second identity in (4) the norm bound on $(U^*U)(V(AZ)-\alpha H)$ from [Divisor projection, §6](DIVISOR_PROJECTION.md#6-additional-denominators-for-the-bound-437) applies unchanged to any choice of the two signs. The absolute value of their joint multiplier is always $|z|^2$. For the first identity expand the square, keeping both walks in each product. The proof in [§5 there](DIVISOR_PROJECTION.md#5-four-and-six-positions-for-a-bounded-test) applies with four distinct draws of exponents in each offset, two pairs of signs that may differ, and two bounded tests that may differ. In particular after partitioning the draws the largest differing power still proves uniqueness of the matrix entries. The four-edge estimate is unchanged. This proves (4) for the truncated version of $h$.

Apply (5) before removing the truncations. In each term Jensen bounds the squared error by the corresponding two-step average of the squared truncation error. This error has mean $O(D^{-2})+o_X(1)$ under both the ordinary and prime measures. Use the fourth power of the inner walk divided by $D^2$ and [the tree bound (4)](ISOLATED_MARKS.md#2-a-moment-observation-for-finite-trees), with four branches at the end of the first two steps, and $|F_0|\le F+H$. The same bound gives uniform second moments. Endpoint changes cost $o_X(1)$ at fixed lengths. Thus (5) passes to the untruncated tests as $D\to\infty$ after the small sieve parameter limit. This order avoids any need to assert a supremum bound on a Fourier projection.

## 2. Removing the residual periodic terms

We show
$$
              \limsup_J\limsup_X\mu_{F_0}\{m\ge0.638\}=0 .           \tag{7}
$$
We also need an estimate uniform in large $J$ for the very top of this set. For fixed $J$ write
$$
 K_L=\operatorname{lcm}\left(W,\prod_{p\le L}p\right),\qquad
 H_L'=\frac{K_L}{2\varphi(K_L)}\mathbf1_I\mathbf1_{(n,K_L)=1}.
$$
The letter $L$ here is an auxiliary prime cutoff, independent of the band lengths. In the normalization of [Positive spectrum](POSITIVE_SPECTRUM.md), with $F_*=\tfrac12\log n\cdot\mathbf1_{I\cap\mathbb P}$, we have
$$
       \lim_{L\to\infty}\limsup_X
          \mu_{F_*-H_L'}\{m\ge0.638\}=0                              \tag{8}
$$
for each fixed $J$. Indeed §§1–2 there bound the mass off the small denominator arcs and all nonprincipal terms with an error tending to zero. The change of comparison only changes the poles subtracted in §3. All squarefree denominators dividing $K_L$ cancel. The remaining nonzero poles have odd part $l>L$, and the numerator count in §3 gives a squared cost
$$
                   \ll_b\sum_{l>L}(1+\log l)^2/l^{1.29}.
$$
This proves (8). The order in this argument is important since the implicit constant depends on $b$.

Restrict to $r\bmod W$ and multiply by $2/R$. Restriction is a finite combination of frequency translations by $j/W$ and $m$ is invariant under all of them. In fact $2^{i+b}\equiv2^i\bmod W$ for $i\ge1$. The change in norm normalization costs a factor depending only on $W$. Replacing $\log n$ by $Y$ in the prime weight now has squared cost $O_J(1/Y)$. Thus on $m\ge0.638$, $F_0$ in Fourier norm is approximated in the limits $X,L$ by the transform of
$$
 H\sum_{\substack{d\mid K_L,\ d>1\\(d,W)=1}}
           \frac{\mu(d)}{\varphi(d)}\sum_{(h,d)=1} e(hn/d),         \tag{9}
$$
where the inner sum is over reduced residues and $\mu(d)$ is the Möbius function.

For fixed $J,L$ each summand indexed by $h/d$ has total limiting squared mass $1/\varphi(d)^2$. It concentrates in the union of the $X^{-3/4}$ neighborhoods of $-h/d+j/W$, by geometric summation. These unions are pairwise disjoint for large $X$ since $(d,W)=1$. All cross terms between different summands therefore tend to zero, even on a restricted frequency set. On each union, $m$ tends uniformly to
$$
  m_d(h)=\frac1b\sum_{t=1}^b
         \left|\frac1{k_d}\sum_{j=0}^{k_d-1}e(2^{t+bj}h/d)\right|^2,
            \qquad k_d=\operatorname{ord}_d(2^b).
$$
The perturbation in a phase is $O(X^{-1/4})$, and both bands run through arbitrarily many complete periods. Summing $m_d(h)$ over **all** residues modulo $d$ gives $d/k_d$ by orthogonality. Thus the part with $m\ge0.638$ costs at most
$$
          \frac{1}{0.638}
          \sum_{\substack{d>1,\ (d,W)=1\\d\ {\rm squarefree}}}
                           \frac{d}{k_d\varphi(d)^2}
$$
in the upper limit, by first taking $X$, then $L$ to infinity. This tends to zero by [Order sums (1)](ORDER_SUMS.md#1-the-order-sum) with $4^{\omega(d)}$. This proves (7).

### The limiting measure

Use the image of $|z|^2d\mu_{F_0}$ under $z$, of bounded mass by [Divisor projection (1)](DIVISOR_PROJECTION.md#1-the-estimates). Take weak limits on the closed unit disk, first in $X$ and then in $J$. The small-square estimate there excludes mass at zero. Dividing by $|z|^2$ away from zero gives total mass at most $s$ by the same reference, testing successively outside arbitrarily small neighborhoods of zero. Add the missing mass at zero to obtain $\nu$. By (7), [Coupled phases](COUPLED_PHASES.md) and the [doubling polygon](DOUBLING_POLYGON.md#1-five-directions) applied as in [Aligned steps, §2](ALIGNED_STEPS.md#2-the-proof), the support lies in (1). For the two inequalities of Coupled phases the fixed-class restriction works as there. The measure of $H$ contributes nothing away from $z=1$ in the limit.

For the chosen monomials and their products all integrations against $\mu_{F_0}$ now converge to those against $\nu$, since the tests divided by $|z|^2$ extend by zero at the origin. Plancherel gives $\lim\mathbb E_P G=\int t\,d\nu$ after neglecting $\langle H,G\rangle=o_X(1)$, and the limiting ordinary Gram matrix is $\int tt^*\,d\nu$. Use (6) in every real direction to get (2).

## 3. Lengths tending to infinity

For all sufficiently large fixed $J$ and every fixed integer $k\ge1$, there are absolute constants $C_0,c_0>0$ such that
$$
      \limsup_X\int |z|^{2k}\,d\mu_{F_0}
                       \le C_0\exp(-c_0\sqrt k).                    \tag{10}
$$
Outside $m\ge0.99$ use $0.99^{2k-2}\int |z|^2d\mu_{F_0}$, with the last integral bounded uniformly in the indicated limits. On $m\ge0.99$ use (8)–(9) for each $J$ first. This reduces the upper bound to a sum of $m_d(h)^{2k}/\varphi(d)^2$ where $m_d(h)\ge0.99$.

Here the following counting estimate has constants **independent of the period**. For $h$ a unit modulo $d$ put $y=(2^b-1)h/d$. The denominator is $d$ because $(d,W)=1$. Average over a full period of $i\mapsto e(2^i y)$, equivalently over $1\le i\le b k_d$. Subtracting the class mean at both ends of every edge $i,i+b$ gives
$$
            \mathbb E_i|e(2^i y)-1|^2\le4(1-m_d(h)).
$$
In any $\lceil\log_2 d\rceil+1$ consecutive steps at least one phase argument is at distance at least $1/4$ from the integers, by doubling from distance at least $1/d$. Thus $m_d(h)\le1-c/\log(2d)$ for an absolute $c>0$.

When $m_d(h)\ge0.99$, at most a fraction $0.02$ of positions change bit in the next step, since each such change costs at least two in the preceding average. Take blocks of $n=\lfloor\log_2 d\rfloor$ bits. At least half of all starts have at most $n/8$ changes within the block, by Markov. For each fixed start the map on the numerators is a permutation, and each binary cell of that length holds at most three grid points of denominator $d$. There are at most $2\sum_{j\le n/8}\binom nj\le2^{1+0.6n}$ such cells, by the binomial theorem with weights $1/8,7/8$. Hence only $O(d^{0.6})$ numerators qualify. The desired sum is at most
$$
        O\left(\sum_{d\ge3}
           \frac{(1+\log d)^2}{d^{1.4}}\exp(-c k/\log(2d))\right)
                   \ll \exp(-c'\sqrt k).
$$
Splitting at $\log(2d)=\sqrt k$ proves (10).

For a word of $k\ge2$ signed steps write $G_{k,j}=U^j(U^*)^{k-j}F_0$. Jensen on its first step, followed by Cauchy, gives
$$
     \langle F,G_{k,j}^2\rangle
         \le\|U^{\pm} F\|_2\,\|G_{k-1,j'}\|_4^2,
$$
where $U^{\pm}$ denotes either $U$ or $U^*$ and $j'$ is the remaining count. The first factor and the eighth norm of the shorter walk are bounded in the limits by the one-step tree bound and contraction. Interpolate $\|g\|_4^2\le\|g\|_2^{2/3}\|g\|_8^{4/3}$ and apply (10). This gives a summable upper bound even after multiplying by $k+1$.

For use below, fix $0<\delta<1/2$ and put $K_X=\lfloor X^{1/2-\delta}\rfloor$. For each $\epsilon>0$ we get
$$
  \lim_{D\to\infty}\limsup_J\limsup_X
    \Pr_P\left(\max_{D\le k\le K_X,\ 0\le j\le k}
                         |G_{k,j}|>\epsilon\right)=0 .               \tag{11}
$$
Indeed for each fixed $J$ the corresponding limit in $D$ after the upper limit in $X$ is zero by [Long walks (2)](LONG_WALKS.md#1-residue-constraints-and-starting-translations). The step preserves $r$, and moving the initial cutoff to infinity arbitrarily slowly suffices by a diagonal argument. Endpoint strips of width $O(X^{1-\delta})$ are negligible. For a fixed lower cutoff $D$ first sum the prime second moments from $D$ through an arbitrary fixed $D'\ge D$. Send $D'$ to infinity **at that same $J$** to discard the rest by Long walks. The summable bound just proved is uniform for all sufficiently large $J$, so we may now take the upper limit in $J$ and then let $D$ grow. This proves (11).
