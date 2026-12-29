# The effect of the changing prime density on high moments

There is a growing contribution to the fourth moment if the local main term uses the square of the average density on $[X,2X)$. It is present even before making any assumption about a failure of the split. Here we quantify the contribution, correct [the sparse negative-tail test](SPARSE_TAIL.md), and prove that it does not affect [the matrix estimate](SHIFT_MATRIX.md).

## 1. The two predictions

Write $Y=\log X$ and set
$$
 w(n)=Y/\log n,\qquad
 \Lambda_X=\int_1^2\left(\frac{Y}{Y+\log v}\right)^2dv,\qquad
 \lambda_X=\frac YX\#([X,2X)\cap\mathbb P).
$$
Use the [local factor $B$, prime count $m$ and cross set $\mathcal D$](LOW_ARCS.md#1-separating-two-ranges). With $l=h_1+\cdots+h_{2k}$ for independent uniform $h_i\in\mathcal D$, let $\mathcal E$ denote $l\notin\mathcal D\cup\{0\}$. Throughout, omit excluded values before evaluating the product. Put
$$
 U_{2k}(z)=2Y^{2k-1}\mathbb E\left[\mathbf1_{\mathcal E}
                         (m(l)-z B(l))\right].
$$
The **corrected** statistic is $U_{2k}=U_{2k}(\Lambda_X)$. In [the first version of the sparse test](https://github.com/holy-liu/dyadic-prime-shifts/blob/dffd938d01aac00045c26921c66470538c513788/SPARSE_TAIL.md) the statistic was $U_{2k}^{\rm old}=U_{2k}(\lambda_X^2)$.

For fixed $k\ge1$ we prove
$$
 \boxed{\displaystyle
 U_{2k}^{\rm old}-U_{2k}
     =\big(2(1-2\log^2 2)\,\mathfrak b_{2k}+o(1)\big)Y^{2k-3},}         \tag{1}
$$
where $\mathfrak b_{2k}\ge1$ is a convergent series in §3. In particular the change tends to zero at $k=1$, but is positive and grows linearly in $Y$ at $k=2$. This has the following consequence for **every** fixed pair of real constants $a,c$ and any admissible energy $E_X$:
$$
 \boxed{\displaystyle
 \liminf_X\frac{U_4^{\rm old}-a U_2^{\rm old}-c E_X}{Y}>0.07842944.}     \tag{2}
$$
The same holds for $E_X^\circ$. Thus the upper estimates suggested in the first version cannot hold in that normalization. Their implications as sufficient conditions were valid but vacuous. The corrected estimates are open.

## 2. The residual with a variable coefficient

Use the central $Z$ and the small-denominator weight $Z_l$ of [Low arcs](LOW_ARCS.md). The subscript on $Z_l$ denotes the low range and is unrelated to a shift. On the same extracted subsequence take
$$
     G_w=F-w Z_l-Z,\qquad
     d\nu_w=d\omega_{G_w}+(\theta-\theta_0)d\xi,\qquad
     R_w(h)=m(h)-\Lambda_X B(h)\quad(h\ne0).
$$
Then $\nu_w$ is positive and
$$
 \begin{aligned}
 \nu_w(\mathbb T)&=\rho_0+o(1),\qquad
 m_{G_w}(h)=R_w(h)+O_A(Y^{-A})\quad(0<|h|\le X^{0.51}),\\
 N_5^*&=\theta_0 n_0+\tfrac12\int(-t-5)_+\,d\nu_w+o(1),\\
 \tfrac12\int t\,d\nu_w&=P-\Lambda_X\beta_X+o(1).
 \end{aligned}                                                       \tag{3}
$$

For the off-diagonal calculation repeat [the small-denominator argument](LOW_ARCS.md#1-separating-two-ranges). The bound on the total variation of $w$ on $I$ is $O(1/Y)$ and $0<w\le1$. Complete-period rounding estimates are uniform on subintervals. The prime estimate uses maximal Bombieri–Vinogradov on subintervals with main term integrated against $dx/\log x$. Hence partial summation allows the weights $w(n)$ or $w(n+h)$ with the same arbitrary logarithmic savings. In detail, for $m_{w Z_l}$ the correlation of the two Ramanujan sums supplies the full factor $B(h)$ after normalization. Its smooth multiplier is
$$
        X^{-1}\int_{I\cap(I-h)} w(x)w(x+h)\,dx
                    =\Lambda_X+O(|h|/X)
$$
where the integral uses real endpoints. For $m_{F,w Z_l}$ the prime position supplies $Y\,dx/\log x$ once the factor $1/2$ has been included in the local normalization. The other position supplies $w(x+h)$, giving **the same** smooth multiplier. The reversed orientation is identical with shift $-h$. Cross terms with $Z$ still have zero period main term since their reduced denominators are disjoint. The errors $O(|h|B(h)/X)$ beat every fixed power of $Y^{-1}$. Expanding gives the asserted formula for $m_{G_w}$.

For the mass and negative tail use $\sup_I|w-\lambda_X|=O(1/Y)$ by the prime number theorem. Thus $\|\omega_{(w-\lambda_X)Z_l}\|\ll Y^{-8/3}$ by [the low-range norm](LOW_ARCS.md#1-separating-two-ranges). The weight $(-t-5)_+$ is at most $Y$ and $\int(-t-5)_+d\nu=O(1)$ by [the first moment bound](LOW_ARCS.md#3-a-positive-measure-for-the-negative-tail). Cauchy–Schwarz therefore transfers the negative tail and total mass to $\nu_w$. Expand $t$ for the final formula in (3).

In particular the [even moment identity](SPARSE_TAIL.md#2-even-moments-without-the-cross-counts) holds with $\nu_w$ and $U_{2k}(\Lambda_X)$. For any fixed $a$, $x^4-a x^2\ge-a^2/4$ gives $U_4-a U_2\ge-O_a(1)$. The energy is bounded by [the variance estimate](WINDOW_TAIL.md#2-keeping-the-square-in-the-variance-bound). This proves (2) from (1) and the constant below. At the scale of the Gram matrix the two predictions differ in each entry by $O((1+\log Y)/Y^3)$, by the expansion below and the sieve product bound. Even the maximum absolute row sum of their difference tends to zero.

## 3. Calculating the drift

The prime number theorem with logarithmic savings gives
$$
 \lambda_X=\int_1^2\frac{Y}{Y+\log v}\,dv+O_A(Y^{-A}).
$$
With $v$ uniform on $[1,2]$, $Y/(Y+\log v)=1-(\log v)/Y+O(Y^{-2})$ uniformly. Its variance gives
$$
 Y^2(\Lambda_X-\lambda_X^2)=
     (2\log^2 2-4\log2+2)-(2\log2-1)^2+O(Y^{-1})
      =1-2\log^2 2+O(Y^{-1}).
$$

For odd $q$ let $o_q=\operatorname{ord}_q(2)$, $o_1=1$, and put
$$
   M_q(v)=o_q^{-1}\sum_{j=1}^{o_q}e(v2^j/q),\qquad
   \mathfrak b_{2k}=\sum_{q\ {\rm odd}}
      \frac{\mu(q)^2}{\varphi(q)^2}\sum_{v\bmod q}^* |M_q(v)|^{4k}.
$$
We show $\mathbb E[\mathbf1_{\mathcal E}B(l)]\to\mathfrak b_{2k}$. For a fixed finite product over the odd primes through $H$, the local factor equals $\sum_{q\mid\prod_{2<p\le H}p}c_q(l)/\varphi(q)^2$ at every even displacement. Each band tends to uniform sampling over a period. Thus the average of $e(vh_i/q)$ tends to $|M_q(v)|^2$, and independence gives the displayed finite sum. The excluded values have probability $o(1)$ by [the count in the even moment argument](SPARSE_TAIL.md#2-even-moments-without-the-cross-counts), so they have no effect on this finite limit.

For the uniform tail, first stop the local product at $Y^2$. For nonzero $|l|\le 2k\sqrt X$ the omitted factor is $1+O_k(1/Y)$ since there are $O_k(Y)$ prime factors of $l$. Expand the positive part of the truncated product in the events $d\mid l$, with $g(d)=\prod_{p\mid d}(p-2)^{-1}$ for odd squarefree $d$. Fix all exponent positions except one. The fraction satisfying the event is $O(1/o_d+1/Y)$, also when the required residue has no representation. By [the order count](DELETION.md#2-elementary-bounds-on-the-removed-data), $\sum g(d)/o_d$ converges. The part with $1/Y$ costs $O((\log Y)/Y)$ by Mertens' product estimate. This gives uniform boundedness and a vanishing tail in the iterated limit, since terms involving a prime above $H$ have $d>H$. The constant products $\prod_{p>2}(1-(p-1)^{-2})$ converge as well. This proves the asserted limit, including convergence of the nonnegative series. The $q=1$ term equals 1. Taking the difference of the two statistics proves (1).

## 4. A finite lower bound

The [integer check](check_drift.py) retains the 830 odd squarefree denominators through $2047$ and obtains
$$
 \mathfrak b_4>1.0030886610,\qquad
       2(1-2\log^2 2)\mathfrak b_4>0.0784294403.
$$
For each such $q>1$, count the solutions to equality of two sums of four orbit elements modulo $q$, with order and repetitions. Orthogonality gives the sum over **all** numerators as $q$ times this count divided by $o_q^8$. To convert to reduced numerators subtract the already computed primitive sums at proper divisors of $q$. Indeed the orbit modulo $q$ projects uniformly onto the orbit at every divisor. At $q=1$ start with 1. All subtractions use exact rational arithmetic, with downward rounding only after division by the squared totient.

For reproducibility, if $H$ is the orbit in $[1,q-1]$, choose a power of two $B_0>o_q^8+1$. The constant digit of
$$
   \left(\sum_{a\in H} B_0^a\sum_{a'\in H} B_0^{q-a'}\right)^4
                    \pmod{B_0^q-1}
$$
is the required count. No cyclic coefficient reaches $B_0-1$, since even the sum of all counts is $o_q^8$. Reduction of the product of two residues uses $B_0^q\equiv1$ and at most one final subtraction. The script compares this with direct enumeration at small denominators. [Lean](DriftChecks.lean) checks finite algebra including the correction, log variance, quartic lower bound and cyclic reduction. It does not verify prime distribution estimates or the limits.
