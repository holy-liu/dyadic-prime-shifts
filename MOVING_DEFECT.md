# The support of a divisor correlation error for moving shifts

We give a uniform version of a localization argument of [Brice Pouly, *Critical divisor weights and the localisation of parity defects*](https://hexagonmath.org/pdf/2611.01206v1#page=1). That preprint treats the displacement 2. Here the shift may vary through nonzero even integers up to $X^{2/3}$ in absolute value. The two new ingredients used below are a [larger region for two divisor cutoffs](DIVISOR_REGION.md) and an elementary sieve bound uniform in the displacement. The improvement of the region uses [Pascadi's Corollary 4.5](https://arxiv.org/pdf/2611.34917#page=35).

## 1. Statement

Write $I=[X,2X)$, $Y=\log X$, $u_d=\log d/Y$, and use the [full local product](LOW_ARCS.md#1-separating-two-ranges) $B(h)$. Assume throughout that $0<|h|\le X^{2/3}$ and $h$ is even, so $B(h)$ is bounded below by a positive absolute constant. Define a compactly supported distribution by
$$
  T_{X,h}=\frac{Y^2}{2XB(h)}
           \sum_{n,n+h\in I}\ \sum_{d\mid n,\ e\mid n+h}
                            \mu(d)\mu(e)\,\delta_{(u_d,u_e)} .
$$
The reference distribution $T_*$ acts by $T_*(\Phi)=\partial_1\partial_2\Phi(0,0)$.

**Theorem.** From every sequence $X\to\infty$ and every sequence of allowed shifts one can extract a subsequence on which $T_{X,h}$ converges on smooth tests to $T_*+\mathcal E$, with
$$
  \boxed{\displaystyle
   \operatorname{supp}\mathcal E\subseteq
       \{(x,y)\in[1/2,1]^2: x+y\ge13/12\}.}                         \tag{1}
$$
The order and a bound for the distribution on a fixed compact neighborhood are uniform over the limits.

One consequence holds for the generalized von Mangoldt functions $\Lambda_j=\mu*(\log)^j$. There are absolute constants $C,C'>0$ such that for every integer $j\ge1$,
$$
 \boxed{\displaystyle
 \limsup_{X\to\infty}\sup_h
 \left|\frac{\sum_{n,n+h\in I}\Lambda_j(n)\Lambda_j(n+h)}
               {2XB(h)j^2Y^{2j-2}}-1\right|
         \le C(1+j)^{C'}\left(\frac{121}{576}\right)^j.}             \tag{2}
$$
Each order is fixed before taking the limit. The base $121/576$ is smaller than $36/169$ from the region in [Pouly, Corollary 3.5](https://hexagonmath.org/pdf/2611.01206v1#page=12). The polynomial loss here is deliberately loose. At $j=1$ this does **not** give a positive lower bound.

## 2. Compactness uniformly in the shift

For real $v$ put
$$
 H_v(n)=\sum_{d\mid n}\mu(d)\exp(i v u_d)
       =\prod_{p\mid n}(1-\exp(i v u_p)).
$$
There is an absolute integer $A$ such that
$$
 \frac{Y^2}{XB(h)}\sum_{n,n+h\in I}|H_v(n)H_w(n+h)|
                          \ll (1+|v|+|w|)^A .                       \tag{3}
$$
The one-site version uses $Y/X$ and one factor. Also, for fixed $v,w$, restricting the first site to integers with some prime divisor $\le X^\eta$ gives $O_{v,w}(\eta)$ in the upper limit for sufficiently small $\eta>0$. The same removal estimate holds at one site.

Here is a proof that keeps the dependence on the common prime divisors of $h$. Write $V=1+|v|+|w|$, $Z=X^{1/(1000V)}$. For primes $3\le p<Z$, the absolute local factors $g_v(p),g_w(p)$ are at most $|v|u_p,|w|u_p$, respectively. Impose the corresponding survival factors on the classes $0,-h$ modulo $p$. At a coincident class impose their product. The prime 2 can be omitted at a bounded cost. The [positive sieve on two classes](SHIFTED_SUPPORT.md#2-a-positive-sieve-with-two-kinds-of-residue-classes) bounds the small-prime average by a constant times
$$
   \prod_{3\le p<Z}(1-\nu_p/p)
                       \ll \frac{B(h)}{(1+\log Z)^2},
$$
where $\nu_p$ is the sum of the penalties, each penalty being one minus the survival factor. Indeed replacing all the small survival factors at roots by zero changes the product by a bounded ratio, since $\sum_{p<Z} V u_p/p\ll1$. At a coincident root the correction relative to two distinct roots is $(p-1)/(p-2)$, already in $B(h)$. The same bound holds in progressions of difference coprime to the sieving primes, provided the interval of the progression parameter has length at least $X^{1/3}$. One can enlarge the original interval to $I$ in applying this nonnegative majorant. If $Z<3$ use the empty product.

To pay for the other primes, let $k$ count distinct primes $\ge Z$ dividing $n(n+h)$, omitting 2. The product of their contributions is at most $4^k$. The product of the smallest $\lfloor k/5\rfloor$ of them is $\le (4X^2)^{1/5}<X^{1/2}$ for large $X$. Consequently
$$
     4^k\le4^5
       \sum_{\substack{d\mid n(n+h),\ d\le X^{1/2}\\
                 d\ {\rm squarefree},\ p\mid d\ \Rightarrow\ p\ge Z}}
                           1024^{\omega(d)} .
$$
Each $d$ gives at most $2^{\omega(d)}$ progressions, to which the preceding estimate applies. Summation of their costs uses
$$
    \prod_{Z\le p\le 2X}(1+2048/p)\ll
          (1+Y/(1+\log Z))^{2048}\ll (1+V)^{2048}.
$$
Together these estimates prove (3), with room in $A$. For the single site keep one root and use the same large-prime argument with $n$ in place of $n(n+h)$.

For removal, take $\eta<1/(1000V)$ for the fixed frequencies. If $p\le X^\eta$ divides $n$, impose this congruence in addition to $d$ and omit $p$ from the small sieve. Its actual local weight is at most $|v|u_p$ times a bounded factor. The cost relative to the preceding upper bound is $O(|v|u_p/p)$ since the omitted survival probability for odd $p$ is bounded below. This estimate also handles $p=2$ directly. The progression parameter still has length $\gg X^{1/2-\eta}$. Sum over $p$ using $\sum_{p\le X^\eta} u_p/p\ll\eta$ in the upper limit. This proves the removal assertion.

Fourier inversion of a smooth test on a fixed compact neighborhood and (3) bound $T_{X,h}$ by a fixed finite derivative seminorm there. All the supports eventually lie in that neighborhood of $[0,1]^2$. Extracting on a countable dense set in the seminorm and extending by the bound gives compactness and support in $[0,1]^2$ for the limits. Cutoffs equal to one on the neighborhood are understood for noncompact tests.

## 3. The one-coordinate restriction

We show for every smooth compactly supported $\psi$ with $\sup\operatorname{supp}\psi<1/2$ that
$$
             T_{X,h}\big(\exp(i v x)\psi(y)\big)
                          = i v\psi'(0)+o(1)                        \tag{4}
$$
for each fixed $v$. We supply details of the main term, including large prime divisors of the moving shift.

First, with $\ell=1+\log Y$,
$$
 \begin{aligned}
   \frac YX\sum_{n,n+h\in I} H_v(n)&= -i v+o(1),\\
   \sum_{(d,h)=1}\frac{\mu(d)}{\varphi(d)}\psi(u_d)
          &=-\frac{2B(h)}Y\psi'(0)+O_\psi(\ell^{O(1)}/Y^2).          \tag{5}
 \end{aligned}
$$
For the first line one may remove the boundary at cost $o(1)$ by $|H_v|\le\tau$. For $d\le X/Y^4$ replace the count of multiples in $I$ by $X/d$ at total cost $O(Y^{-3})$ after normalization. Above this point switch the order, fixing the cofactor $\le 2Y^4$ and summing $\mu(d)\exp(i v u_d)$ on long initial intervals by the prime number theorem for Möbius and partial summation. This gives arbitrary logarithmic savings. The remaining harmonic sum follows from
$$
 \sum_{r\ge1}\frac{\mu(r)}r\,\phi(u_r)
            =-\frac{\phi'(0)}Y+O_\phi(Y^{-2})                       \tag{6}
$$
for smooth compactly supported $\phi$. One may insert a cutoff equal to one through $u_r=1$ for the first line, with the tail from $X/Y^4$ negligible by the same prime number theorem. For (6) the partial sums of $\mu(r)/r$ are $O_A((1+\log r)^{-A})$, and the first logarithmic moment is $-1$ by the derivative at 1 of $1/\zeta$. Apply partial summation to the Taylor remainder, whose derivative in $\log r$ is $O_\phi((\log r)/Y^2)$.

For the second line of (5) divide the Dirichlet series of the coefficients by $1/\zeta(1+z)$. The resulting local factors are
$$
    \frac{1-\mathbf1_{p\nmid h}p^{-z}/(p-1)}{1-p^{-1-z}}.
$$
Their product at zero is $2B(h)$. The absolute coefficients of the quotient have each fixed logarithmic moment $\ll\ell^{O(1)}$ by the proof of [the local bounds (3)](TRUNCATED_LAW.md#2-the-local-factor). Apply (6) to the shifted tests $\phi(y)=\psi(y+u_j)$ in the convolution and replace $\psi'(u_j)$ by $\psi'(0)$ at cost $O_\psi(u_j)$. This proves (5).

Now retain in $H_v(n)$ only squarefree $n$ with least prime factor $\ge X^\eta$ for fixed small $\eta$. By §2, on the first line of (5) and in (4) the resulting losses tend to zero in the iterated limit $X\to\infty$, $\eta\downarrow0$. In (4) use Fourier inversion of $\psi$, first truncating the integral by (3), then applying removal at fixed frequencies. Repeated factors above the cutoff cost $o_\eta(1)$ since the count is $O(X^{1-\eta}+\sqrt X)$ and the absolute divisor sums per integer are $X^{o(1)}$.

Choose $0<\theta<1/2$ strictly above the upper endpoint of the support of $\psi$. The retained sequence on $I$ satisfies the maximal Bombieri–Vinogradov estimate through $X^\theta$ with arbitrary logarithmic savings. Indeed it is a sum of products of $k\le 2/\eta$ primes, with bounded symmetric weight $\prod_i(1-\exp(i v u_{p_i}))$. For $k=1$ use [maximal Bombieri–Vinogradov, Theorem B](https://arxiv.org/pdf/1803.01689#page=3) and partial summation. For $k\ge2$ the [fixed-layer proof](RANK_PROJECTION.md#2-a-fixed-number-of-large-prime-factors) applies verbatim with this Lipschitz weight, dividing the ordered sum by $k!$. Its argument for products uses no parity condition on $k$. In particular the progression estimate includes the interval intersection with $I-h$.

Expand the test on $n+h$ into its divisors $d\le X^\theta$. If $(d,h)>1$ then a prime factor of $h$ at least $X^\eta$ divides $n$. All such $n$ number $O(Y X^{1-\eta})$ and their total contribution is negligible by the divisor bound. In a unit class the progression estimate replaces the restricted sum by its coprime total divided by $\varphi(d)$. Replacing this total by the unrestricted retained total again costs at most $O_\eta(Y X^{1-\eta})$ per $d$ **before** division, with $\sum_{d\le X^\theta}1/\varphi(d)\ll Y$. Apply (5) and then remove the cutoff. This proves (4). By Fourier inversion in $v$ and (3) the same statement holds for arbitrary smooth compact tests in the first coordinate with the corresponding derivative at zero. Interchanging the two sites changes only the sign of $h$. Thus every limiting error is supported in $[1/2,1]^2$.

## 4. The sloping boundary

Suppose now $x,y\ge1/2$ and $x+y<13/12$. Both coordinates are strictly below $7/12$. Choose a small rectangle around the point with upper endpoints satisfying the [two-cutoff hypotheses](DIVISOR_REGION.md#1-result), disjoint from the axes. For a smooth product test $\phi(u_d)\psi(u_e)$ supported there, partial summation in (1) of that note reduces $T_{X,h}$ to the corresponding period mean with error $o(1)$.

The mean, even after the normalization by $Y^2/(2B(h))$, tends to zero. Indeed convolve with the coefficients $b_h(i,j)$ of [the local factorization](TRUNCATED_LAW.md#2-the-local-factor). Terms with either $i$ or $j$ exceeding $X^\epsilon$ are negligible by the first bound of (3) there, for any fixed $\epsilon>0$. For smaller $i,j$ choose $\epsilon$ less than half the smaller lower endpoint of the rectangle. Then the $\mu(r)/r$ sums have smooth tests supported on $r$ above a fixed positive power of $X$ and have arbitrary logarithmic savings. This proves vanishing on product tests. Fourier expansion with compact cutoffs in the two coordinates gives density of their finite sums in any fixed derivative seminorm on smaller rectangles. It follows that the entire open portion is excluded. Together with §3 this proves (1).

## 5. An application to high orders

At a fixed order $j$, the defining divisor expansion of $\Lambda_j(n)/Y^j$ uses $(\log n/Y-u_d)^j$. Replacing $\log n/Y$ and $\log(n+h)/Y$ by 1 costs $o(1)$ in the normalized two-site mean. Expand the polynomials first. Each error has a coefficient $O_j(1/Y)$ multiplying products of fixed smooth divisor tests whose normalized **absolute** pair mean is bounded by Fourier inversion and (3). Thus the error in (2) on a convergent subsequence has limiting value in absolute terms
$$
           j^{-2}\left|\langle\mathcal E,(1-x)^j(1-y)^j\rangle\right|.
$$
On (1), $(1-x)(1-y)\le (11/24)^2=121/576$. Insert a smooth cutoff equal to one in a neighborhood of the support and vanishing beyond distance $O(1/j)$ from the region. For example mollify the indicator of the $2/j$ neighborhood at radius $1/(2j)$. Each fixed derivative costs at most a fixed power of $1+j$. On the enlarged region the product of the absolute values is at most $121/576+O(1/j)$. For a derivative of order at most $k$ in either variable and $j\ge k$, keep $j-k$ copies of this product and bound the remaining factors and the derivative coefficients by a polynomial in $1+j$. The uniform finite-order bound of §2 proves (2), increasing the constant to cover bounded $j$. A sequence approaching the supremum admits the same extraction, which supplies uniformity in $h$.

The [Lean checks](RegionChecks.lean) cover the region arithmetic and the product maximum. The spectral estimate, progression bounds, compactness and fixed-order argument are written proofs.
