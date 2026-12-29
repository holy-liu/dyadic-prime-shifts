# Squares of short divisor profiles with a prescribed prime factor

[Testing against shifted roughness and large factor counts](SHIFTED_TESTS.md) requires distribution of a square, including after a small prime factor has been specified. We prove both the progression and the ordinary weighted estimates here.

## 1. Estimates

Use $I=[X,2X)$, $Y=\log X$, $\ell=1+\log Y$, $R(n)=n/\varphi(n)$ for $n\ge1$, $\alpha=1.01$. Put

$$
 J(n)=\frac Y2\mathbf1_{n\in I,\ n\ {\rm odd}}
      \sum_{d\parallel n}(-1)^{\omega(d)}
                      \int_{\log d/\log n}^{1/2} f(t)\,dt .
$$

Integrals with lower limit at least $1/2$ are zero. We take $\frac12 Y^{-50/51}\le\delta\le1/4$. Let $f$ be continuous and piecewise linear on $[0,1/2]$, supported on an interval of length at most $4\delta$, with

$$
 \sup|f|+\operatorname{Var} f\le C,\qquad
 \sup|f'|+\operatorname{Var}f'\le C/\delta.
$$

A **gap** means that $f$ vanishes on $[1/2-\delta,1/2]$. Take the following $U,u$ in [the testing lemma](SHIFTED_TESTS.md#1-the-two-sides-of-the-estimate), with $H=\log(1/\delta)$.

| $U$ | $u$ | Condition |
| --- | --- | --- |
| $F^2$ | $1$ | $F=(Y/2)\mathbf1_{I\cap\mathbb P}$ |
| $J^2$ | $\delta$ | gap |
| $J^2$ | $\delta(1+H)$ | no gap needed if $\ell\ll 1+H$ |
| $J^2\displaystyle\sum_{p\mid n,\ p<X^b}(\delta Y/\log p)^\alpha$ | $\delta (b/\delta)^{2-\alpha}$ | gap, $1/(4Y)\le b\le\min(\delta/100,10^{-5})$ |

Here $p$ denotes primes. In each row

$$
        \frac1X\sum_n U(n)R(n)\ll_C Yu,\qquad
                      [U,W]_h\ll_C R(h)u w                        \tag{1}
$$

for every test $W,w$ there. For the last row we will discard a set of negligible total weight before using distribution. The ordinary bound there also gives a stronger estimate without the factor $R$ on sums of $J^2$ on the small-prime event by dividing through by $(\delta/b)^\alpha$.

## 2. Weighted ordinary moments

The prime row follows by the prime number theorem and maximal Bombieri–Vinogradov. Without a gap and with $\ell\ll 1+H$, use the trivial bound $R(n)\ll\ell$ and the [ordinary estimate for a strip, (2)](THIN_STRIPS.md#2-ordinary-mean-square-and-small-prime-factors). This uses the width estimate for an interval of length at most $4\delta$ and the compatible-divisor discrepancy, both independent of its location.

For the two estimates with a gap use
$R(n)=\sum_{d\mid n}\mu(d)^2/\varphi(d)$. On actual integers truncate at $d\le X^{\delta/100}$. The discarded part is bounded by
$O(\ell X^{-\delta/100}\tau(n))$ on $I$. Since $\delta Y\ge Y^{1/51}/2$ and the factors in the table are bounded by fixed powers of $Y$ and $\tau(n)$, this costs $O_M(Y^{-M})$ after normalization for every fixed $M$ by divisor moments.

Freeze the profile at $y\in I$ as in [the complete-period calculation](SMOOTH_END.md#2-a-complete-period-bound-including-pinned-prime-powers). In the complete average the truncated sum for $R(n)$ on odd integers is bounded by $\prod_{3\le p\le 2X,\ p\mid n}(1-1/p)^{-1}$ over odd primes. From [the width saving](FINITE_PAIRS.md#2-a-width-saving-in-the-conditional-norm), valid down to our lower limit by [the uniformity argument](THIN_STRIPS.md#2-ordinary-mean-square-and-small-prime-factors), the weighted complete square is $O_C(\delta Y)$. With the further restriction $p\mid n$ for an odd prime $p<X^b$ the bound is

$$
                  \ll_C \frac{\delta Y}{p}
                           \left(\frac{\log p}{\delta Y}\right)^2 .
$$

Indeed the profile difference after pinning a full block $p^j$ has size in supremum plus variation $\ll_C j\log p/(\delta Y)$. When the translation exceeds $\delta$, bound each translate separately. The geometric weights of the prescribed valuations sum with $j^2$ at cost $O(1/p)$. Thus the final row costs at most a constant times

$$
        \delta Y\sum_{p<X^b}\frac1p
                        \left(\frac{\log p}{\delta Y}\right)^{2-\alpha}
                  \ll \delta Y(b/\delta)^{2-\alpha}.
$$

Use partial summation for the last inequality. All these complete estimates hold for the truncated sum defining $R(n)$ by positivity. For each $y$, the truncated product of indicators depends on finitely many prime valuations.

Return to integers by [rounding with a gap](SMOOTH_END.md#4-the-integer-interval-with-space-below-the-cutoff). The two copies of $J$ have at most $O(X^{1/2-\delta}Y)$ divisibility tests each, with coefficient variation $O_C(Y)$ for each copy on $I$. The extra divisor in $R$ costs at most $X^{\delta/100}$ choices and the pinned prime at most $X^b$. Intersections are single residue classes or empty. The normalized rounding cost is $\ll_C X^{-2\delta+\delta/100+b}Y^{O(1)}$, negligible. This proves the ordinary part of (1).

## 3. A prime-power selection in the distribution estimate

We need the following extension of [the product theorem for unitary sums](UNITARY_MOMENTS.md#1-a-maximal-estimate). Allow one additional factor

$$
                  \sum_{\substack{v\parallel n,\ v\le X^{1/100}\\
                                      v\ {\rm prime\ power}}} c_v,
                    \qquad |c_v|\le Y^{C_1},                      \tag{2}
$$

where $C_1$ is fixed and a prime power has positive exponent. The same bound holds after increasing the logarithmic loss in the modulus range in terms of $C_1$.

Here are all the changes to the proof. Treat $v$ as one more divisor in the split at $Y^L$. If all chosen divisors are small, use the same rounding, now paying $Y^{C_1}$. Otherwise use the [membership pattern for the full prime powers](UNITARY_MOMENTS.md#3-separating-the-full-prime-powers), including the additional index. Precisely one coordinate belonging to the new divisor is its one full block $v$. All other coordinates belonging to that divisor are 1. Split into these finitely many possibilities, place $c_v$ and the prime-power condition on the selected coordinate and keep the other indicated coordinates fixed at 1. This is an exact expansion on the pairwise coprime tuples.

As before remove pairwise coprimality by truncated Möbius sums. Extend the selected-coordinate coefficient by the same rule on the new tuples. The square-divisibility error is bounded by the old proof with an extra factor $Y^{C_1}$. For small primitive conductors use a long coordinate **outside** the selected divisor. There is one of dyadic size at least $X^{0.99/m}/2$, where $m$ is the number of coordinates, since the product outside is $n/v\ge X^{0.99}$. The available coefficients on that coordinate are still the unsigned one and $(-1)^{\omega}$, with a prescribed multiple as before. The [small-conductor argument](UNITARY_MOMENTS.md#4-small-primitive-conductors) applies unchanged. For large conductors group by a large divisor and its complement, which also works if the large divisor chosen is $v$ itself. The prime-power restriction is on a single coordinate and the two coefficient norms together cost at most an extra $Y^{C_1}$. The [large-sieve proof](UNITARY_MOMENTS.md#5-large-primitive-conductors) now gives the asserted extension.

## 4. The moving endpoints in the profile

Apply the product theorem with two divisor intervals below $\sqrt{2X}$, both with sign, with or without (2). The odd parity restriction is absorbed by lifting unit classes to twice the modulus for odd moduli. To justify the dependence on $n$ of the coefficient of $d\parallel n$, write it as

$$
     A_d(X)+\int_X^{2X}\mathbf1_{y\le n}
                       \frac{Y\log d}{2(\log y)^2}
                              f(\log d/\log y)\,\frac{dy}{y},
 \qquad
     A_d(X)=\frac Y2\int_{\log d/\log X}^{1/2} f(t)\,dt .
$$

Use zero extension of $f$ above the cutoff. The formula follows by absolute continuity, including when $A_d(X)=0$ and $d^2$ is in the interval. For each $y$ the coefficient inside the integral has bounded supremum and total variation in $d$, and the initial coefficient costs $O_C(Y)$ in these norms. Thus each is a linear combination of interval indicators of the corresponding total absolute cost by finite partial summation. The extra conditions on $n$ only shorten its interval. Applying the product estimate inside both integrals and paying $O_C(Y^2)$ gives the second hypothesis of [the testing lemma](SHIFTED_TESTS.md#1-the-two-sides-of-the-estimate) at range $X^{1/20}$ with any fixed logarithmic saving.

For the last row of the table choose $c_{p^j}=(\delta Y/\log p)^\alpha$ for $p<X^b$ and zero elsewhere. The cutoff in (2) can lose only integers divisible by a power $p^j>X^{1/100}$ with $j\ge2$. There are $O(YX^{1-1/200})$ such integers in $I$ by summing over the exponents and bounding the sum of $p^{-j}$ above the threshold. Their contribution to the ordinary mean and to $[U,W]_h$ is negligible by the divisor bound and $0\le W\le1$. The retained weight is nonnegative and bounded above by the weight of the table. We can use the proved ordinary estimate for it in the testing lemma. This proves (1) in every case.
