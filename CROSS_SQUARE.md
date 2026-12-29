# A square of the cross-band average

A deficit in the cross-band prime count forces an excess in a second statistic on sums of four signed powers. The bound below includes a strict contribution from [the eight-factor obstruction](EIGHT_BLOCKS.md). We remove all prime-pair counts at the prescribed cross-band differences from the second statistic.

## 1. Test on the original two bands

Use the [original split](README.md#the-question), $I=[X,2X)$, $Y=\log X$, $J=L-K$ and
$$
 \mathcal D_\times=\{\pm(2^j-2^i)\mid1\le i\le K<j\le L\}.
$$
Here $h,h'$ are independently uniform on $\mathcal D_\times$. Define
$$
 \begin{aligned}
 \lambda_X&=\frac YX\#(I\cap\mathbb P),\qquad
 \beta_X=\mathbb E B(h),\qquad P=\mathbb E m_F(h),\\
 \mathcal T_X&=2Y\,\mathbb E\left[
        \mathbf1_{h-h'\notin\{0\}\cup\mathcal D_\times}
        \left(m_F(h-h')-\lambda_X^2B(h-h')\right)\right].
 \end{aligned}
$$
Read excluded terms as zero without evaluating $B(0)$. The [pair normalization](CRITICAL_WINDOW.md#1-statement-and-limitation) is $m_F(l)=Y^2/(2X)$ times the number of prime pairs at displacement $l$ in $I$, and $B$ is the [full local product](FOURTH.md#1-a-sufficient-estimate). This test retains within-band differences. Its signs and the set of deleted terms differ from [the signed fourth moment](FOURTH.md).

**Theorem.** On any sequence on which $P\to0$,
$$
                    \boxed{\liminf\mathcal T_X>11.155633.}           \tag{1}
$$
Consequently an upper limit at most $11.155633$ would imply $\liminf P>0$. More generally, if $1-P/\beta_X\to z$, then
$$
       \liminf_X \frac{\mathcal T_X+4\log^2 2}{4\beta_X^2}
                                   \ \ge\ 2z^2+\Gamma(z) ,          \tag{2}
$$
where $\Gamma$ is given by [the simplex integral](EIGHT_BLOCKS.md#1-a-one-sided-constraint-for-prime-fibers). These statements are lower estimates. We do not have the required upper estimate.

## 2. Removing both Ramanujan ranges

Let $Z_0,Z$ be the [lower and upper Ramanujan sums](PRIME_FIBERS.md#3-two-ramanujan-ranges). Put
$$
                      G_*=F-\lambda_X Z_0-Z.
$$
Then $\|\omega_{G_*}\|=1/2+o(1)$, where $d\omega_H=4|\widehat H|^2d\xi/(XY)$. Indeed this is known for $F-Z$ from [the half-Gaussian calculation](RESIDUAL.md#2-half-of-the-gaussian-law), and $\|\omega_{Z_0}\|=O(Y^{-1/2})$ by the same diagonal sum. At every nonzero even $|l|\le4\sqrt X$, for any fixed $A>0$,
$$
             m_{G_*}(l)=m_F(l)-\lambda_X^2B(l)+O_A(Y^{-A}).          \tag{3}
$$
For clarity, in the cited calculation the mixed coefficients of $F$ with $Z$ and the coefficients of $Z$ against itself are negligible at those frequencies. The same complete-period argument for $Z,Z_0$ gives zero main term because the reduced fractions have disjoint denominator ranges. For $Z_0,Z_0$ it gives $B(l)$ up to an arbitrary logarithmic saving by the absolute tail estimate there. For $F,Z_0$ it gives $\lambda_X B(l)$ up to the same error, by maximal Bombieri–Vinogradov on the overlap, replacing its prime count by the full count at cost $O(Y|l|/X)$ before the local factor. Both orientations work. This proves (3). The exact $\lambda_X$ in the subtraction avoids a first-order error after multiplication by $Y$.

Let $M(n)=\mathbb E_h G_*(n+h)$ and $t=Y\Re(a\bar d)$ for [the two band phases](CLIPPING.md#1-notation). By Parseval
$$
      \frac{4Y}{X}\sum_n |M(n)|^2=\int t^2\,d\omega_{G_*}
                                    =2Y\,\mathbb E m_{G_*}(h-h').    \tag{4}
$$
There are $2KJ$ distinct shifts by the 2-adic valuation. The event $h=h'$ contributes $Y^2\|\omega_{G_*}\|/(2KJ)=4\log^2 2+o(1)$ to the right side.

Among tuples with $h-h'\in\mathcal D_\times$ there is no cancellation of equal powers across opposite signs. Such a cancellation would leave a difference from within a single band, or zero. For any fixed target the [count by groups of signed powers](DELETION.md#3-counting-signed-powers) with no such cancellation gives $O(1)$ tuples unless a zero group uses at least three of the four positions. In that case the target is a signed power of two and has $O(L)$ tuples. There are $O(L^2)$ targets in all and only $O(L)$ signed powers. Thus at most $O(L^2)$ tuples are deleted here. Each nonzero coefficient $m_{G_*}$ is $O(1+\log Y)$ by (3) and [the uniform sieve bound](DELETION.md#2-elementary-bounds-on-the-removed-data). After the normalization these deletions cost $o(1)$. We have proved
$$
                  \frac{4Y}{X}\sum_n |M(n)|^2
                          =\mathcal T_X+4\log^2 2+o(1).             \tag{5}
$$

## 3. Prime and composite contributions

At the primes, using the mixed estimates in §2,
$$
             \frac YX\sum_{p\in I\cap\mathbb P} M(p)
                          =P-\lambda_X^2\beta_X+o(1).
$$
Consequently their contribution to $(Y/X)\sum |M|^2$ is at least $(P-\lambda_X^2\beta_X+o(1))^2/\lambda_X$ by Cauchy–Schwarz.

For each fixed $\epsilon$, on the disjoint [prime fibers](PRIME_FIBERS.md#1-prime-fibers) we have
$$
          \sum_d w_d\left|A_d M(0)/\beta_X-\Pi_d\right|^2=o_\epsilon(1),
 \qquad \Pi_d=\mathbb E_h A_d F(h)/\beta_X-1 .
$$
This follows from [the two Ramanujan estimates](PRIME_FIBERS.md#3-two-ramanujan-ranges) by convexity, $\beta_X\gg1$, $\sum w_d\ll_\epsilon1$ and $\lambda_X=1+o(1)$. Also $\Pi_d\ll_\epsilon1$ in absolute value by the two-class sieve. Cauchy–Schwarz on each fiber gives
$$
      \frac{Y}{X\beta_X^2}\sum_n |M(n)|^2
         \ge \frac{(P/\beta_X-\lambda_X^2)^2}{\lambda_X}
                             +\sum_d w_d\Pi_d^2-o_\epsilon(1).
$$
First take the lower limit in $X$ and then in $\epsilon\downarrow0$. Equations (5) and [the strict gap](EIGHT_BLOCKS.md#1-a-one-sided-constraint-for-prime-fibers) give (2).

Finally $\liminf\beta_X\ge\beta_W>1.2784733159593$ for $W=\prod_{p\le50000}p$, with the [finite period check](check_clipping.py). Here is the comparison with the complete product. Restrict first to primes $2<p\le H$ in $B(h)$. The limiting mean of this finite product is its periodic average, since the difference of the two exponents is asymptotically uniform modulo every fixed period. In its positive divisor expansion the term requiring $d\mid h$ has frequency $1/\operatorname{ord}_d(2)$, with order 1 for $d=1$. Adjoining another odd prime $p$ multiplies the average by at least
$$
 \frac{p(p-2)}{(p-1)^2}
    \left(1+\frac1{(p-2)\operatorname{ord}_p(2)}\right)\ \ge\ 1,
$$
since the order at $dp$ is at most the product of the two orders and $\operatorname{ord}_p(2)\le p-1$. The remaining primes in the full product cost at worst the factor $\prod_{p>H}(1-1/(p-1)^2)\to1$. Letting $H\to\infty$ proves the comparison. With $z=1$ in (2), [the rational check](check_fibers.py) gives
$$
         4(1.2784733159593)^2(2.0002284)-4\log^2 2>11.155633.
$$
This proves (1).
