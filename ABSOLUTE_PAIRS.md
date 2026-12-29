# Absolute truncation at each prescribed displacement

[The uniform comparison](CRITICAL_WINDOW.md) transfers a two-prime count at one displacement to a signed sequence on composites. Here we bound the omitted products in **absolute value** when that sequence is cut down to finitely many even layers. The bound holds at every nonzero displacement and has the local arithmetic factor to the first power. It also improves the decay rate in [the band-averaged truncation](EVEN_TAIL.md).

## 1. The result

Write $I=[X,2X)$, $Y=\log X$, $\ell=1+\log Y$, $R(h)=|h|/\varphi(|h|)$ for $h\ne0$. Use the prime weight $F=(Y/2)\mathbf1_{I\cap\mathbb P}$ and the signed composite weight

$$
 V(n)=\mathbf1_{n\in I,\ n\ {\rm odd},\ \omega(n)\ {\rm even}}
         \frac Y{\log n}\sum_{d\parallel n}(-1)^{\omega(d)}
                                 \left(\log\frac{\sqrt n}d\right)_+ .
$$

Here $\omega$ counts distinct prime divisors and $d\parallel n$ means $d\mid n$ and $(d,n/d)=1$. Extend by zero. Let $P^-$ be the least prime divisor. For an integer $r\ge2$ put $a_r=e^{-9r/25}$ and consider either

$$
 W_r=V\mathbf1_{\omega\le r}
 \qquad\text{or}\qquad
 W_r=V\mathbf1_{\omega\le r,\ P^-\ge X^{a_r},\ {\rm squarefree}} .
$$

In the second case the retained integers are products of at most $r$ distinct primes with every factor at least a fixed power of $X$ for fixed $r$. Write $A=F+|V|$, $D_r=|V-W_r|$, $a=\max(a_r,\ell^2/Y)$ and $\beta=25/2551$. In this note $D_r$ denotes an absolute error. It is unrelated to a last-draw weight.

**Theorem.** Uniformly for $0<|h|\le X$ and $r\ge2$,

$$
 \boxed{\begin{aligned}
    \frac1X\sum_n A(n)A(n+h)&\ll R(h),\\
    \frac1X\sum_n D_r(n)A(n+h)&\ll R(h)a^\beta,\\
    \frac1X\sum_n D_r(n)D_r(n+h)&\ll R(h)a^{2\beta}.
 \end{aligned}}                                                     \tag{1}
$$

For zero displacement we have, separately,

$$
                \frac1X\sum_n A(n)^2\ll Y,\qquad
                \frac1X\sum_n D_r(n)^2\ll Y a^{1/5}.               \tag{2}
$$

All constants are absolute. We also obtain the same bounds with $D_r$ replaced by the absolute weight discarded by imposing only a least-prime cutoff $X^a$, for any $\ell^2/Y\le a\le1$. The variable $a$ in that case need not come from an integer rank.

For $m_{H,K}(h)=(2/X)\sum_n H(n)K(n+h)$ and $m_H=m_{H,H}$ this implies

$$
 \boxed{\displaystyle
 \limsup_{X\to\infty}\ \sup_h
  \frac{|m_{W_r}(h)-m_F(h)|+
        |m_{F,W_r}(h)+m_F(h)-2B(h)|}{B(h)}
                        \ll e^{-9r/2551}.}                         \tag{3}
$$

Here the supremum is over even $0<|h|\le X^{1-\epsilon}$ for fixed $0<\epsilon<1$, and $B(h)$ is [the full local product](FINITE_PAIRS.md#1-results), comparable to $R(h)$. To see (3), first replace $W_r$ by $V$ using (1) in both orientations. Then use [the two individual identities](CRITICAL_WINDOW.md#1-statement-and-limitation) and $\alpha_X\to1$. We take $X$ to infinity first. The constants do not give a numerical guarantee at $r=6$ or $10$.

In particular, at each even shift large simultaneous deficits in prime and signed composite self-correlations would require a large **mixed** correlation in both directions. Nothing here excludes those deficits. The fixed-split problem is still open in this work.

## 2. Pairing positive majorants

Use $[U,W]_h=X^{-1}\sum_n U(n)W(n+h)$. We write
$L_c=\log(1/c)$ for $0<c<1$. All functions are restricted to $I$. Define

$$
 \begin{aligned}
   S_c&=\min(1,\log P^-(n)/(cY))^{1.01},\\
   B_c&=\mathbf1_{P^-(n)\ge X^c},\qquad
   B_{c,K}=B_c\,\mathbf1_{\omega(n)>K}.
 \end{aligned}
$$

These are the three [tests with costs $w$](SHIFTED_TESTS.md#1-the-two-sides-of-the-estimate). The symbol $B_c$ is separate from the local product $B(h)$. For any piece $T$ choose a square majorant $U_T$ and a test $W_T$ from the tables with costs $u_T,w_T$ such that $|T|^2\le U_T W_T$. For every two such choices we will have

$$
             [U_T,W_{T'}]_h\ll R(h) u_T w_{T'}
$$

by [the profile estimates](PROFILE_SQUARES.md#1-estimates) and [the direct estimate for two nearby divisors](SHIFTED_TESTS.md#5-direct-test-for-two-nearby-divisors). Positive constant multiples of a majorant scale its cost by the same factor. By Cauchy–Schwarz,

$$
 \begin{aligned}
  [|T|,|T'|]_h
   &\le [U_T,W_{T'}]_h^{1/2}[U_{T'},W_T]_{-h}^{1/2}\\
   &\ll R(h)\sqrt{u_T w_T}\sqrt{u_{T'} w_{T'}} .                   \tag{4}
 \end{aligned}
$$

Thus we may add the numbers $\sqrt{u_T w_T}$ when bounding a sum of absolute values. This use of two different tests avoids losing the width of the narrower of two strips. For $F$ use $F^2$ and $B_{10^{-5}}$, at bounded cost.

## 3. The strips and small prime factors

Use the dyadic profiles of [the earlier truncation](EVEN_TAIL.md#2-summing-the-strips), with a different final width. Put

$$
             d_0=1.0204=2551/2500,\qquad
       \tfrac12Y^{-1/d_0}<\rho\le Y^{-1/d_0},
$$

with $\rho$ dyadic. Explicitly, let $\chi$ be 0 through 1, linear from 1 to 2, and 1 thereafter. With $v=1/2-t$ on $[0,1/2]$, take
$f_\delta=2(\chi(v/\delta)-\chi(v/(2\delta)))$ for the dyadic widths from $1/4$ down to $2\rho$, and $f_\rho=2(1-\chi(v/(2\rho)))$. These sum to 2. Use $J_\delta$ for the profile sum of [the square estimates](PROFILE_SQUARES.md#1-estimates), and $H_\delta$ for its restriction to even $\omega(n)$. Then $V=\sum_\delta H_\delta$. Every piece except the final one has a gap of size $\delta$. We have $\delta\ge Y^{-50/51}/2$ and $\delta^{d_0}Y\ge1/4$.

Fix $c_*=10^{-5}$. For any piece with a gap and
$1/(4Y)\le b\le c_*\delta$ first restrict to $P^-(n)<X^b$. Use

$$
 U_T=J_\delta^2\sum_{\substack{p\mid n\\p<X^b}}
                         (\delta Y/\log p)^{1.01},\qquad
 W_T=S_{c_*\delta}.
$$

The least prime alone pays for $1/W_T$ on the restriction. The product of the two costs gives

$$
                   \sqrt{u_Tw_T}\ll (b/\delta)^{0.495}.             \tag{5}
$$

For this range of $b$ the test has $c_*\delta Y\ge1/4$. The unrestricted part on $P^-(n)\ge X^{c_*\delta}$ costs $O(1)$ by $J_\delta^2$ and $B_{c_*\delta}$. Together with (5) at $b=c_*\delta$ this suffices for the finitely many widths above any fixed small threshold.

## 4. Small widths

For sufficiently small $\delta$ put $b=\delta^{d_0}$, $H=\log(1/\delta)$. We can take the fixed threshold so small that $b\le c_*\delta$ and that the third row of the test table applies. On $P^-<X^b$ the cost in (5) is $O(\delta^{0.0204\cdot0.495})=O(\delta^{1/100})$. At the final width $bY\le1$, hence $X^b\le e<3$ and this restriction is empty on odd integers. It remains to treat $P^-\ge X^b$.

**At most $1.325 H$ blocks.** Let $M(n)$ count unitary divisors with $|\log d/\log n-1/2|\le4\delta$. By [complementation on even layers](THIN_STRIPS.md#3-when-an-even-weight-is-nonzero),

$$
                     |H_\delta(n)|\ll\delta Y M(n).
$$

For this piece take $W_T=B_b$ and
$U_T=C(\delta Y)^2\,2^{1.325H}B_b\,2^{-\omega(n)}M(n)^2$
for an absolute constant $C$. By [the direct estimate (5)](SHIFTED_TESTS.md#5-direct-test-for-two-nearby-divisors) the costs satisfy

$$
      u_T w_T\ll \delta^{4-3d_0-1.325\log 2}(1+H)^2
                   \ll \delta^{0.02}.                             \tag{6}
$$

The first exponent exceeds $0.02037$, so it absorbs the logarithmic factor.

**More than $1.325 H$ blocks.** Take $U_T=J_\delta^2$ and $W_T=B_{b,1.325H}$ with $z=1.3$. Even at the final width the cost of $U_T$ is at most $\delta(1+H)$ up to an absolute constant since $\ell\ll 1+H$ there. The possible loss of $0.0009\log(1/b)$ in the threshold of the test is less than $0.001H$. Thus

$$
     u_T w_T\ll (1+H)\delta^{1-d_0(1.3+0.0001)+1.324\log(1.3)}
                      \ll\delta^{0.02}.                            \tag{7}
$$

Here the exponent exceeds $0.02074$. The gain in (6) is on the square side of (4). In (7) it is on the test side. This accounts for all pairings between the two cases.

Consequently each strip has total cost $O(\delta^{1/100})$, enlarging the constant for the finitely many large widths. Summing and using (4) proves the first line of (1).

## 5. Truncating in the number and size of the factors

Take any $\ell^2/Y\le a\le1$. We can assume $a$ sufficiently small, since otherwise the bound just proved suffices. Put $\eta=a^{1/d_0}$. This is larger than $\rho$. All widths $\delta\le\eta$ together cost $O(\eta^{1/100})$ even on an arbitrary subset. For $\delta>\eta$ we have $a/\delta\le a^{1-1/d_0}\le c_*$ for sufficiently small $a$. On $P^-<X^a$ use (5) with $b=a$. The total is

$$
       \ll \eta^{1/100}+(a/\eta)^{0.495}
          \ll a^{25/2551}.                                        \tag{8}
$$

This proves the assertion about a least-prime cutoff for (1).

Now use $a=\max(e^{-9r/25},\ell^2/Y)$ so $r\ge(25/9)L_a$. On the remaining rough integers with $\omega(n)>r$ take the same test $B_{a,(25/9)L_a}$ at every width with $z=8/3$. Its cost satisfies

$$
           w=a^{(25/9-0.0009)\log(8/3)-8/3-0.0001}\le a^{0.056}.
$$

Use $U_T=J_\delta^2$ on each strip. The sum of the square roots of the $u_T$ is bounded, giving aggregate cost $O(a^{0.028})$. This handles the discarded high ranks using the signed squares throughout.

For squarefreeness the remaining exceptions have $p^2\mid n$ with $p\ge X^a$. Their normalized count is $O(X^{-a})=O(\exp(-\ell^2))$. All original weights are bounded by $O(Y\tau(n))$, so Cauchy–Schwarz with fixed divisor moments makes their contribution to (1) and (2) smaller than any power of $1/Y$, also after translation. Taking a stricter cutoff $a\ge a_r$ throughout has only enlarged the bound for the omitted part. This completes (1) for either definition of $W_r$.

## 6. Zero displacement

Write $\|g\|_2^2=X^{-1}\sum_n|g(n)|^2$. We use the ordinary strip bound $\|J_\delta\|_2^2\ll\delta Y$ from [the width argument](THIN_STRIPS.md#2-ordinary-mean-square-and-small-prime-factors), including the final strip. Summing square roots proves $\|V\|_2^2\ll Y$. The prime case follows from the prime number theorem.

Set $b=a^{1/5}$. For $P^-<X^b$, include all widths up to $b/c_*$ at a total cost $O(\sqrt{Y b})$ in this norm by geometric summation. For larger widths use the last row of [the ordinary profile estimates](PROFILE_SQUARES.md#1-estimates), dividing out $(\delta/b)^{1.01}$ from the prime-factor weight. The resulting squared norm is $O(\delta Y (b/\delta)^2)$ per strip, so the sum of norms again costs $O(\sqrt{Yb})$. This covers the discarded small primes, since $b\ge a$.

For the remaining rank error on $P^-\ge X^b$ use $|V|\le Y 2^{\omega(n)}$ and $4^{\omega(n)}\le 4^{-r}16^{\omega(n)}$ when $\omega(n)>r$. By [the one-position rough moment (1)](ROUGH_MOMENTS.md#1-a-joint-estimate), with $\epsilon=0.001$, the squared norm is at most a constant times

$$
       Y4^{-r}b^{-16.001}
           \le Y a^{(25/9)\log4-16.001/5}
           \le Y a^{1/5}.
$$

This estimate needs only sufficiently small $a$, as above. Together with the preceding squarefree estimate this proves (2).

## 7. Return to the band averages and clipped vector

With the notation of [the transfer of the tests](EVEN_TAIL.md#4-transport-of-the-tests) this proves, **uniformly in the rank**, for $N=N_5$ or $N=N_D^*$ with $D\ge0$,

$$
 \begin{aligned}
     |P(V)-P(W_r)|+|N(V)-N(W_r)|&\ll a^{25/2551},\\
     \|\mathbf C(V)-\mathbf C(W_r)\|_{\ell^2}
                      +|E(V)-E(W_r)|&\ll a^{1/10}.
 \end{aligned}                                                     \tag{9}
$$

Indeed (1), the average of $R(2^i-2^j)$ over distinct indices from [the order bound](ROUGH_MOMENTS.md#4-averaging-over-an-exponent-band), and (2) at the diagonal of proportion $O(1/Y)$ give $\|\mathcal A D_r\|_2\ll a^{25/2551}$ for the average $\mathcal A$ over either band. The corresponding bound for $A$ is $O(1)$. Cauchy–Schwarz with the two band averages gives the first estimate for $P$. For $N$ use Parseval and the upper bound $Y|a(\xi)-d(\xi)|^2/4$ for the nonnegative test before its factor $1/2$, where $a(\xi),d(\xi)$ are [the band phases](CLIPPING.md#1-notation). Here $a(\xi)$ denotes a function, distinct from the roughness parameter $a$.

For the second estimate in (9), let $G=\sum_{h\in S_X\cup\{0\}}c_h e(h\xi)$ with $\sum_h|c_h|^2\le1$. For $K=V,W_r$ we have

$$
  \int |G|^2 d\omega_K\ll 1+\frac{(1+|S_X|)\ell}{Y}\ll 1,
       \qquad d\omega_K=\frac4{XY}|\widehat K|^2d\xi ,
$$

by (1), (2) and $R(h)\ll\ell$ for the differences in the Gram matrix. Meanwhile $\|\omega_{V-W_r}\|\ll a^{1/5}$ by (2). Put $G$ on the intact factor in each mixed term of the difference of squared Fourier transforms. Use the clip bound 5 and Cauchy–Schwarz, then take the supremum over the coefficients. This gives the Euclidean error and uniform boundedness of both vector norms, hence also the error in their squared norms after omission of zero.

Finally [the comparison with primes](EVEN_SPECTRUM.md#1-the-sequence-and-the-assertions) replaces $V$ by $F$ in (9) at an additional cost $o(1)$ independent of $r$. Taking $X$ to infinity first gives errors in upper limit $O(e^{-9r/2551})$ for the cross count and the negative tests, and $O(e^{-9r/250})$ for the clipped vector and energy. The bound sought for the negative test minus $0.400274 E$ requires an estimate for the retained factors. Equation (9) does not provide that estimate.
