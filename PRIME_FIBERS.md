# Holding the multiplier fixed in a mixed prime count

The prime weight and the signed even weight have a predictable sum against a third weight supported on products $dq$ with $q$ prime. We can take an absolute value **separately for each integer $d$**, then average over $d$. The individual prime count in each group can still deviate from its prediction. We use the same groups for [a simultaneous inequality for the clipped coefficients](FIBER_ENERGY.md).

## 1. Prime fibers

Let $I=[X,2X)$, $Y=\log X$, $\ell=1+\log Y$ and fix $0<\epsilon<1/10$. Use $P^-,P^+$ for the least and greatest prime divisors. Define
$$
 \begin{aligned}
 \mathcal D&=\{d>1\mid d\text{ squarefree},\quad P^-(d)\ge X^\epsilon,
                                                \quad dP^+(d)<X\},\\
 \mathcal I_d&=\{dq\in I\mid q\text{ prime}\},\qquad
 N_d=|\mathcal I_d|,\quad w_d=YN_d/X,\quad H_d=(Y/2)\mathbf1_{\mathcal I_d},\\
 A_d J(h)&=\frac1{N_d}\sum_{n\in\mathcal I_d}J(n+h).
 \end{aligned}
$$

We call $\mathcal I_d$ a fiber. Its last prime $q$ is its unique largest factor, so the fibers are disjoint. The prime number theorem gives $w_d\asymp_\epsilon 1/d$ uniformly since $X/d\ge X^\epsilon$. We have $\sum_d w_d\ll_\epsilon1$ by the Euler product for $\sum_d1/d$ and Mertens' estimate on $[X^\epsilon,X]$. Every sum over $d$ below uses $\mathcal D$ unless indicated otherwise.

Use $F=(Y/2)\mathbf1_{I\cap\mathbb P}$, $V$ the [signed even weight](CRITICAL_WINDOW.md#1-statement-and-limitation), $B(h)$ the [complete local product](FOURTH.md#1-a-sufficient-estimate) and $\Delta=1-(1+\log\log2)/\log2$. We extend all weights by zero.

**Theorem.** For fixed $0<\delta<1$ and even $0<|h|\le X^{1-\delta}$,
$$
 \boxed{\displaystyle
 \sum_d w_d\,|A_d F(h)+A_d V(h)-2B(h)|
       \ll_{\epsilon,\delta} Y^{-\Delta/2}\ell^{O_{\epsilon,\delta}(1)}.}       \tag{1}
$$

In particular the right side is $O_{\epsilon,\delta}(Y^{-0.0430356})$. This is uniform for one prescribed shift and remains valid for convex combinations of shifts. The absolute value in (1) prevents cancellation between different multipliers. It allows cancellation between the two counts **at the same multiplier**.

## 2. Distribution estimate

For arbitrary complex $u_d$ with $\sum_d w_d|u_d|^2\le1$ put $J=\sum_d u_d H_d$. For each $A>0$ there exists $D=D(A,\epsilon)$ such that, with [the unit-class discrepancy including the interval maximum](UNITARY_MOMENTS.md#1-a-maximal-estimate),
$$
             \sum_{s\le\sqrt X/Y^D}\mathcal E_s(J)
                                     \ll_{\epsilon,A}XY^{-A}.          \tag{2}
$$
The coefficients are common to all the moduli, but may depend on $X$ and on the counts being tested.

Indeed $\sum_d|u_d|/d\ll_\epsilon1$ and $\sum_{d\asymp M}|u_d|^2\ll_\epsilon M$. Use character orthogonality with modulus $s=bj$, primitive conductor $b>1$ and induction factor $j$. For $b\le Y^C$ with $C$ fixed, fix $d$ and apply [maximal Bombieri–Vinogradov](DILATIONS.md#2-small-conductors) to the last prime at scale $X/d$. The bound at each individual modulus $b$ gives an arbitrary fixed logarithmic saving relative to $X/d$ uniformly, even after summing over the $O(Y^C)$ classes against the character. Deleting the primes dividing $j$ costs $O(Y)$ terms, absorbed by the length bound. The factor $\mathbf1_{(d,j)=1}$ can be retained. Sum with $Y|u_d|/2$ and use the first bound on $u$. The sum of the character counts with weights $1/\varphi(bj)$ is $O(Y^{C+1})$ here, which the initial saving absorbs.

In dyadic ranges $B_0<b\le2B_0$ with $B_0\ge Y^C$, put $d\asymp M$, $q\asymp N$. Both lengths are $\gg X^\epsilon$, and $MN\asymp X$ in a contributing box. Separate the interval for $dq$ by [the finite Fourier expansion on logarithms](UNITARY_MOMENTS.md#5-large-primitive-conductors) with a majorant independent of the endpoints. This costs $O(Y)$ and preserves both square norm bounds, $O_\epsilon(M)$ and $O(N)$, on including the two coprimality factors for $j$. The same Cauchy–Schwarz and multiplicative large sieve argument bounds this range, box and $j$ by
$$
 \ll_\epsilon\frac{X Y^{O(1)}}{\varphi(j)}
             \left(\frac1{B_0}+\frac1{\sqrt M}+\frac1{\sqrt N}
                                      +\frac{B_0}{\sqrt X}\right).
$$
Taking $C,D$ large enough proves (2), since the dyadic sums and $\sum_{j\le\sqrt X}1/\varphi(j)$ cost fixed powers of $Y$. In particular the proof works for the full weighted unit ball, without the assumption $|u_d|\le1$.

## 3. Two Ramanujan ranges

Let $Q_1=\exp(\sqrt Y)$, $Q_2=\sqrt X\exp(-\sqrt Y)$, and write $Z_0,Z$ for the sums
$$
     \mathbf1_{n\in I,\ n\ {\rm odd}}
             \sum_{\substack{q\ {\rm odd}\\q\ \text{in range}}}
                              \frac{\mu(q)c_q(n)}{\varphi(q)}
$$
over $1\le q\le Q_1$ and $Q_1<q\le Q_2$ respectively. Uniformly in the same even nonzero shifts and for every fixed $A>0$,
$$
 \boxed{\displaystyle
 \sum_d w_d\left(|A_d Z(h)|^2+|A_d Z_0(h)-B(h)|^2\right)
                                           \ll_{\epsilon,\delta,A}Y^{-A}.}     \tag{3}
$$

For either sum, pair against $J$ in (2) using $(2/X)\sum_n J(n) Z_i(n+h)$, where $Z_i$ denotes the sum in question. This is $\sum_d w_d u_d A_d Z_i(h)$. Proceed as in [the mixed coefficient calculation](RANK_PROJECTION.md#3-nonzero-coefficients-of-the-mixed-measure). We give the changes for the potentially unbounded coefficients.

We have $\sum |J|^2\le XY/4$ by disjointness. On a set of $\ll X^{1-\eta}Y^{O(1)}$ integers, $\sum |J|\ll X^{1-\eta/2}Y^{O(1)}$ for every fixed $\eta>0$. In the divisor expansion of $c_q(n+h)$ the nonunit terms force a prime $\ge X^\epsilon$ of $h$ to divide $n$, a set of this type. The sum of absolute coefficients per integer costs at most $Y^{O(1)}\tau(n+h)=X^{o(1)}$ on the overlap. The replacement of the unit sum by the full sum in each prediction costs a power saving as well, since the excluded primes of each modulus dividing $n$ are also $\ge X^\epsilon$, and the sum of inverse totients is $O(Y)$. Use (2) for the progression errors and the small-set bound to restore the lost endpoint interval of length $|h|$ in the main term.

Consequently the answer, up to $O_{\epsilon,\delta,A}(Y^{-A})$, is $\sum_d w_d u_d$ times
$$
                     \sum_{q\ \text{in range},\ q\ {\rm odd}}
                                    \frac{\mu(q)^2 c_q(h)}{\varphi(q)^2}.
$$
The full series is $B(h)$, with the absolute tail beyond $Q_1$ smaller than any negative power of $Y$ by [the nonzero coefficient bound](RESIDUAL.md#2-half-of-the-gaussian-law). Duality proves (3). For the upper range alone odd shifts also have zero coefficient by parity.

## 4. From progressions to the signed weight

To prove (1) it suffices to take arbitrary $|u_d|\le1$, now with $\sum w_d |u_d|^2\ll_\epsilon1$. Put $U=\sum u_d\mathbf1_{\mathcal I_d}$. We need
$$
       \frac YX\sum_{n\in I} U(n)(F+V)(n+h)
              =2B(h)\sum_d w_du_d+O_{\epsilon,\delta}
                   (Y^{-\Delta/2}\ell^{O_{\epsilon,\delta}(1)}).            \tag{4}
$$
Use the same full unitary sum $D_0=F+V+J_0$ as in [the critical interval proof](CRITICAL_WINDOW.md#5-the-two-pair-identities). The higher prime powers in $J_0$ are negligible by counting, since $|U|\le1$.

For clarity, all three estimates (3), (4) and the support bound used in [that argument](CRITICAL_WINDOW.md#2-the-critical-interval) for primes at the first position hold with that position allowed to be any integer of $I$ having no prime divisor $<X^\epsilon$. In [the support proof](SHIFTED_SUPPORT.md#2-a-positive-sieve-with-two-kinds-of-residue-classes) replace the upper prime cutoff $X^{1/1000}$ by $X^{\min(1/1000,\epsilon/2)}$. In its (3) and (5) the class excluded by primality is still excluded. Mertens' factors change by bounded constants depending on $\epsilon$ and all sieve rounding errors remain admissible. The factor count majorants are unchanged. In [the signed square proof](CRITICAL_WINDOW.md#4-sieving-the-squared-sum) use the same smaller cutoff, so the moduli in the expansion are no larger than before. These changes give the stated extensions, and Cauchy–Schwarz yields the same first absolute moment saving. Thus the part of $D_0$ with unitary divisor $v>\sqrt X/Y^{B_1}$ contributes at most the error in (4), for any fixed sufficiently large $B_1$.

For $v\le\sqrt X/Y^{B_1}$ the steps of [the two pair identities](CRITICAL_WINDOW.md#5-the-two-pair-identities) apply to $U$. We spell out the progression replacement. Replace the logarithms of $n+h$ by those of $n$ at power-saving cost by $|U|\le1$. The expansion uses moduli $av$ for $a\mid v$ with coefficients $\mu(a)$. Terms with $a>Y^{20}$ cost $O(Y^{-3})$ on both sides by the same counting bounds there. For $a\le Y^{20}$ the multiplicity of a modulus is at most $Y^{20}$. Use (2) with saving $Y^{-40}$ and $B_1>D+21$, with partial summation for the monotone weight. Nonunit actual terms force a large prime factor of $h$ to divide $n$ and are negligible even with $\tau(n+h)^2$ from counting all contributing pairs. In each unit prediction replace the total over units by the whole sum using the large-prime exception estimate from §3, since $\sum_{a,v}1/\varphi(av)$ in this range is polynomial in $Y$.

Summing $\mu(a)/\varphi(av)$ over $a\mid v$ gives $1/v$. The resulting main term before completing the sum is
$$
     \frac{Y^2}{X}\sum_{n\in I}\frac{U(n)}{\log n}
        \sum_{\substack{v\le\sqrt X/Y^{B_1}\\(v,h)=1}}
                      \frac{(-1)^{\omega(v)}}{v}\log\frac{\sqrt n}{v}.
$$
By [the complete main term](UNITARY.md#4-the-complete-main-term) and the same partial summation for the omitted interval, the inner sum is $2B(h)+O(Y^{-3})$. Since $Y/\log n=1+O(1/Y)$, $B(h)\ll\ell$ and $(Y/X)\sum|U|\ll_\epsilon1$, this proves (4). Choosing the signs of the errors in (4) proves (1).
