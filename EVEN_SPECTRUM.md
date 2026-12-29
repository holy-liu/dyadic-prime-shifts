# The original clipped test on a signed sequence of composites

Both the negative integral and the full vector of selected clipped coefficients can be transferred from primes to an explicit sequence supported on odd composites. This includes the upper cutoff in the question. At the level of unweighted shifts there is also a comparison of individual pair counts outside a small exceptional set.

## 1. The sequence and the assertions

Use the [original phases, cutoffs, shifts and prime weight](CLIPPING.md#1-notation). Write $t=Yu$, $s=Y(|a|^2+|d|^2)/2$ and $d\omega_J=4|\widehat J|^2d\xi/(XY)$. Write $d\omega_{J,K}$ with $\widehat J\overline{\widehat K}$ in place of $|\widehat J|^2$. Define

$$
 \begin{aligned}
 C_J(h)&=\tfrac12\int e(h\xi)[t]_5\,d\omega_J,\qquad
 E(J)=\sum_{h\in S_X}|C_J(h)|^2,\\
 N_5(J)&=\tfrac12\int_{5<-t<0.38605Y}(-t-5)\,d\omega_J,\qquad
 N_D^*(J)=\tfrac12\int(-t-D)_+\,d\omega_J .
 \end{aligned}
$$

For $F=(Y/2)\mathbf1_{I\cap\mathbb P}$ these are exactly $C_X(h),E_X,N_5$ and the full tail of [the change-of-cutoff argument](RESIDUAL.md). Let $\omega(n)$ count the number of distinct prime factors of the integer $n$ and define

$$
 \boxed{\displaystyle
 V(n)=\mathbf1_{n\in I,\ n\ {\rm odd},\ \omega(n)\ {\rm even}}
       \frac{Y}{\log n}
       \sum_{\substack{d\mid n\\(d,n/d)=1}}(-1)^{\omega(d)}
                                  \left(\log\frac{\sqrt n}d\right)_+.}
$$

Use zero outside the support. This is a signed weight on composites, and it uses all even values of $\omega(n)$. The two-block contribution for $n=p^i q^j$ with different primes is $Y\log(\min(p^i,q^j))/\log n$.

**Theorem.** For every admissible sequence $S_X$ and every fixed $D\ge0$,

$$
 \begin{aligned}
 N_5(F)-N_5(V)&=o(1),\qquad N_D^*(F)-N_D^*(V)=o(1),\\
 \sum_{h\in S_X\cup\{0\}} |C_F(h)-C_V(h)|^2&=o(1),\qquad
 E(F)-E(V)=o(1).
 \end{aligned} \tag{1}
$$

Let $m_J(h)=(2/X)\sum_n J(n)J(n+h)$ for these real sequences, so $m_F(h)=m(h)$. We also have

$$
 \begin{aligned}
 P&=\mathbb E_{i\in A,j\in B}m_V(2^j-2^i)+o(1),\\
 T_X^\circ&=\sum_h w_h^{(4)}m_V(h)+o(1),
 \end{aligned} \tag{2}
$$

where the second line uses exactly the signed weights of [the four-power test](FOURTH.md#1-a-sufficient-estimate), grouped by displacement. More generally for any fixed $\delta\in(0,1)$ and $C>0$, every set $H$ of at most $Y^C$ distinct nonzero shifts of magnitude at most $X^{1-\delta}$ satisfies

$$
                \sum_{h\in H}|m_F(h)-m_V(h)|^2
                   \ll_{\delta,C} Y(1+\log Y)^{10}. \tag{3}
$$

For each fixed $\epsilon>0$ there are therefore at most $O_{\delta,\epsilon}(Y(1+\log Y)^{10})$ exceptions to $|m_F(h)-m_V(h)|\le\epsilon$ in the **entire** indicated range. Indeed if needed apply (3) first to $Y^2$ shifts rounded down, all violating the bound. This rules out that many exceptions, after which one may apply (3) to all of them.

In particular the desired upper limit of $0.0340367$ for $N_5-0.400274E_X$ is equivalent to the same bound for $N_5(V)-0.400274E(V)$. To get **both** that upper bound and the fixed split it suffices, without using the extra inputs in the original clipping argument, to prove

$$
              \limsup_X \big(N_{4.9965}^*(V)-0.400274E(V)\big)
                                          \le0.0340367. \tag{4}
$$

This follows from (1), monotonicity of the negative integrand and [the unconditional lower bound](RESIDUAL.md#1-what-is-proved). The transfer does not prove (4). In (2) a positive average is still needed despite the absence of prime arguments, because the products of weights can have either sign.

## 2. A reflection of the prime amplitude

Use $Z$ and the estimates (4)–(5) of [the half-Gaussian calculation](RESIDUAL.md#2-half-of-the-gaussian-law). Put

$$
           H_0=2Z-F,\qquad
           D_0(n)=\mathbf1_{n\in I,\ n\ {\rm odd}}
                            \frac{Y}{\log n}D_{\sqrt n}(n)
$$

with $D_T$ as in [the two norm estimates](UNITARY_NORMS.md#1-statement). By [complementing the unitary divisors](UNITARY.md#2-pairing-complementary-unitary-divisors),

$$
        D_0=F+V+J,\qquad J=(Y/2)\mathbf1_{\text{odd higher prime powers in }I}.
$$

Write $B_0=V-H_0=D_0-2Z-J$. By the two norm estimates and Parseval,

$$
 \|\omega_{B_0}\|\ll Y^{-1/2},\qquad
 \int (s-t)d\omega_{B_0}\ll Y^{-1/2}. \tag{5}
$$

Indeed $s-t=Y|a-d|^2/2$. The higher powers cost $O(X^{-1/2}Y^3)$ even with the weight $s-t$, by the elementary count and $s-t\le2Y$.

For $K=F,Z$ the measures $\omega_K$ have bounded mass and $\int s\,d\omega_K=O(1)$. For $F$ use the [two-position sieve and order count](DELETION.md#2-elementary-bounds-on-the-removed-data) on each of the two squared band sums, retaining the bounded diagonal. For $Z$ use the Gaussian comparison. The same bounds hold for $H_0$ by the triangle inequality in the two weighted spaces.

## 3. Both negative tests

Put $b=2\log 2$. For either negative integrand $q$ in §1 without its factor $1/2$, we have $0\le q\le(-t)_+\le(s-t)/2$. Hence by (5) and weighted Cauchy–Schwarz,

$$
              \int q\,d\omega_V=\int q\,d\omega_{H_0}+O(Y^{-1/4}).
$$

The Gaussian moments of $\omega_Z$ and the mixed moments of $\omega_{F,Z}$ imply

$$
        \int q\,d\omega_Z=\tfrac12\mathbb E q(T)+o(1),\qquad
        \int q\,d\omega_{F,Z}=\tfrac12\mathbb E q(T)+o(1)
$$

with $T$ of Laplace law of scale $b$. For the test with the upper cutoff use $q(T)=(-T-5)_+$ on the right. To see the cutoff removal for the mixed term, use Cauchy–Schwarz with the bounded mass of $\omega_F$ and the second moment of $t$ on $|t|\ge0.38605Y$ for $\omega_Z$, which tends to zero by its bounded fourth moment. The same applies with $Z$ in both positions. The full continuous ramp is covered directly by the polynomial approximation argument of [the half-Gaussian calculation](RESIDUAL.md#2-half-of-the-gaussian-law). Now expand

$$
          \omega_{H_0}=\omega_F+4\omega_Z-4\Re\omega_{F,Z}.
$$

The two Gaussian contributions cancel, proving the first line of (1).

## 4. The whole clipped vector

Let $S=S_X\cup\{0\}$, and let $G(\xi)=\sum_{h\in S}b_h e(h\xi)$ with $\sum|b_h|^2\le1$. The [Gram and approximation argument](CLIPPING.md#2-a-uniform-gram-bound), now with the ordinary level $1/2$ comparison, gives uniformly

$$
 \int |G|^2 d\omega_K=O(1)\quad(K=F,Z,H_0),\qquad
 \int G[t]_5\,d\omega_{K,K'}=o(1)
$$

for $(K,K')=(Z,Z),(F,Z),(Z,F)$ in the second statement. Indeed the nonzero frequencies of the comparison terms are smaller than every fixed negative power of $Y$. For fixed polynomials in the two scaled phases, the nonzero Haar coefficients are $O(Y^{-1/2})$ uniformly in the shift. Their sum against the $b_h$ costs $O(\sqrt{|S|/Y})$. At zero the limiting Gaussian mean of the clipped function vanishes. The fixed-polynomial approximation is taken in Gaussian $L^2$ and the Gram bound is used on the other factor. This requires no control of high moments for $F$.

Expansion of $\omega_{H_0}$ as above gives a vector difference of norm $o(1)$ between $H_0$ and $F$ by duality. To replace $H_0$ by $V=H_0+B_0$, the two mixed terms against $G[t]_5$ cost $O(Y^{-1/4})$ by (5), the bound on the clip and the Gram bound for $H_0$. The term with two $B_0$ factors costs at most $5\sqrt{|S|}\|\omega_{B_0}\|=o(1)$. This last estimate uses the size condition on $S_X$ only once. Taking the supremum over the coefficients proves the vector assertion. The energy statement follows since the original vector has bounded norm by the same Gram bound and the bounded clip.

## 5. Individual shifts and the signed fourth moment

We first prove, uniformly for even $0<|h|\le X^{1-\delta}$ and every fixed $M>0$,

$$
                   m_{D_0}(h)=4\alpha_X B(h)+O_{M,\delta}(Y^{-M}), \tag{6}
$$

where $B(h)$ is the complete local product and $\alpha_X=(Y^2/X)\sum_{p\in I}1/\log p$ as in [the unitary identity](UNITARY.md#1-the-identity-for-primes-and-the-remaining-test). For this use [the nonzero-difference calculation](UNITARY_NORMS.md#4-nonzero-differences-on-the-integer-interval) with two changes.

* Replace the exponent $0.001$ throughout that argument by any fixed $0<\eta<\min(0.001,\delta/5)$. Then the integer parameter in the bilinear estimate has size $\ll X^{1-\delta+\eta}$ and the product of the two dyadic lengths is $\gg X^{1-2\eta}$. The power saving persists.
* For an arbitrary logarithmic saving increase the truncation exponent $1000$ in [the cutoff calculation](UNITARY_NORMS.md#5-returning-to-the-moving-cutoff) in terms of $M$. This is allowed by (8) there. The extra factors $Y/\log n$ and $Y/\log(n+h)$ have bounded supremum and bounded variation on the overlap. Apply partial summation to the interval estimates.

Consequently $m_{D_0}(h)$ equals, up to $O_{M,\delta}(Y^{-M})$,

$$
 \frac1X\int_{I\cap(I-h)}
   \frac{Y^2}{\log y\log(y+h)}
         \sum_{q\ {\rm odd}}a_q(\sqrt y)a_q(\sqrt{y+h})c_q(h)\,dy .
$$

The factor 2 in $m_{D_0}$ cancels the odd density $1/2$. To pass to the limiting coefficients of [the complete-period calculation](UNITARY_NORMS.md#2-complete-period-calculation), use $|c_q(h)|\le(q,h)$ and the bounds

$$
 \sum_q\frac{H(q)^2(q,h)}{q^2}\ll Y^{O(1)},\qquad
 \sum_{q>Q_2}\frac{H(q)^2(q,h)}{q^2}\ll Q_2^{-1/4}\exp(O(Y^{1/4})).
$$

In these two estimates $H(q)$ is the local factor from that calculation, unrelated to the set $H$ in (3). At primes not dividing $h$ the products converge absolutely even on inserting $q^{1/4}$. At primes dividing $h$ the factors are $1+O(1/p)$ and $1+O(p^{-3/4})$ respectively. There are only $O(Y)$ such primes. This proves the bounds by Euler products. The sum in the integral is therefore

$$
       4\sum_{q\ {\rm odd}}\frac{\mu(q)^2c_q(h)}{\varphi(q)^2}
                      +O_M(Y^{-M})=4B(h)+O_M(Y^{-M}).
$$

Removing the endpoint shift and replacing $\log(y+h)$ by $\log y$ costs a power saving. Partial summation with the prime number theorem (or the modulus-one term of the maximal Bombieri–Vinogradov theorem) gives $(Y^2/X)\int_I(\log y)^{-2}dy=\alpha_X+O_M(Y^{-M})$ for every $M$. This proves (6).

For two real sequences write $m_{J,K}(h)=(2/X)\sum_n J(n)K(n+h)$. The [weighted prime to unitary identity](UNITARY.md#1-the-identity-for-primes-and-the-remaining-test) says that $m_{F,D_0}(h)$ may be replaced by $2\alpha_X B(h)$ at a total cost

$$
         O_{M,C,\delta}\big(\sqrt Y(1+\log Y)^5\|w\|_2+Y^{-M}\big)
$$

against any weights in that theorem. The same holds for $m_{D_0,F}$ by reversing the shifts. The powers in $J$ contribute $O(X^{-1/2+o(1)})$ per shift to these pair counts, using the bound $|D_0(n)|\ll Y\tau(n)$ on its support. Expanding $V=D_0-F-J$ in $m_V$, the two mixed main terms cancel (6), giving

$$
 \left|\sum_h w_h(m_V(h)-m_F(h))\right|
        \ll_{M,C,\delta}\sqrt Y(1+\log Y)^5\|w\|_2+Y^{-M}. \tag{7}
$$

Here $\|w\|_1\le Y^C$ and the exponent of saving in (6) is taken sufficiently large. Odd shifts give zero identically, so they can be included as well. Apply (7) to the two weight families in (2), both of norm $O(1/Y)$, using [the signed local cancellation](LOCAL_PRODUCT.md) for the second one. Finally take the supremum in (7) over the Euclidean unit ball on the set $H$ in (3), where $\|w\|_1\le\sqrt{|H|}$. This gives (3).
