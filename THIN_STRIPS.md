# Even numbers of blocks near the square-root cutoff

A nonvanishing endpoint presents a difficulty for the [absolute estimate](SMOOTH_END.md). Here we exploit **even parity of the number of distinct prime divisors**. In a narrow strip the weight is supported on integers having a divisor close to their square root. Two such divisors can be counted at once. For integers with more prime divisors we use rarity at the level of the whole band.

## 1. Strip estimate

Use $I=[X,2X)$, $Y=\log X$, and $d\parallel n$ for $d\mid n$ with $(d,n/d)=1$. Define

$$
 J_f(n)=\frac Y2\mathbf1_{n\in I,\ n\ {\rm odd}}
      \sum_{d\parallel n}(-1)^{\omega(d)}
                    \int_{\log d/\log n}^{1/2} f(t)\,dt,
 \qquad H_f=\mathbf1_{\omega(n)\ {\rm even}} J_f .
$$

Here and below the integral is **zero** if its lower limit is at least $1/2$. We use
$\mathcal A g(m)=\mathbb E_{i\in J} g(m-2^i)$ for either full exponent band $J$. Write $\|g\|_p^p=X^{-1}\sum_n|g(n)|^p$ and set

$$
          \mathcal D(g)= Y^{-1/2}\|g\|_2+
                            \max_{J=A,B}\|\mathcal A |g|\|_2 .
$$

This norm is monotone under pointwise domination in absolute value. Fix a constant $C$. Take $\tfrac12 Y^{-50/51}\le\delta\le\delta_0$ for $\delta_0$ a sufficiently small fixed constant. Suppose $f$ is piecewise linear, continuous on $[0,1/2]$, supported in $[1/2-4\delta,1/2]$ and satisfies

$$
 \|f\|_\infty+\operatorname{Var}f\le C,\qquad
          \sup|f'|+\operatorname{Var}f'\le C/\delta .
$$

Require in addition that $f$ vanish on $[1/2-\delta,1/2]$ unless $\delta\le Y^{-50/51}$. The latter exception includes the last strip in our application. Then

$$
                     \boxed{\mathcal D(H_f)\ll_C\delta^{1/200}.}    \tag{1}
$$

The implied constant is independent of the strip and $X$. A square norm saving is needed here. A small first moment would not by itself control a pair of band averages.

## 2. Ordinary mean square and small prime factors

First, without a parity restriction,

$$
                   \|J_f\|_2^2\ll_C \delta Y.                        \tag{2}
$$

We give details of the uniformity near the lower limit of $\delta$. Use the [width estimate for a complete period](FINITE_PAIRS.md#2-a-width-saving-in-the-conditional-norm), followed by the [integer discrepancy estimate](SMOOTH_END.md#5-summing-the-scales). The latter has cost $O_C((1+\log Y)^5)$, also when $f(1/2)\ne0$, since the coefficient of $d\parallel n$ has supremum plus variation $O_C(\log_+(\sqrt{2X}/d))$. This cost is $o(\delta Y)$.

For clarity, the width argument there was stated for $\delta\ge Y^{-3/4}$. It works unchanged here with $\delta Y\ge Y^{1/51}/2$. In the proof of its coefficient formula (3) the Rankin tail saves $\exp(-\delta Y/(2\log Y))$ times at most a fixed power of $Y$. In the retained terms the logarithm of the length in the smoothed Moebius estimate is at least $\delta Y/2\ge Y^{1/51}/4$, so any fixed power saving in $Y$ still follows by taking a sufficiently large fixed power of that logarithm. Finally $1+\delta Y$ in the reciprocal sum is $O(\delta Y)$. These are all uses of the lower limit in that complete-period argument.

We need the following additional bound. Suppose the strip stays below $1/2-\delta$ and $0<b\le\delta/100$. It also suffices here that $f$ be supported on **any** interval of length at most $4\delta$ in $[0,1/2-\delta]$, with the same size and derivative bounds. Then

$$
 \mathcal D\big(J_f\mathbf1_{P^-(n)<X^b}\big)
                      \ll_C (b/\delta)^{1/4}+Y^{-4}.                \tag{3}
$$

This statement also holds for $\delta_0<\delta\le1/4$ with the stated support restrictions. To prove it put $z=X^{\delta/100}$ and use $W_z(n)=\min(1,\log P^-(n)/\log z)^{3/2}$ and the upper bound on $W_z(n+h)$ in [the positive-weight argument](SMOOTH_END.md#3-a-positive-weight-for-cauchyschwarz). On the indicated small-factor event,

$$
       W_z(n)^{-1}\le \sum_{p\mid n,\ p<X^b}(\log z/\log p)^{3/2}.
$$

In the complete odd period let $U(n)$ be the product of $(1-1/p)^{-1}$ over the odd primes $p\mid n$ up to $z$. For $p<X^b$ odd, the pinned-block estimate with the width saving gives

$$
   \mathbb E_*|J_f(y;n)|^2 U(n)\mathbf1_{p\mid n}
          \ll_C \delta Y\frac1p\left(\frac{\log p}{\delta Y}\right)^2.
$$

Indeed for the prescribed block $p^j$ the difference of the two translated profiles has size in supremum plus variation at most $O_C(j\log p/(\delta Y))$, using the derivative bound. For a translation longer than $\delta$ use the two width estimates separately. Sum $j^2/p^j\ll1/p$ as in [the pinned calculation](SMOOTH_END.md#2-a-complete-period-bound-including-pinned-prime-powers).

Write $D_b=J_f\mathbf1_{P^-(n)<X^b}$. For nonzero even $|h|\le 4\sqrt X$, conditioning first on the valuations of $n$ costs $O(R(h)U(n)/\log z)$ for the sieve on $n+h$. Consequently, on the overlap of the two intervals,

$$
 \begin{aligned}
  \frac1X\sum_n |D_b(n)|^2\frac{W_z(n+h)}{W_z(n)}
      &\ll_C R(h)\sum_{p<X^b}\frac1p
                    \left(\frac{\log p}{\delta Y}\right)^{1/2}+O(Y^{-10})\\
      &\ll_C R(h)\sqrt{b/\delta}+O(Y^{-10}).
 \end{aligned}
$$

For the ordinary square omit the sieve and the reciprocal weight to get $\|D_b\|_2^2\ll_C\delta Y(b/\delta)^2+O(Y^{-10})$. In both estimates the passage to actual integers uses the [short-divisor rounding calculation](SMOOTH_END.md#4-the-integer-interval-with-space-below-the-cutoff), at cost $X^{-2\delta}z^8 X^b Y^{O(1)}$. This is negligible in our range. Cauchy–Schwarz using the two reciprocal ratios bounds the absolute off-diagonal correlations. Average $R(2^i-2^j)$ by [the order estimate](ROUGH_MOMENTS.md#4-averaging-over-an-exponent-band) and include the diagonal of proportion $O(1/Y)$. This gives (3).

## 3. When an even weight is nonzero

Set $a=\delta^{51/50}$, $L_0=\log(1/\delta)$. We have $aY\ge1/4$. For strips up to $Y^{-50/51}$, $X^a\le e<3$, so the small-prime event is empty on odd integers. For larger strips take $\delta_0$ small enough that $a\le\delta/100$. Then (3) bounds the part with a prime below $X^a$ by $O_C(\delta^{1/200})$.

For the rest put

$$
       M(n)=\#\{d\parallel n\mid
                    |\log d/\log n-1/2|\le 4\delta\}.
$$

If $\omega(n)$ is positive and even, complementary divisors $d,n/d$ have equal signs. The sum of the two unsigned profile integrals away from this window is the full integral of $f$. Subtract half that full integral from every summand before pairing. The subtracted constant cancels, since the alternating sum over all subsets of the prime-power blocks is zero. Thus

$$
        |H_f(n)|\ll_C\delta Y M(n)
                       \le O_C(\delta Y\,2^{\omega(n)}).             \tag{4}
$$

The cancellation uses the parity of the **number of blocks**, including for nonsquarefree integers.

## 4. Two nearby divisors

For integers with $P^-(n)\ge X^a$ we claim

$$
  \frac1X\sum_{n\in I,\ P^-(n)\ge X^a}2^{-\omega(n)} M(n)^2
          \ll \frac{\delta^2(1+L_0)}{Ya^2}.                          \tag{5}
$$

Here is an elementary estimate for the reciprocal sums needed in the proof. Give an integer $v$ with $P^-(v)\ge X^a$ mass $2^{-\omega(v)}/v$, with mass one at $1$. Write $u(v)=\log v/Y$. The total mass through $u(v)\le t$ is $O(\sqrt{t/a})$ for $a\le t\le2$, by the Euler product and Mertens. In an interval $t\le u(v)\le t+w$, for $a\le t$, $0<w\le C_1 t$ and $t+w\le 3$, the mass is

$$
                       \ll_{C_1} \frac{w+1/Y}{\sqrt{ta}} .           \tag{6}
$$

For $k$ full blocks sum over all choices of one marked block $b$, with weights $\log b/\log v$ adding to one. The remaining blocks can be ordered in $(k-1)!$ ways. With those blocks fixed, the marked block is in an interval of log width $wY$ on the natural log scale. The sum of $(\log b)/b$ there is $O(wY+1)$ by $\sum_{p^j\le x}\log(p^j)\ll x$ and partial summation. Use $\log v\ge tY$ in the denominator. For each remaining block the sum of reciprocals is at most $\log(t/a)+O_{C_1}(1)$ by Mertens, including a bounded cost for higher powers. Multiply the product bound by $2^{-k}/(k-1)!$ and sum over $k\ge1$. The resulting exponential factor is $O_{C_1}(\sqrt{t/a})$, giving (6).
$\sum_{b\parallel v,\ b\ {\rm a\ full\ prime\ power}}\log b/\log v=1$.
Mark every possible block with this weight and use $\log v\ge tY$. In the fixed interval for the marked block the sum of $(\log b)/b$ is $O(wY+1)$, by $\sum_{p^j\le x}\log(p^j)\ll x$ and partial summation. This replaces $k(w+1/Y)/t$ by $(w+1/Y)/t$ and gives (6) directly.

Now for two divisors counted by $M(n)$ write $n=ABCD$ where the divisors are $AB,AC$. Each block belongs to exactly one factor. Therefore

$$
 |u(A)-u(D)|,\ |u(B)-u(C)|\le 9\delta
$$

for large $X$, by adding and subtracting the two window constraints. At least one of the pairs has both coordinates bounded below by $1/8$. By symmetry take that pair to be $A,D$. In an upper bound we can drop the coprimality requirements between factors, using the product of their four masses. This agrees with the original mass on the allowed factorizations.

For fixed $B,C$, the restriction $n\in I$ and the first difference condition put $u(A)$ in an interval of length $O(\delta)$. Then $u(D)$ lies in one of length $O(1/Y)$. By (6) their joint mass is $O(\delta/(Ya))$. The mass of $B,C$ when both coordinates are at most $40\delta$ is $O(\delta/a)$. Otherwise split the larger coordinate dyadically at scale $t\ge 40\delta$. Its mass is $O(\sqrt{t/a})$, and the other coordinate is comparable with $t$ and has mass $O(\delta/\sqrt{ta})$. There are $O(1+L_0)$ scales. Multiply the two bounds and use $1/X\le 2/n$ on $I$. This proves (5).

## 5. Passing from integers to a band of centers

Split the rough part of $H_f$ as $H_-+H_+$ according as $\omega(n)\le1.3L_0$ or $\omega(n)>1.3L_0$. Write

$$
      T_-=\mathcal A B_{a,1},\qquad T_+=\mathcal A B^+,\qquad
      U_\pm=\mathcal A |H_\pm|^2
$$

in the [notation of the moment estimate](ROUGH_MOMENTS.md#4-averaging-over-an-exponent-band). Cauchy–Schwarz at each center gives $(\mathcal A|H_\pm|)^2\le T_\pm U_\pm$. We bound the first moments by (4)–(5) and (2), respectively,

$$
 \begin{aligned}
 \|U_-\|_1 &\ll_C (\delta Y)^2\, 2^{1.3 L_0}
                  \frac{\delta^2(1+L_0)}{Ya^2}
                 \ll_C Y\delta^{1.04},\\
 \|U_+\|_1 &\ll_C Y\delta .
 \end{aligned}
$$

For the first line $4-2(51/50)-1.3\log2>1.05$. For both signs use (4) and the rough moment estimates to obtain

$$
     \|U_\pm\|_2\ll_C \delta^2 Y^2\|\mathcal A B_{a,4}\|_2
                       \ll_C Y\delta^{-8}.
$$

Take $p=8192$ and $\theta=2/p$. Interpolate the norms of $U_\pm$ at $p/(p-1)$ with exponent $\theta$ on the second moment norm. Hölder gives

$$
 \begin{aligned}
 \|\mathcal A |H_-|\|_2^2
     &\ll_C\delta^{1.04(1-\theta)-8\theta-51/50},\\
 \|\mathcal A |H_+|\|_2^2
     &\ll_C\delta^{1-\theta-8\theta-0.986}.
 \end{aligned}
$$

Both exponents exceed $1/100$. Combining with (2) and (3) proves (1). The proof does not need a rate in the prime number theorem in arithmetic progressions.
