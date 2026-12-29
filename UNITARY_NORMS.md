# Two norm estimates for the unitary divisor sum

This note proves the arithmetic comparison used in [the transfer to composites](EVEN_SPECTRUM.md). We need both an ordinary mean square and the mean square after taking a signed difference between the two bands. At nonzero differences the argument uses a bilinear estimate for Kloosterman fractions. The zero difference is handled separately.

## 1. Statement

Use $Y=\log X$, $I=[X,2X)$, and the bands $A,B$ of [the fixed split](README.md#the-question). Put $v_i=1/|A|$ on $A$ and $v_i=-1/|B|$ on $B$. For positive integers let $\omega(d)$ count distinct prime factors, $f(d)=(-1)^{\omega(d)}$, and $d\parallel n$ mean $d\mid n$ and $(d,n/d)=1$. Write $c_q$ for a Ramanujan sum. Define

$$
 \begin{aligned}
 D_T(n)&=\sum_{d\ {\rm odd}} f(d)\mathbf1_{d\parallel n}
                                      (\log(T/d))_+,\\
 Q_1&=\exp(\sqrt Y),\qquad Q_2=\sqrt X\exp(-\sqrt Y),\\
 Z_0(n)&=\sum_{\substack{Q_1<q\le Q_2\\q\ {\rm odd}}}
                        \frac{\mu(q)}{\varphi(q)}c_q(n),\\
 R(n)&=\mathbf1_{I\ {\rm odd}}(n)\left(\frac{Y}{\log n}D_{\sqrt n}(n)-2Z_0(n)\right).
 \end{aligned}
$$

The indicator means membership in $I$ and odd parity. Use zero outside that support.

**Theorem.** For large $X$,

$$
 \boxed{\displaystyle
 \frac1X\sum_n |R(n)|^2\ll\sqrt Y,\qquad
 \frac1X\sum_m\left|\sum_i v_i R(m-2^i)\right|^2\ll Y^{-1/2}.} \tag{1}
$$

The $Y$-fold improvement between the two bounds will allow a negative test of height up to $Y$. No estimate for pairs of primes at the desired differences is assumed.

## 2. Complete period calculation

For fixed $T\in[\sqrt X,\sqrt{2X}]$, use $\mathbb E_*$ for averaging over a complete common period of the odd moduli. Only finitely many occur at each $X$. Write

$$
                      D_T(n)=\sum_{q\ {\rm odd}} a_q(T)c_q(n).
$$

By inclusion-exclusion and the identity $\mathbf1_{l\mid n}=l^{-1}\sum_{q\mid l}c_q(n)$,

$$
 a_q(T)=\sum_{d\ {\rm odd}}\frac{f(d)}d(\log(T/d))_+
                      \sum_{\substack{a\mid d\\q\mid ad}}\frac{\mu(a)}a . \tag{2}
$$

Define $b(q)=\prod_{p^2\mid q}p$, $k(q)=\omega(b(q))$, and $H(q)=2^{k(q)}(q/\varphi(q))^2$. We claim

$$
 \begin{aligned}
 |a_q(T)|&\ll H(q)/q,\qquad a_q(T)=0\ \text{if }q/b(q)>T,\\
 a_q(T)&=\frac{2\mu(q)}{\varphi(q)}
              +O_M\big(Y^{-M}H(q)/q\big) \quad(q\le Q_2)
 \end{aligned} \tag{3}
$$

for each $M>0$. The support follows at once from $q\mid ad$, as $a$ is squarefree and $a\mid d$ in nonzero terms.

For the coefficient estimates let $A_q(s)$ be the series in (2) with the logarithmic cutoff replaced by $d^{-s}$. For $\Re s>0$ it factors with $x=p^{-1-s}$ at odd primes and $p^e$ the exact power of $p$ in $q$. Its factors are

$$
 \begin{array}{c|c}
 e &\text{factor}\\ \hline
 0&1-(1-1/p)x/(1-x)\\
 1&-(1-1/p)x/(1-x)\\
 e\ge2&x^{e-1}(1/p-x)/(1-x).
 \end{array}
$$

For example if $e\ge2$, an exponent $e-1$ in $d$ forces $p\mid a$, while any exponent at least $e$ leaves both choices. There is no factor at 2. Write

$$
              \zeta(1+s)A_q(s)=\sum_{n\ge1} \frac{u_q(n)}{n^{1+s}} .
$$

This multiplies each table entry by $(1-x)^{-1}$ and inserts the factor for 2. At zero the product has value $2\mu(q)/\varphi(q)$. In absolute coefficients one has

$$
 \sum_{n\ge1}\frac{|u_q(n)|}n\ll H(q)/q,\qquad
 \sum_{n\ge1}\frac{|u_q(n)|}{n^{3/4}}
    \ll H(q)q^{-3/4}\exp\big(O(Y^{1/4})\big)\quad(q\le Q_2). \tag{4}
$$

Indeed for $e=0$ the new factor differs from one by $(x/p-x^2)/(1-x)^2$, absolutely summable over the primes even at $s=-1/4$. For $e\ge1$ the absolute factor at $s=0$ is bounded by $p^{-e}(1-1/p)^{-2}$ with an extra factor 2 if $e\ge2$. At $s=-1/4$ use $p^{-3e/4}(1-p^{-3/4})^{-2}$ with the same extra factor. There are $O(Y)$ primes dividing $q\le Q_2$, so the product of the latter denominator losses is at most $\exp(O(Y^{1/4}))$.

By Dirichlet convolution, $a_q(T)=\sum_{n\le T}u_q(n)M(T/n)/n$ with $M(z)=\sum_{j\le z}\mu(j)\log(z/j)/j$. This function is bounded for $z\ge1$ and equals $1+O_B((\log z)^{-B})$ for $z\ge2$, as shown at the end of [the unitary identity](UNITARY.md#4-the-complete-main-term). For $q\le Q_2$ the part $n>T\exp(-\sqrt Y/2)$ of the first sum in (4) is

$$
           \ll (H(q)/q)\exp\big(-\sqrt Y/8+O(Y^{1/4})\big)
$$

by the second bound in (4). On the rest take $B>2M+2$ for the desired exponent in (3). This proves (3).

Let $r_q$ denote the coefficients after subtracting $2Z_0$ and put $R_T^0=D_T-2Z_0$. We obtain

$$
                       \sum_q q|r_q|^2\ll\sqrt Y . \tag{5}
$$

For details, write $q=ar$ where $a$ is the product of the full powers with exponent at least two, and $r$ is squarefree and coprime to $a$. The integers $a$ are powerful, including 1. The sum $\sum_a H(a)^2(1+\log a)/a$ over them converges by the Euler product, even with $a^{-1}$ replaced by $a^{-3/4}$. Also

$$
             \sum_{U<r\le V}\frac{(r/\varphi(r))^4}{r}
                     \ll 1+\log(V/U),\qquad 0<U\le V,
$$

by expanding $(r/\varphi(r))^4$ over squarefree divisors with multiplicative coefficients $O(1/p)$ at the primes. Thus the range $q\le Q_1$ costs $O(1+\log Q_1)$, and the middle range costs $O_M(Y^{1-2M})$. For $q>Q_2$ the interval for $r$ is contained in $(Q_2/a,T b(a)/a]$ by (3). Its cost before summing with $H(a)^2/a$ is $O(1+\sqrt Y+\log a)$, proving (5).

Distinct reduced fractions are orthogonal over the common period. Consequently

$$
 \mathbb E_* |R_T^0|^2\ll\sqrt Y,\qquad
 \mathbb E_*\left|\sum_i v_i R_T^0(n-2^i)\right|^2\ll Y^{-1/2}. \tag{6}
$$

For the second estimate, at each $q$ enlarge the sum of squared multipliers over unit numerators to all numerators. The resulting sum is

$$
 q \sum_{u\bmod q}\left|\sum_{2^i\equiv u\bmod q}v_i\right|^2\ll q/Y .
$$

Indeed the residues form one periodic orbit for odd $q$. Within a band of length $k$, subtract $k/r$ from each count in its $r$ period classes. The sum of squared errors is at most $k$ by rounding. After division by $k$, the two uniform parts cancel and the squared norm is at most $2/|A|+2/|B|$. This works also for $r>k$ and for $q=1$. Now use (5). For later use $\mathbb E_* |Z_0|^2\ll Y$ by orthogonality and the same reciprocal totient sum.

## 3. The zero difference on the integer interval

We first omit $Y/\log n$ in (1), so the expression on the odd integers of $I$ is $R_{\sqrt n}^0(n)$. We show that for its square the integer sum divided by $X$ equals

$$
                 \frac1{2X}\int_X^{2X}\mathbb E_*|R_{\sqrt y}^0|^2\,dy
                              +O((1+\log Y)^5). \tag{7}
$$

Here the variable $y$ changes only the cutoff, with the periodic average in a separate integer variable. Throughout, a count in one odd residue progression differs from length times density by $O(1)$ on every subinterval. Partial summation allows monotone weights, at cost at most twice the supremum times the uniform discrepancy.

For the $Z_0$ terms expand $c_q(n)=\sum_{d\mid q}\mu(q/d)d\mathbf1_{d\mid n}$. The coefficient of any one divisibility test with $d\le Q_2$ is $O(Y^2)$, by $\varphi(dr)\ge\varphi(d)\varphi(r)$ and the sum of reciprocal totients. In $D_T$ each test $d\parallel n$ uses at most $\tau(d)$ ordinary tests by inclusion-exclusion, where $\tau$ is the divisor function. With $T_*=\sqrt{2X}$, the total normalized rounding cost from $Z_0^2$ and $D_{\sqrt n}Z_0$ is at most

$$
                       X^{-1}Y^{O(1)}(Q_2^2+Q_2 T_*),
$$

which is negligible. In particular the actual normalized square of $Z_0$ on the odd integers of $I$ is $O(Y)$.

For two tests $d\parallel n$, $e\parallel n$, the conditions are incompatible if a common prime has different exponents. Otherwise together they require $l\parallel n$ for $l=[d,e]$. On every subinterval the discrepancy from the complete-period mean, including odd parity, is at most a constant times

$$
                      \min\{\tau(d)\tau(e),\,X/l+1\}.
$$

The second estimate just counts multiples and bounds the expected count by $X/l$. Use the product of the increasing logarithmic weights at $T_*$ as an upper bound in partial summation.

If $d$ or $e$ is at most $T_*/Y^{20}$, the first estimate gives $O(Y^{-16})$ in the normalized sum since $\sum_{d\le z}\tau(d)\ll z\log(2z)$. If $g=(d,e)>Y^{20}$ it gives

$$
                       \ll Y^4\sum_{g>Y^{20}}\tau(g)^2/g^2=o(1)
$$

by $\tau(gd)\le\tau(g)\tau(d)$ and the elementary divisor bound. In the remaining range each weight is $O(1+\log Y)$. Use the second estimate. The $+1$ costs $O((1+\log Y)^2)$ after normalization. For the other term sum $1/l$ by putting $d=ga$, $e=gb$. The sum is at most

$$
 \sum_{g\le Y^{20}}\frac1g
        \left(\sum_{T_*/(gY^{20})<a\le T_*/g}\frac1a\right)^2
                       \ll (1+\log Y)^3 .
$$

This proves (7). The error there is $o(\sqrt Y)$, which suffices at zero.

## 4. Nonzero differences on the integer interval

We give the distribution estimate used to round the off-diagonal terms. Let $B,C>0$ be fixed, $J\subseteq I$ an interval and $0<|h|\le 2\sqrt X$ even. Take

$$
       L(n)=\sum_{\substack{d\mid n\\d\ {\rm odd}\\d\le\sqrt X Y^C}} b_d,
       \qquad |b_d|\le Y^C\tau(d)^C,
$$

and let $L'$ be of the same form with possibly different coefficients. Then

$$
 \frac1X\sum_{\substack{n\in J\\n\ {\rm odd}}} L(n)L'(n+h)
      =\frac{|J|}{2X}\mathbb E_* L(n)L'(n+h)+O_{B,C}(Y^{-B}). \tag{8}
$$

We include the proof for the range of moduli used here. One may smooth $\mathbf1_J(n)$ to $\psi(n/X)$ with support in a fixed compact subinterval of $(0,\infty)$, with edge widths $Y^{-D}$ in the rescaled variable and derivatives $O_j(Y^{Dj})$. Take $D$ sufficiently large in terms of $B,C$. The change costs $O(Y^{-B})$ by Cauchy–Schwarz and fixed divisor moments. In detail $|L(n)|\le Y^C\tau(n)^{C+1}$, and for fixed positive integer $k$, $\sum_{n\le3X}\tau(n)^k\ll_k XY^{2^k-1}$. This follows by majorizing by the $2^k$-fold divisor function, or directly by its Euler factors. For the complete-period average bound the absolute sum by $Y^{2C}\sum_{d,e}\tau(d)^C\tau(e)^C/[d,e]$, which is at most a fixed power of $Y$ by the Euler product up to $\sqrt X Y^C$. The same smoothing argument works for intervals shorter than an edge width.

Put $g=(d,e)$ and $d=gm,e=gn'$ with $(m,n')=1$. Only $g\mid h$ contributes, with progression modulus $2gmn'$. If $g>X^{0.001}$, the number of pairs in this range is $O(X^{0.999}Y^{2C})$ by summing over common divisors. If $gmn'\le X^{0.999}$ there are $O(X^{0.999}Y^2)$ triples by elementary divisor summation. The ordinary rounding error $O(1)$ per pair in either range suffices, since the two coefficients cost $X^{o(1)}$.

In the remaining range we explain the treatment of nonzero frequencies. The letter $n'$ denotes the second reduced divisor, unrelated to the integer being counted. That integer is $gmj$ with $j$ odd and $mj\equiv-h/g\bmod n'$. As $h/g$ is even, one may take

$$
                 j\equiv n'-2(h/(2g))\overline m\bmod 2n'
$$

where $\overline m$ is inverse to $m$ modulo $n'$. Poisson summation gives the expected zero term, and at frequency $k\ne0$ the normalized term is

$$
 \frac{(-1)^k}{2gmn'}\,
        \widehat\psi\left(\frac{kX}{2gmn'}\right)
         e\left(-\frac{kh}{2g}\frac{\overline m}{n'}\right).
$$

The convention is $\widehat\psi(t)=\int\psi(x)e(-tx)\,dx$. Since $gmn'\le XY^{2C}$, repeated integration by parts discards $|k|>X^{0.001}$ with an arbitrary power saving.

To keep the coefficients separated, partition $m,n'$ into dyadic intervals of sizes $M,N$. Apply ordinary rounding to entire boxes with $gMN\le X^{0.999}$, using the preceding count with an absolute constant if necessary. In all other boxes $gmn'\gg X^{0.999}$ throughout. Splitting into boxes in this way avoids a hyperbolic restriction on the bilinear sum. In a remaining box the smooth coefficient, including $1/(2gmn')$, costs $X^{-0.999+o(1)}$ by two-variable partial summation. Indeed its derivatives of order at most one in each variable have the same bound after multiplying by the corresponding powers of $M,N$, using rapid decay of the Fourier transform and its derivatives with logarithmic losses.

Apply [Bettin and Chandee, Theorem 1, (1.2)](https://arxiv.org/pdf/1502.00769#page=2) with the third variable supported at one and integer parameter $-kh/(2g)$. Its absolute value is $\ll X^{0.501}$, while $MN\gg X^{0.998}$. The two coefficient norms have product $\le X^{1/2+o(1)}$, $MN\le X^{1+o(1)}$ and $M+N\le X^{1/2+o(1)}$. Hence the two exponents before the smooth coefficient, apart from arbitrarily small losses, are

$$
      \tfrac12+\tfrac7{20}+\tfrac18=0.975,\qquad
      \tfrac12+\tfrac38+\tfrac1{16}=0.9375 .
$$

The bound holds for partial rectangles by restricting the coefficients. Paying for $g\le X^{0.001}$, $|k|\le X^{0.001}$ and the dyadic boxes still leaves a power saving. This proves (8).

## 5. Returning to the moving cutoff

The divisibility expansion of $D_T$ has moduli $ad$ with $a\mid d$ and $\mu(a)\ne0$. For (8) first truncate at $ad\le\sqrt X Y^{1000}$. Each ordinary coefficient is bounded by $O(Y\tau(ad))$ when grouped at its modulus. A discarded term forces divisibility by $a^2$ with $a>Y^{1000}/\sqrt2$. The union of these events has normalized size $O(Y^{-1000})$ both on $[1,3X]$ and in the complete-period calculation, by summing $1/a^2$.

The full and truncated weights are bounded absolutely by $O(Y\tau(n)^2)$ on the integers. For $Z_0$ use $O(Y^2\tau(n))$. In the complete-period calculation replace $\tau$ by the product of one plus the valuations at the odd primes involved, capped at the largest exponents in the tests. Its fixed $k$-th moment is $O_k(Y^{2^k-1})$, since each local average is at most $1+(2^k-1)/p+O_k(p^{-2})$. Thus Hölder with exponents $4,4,2$ on two weights and the exceptional set gives an error $O(Y^{-100})$ even using the eighth divisor moment. This also applies to translated weights. The complete periods can always be enlarged to include the squares in this argument.

There is no need to discretize the moving cutoff. In each unitary divisor term use

$$
 (\log(\sqrt n/d))_+
   =(\log(\sqrt X/d))_+
     +\int_{\sqrt X}^{\sqrt{2X}}\mathbf1_{d\le z}
                      \mathbf1_{n\ge z^2}\frac{dz}{z}
                       \qquad(n\in I).
$$

An identical representation holds at $n+h\in I$. The restrictions on $n$ give intervals, so (8) and the truncation estimates apply to the product by integration, with total error $O(Y^{-50})$ after normalization.

Expand the signed square in (1), still omitting $Y/\log n$. Use (7) for equal indices and the preceding comparison for distinct indices. In each complete-period main term the two cutoff parameters are $\sqrt{y-2^i},\sqrt{y-2^j}$ in the common center variable $y$, subject to membership in $I$ after each shift. Replace both by $\sqrt y$ and the integration range by $I$. The changes cost $O(X^{-1/2}Y^{O(1)})$ since the boundary layers have total length $O(\sqrt X)$, the change in any logarithmic weight is $O(X^{-1/2})$ on the overlap and the divisor moments just given apply. As $\sum|v_i|=2$ and $\sum v_i^2\ll1/Y$, we get

$$
 \frac1{2X}\int_X^{2X}\mathbb E_*
       \left|\sum_i v_i R_{\sqrt y}^0(m-2^i)\right|^2dy
                 +O\left(\frac{(1+\log Y)^5}{Y}\right)
$$

for the normalized signed square. By (6) this is $O(Y^{-1/2})$. The ordinary bound follows from (6) and (7).

Finally $D_{\sqrt n}$ has ordinary normalized square $O(Y)$ by the just proved estimate and the bound for $Z_0$. Multiplication of $D_{\sqrt n}$ by $Y/\log n$ changes it in normalized squared norm by $O(1/Y)$. Applying the signed translation average increases this cost by a factor of at most four by the triangle inequality. This proves (1) with its stated normalization.
