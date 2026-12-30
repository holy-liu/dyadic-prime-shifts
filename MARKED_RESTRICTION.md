# Restricting marked divisor sums to shifts of primes

The [diagonal construction](MARKED_GRAM.md) has a free logarithmic interval $J=(l,r]$, with $6/11\le l<r<55/93$. Set $b=2r-1$ and use $A(b)$ from [the product range](MARKED_SHIFT.md#1-estimate-and-ranges). We use three types of nonempty shapes, with all inequalities involving $b$ or $A(b)$ strict with fixed margins:

* One high prime with exponent in $(b,A(b))$.
* Two primes, one or both high, with the other exponent positive. When only one is high the other is below $b$.
* Two primes with exponents below $b$ whose **sum** is in $(b,A(b))$.

Each prime has exponent $\ge\epsilon_0>0$ and the total is $\le l/2$. Write $F$ for any fixed linear combination of the resulting $F_{\nu,J}$, allowing several disjoint intervals and different cells. Use $F'$ for another such combination. In this note these functions use the normalization of [formula (1)](MARKED_GRAM.md#1-the-vectors), without any further multiplier.

## 1. Estimates

Write $I=[X,2X)$, $Y=\log X$, $H_0$ fixed, $0<|h|\le H_0\sqrt X$. For some $\eta,\delta>0$, all $W\le X^\eta$, classes $v\bmod W$, and intervals $B$ with $B,B+h\subset I$,
$$
 \boxed{\displaystyle
  \sum_{\substack{n\in B\\n\equiv v\bmod W}}F(n)G(n+h)
                                  \ll X^{1-\delta},}                 \tag{1}
$$
where $G=F'$ or $L_{X^c}$ for $0\le c\le c_0<6/11$. Also, for a set $\mathcal H$ of distinct nonzero shifts in this range with $|\mathcal H|\le X^{\delta_0}$ for some $\delta_0>0$, and arbitrary complex $v_p$, one has
$$
 \boxed{\displaystyle
  \sum_{h\in\mathcal H}\frac1{\mathcal R(h)}
     \left|\frac Y{2X}\sum_{p\in I\cap\mathbb P}v_p F(p+h)\right|^2
          \ll Y\left(\frac YX\sum_{p\in I\cap\mathbb P}|v_p|^2\right),
       \qquad \mathcal R(h)=|h|/\varphi(|h|).}                        \tag{2}
$$
For (2) extend $F$ by zero off $I$. The parameters may depend on the fixed choices. There is no uniformity claim as the cells or the margins shrink.

## 2. The product split after expansion

First replace the left side of (1) by interval length times the complete-period mean with a power saving. In (1) of [the diagonal construction](MARKED_GRAM.md#1-the-vectors), write $D=dR$, where $d$ is selected in the divisor condition and $R$ is omitted. Fix the omitted primes and their cells. The cost for summing them is bounded since the coefficient is $\mu(d)/R$ and the prime harmonic sums are bounded. For a repeated cell one may use ordered distinct pairs and a factor $1/2$. The restriction against equality with a fixed omitted prime is imposed on the selected prime.

The actual divisor has form $d k$ with $k$ carrying a Möbius coefficient. Its exponent is at most $r'=r-s_R$. The ramp weights depend on $s_d+s_k$ after $R$ is fixed. The total coefficient at any divisor is $X^{o(1)}$ by the divisor bound. At primes dividing $W$ it is supported on squarefree exponents by taking $\eta<\epsilon_0$. Here are all possibilities for the specified factor of this divisor.

* For one high prime, or two primes with a high prime retained in $d$, use that high prime. When the other is retained, incorporate it into $l'$ in a product $m l'$ with $m$ the high prime. If both high primes come from the same cell, the excluded equality between them can be removed with a power saving. It forces a square of a prime $\ge X^{\epsilon_0}$ in the divisor. The actual count is bounded by $X^{o(1)}\sum_{p\ge X^{\epsilon_0},\ p^2\le2X}(X/p^2+1)$, and the period term follows from the divisor estimate at the end of [the statement of the product bound](MARKED_SHIFT.md#1-estimate-and-ranges) with $p^2$ in place of $m$. For two different cells the separation is exact.
* When two low primes are both retained use their product as $m$. The number of representations is bounded. If only one remains, its exponent is $s_D-s_R>b-s_R\ge 2r'-1$ and is below $A(b)$. When the high prime of a high-low pair has been omitted, $r'<1-r<1/2$.
* Whenever $d=1$, the exponent bound is also $r'<1-r<1/2$.

If a specified factor has a prime in common with $h$, use the same cost with that prime in place of $m$, summing over the $O(1)$ possible large prime divisors of $h$. Otherwise the required coprimality holds. The product restrictions and ramps separate with $X^{o(1)}$ cost by the rank argument of [the product estimate](MARKED_SHIFT.md#1-estimate-and-ranges). In the case $m$ is one prime from a pair the exponent of the full divisor is $s_m+s_{l'}$. Any restrictions on the other prime in $l'$ are implemented inside its coefficient.

For two marked sums choose the larger effective upper exponent $r'$ of the two expansions. If both sides are below $1/2$ by a fixed amount then rounding each progression separately suffices. Otherwise use the side with the larger bound, with $r'$ raised to $1/2$ if necessary. That side has a specified factor with exponent in $(2r'-1,A(2r'-1))$ with fixed margins, by the cases above and monotonicity of $A$. In the cases explicitly below $1/2$ by the high prime omission or $d=1$, use their uniform gap to choose the rounding threshold. The [product estimate (2)](MARKED_SHIFT.md#1-estimate-and-ranges) applies. This argument involves a compact set of parameters with uniform slack, so its saving is independent of the chosen omitted primes.

For the unmarked partner $L_{X^c}$, first split its divisors into dyadic lengths. If the length exponent is at most the marked bound raised to $1/2$ plus a sufficiently small fixed amount, use the same product estimate, enlarging its upper exponent slightly within the margins. In the two omission cases with bound $<1-r$ use rounding directly since $c\le c_0<6/11$.

In the remaining blocks the unmarked Möbius divisor is longer by a fixed power. Both bounds are at most $c_0$ up to dyadic endpoint losses. Use the [split on the longer Möbius divisor](SIX_ELEVENTHS.md#2-the-split) with the [small progression argument](PROGRESSIONS.md#1-a-small-extra-modulus). Here are the details of why the arbitrary shorter coefficients cause no change. After removing parts supported on $W$ and the common $g\mid h$ the longer variable $z$ still has a Möbius coefficient with fixed coprimalities and a dyadic interval, by taking $\eta$ small enough. The shorter variable $q$ carries the original arbitrary coefficient evaluated at its restored divisor. It is bounded by $X^{o(1)}$. Only $z$ is split by its gcd with $h$ and the Möbius identity. In the free case the completion bound is summed in absolute value over $q$ and uses no cancellation in its coefficients. In the product case the two reciprocal estimates and the fourth moment allow arbitrary coefficients on $q$. The [three exponent ranges](SIX_ELEVENTHS.md#3-exponents-for-the-three-ranges) are unchanged since the sum of the upper exponents is at most $2c_0<12/11$. The logarithmic weight on the unmarked divisor uses partial summation on the dyadic interval. This proves the claimed discrepancy bound in every case.

## 3. The period vanishes to power accuracy

For the periodic expression $F$ write its Ramanujan expansion as $\sum_q b(q)c_q(n)$, where $c_q$ is the Ramanujan sum. From the divisor coefficients $\lambda(f)$ one has
$$
        b(q)=\sum_{q\mid f}\frac{\lambda(f)}f\ll X^{o(1)}/q .
$$
Here the sum means over all multiples $f$ of $q$ in the support. Each term of (1) of [the construction](MARKED_GRAM.md#1-the-vectors) for fixed $D$ has after summing over $d\mid D$ the inner factor
$$
                   \sum_{d\mid D,\ q\mid dk}\mu(d)
$$
at fixed $k$, since the outside $d$ cancels the divisor denominator. This vanishes if some prime of $D$ does not divide $q$. In particular $b(q)=0$ below $X^{\epsilon_0}$. The other weight has the same crude bound on its coefficients.

Both denominators are squarefree on the primes of $W$. Factor off their parts dividing $W$ and average over the remaining coprime parts as in [the progression calculation](PROGRESSIONS.md#3-distinct-positions). This gives the upper bound
$$
        \frac{X^{o(1)}}W\sum_{q\ge X^{\epsilon_0}/W}
                    \frac{|c_q(h)|}{q^2}\ll X^{-\epsilon_0+o(1)}
$$
for the period mean, using $\sum_{q\ge R}|c_q(h)|/q^2\ll \tau(|h|)/R$ for $h\ne0$. Ramanujan orthogonality and this tail bound allow arbitrary prime powers outside $W$. This completes (1). The same absence of small denominators gives $\widehat F(j/W+v/X)=o(X)$ for fixed $W$ and bounded $v$, since the period mean in each such class is zero and rounding and partial summation cost $O_W(X^{55/93+o(1)})$.

## 4. Restriction

Use the [smooth prime majorant argument](PRIME_RESTRICTION.md#2-proof). The off-diagonal terms after inserting $W_\phi(n)^2$ and expanding two short divisors are covered by (1) for $F,F'$. The required diagonal bound is
$$
        \sum_{n,n+h\in I}|W_\phi(n)|^2 |F(n+h)|^2
                              \ll X\mathcal R(h).                     \tag{3}
$$
To verify it, use the [two-frequency square estimate](PRIME_DIAGONAL.md#3-applying-the-square-estimate), keeping the absolute values in the angular integrals. For any $n'\in I$, Fourier inversion of a cutoff ramp as there gives
$$
     |F(n')|/Y\ll
       \int_{\mathbb R}\frac1{(1+|s|)^2}
          \prod_{\substack{p\mid n'\\p<X^{\epsilon_0}}}
                         |1-e^{is\log_X p}|\,ds .
$$
Indeed each selected $d\mid n'$ has at most two primes above the threshold and only boundedly many such $d$ are possible. The omitted prime sums with weight $1/R$ are bounded uniformly. The prime factors of $n'/d$ above the threshold cost a bounded factor, and the small ones are unchanged. The Fourier bounds for the ramp are uniform in its exponent. In the proof of the two-frequency estimate the local function at these large primes is now 1, changing the exponent $J(s,t)$ there by $O_{\epsilon_0}(1)$ by Mertens. Its integrated bound therefore still proves (3).

Take the two short majorant divisors at most $X^\kappa$ with $2\kappa<\min(\eta,\delta/2)$. Equation (1) saves a power even after summing all these pairs. Summing the off-diagonal errors over $X^{\delta_0}$ columns with $\delta_0$ sufficiently small, then applying duality exactly as in [the prime restriction estimate](PRIME_RESTRICTION.md#2-proof), gives (2).
