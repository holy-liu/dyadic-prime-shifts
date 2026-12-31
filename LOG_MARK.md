# A second coordinate supported on four or more prime factors

The [first determinant](COMPOSITE_COLUMNS.md) keeps the original semiprime weights and cancels pairs of equally marked triples. Here we change the weights. A logarithmic mark lets us remove **every** three-factor output from the second coordinate, at a cost tending to zero in the mixed entries. The first coordinate still allows three factors. The criterion below concerns the fixed split. It does not prove a lower bound on the original determinant.

## 1. Statement

Use $Y,I_*,h,U_h,T,P,A$ from [the first calculation](COMPOSITE_COLUMNS.md#1-a-larger-obstruction-under-failure), without conditioning on a column. Take $0<\epsilon<1/20$ fixed, $N=\sqrt X/Y^C$ for a sufficiently large fixed $C$ and $M=e^{\sqrt Y}$. Use the functions
$$
 \begin{aligned}
 H(x)&=\sum_{d\mid x,\ d\le N}\mu(d),\\
 G(x)&=\sum_{\substack{p\mid x,\ p\ {\rm prime}\\X^\epsilon\le p\le N/M}}
        8\frac{\log p}{Y}\sum_{\substack{m\mid x/p\\m\le N/p}}\mu(m),\\
 R(x)&=-\mathbf1_{\Omega(x)\ge3}H(x),\\
 V(x)&=-\mathbf1_{\Omega(x)\ge4}\big(4H(x)+G(x)\big).
 \end{aligned}
$$
Let $S_\epsilon$ be supported on products of distinct primes $p<r$ with $p\ge X^\epsilon$, with value $8\log p/Y$, and set $W=4P+S_\epsilon$.

We obtain, uniformly in $h$,
$$
 \begin{aligned}
 T(R,R)&=A+o_\epsilon(1),\\
 T(R,V)&=T(P,W)+O(\epsilon)+o_\epsilon(1),\\
 T(V,R)&=T(W,P)+O(\epsilon)+o_\epsilon(1),\\
 |T(V,V)|&\ll_\epsilon 1 .
 \end{aligned}                                                       \tag{1}
$$
The constants multiplying $\epsilon$ are absolute. The order of limits is first $X\to\infty$ and then $\epsilon\downarrow0$. In fact the mixed error proof only needs a fixed small upper bound on $\epsilon$.

Put
$$
    \mathcal L_{X,\epsilon}=\mathbb E_h\big[T(R,R)T(V,V)-T(R,V)T(V,R)\big].
$$
The [improved half-penalty bound](COMPOSITE_COLUMNS.md#1-a-larger-obstruction-under-failure) gives
$$
               T(P,W),\ T(W,P)\ge 0.456.                           \tag{2}
$$
Indeed doubling that test gives coefficient two on primes, one on semiprimes with smaller factor exponent in $[1/8,11/40)$ and two for exponent at least $11/40$. The coefficients of $W$ dominate these since $8/8=1$ and $8\cdot11/40=2.2$.

If $\mathbb E_h A\to0$ along a sequence $X_i$, (1) and (2) give
$$
           \boxed{\displaystyle
            \limsup_{\epsilon\downarrow0}\limsup_{i\to\infty}
              \mathcal L_{X_i,\epsilon}\le -0.207936 .}            \tag{3}
$$
For the first product use the fixed-$\epsilon$ bound before passing to the outer limit. For the mixed product use the positive lower bound $0.456-O(\epsilon)-o_\epsilon(1)$ on each factor. Thus a strict lower bound above $-0.207936$ for $\liminf_{\epsilon\downarrow0}\liminf_X\mathcal L_{X,\epsilon}$ would prove the fixed split.

In the row expansion of $\mathcal L_{X,\epsilon}$ both outputs at each end must have at least three prime factors, and **at least one of the two at each end must have four or more**. This is a different test from $\mathcal D_X$. The numerical thresholds are on different scales.

## 2. The three-factor term

Let $V_0=-\mathbf1_{\Omega\ge3}(4H+G)$ and $E=V_0-V$. The [comparison argument](COMPOSITE_COLUMNS.md#3-correlations-with-at-least-one-divisor-sum) for $(R,V_0)$ gives the table for $(P,W)$ up to $o_\epsilon(1)$ in all entries. Here there is no $q$ congruence, all divisor moduli are at most $N$, and the double-divisor rounding costs $O(N^2/U_h)$. Replace the fixed lower exponent $1/8$ in the distribution estimates by $\epsilon$. All marked coefficients are bounded and the multiplicity of marks on one divisor is $O_\epsilon(1)$. The omitted semiprime strip has reciprocal weight $O(1/\sqrt Y)$ and the two-position upper bound in that strip uses a fixed sieve exponent smaller than $\min(\epsilon,1/100)$. These are the only changes needed for that comparison.

Write a triple as $x=prs$ with primes $p\le r\le s$. By the dominant-prime cancellation, $E$ vanishes unless $pr>N$, so
$$
           s\le 2X/N,\qquad r\ge\sqrt{N}> X^{0.24}
$$
for large $X$. The weight $E$ is absolutely bounded since a triple has at most eight divisors. Repetitions force a squared prime at least $X^{0.24}$ in the factorization, so they are negligible in all correlations here by the divisor bound $X^{o(1)}$.

For distinct factors and $s\le N/M$ one has $H=-2$, and the marked divisor sum uses only the single primes. Thus
$$
      E(x)=8(1-\log x/Y)+8\,\mathbf1_{p<X^\epsilon}\log p/Y.         \tag{4}
$$
In particular its absolute value is $O(b(p))$ with
$$
        b(p)=1/Y+\mathbf1_{p<X^\epsilon}\log p/Y .
$$
Call these triples regular. The others that contribute must have $N/M<s\le 2X/N$. Call this the boundary range. Its reciprocal prime sum is $O(1/\sqrt Y)$. We must control the boundary contribution even when $p$ is small. Merely estimating the size of the set would lose a logarithm on passing to $T$.

## 3. Absolute estimates against products

First take the other output to have no prime below $X^{1/20}$, with weight of absolute value at most a constant. Then
$$
        T(|E|,\mathbf1_{\rm rough}),\quad T(\mathbf1_{\rm rough},|E|)
                     \ll \epsilon+o(1).                           \tag{5}
$$
For a regular triple fix $p,r$ and vary the prime $s$. The length scale $X/(pr)$ is at least a constant times $X^{0.24}$ in any nonempty range. Sieve $s$ and $prs\pm2h$ to $X^{1/100}$ to obtain $O(U_h/(pr))$. If $p$ divides $2h$ and is below the sieve threshold the other output cannot be rough. Otherwise the extra local factor for a small $p$ in the leading coefficient is bounded by an absolute constant. Primes dividing $2h$ give the usual singular factor. This is the [two-form Selberg calculation](COMPOSITE_COLUMNS.md#4-removing-the-semiprime-strips) with no column restriction. The sum of $1/r$ for $r\ge X^{0.24}$ up to $2X$ is bounded and
$$
                 \sum_{p\le2X} b(p)/p\ll\epsilon+(\log Y)/Y .
$$
For the boundary range fix $p,s$ and sieve in $r$, again of scale at least a constant times $X^{0.24}$. The reciprocal sums now cost $O((\log Y)/\sqrt Y)$.

We also need bounds with the other output a triple from $E$, or a semiprime from $S_\epsilon$. For the semiprime one may just sieve at an exponent smaller than $\epsilon$, with a constant depending on $\epsilon$. For two triples the following direct check gives $T(|E|,|E|)\ll 1$.

If one triple is rough, use (5). Otherwise let $p,p'<X^{1/20}$ be the smallest factors. If either triple is in the boundary range, put that triple first. Fix $p$ and one large factor as before, writing their product as $m$ and the remaining prime as $u$. Require $p'\mid mu\pm2h$. If $p'\ne p$ it does not divide $m$. The class of $u$ modulo $p'$ must be nonzero, since $u>X^{0.24}$. Sieve $u$ and $(mu\pm2h)/p'$ on this progression. The length scale is $\gg X^{0.19}$. In the progression variable the determinant of these forms is $\pm2h$ up to sign. At primes dividing the leading coefficients the only possible extra small primes are $p,p'$, giving bounded factors or an empty sifted set. The count is $\ll U_h/(mp')$. For $p'=p$ one needs $p\mid 2h$. Sieve $u$ and $(m/p)u\pm 2h/p$ without a progression restriction, giving $\ll U_h/m$. The singular factor for $2h/p$ is bounded by that for $2h$ up to an absolute factor, with an empty sifted set in the inadmissible case.

If either triple is in the boundary range, use the two unrestricted small-prime reciprocal sums and the boundary sum, costing $O((\log Y)^2/\sqrt Y)$. Otherwise the two sums carry $b(p),b(p')$, giving a bounded cost. On the diagonal $p=p'$ use one sum with the other weight bounded. This proves the required bound.

## 4. Divisor sums against the three-factor term

We finally need $T(H,E),T(G,E)$ and their reversals to be $o_\epsilon(1)$. The exceptional-prime deletion in the [earlier comparison](COMPOSITE_COLUMNS.md#3-correlations-with-at-least-one-divisor-sum) requires care here since $p$ can be small.

Write $x$ for the triple and $d\mid x\pm2h$ for the divisor. The coefficients on $d$ are $O_\epsilon(1)$. If a prime $\ell\mid (d,2h)$ exceeds $Y^{10}$ then $\ell\mid x$. The contribution before division by $U_h$ is at most
$$
      O_\epsilon\left(\sum_{\substack{\ell\mid2h\\\ell>Y^{10}}}
                  (XY/\ell+N)\right)
       =o_\epsilon(U_h)
$$
by summing $O(X/d+1)$ over multiples of $\ell$. For the rest the gcd $g=(d,2h)$ is either one or a single prime $p\le Y^{10}$, since the triple has two large factors. We already discarded repetitions.

For $g=1$ use the convolution discrepancy estimate on $x$ modulo $d$ in the reduced class $\mp2h$. Keep the coprime mass in the main term. Upon summing first in $d$, each $x$ then has the extra restriction $(d,x)=1$. The Möbius estimate of [Section 3 of the comparison](COMPOSITE_COLUMNS.md#3-correlations-with-at-least-one-divisor-sum) is uniform with $x$ included in the excluded primes, so this main term is negligible. For a mark $l$ in $G$ apply the estimate to the inner divisor after removing $1/\varphi(l)$, discarding multiples of $l$ in that inner divisor at total cost $O_\epsilon(Y^{O(1)}X^{-\epsilon})$ in the coefficient.

For $g=p\le Y^{10}$ write $x=pw$, $d=pf$. No such $p$ is marked when $X$ is large. The coefficients vanish if $p\mid f$, and otherwise equal the negatives of the corresponding coefficients on $f$ with cutoff $N/p$ and the same mark interval. The variable $w$ is the product of the two large primes and lies in the reduced class $\mp 2h/p\bmod f$. Here $(f,2h)=1$ by the gcd condition and $p\nmid f$. Apply the same argument on the scale $X/p$ with moduli
$$
                f\le N/p\le \sqrt{X/p}/Y^C .
$$
The inner length for a mark $l$ is $N/(pl)\ge M/p\ge M^{1/2}$, still sufficient. All coprimality restrictions can be included in the Möbius estimate. The number of choices for $p\mid2h$ is $O(Y)$.

For clarity, the convolution discrepancy just used follows from the same [general Bombieri–Vinogradov theorem](https://terrytao.wordpress.com/2015/01/10/254a-notes-3-the-large-sieve-and-the-bombieri-vinogradov-theorem/) as in the comparison. In boxes of ratio $1+Y^{-K_0}$ separate one large prime as the unrestricted variable. The other variable has scale at least $X^{0.24}$ and bounded divisor multiplicity. For $g=p$ the two large primes alone suffice. The coefficients of $E$ on distinct triples are sums of bounded terms involving tests on individual factors and pair products against $N$, and logarithmic weights on a single marked prime. Choose the free large prime separately for each term so it carries no logarithmic weight. The two large primes permit this even if the third prime is tiny. Insert exact endpoints for the individual cuts. Ties of the large factors and product boundary strips are handled as in the earlier box argument. For a pair product within relative $O(Y^{-K_0})$ of $N$, summing first over the smaller integer up to $O(\sqrt N)$ gives $O(NY^{1-K_0}+\sqrt N)$ possible pairs. The third factor has $O(X/N)$ choices. With one small prime fixed the same bound suffices. Thus these strips are negligible after Cauchy–Schwarz with the divisor second moment. One chooses the box accuracy, then the discrepancy saving, then $C$. All the estimates allow the polynomial losses from the small $p$ split.

This proves the claimed divisor correlations. Using $R=P+J-H$ now gives $|T(R,E)|,|T(E,R)|\ll\epsilon+o_\epsilon(1)$ by (5). Using $V_0=4(P+J-H)+S_\epsilon^0-G$, with the same upper cut $N/M$ on the smaller prime in $S_\epsilon^0$, gives $|T(V_0,E)|,|T(E,V_0)|\ll_\epsilon 1$. The estimates on $T(|E|,|E|)$ and the table before the deletion prove (1).

The argument isolates a four-factor restriction in the second coordinate. The weights on these products can still have either sign. We have no estimate excluding the negative correlation in (3).
