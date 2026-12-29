# Testing a square against a condition at a different position

This note supplies the arithmetic estimates for [absolute pair counts](ABSOLUTE_PAIRS.md). The position carrying the square may contain factors shared with the shift. The conditions at the second position include a **lower bound on its number of distinct prime divisors**. We explain why counting only primes outside the shift is sufficient for that part of the test.

## 1. The two sides of the estimate

Write $I=[X,2X)$, $Y=\log X$, $\ell=1+\log Y$, $R(n)=|n|/\varphi(|n|)$ for $n\ne0$, $P^-$ for the least prime divisor and $\omega$ for the number of distinct prime factors. Use functions supported on $I$ with zero extension. Take any nonzero integer $|h|\le X$. In this note

$$
                  [U,W]_h=\frac1X\sum_n U(n)W(n+h).
$$

All constants below are uniform in $h$. Put $\alpha=1.01$. The allowed tests $W$ and their costs $w$ are as follows. In the table $0<a\le10^{-5}$, $aY\ge 1/4$ and $L=\log(1/a)$.

| $W(n)$ on $I$ | $w$ |
| --- | --- |
| $\min(1,\log P^-(n)/(aY))^\alpha$ | $1/a$ |
| $\mathbf1_{P^-(n)\ge X^a}$ | $1/a$ |
| $\mathbf1_{P^-(n)\ge X^a,\ \omega(n)>K}$ | $a^{-z-0.0001} z^{-K+0.0009L}$ |

In the last row $z=1.3$ or $8/3$, $0\le K\le12L$. We may require $a$ sufficiently small by an absolute constant in this row. The upper restriction on $K$ just ensures the cost is at worst polynomially small in $Y$.

**Testing lemma.** Let $U\ge0$ with $U(n)\ll Y^{10}\tau(n)^{10}$ where $\tau$ is the divisor function. Suppose for some $u\ge Y^{-10}$ that

$$
 \frac1X\sum_{n\in I}U(n)R(n)\ll Yu,\qquad
      \sum_{q\le X^{1/20}}\mathcal E_q(U)\ll_M XY^{-M}
                       \quad\text{for every fixed }M>0.             \tag{1}
$$

Here $\mathcal E_q$ is [the maximal discrepancy on unit classes](UNITARY_MOMENTS.md#1-a-maximal-estimate). Then

$$
                         \boxed{[U,W]_h\ll R(h)u w.}               \tag{2}
$$

We also prove (2) for a specific positive square majorant that need not be tested by (1). Its proof in §5 uses a free variable of length at least $X^{1/8}$.

## 2. Discarding many prime factors shared with the shift

For the last row of the table let $\mathcal P$ be the primes $p\mid h$, $p\ge X^a$. Outside a set of $O_M(XY^{-M})$ integers $m\in I$ for every fixed $M$,

$$
                  \#\{p\in\mathcal P\mid p\text{ divides }m\}
                                      \le 0.0009 L.                 \tag{3}
$$

If $L\le(\log Y)/2$, then $p\ge\exp(\sqrt Y)$ and there are $O(Y)$ candidates. This gives the claim by counting multiples. Otherwise fix $T>1$. The average of $T$ raised to the count on the left is bounded by

$$
                   2\prod_{p\mid h}(1+(T-1)/p)\ll_T\ell^{O_T(1)}
$$

by expansion over squarefree divisors, counting multiples up to $2X$ and using Mertens' estimate, splitting the primes at $Y^2$. Markov's inequality gives a factor at most $Y^{-0.00045\log T}$. Choose $T$ sufficiently large in terms of $M$. This proves (3). With $m=n+h$ the lost mass against $U(n)$ is still smaller than any power of $1/Y$ by Cauchy–Schwarz and the fixed divisor moments. The argument is uniform even for a shift with many small prime divisors.

## 3. Short divisors and the positive sieve

Use the [short list construction](ROUGH_MOMENTS.md#3-short-lists-of-prime-divisors) for $m\in I$ in the third test, applied only to primes $\ge X^a$ outside $2h$. The prime 2 is irrelevant for even $h$. For odd $h$ it can remove at most one more prime, costing a bounded factor $z$. By (3), up to this factor and the discarded set,

$$
 W(m)\le z^{-K+0.0009L}\mathbf1_{P^-(m)\ge X^a}
                          \sum_{d\mid m} b_d ,
$$

where $b_d\ge0$ are supported on squarefree $d\le X^{1/100}$ composed of primes $\ge X^a$ outside $2h$. For every fixed $C$,

$$
      b_d\ll Y^{O(1)}\tau(d)^{O(1)},\qquad
      \sum_d b_d\,R(d)^C/d\ll_C a^{-(z-1+0.0001)} .                 \tag{4}
$$

Here the first bound just expresses fixed polynomial growth and can use absolute constants. For details choose $\eta=1/1000$, $U_0=L^2$, $x=z^{1/\eta}$. On prime factors at least $X^{1/U_0}$ use the smallest $\lfloor\eta v\rfloor$ of $v$ available divisors that are prime. This gives the weights $x\cdot x^{\omega(d)}$ up to $(2X)^\eta$. On the lower range use the ordinary subset expansion with weights $(z-1)^{\omega(d)}$ up to $X^\eta$ and the additional weights $x2^{1-\eta^2U_0}(2x)^{\omega(d)}$ up to $(2X)^\eta$ for the case $v>\eta U_0$. Multiply the two sums. This is the same positive majorization as in the cited construction. The reciprocal sum on the upper range costs $\exp(O(1+\log U_0))$. The lower range costs $O(\exp((z-1)L))$ plus $\exp(-\eta^2 U_0\log 2+O(L))$. The factors $R(d)^C$ change each local coefficient by a relative $1+O_C(1/p)$, of bounded total extra cost. Absorb the logarithmic losses in $a^{-0.0001}$ to get (4).

In the second row use only $d=1,b_1=1$ without the power of $z$. For the first row integrate the second condition with $X^{a t}$ in place of $X^a$ against $\alpha t^{\alpha-1}dt$ on $[0,1]$. In the sieve estimates allow $atY<1/4$ with the factor $1/(1+atY)$.

For each fixed roughness cutoff $X^\beta$, $\beta=a$ or $at$, omit the primes dividing $2h$. Use the [dyadic Bonferroni majorant](ROUGH_MOMENTS.md#2-counting-with-prescribed-divisors) for avoidance of the remaining primes below $X^\beta$. Its terms are $c_e\mathbf1_{e\mid m}$ with $e\le X^{8\beta}$ squarefree and $|c_e|\le1$. The integers $d,e$ involve disjoint prime ranges, so $q=de$ determines both, and $(q,h)=1$. The expansion is used only after making the nonnegative majorization.

## 4. Testing by distribution in progressions

Apply (1) at each $q=de$ to $n\equiv-h\bmod q$, on the overlap of the two intervals. The total error after division by $X$ is $O_M(Y^{-M})$ for any fixed $M$, including the coefficients in (4). To see the latter point, (2) of [the distribution proof](UNITARY_MOMENTS.md#2-two-preliminary-estimates) gives

$$
 \mathcal E_q(U)\ll (X/q)Y^{O(1)} .
$$

Bound the sum of $|b_d c_e|\mathcal E_q(U)$ by Cauchy–Schwarz with one factor $(\sum_q\mathcal E_q(U))^{1/2}$. In the other use this last estimate and the fixed reciprocal divisor moments. The factor $z^{-K+0.0009L}$ is at most a fixed power of $Y$.

At a fixed $n$ the main term from $d$ has the extra factor $\mathbf1_{(n,d)=1}/\varphi(d)$ and the sieve has mean

$$
             \sum_e c_e\frac{\mathbf1_{(e,n)=1}}{\varphi(e)}
                   \ll \frac{R(h)R(n)}{1+\beta Y}.
$$

Indeed this is exactly the independent-event calculation in [the critical interval argument](CRITICAL_WINDOW.md#4-sieving-the-squared-sum), omitting primes of $n$ or $2h$ and using Mertens' estimate with the variable cutoff. Combining with (4) for $C=1$ and the first bound of (1) proves (2) for the two indicator tests. Finally
$\int_0^1 \alpha t^{\alpha-1}/(1+atY)\,dt\ll 1/(aY)$ since $\alpha>1$. This proves the first row as well.

## 5. Direct test for two nearby divisors

Let $\delta>0$ be sufficiently small, put $b=\delta^{1.0204}$, $bY\ge1/4$, and $H=\log(1/\delta)$. Take $\delta Y\to\infty$, as is automatic uniformly in this range. Let $M(n)$ count $d\parallel n$ with $|\log d/\log n-1/2|\le4\delta$. The following choice of $U$ satisfies (2) for all three tests, and also has ordinary mean $\ll Yu$,

$$
 \begin{aligned}
 U(n)&=\mathbf1_{P^-(n)\ge X^b}\, 2^{-\omega(n)}M(n)^2,\\
 u&=\frac{\delta^2 (1+H)^2}{Y^2 b^2}.                              \tag{5}
 \end{aligned}
$$

This follows by incorporating the sieve into [the count with two nearby divisors](THIN_STRIPS.md#4-two-nearby-divisors). We give the details as a loss of a power of $Y$ in this argument would matter. For the two divisors write $n=ABCD$ with divisors $AB,AC$ and pairwise coprime factors. Use $v(E)=\log E/Y$. We have

$$
        |v(A)-v(D)|,\ |v(B)-v(C)|\le 9\delta .
$$

One pair has both coordinates at least $1/8$ for small $\delta$. By symmetry use $A,D$ as that pair. We can now drop the coprimalities with an upper bound, keeping the split weight $\prod_E 2^{-\omega(E)}$. Each of the four factors has least prime divisor at least $X^b$ with 1 allowed.

For $N=ABC$ fixed in a contributing range, the interval $ND\in I$ has length $X/N\ge X^{1/8}/2$. We claim

$$
 \sum_{\substack{ND\in I\\P^-(D)\ge X^b}}
                   2^{-\omega(D)} W(ND+h)
       \ll \frac{X}{N Y\sqrt b}\frac{R(h)R(N)w}{Y},                \tag{6}
$$

where in the third row the exceptional values discarded in (3) are omitted from this sum. They are treated in the original average before dropping the coprimalities since $U(n)\le \tau(n)^2$. The ordinary sum with $W$ replaced by 1 costs $\ll X/(NY\sqrt b)$.

To prove (6), for each $d$ of §3 require $d\mid ND+h$. This is impossible if $(d,N)>1$ and gives one class for $D\bmod d$ otherwise. Its interval has length $O(X/(Nd))$ and $X/(Nd)\gg X^{1/8-1/100}$. In that progression impose the following penalties on the residue classes of $D$ at odd primes $p<X^{1/1000}$.
* For $p\nmid d$ penalize $D\equiv0\bmod p$ by 1 for $p<X^b$ and by $1/2$ for larger primes.
* For $p<X^\beta$ with $p\nmid Nh$ penalize $ND\equiv-h\bmod p$ by 1. These primes do not divide $d$, and the class is different from zero.

These penalties give an upper bound after dropping the other factors $1/2$. Use [the two-class positive sieve](SHIFTED_SUPPORT.md#2-a-positive-sieve-with-two-kinds-of-residue-classes) in the progression parameter. The proof there applies for any interval of length $\gg X^{1/8-1/100}$ since rounding costs $O(X^{8/1000+o(1)})$. The survival factor at two distinct classes is at most the product of their two separate survival factors. Mertens' estimate gives

$$
        \ll \frac{R(d)}{Y\sqrt b}\,
                   \frac{R(N)R(h)}{1+\beta Y}
$$

for the combined density. In the first factor the cost up to $X^b$ is $O(1/(bY))$, and the remaining primes give $O(\sqrt b)$. Here $b$ is sufficiently small and $bY\ge1/4$. Omitting an odd prime in either sieve costs at most $(1-1/p)^{-1}$ in that factor. Sum the weighted progression estimates using (4), and integrate for the first row if necessary. This proves (6), including the ordinary estimate by keeping only the first penalty.

For these $N$ one has $R(N)\ll1+H$. If $X^b>Y^2$ this follows by counting the prime divisors. Otherwise $bY\le2\log Y$ gives $\ell\ll1+H$ and we can use the usual $R(N)\ll\ell$. To sum (6) divide by $X$ and use the mass $2^{-\omega(E)}/E$ on the remaining rough factors. By [the reciprocal interval estimate (6)](THIN_STRIPS.md#4-two-nearby-divisors), with $b$ as the roughness exponent, the mass of $A$ for fixed $B,C$ is $O(\delta/\sqrt b)$ since $v(A)\ge1/8$ and it lies in a log interval of length $O(\delta)$. The mass of $B,C$ with $|v(B)-v(C)|\le9\delta$ is $O((1+H)\delta/b)$ by the same dyadic summation as there. That argument only uses $b\le\delta$ and $bY\ge1/4$. The product gives exactly (2) with (5), and the bound for the ordinary mean follows in the same way.
