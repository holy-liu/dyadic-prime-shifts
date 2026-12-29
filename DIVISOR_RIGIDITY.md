# Rigidity of short divisor coefficients on products of large primes

The [odd composite formula](ODD_FACTORS.md) has alternating signs on some regions with three, five and more prime factors. Here is a reason that changing the coefficients in the short divisor sum cannot freely change those values. We only assume small **absolute** mass on products of evenly many primes. A [separate quantitative obstruction](SIGN_COST.md) works without this parity assumption.

## 1. Statement

Write $I=[X,2X)$, $Y=\log X$, $T=[0,\log 2)$ and $t_n=\log(n/X)$. Let $\mathcal S$ be the odd squarefree integers in $I$, and $\mathcal S_j$ those with exactly $j$ prime factors. Fix
$$
      1/2<\theta<1,\qquad \alpha=1-\theta,\qquad b=2\theta-1 .
$$
Consider real short divisor sums
$$
 H(n)=\sum_{d\mid n}\lambda_X(d,t_n)\quad(n\in\mathcal S),\qquad
 \lambda_X(1,t)=1,\quad \lambda_X(d,t)=0\quad(d>X^\theta).
$$
The sup norm plus total variation on $T$ for each $d$ is at most $C Y^B\tau(d)^B$ for fixed $C,B$. No regularity in $d$ is needed. In particular $H$ may use entirely different tables of coefficients at different $X$. This $H$ has value one on primes. The [smooth construction](ODD_FACTORS.md#1-definition) uses $H_\chi/Y$ in these units and fits a fixed cutoff $\theta$ slightly larger than the top of the smooth support.

Suppose
$$
       \frac YX\sum_{n\in\mathcal S_j}|H(n)|=o(1)
                       \qquad\text{for each fixed even }j\ge2.       \tag{1}
$$
Put $x(p)=\log p/Y$ and
$$
       d\sigma_X(x)=\sum_{p>2\ {\rm prime}}\frac{x(p)}p\,\delta_{x(p)}.
$$
For each fixed $r\ge1$, on compact subsets of $x_i>b,\ \sum x_i<\alpha$ we have
$$
 \boxed{\displaystyle
        \lambda_X(p_1\cdots p_r,t)=(-1)^r+o_{L^1_{\rm loc}}(1) .}       \tag{2}
$$
The measure here is $\prod_i d\sigma_X(x(p_i))\, e^t dt$ with $t\in T$. For $r=1$ the conclusion holds on the larger interval $0<x_1<\alpha$. Only (1) for $j\le r+2$ is needed in (2).

For fixed $j$, write $x_i=x(p_i)$ for the factors of $n\in\mathcal S_j$ and $x_A=\sum_{i\in A}x_i$. On compact subregions of
$$
        x_i>b,\qquad x_A\notin[\alpha,\theta]\quad\text{for every }A,
$$
the following conclusion uses counting measure $Y/X$ per integer:
$$
 \boxed{\displaystyle
   H(n)=\sum_{A\mid x_A<\alpha}(-1)^{|A|}+o_{L^1}(1).}                  \tag{3}
$$
In particular for $j=2l+1$ on a region where the largest $l$ logarithmic coordinates sum to at most $\alpha-\epsilon$ for some fixed $\epsilon>0$, the answer is $(-1)^l\binom{2l}l$. Every coordinate is at least $1-2(\alpha-\epsilon)>b$ by splitting the other coordinates in two. Subsets of size $l+1$ or larger have sum above $\theta$. Thus on these regions the composite weight $\mathbf1_{\mathbb P}-H$ has limiting values $2,-6,20,-70,\ldots$ in mean absolute error, whenever the respective regions have interior. For instance the five-factor region has interior for every $\theta<3/5$.

## 2. Leaving one prime free

On a fixed compact subinterval of the positive axis the prime number theorem with its classical logarithmic error gives
$$
             \sigma_X(J)=|J|+O_A(Y^{-A})
$$
for subintervals $J$, for each $A>0$, by partial summation. In particular this gives the mass bounds in the [deletion lemma](DELETION_SUM.md). We record how to use it when the other primes carry arbitrary coefficients.

Take ordered primes $p_1,\ldots,p_k$ with logarithms $x_i$ in a fixed compact set $K$ in the positive orthant, $s=\sum x_i$ bounded away from one on the lower side, so $1-s\ge\delta>0$. Append a prime $q$ with $n=q\prod p_i\in I$. Then $x(q)=1-s+t_n/Y$. For a function $G(p_1,\ldots,p_k;t)$ independent of $q$ except through $t$, of sup norm and variation at most a fixed power of $Y$ up to constants, we have
$$
 \begin{aligned}
 &\frac YX
  \sum_{\substack{x\in K,\ n\in I\\p_1,\ldots,p_k,q\ {\rm distinct\ odd\ primes}}}
       G(p_1,\ldots,p_k;t_n)\ x(q)\prod_i x_i\\
 &\qquad=\int_K\int_T G(p_1,\ldots,p_k;t)e^t dt\,d\sigma_X^k(x)
                    +O_A(Y^{-A}).                                   \tag{4}
 \end{aligned}
$$
Inside the discrete integral use the prime of each atom. Indeed the left side is the product prime measure with multiplier $Ye^{t_n}$, since $n=Xe^{t_n}$. Use the interval estimate only for $q$ and change variables from $x(q)$ to $t=Y(s+x(q)-1)$. The multiplier including the endpoints has variation polynomial in $Y$. Repeated prime coordinates cost $O(Y^C X^{-\delta'})$ for some $\delta'>0$ by the largest atom bound on these compact ranges. The same formula holds with absolute values, since taking an absolute value does not increase variation. On these regions the logarithmic weights on the left are bounded above and below by positive constants.

Conversely, a known $o(1)$ integral of an absolute coefficient error on compact subsets in (2) can be used on a product of more primes. Select one of the complementary primes as $q$ in (4) and integrate the other complementary variables over bounded ranges away from zero. The estimate used this way is an upper bound, so restrictions may be enlarged to compact supersets leaving $q$ bounded away from zero and the selected variables in the domain of (2). A finite cover by small boxes suffices. This argument permits the transfer of errors depending on any proper subset of the prime factors.

## 3. Recovery by induction

For $r=1$ use $p_1q$ with $x_1$ in a compact subinterval of $(0,\alpha)$. Here $x(q)>\theta$ with a gap, so $H=1+\lambda_X(p_1,t_n)$. Equations (1) and (4) give (2).

Suppose now $r\ge2$. Write $c_r(p_1,\ldots,p_r;t)=\lambda_X(p_1\cdots p_r,t)-(-1)^r$.

* If $r$ is odd, take any compact subset in (2) and again append one prime $q$ with exponent above $\theta$. All proper subsets of the first $r$ primes contribute their alternating values with negligible integrated absolute error by induction and (4). The sum of the alternating values over all subsets is zero. Thus $H=c_r+o_{L^1}(1)$ on these products. Apply (1) for $r+1$ and (4).
* If $r$ is even, use $r+1$ primes with coordinates $z$ in a compact subset of the domain $D$ of [Section 3 of the deletion lemma](DELETION_SUM.md#3-a-domain-for-factorization). Append one prime $q$ with $n=q\prod p_i\in I$. Its exponent is positive and below $\alpha$ with fixed margins. Moreover
  $$
       x(q)+z_i=1+t_n/Y-\sum_{j\ne i}z_j>\theta.
  $$
  Only the singleton involving $q$ survives, giving $-1$ with negligible integrated absolute error by the enlarged first-order assertion. The product of the first $r+1$ primes is too large for the divisor support. Their subsets of size at most $r-1$ have the alternating values up to the same type of error by induction. The alternating sum through size $r$ on $r+1$ entries is one since $r$ is even. Consequently
  $$
       H(n)=\sum_{i=1}^{r+1} c_r(p_1,\ldots,\widehat p_i,\ldots,p_{r+1};t_n)
                         +o_{L^1}(1).
  $$
  Use (1) for $r+2$, then (4) with the absolute value of this deletion sum. The [local lemma](DELETION_SUM.md#1-statement) with parameter $t$ gives (2) on exactly the required projection.

This completes the induction. For (3) each surviving nonempty subset is proper and (2) applies with (4) to its error. Summing finitely many estimates proves the claim.

This rigidity applies to one-position counts. No shifted prime tuple law follows from (1). The [quantitative sign bound](SIGN_COST.md) addresses changes to the construction that retain a small mean but allow even numbers of factors.
