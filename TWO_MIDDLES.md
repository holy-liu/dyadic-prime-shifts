# Two rough intermediate integers and many rectangles at one prime

Take $I=[X,2X)\cap\mathbb Z$, $Y=\log X$, $L_1=\log Y$, $L_2=\log L_1$, $L_3=\log L_2$ and the two exponent bands of [the question](README.md#the-question). Use the parameters from [Sieve transfer](SIEVE_TRANSFER.md),
$$
 u_1=K_1L_1/L_2,\qquad u_2=K_2 K_3 L_1 L_2/L_3,\qquad
 Z_i=X^{1/u_i}.
$$
Both cutoffs tend to infinity. The constants can be chosen as in that note. Let $b=\operatorname{lcm}(1,\ldots,J)$ and $W=2\operatorname{rad}(2^b-1)$. Fix any unit class $r\bmod W$. We use the order of choices $J,K_1,K_2,K_3$ sufficiently large in turn, then all sufficiently large $X$. Constants in lower bounds can depend on those choices. No assumption about failure at the fixed split is needed.

## 1. Result

For any fixed spacing $h\ge3$ there are $\gg X u_1u_2$ **different pairs of primes** $p,q\in I$ in class $r$ with
$$
 q-p=h_{ij}+h_{lm}=h_{im}+h_{lj},\quad h_{ij}=2^j-2^i,\quad
 i,l\in A,\quad j,m\in B,\quad i\equiv j,\ l\equiv m\bmod b .         \tag{1}
$$
The four exponents have pairwise distance at least $h$. All four distinct intermediate integers
$$
            p+h_{ij},\quad p+h_{lm},\quad p+h_{im},\quad p+h_{lj}
$$
are composite, and the first two satisfy
$$
       p_{\min}(p+h_{ij})\ge Z_1,\qquad p_{\min}(p+h_{lm})\ge Z_2 .   \tag{2}
$$
In particular $u_1u_2=K_1K_2K_3 L_1^2/L_3$. One can also require only (2) and retain the same lower bound.

More strongly, $\gg X/Y$ primes $p$ each have $\gg Y u_1u_2$ different such larger primes $q$. **At each of those starts one can select $\gg Y$ rectangles** with every two exponents in the whole selection at distance at least $h$. Thus even a linear number in the band length of disjoint exponent choices can share a true prime endpoint. The other endpoints are also primes.

For a quantitative version, let $F=(Y/R)\mathbf1_{I\cap\mathbb P\cap(r+W\mathbb Z)}$, $R=W/\varphi(W)$, and sample the two aligned differences $D_1=h_{ij},D_2=h_{lm}$ independently as in [Aligned steps](ALIGNED_STEPS.md). Put $q=p+D_1+D_2$ and use the notation $\lambda_{u_i}$ of [Degree trace](DEGREE_TRACE.md). Let $\mathcal G$ require spacing and compositeness of all four intermediates. The lower limit in the order of [Sieve transfer](SIEVE_TRANSFER.md#1-two-statements) satisfies
$$
 \boxed{\quad
 \liminf_\circ\frac WX\sum_p\mathbb E
       F(p)F(q)\lambda_{u_1}(p+D_1)\lambda_{u_2}(p+D_2)
                            \mathbf1_{\mathcal G}\ge0.13911 .
 \quad}                                                             \tag{3}
$$
Here $\liminf_\circ$ takes $X$ first and then $K_3,K_2,K_1,J$. The variant of the prime-pair estimate with the shorter divisor sums gives $0.015$ instead.

## 2. Keeping the two sieve conditions

On a unit class the weights $\lambda_{u_i}$ enforce (2) for large $X$. Before restricting to $\mathcal G$, (3) follows from [the two-weight transfer (2)](SIEVE_TRANSFER.md#1-two-statements) and [the prime-pair bound (1)](ALIGNED_STEPS.md#1-a-lower-bound-independent-of-the-one-step-count). To impose spacing, note that its failure has probability $O_{J,h}(1/Y)$. The four shifts $0,D_1,D_2,D_1+D_2$ are distinct unless $D_1=D_2$ which has probability $O_J(Y^{-2})$. The latter case costs at most one extra height $O_J(Y)$, so both errors tend to zero by the crude bound $O_J((\log Y)^4)$ on distinct positions in [Order sums, §§2–3](ORDER_SUMS.md#2-averages-of-local-factors).

Next exclude prime intermediates. On a prime in $I$ the weight $\lambda_{u_i}$ is $1/\rho_{Z_i}\ll R^{-1}Y/u_i$ for large $X$. Consequently imposing primality on one of the first two intermediates allows us to replace its weight by $F$ with an extra factor $O(1/u_i)$. At one of the crossed intermediates use $(Y/R)\mathbf1_{I\cap\mathbb P}$ with an extra factor $R/Y$. The crossed position may lie outside the selected class. In all cases the upper bound for the remaining normalized product on average is $O_J(1)$. Indeed at the at most five distinct positions each prime weight is bounded by $C D\lambda_D$ for a sufficiently large fixed $D$ and the sieve excludes only primes outside $W$. Every difference of two distinct shifts in this list has an exponent occurring once, since the shifts are sums of different subsets of the four signed powers. Apply the mean local-factor estimate and the simultaneous sieve in Order sums. The constants can be independent of $u_i$ for large $X$. This removes $O_J(1/u_1+1/u_2+R/Y)=o_X(1)$ and proves (3).

Every aligned index tuple has probability $\asymp_J Y^{-4}$. At a successful tuple the product of the four weights is $\asymp_J Y^4/(u_1u_2)$. This gives $\gg X u_1u_2$ successes. The [uniqueness of separated signed expansions](ALIGNED_STEPS.md#1-a-lower-bound-independent-of-the-one-step-count) gives multiplicity at most four for each pair of endpoints. This proves the count of distinct pairs.

## 3. Degrees and pairs of rectangles at a common prime

For each prime start $p$ in the prescribed class let $d(p)$ count the successful ordered exponent tuples. Let $b(p)$ count ordered pairs of such tuples, including identical tuples, sharing at least one exponent. Write $T=u_1u_2$. We will show
$$
                  \sum_p d(p)^2\ll_J XY T^2,\qquad
                  \sum_p b(p)\ll_J X T^2 .                          \tag{4}
$$
The implicit constants here may also depend on the fixed spacing.

Expand (3) with a second independent rectangle at the same start, using **one** copy of $F(p)$. For the remaining factors each rectangle supplies a prime at displacement $D_1+D_2$ and two sieve weights at $D_1,D_2$. For upper bounds drop the crossed compositeness requirements. The conversion factor from a pair of successful tuples to its contribution including $W/X$ is $\asymp_J 1/(XY T^2)$, since the seven weights together have size $\asymp_J Y^7/T^2$ and the eight exponents have probability $\asymp_J Y^{-8}$. It suffices to bound the normalized expansion by $O_J(1)$ in total and $O_J(1/Y)$ on pairs sharing an exponent.

Classify by the exact equalities among the eight exponents, preserving the spacing within each tuple. If $c$ exponents are shared, the probability of such a pattern is $O_J(Y^{-c})$. To apply the order bound for a pattern, first fix the four exponent classes. Incompatible patterns are empty. Identify the repeated variables. The cost of each identification is $O_J(1/Y)$ and the remaining draws are independent in their classes before restricting to the pattern and spacing. In every difference of two distinct shifts left after merging equal positions there is a free exponent with coefficient $1$ or $-1$. Indeed low powers always have negative sign and high powers positive sign in the shifts. All coefficients within a shift are $0,1$ on the signed powers. Equality of two shifts requires identical subsets by the largest differing power. Hence [the order estimate (2)](ORDER_SUMS.md#2-averages-of-local-factors) applies also on the restricted subcollection. The averaged cost after merging, including the probability of the pattern, is $O_J(Y^{-c})$ by the fixed-position sieve. When different cutoffs occur at the same position retain the stricter cutoff and pay the height of the removed factor.

It remains to account for the merged positions. The zero shift is separate. A one-difference displacement cannot equal a two-difference displacement. Equality of two single differences across rectangles requires sharing both of their exponents. Equality of the full displacements requires sharing all four. Let $d$ be the number of mergers among the six nonzero positions. Then
$$
 \begin{array}{c|ccccc}
            c&0&1&2&3&4\\\hline
 \text{upper bound for }d&0&0&1&1&3
 \end{array}
$$
since the two single differences in one rectangle are disjoint in their exponents. Each merger costs at most $O_J(Y)$. Thus $d-c\le-1$ whenever $c>0$, giving both parts of (4). The [finite enumeration](check_degree_trace.py) also checks the equality patterns.

## 4. Disjoint choices of exponents

By the lower bound for $\sum_p d(p)$, the prime number theorem and (4), there are $\gg X/Y$ starts with $d(p)\gg YT$. Indeed, discard starts below a sufficiently small constant times $YT$ and apply Cauchy to the remaining sum. Discard also starts with $b(p)>C Y T^2$ for a sufficiently large fixed $C$, using the second bound of (4). There remain $\gg X/Y$ starts with both bounds, and at each the number of different larger primes is at least $d(p)/4$.

At such a start let $a_i$ be the number of its successful tuples using exponent $i$. Then $\sum_i a_i^2\le4b(p)$. Form a graph on the $d(p)$ tuples, joining two different tuples if some exponents have distance less than $h$. The sum of degrees plus the number of vertices is at most
$$
                 \sum_{|i-j|<h}a_i a_j\le (2h-1)\sum_i a_i^2
                                    \le4(2h-1)b(p).
$$
Order the vertices randomly and retain each vertex earlier than all its neighbors. The expected size of this independent set is the sum of reciprocal closed degrees, at least $d(p)^2/(4(2h-1)b(p))\gg Y$ by Cauchy. This proves the simultaneous selection assertion.

The result controls actual prime pairs with a common start and exact rearrangements of their binary exponents. It does not force primality at a designated intermediate position. Indeed that extra restriction has vanishing relative size in the normalization of (3). A lower estimate at that finer scale would need further input.
