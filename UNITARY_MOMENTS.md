# Distribution in progressions of products of unitary divisor sums

The square needed for [the critical window](CRITICAL_WINDOW.md) is the case of two identical intervals and two signs in the theorem below. In the proof it costs little to allow any fixed number of intervals. Grouping by the membership of each full prime power keeps two long variables available to the large sieve, even when two selected divisors have a large common factor.

## 1. A maximal estimate

Let $I=[X,2X)$, $Y=\log X$, $\ell=1+\log Y$, $f(n)=(-1)^{\omega(n)}$ and $d\parallel n$ mean $d\mid n$ and $(d,n/d)=1$. Here $\omega$ counts distinct prime factors. For an arithmetic function $H$, let

$$
 \mathcal E_q(H)=
 \max_{\substack{(b,q)=1\\J\subseteq I}}
 \left|\sum_{\substack{n\in J\\n\equiv b\bmod q}}H(n)
       -\frac{1}{\varphi(q)}\sum_{\substack{n\in J\\(n,q)=1}}H(n)\right|
$$

where $J$ runs over intervals. Fix $k\ge1$, $0<\delta<1$. Take intervals $I_i\subseteq[1,X^{1-\delta}]$ and $\epsilon_i\in\{0,1\}$. Set

$$
 H(n)=\prod_{i=1}^k \left(\sum_{\substack{d\parallel n\\d\in I_i}}
                                      f(d)^{\epsilon_i}\right).
$$

**Theorem.** For every $A>0$ there exists $D=D(k,\delta,A)>0$ such that

$$
 \boxed{\displaystyle \sum_{q\le Q}\mathcal E_q(H)\ll_{k,\delta,A} X Y^{-A},
                          \qquad Q=\sqrt X/Y^D .} \tag{1}
$$

The intervals may depend on $X$. The proof even permits taking the maximum over them inside the sum. The average in $\mathcal E_q$ uses only integers prime to $q$. We do not assert independence of $H$ and divisibility by the primes of $q$.

## 2. Two preliminary estimates

First, for fixed positive integer $r$, $q\le\sqrt X$ and $(b,q)=1$,

$$
    \sum_{\substack{n\in I\\n\equiv b\bmod q}}\tau(n)^r
       \ll_r (X/q)Y^{O_r(1)}. \tag{2}
$$

Remove the prime factors exceeding $X^{1/8}$, counted with multiplicity. There are at most eight for large $X$. Pack the others greedily, closing a group when its product first reaches $X^{1/8}$. Each product is at most $X^{1/4}$ and there are at most nine groups including the remainder. Submultiplicativity of the divisor function bounds $\tau(n)^r$ by $O_r(1)$ times the sum of $\tau(d)^{9r}$ over $d\mid n$, $d\le X^{1/4}$. Count multiples in the class using $(d,q)=1$ and $X/(dq)+1\ll X/(dq)$. The sum of $\tau(d)^{9r}/d$ costs a fixed power of $Y$ by the Euler product. This proves (2).

Second, for $1\le r,j\le X^{C}$, a character $\chi$ modulo $s$, $1\le U\le 3X$, and any interval $J'\subseteq[U,2U]$ we have, for fixed $C,M>0$,

$$
 \left|\sum_{\substack{u\in J'\\(u,j)=1}}
             f(ru)\chi(u)\right|
        \ll_{C,M} s U \ell^{O_{C,M}(1)}(1+\log U)^{-M}. \tag{3}
$$

The estimate also holds with the extra weight $\varphi(u)/u$. To see this, normalize by $f(r)$ and write the untwisted coefficient, including the coprimality test, as $\mu*c$. At primes outside $rj$ the local series for $c$ is

$$
 \frac{1-w x/(1-x)}{1-x},\qquad x=p^{-z},
 \quad w=1\ \text{or}\ 1-1/p .
$$

Its difference from 1 costs $O(|x|/p+|x|^2)$ in absolute coefficients for $\Re z\ge3/4$. At the remaining primes use the majorant $(1-|x|)^{-2}$. At $\sigma=1-1/\ell$ the result is

$$
                     \sum_v |c(v)|v^{-\sigma}\ll_C \ell^{O_C(1)}.
$$

Indeed $p^{1/\ell}\le e^2$ up to $Y^2$, where Mertens' bound for the reciprocal prime sum applies, and there are $O_C(Y)$ prime divisors above that cutoff. In the convolution the part with $v>\sqrt U$ therefore gains $\exp(-(\log U)/(2\ell))$, which suffices for (3). For $v\le\sqrt U$ apply [Davenport's bound as stated by Green and Tao, (1.1)](https://arxiv.org/pdf/0807.1736#page=2) to the remaining Möbius sum, using the additive Fourier expansion of $\chi$ modulo $s$ of coefficient norm at most $s$ in $\ell^1$. The endpoints of this sum are comparable to $U/v$. This proves (3), including the trivial character modulo one.

## 3. Separating the full prime powers

Fix $E,L>0$ with the choices specified below. Split each $I_i$ at $Y^L$. If all the selected divisors are at most $Y^L$, expand their unitary conditions by

$$
        \mathbf1_{d\parallel n}=\sum_{a\mid d}\mu(a)\mathbf1_{ad\mid n}.
$$

Each collection of divisibility conditions costs at most 2 in $\mathcal E_q$ by rounding, including zero contribution when the common modulus shares a prime with $q$. The sum over $q$ for this part is $O(QY^{O_k(L+1)})$, which suffices.

On each remaining part fix an index $i_0$ with $d_{i_0}>Y^L$. Put $m=2^k$. For each subset $T$ of the $k$ indices, let $x_T$ be the product of those full prime powers of $n$ that occur in exactly the divisors indexed by $T$. This is a bijection between the divisor tuples at $n$ and the factorizations

$$
 n=\prod_T x_T,\quad (x_T,x_{T'})=1\quad(T\ne T'),\qquad
 d_i=\prod_{T\ni i}x_T.
$$

The empty subset is included and each $x_T$ can equal 1. The sign is the product of $f(x_T)^{\sum_{i\in T}\epsilon_i}$. For two signed factors, the four variables are $g,a,b,l$, the divisors are $ga,gb$ and the sign is $f(a)f(b)$.

Use Möbius inclusion-exclusion on each pair of variables to enforce coprimality. Keep only divisors at most $Y^E$ in each expansion. A change requires $w^2\mid n$ for some $w>Y^E$. Both weights before and after this truncation are bounded by $\tau(n)^{O_k(1)}$, since the number of ordered factorizations is at most $\tau(n)^m$ and each pair costs at most $\tau(n)$. In a unit class the number of possible exceptional integers is

$$
                 \ll X/(qY^E)+\sqrt X
$$

by counting multiples of each $w^2$ with $(w,q)=1$. By (2) and Cauchy–Schwarz the sum over $q\le Q$ of the errors, including the unit averages, is

$$
       \ll_k X Y^{O_k(1)}
             \left(Y^{-E/2}+\sqrt{Q/\sqrt X}\right).
$$

We can take $E$ sufficiently large in terms of $k,A$ and then $D$ sufficiently large. This step is needed even when proving only the second moment.

For each of the $\le Y^{E\binom m2}$ remaining choices, the restriction on each $x_T$ is simply $r_T\mid x_T$ where $r_T$ is the least common multiple of the chosen incident divisors and $r_T\le Y^{E(m-1)}$. The sign remains the product just given, even on the tuples introduced by the expansion. We use that product as the extension of the sign to noncoprime tuples.

## 4. Small primitive conductors

Split the variables $x_T$ into dyadic boxes. There are $O_k(Y^m)$ boxes. Use character orthogonality for the unit class. The principal character cancels the unit average. Each remaining character modulo $q=sj$ is induced from a primitive $\chi$ of conductor $s>1$, with the factor $\mathbf1_{(n,j)=1}$. The absolute cost of each character has prefactor $1/\varphi(sj)$.

Suppose $s\le Y^B$ for a fixed $B$. In a box that can contribute, one coordinate has dyadic size at least $X^{1/m}/2$. Fix all the others. The allowed range in that coordinate is an interval because all the cuts are on products of positive variables. Write the coordinate as $r_T u$, discarding the term if $(r_T,q)>1$. Its character sum over $u$ is either covered by (3) or has unsigned coefficient $\mathbf1_{(u,j)=1}$. In the latter case expand coprimality with $j$ and use the zero sum of the nonprincipal character over a period. This gives $O(s\tau(j))$. In both cases we save any fixed power of $Y$ compared with the dyadic length, uniformly in the other variables, since $r_T$ is at most a fixed power of $Y$.

The product of the box lengths is at most $2X$ for contributing boxes. The total prefactor summed over primitive characters and $j$ is

$$
 \le\sum_{s\le Y^B}\sum_{j\le Q/s}
                   \frac{\varphi(s)}{\varphi(sj)}\ll Y^{B+1}.
$$

Here $\varphi(sj)\ge\varphi(s)\varphi(j)$ and $\sum_{j\le Q}1/\varphi(j)\ll Y$. This proves the required saving for this range after increasing $M$ in (3).

## 5. Large primitive conductors

Use $S<s\le2S$ with $S\ge Y^B$ and $S\le Q$. In each box put

$$
            u=\prod_{T\ni i_0}x_T,\qquad
            v=\prod_{T\not\ni i_0}x_T.
$$

Their sizes $U,V$ are the products of the corresponding lower dyadic endpoints. We have $UV\asymp_k X$, $U\gg_k Y^L$, $V\gg_k X^\delta$. Boxes failing these necessary conditions are empty. This grouping uses the large divisor itself as one of the two variables.

We detail the separation of all the interval cuts to allow the maximum in (1). A cut on a product $w$ of some coordinates can be placed at half-integers since $w$ is integral. Every such product in a contributing box is at most $2^{m+1}X$, even if it fails a cut. Replace each $\log x_T$ by $X^{-3}\lfloor X^3\log x_T\rfloor$. The error on a sum is at most $mX^{-3}$, smaller than its possible distance from the logarithm of a comparison half-integer, which is $\gg_k X^{-1}$ near the range. Use positive half-integers bounding an interval of integers in $[1,2^{m+1}X]$, or drop an empty cut. On the resulting integer grid take a cyclic length $N_0=\lceil 10mX^3Y\rceil$ so no sum wraps. Expand the interval by its finite Fourier series. By the geometric series its normalized coefficients at signed frequencies $|b|\le N_0/2$ are bounded by $O(1/(1+|b|))$, independent of the endpoints. Each exponential factors across all coordinates. For $k+1$ cuts the total cost is $O_k(Y^{k+1})$. The majorant independent of endpoints allows the maximum before summing the character bounds.

Fix the grid frequencies and $j$. After grouping, write the two sums as $\sum_u a_u\chi(u)$ and $\sum_v b_v\chi(v)$. All factors $\mathbf1_{(x_T,j)=1}$ are included. The coefficients are independent of $s,\chi$ and bounded in modulus by the $m$-fold divisor function. Consequently

$$
                \sum |a_u|^2\ll_k U Y^{O_k(1)},\qquad
                \sum |b_v|^2\ll_k V Y^{O_k(1)}
$$

by the elementary divisor moments. Put weight $s/\varphi(s)$ on the characters and bound the remaining prefactor by $1/(S\varphi(j))$. Cauchy–Schwarz in the character sum and [the multiplicative large sieve, (4)](DILATIONS.md#3-large-conductors) give, for this $S,j$,

$$
 \begin{aligned}
 &\ll_k \frac{Y^{O_k(1)}}{S\varphi(j)}
                   \sqrt{(S^2+U)(S^2+V)UV}\\
 &\ll_k \frac{X Y^{O_k(1)}}{\varphi(j)}
       \left(\frac1S+\frac1{\sqrt U}+\frac1{\sqrt V}+\frac{S}{\sqrt X}\right).
 \end{aligned}
$$

More explicitly, $1/\varphi(sj)\le(s/\varphi(s))/(S\varphi(j))$ in this range. The terms in parentheses are bounded by constants times $Y^{-B},Y^{-L/2},X^{-\delta/2},Y^{-D}$ respectively. Summing over $j$, the dyadic scales, the grid frequencies, the boxes and the divisors in §3 costs a fixed power of $Y$ depending only on $k,E$. Choose $E$ first, then $B,L,D$ large enough, then $M$ for the small conductors. This completes (1).

## 6. Application to the square of the signed composite weight

Write $F,V,D_0,J_0$ for the prime weight, the signed even weight, their full divisor sum and the higher prime power weight of [the spectral comparison](EVEN_SPECTRUM.md#2-a-reflection-of-the-prime-amplitude), using $J_0$ for the weight denoted there by $J$. We have

$$
 D_0(n)=\mathbf1_{n\in I,\ n\ {\rm odd}}\frac{Y}{\log n}
       \int_1^{\sqrt{2X}}\mathbf1_{n\ge t^2}
                    \sum_{\substack{d\parallel n\\d\le t}} f(d)\,\frac{dt}{t}.
$$

Apply (1) with $k=2$ inside the double integral for $D_0^2$, increasing $A$ by 3. The conditions on $n$ give intervals and the remaining weight has bounded variation. Odd parity for odd $q$ uses the unique odd lift of each unit class to $2q$ with $\varphi(2q)=\varphi(q)$, and costs at most a constant change in the modulus range. Thus (1) holds for $D_0^2$. It holds for $F^2$ by [maximal Bombieri–Vinogradov](DILATIONS.md#2-small-conductors) and for $J_0^2$ by the trivial bound $O(\sqrt X Y^3)$ per modulus, increasing $D$. The three summands of $D_0=F+V+J_0$ have disjoint supports. Therefore (1) also holds for

$$
                          V^2=D_0^2-F^2-J_0^2 .
$$

This controls the square at a single position in progressions. A product of values at two different positions raises a separate correlation question.
