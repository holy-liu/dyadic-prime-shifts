# Keeping the starting residue class at thirteen primes

Here is a lower bound for the second moment of the local prediction at a **unit starting point**. It includes interactions between primes through shared exponent periods. The second moment can be evaluated using three exponent indices regardless of how large the modulus is.

## 1. A finite lower sum

Take $W=2\prod_{p\in S}p$ for
$$
    S=\{3,5,7,11,13,17,31,41,61,151,241,331,1321\},\qquad
    C=\prod_{p\in S}\frac p{p-1}.
$$
The least common multiple of the orders $o_p=\operatorname{ord}_p(2)$ is $R=120$. With the [cross differences](README.md#the-question) $\mathcal D=\{\pm(2^j-2^i):i\in A,j\in B\}$, $D=|\mathcal D|$, take
$$
       b_r(X)=\frac{C}{D}\sum_{\substack{h\in\mathcal D\\(r+h,W)=1}}
                  B^{(W)}(h),\qquad r\in(\mathbb Z/W\mathbb Z)^\times ,
$$
where $B^{(W)}$ is the product away from $W$ in [the matrix calculation](DYADIC_MATRIX.md#1-the-matrices). Then, averaging over the units,
$$
        \boxed{\displaystyle
         \lim_{X\to\infty}\mathbb E_r b_r(X)^2>1.635895084790.}        \tag{1}
$$
This lower bound holds as well on replacing $W$ by any fixed squarefree multiple, since conditioning the finer prediction on the coarser class recovers the coarser prediction. At an added odd prime $p$ the factor from averaging over units is $p/(p-1)$ if $p\mid h$, and $p(p-2)/(p-1)^2$ otherwise. These are exactly the factors of $B^{(W)}(h)$ restored by removing $p$ from the modulus.

## 2. Exponent weights

Write $T$ for the odd primes outside $S$. For finite $U\subset T$ let $d(U)=\operatorname{lcm}_{p\in U}o_p$, with $d(\varnothing)=1$. Define
$$
 \begin{aligned}
  z_g&=\prod_{p\in T}\left(1-\frac1{(p-1)^2}\right)
      \sum_{\substack{U\subset T\ {\rm finite}\\(d(U),R)=g}}
                   \frac1{d(U)}\prod_{p\in U}\frac1{p-2}
                          &&(g\mid R),\\
  a_t&=\sum_{\substack{g\mid R\\g\mid t}}g z_g
                          &&(t\bmod R).
 \end{aligned}
$$
The conditional mean of $B^{(W)}(2^j-2^i)$ with $i,j$ given modulo $R$ tends to $a_{j-i}$. Indeed for a term in the expanded product one needs $d(U)\mid j-i$. At the prescribed residues this has probability tending to $g/d(U)$ if $g\mid j-i$ and zero otherwise, for $g=(d(U),R)$. For convergence the [order sum](DELETION.md#2-elementary-bounds-on-the-removed-data) applies, with conditional costs bounded by a fixed factor. The upper cutoff on primes in that argument may grow to $Y^2$, $Y=\log X$, with larger primes contributing a factor $1+O(1/Y)$. Taking both signs gives the same limiting prediction as one sign, since the residues of $i,j$ are independent uniform and $a_t=a_{-t}$. Thus
$$
       \lim_X b_r(X)=
          \frac C{R^2}\sum_{i,t\bmod R}
           a_t\,\mathbf1_{(r+2^i(2^t-1),\,W/2)=1}.                  \tag{2}
$$
The odd modulus in this display avoids using an inverse of 2 modulo $W$. At 2 the original shifts are all even.

## 3. Removing the common exponent

For any nonnegative lower bounds $a'_t\le a_t$ the following is a lower bound for the left side of (1):
$$
    \boxed{\displaystyle
      \frac{C^2}{R^3}\sum_{t,u,j\bmod R} a'_t a'_u
       \prod_{p\in S}
          \frac{p-\#\{0,2^t-1,2^j(2^u-1)\bmod p\}}{p-1}.}          \tag{3}
$$
In the square of (2), divide both shifts by the same $2^i$ on the odd modulus. The unit starting residue stays uniform. The first exponent in the second shift is now a free relative exponent $j$. At each prime exclude zero and the negatives of the two displayed residues. The number of distinct exclusions is unchanged by simultaneous negation. The Chinese remainder theorem gives (3). The sum over $j$ is symmetric in $t,u$ by replacing $j$ with $-j$ and multiplying through by $2^{-j}$.

For the rational lower bound use the [integer lcm algorithm](CELL_PERIOD.md#2-a-finite-lower-sum) on $p\in T$ up to $50000$, with $d(U)\le200000$ and scale $10^{28}$. Discard all other positive terms of the series and multiply the constant product by $49998/49999$ for the missing primes, using $\sum_{n\ge50000}n^{-2}\le1/49999$. With the resulting lower coefficients, [the exact script](check_moment_floors.py) gives (3) greater than $1.635895084790$. It checks the reduction independently by enumerating all units on seven smaller moduli. This is a second moment of a **local prediction**, with no prime-pair asymptotic assumed.
