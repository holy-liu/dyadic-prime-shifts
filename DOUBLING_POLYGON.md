# A polygon for two averages of the doubling map

The two exponent intervals below can have different lengths. Their separation is immaterial. Write $e(x)=\exp(2\pi i x)$. Let $a,b$ be the respective averages of $e(2^j\xi)$ on two intervals of consecutive positive integers. Use
$$
             z=a\bar b,\qquad d=(|a|^2+|b|^2)/2,\qquad u=\Re z .
$$
For all sufficiently long intervals and **every** real $\xi$ we have
$$
                 \boxed{\quad \Re(z^2)+0.386(d+u)\ge0 .\quad}         \tag{1}
$$
The constant multiplies half the squared modulus of the **sum** of the two averages. The term $u$ therefore has a positive coefficient in [the prime estimate](TWO_DIRECTIONS.md). The argument needs no exceptional set of frequencies.

## 1. Five directions

Every limit point $w=x+iy$ of a single average as its length tends to infinity satisfies
$$
        -1/2\le x\le1,\qquad (a_0/100)x+|y|\le p/10000
$$
for each row in the table.

| $a_0$ | $p$ | certified upper bound in units of $10^{-8}$ |
|---:|---:|---:|
| 80 | 8001 | 80000956 |
| 52 | 6149 | 61482481 |
| 22 | 5126 | 51253093 |
| −18 | 4716 | 47158601 |
| −95 | 6034 | 60337168 |

For the real bound the mean of the doubled phases differs from the original by at most two divided by the length. In the limit the nonnegative mean of $2(\cos(2\pi t)+1/2)^2$ gives $3x+3/2\ge0$.

For the table define $g(t)=(a_0/100)\cos(2\pi t)+\sin(2\pi t)$. It suffices to find a bounded periodic function $V$ with
$$
                       g(t)+V(t)-V(2t)< p/10000 .
$$
The correction telescopes over the interval, and reflection gives the opposite sign of the sine. The function is linear between its values $v_j/S$ at $j/N$, with $N=512,\ S=10^8$. The [integer check](check_bidirectional.py) uses the [outward trigonometric bounds](BINARY_PRESSURE.md#1-a-finite-family-of-entropy-bounds) at all $t=i/(2N)$, rounding $Sg(t)$ up. Denote these integers by $g_i$. At vertices $j/N$ of the **image** circle compute
$$
 W_j=\max_{i=j,j+N}\left(
       g_i+\left\lceil\frac{v_{\lfloor i/2\rfloor}+v_{\lceil i/2\rceil}}2
              \right\rceil\right)
$$
with indices taken cyclically. Then the required bound on $S(g+V-V\circ 2)$ is at most
$$
                  \max_j(W_j-v_j)+\left\lceil\frac{80S}{8(2N)^2}\right\rceil .
$$
Here the 2 in the composition denotes doubling. On the half-grid cells both potential terms are linear and $|g''|<80$. This proves the interpolation bound. The script starts from zero and updates $v$ to the upward rounded average of $v,W$ with its first entry subtracted, 349 times. It only uses the inequality at the final vector. No convergence assertion for this iteration is needed.

## 2. A polynomial on two boundary segments

Call the closed polygon defined by the twelve inequalities $K$. For $a=x+ir,\ b=y+is$ put
$$
 B(a,b)=0.386((x+y)^2+(r+s)^2)+2((xy+rs)^2-(xs-yr)^2).
$$
This is twice the expression in (1). We explain why checking only pairs of boundary segments suffices.

Suppose a global minimum on $K^2$ is negative. Since
$$
         |\Im(a\bar b)|=|\Im(a\overline{a+b})|\le |a|\,|a+b|
$$
and we may interchange the variables, both squared moduli exceed $0.386/2$. With $a$ fixed, the coefficient of the quadratic term along the direction $ia$ of $b$ is $|a|^2(0.386-2|a|^2)<0$. A minimum along this line cannot be interior. The same applies to $a$. Moreover a zero with $a,b$ both nonzero would also have to be on the boundary after negativity has been excluded. Indeed for $|a|^2\le0.386/2$ equality would require $a\bar b$ purely imaginary and equality in the displayed bound, or $a+b=0$. In the first case $\Re(a\overline{a+b})=|a|^2>0$ prevents equality, and in the second $2\Re((a\bar b)^2)>0$.

The check forms consecutive intersections of the lines in cyclic order and verifies feasibility. For each of the 144 ordered segment pairs parametrize both segments linearly on $[0,1]$. The polynomial has degree at most two in each parameter separately. From its values $A,B_0,C$ at $0,1/2,1$ in one variable obtain the three Bernstein coefficients
$$
                      A,\qquad 2B_0-(A+C)/2,\qquad C .
$$
Apply this in each variable. Positive coefficients suffice since the basis is nonnegative and sums to one. Bisect unresolved rectangles in both coordinates. All 348 final rectangles pass with strictly positive coefficients. The deepest subdivision uses three bisections per coordinate. The computations use rational numbers throughout.

Finally, if (1) failed on longer and longer intervals, a subsequence would give a limit in $K^2$ with both squared moduli at least $0.386/2$ and $B\le0$. This contradicts the strict result just proved. This last step is useful because a pointwise error tending to zero need not be integrable against a measure whose mass grows with the interval length.
