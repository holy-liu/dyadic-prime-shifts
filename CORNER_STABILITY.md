# When is the factor of four sharp?

Continue with the [three-corner count](THREE_CORNERS.md). Assume $P_X\to0$ along a sequence $\mathcal S$. All vanishing errors in this note mean that the limsup of the absolute value goes to zero, first taking $X\to\infty$ in $\mathcal S$ for fixed $w$, then $w\to\infty$.

Use $\mathbb E_c$ on the center class in $I$ and write
$$
       A_0=U_A(m),\qquad B_0=U_B(m),\qquad
       Z=\tfrac12(A_0+B_0),\qquad d=\mathbb E_c|Z-1|.
$$
Then
$$
 \boxed{\quad T_{X,w}\ \ge\ 4(1+d^2/3)^2-o(1).\quad}                 \tag{1}
$$
In fact the following are equivalent under failure in this order of limits.
$$
 \begin{aligned}
       T_{X,w}&=4+o(1),\\
       \mathbb E_c(Z-1)^2&=o(1),\\
       \mathbb E_c\bigl(|A_0-2\mathbf1_{S_A}|^2+
                         |B_0-2\mathbf1_{S_B}|^2\bigr)&=o(1).
 \end{aligned}                                                       \tag{2}
$$
Here $S_A,S_B$ are the occupied centers in the respective bands. Thus equality requires each set to occupy half of the center class up to vanishing errors. This test does not exclude the possibility of equality.

## 1. Marginals and uniform bounds

Denote expectation under the two sampled incidences from the same prime by $\mathbb E_*$. The sample values $U,V$ have the laws of $A_0,B_0$ weighted by their own sizes. More explicitly, for $0\le j\le3$,
$$
       \mathbb E_* U^j = \mathbb E_c A_0^{j+1}+o(1),\qquad
       \mathbb E_* V^j = \mathbb E_c B_0^{j+1}+o(1).                  \tag{3}
$$
Indeed each center with $J_A$ hits is sampled with probability $J_A/(Nd_A)$. The normalization factor tends to one for fixed $w$ and the extra boundary strip is negligible even at the pointwise bound $O_W(Y)$ on a normalized degree. In particular $\mathbb E_c Z=1+o(1)$.

The fourth moments of $A_0,B_0$ are bounded in the iterated limit. To check uniformity, expand by the number $j$ of distinct indices. For the progression of step $W$, [the upper bound sieve](FACTOR_RECTANGLES.md#2-two-elementary-moment-bounds) bounds the average contribution of each tuple before degree normalization by
$$
 \ll_j (R/Y)^j\prod_{a<a'} G(2^{i_a}-2^{i_{a'}})^j .
$$
The implied constant is independent of $W$ for sufficiently large $X$ depending on $W$. The product has bounded mean by Hölder and the order sum for single differences. Thus the contribution after normalization is $O(\lambda_C^{j-4})$, uniformly bounded as $w$ grows. The same proof applies to the trimmed bands. Failure gives $\mathbb E_c A_0B_0=o(1)$ since each joint hit is counted in the original sum.

By (3), $\mathbb E_*(UV)^{3/2}=O(1)$. The probability of a spacing violation tends to zero by [the spacing estimate](THREE_CORNERS.md#3-count-from-a-uniformly-chosen-prime). Thus
$$
                  T_{X,w}=\mathbb E_* UV+o(1).                      \tag{4}
$$

## 2. The quantitative gap

Apply Cauchy to $\sqrt{UV}$ and $1/\sqrt V$, and again with $U,V$ exchanged. Use [the support identity](THREE_CORNERS.md#3-count-from-a-uniformly-chosen-prime) and $\alpha_A+\alpha_B\le1+o(1)$. This gives
$$
 \begin{aligned}
 T_{X,w}
   &\ge (\mathbb E_c A_0^{3/2})^2+(\mathbb E_c B_0^{3/2})^2-o(1)\\
   &\ge 4(\mathbb E_c Z^{3/2})^2-o(1).
 \end{aligned}
$$
For the last line, the two supports intersect on a set of measure $o(1)$, so replacing the sum of the two $3/2$ powers by the power of the sum costs $o(1)$ by the fourth moment bound. Then use $a^2+b^2\ge(a+b)^2/2$.

Put $v=\sqrt Z$. The identities
$$
 Z^{3/2}-1-\tfrac32(Z-1)=(v-1)^2(v+\tfrac12),\qquad
 \frac{(v+1)^2}{v+1/2}\le v+2
$$
and Cauchy imply
$$
 d^2\le \mathbb E_c[(v-1)^2(v+\tfrac12)]\,\mathbb E_c(v+2)
       \le 3(\mathbb E_c Z^{3/2}-1)+o(1).
$$
This proves (1).

## 3. Equality

If $T_{X,w}=4+o(1)$, (1) gives $d=o(1)$. The fourth moment bound upgrades this to $\mathbb E_c(Z-1)^2=o(1)$ by interpolation.

If the latter estimate holds, outside the overlap each occupied band's error from two is exactly $2(Z-1)$, while the unoccupied band's error from zero vanishes. The overlap costs $o(1)$ in mean square by the fourth moment. This proves the last line of (2).

Finally suppose that last line holds. The errors from the corresponding indicators tend to zero also in third mean by interpolation. Multiplying their squares by $A_0$ or $B_0$ and applying Hölder gives $\mathbb E_*(U-2)^2+\mathbb E_*(V-2)^2=o(1)$ by the same incidence weighting as in (3). Therefore $\mathbb E_*UV=4+o(1)$ and (4) completes the cycle. Each support has relative size $1/2+o(1)$ since each normalized degree has mean $1+o(1)$.
