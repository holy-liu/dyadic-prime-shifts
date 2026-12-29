# The Gram matrix after deleting all prescribed displacements

A failure of the split would impose a simultaneous condition on **every weighted subset** of the cross differences. The matrix in this condition uses only the other prime-pair counts. We also keep the clipped coefficients, including those at any admissible extra shifts, and obtain an inverse matrix estimate for the negative tail.

## 1. A matrix computed from the retained data

Use [the subtraction of both ranges](LOW_ARCS.md#1-separating-two-ranges) and the [clipped table after deletion](FULL_BLOCK.md#1-the-two-tables). Write $D=|\mathcal D|=2KJ$, $b=2\log 2$, $\theta_0=0.5023797$, $\rho_0=0.4976203$, $R(l)=m(l)-\lambda_X^2B(l)$ for $l\ne 0$. Let $\mathcal J=\mathcal D\cup S_X$, where $S_X$ is any [admissible nonzero shift set](CLIPPING.md#1-notation). For $h,k\in\mathcal J$ put
$$
 A_{hk}=\begin{cases}
  2R(h-k)/Y & h-k\notin\mathcal D\cup\{0\},\\
  0 &\text{otherwise},
 \end{cases}
 \qquad M=\rho_0 I+A,\quad
 p_h=\frac{2B(h)}Y\mathbf1_{\mathcal D}(h),\quad
 a_h=\frac YD\mathbf1_{\mathcal D}(h).
$$
The vector $a$ is local to this note. Use $\succeq$ for the order on Hermitian matrices defined by nonnegative quadratic forms.

**Theorem.** Always $M\succeq-o(1)I$. Along **any** sequence with $P\to0$,
$$
 \boxed{\displaystyle M\succeq \rho_0^{-1}pp^*-o(1)I,\qquad
                 \liminf\lambda_{\max}(A)>3.82410.}                    \tag{1}
$$
In particular the first inequality holds uniformly for unit vectors chosen from the data. The numerical bound also holds for the principal block on $\mathcal D$. The uniform vector gives
$$
 \boxed{\displaystyle
    a^*Aa\ge\frac{4(P-\lambda_X^2\beta_X)^2}{\rho_0}
                       -2b^2\rho_0-o(1).}                            \tag{2}
$$
This last estimate holds without assuming failure. The left side is [the four-power statistic](CROSS_SQUARE.md#1-test-on-the-original-two-bands) $\mathcal T_X$. In particular $P\to0$ forces $\liminf\mathcal T_X>11.226135$. The new constant uses the higher mass of the [central comparison](WINDOW.md) in place of the half-mass calculation.

## 2. Deleting edges

Work on the extracted subsequence in [Low arcs](LOW_ARCS.md). The positive measure $\nu$ has mass $\rho_0+o(1)$. The Gram matrix of $e(h\xi)$, $h\in\mathcal J$, in $L^2(\nu)$ equals $M+o(1)$ in operator norm. To prove it, (1) there supplies the coefficients at all nonzero displacements up to $4\sqrt X$, with errors smaller than any power of $Y^{-1}$. It remains to delete the entries at differences in $\mathcal D$. Use $|R(l)|\ll 1+\log Y$ by [the sieve estimate](DELETION.md#2-elementary-bounds-on-the-removed-data).

* On $\mathcal D$ the deleted graph has degree at most three. If $d_1+d_2=d_3$ for positive cross differences $d_r=2^{j_r}-2^{i_r}$, the integer $2^{i_1}+2^{i_2}-2^{i_3}$ is divisible by $2^{K+1}$ and has strictly smaller absolute value. It vanishes. Hence $i_1=i_2=i_3-1$ and likewise for the $j$'s. This forces $d_1=d_2=d_3/2$. Taking account of signs, the only possible neighbors of $h$ are $-h,2h,h/2$. Use the row bound.
* Within $S_X\setminus\mathcal D$ the row bound also suffices since $|S_X|=o(Y/(1+\log Y))$.
* For the rectangular part, fix $k\in S_X\setminus\mathcal D$. The squared sum of $R(h-k)$ over $h,h-k\in\mathcal D$ is $O(Y)$. Indeed in $k=h-(h-k)$ a cancellation of two equal powers with opposite signs leaves a within-band difference with two fixed indices by the 2-adic valuation. The common endpoint varies in the other band. The sum of squares of $B$ or $m$ on such a row or column is $O(Y)$ by [the order bound](DELETION.md#2-elementary-bounds-on-the-removed-data), since fixing one index still gives a fraction $O(1/o_d+1/Y)$ for divisibility by $d$. Without cancellation there are $O(1)$ possibilities by [the signed-power count](DELETION.md#3-counting-signed-powers) unless there is a three-term zero group. Such a group must use two equal powers and the next power with opposite sign. There are two slots from each band, so its exponents must be $K,K,K+1$. The last term is fixed by $k$, giving $O(1)$ possibilities again. After the factor $2/Y$ the squared Hilbert–Schmidt norm of this deleted block is $O(|S_X|/Y)=o(1)$.

The vector of inner products with the constant 1 equals $v+o(1)$ in Euclidean norm, where $v_h=2R(h)/Y$ on $\mathcal D$, zero elsewhere. This follows from (1) of [Low arcs](LOW_ARCS.md) and the sieve estimate. Also $\|v\|=O(1)$ by the fourth-moment bound for the sieve majorant in [Deletion](DELETION.md#2-elementary-bounds-on-the-removed-data). Projecting away the constant now gives $M\succeq vv^*/\rho_0-o(1)I$. Since $\|a\|^2=Y^2/D\to 2b^2$ and $a^*v=2(P-\lambda_X^2\beta_X)$ this implies (2). If $P\to0$, interpolation between the first and fourth moments of $m$ on $\mathcal D$ gives $\|v+p\|=o(1)$, using $\lambda_X\to1$. This proves the matrix bound in (1).

## 3. Weighting by the local factor

The lower bound $\liminf\beta_X\ge\beta_W>1.278488746030$ follows from [the period calculation](CELL_PERIOD.md) and [monotonicity of the period average](CROSS_SQUARE.md#3-prime-and-composite-contributions). We also have
$$
   \liminf_X D^{-1}\sum_{h\in\mathcal D}B(h)^2>2.0665040307 .          \tag{3}
$$
For a finite set of odd primes through $H$ the limiting average of the truncated square equals
$$
 \prod_{2<p\le H}\left(\frac{p(p-2)}{(p-1)^2}\right)^2
 \sum_{U\subseteq\{p:2<p\le H\}}
  \frac1{\operatorname{lcm}_{p\in U}\operatorname{ord}_p(2)}
             \prod_{p\in U}\frac{2p-3}{(p-2)^2},
$$
with empty lcm equal to 1. The average cannot decrease on adjoining a prime. Conditional on a divisibility term already in the sum, the new order divides the exponent difference with probability at least $1/(p-1)$. The new unsquared local factor has conditional mean at least one, so its square does too. Bound omitted primes below by the tail product of the constant factors, tending to one as $H\to\infty$. The [integer calculation](check_matrix.py) stops at $H=50000$, discards lcm values above $200000$ and rounds positive weights down. This gives (3).

Test (1) on $p/\|p\|$. Its Rayleigh quotient for $A$ is at least $\|p\|^2/\rho_0-\rho_0-o(1)$ and $\|p\|^2$ is the mean square in (3) times $4D/Y^2\to2/b^2$. This gives the numerical eigenvalue in (1). It is a lower bound conditional on failure. An upper bound for that direction alone would be enough for the split.

## 4. Including the clipped coefficients

Use the constants $n_0,H_0,T_0$ in [the full block estimate](BLOCK_UPPER.md#1-the-test) and $\gamma=T_0/b^2$. With $C^\circ,H_X$ from that note define
$$
 w_h=C^\circ(h)-\frac{5\lambda_X^2B(h)+\theta_0 T_0}{Y}\mathbf1_{\mathcal D}(h),
 \qquad c=C^\circ(0)+\gamma P.
$$
We have the joint inequality
$$
 \boxed{\displaystyle
 \begin{pmatrix}
   \rho_0 & v^* & 2c\\
   v & M & 2w\\
   2c & 2w^* & 2(H_X-\theta_0 H_0)
 \end{pmatrix}\succeq-o(1)I.}                                          \tag{4}
$$
In particular on a sequence of failures one may replace $v$ by $-p$ and $c$ by $C^\circ(0)$. All entries then use only retained counts and deterministic terms.

Here are details on controlling the error in (4) for a block this large. In $L^2(\nu)$ take the functions $1,e(h\xi),f(t)$, with $f=[t]_5$. All required entries except those between $f$ and the nonzero characters are already known. Indeed the bounded tests $f,f^2$ cost $o(1)$ in removing $Z_l$ by Cauchy–Schwarz and (1) of [Low arcs](LOW_ARCS.md). Apply the [Gaussian comparison](WINDOW_TAIL.md#2-keeping-the-square-in-the-variance-bound), symmetry of the Laplace limit, and the [zero coefficient formula](DELETION.md#5-the-zero-coefficient) to get the first and last entries of the final column.

For $\|\alpha\|\le1$ set $g=\sum_h\overline{\alpha_h} e(h\xi)$ and $B_g=(\int |g|^2d\nu)^{1/2}$. We show
$$
             \alpha^*w=\tfrac12\int g f\,d\nu+o(1)(1+B_g).          \tag{5}
$$
The [deletion theorem](FULL_BLOCK.md) covers $\mathcal D$, and [the small set theorem](DELETION.md#4-all-nonzero-clipped-translations) covers $S_X$, so we may use $C$ for $C^\circ$. Expand $F=G+\lambda_X Z_l+Z$.

* The pure small-denominator term is evaluated by [the rational calculation](LOW_ARCS.md#2-three-estimates-for-the-small-denominators) on $\mathcal D$. On the other shifts its Euclidean norm is $O(\sqrt{|S_X|} Y^{-2/3})=o(1)$. Mixed terms involving $Z_l$ cost $o(1)(1+B_g)$ by putting $g$ on $G$ or $Z$ in Cauchy–Schwarz. In fact $\int |g|^2d\omega_Z\le\theta+o(1)$ by (1) of [Low arcs](LOW_ARCS.md).
* The mixed terms between $Z$ and $G$ are $o(1)(1+B_g)$ and the $Z$ square gives $\theta\int g f\,d\xi+o(1)$ before the factor $1/2$. For a fixed polynomial in $t$ the absolute coefficient sum after multiplying by $g$ is polynomial in $Y$ since $\|\alpha\|_1=O(Y)$. The frequencies are within $X^{0.51}$ eventually. Use (1) of [Low arcs](LOW_ARCS.md) and note that the constant coefficient is bounded by Haar Cauchy–Schwarz. For approximation put the error in $L^2(\omega_Z)$ and $g$ on the other factor. Moment convergence and polynomial density in the limiting Laplace law apply as in [the shift comparison](RESIDUAL.md#3-the-shift-energy-at-a-different-cutoff).
* For $\frac12\int e(h\xi) f(t)d\xi$ the vector on $\mathcal D$ differs from $T_0/Y$ by $o(1)$ in Euclidean norm, by [the projection onto $t$](ALL_DIFFERENCES.md#2-three-projections). Indeed its multiplier is $\gamma$ before the factor $1/2$ and $Y^2/D\to2b^2$. On the extra shifts the vector is $o(1)$ by polynomial approximation and the $O(1/Y)$ nonzero coefficient bound for each fixed polynomial.

This proves (5) since $\nu$ includes the excess Haar mass. For bounded $B_g$, equation (5) gives $o(1)$ error in the Gram form on a unit vector. If $B_g\to\infty$, the term $B_g^2$ dominates the cross terms of size $O(1+B_g)$. This proves (4) by subsequences. The one-sided error in (4) needs no uniform upper bound on $\|M\|$.

## 5. An inverse matrix bound for the negative tail

For each fixed $\varepsilon>0$, $M+\varepsilon I$ is eventually positive definite. With $E^\circ_X=\sum_{h\in S_X}|C^\circ(h)|^2$ and $\kappa=0.400274$,
$$
 \boxed{\displaystyle
 5(N_5^*-\kappa E_X)
 \le a^*w-2w^*(M+\varepsilon I)^{-1}w
            +5\theta_0 n_0-5\kappa E^\circ_X+o(1).}                  \tag{6}
$$
Indeed (4) on the last two blocks gives $H_X-\theta_0H_0\ge 2w^*(M+\varepsilon I)^{-1}w-o(1)$ by completing the square. Moreover
$$
 \frac12\int t f\,d\omega_F
    =a^*w+5\lambda_X^2\beta_X+\theta_0 T_0+o(1).
$$
This follows directly from the Fourier expansion of $t$ and full block deletion. The positive tail $(1/2)\int(t-5)_+d\omega_F$ equals $\lambda_X^2\beta_X+\theta_0 n_0+(1/2)\int(t-5)_+d\nu+o(1)$ by [the two identities for the residual](LOW_ARCS.md#3-a-positive-measure-for-the-negative-tail) and $t=f+(t-5)_+-q_-(t)$. Drop its last integral, use $tf=f^2+5((t-5)_++q_-(t))$ and $T_0=H_0+10n_0$ to obtain (6).

All terms on the right in (6) are available after deleting $\mathcal D$ from the input counts. A limit superior of that right side at most $0.1701835$ would give the desired upper bound. The missing step is to control the retained prime correlations, even in the [smaller set of shifts from a polynomial test](SPARSE_TAIL.md). [Lean](MatrixChecks.lean) verifies finite steps, with the estimates and limits above left as written proofs.
