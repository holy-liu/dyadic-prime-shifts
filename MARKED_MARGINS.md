# A comparison mass above 0.565329

**Working draft.** The finite calculation has been reproduced. Applying it to the primes relies on the analytic arguments below, which still need independent review. The upper bound in the first row of the table remains open.

We enlarge the part of the dyadic prime spectrum whose continuous tests can be compared with the Gaussian model by using the [marked divisor sums](MARKED_GRAM.md). The resulting mass is larger than $6/11$. This is a projection estimate. The admissible marks cover only some divisors above the previous cutoff.

## 1. Consequences

For the prime statistic $P$ in [the question](README.md#the-question), the [clipped quantities](CLIPPING.md#1-notation) and the [retained expression](WINDOW_TAIL.md#3-removing-the-dyadic-differences), the new bounds are
$$
 \boxed{\begin{aligned}
  \liminf_X(P+N_5-0.4601181 E_X-0.0974109 E_X^2)&>0.1971287826,\\
  \limsup_X(N_5^*-R_{5,X})&<0.0302903708 .
 \end{aligned}}                                                       \tag{1}
$$
The penalty in the first line can be increased to $L-\sqrt{(L^2-E_X)_+}$ with $L=5(0.434671)/2$. The following implications use (1) and the unrounded constants of Section 3. **The hypotheses remain open.**

| Sufficient hypothesis | Consequence |
| --- | --- |
| $\limsup(N_5-0.400274 E_X)\le0.0340367$ | $\liminf P>0.1630920826$ |
| $\limsup(R_{5,X}-0.400274 E_X)\le0.0037463292$ | $\limsup(N_5^*-0.400274 E_X)<0.0340367$ |
| $\limsup(R_{5,X}-0.4601181 E_X-0.0974109 E_X^2)\le0.1668384119$ | $\liminf P>0$ |

For the [corrected moment tests](MOMENT_FLOORS.md#1-consequences-for-the-retained-data), failure along a sequence $P\to0$ would now require
$$
 \boxed{\begin{aligned}
      \liminf U_2&>13.38338723,&\liminf U_4&>482.84387847,\\
      \liminf U_6&>15835.49578537,&\liminf U_8&>386300.20003622 .
 \end{aligned}}                                                       \tag{2}
$$
Also the lower bound on the iterated sifted limit becomes $15.05409916$, and the lower bound on the principal-block eigenvalue becomes $4.51293004$, both strict. On the other hand, $\limsup U_2\le11$ would imply $\liminf P>0.10507587$, and the [iterated upper test](MOMENT_FLOORS.md#1-consequences-for-the-retained-data) at 13 would imply $\liminf P>0.08992627$.

## 2. The two comparison statements

Use the intervals and shapes of [the finite projection](MARKED_CELLS.md#3-cells-and-numerical-bound), with their fixed margins. Put $I=[X,2X)$, $Y=\log X$, $a=Y\mathbf1_{I\cap\mathbb P}$. Take a fixed $1/4<c_0<6/11$ close enough to $6/11$ that
$$
  \alpha=c_0+\sum_J|J|m_J>0.565329,\qquad
  T_*=\sum_J T_J,\qquad
  Z=\mathbf1_I(L_{X^{c_0}}-L_{\exp(Y^{1/3})}+T_*).
$$
The sequence $T_J$ uses the projection coefficients of [Section 3 of the Gram calculation](MARKED_GRAM.md#3-an-auxiliary-probability-space). All sums have fixed finite complexity, which may be large. We do not need to construct every projection coefficient to bound the mass.

**Mixed law.** Equations (1)–(3) of [the mixed limit law](MIXED_LAW.md#1-mixed-limit-law) hold with $Z$ as above and $c$ replaced by $\alpha$. In particular for $g=a-Z$ and every continuous polynomially bounded function $\psi$ of the two normalized dyadic phase sums $\Xi_X$,
$$
       \int \psi(\Xi_X)\,d(\nu_a-\nu_g)
              \longrightarrow\alpha\int\psi\,d\gamma,                \tag{3}
$$
where $\nu_v=|\widehat v|^2d\xi/(XY)$ and $\gamma$ is the law of two independent standard complex Gaussians. This includes convergence to zero in squared sum for the translated coefficients at all admissible nonzero shifts.

Indeed, [the diagonal calculation](MARKED_GRAM.md#2-the-gram-calculation) and the [pure estimates](MARKED_RESTRICTION.md#1-estimates) give the same diagonal and distinct-position law on every fixed class as before with $\alpha$ in place of $c$. Combining them with the [earlier class law](RESIDUE_LAW.md#1-result) gives $\langle a,Z\rangle,\|Z\|^2\to\alpha$. At fixed rational arcs the marked terms contribute $o(X)$ by [the absence of small denominators](MARKED_RESTRICTION.md#3-the-period-vanishes-to-power-accuracy). The smaller shift range in the marked argument contains every fixed multiple of $\sqrt X$.

The constant-multiplier mixed matrix on $S_X\cup\{0\}$ gains the new diagonal entries with $o(1)$ error in operator norm. For the additional off-diagonal entries use [the prime estimate (2)](MARKED_RESTRICTION.md#1-estimates) on distinct differences. The sum of their squares, with each difference counted once, is $O((1+\log Y)/Y)$ in normalization $1/(XY)$. Each occurs at most $|S_X|+1=o(Y/(1+\log Y))$ times, so the squared Hilbert–Schmidt error is $o(1)$. For centered polynomials [the sifted multiplier argument](SIFTED_MULTIPLIER.md#1-statement) uses only the class law, the diagonal concentration on units and the uniform distinct-position estimate. These have just been verified. Apply [the polynomial and approximation argument](MIXED_LAW.md#3-proof-of-the-mixed-law) unchanged to obtain (3) and its translated assertions.

**Matrix on signed powers.** With $w(n)=Y/\log n$ on $I$ take
$$
       g'=a-\mathbf1_I w(L_{X^{c_0}}+T_*).
$$
Use the classes, translated columns, and $R_r$ of [the matrix estimate](DYADIC_MATRIX.md#1-the-matrices). Then on the indicated sets of shifts
$$
    \big(\langle g'_{r,h},g'_{r,k}\rangle\big)_{h,k}
          =(1-\alpha){\rm Id}+\frac{W}{Y\varphi(W)}R_r+o(1)
                    \qquad\text{in operator norm}.                 \tag{4}
$$
The diagonals follow from (2) of the Gram calculation since $w=1+O(1/Y)$. The new pure mixed terms off the diagonal have power savings by [the marked estimates](MARKED_RESTRICTION.md#1-estimates) and partial summation. For one actual prime use (2) there with $v_p=w(p)\mathbf1_{p\equiv s\bmod W}$. Replacing $w$ at a shifted input by $w(p)$ costs $X^{-1/2+o(1)}$ per entry. The squared error sum on distinct differences is $O_W((1+\log Y)/Y)$ as before. Use the [signed-power norm estimate](SIGNED_MOMENTS.md#3-an-arbitrary-additional-set) as in [the original matrix proof](DYADIC_MATRIX.md#3-an-actual-prime-at-one-position). This proves (4). In particular the smooth term in $R_r$ still uses the [mean of the squared density](DENSITY_DRIFT.md).

## 3. Numerical consequences

Write $\alpha_0=0.565329$, $\rho=1-\alpha_0$, $b=2\log2$, $n_0=b\exp(-5/b)/4$ and $\beta_*=1.278488746030$. With the mixed law (3), [the centered quadratic argument](SIX_MARGINS.md#3-extracting-the-nonzero-coefficients) gives at any limit $e$ of $E_X$
$$
   e\le L^2,\qquad
       \liminf(P+N_5)\ge\beta_*+\alpha_0 n_0-\sqrt{L^2-e}
$$
along the corresponding subsequence. Replacing $\alpha$ by its lower bound only weakens the result. The [far negative estimate](FAR_PHASE.md) still applies to the original primes. For $z=L-\sqrt{L^2-e}$ we have $z=(e+z^2)/(5\rho)$, hence $z\ge e/(5\rho)+e^2/(5\rho)^3$. The [retained-data comparison](SIX_MARGINS.md#4-upper-comparison-on-the-retained-data) gives
$$
       \limsup(N_5^*-R_{5,X})
       \le n_0\left(1+\rho(5/b+3/2)\frac{4096}{4095}\right).
$$
This proves (1) and the three implications by subtraction.

For (2) use (4) in [the even moment argument](MOMENT_FLOORS.md#3-all-fixed-even-moments). All occurrences of the residual mass $1-c$ there can be taken as $1-\alpha$, and then bounded above by $\rho$ in the resulting formulas. The [thirteen-prime lower sum](CLASS_PERIOD.md) is unchanged. For example $Q_*=1.635895084790$ gives the lower bounds
$$
   \liminf U_{2k}\ge(4Q_*)^k/\rho^{2k-1}-\rho(2k)!\,b^{2k},
       \qquad \liminf_{z\to\infty}\liminf_X\mathcal T_W(X)
                       \ge4Q_*/\rho
$$
on a sequence with $P\to0$. The matrix bound at the weaker $\rho$ follows by adding a nonnegative diagonal to the positive semidefinite comparison from (4), so the [principal block calculation](MOMENT_FLOORS.md#4-the-principal-block) applies too.

The [exact check](check_marked.py) computes the grid, compares 160 smaller cases to direct rational summation, checks 6400 determinant identities and bounds the displayed constants. These calculations use Python with integer and rational arithmetic. The marked comparison has no Lean formalization in this repository.
