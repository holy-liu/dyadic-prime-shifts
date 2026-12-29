# A rescaled clip and a four-power upper test

The nonzero energy correction to the negative tail can be used without knowing any individual clipped translate. One still needs **one** clipped second moment. We give a second version that uses class information and also keeps the discrepancy at zero. Both are upper bounds for actual primes. The needed estimates on their right sides are open.

## 1. Two sufficient conditions

Use $U_2=2Y\mathbb E_{d,d'\in\mathcal D} R_*(d-d')$ from [the corrected moment test](SPARSE_TAIL.md#1-two-different-targets) and $H_X$ from [the full block](BLOCK_UPPER.md#1-the-test). Thus $R_*(s)=m(s)-\Lambda_X B(s)$ except that it is zero on $\mathcal D\cup\{0\}$, and $H_X$ is the integral of $[t]_5^2$ against the table with the cross differences erased. Keep the diagonal in this second integral. Define for nonzero $h$
$$
      A(h)=\frac1D\sum_{d\in\mathcal D}R_*(d-h),\qquad
      \mathcal A_X=\sum_{h\in S_X}|A(h)|^2 .
$$
Here $S_X$ is any admissible set as in [the oriented test](SHIFT_CLASSES.md#2-testing-an-integer-vector) and $A(h)=\bar A(h)$ in that note. Use $q=0.0340367$, $\kappa=0.400274$ and let $H_0$ be the Laplace value given there. The first sufficient condition is
$$
 \boxed{\displaystyle
   \limsup_X\left(U_2+\frac{35}{18}(H_0-H_X)-3.69\mathcal A_X\right)
                     \le 0.3974624.}                                \tag{1}
$$
The entries $A(h)$ only use the original prime counts on translated cross blocks with the target counts and the diagonal removed.

For a fixed primorial $W$ and $u>0$ set
$$
 \begin{aligned}
 \mathcal D_W(u)
   &=\sum_{h\in S_X}\mathbb E_r
               |A_r(h)-u C_r^\circ(h)|^2,\\
 \mathcal D_W^+(u)
   &=\mathcal D_W(u)+\mathbb E_r
               |\Lambda_X b_r+u C_r^\circ(0)|^2 .
 \end{aligned}
$$
Here the entries in each class are [the two retained tables](SHIFT_CLASSES.md#1-the-oriented-data). Set $u_*=1/\gamma=b^2/T_0$. The second sufficient condition is
$$
 \boxed{\displaystyle
  \limsup_X\left(U_2+2(2u_*-u_*^2)(H_0-H_X)
                 -7.99\mathcal D_W^+(u_*)-20u_*\kappa E_X^\circ\right)
                     \le0.3833018.}                                  \tag{2}
$$
Averaging to a coarser primorial can only decrease the squared discrepancies. Indeed each coarse entry is the conditional mean of the finer entries, by the unit count and the orientation of the prime. In particular (2) can exploit variation between classes even when the mean discrepancy vanishes.

**Theorem.** Either (1) or (2) implies
$$
  \limsup_X(N_5^*-\kappa E_X)<q,\qquad \liminf_X P>0.0051267.
$$
The full tail $N_5^*$ dominates the original shorter tail $N_5$. In fact the following inequality holds without either assumption. Put
$$
     B(u)=20u(q-n_0/2)-b^2+(2u-u^2)H_0 .
$$
For any fixed $u>0$ and fixed $0<\eta<8$,
$$
 \boxed{\begin{aligned}
 20u(N_5^*-\kappa E_X-q)
     \le{}& U_2+2(2u-u^2)(H_0-H_X)\\
           &-\eta\mathcal D_W(u)-20u\kappa E_X^\circ-B(u)+o(1).
 \end{aligned}}                                                       \tag{3}
$$
At $u=u_*$ replace $\mathcal D_W$ by $\mathcal D_W^+$. The original $E_X$ and its version $E_X^\circ$ after deletion differ by $o(1)$.

## 2. Three identities in the same normalization

Use the integer vector $g$ and operator $T$ in [the oriented calculation](SHIFT_CLASSES.md#2-testing-an-integer-vector), and $d\nu=|\widehat g|^2d\xi/(XY)$. For $f(t)=[t]_5$ we have
$$
  \int t^2d\nu=U_2+b^2+o(1),\qquad
  \int f(t)^2d\nu=2H_X-H_0+o(1),\qquad
  \int(-t-5)_+d\nu=2N_5^*-n_0+o(1).                                \tag{4}
$$
We give the reduction to the earlier comparison arguments, to specify the treatment of the low frequencies and of $W$.

For the first identity expand $t^2$ and average [the one-displacement formula (3)](SHIFT_CLASSES.md#3-correlations-at-one-displacement) over $r$. The diagonal contributes $(1/2+o(1))Y^2/D=b^2+o(1)$. For each $d$ there are [at most three](SHIFT_MATRIX.md#2-deleting-edges) values of $d'$ with $d-d'\in\mathcal D$, so removing these terms costs $O_W(Y\ell/D)=o(1)$. The remaining error is smaller than any fixed power of $Y^{-1}$.

For the two other identities use the upper Ramanujan range $Z_u$ in [the clipped calculation](SHIFT_CLASSES.md#4-clipped-terms). Its squared mass tends to $1/2$ as does its inner product with $a$. All off-diagonal correlations with itself or $a$ in the required range save every logarithmic power. Hence the [polynomial comparison](RESIDUAL.md#2-half-of-the-gaussian-law) applies to $a$ and $a-Z_u$. The subtracted part has the effect of half the Laplace law of scale $b$ for either continuous test in (4). Under that law the expectations of $f^2$ and $(-t-5)_+$ are $2H_0$ and $2n_0$. For $f^2$ the remaining low vector $Z_l$ has norm $o(1)$ and the deleted contribution is $o(1)$ by [the zero-shift projection](DELETION.md#5-the-zero-coefficient), since $f^2$ is even.

For the negative tail one needs more than small mass. Remove the factor $w$ in the low vector at squared cost $O_W(Y^{-2}Y^{-2/3})$, which is negligible even after multiplication by $Y$. On expanding the finite unit factor, the remaining vector has the same Ramanujan coefficients as $2Z_l$ in [the low denominator calculation](LOW_ARCS.md#2-three-estimates-for-the-small-denominators), with denominators $q$ satisfying $q/(q,W)\le\exp(Y^{1/3})$ on squarefree support. All are at most $W\exp(Y^{1/3})$. The proof there for the nonnegative test uses a bound on the sum of **absolute** tail contributions over denominators, still valid with this fixed extra factor at the upper endpoint. At each fixed denominator the limiting band averages at the rational frequency agree, so the limiting contribution is zero. Thus the weighted square of the low vector against $(-t-5)_+$ tends to zero. The corresponding square for $a-Z_u$ is bounded as in [the negative-tail comparison](LOW_ARCS.md#3-a-positive-measure-for-the-negative-tail), and Cauchy–Schwarz finishes (4).

## 3. Which part of the square is available?

The identity
$$
  t^2=(t-u f)^2+(2u-u^2)f^2+10u\big((t-5)_++(-t-5)_+\big)           \tag{5}
$$
holds on all three intervals of the clip. Let $H=(T-u f(T))g$. By [the oriented projection (2)](SHIFT_CLASSES.md#2-testing-an-integer-vector),
$$
             \|H\|^2\ge\eta\mathcal D_W(u)-o(1) .
$$
Indeed the array norm of the discrepancy is at most $(1/\sqrt8+o(1))\|H\|+o(1)$. Young's inequality with a fixed margin gives the displayed bound even when $\|H\|$ is unbounded. At zero the remaining contribution of $p_r$ is $(1-u\gamma)p_r$, so when $u=u_*$ the larger square $\mathcal D_W^+(u_*)$ is allowed. For bounded $\|Tg\|$ the proof of [separation](ESCAPE.md#4-projecting-the-tests) places the two contributions on different integer sets, in the iterated limit there.

Integrate (5), drop only the nonnegative term involving $(t-5)_+$, and apply (4). This proves (3). The [rational bounds](check_escape.py) give $1.08234961<u_*<1.08234962$ and $B(u_*)>0.3833018$. Taking $\eta=7.99$ proves the first conclusion from (2).

For (1) use $W=2$, $u=7/6$, $\eta=7.99$ and $q'=20u\kappa$. For any real $d,c'$,
$$
 \eta(d-u c')^2+q'(c')^2
   =\frac{\eta q'd^2+((\eta u^2+q')c'-\eta u d)^2}{\eta u^2+q'}
   \ge 3.69d^2.
$$
Take $d=A(h)$ and $c'=C^\circ(h)$ and sum. Since $2(2u-u^2)=35/18$ and $B(7/6)>0.3974624$, (3) gives the first conclusion from (1) as well. In either case [the lower bound at cutoff 5](WINDOW_TAIL.md#1-two-margins) now gives the stated strict lower bound for $P$.

[Lean](EscapeChecks.lean) checks finite algebra including the budgets from rational input intervals. The prime estimates, the array limits and the two sufficient hypotheses remain outside those checks.
