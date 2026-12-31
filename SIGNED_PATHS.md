# Paths through a common prime with three prescribed signs

Let $D=2^j-2^i$ be one [cross difference](README.md#the-question) with the two exponents independent and uniform. Use independent copies to form
$$
       K_3=D_1+D_2+D_3,\qquad K_{21}=D_1+D_2-D_3 .
$$
As in [Prime Paths](PRIME_PATHS.md), put $Y=\log X$, $I=[X,2X)\cap\mathbb Z$ and $F=(Y/2)\mathbf1_{I\cap\mathbb P}$. For each random shift $K$ define
$$
     H(K)=\frac2X\sum_n F(n)
                 \min\big(\mathbb E F(n-K),\mathbb E F(n+K)\big).
$$
For the single-difference statistic $P_X=(2/X)\sum_n F(n)\mathbb E F(n+D)$ we prove
$$
 \boxed{\begin{aligned}
  \liminf_X (H(K_3)+0.104P_X)&\ge0.01296385,\\
  \liminf_X (H(K_{21})-0.076P_X)&\ge0.180999012 .
 \end{aligned}}                                                      \tag{1}
$$

Both expectations in each minimum use exactly three differences. For $K_3$ the two directions correspond to larger and smaller primes. For $K_{21}$ the shift can have either sign. In that case the conclusion concerns the two orientations of the **signed digits**, without a prescribed order on the number line.

At every sufficiently large scale with $P_X\le0.12$, there are $\gg X/Y$ primes $p$ with $\gg Y^5$ different smaller primes $q$ and $\gg Y^5$ different larger primes $r$ such that $p-q$ and $r-p$ each have the form $K_3$. This gives $\gg XY^9$ increasing triples. In each gap the three low indices can be paired with the high ones by any of the six permutations. There are 924 positions on the combined path, given by taking equally many low and high indices from the combined sets and adding their paired differences to $q$. All but $q,p,r$ can be required to have a factor below $X^\eta$, for any fixed $\eta>0$.

For $K_{21}$, the analogous assertion of $\gg X/Y$ primes with $\gg Y^5$ partners of **each orientation** holds at every sufficiently large scale, without the condition on $P_X$. The two sets of middle primes are obtained separately. For each assertion we can select $\gg Y$ partners of each orientation at each retained prime with mutually spaced indices and simultaneous exclusions for all pairs of selected partners as in [Path Selection](PATH_SELECTION.md). These results leave open the case of one difference.

## 1. An additional nonnegative count

Use $z=a\bar b=\mathbb E e(-D\xi)$, $u=\Re z$, $d=(|a|^2+|b|^2)/2$, the measures $\nu_J$, the comparison $G=F-Z$ and the notation $\int'$ of [Prime Paths](PRIME_PATHS.md#1-the-signed-test). Put $h=\mathbb E e(-K\xi)$, so $h=z^3$ or $z|z|^2$. Write
$$
             S(n)=F(n)\operatorname{sgn}\big(\mathbb E F(n+K)-\mathbb E F(n-K)\big),
       \qquad I(g)=\int' g\,\Im(\widehat F\overline{\widehat S}) .
$$
The minimum equals $\int \Re h\,d\nu_F+I(\Im h)$. For any nonnegative $\alpha,\rho$, take
$$
                         w=\alpha dz+\rho h.
$$
Then
$$
                 \int\Re w\,d(\nu_F-\nu_S)+2I(\Im w)\ge0 .           \tag{2}
$$
Indeed it is the integral of the real part of $w(\widehat F+\widehat S)\overline{(\widehat F-\widehat S)}$, with normalization $\int'$. Both sequences $F\pm S$ are nonnegative. The multiplier $dz$ adds to $D$ a difference of two powers from the same randomly chosen band. Thus $w$ is a nonnegative combination of shifts. The same sign function must be used for this second count.

Subtract (2). The comparison formulas of [Prime Paths, §2](PRIME_PATHS.md#2-removing-the-comparison-sequence-from-the-cross-term) now give
$$
 \begin{aligned}
 H(K)\ \ge\ &(1-\rho)\Gamma_3-\alpha\Gamma_2
       +\int\Re(h-w)\,d\nu_G+\int\Re w\,d\nu_S\\
       &+\int'\Im(h-2w)\Im(\widehat G\overline{\widehat S})+o(1).
 \end{aligned}                                                       \tag{3}
$$
In the local factor calculation, a same-band difference contributes the same limiting squared modulus of an orbit mean as $D$ does. There is no zero shift in $dz$. For the low band the sum of the two subtracted low powers is at most the first high power, and a positive low power is still added. For the high band reduce modulo the first high power. For $K_{21}=0$ the last difference is determined by the first two, so the probability is $O(Y^{-2})$. The diagonal therefore contributes $o(1)$. Also $|\Im h|\le3|z||\Im z|$ and $|\Im(dz)|=d|\Im z|$. Thus $\int (\Im(h-2w))^2/d\,d\nu_Z=o(1)$ as before.

For the new upper bound $\Gamma_2<1.113$, use $\beta=\Gamma_1<1.304$, where $\Gamma_1$ is the same sum of squared orbit means. Equality follows by the same local expansion for one difference. All summands of $\Gamma_1-\Gamma_2$ are nonnegative. The nineteen moduli in the [calculation](check_signed_paths.py) already give at least $0.1915$. We also retain $\Gamma_3>1.0124$.

## 2. The two matrices

Define
$$
 \mathcal M=\begin{pmatrix}
 Ld+Mu+\Re(h-w)&\Im(h-2w)/2\\
 \Im(h-2w)/2&Ad+Bu+\Re w
 \end{pmatrix}.
$$

| shift | $L$ | $M$ | $A$ | $B$ | $\alpha$ | $\rho$ |
|---|---:|---:|---:|---:|---:|---:|
| $K_3$ | .190 | .104 | .0475 | 0 | .048 | .073 |
| $K_{21}$ | .110 | −.106 | .032 | −.030 | .075 | 0 |

The [matrix verification](SIGNED_PATH_MATRICES.md) proves that the second row of parameters gives $\mathcal M\succeq0$ everywhere for all sufficiently long bands. For the first row the same holds outside a set $E$ where $\nu_G(E)=o(1)$ and $d$ is bounded away from zero. On $E$ the lower right entry stays nonnegative. The cross term over $E$ is $o(1)$ by Cauchy–Schwarz, since $\int d\,d\nu_S=O(1)$. This use of an exceptional set requires no smallness estimate for $\nu_S$ there.

As in [the two real quadratic forms](PRIME_PATHS.md#3-a-matrix-on-two-doubling-averages), apply the matrix to $(\Im\widehat G,\Re\widehat S)$ and $(\Re\widehat G,-\Im\widehat S)$. In (3) use $\int u\,d\nu_G=P_X-\beta+o(1)$ and $|\int u\,d\nu_S|\le P_X$. The bounds on $d$ from the same proof yield
$$
 \begin{aligned}
 H(K)+(M+|B|)P_X
   &\ge(1-\rho)\Gamma_3-\alpha\Gamma_2
       -L(\log 2+2.416\beta)+M\beta\\
   &\hspace{24mm}-A(2\log 2+3.416\beta)+o(1).
 \end{aligned}
$$
Both coefficients of $\beta$ are negative after collection. The stated bounds and $\log 2<0.69315$ give (1).

## 3. Passing to actual partners

In the first case $H(K_3)>0.00048$ for $P_X\le0.12$ at large $X$. In the second $H(K_{21})>0.18099$ at large $X$. In either case remove all exponent tuples with a distance less than a fixed $g\ge2$, including all repetitions. This costs $O_g((\log Y)/Y)$ at nonzero displacements by the ordinary two-position upper sieve. The contribution at zero is $O(1/Y)$ even for the actual primes.

With spacing, the gap determines the signed digits uniquely and has bounded multiplicity as a tuple. For $K_{21}$ the positive orientation has two positive high digits and one negative high digit, with opposite counts in the low band. Reversing the orientation interchanges these counts, so the partners are different. The [moment and selection proof](PATH_SELECTION.md#1-how-many-partners) now applies with $k=l=3$ in both cases. It only needs distinctness of the partner positions, six free indices per partner, and nonzero coefficients of absolute value at most two in differences between signed positions. Thus its upper bounds, deletion of exceptional choices and selection for any fixed number of partners all carry over. For $K_3$ the number of positions in the combined path is $\binom{12}6=924$.

The finite checks are in [Python](check_signed_paths.py) and [Lean](SignedPathChecks.lean). The analytic estimates and asymptotic arguments are written proofs. In particular these inequalities impose no lower bound on the diagonal where two of the three differences cancel.
