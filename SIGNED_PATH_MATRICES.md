# Verifying the two matrices for three differences

Use $a,b,z=a\bar b,u=\Re z,d=(|a|^2+|b|^2)/2$ and the two choices of $h,w$ and $\mathcal M$ in [Signed Paths](SIGNED_PATHS.md#2-the-two-matrices). All decimals in the certificates are rationals.

## 1. Two positive differences and one negative difference

Here $h=z|z|^2$ and $w=0.075dz$. Use the [same polygon and two radial parameters](PRIME_PATHS.md#4-verifying-the-matrix-on-the-whole-polygon). With $a=\sqrt{s}\,v$, $b=\sqrt{s}\,t v'$ divide by $s$ and put $d_0=(|v|^2+t^2|v'|^2)/2$, $z_0=tv\overline{v'}$. Replace $d,z,h,w$ by
$$
                 d_0,\quad z_0,\quad s^2z_0|z_0|^2,\quad
                               0.075s\,d_0z_0 .
$$
On the two edges and $t,s$ the degrees are at most $(3,3,3,2)$. In the first two variables the Bernstein coefficients of $v|v|^2$ at index $j$ are the averages of
$$
         c(a\cdot b),\quad a(b\cdot c),\quad b(a\cdot c)
$$
on the list $a,b,c$ of the two endpoints with $j$ copies of the right one. Here a dot is the real scalar product. This is the symmetric trilinear expression agreeing with $v|v|^2$ when the three entries coincide.

The [program](check_signed_paths.py) uses the same denominators $T=3D_0^3$ on each edge as in the earlier note. With positive matrix multiplier $4000\cdot3T^2$ the term $s^2z_0|z_0|^2$ has coefficient multiplier $12000$ at $(i,l)=(3,2)$ in $t,s$ and zero elsewhere. The two terms in $0.075s d_0z_0$ have multipliers $75li$ and $225l\mathbf1_{i=3}$. As before store twice the off-diagonal entry. The test passes on all 144 ordered edge pairs in 5,238 final cells of depth at most 16. Near $d=0$ each linear diagonal term is at least $0.002d$ and all other terms are $O(d^2)$. Thus the strict test on the polygon implies positive semidefiniteness at every frequency for sufficiently long bands by compactness.

## 2. Three positive differences

Now $h=z^3$, $w=0.048dz+0.073z^3$. The lower right entry of $\mathcal M$ is positive for $d>0$ at every frequency for sufficiently long bands. Indeed, at every limit of $z$ we have
$$
              -1/2\le u\le1,\qquad (3-2u)|z|^2\le1 .                \tag{1}
$$
The phases with mean $z$ have second moment tending to the same limit by increasing both indices by one. Taking the absolute value of the centered second moment gives $|z-z^2|\le1-|z|^2$. Squaring yields (1), with the lower real bound also following from the doubled cosine identity. Dividing the lower diagonal by $d$ gives a lower bound $0.0475+0.048u-0.073|z|^2$. This is strictly positive in the limit, since $(0.0475+0.048u)(3-2u)>0.073$ on the stated interval by concavity and the endpoints.

Use the first array of 3,185 directions and their reflections from [the binary word bound](BINARY_PRESSURE.md#1-a-finite-family-of-entropy-bounds), together with direction zero. Write $\mathcal H$ for the resulting minimum of affine entropy bounds. We prove strict positive definiteness at all limiting pairs with $d>0$ satisfying
$$
          \mathcal H(a),\mathcal H(b)\ge0,\qquad
          \mathcal H(a)+\mathcal H(b)\ge0.665.                      \tag{2}
$$

### Reduction to upper radii

For prescribed directions suppose $x,y\in[0.4,1]$ are upper bounds on the two radii. It suffices to verify strict positivity at **both upper radii together**. To see this, use the representation with $s,t$ in §1 with $|v|=x, |v'|=y$, interchanging the inputs if necessary. The interchange conjugates $z$ and only reverses the sign of the off-diagonal. The matrix divided by $s$ uses $s^2 z_0^3$ in place of $h$ and $0.048s d_0z_0+0.073s^2 z_0^3$ in place of $w$. Take its Bernstein coefficients of degree two in $s$. At index zero the matrix is strictly positive diagonal. At index one, after division by $d_0$, its diagonal entries are bounded below by $0.062,0.0235$ respectively and its off-diagonal has absolute value at most $0.024$. Their product exceeds $0.024^2$. It remains to take $s=1$.

In $t$ use degree three. Index zero is again positive diagonal. Write $c$ for the cosine of the angle between the inputs. At index one the diagonal entries are
$$
  0.095x^2+(0.104-0.024x^2)xyc/3,\qquad
  0.0475x^2/2+0.024x^2xyc/3 .
$$
These are at least $0.008x^2,0.015x^2$ using $y\le2.5x$. The absolute off-diagonal is at most $0.008x^2$. At index two, the coefficient of $d_0$ is $(x^2+y^2/3)/2\ge0.57xy$. The linear contributions in $t$ are twice those at index one. Hence the diagonals are at least $0.038xy$ and $0.011xy$, and the absolute off-diagonal is at most $0.016xy$. Both tests are strict. Only the coefficient at $t=1$ remains, which proves the reduction.

### Enclosing the endpoint test

By (2) we can take an entropy fraction $l\in[0,1]$ giving floors $0.665l,0.665(1-l)$ in the respective bands. Use interchange to make $l\le1/2$, and common conjugation to put the first direction in the upper half-plane. Both upper semicircles are parametrized by
$$
                 \frac{(2Uq,U^2-q^2)}{U^2+q^2},\qquad
                           -U\le q\le U,\quad U=2^{19}.
$$
Allow reflection of the second. Start with eight equal sectors per direction, eight equal intervals for $l$ and both signs. Each sector has angular length less than $\pi$. The minimum projection on a fixed direction, when positive at both ends, occurs at an endpoint. Thus from any one certified $(A_0,B_0,P_0)$ and a lower endpoint $l_0$ of the relevant entropy fraction we get the radius bound
$$
 \frac{P_0-10^8(0.665l_0)\log 2}
      {100\min_{\rm endpoints}(A_0\cos\theta+B_0\sin\theta)}
$$
when the denominator is positive. The angle $\theta$ is taken before reflection. The routine uses $0.69314717$ for the lower bound on $\log 2$, the unit coordinates rounded down at scale $10^6$ and a subtraction of $|A_0|+B_0$ in the scaled projection. A floating ratio chooses the direction only. Round the radius up at scale $10^5$, cap by one, and increase to at least $0.4$ as allowed by the reduction. For the second fraction use the lower endpoint of $1-l$.

Enclose $c$ by the four corner dot products and include $1,-1$ whenever the two direction intervals can coincide or be antipodal, respectively. For the same half-plane the extreme of $-1$ can occur only at a corner. With reflection the same holds for $1$. The dot products are enlarged in both directions by $(4\cdot10^6+2)/10^{12}$ before outward rounding.

At the two radius caps put $r=xy$, $d=(x^2+y^2)/2$, $t=r/d$, $v=r^3/d$ and $c_3=4c^3-3c$. The diagonals after dividing by $d$ are
$$
 \begin{aligned}
        D&=0.19+(0.104t-0.048r)c+0.927v c_3,\\
        J&=0.0475+0.048rc+0.073v c_3 .
 \end{aligned}
$$
The determinant check is
$$
              4DJ>(1-c^2)(0.854v(4c^2-1)-0.096r)^2 .
$$
Use the interval for $c$, including the extrema at $\pm1/2$ for $c_3$, and round outwards at scale $10^5$. In unresolved cells bisect the first sector, second sector and entropy interval in cyclic order. The integer check gave 1,492,275 final cells with depth at most 26 on this run. Different proposals can change the subdivision. Every leaf is verified directly.

All array bounds fit signed 64-bit integers. In particular $2U^2\cdot10^6<5.5\cdot10^{17}$, and the scaled projection uses at most $4\cdot10^{13}$. The pressure numerator before radius division is at most $3.2\cdot10^{18}+4\cdot10^{13}$. In the endpoint test put $S=10^5$. The cubic numerator has absolute value at most $7S^3$. The product bounds use factors at most $160S$ and $4S$. The final two sides are bounded by $16S^3$ using the ranges asserted in the program. The earlier [pressure verification](BINARY_PRESSURE.md#1-a-finite-family-of-entropy-bounds) gives the bounds used in building the array.

## 3. Removing the exceptional frequencies for the first matrix

Let $E$ consist of frequencies where the first matrix is not positive semidefinite. We show $\nu_G(E)=o(1)$, using the same $F,G,Z$ as in [Prime Paths](PRIME_PATHS.md).

For small enough $d>0$ both linear diagonal terms dominate the quadratic and cubic terms, uniformly in the two phases. At $d=0$ the matrix is zero. At any nonzero $d$ with $z$ nonnegative real the matrix is positive definite, since it is diagonal and $0.104-0.048d>0$. By compactness, there is a fixed $\epsilon>0$ such that for all sufficiently large $X$,
$$
  \xi\in E\quad\Longrightarrow\quad
  |z|-u\ge\epsilon,\qquad
  \mathcal H(a)+\mathcal H(b)\le0.665-\epsilon .                     \tag{3}
$$
Indeed both limiting entropy bounds are nonnegative by the word estimate, and (2) would imply strict positivity. The set $E$ imposes no condition on the signed choice of primes.

**Outside small denominators.** The first $L=\lfloor(\log_2 X)/2\rfloor$ digits of $2\xi$ give a cover of $E$ by $O(X^{0.665/4})$ grid intervals of length comparable to $X^{-1/2}$. Apply the [word estimate](BINARY_PRESSURE.md#1-a-finite-family-of-entropy-bounds) separately on the two bands, using boxes of width $1/Y$ and the slack in (3). Outside
$$
              \bigcup_{q\le X^{0.1665}}\{\xi:\|q\xi\|\le5X^{-0.3335}\}
$$
we have $q+\sqrt X\|q\xi\|>X^{0.1665}$ for every $q$. Choose a point outside this union in every grid cell needed there. The [local prime estimate](SHORT_SPECTRUM.md) gives $\nu_F$ mass at most $X^{-0.1665+o(1)}$ in each such cell. Since $0.665/4<0.1665$, the sum tends to zero.

**Inside the union.** Apply [Rational Tail](RATIONAL_TAIL.md) with the following parameter changes. The upper bound for $q$ now has exponent $0.1665$, and $|t|\le5X^{0.6665}/q$ in the notation $\xi=h/q+t/X$. In the intervals $[a_1,a_2]$ for $\log_X q$ of width at most $0.00001$, take
$$
        Q=X^{a_2},\qquad T=X^{0.6665-a_1+0.00002}.
$$
The [hybrid density estimate with exponent $12/5+\varepsilon$](https://arxiv.org/pdf/1405.6592#page=2) applies with $2a_2+\log_X T\le0.83303$ and $2.40001\cdot0.83303<2$. For [Pintz, Corollary 2, (2.17)](https://arxiv.org/pdf/1804.05552#page=4) take $\varepsilon$ sufficiently small, at most $0.0001$, and the width for near zeros less than $\varepsilon^3/2$. Then $(6a_2+2\varepsilon\log_X T)(1+\varepsilon)<1$. The contour error used there is still $O(X^{0.2}Y^{O(1)})$ since the range of $t$ has decreased. Even the estimate using the sum $O(q)$ of absolute character coefficients, before squaring and summing over the fractions, costs at most $X^{-2+4\cdot0.1665+0.6665+0.4+o(1)}$.

By (3) one band has entropy bound at most $0.3325$. This suffices for the large odd part argument there, which only needs fixed slack below $0.4$. The block length bounds are unchanged because $0.1665<1/4$. In the small odd part argument $v_2(q)\le0.1665\log_2 X$ precedes the split at $\lfloor\log_2(X/(1+|\Im\rho|))\rfloor$, since $1+|\Im\rho|\ll X^{0.66652}$ for the zeros used here. As in that proof, outside mass $O_\delta(Y^{-2})$ for each zero in its normalized numerator and $t$ integral, the two means are within arbitrarily small fixed $\delta$ of their middle sums divided by the full lengths. The two middle sums would give $z$ within $O(\delta+\operatorname{ord}_l(2)/Y)$ of a nonnegative real for odd part $l$, because their main terms are nonnegative multiples of the same periodic mean. Here take order one for $l=1$. Thus $|z|-u\ge\epsilon$ forces order $\gg_\epsilon Y$. It also forces the two middle runs to have length $\gg_\epsilon Y$, as $|a|,|b|\ge\epsilon/2$. This replaces the negative dot product in [the small odd part argument](RATIONAL_TAIL.md#4-small-odd-part). The same word count on blocks of length $\lfloor\log_2 l\rfloor$ gives its contradiction, and summing the error terms gives $\nu_F(E)=o(1)$.

**The comparison sequence.** Finally,
$$
                   \int |z|^2(d-u)\,d\nu_Z=o(1).
$$
The two products $|z|^2d, |z|^2u$ each average shifts formed from the difference of two independent cross differences plus a third signed same-band or cross difference. Their local terms are both $\Gamma_3$ as in [the comparison](PRIME_PATHS.md#2-removing-the-comparison-sequence-from-the-cross-term). A zero shift has probability $O(Y^{-2})$ by fixing all but one cross difference. The integrand multiplier is nonnegative and at least $\epsilon^3/4$ on $E$ by (3) and $d\ge|z|$. Therefore $\nu_Z(E)=o(1)$ and $\nu_G(E)\le2\nu_F(E)+2\nu_Z(E)=o(1)$, as required.
