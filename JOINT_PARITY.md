# A parity test for the two-direction inequalities

Can the constraints in [the joint bound](JOINT_CHANNELS.md) by themselves imply the required determinant inequality? Here is a negative answer at the level of limiting tables. The example preserves the two signs of the sixth layer, the complementary-pair formula on four factors, both entry directions, and the square constraints used in that proof.

This is a relaxation. It supplies no set of actual prime pairs at specified differences. In particular the parameter below is a perturbation of a bilinear form, with no asserted value for primes.

## 1. A symmetric nonnegative table

Use $M$ for the limiting mass on prime-factor profiles in units of $X/\log X$. For a fixed number $j$ of prime factors on a fixed rough support this is the ordered prime-product integral, equivalently the symmetric simplex integral with density $1/(j!\prod u_i)$ in the first $j-1$ coordinates and $u_j=1-\sum_{i<j}u_i$. On the prime profile use mass one. Define $N$ by giving each layer its sign $(-1)^j$ before summing. We use squarefree profiles, so the number of factors equals the number of prime-power blocks. For the full signed weight $E$ use the sum of its even-layer integrals. The [layer masses](RANK_MASS.md#1-statements) and [absolute convergence](ABSOLUTE_MASS.md#1-absolute-mass) give
$$
 \begin{array}{c|rrrr}
              &P&B&E&K=B-E\\ \hline
 M            &1&b&1&b-1\\
 N            &-1&b&1&b-1
 \end{array}
 \qquad b=2\log 2.
$$
For $0\le d\le1$ set
$$
                T_d(f,g)=M(f)M(g)-d\,N(f)N(g).
$$
This table is symmetric and takes nonnegative values on pairs of nonnegative profiles, since the product measure on layers $i,j$ is multiplied by $1-d(-1)^{i+j}$. Both directions use the **same** parameter.

In particular $T_d(P+E,J)=2M(J)$ for every integrable profile $J$, and $T_d(E,E)=T_d(P,P)=1-d$. All linear identities between the profiles, including the split of $K$ in [the common restriction](JOINT_CHANNELS.md#3-two-inequalities-with-retained-terms), hold exactly. Moreover
$$
 \begin{aligned}
 T_d(K,K)&=(1-d)(b-1)^2,\\
 T_d(E,K)=T_d(K,E)&=(1-d)(b-1),\\
 x_+=x_-&=(1+d)b,\qquad F=(1-d)b^2 .
 \end{aligned}
$$
Thus the earlier interval for the signed self-correlation holds and the mismatch of the two directions vanishes.

## 2. Why the marked squares and both lower tests allow this table

The prime row and column agree and are $M(J)+dN(J)$. We justify compatibility with the estimates (5) of [the joint calculation](JOINT_CHANNELS.md) rather than merely checking the final numerical interval. This is an application of the [classical parity example](https://terrytao.wordpress.com/2015/01/29/254a-supplement-5-the-linear-sieve-and-chens-theorem-optional/). An earlier [shifted version](MARKED_PARITY.md) also models the local factors of a shifted prime.

For this comparison only, take a one-variable sequence on $[X,2X)$ of weight $1+d\lambda(n)$ with $\lambda(n)=(-1)^{\Omega(n)}$. Normalize the sums by $Y/X$ with $Y=\log X$. On squarefree products with a fixed number of factors this gives exactly the factor $1+d(-1)^j$ multiplying the ordinary mass. Repeated factors on each fixed rough support are negligible. The logarithmically weighted two-factor integrals converge at the small end, so fixed lower cuts may be removed after the limit. This yields the required action on $P,B,H,H_1,J_1,\Gamma$ and both signs of the selected six-factor layer. All switched upper estimates against the prime position of the form $T(P,J)\le4M(J)$ hold for nonnegative profiles since the coefficient is at most two.

For each $s\le\sqrt X$ the sum over multiples of $s$ is
$$
 \frac Xs+O(1)+d\lambda(s)\sum_{X/s\le m<2X/s}\lambda(m)
       =\frac Xs+O_A\left(\frac{X}{sY^A}\right)
$$
for every fixed $A$, by complete multiplicativity and the classical prime number theorem error for the summatory Liouville function. This last form follows from $\lambda(m)=\sum_{l^2\mid m}\mu(m/l^2)$ by splitting at a sufficiently large log power and using the corresponding Möbius estimate. The errors allow every fixed divisor multiplicity in the square proof. The local density here is $1/p$. The leading singular factor is one and the normalization is $Y/X$. The following checks concern the **normalized inequalities**, not equality of each local density to that in a prime progression.

* In the lower sieve the product at $X^z$ is asymptotic to $e^{-\gamma}/(zY)$ by Mertens. A marked prime contributes density $1/p$ with the same limiting integral as $1/(p-1)$ on a fixed power range. This gives the same $f,g_*$ and the same pointwise recovery of $\Gamma$.
* In the square take diagonalizing density $1/(p-1)$ in place of $1/(p-2)$, now including two. The sum over squarefree $j\le Z$ of $1/\varphi(j)$ is $\log Z+O(1)$ by the harmonic convolution in [the square argument](EVEN_SIEVE.md#3-a-square-that-covers-most-semiprime-weights), with leading Euler factors $(1+1/(p-1))(1-1/p)=1$. The marked first and second moments and every fixed rough response in [the profile calculation](MARKED_SQUARE.md#3-realizing-the-responses-by-a-single-square) are unchanged, since the prime divisors in the limiting integrals tend to infinity and $v(t)=O(t)$ controls the small end. The normalized quadratic cost is again $4(\nu+2r\lambda+\lambda^2)$, with $\lambda$ now the scalar profile parameter.
* Nonnegativity permits discarding the other layers in the same manner. The small-cut removal for the retained profiles can also be done on the limiting integrals by absolute convergence. In particular the comparison holds for the two profiles together, not only for the separately optimized coefficients.

This proves compatibility with both inequalities (5), hence with the residual window (6) and the joint inequalities (7)–(8). The check is for the listed estimates. It does not construct a common sequence realizing the translation equations for different $h$.

## 3. Size of the obstruction

The logarithmic determinant in this table equals
$$
       16\left((1-d)^2 b^2-(1+d)^2 b^2\right)=-64d b^2.
$$
For $d=1$ the prime-prime entry is zero and the determinant is below $-122$. More subtly, $d=1/250$ already violates the proposed $-0.485809$ threshold while the prime-prime entry is $249/250$. Taking $d=1/200$ violates even $-0.52041796$. Both comparisons follow from $b>1.38$.

Thus a proof using only these normalized constraints cannot give either threshold. Further information could involve the use of the same primes across different shifts, or a correlation sensitive to parity beyond the one-variable divisor averages. This example leaves both the actual determinant inequality and the fixed split undecided.
