# Two different prime outputs in the variance comparison

We show that the [variance inequalities](ORIGIN_VARIANCE.md) can be written with all exponents in each term mutually separated. Put $F_r(n)=F(n+r)$. For the law given by $Q$, denote the expectation of the conditional covariance of $F_r$ and $F_s$ modulo $m$ by
$$
 B_Q(r,s;m)=
 \mathbb E_Q(F_r F_s)
 -\mathbb E_Q\left(\mathbb E_Q[F_r\mid n\bmod m]\,
                   \mathbb E_Q[F_s\mid n\bmod m]\right).
$$
In the first term both tests are made at the same $n$. The second term uses separate samples in the same class. We allow $Q=1$ on the odd integers of $I$ as well as the two [sieve weights](VARIANCE_WEIGHTS.md).

Use $D_a$ for the sum of $a$ independent signed differences, so $a=1,2$. Draw $D_b'$ independently. Put $w_1=1,w_2=-2.822$ and let $\mathcal G$ require all $2(a+b)$ exponents to have mutual distances at least $g$, for any fixed integer $g\ge 3$. Then
$$
 \boxed{V_Q(m)=\sum_{a,b=1}^2 w_a w_b\,
       \mathbb E\left[\mathbf1_{\mathcal G} B_Q(D_a,D_b';m)\right]
                 +o(1).}                                             \tag{1}
$$
The error tends to zero with $X$ at fixed $m,g$ and fixed $v$ in the case of $Q_v$. We do not condition the probabilities on $\mathcal G$.

On $\mathcal G$ the nonzero gap $D_a-D_b'$ is a signed sum of four, six or eight powers of two. It cannot equal a single signed cross difference. In fact, a signed expansion with digits $0,\pm1$ and no adjacent nonzero digits is unique. Parity determines whether a units digit is present. If so, reduction modulo four determines its sign. Subtract the digit and divide by two. A single cross difference with consecutive exponents reduces to one power, so it cannot occur either. The elementary identity $h_{ij}+h_{kl}=h_{il}+h_{kj}$ explains why changing the pairing in two equally oriented differences leaves the same output. Formula (1) keeps the original multiplicities.

## 1. Bounds for distinct shifts

For $j\le4$ and distinct nonzero even $r_1,\ldots,r_j$ of absolute value at most $2\sqrt X$, put
$$
                 H=\prod_i r_i\prod_{i<l}(r_i-r_l).
$$
For some fixed $A>0$ we have
$$
      \mathbb E_Q\prod_{i=1}^j F_{r_i}
         \ll \prod_{p\mid H,\ p>2}(1+A/p)
         \ll (\log Y)^{O(1)} .                                        \tag{2}
$$
Constants can depend on fixed $v$. The second inequality follows by Mertens up to $Y^3$ and the bound on $H$. For $Q=1$ or $Q_v$, this is the elementary upper sieve on the distinct positions, including the origin for $Q_v$ which is bounded by $O_v(Y)$ on $X^v$-rough integers. One may sieve all positions to the same sufficiently small fixed power and use [the simultaneous upper bound](FOUR_ORIGINS.md#2-counting-first). At a small prime with all residues forbidden, no actual prime in the interval can equal that prime. Prime positions outside $I$ contribute zero.

Here is a proof for $Q_S$, to address its possibly large values on composites. At each of the other $j$ positions majorize $F_{r_i}$ by the square in [the definition of $Q_S$](VARIANCE_WEIGHTS.md#2-a-square-on-short-moduli) evaluated at $n+r_i$ with $D=X^{1/32}$, allowing the majorant even outside $I$. On expanding all squares, the sum of absolute coefficients of divisibility tests is at most
$$
     \left(D_0 X^{j/32}\right)^2 Y^{O(1)}\le X^{3/4}Y^{O(1)} .
$$
This follows from the divisor expansion of $b_q$ and $\sum_{q\le D}3^{\omega(q)}\ll D(1+\log D)^2$. For each simultaneous system of congruences there is at most one class modulo the least common multiple. Thus we can calculate in the independent residue model with negligible total error.

Before inserting the normalizing factors, each position contributes two copies of a sum of $b_q$. At each prime a position can occur zero, one or two times. If only one position occurs, multiplicity one gives mean zero and multiplicity two contributes $1/(p-1)$. If several positions occur, the local expectation has magnitude at most $C/p^2$ when $p\nmid H$. Indeed outside all their exceptional classes every factor has magnitude $1/(p-1)$. On any one exceptional class at least one other factor has that magnitude. At $p\mid H$ use $C/p$. There are at most $3^{j+1}$ assignments of the multiplicities. Take absolute values of the model expectations after discarding the zero terms, and bound the sum by extending the moduli to all squarefree products of primes up to $X^{1/4}$. The resulting product is at most
$$
   \prod_{2<p\le X^{1/4}}
         (1+(j+1)/(p-1)+O(1/p^2))
          \prod_{p\mid H,\ p>2}(1+A/p)
   \ll Y^{j+1}\prod_{p\mid H,\ p>2}(1+A/p).
$$
Each square has prefactor $O(1/Y)$. This proves (2). When one distinct shift is zero, use the same bound with one extra factor of $Y$ and form $H$ from the remaining shifts. Indeed on prime origins both sieve weights equal $F$, and $F^2=(Y/2)F$. Use the ordinary upper sieve there.

## 2. Averaging the bounds

We justify the uniform moments
$$
                       \mathbb E_Q |U|^j=O(1)\qquad(1\le j\le4) .     \tag{3}
$$
Expand an upper bound using absolute coefficients. Each of the independent shifts has largest atom $O(Y^{-2})$. If only $l<j$ distinct nonzero shifts occur, take one representative for each and condition on them. Each of the remaining draws must equal a specified representative or zero. Sum over the finitely many patterns. The probabilities cost $O(Y^{-2(j-l)})$ and the products cost at most $O(Y^{j-l}(\log Y)^{O(1)})$ by (2) and $F_r^h=(Y/2)^{h-1}F_r$. Thus these terms are $o(1)$.

On distinct nonzero shifts, to bound the product in (2) in mean, use the arithmetic-geometric mean inequality over the bounded number of factors of $H$. It suffices to bound
$$
          \mathbb E_{r\ne0}^{\,\prime}\prod_{p\mid r,\ p>2}(1+B/p)
$$
for any fixed $B$, with $r$ a signed sum of at most four independent differences. Expand on primes up to $Y^3$, paying a factor $1+o(1)$ for the remainder. Fixing all but one exponent gives the order bound $1/t_q+O(1/Y)$ for each odd squarefree $q$. The argument for [the tail in §1](VARIANCE_WEIGHTS.md#1-local-averages) gives a bounded mean, proving (3).

## 3. Removing exceptional assignments

Without $\mathbf1_{\mathcal G}$, (1) is just bilinearity of conditional covariance. For $Q_S$ we can first drop the contribution of nonunit origin classes. Its absolute value for the full variance is $o(1)$ by (3), Cauchy and their vanishing probability. For the restricted expansion the same conclusion follows by summing absolute values of both parts separately. For the first part bound by the second moment on those classes of $TF+kT^2F$, with $k=2.822$. For the second use conditional Jensen with the same nonnegative sum. The proof of (3) applies unchanged to this sum. There are no such classes for $Q_v$ eventually. For $Q=1$ keep all classes.

Each remaining class has probability bounded below for fixed $m$ and all sufficiently large $X$. In the uncentered product the terms with a zero or repeated shift are negligible by §2. For the product of conditional means, each nonzero shift costs at most $O_m((\log Y)^{O(1)})$ by (2), and zero costs $O(Y)$. Their exceptional contributions tend to zero as well. With distinct nonzero shifts the excluded assignments have probability $O_g(1/Y)$ by independent sampling of the finitely many exponents. Applying (2) and the conditional mean bounds proves (1).

Thus after expanding both variances in a comparison with $V_1(m)$, the remaining upper-bound question involves products of actual prime indicators at different locations and the products of their class means. The coefficient of the one-difference versus two-difference term has the opposite sign to the two square terms. Bounding all three separately by absolute values would discard this information.
