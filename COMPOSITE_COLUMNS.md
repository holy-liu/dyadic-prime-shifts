# A determinant on products with at least three prime factors

We give two changes to the [zero-translation test](ZERO_TRANSLATION.md).

* A new choice of the marking interval improves the one-sided lower bound from $0.2139$ to $0.228$. Consequently **$-0.051984$ suffices in place of $-0.04575321$** as the threshold for the strict lower bound on the same determinant. A correction for short factors relaxes the test further.
* Both coordinates of each row can be replaced, in the averaged determinant, by signed functions supported on integers with at least three prime factors. One function uses a marked divisor. The other uses an ordinary divisor. A class of pairs of triples then cancels exactly.

This is a working paper argument. The new threshold is a sufficient condition. We have no proof that the determinant exceeds it. The [finite identities](CompositeChecks.lean) and [integer bounds](check_composite.py) check parts of the argument. A separate [logarithmic variant](LOG_MARK.md) changes the semiprime weights and removes all triples from the second coordinate.

## 1. A larger obstruction under failure

Put $Y=\log X$, $L=\lfloor(\log_2 X)/2\rfloor$, $K=\lfloor L/2\rfloor$, and take the uniform measure on the displacements
$$
 \mathcal H=\{2^j-2^i:1\le i<K,\ K<j<L\}.
$$
Write $I_*=[X+2\sqrt X,2X-2\sqrt X)$ and
$$
 U_h=\frac{X}{Y^2}\,2\prod_{\ell>2}(1-(\ell-1)^{-2})
               \prod_{\ell>2,\ \ell\mid h}\frac{\ell-1}{\ell-2},
 \qquad
 T(f,g)=U_h^{-1}\sum_{n\in I_*} f(n-h)g(n+h)
$$
with products over primes. Use $P$ for the prime indicator, $S$ for products of two distinct primes with smaller factor at least $X^{1/8}$. Write
$$
 \begin{pmatrix} A&B\\D&F\end{pmatrix}
   =\begin{pmatrix}T(P,P)&T(P,S)\\T(S,P)&T(S,S)\end{pmatrix}.
$$
Let $S_s$ restrict $S$ to smaller factor below $X^{11/40}$. Put $s=T(P,S_s)$, $t=T(S_s,P)$. We claim uniformly for all large $X$
$$
            A+B\ge c+s/2,\qquad A+D\ge c+t/2,
                  \qquad c=0.228.                                     \tag{1}
$$

Use the [forward sieve and switching calculation](MARKED_SIEVE.md#2-forward-sieve) with $W=2$, shift $\pm2h$, $z=1/8$ and **$b=11/40$**. The left and right endpoints move by $O(\sqrt X)$, negligible even before sieving. The level parameter at the initial cut is $4+o(1)$ and at a marked prime of exponent $u$ it is $(1/2-u)/z+o(1)$, ranging from $1.8+o(1)$ to $3+o(1)$. The forward coefficient before the vanishing error is
$$
        f-g=4\log 3-2\log\frac{b(1/2-z)}{z(1/2-b)}.
$$
The weight is one minus half the number of distinct factors in $[X^z,X^b)$. On semiprimes this retains exactly $S-S_s/2$ up to squares. At most one such mark is possible for a semiprime. A positive weight elsewhere requires at most one marked factor. Since $z+4b>1$ there are at most four factors left, ignoring repeated factors at cost $o(U_h)$.

For three factors the switched cost is $4T_3+o(1)$ with
$$
 T_3=\frac12\int_z^b\frac{\log((1-u-b)/b)}{u(1-u)}\,du
       +\int_b^{1/3}\frac{\log((1-2u)/u)}{u(1-u)}\,du .
$$
For four factors $4b>1$ requires one mark, and $z+3b<1$ leaves a nonempty region. Its cost is $4T_4+o(1)$ where
$$
 T_4=\frac12\int_z^{7/40}\frac{du}{u}
             \int_b^{(1-u)/3}
              \frac{\log((1-u-2v)/v)}{v(1-u-v)}\,dv .
$$
Here $7/40=1-3b<b$. These use exactly the product boxes and linear upper sieve of [the switching step](MARKED_SIEVE.md#3-the-switched-terms). The exponents are bounded below by $z$.

The [outward calculation](check_composite.py) gives $4T_4<0.002179$ and $f-g-4T_3-4T_4\ge 0.228099$. For the inner integration the numerator decreases and $v(1-u-v)$ increases. For the outer integration the range shrinks, the logarithm decreases and $u(1-u-v)$ increases at fixed $v$. Thus both left sums give upper bounds. The computation uses 128 subdivisions in each variable and 32768 on each triple interval. This proves (1) with room for the vanishing errors.

Use the prime columns $e^{\sqrt Y}<q\le X^{1/4}$, $q\nmid h$. Give them probability proportional to $1/(q-2)$ for each $h$. Put $T_q(f,g)=(q-2)T(f,g)$ with the sum restricted to $q\mid n$, and add a subscript $q$ to entries formed this way. The original determinant is
$$
                 \mathcal D_X=\mathbb E_{h,q}(A_qF_q-B_qD_q).
$$
Multiplying (1) gives
$$
 AF-BD+0.114(s+t)+st/4\le A(A+B+D+F)-0.051984 .
$$
By [midpoint sampling](MIDPOINT_SAMPLING.md), all six entries can be replaced by their column versions in averages of products at cost $o(1)$. All unmarked entries are bounded. Failure of the [fixed split](ZERO_TRANSLATION.md#2-four-counts-at-zero-translation) along a subsequence means $\mathbb E_h A\to0$ there. Hence along that subsequence
$$
 \boxed{\displaystyle
 \limsup\left(\mathcal D_X+
        \mathbb E_{h,q}\big[0.114(s_q+t_q)+s_qt_q/4\big]\right)
       \le -0.051984 .}                                             \tag{2}
$$
The extra term is nonnegative. In particular a strict liminf above $-0.051984$ for $\mathcal D_X$ alone would suffice.

## 2. Two functions with the same composite support restriction

Fix $h$. Divide the column primes into dyadic bins $Q\le q<2Q$. Set
$$
        N=\frac{\sqrt X}{2QY^C},\qquad M=\exp(\sqrt Y)
$$
for a sufficiently large fixed $C$. All integer cutoffs are interpreted by the inequalities. In particular $N/M>X^{1/8}$ for large $X$. Allow a real weight $|a_p|\le1$ on the smaller prime in $S$, giving the function $S_a$. These weights can depend on $X,h$ and the bin, but are fixed across that bin. Define
$$
 H(x)=\sum_{d\mid x,\ d\le N}\mu(d),\qquad
 G_a(x)=\sum_{\substack{X^{1/8}\le p\le N/M\\p\mid x,\ p\ {\rm prime}}}
        a_p\sum_{\substack{m\mid x/p\\m\le N/p}}\mu(m).
$$
The inner sum permits $p\mid m$. With $\Omega$ counting prime factors with multiplicity, use
$$
     R(x)=-\mathbf1_{\Omega(x)\ge3}H(x),\qquad
     Z_a(x)=-\mathbf1_{\Omega(x)\ge3}G_a(x).
$$
A subscript $1$ denotes unit weights. For $x\in[X,2X)$ let $J$ indicate products of two primes, allowing equality, whose smaller factor exceeds $N$. Write $S_a^0$ for the part of $S_a$ with smaller factor at most $N/M$. Then **exactly**
$$
                R=P+J-H,\qquad Z_a=S_a^0-G_a.                      \tag{3}
$$
For a semiprime at most one prime divisor can be below or equal to $N$, since $N^2<X$. If present it cancels the term at one in $H$. This also explains the treatment of squares.

Both functions vanish if $x$ has a prime divisor $r$ with $x/r\le N$. Indeed $r>N$. For $\Omega(x)\ge3$ the sum in $H$ is over all divisors of $x/r>1$. For a marked $p$ the inner sum is over all divisors of $x/(rp)>1$. This proves the cancellation even for repeated small factors.

**Comparison.** Take the two coordinates on the left to be $P,S_a$, and on the right $P,S_b$ with independent weights (here $b$ labels weights). Replace them respectively by $R,Z_a$ and $R,Z_b$. For each of the four entries $E_q$ and the determinant, with a tilde denoting replacement, we have uniformly in $h$
$$
       \mathbb E_q|\widetilde E_q-E_q|^2\ll1/\log Y,\qquad
       \mathbb E_q|\widetilde{\det}_q-\det_q|\ll1/\log Y.             \tag{4}
$$
In fact the **first** absolute moment of each entry error also costs $O(1/\log Y)$. The proof below uses distribution through the square-root level with a logarithmic loss. It does not use the spectral estimates in other notes.

## 3. Correlations with at least one divisor sum

Write $V$ for either $H$ or $G_a$, and $V'$ for an independent choice on the other side. Let $U$ be any of $P,J,S_b^0$. We prove, for any fixed $A_0>0$ on choosing $C$ sufficiently large,
$$
 \sum_q\frac{|T_q(V,U)|+|T_q(U,V)|+|T_q(V,V')|}{q-2}
                              \ll_{A_0}Y^{-A_0}.                    \tag{5}
$$
The sum covers all the bins. In this section we can drop marks $p\mid 2h$ from $G_a$. Indeed the affected output must be divisible by such a $p\ge X^{1/8}$. There are $O(Y)$ candidate primes, each affects $O(X^{7/8})$ integers, each integer has $O(Y)$ column divisors, and all the pointwise weights are $X^{o(1)}$. The factor $q-2$ cancels in (5).

### A Möbius estimate

Uniformly for $1\le m_0\le X^4$ and $M^{1/2}\le Z\le X$, both sums
$$
 \sum_{\substack{m\le Z\\(m,m_0)=1}}\frac{\mu(m)}m,\qquad
 \sum_{\substack{m\le Z\\(m,m_0)=1}}\frac{\mu(m)}{\varphi(m)}
$$
are $O_B(Y^{-B})$ for each fixed $B$. To see this, divide the Euler factors of either sequence by those for $\mu(m)/m$, in the sense of Dirichlet convolution. At primes $\ell\mid m_0$ the resulting series is geometric with coefficients $\ell^{-j}$. At other primes the positive-degree coefficients vanish for the first sum and have absolute values $\ell^{-j}/(\ell-1)$ for $j\ge1$ for the second sum. Thus the quotient coefficients $c_d$ satisfy
$$
       \sum_d |c_d|d^{1/\log Y}\ll(\log Y)^{O(1)} .
$$
For the exceptional primes split at $Y^2$ and use Mertens below the split and $\omega(m_0)=O(Y)$ above it. The part $d>\sqrt Z$ is negligible by this estimate. On the rest use the classical prime number theorem with its zero-free-region error in the form $\sum_{m\le u}\mu(m)/m\ll_B(\log u)^{-B}$, taking $B$ as large as necessary. Here $\log u\ge\sqrt Y/4$.

### A prime or semiprime on the other side

View $V$ as a sum over divisors $d=pm\le N$ with coefficient $a_p\mu(m)$. For $H$ use the single dummy index $p=1$, $a_1=1$. For $G_a$ each $d$ has boundedly many marked prime divisors because $p\ge X^{1/8}$. Write the combined coefficients as $\lambda_d$.

Divisors sharing a factor with $q$ give no solutions. If $(d,2h)>1$, the output of type $U$ shares a prime with $2h$. Since every prime factor of that output is at least $X^{1/8}$, the same exceptional-prime estimate as above suffices. Otherwise the $U$ output belongs to a single reduced class modulo $qd$, given by its residues $\pm h$ modulo $q$ and $\pm 2h$ modulo $d$. The interval is $I_*\pm h$.

We use [Bombieri–Vinogradov for primes and convolutions, Theorems 16 and 17](https://terrytao.wordpress.com/2015/01/10/254a-notes-3-the-large-sieve-and-the-bombieri-vinogradov-theorem/). The sum of absolute discrepancies over these moduli, for the count of $U$ against its full mass divided by $\varphi(qd)$, is $\ll_B XY^{-B}$ with $C=C(B)$, for any fixed $B$. Here are the uniformity details.

* We have $qd\le\sqrt X/Y^C$. A modulus has at most $O(Y)$ choices for $q$ and there are $O(Y)$ bins. All coefficients on divisors are bounded. For primes, partial summation on intervals of scale $X$ removes the logarithmic weight, and the higher prime powers have negligible total discrepancy by direct counting with divisor multiplicities.
* For $J,S_b^0$ one may split both prime variables into intervals of ratio $1+Y^{-K_0}$, with extra endpoints at the specified cuts, for arbitrarily large fixed $K_0$. Both lengths measured by the upper endpoints are at least $X^{1/8}$, and their product is $O(X)$ on relevant boxes. The smaller variable can have arbitrary bounded coefficients. The larger is an unrestricted interval of primes, with the Siegel–Walfisz property by subtraction, as in [the product-box argument](MARKED_SIEVE.md#3-the-switched-terms). The box count is polynomial in $Y$. Take the discrepancy saving after fixing $K_0$, then choose $C$. The coprime mass can be replaced by the full mass since for each prime $\ell$ of an output the sum of $1/\varphi(r)$ over multiples $r\le\sqrt X$ of $\ell$ is $O(Y^2/\ell)$.
* The discarded product boundary strips and near ties contain $O(XY^{-K_0+2}+\sqrt X)$ outputs, by the same box count or by summing reciprocal pairs of nearby primes. This includes squares. To see why they remain negligible **after** summing the selected residue counts, for each output $x$ sum $1_{q\mid x\mp h}1_{d\mid x\mp 2h}$ over $q,d$. This costs at most $O(Y)\tau(x\mp2h)$. Use Cauchy–Schwarz and $\sum_{k\le 3X}\tau(k)^2\ll XY^3$. The main-term cost uses only a polynomial in $Y$ times the strip size. The same reasoning works for the prime powers above.

For fixed $q$ the resulting main term has the factor
$$
        \frac1{\varphi(q)}
        \sum_{\substack{d\le N\\(d,2hq)=1}}\frac{\lambda_d}{\varphi(d)} .
$$
For $H$ apply the Möbius estimate directly. For $G_a$, terms with $p\mid m$ cost $O(Y^{O(1)}/p^2)$ per mark in the inner sum, by summing $1/\varphi(p^2k)$. For the rest take out $1/\varphi(p)$ and apply the estimate with $m_0=2hqp$, $Z=N/p\ge M$. The marked reciprocal sum is bounded. Multiplying by the output mass at most $O(X)$, summing over $q$, and dividing by $U_h\gg X/Y^2$ proves the two mixed estimates in (5).

### Divisor sums on both sides

Write $e$ for the divisor on the other side. For each $q$ the complete-period count before normalization is
$$
 \frac{|I_*|}{q}
 \sum_{\substack{d,e\le N\\(de,q)=1\\(d,e)\mid 2h}}
          \lambda_d\lambda'_e\,\frac{(d,e)}{de}
             +O(N^2),
$$
where $|I_*|$ may denote interval length. This follows by the Chinese remainder theorem. The rounding error summed over the columns and divided by $U_h$ is $O(Y^{2-2C}\sum_Q Q^{-1})$.

Fix $e$, write $d=pm$ as before, and use the removal of marks dividing $2h$. We need $(p,e)=1$ since any common prime must divide $2h$. Put $g=(m,e)$ and $m=gk$. In the nonzero terms $g$ is squarefree and $(k,e)=1$, because $\mu(m)\ne0$ and $(m,e)=g$. Conversely these conditions with $g\mid(e,2h)$ suffice for the gcd and the Möbius factorization. With $q\nmid pe$ the inner contribution for each $g,p$ is
$$
      \frac{a_p\mu(g)}{pe}
           \sum_{\substack{k\le N/(pg)\\(k,eq)=1}}\frac{\mu(k)}k .
$$
For $g\le M^{1/2}$ the Möbius estimate applies. Summing $1/e$ over multiples of $g$ costs $O(Y/g)$. For larger $g$ bound the inner sum by $O(Y)$ and use
$$
     \sum_{\substack{g\mid 2h\\g>M^{1/2}}}\frac1g
       \le M^{-1/(2\log Y)}
             \prod_{\ell\mid 2h}(1-\ell^{-1+1/\log Y})^{-1}
       \ll_B Y^{-B}.
$$
This is the same exceptional-prime product as before. The small $g$ reciprocal sum is at most $O(Y)$. These estimates give (5).

### Error products

Individually $|T_q(V,U)|,|T_q(U,V)|\ll Y^3$ by summing $O(X/(qd)+1)$ over $d\le N$. For two divisor sums the complete-period formula gives $O(Y^5)$ using $\sum_{d,e\le N}(d,e)/(de)\ll Y^3$, by summing over common divisors. Thus (5), say with $A_0=20$, also gives negligible weighted second moments. This step allows us to multiply the approximations without presuming that the signed entries are uniformly bounded.

## 4. Removing the semiprime strips

By (3) and (5), the signed table first approximates the table with coordinates $(P+J,S_a^0)$ and $(P+J,S_b^0)$. All entries of the latter and the original table are $O(1)$ uniformly. Indeed the two-position upper sieve on $n=qd$ has variable length $\asymp X/q$, two roots at primes away from $2hq$, one at primes dividing $2h$, and none at $q$. Both outputs have no prime factor below $X^{1/8}$. One can use the [short Selberg square](MIDPOINT_SAMPLING.md#2-a-short-nonnegative-upper-weight) with a smaller fixed exponent. The omitted factor at $q$ is bounded.

Every strip error is dominated by counting a semiprime $pr$ in one position with
$$
                N/M<p\le r,\quad p,r\ \text{prime},
$$
and an $X^{1/8}$-rough integer in the other. The normalized column cost is
$$
                  \ll \delta_q=\frac{\log q+\sqrt Y}{Y}.           \tag{6}
$$
To check this, $p=q$ is impossible. For $p\mid 2h$ bound by $O(X/(pq)+1)$ integers per $p$, negligible after normalization since $p>X^{1/8}$. Otherwise $r$ lies in one nonzero class modulo $q$. Write $r=r_0+qk$. The interval for $k$ has length $\asymp X/(pq)\gg X^{1/4}$, using $p\le\sqrt{2X}$ and dropping the ordering restriction once $p$ is fixed. Sieve the two forms $r$ and $pr\pm 2h$ up to $X^{1/100}$. At small primes away from $2h$ there are two distinct roots and at primes dividing $2h$ there is one. Neither $p$ nor $q$ causes an increase in the upper bound. More precisely $p>X^{1/8}$ and at $q$ both forms are units by the midpoint condition. The Selberg square with divisor cutoff $X^{1/100}$ gives
$$
                \ll U_h/(pq)
$$
per prime $p$, since the rounding cost $X^{2/100+o(1)}$ is negligible. By the prime number upper bound and partial summation the reciprocal sum on $(N/M,\sqrt{2X}]$ is $O((\log Q+\log M+C\log Y)/Y)$. This proves (6).

Mertens gives $\sum_q 1/(q-2)\sim\frac12\log Y$ uniformly, and $\sum_q (\log q)/q\ll Y$. Hence $\mathbb E_q\delta_q\ll1/\log Y$. As $\delta_q\ll1$ the same bound holds for the second moment. Combined with (5) and the pointwise estimates following it, this gives the entry estimates in (4). To obtain the determinant estimate, expand about the bounded original entries and use Cauchy–Schwarz only on the products of two errors. This proves (4).

## 5. What cancels and what remains

Take $a_p=b_p=1$. For $d$ with $qd\in I_*$ put
$$
   v_\pm(d)=(R(qd\pm h),Z_1(qd\pm h)),\qquad
   [v,w]=v_1w_2-v_2w_1.
$$
By the [row identity](MidpointChecks.lean) and (4),
$$
 \mathcal D_X=
 \mathbb E_{h,q}\frac{(q-2)^2}{2U_h^2}
 \sum_{\substack{qd,qe\in I_*\\d\ne e}}
           [v_-(d),v_-(e)]\, [v_+(d),v_+(e)]
             +O(1/\log Y).                                         \tag{7}
$$
Every contributing row pair has **four outputs with at least three prime factors each**, and no output $x$ has a prime divisor $r$ with $x/r\le N$. No primality test on a whole output occurs in the displayed sum. The extra correction in (2) can likewise be computed to $o(1)$ by using $Z_a$ with $a_p=\mathbf1_{p<X^{11/40}}$ in the two mixed entries, by (4).

For a product of three distinct primes all at most $N$, every product of two is greater than $N$ since $N^2<X$. Its vector is therefore
$$
              (2,-k),\qquad k=\#\{p\mid x:X^{1/8}\le p\le N/M\}.
$$
Two such triples with mark counts $k,l$ give exactly $2(k-l)$ at that end. In particular if both triples have all three factors in the marked interval, that whole term in (7) vanishes, whatever happens at the other end. Equivalently apply $(R,Z_1)\mapsto (R,2Z_1+3R)$ and divide the product of the two determinants by four. The new second coordinate vanishes on all these fully marked triples.

This cancellation leaves triples with unequal mark counts, triples crossing the cutoff, repeated factors and higher products. Their signs matter. For example vectors $(2,-3)$ and $(2,-2)$ in opposite orders at the two ends give a negative product. This algebraic observation gives no frequency estimate for actual rows. To use (2) it remains to bound the average of the surviving signed terms from below, with or without the short-factor correction. Neither the deletion of the prime and semiprime supports nor the cancellation among triples supplies that bound.
