# Nonzero shifts of the two divisor sums

We prove the off-diagonal assertions of [Window](WINDOW.md), using the notation of that note. Write $0<|h|\le H$, with $H=X^{0.51}$ in the central profile and $H=X$ in the full profile. All estimates hold on any interval $J$ with $J,J+h\subset I$. We want $O_A(XY^{-A})$ for every fixed $A$ for the sum of $a(n)b(n+h)$ over $n\in J$ when at least one entry is $M_0$ or $T$ and the other is $M_0$, $T$ or $f$.

## 1. Period means

Use the formulas for $M_0,T$ on the integers before restricting to $I$. Both are sums $\sum_q b(q)c_q(n)$ with squarefree denominators

$$
 Q_1<q\le X^{0.536},\qquad |b(q)|\ll Y^{O(1)}/\varphi(q).
$$

For $T$, expand $A_P(n)=\sum_{a\mid n}\alpha_a$ for a fixed cell list. The coefficients vanish unless $a$ is squarefree and $a\le X^{r_P}$. They have size at most $Y$. Using $\mathbf1_{a\mid n}=a^{-1}\sum_{q\mid a}c_q(n)$ gives a coefficient $O(Y^2/q)$ at denominator $q$. Every prime in $P$ exceeds $X^\tau$, so multiplication by $B_P$ changes this denominator to $Pq$. Its large prime factors recover $P$ uniquely. Also $s_P>1/2-\tau$. This proves both bounds.

For two divisor sums the complete period mean is $\sum_q b_1(q)b_2(q)c_q(h)$. For the divisor sum shifted by $h$ from a prime, the mean over unit classes is $\sum_q b(q)\mu(q)c_q(h)/\varphi(q)$. Both are $O_A(Y^{-A})$ since

$$
 \sum_{q>Q_1}\frac{\mu(q)^2|c_q(h)|}{\varphi(q)^2}
 \le Q_1^{-1/4}\prod_p
 \left(1+\frac{p^{1/4}|c_p(h)|}{(p-1)^2}\right)
 \ll\exp(-\sqrt Y/4+O(Y^{1/4})).
$$

For $p\nmid h$ the product converges absolutely. For $p\mid h$ use $\sum_{p\mid h}p^{-3/4}=O(Y^{1/4})$ by the number of distinct factors.

In the expansion in $\mathbf1_{d\mid n}$, the coefficient at any given $d$ is $Y^{O(1)}$. For $M_0$ this follows as in [Window, §3](WINDOW.md#3-orthogonality-at-zero). For $T$, fix the cells and the subset used in expanding $B_P$. An omitted cell contributes $\sum_p1/(p-1)=O(1)$ over that cell. A selected prime contributes $-p/(p-1)$. The selected primes and the factor $a$ from $A_P$ are recoverable from $d$ because the cells are disjoint and lie above $\tau$. There are only a fixed number of lists and subsets.

Consequently both weights are $X^{o(1)}$ pointwise in intervals with $n\asymp X$. Also their means in any fixed residue class vanish over complete periods as soon as $Q_1$ exceeds the fixed modulus. Indeed each reduced frequency has larger denominator than the modulus. Rounding the divisor sums on any subinterval costs $O_W(X^{0.536}Y^{O(1)})$. Partial summation against $e(vn/X)$ for bounded $v$ gives the fixed-arc assertion of [Window, §1](WINDOW.md#1-result).

## 2. A prime at one end

For $M_0$ the [maximal Bombieri–Vinogradov estimate, Theorem B](https://arxiv.org/pdf/1803.01689#page=3) gives the result as in [the comparison at one half](RESIDUAL.md#2-half-of-the-gaussian-law), here over all moduli. A nonunit residue contains no primes of $I$ at the moduli used. For $T$ we use [Lichtman, Proposition 5.2](https://arxiv.org/pdf/2309.08522#page=20) with the factorization below. We spell out the change from his proof of Theorem 1.7. We only need the factorizations entering his equation (5.20).

Take $x=X$ in the estimate for the interval $[x,2x]$. The residue is $-h$. Set $\eta=7/32$, and use $\alpha=0.51$ or $1.01$ respectively, so $|h|\le x^\alpha$. The four numerical constraints of Proposition 5.2 on dyadic lengths $Q_i$ at a Type II length $D$ are

$$
 \begin{aligned}
 Q_1'&<D x^{-\epsilon}, &
 D^2 Q_2'(Q_3')^2&<x^{1-8\epsilon},\\
 |h|^\eta D Q_1'(Q_2')^5(Q_3')^2&<x^{2-15\epsilon}, &
 (D Q_3'/Q_2')^{2\eta}D Q_1'(Q_2')^5(Q_3')^2&<x^{2-15\epsilon}.
 \end{aligned}\tag{1}
$$

Primes on $Q_i'$ distinguish these three lengths from the cutoffs used for $M_0$. All exponents of the $Q_i'$ in the four expressions to be bounded are positive when present. Thus decreasing their lengths preserves the bounds.

**The fixed group.** Reserve a prefix of sum $b$ for group 2. If $x_1>0.120$, take $b=x_1$. Otherwise take the shortest prefix reaching $0.109$. This exists since $S/N>1/2-\tau$. Either it uses just one cell or the final summand is below $0.109$, hence $0.109\le b\le0.218$ in this first row. The [table in Window](WINDOW.md#2-the-two-sums) gives throughout

$$
 K-b\ge0.336,\quad 2K-b\le0.999,\quad
 \alpha\eta+2K+3b\le1.999,\quad
 (2+2\eta)K+(3-4\eta)b\le1.999. \tag{2}
$$

These are affine endpoint checks. The selected subset of the prefix goes into group 2 even if it is empty. Continue to charge the entire $b$ against capacity.

For $x^\delta\le D\le x^{1/3+\delta}$ take $\delta=10^{-6}$ and $\epsilon=\delta/4$. The three capacities on a logarithmic scale are

$$
 d-\delta,\qquad b,\qquad K-b-d+\delta,\qquad d=\log_x D.
$$

Both outside capacities are nonnegative by (2). Process the remaining cells in decreasing order. Each selected cell of width exponent $x_i$ fits completely in group 1 or 3, since together these two groups have at least $2x_i$ capacity left by the prefix test. The final divisor $a\le X^{r_P}$ also fits by the definition of $r_P$. This allocation depends only on the list, the selected subset and $D$. Within each group the product has a unique decomposition. After dividing by a common $O(Y)$ factor the three coefficient sequences are 1-bounded. Restrict each to arguments coprime to $h$, as required for the residue. Their convolution is exactly the intended modulus coefficient up to the common normalization.

Substitution into (1) bounds the last three logarithmic exponents by

$$
 2K-b+2\delta,\qquad
 \alpha\eta+2K+3b+\delta,\qquad
 (2+2\eta)K+(3-4\eta)b+(1+2\eta)\delta.
$$

This leaves fixed slack even after dyadic partition. Group weights concentrated at 1 cause no problem, using the dyadic block containing 1. In particular the proof does not require that the prefix survive expansion of $B_P$ intact.

**The reduction to (1).** Use [Lichtman, §§3 and 5](https://arxiv.org/pdf/2309.08522#page=10) as follows. For the Type II estimate, the reduction to his (5.19) by truncating divisor-bounded coefficients and separating the interval does not use the factorization. Factor at (5.20) by the three groups above for the given $D$. Substitute the dyadic pieces, use (1) in Proposition 5.2 and sum with extra powers of $\log x$ reserved. This proves the version of his Proposition 3.1 needed for these coefficients in the indicated $D$ range, with the same Siegel–Walfisz and rough-support hypotheses on the short variable. The distinct smaller $\epsilon$ in (1) only loosens its size constraints.

For clarity, the reduction from primes is the one on page 10 of that paper. Retain the rough restriction with $z_0=x^{1/(\log\log x)^3}$ and expand by the order-three Heath-Brown identity used there. If any of the six variables has dyadic length between $x^\delta$ and $x^{1/3+\delta}$, it serves as the short variable just discussed, with the other five grouped together. Its coefficients are exactly the rough factors in that reduction, with the same Siegel–Walfisz property. Otherwise the three Möbius variables are short and at most two unrestricted variables are large. A single long one is treated by Lemma 3.4 of the paper. For two long ones use Proposition 3.2 there with the other four of product $O(x^{4\delta})$. Both reductions use only the support bound $q\le x^{0.536}$ and bounded coefficients, and are uniform in the residue. The restriction to primes by partial summation is valid for all subintervals. Higher prime powers cost $X^{1/2+o(1)}$ by the divisor bound on the shifted weight (the shifted integers are in $I$) and the corresponding trivial bound for the unit-class mean. We thus get the unit-class main term from §1 with error $O_A(XY^{-A})$, also after multiplying by $Y$.

## 3. Two divisor sums

Two copies of $M_0$ cost $O(Q_2^2Y^{O(1)})$ by rounding, so suppose one weight is $T$. Fix the lists and selections. Write $d\mid n$, $e\mid n+h$ for the two divisors. Assume the first weight is $T$ and has the larger of the two permitted exponents $\gamma$, taking the exponent for $M_0$ to be $1/2$. Thus $d,e\le X^\gamma$. Congruences with $g=(d,e)\nmid h$ give zero both in the actual sum and in the period mean. For fixed $g\mid h$ with $g\ge X^{0.037}$ there are at most $X^{2\gamma}/g^2\le X^{0.998}$ pairs, so rounding suffices. There are $X^{o(1)}$ choices of $g$.

For smaller $g$ we will split

$$
 d=guf,\qquad e=gc,\qquad (uf,c)=1.
$$

Here $f$ is a divisor variable local to §§3–4. The marked factor $u$ will be a product of entire selected cells disjoint from $g$. The coefficients of the first sum then split into a factor in $u$ and one in $f$ for fixed $g$. Indeed primes of $g$ above $X^\tau$ prescribe the cells they occupy, and the rest of $g$ belongs to $a$. Discard incompatible $g$. For each remaining cell the chosen prime is distinct from every prime of $g$ by the cell boundaries. The condition that the residual part of $a$ be squarefree and coprime to $g$ is imposed on $f$. The second weight can have arbitrary divisor coefficients bounded by $X^{o(1)}$.

* If $\gamma=0.536$, mark one cell with $0.073<x_i\le0.123$. If it is absent from the selection then $d\le X^{\gamma-0.073}$, so there are at most $X^{0.999}$ divisor pairs. Otherwise $g$ cannot contain its prime, and $X^{0.073}<u\le X^{0.123}$ because $N$ is a multiple of 1000.
* If $\gamma=0.528$, consider just the selected cells outside $g$. At most two have $x_i>0.151$, since a third would violate the prefix test with $K\le0.604$. Their sum is at most $(0.604+0.243)/2=0.4235$ by applying the test at the second one. Among the rest take a single cell if its $x_i\ge0.061$. Otherwise take successive cells until their sum reaches $0.061$. The resulting sum is at most $0.151$ and the loss from using the lower edges is less than $0.001$ since $k\le17$. Thus $X^{0.060}<u\le X^{0.151}$. If the sum never reaches $0.061$, take **all** these remaining small cells. In this last case $u\le X^{0.061}$ and $f\le X^{0.4235+\tau}=X^{0.4575}$. This includes the empty product.

The selection rule is fixed before the primes in the unassigned cells are summed. In particular it imposes no cut coupling $u$ to $f$.

## 4. Completion with a product as marker

Smooth the interval in $n/X$ by convolving with a smooth probability kernel of width $X^{-0.00003}$ and compact support at that scale. Extend the divisor formulas through this small boundary. The actual error is $O(X^{1-0.00003+o(1)})$ by the pointwise estimates. For the main term use $\sum_{d,e\le X}(d,e)/(de)\ll Y^3$. The smoothed function $w$ has bounded variation and derivative of order $j$ bounded by $O_j(X^{0.00003j})$. Rounding per divisor pair still costs $O(1)$.

Use dyadic blocks $u\asymp U$, $f\asymp D$, $c\asymp C$. If $gUDC\le X^{0.9998}$, count the $O(UDC)$ tuples directly. On every other block set

$$
 H_0=X^{0.0003}gUDC/X.
$$

For $n=gufm$ the congruence is $m\equiv-(h/g)\overline{uf}\pmod c$. Poisson summation contributes the correct zero mode $X\widehat w(0)/(gufc)$ and the other terms

$$
 \frac X{gufc}\sum_{0<|j|\le H_0}
  e_c(-(h/g)j\overline{uf})\widehat w(jX/(gufc)),
 \qquad e_c(t)=e(t/c),
$$

up to a tail smaller than any prescribed power of $X^{-1}$ by repeated integration by parts. After removing $X/(gUDC)$ the amplitude as a function of $f$ is bounded with uniformly bounded total variation. This follows from $|\widehat w(v)|+|v\widehat w'(v)|\ll1$ by the variation bounds for $w$ and $xw(x)$.

Apply Cauchy–Schwarz over $f,c$. One factor is $\ll (DC)^{1/2}X^{o(1)}$. In the other factor extend $f$ to the full block keeping $(f,c)=1$. Expand the square of the sum over $u,j$ with $(u,c)=1$. The combined phase has numerator, up to sign and multiplication by the inverse of $u_1u_2$,

$$
 B=(h/g)(j_1u_2-j_2u_1).
$$

When $B=0$ there are $O(UH_0 X^{o(1)})$ quadruples. Fix $j_1,u_2$ and factor their nonzero product in all possible ways as $j_2u_1$. This step works with composite markers.

For $B\ne0$ the incomplete inverse sum over $f$ is

$$
 \ll X^{o(1)}(1+D/C)\sqrt C\,(B,c)^{1/2}.
$$

Split into periods of length $c$ and a final interval. Complete the interval by finite Fourier expansion, whose normalized coefficients have absolute sum $O(\log(2c))$, then use [the classical Weil bound, equation (1.2)](https://arxiv.org/pdf/2208.01295#page=1) and partial summation. As $0<|B|\le X^{O(1)}$,

$$
 \sum_{c\asymp C}(B,c)^{1/2}\ll C\sum_{d\mid B}d^{-1/2}\le CX^{o(1)}.
$$

The squared second factor is at most $X^{o(1)}(UH_0DC+U^2H_0^2 C^{3/2}(1+D/C))$. On restoring the common scale we have the block error

$$
 \ll \frac{X^{1+o(1)}}g
 \left(\frac{H_0}{U}+\frac{H_0^2\sqrt C}{D}+
                         \frac{H_0^2}{\sqrt C}\right)^{1/2}.
$$

Here $gUD,gC\ll X^\gamma$. The following checks give fixed power savings.

1. $H_0\ll X^{2\gamma-1+0.0003}$. The first term saves at least $X^{0.0007}$ in the two cases with a lower bound on $U$. In the remaining case use $H_0/U=X^{-1+0.0003}D(gC)\ll X^{-0.0142}$.
2. The middle term equals $X^{-2+0.0006}(gUD)(gC)^{5/2}U/g^{3/2}$. For the two profiles of the marker, $3.5(0.536)+0.123=3.5(0.528)+0.151=1.999$. Thus this term is $O(X^{-0.0004})$.
3. We have $C\gg X^{0.9998-\gamma}$ by the test on $gUDC$, so $H_0^2/\sqrt C\ll X^{-0.08}$.

Summing over blocks and $g\mid h$ preserves a fixed power saving. Together with §1 this finishes the shifted estimates. The argument uses $h\ne0$ both in bounding the number of possible $g$ and in counting equal phases.
