# The top of the binary spectrum for the primes

Use $I,X,Y,L,A,B$ as in [the question](README.md#the-question). Fix a positive integer $b$. Put
$$
 R=2(2^b-1),\qquad M=\operatorname{rad}(R),\qquad
 F_*(n)=\tfrac12\mathbf1_{I\cap\mathbb P}(n)\log n,\qquad
 H_b(n)=\frac M{2\varphi(M)}\mathbf1_I(n)\mathbf1_{(n,M)=1}.
$$
Set $F_*(n)=0$ off the indicated primes. For a finitely supported function $G$ write $\widehat G(\xi)=\sum_n G(n)e(n\xi)$ with $e(x)=\exp(2\pi i x)$ and $d\mu_G=(2/X)|\widehat G|^2d\xi$ on $\mathbb R/\mathbb Z$. Use the mean squared norm of a vector indexed by residues modulo $b$. Write
$$
 d_s=\mathbb E_{i\in A,\ i\equiv s\bmod b}e(2^i\xi),\qquad
 a_s=\mathbb E_{j\in B,\ j\equiv s\bmod b}e(2^j\xi),\qquad
 m=\tfrac12(\|d\|^2+\|a\|^2).
$$

**Theorem.** There is $c_b>0$ such that, uniformly for integers $k\ge1$ and for each fixed $C>0$,
$$
 \boxed{\displaystyle\int m^{2k}\,d\mu_{F_*-H_b}
            \ll_{b,C} \exp(-c_b\sqrt k)+Y^{-C}.}                    \tag{1}
$$
The constants can be ineffective. The use of $\log n$ allows an arbitrarily large logarithmic saving. A uniform relative error $O(1/Y)$ suffices when we count [walks with prime endpoints](LONG_WALKS.md).

The proof controls the whole set $m\ge0.638$, including the region where the two vectors agree. We give details for the additional contribution to [the estimate using a second test](PERIODIC_SPECTRUM.md).

## 1. Large values away from small denominators

First $\int m\,d\mu_{F_*}\ll_b1$. Expanding one squared mean gives prime pairs in one band. The diagonal contributes $O_b(Y/Y)$. Distinct indices cost a bounded mean by the upper sieve and the order argument in [Four Origins, §2](FOUR_ORIGINS.md#2-counting-first). Restricting the indices to a prescribed class increases the upper bound by at most a constant depending on $b$. Also $\int d\mu_{H_b}\ll_b1$. Hence the contribution below $0.638$ is $O_b(0.638^{2k-1})$.

Let $\mathcal A$ be the union of the arcs
$$
       \xi=h/q+t/X,\qquad (h,q)=1,\quad
       q\le X^{0.1332},\quad |t|\le 5X^{0.7}/q .
$$
They are disjoint for all sufficiently large $X$, by spacing. On $\{m\ge0.638\}\setminus\mathcal A$, the mass of $\mu_{F_*}$ is $O_b(X^{-\delta})$ for some $\delta>0$. Indeed [Periodic Spectrum, §§1, 2, 4](PERIODIC_SPECTRUM.md#1-one-run-of-bits) use only the condition on $m$ in their word count, two records and summation outside these arcs. The [local bound](SHORT_SPECTRUM.md) applies to the prime log weight by the same proof, or partial summation. The mass of $\mu_{H_b}$ outside $\mathcal A$ has a power saving by geometric summation at the fixed fractions of denominator dividing $M$.

## 2. A uniform bound for the nonprincipal terms

Choose $B_0>10(C+10)$ and $B_2>10(B_0+C+10)$. Smooth $\mathbf1_{[1,2)}$ by convolution at width $Y^{-B_2}$ to get $v$. Use $v(n/X)\Lambda(n)/2$ in place of $F_*$ and the same $v$ in the definition of $H_b$. The two squared errors in the normalization of (1) are $O(Y^{2-B_2}+X^{-1/2}Y^{O(1)})$ by counting endpoints and prime powers. We can work throughout with squared norms, losing fixed factors by the triangle inequality.

Use [Rational Tail, §§1–2](RATIONAL_TAIL.md#1-passing-to-characters) on $\mathcal A$. The estimates there apply to this $v$ since its variation is bounded and its fixed derivatives cost only fixed powers of $Y$. With $B_\rho(t)=\int_0^\infty v(y)y^{\rho-1}e(ty)\,dy$, the pole at $h/q$ is
$$
                 \frac X2\frac{\mu(q)}{\varphi(q)}B_1(t),           \tag{2}
$$
where $\mu(q)$ is the Möbius function. The other terms from the explicit formula consist of contributions of zeros, including those of zeta, plus errors of total squared norm $O(X^{-\delta'})$ for some $\delta'>0$. As there, the zeros with $\beta=\Re\rho\le1-\eta$ also have a power saving in squared norm for a sufficiently small fixed $\eta>0$. Each remaining zero of a primitive character of conductor $D$ contributes
$$
                -\tfrac12 C_{q,h,\chi} X^\rho B_\rho(t),
 \qquad |C_{q,h,\chi}|=\frac{\sqrt D}{\varphi(q)}
$$
when $D\mid q$ and $q/D$ is squarefree and coprime to $D$, and zero otherwise. We keep the height cutoffs of that proof. The sum of $X^{\beta-1}$ over these near zeros in each denominator range there is $O(1)$. In fact the sum restricted to $(1-\beta)Y\ge Z$ is $O(e^{-cZ})$ for $Z\ge1$ by the same summation of the log-free estimate of [Pintz, Corollary 2](https://arxiv.org/pdf/1804.05552#page=4).

Write $q=2^v l$ with $l$ odd, using $v$ in this expression only for the valuation. For $l>Y^{B_0}$ the fraction of numerators among all residues having $m\ge0.638$ is $O_b(l^{-0.29})$, uniformly in the displacement $t/X$. This is the block count of [Periodic Spectrum, §3](PERIODIC_SPECTRUM.md#3-the-contribution-of-small-denominators), which again uses only $m$. For each dyadic interval $S\le l<2S$ the sum over allowed $q$ of $qD/\varphi(q)^2$ is $O((1+\log S)^2)$. Using $\int|B_\rho|^2\ll1$, the squared norm after removing $X^{\beta-1}$ costs
$$
                 \ll_b \sum_{S\ \mathrm{dyadic},\ S>Y^{B_0}/2}
                        S^{-0.29}(1+\log S)^2\ll_{b,C}Y^{-C}.
$$
This works also for the pole. For the zeros apply the triangle inequality with the summable weights $X^{\beta-1}$.

For $l\le Y^{B_0}$ the conductor has $\operatorname{rad}(D)\le 2Y^{B_0}$, even if its power of two is very large. In the height range used here every nontrivial zero satisfies
$$
                         (1-\beta)Y\gg_{B_0}Y^{1/5}.                 \tag{3}
$$
Indeed [Iwaniec, On Zeros of Dirichlet's L Series, Theorem 2](https://gdz.sub.uni-goettingen.de/download/pdf/PPN356556735_0023/PPN356556735_0023.pdf#page=104) gives inverse width
$4\cdot10^4(\log\operatorname{rad}(D)+(\ell\log(2\ell))^{3/4})$
with $\ell=\log(D(3+|\Im\rho|))\ll Y$ for $D\ge3$, apart from a possible real zero of a real character. A real primitive character here has $D\le8Y^{B_0}$ by the classification of quadratic conductors. Apply [Siegel's theorem, Theorem 6.7 in these notes](https://people.math.harvard.edu/~landesman/assets/analytic-number-theory-notes.pdf#page=37) with exponent $1/(2B_0+2)$. For zeta use [Mossinghoff, Trudgian and Yang](https://arxiv.org/abs/2212.06867) and the absence of zeros on the line of real part one at bounded height. This proves (3). The exponential tail just proved absorbs the sum of the squared coefficients over these $l$, which costs $O((1+\log Y)^3)$ per zero. Thus (2) is the only contribution still to estimate.

## 3. The remaining poles

A nonzero pole with $l\le Y^{B_0}$ has $q\le2Y^{B_0}$. Restrict to $|t|\le Y^{B_2}$. The omitted part has squared norm $O_{B_0}(Y^{-B_2}(1+\log Y)^3)$ by $B_1(t)\ll (1+|t|)^{-1}$, where the subscript on $B_1(t)$ denotes the pole. The smoothed $H_b$ is the sum of the same terms (2) centered at the fractions with $q\mid M$, up to negligible tails. To see this, expand its periodic factor by Ramanujan sums and use Poisson summation. The coefficient of each reduced $h/q$ for $q\mid M$ is $\mu(q)/(2\varphi(q))$. Other translates of the smooth transform at distance bounded away from zero have arbitrary power decay by integration by parts. Outside the retained arcs at these fixed fractions the same integral tail bound applies. This cancels exactly the required main terms.

On the remaining arcs, $q$ is squarefree and $l\nmid 2^b-1$. For a class of size $N_s$ in either band, write $z_i=e(2^i\xi)$, with mean $z$. Then
$$
             \sum_{i,\ i+b\ \mathrm{in\ the\ class}}|z_{i+b}-z_i|^2
                         \le4N_s(1-|z|^2).                          \tag{4}
$$
This follows by subtracting $z$ at both ends of each edge. At $\xi=h/q$ the difference phase $2^i(2^b-1)h/q$ for $i\ge1$ has odd denominator greater than one dividing $l$. In any $\lceil\log_2 l\rceil+1$ consecutive positions one of these phases has distance at least $1/4$ from the integers, by doubling from distance at least $1/l$. There are $\gg Y/\log(2l)$ disjoint such blocks in either band after removing its last $b$ entries. The displacement $|t|/X$ changes these phases by $o_b(1)$ since $2^L\le\sqrt X$. Summing (4) gives
$$
                           m\le1-c_b/\log(2l).
$$
For every sufficiently large $l$ the numerator fraction with $m\ge0.638$ is $O_b(l^{-0.29})$ also here. To spell out the uniformity, split either band into blocks of length $\lfloor\log_2 l\rfloor$, discarding the last incomplete block of length $O_{B_0}(\log Y)$. If the band has squared norm at least $0.638$, a fixed proportion of full blocks have squared norm at least $0.6378$, once $l$ and then $X$ are sufficiently large. The class size error is $O_b(1/\log l)$ in the vector average. At each block start the numerator grid has at least $l$ points, so the word count $2^{0.3999\lfloor\log_2 l\rfloor}$ in [Periodic Spectrum, §1](PERIODIC_SPECTRUM.md#1-one-run-of-bits) suffices. Increase the implicit constant for bounded $l$.

By (2) the remaining integral is bounded up to constants by
$$
           \sum_{l\ge3}\frac{(1+\log l)^2}{l^{1.29}}\,
                           \exp(-c_b k/\log(2l))
                    \ll_b \exp(-c'_b\sqrt k).
$$
Split at $\log(2l)=\sqrt k$. This proves (1). The subtraction of $H_b$ involves only fixed rational frequencies and does not impose a conjecture on prime pairs.
