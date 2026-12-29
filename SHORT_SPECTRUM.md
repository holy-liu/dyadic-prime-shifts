# Short intervals in the prime spectrum

Write $H=T=\sqrt X$ and $D(\alpha)=\min_{q\ge1}\{q+H\|q\alpha\|\}$. We prove the local bound used in [the far phase estimate](FAR_PHASE.md). The intermediate result for a bilinear sum is uniform in both coefficient sequences.

## 1. Bilinear reduction

Let $MN\asymp X$, $M=X^{\lambda+o(1)}$, $1/5\le\lambda\le7/20$ and

$$
 G(\xi)=\sum_{m\asymp M,\,n\asymp N} A_m B_n e(mn\xi),
 \qquad |A_m|,|B_n|\le X^{o(1)}.
$$

Then for fixed $C>0$, uniformly in $\alpha$,

$$
 \frac1X\int_{\|\xi-\alpha\|\le C/H}|G(\xi)|^2d\xi
  \le X^{o(1)}\left(X^{-1/5}+\frac1{D(\alpha)}\right). \tag{1}
$$

We may also restrict $mn$ to an interval. For $mn<Z$ compare the integer $n$ with $\lceil Z/m\rceil$ on a cyclic group larger than twice the full range. Expand the indicator of negative differences by Fourier inversion. Each summand separates the variables, and the normalized coefficients have absolute sum $O(\log X)$ by a geometric series. Apply the triangle inequality in the integral norm.

Let $\phi$ on $[-C,C]$ have $L^2$ norm one. Choose smooth $w$ of compact support inside $(0,\infty)$, equal to 1 throughout the possible range of $mn/X$. Put

$$
 f(y)=\sqrt T\,w(y)\int\phi(x)e(Txy)\,dx .
$$

Then $\|f^{(j)}\|_2\ll_j T^j$ by Plancherel. By duality the left side of (1) equals the supremum over $\phi$ of

$$
 X^{-2}\left|\sum_{m,n} A_m B_n e(\alpha mn) f(mn/X)\right|^2 .
$$

By Cauchy–Schwarz in $n$ this is bounded, before taking the supremum, by

$$
 X^{o(1)}\frac{N}{X^2}\sum_{n\in\mathbb Z}
     \left|\sum_m A_m e(\alpha mn)f(mn/X)\right|^2 .
$$

Expand. For the two terms $m+r,m$ Poisson summation in $n$ gives the kernel

$$
 \frac X m\sum_{k\in\mathbb Z}\int f((1+r/m)y)\overline{f(y)}
               e((\alpha r-k)Xy/m)\,dy .
$$

Each integral is $O_j((1+|\alpha r-k|H/M)^{-j})$ by differentiating the product and using Cauchy–Schwarz. Fix sufficiently small $\epsilon>0$. We may discard $|\alpha r-k|>K_0=X^\epsilon M/H$ with any prescribed power saving by taking $j$ large. There is at most one remaining $k$ per $r$. The diagonal $r=0$ costs $X^{o(1)}/M$. Use conjugation for negative differences and group the positive $r$ into dyadic blocks $r\asymp V$.

For $a>0$, $b\in\mathbb R$ let $U_{a,b}f(y)=a^{1/2}e(by)f(ay)$ and $C_f(a,b)=\langle U_{a,b} f,f\rangle_{L^2}$. Up to $X^{o(1)}$, we need to bound

$$
 S=M^{-2}\sum_{r,m}|C_f(a,b)|,\qquad
 a=1+r/m,\quad b=(\alpha r-k)X/m .
$$

Here $a$ stays in a fixed compact subinterval of $(0,\infty)$.

## 2. Equal slopes

Group the $r$ by the reduced fraction $k/r$. Let $l_i$ be the multiplicity of one fraction, $J=\sum l_i$, $L_0=\max l_i$, omitting empty blocks. If $k/r=p/q$ is reduced then $r=hq\ll M$ and $h\|q\alpha\|\le K_0$. Hence $L_0\ll X^\epsilon M/D(\alpha)$. A slope of multiplicity at least $l$ has $q\ll V/l$ and lies within $O(K_0/V)$ of $\alpha$. Such fractions have spacing $\gg(l/V)^2$, giving at most $O(1+VK_0/l^2)$ distinct slopes of this multiplicity or larger. Summation gives

$$
 J\ll L_0+VK_0,\qquad \sum l_i^2\ll L_0^2+VK_0\log X. \tag{2}
$$

If $J\ll L_0$ then $S\ll J/M$ suffices. Otherwise $J\ll VK_0$. Insert unit complex numbers to align the matrix coefficients, then use Cauchy–Schwarz against $f$ and the unitarity of $U_{a,b}$. This gives

$$
 S^2\ll M^{-4}\sum_{r,m,r',m'}|C_f(A,B)|,\qquad
 A=a'/a,\quad B=(b'-b)/a . \tag{3}
$$

Pairs with equal slope contribute $\ll M^{-2}(L_0^2+VK_0\log X)$ by (2). After taking the square root this is $O(X^{\epsilon+o(1)}(D(\alpha)^{-1}+H^{-1/2}))$.

## 3. Unequal slopes

Partition a fixed compact $A$ range and all real $B$ into rectangles $\mathcal R$ of side lengths $1/T$ and 1. We have

$$
 \sum_{\mathcal R}\sup_{\mathcal R}|C_f|^2\ll T . \tag{4}
$$

In fact for $i,j\in\{0,1\}$, integrating over a slightly larger positive compact range in $A$ and all $B$ gives

$$
 \iint |\partial_A^i\partial_B^j C_f(A,B)|^2\,dA\,dB\ll T^{2i}.
$$

First use Plancherel in $B$. The derivatives introduce bounded factors on the support and $f^{(l)}(Ay)$ with $l\le i$. Integrate in $A$ for each $y$ on the support of $f$ away from zero, then against $|f(y)|^2$. To pass to the supremum use $\sup|v|^2\ll\int (|v|^2+|v'|^2)$ on the unit interval in each variable. Rescaling gives coefficients $O(T^{1-2i})$ on the four integrals. This proves (4).

Now fix $r,r'$ with distinct slopes. Write

$$
 t=X(\alpha r-k)/r,\quad t'=X(\alpha r'-k')/r',
 \qquad \Delta=|kr'-k'r|\ge1 .
$$

From $b=t(a-1)$ we get

$$
 B=t'(A-1)+(t'-t)(1-1/a),\qquad |t'-t|=X\Delta/(rr').
$$

Within a given rectangle the range of $1-1/a=r/(m+r)$ has length at most $(1+|t'|/T)rr'/(X\Delta)$. Therefore the number of choices of $m$ is at most

$$
 \ll1+\frac{M^2 V}{X\Delta}(1+|t'|/T)
 \ll1+\frac{X^\epsilon M^3}{X\Delta}.
$$

Here $|t'|/T\ll HK_0/V$ and $V\ll M$. For each $m$, the range of $A$ permits $O(1+M^2/(VT))$ choices of $m'$.

For fixed $r$, put $g=\gcd(k,r)$. Any nonzero determinant is divisible by $g$. Fixing its signed value gives just one residue class for $r'$ modulo $r/g$, with $O(g)$ possibilities, each determining $k'$. Also $\Delta\ll VK_0$. Consequently $\sum_{r'}1/\Delta\ll\log X$ over unequal slopes. The number of quadruples in one rectangle is at most

$$
 X^{\epsilon+o(1)}(1+M^2/(VT))(J^2+JM^3/X).
$$

There are $O(J^2M^2)$ quadruples overall. Apply Cauchy–Schwarz to (3), using the total number for one factor and the maximum multiplicity times (4) for the other. The contribution to **$S^2$** is at most

$$
 X^{\epsilon+o(1)}\frac{J\sqrt T}{M^3}
 \sqrt{1+\frac{M^2}{VT}}\sqrt{J^2+\frac{JM^3}{X}} .
$$

Substitute $J\ll VK_0$. The resulting expression increases in $V$, so take $V\asymp M$. Then $M\ll T$, $M^3/X\ll M^2/H$, and the bound is

$$
 X^{O(\epsilon)+o(1)} M\sqrt T/H^2
 \le X^{-2/5+O(\epsilon)+o(1)}.
$$

Take square roots, sum over the logarithmically many dyadic blocks and let $\epsilon$ be arbitrarily small. This proves (1).

## 4. Prime weights

For $U=(3X)^{1/12}$ put $\mu_U=\mu\mathbf1_{n\le U}$, using $\mu$ here for the Möbius function. The twelfth convolution power of the difference between the convolution identity and $\mathbf1*\mu_U$ vanishes for $n\le 2X$, by support. Multiplying by $\Lambda$ and expanding gives the Heath-Brown identity on this range

$$
 \Lambda=\sum_{j=1}^{12}(-1)^{j-1}\binom{12}j
        \log *\mathbf1^{*(j-1)}*\mu_U^{*j}.
$$

Use dyadic intervals for each variable. There are at most a fixed power of $\log X$ terms. If the claimed bound failed with a fixed power loss, we could take a subsequence of offending blocks with all logarithmic length exponents converging. Their limits are nonnegative and sum to 1.

If all are at most $7/20$, some subset has sum in $[1/5,7/20]$. Otherwise all are below $1/5$. Choose a subset of maximum cardinality with sum $z<1/5$. At least five terms remain, each exceeding $7/20-z>3/20$, and each pair must sum to more than $7/20$. Add the least of these to $z$ to exceed $7/20$. At least four others each exceed $7/40$, contradicting the total of 1. Hence we can group into two variables for (1). The resulting coefficients are $X^{o(1)}$ by the fixed-order divisor bound.

If some length has exponent greater than $7/20$ it belongs to an unrestricted integer variable, possibly with a logarithm. Group the rest into a variable of length $M\ll X^{13/20+o(1)}$. For any reduced approximation $h/q$ with $|\xi-h/q|\le q^{-2}$, summation in the unrestricted variable gives

$$
 |G(\xi)|\ll X^{o(1)}\sum_{m\asymp M}\min(X/M,\|m\xi\|^{-1})
 \ll X^{o(1)}(X/q+M+q).
$$

Indeed on intervals of at most $q/2$ consecutive integers the points have spacing at least $1/(2q)$, giving $O((1+M/q)(X/M+q\log(2q)))$. If all $m<q/2$, the distance to zero is also at least $1/(2q)$, so drop $X/M$ in the single block. For $q=1$ use the trivial bound.

Choose a Dirichlet approximation of denominator at most $\lfloor\sqrt X\rfloor$ and write $\sigma=|q\xi-h|$. The preceding estimate implies

$$
 |G(\xi)|\le X^{o(1)}\left(\frac X{q+X\sigma}+X^{13/20}\right).
$$

If $X\sigma\le4q$ this is immediate. Otherwise approximate again with denominator bound $\lceil 2/\sigma\rceil$. The new fraction is different, so its denominator $q'$ satisfies $1\le q'\sigma+q\sigma/2\le q'\sigma+1/2$. Thus $q'\asymp1/\sigma$ and the estimate with $q'$ suffices.

Squaring the second term, integrating on the interval and dividing by $X$ costs $X^{-1/5+o(1)}$. For a fixed $h/q$ the first term squared and integrated on the real line costs $2/q^2$ after the same division. There are $O_C(1)$ possible numerators per denominator since $\|\alpha-h/q\|\ll_C1/H$. Denominators at least $X^{1/5}$ cost $O_C(X^{-1/5})$ together. The smaller ones give at most one fraction, by their spacing. In that case $D(\alpha)\ll_C q$ and its cost suffices.

All estimates permit any subinterval of $[X,2X)$. Thus partial summation gives (1) also for $\Lambda(n)Y/\log n$ restricted to $I$. Higher prime powers contribute $O(\sqrt X\,Y)$ pointwise, costing $X^{-1/2+o(1)}$ in the normalized local integral. This proves [the required local bound](FAR_PHASE.md#1-measures-and-the-three-estimates).
