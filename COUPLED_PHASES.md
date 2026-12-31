# Coupled real and imaginary bounds for prime frequencies

Use $X,Y,I,A,B$ from [the question](README.md#the-question). Fix an integer $b\ge1$. Draw $t\bmod b$ uniformly and then draw $i\in A,\ j\in B$ independently and uniformly subject to $i\equiv j\equiv t\bmod b$. Let $D=2^j-2^i$. At a frequency $\xi$ write
$$
 d_t=\mathbb E_{i\in A,\ i\equiv t}e(2^i\xi),\qquad
 a_t=\mathbb E_{j\in B,\ j\equiv t}e(2^j\xi),\qquad
 z=\mathbb E_t a_t\overline{d_t}=\mathbb E e(D\xi)=u+iv,\qquad
 m=\mathbb E_t(|a_t|^2+|d_t|^2)/2
$$
where $e(x)=\exp(2\pi i x)$. Thus $|z|\le m$. With $\widehat G(\xi)=\sum_n G(n)e(n\xi)$ the translation $G(n-D)$ has multiplier $z$ after averaging. Translation in the opposite direction gives $\bar z$.

## 1. Result

Put $F=(Y/2)\mathbf1_{I\cap\mathbb P}$, $d\mu_F=(2/X)|\widehat F|^2d\xi$. For any fixed $\epsilon>0$,
$$
\begin{split}
 \mathcal E={}&\{u\le-0.3672\}\ \cup\ \{|v|-0.08u\ge0.442\}\\
 &{}\cup\{m\ge0.638,\ \operatorname{dist}(z,[0,1])\ge\epsilon\},\\
 &\boxed{\qquad \mu_F(\mathcal E)\ll_{b,\epsilon} Y^{-0.14} .\qquad} \tag{1}
\end{split}
$$
The shapes of the first two bounds do not depend on the period. The rate in (1) is for each fixed period separately. The imaginary bound matters even for the real count of pairs at $D_1+D_2$, since the multiplier for this count has real part $u^2-v^2$.

The proof combines the [two-cost entropy estimates](TWO_RECORDS.md), a count of rational points using both records of digits, and the estimates for primes in [Periodic spectrum](PERIODIC_SPECTRUM.md). The last component of $\mathcal E$ only needs the earlier counting estimates for $m$.

## 2. Whole words

Consider the first $L$ binary digits of $2\xi$. Put the two vectors of means in boxes of side $1/Y$ in their real and imaginary coordinates. There are $Y^{O_b(1)}$ boxes. In each nonempty joint box retain the distinct runs in $A$ and the distinct runs in $B$ separately, choosing one witness continuation per distinct run. The number of whole words is at most the product of these two cardinalities.

Write $H_d,H_a$ for the limiting log counts per bit as in [Two records, §1](TWO_RECORDS.md#1-the-estimates). For either of the first two violations, fixing the sign of the imaginary part if needed, the corresponding estimate there implies
$$
 H_d+H_a\le
 \max\left\{\frac{0.5455-0.3672}{0.223},
            \frac{0.6342-0.442}{0.260}\right\}<0.8 .
$$
For the third use $2-2\cdot0.941\cdot0.638<0.8$ from [Periodic spectrum, §1](PERIODIC_SPECTRUM.md#1-one-run-of-bits). These bounds hold on every subsequence on which the means and rates converge. The lengths of both runs are $(1/4+o(1))\log_2 X$, so there is a $\delta>0$ such that the total number of words is $O_b(X^{1/5-\delta})$. They give a cover by intervals of length $O(X^{-1/2})$.

## 3. Rational records

For any dyadic interval $Q\le q<2Q$ there are $O_b(QX^{-\delta'})$ reduced fractions $h/q$ with
$$
 X^{0.1332}\le q\le X^{1/5},\qquad
             \operatorname{dist}(h/q,\mathcal E)\le5X^{-0.3}/q         \tag{2}
$$
for some $\delta'>0$. For the third set in (1) this is proved using $m$ alone in [Periodic spectrum, §2](PERIODIC_SPECTRUM.md#2-all-digits-and-two-records-at-rational-points).

Suppose the claimed saving fails for one of the other sets. Pass to at least $X^{s-o(1)}$ witnesses with $\log_X Q\to s$ and a common value of $v_2(q)$ at each scale. Along a further subsequence write $j=\lim\log_X(q/2^{v_2(q)})$. Thus $0.1332\le s\le0.2,\ 0\le j\le s$. In units of $\log_2 X$ take the two records
$$
          D_1=[0,s+j],\qquad D_2=[0,s-j]\cup[s+0.3-2j,s+0.3].
$$
Use the finite-scale parameters from $Q$ and the common valuation before taking limits. Either record of the witness identifies the fraction up to $X^{o(1)}$ possibilities. For the first use spacing $\ge 2^{v_2(q)}/(4Q^2)$. For the second, shifting the start of the last interval to the origin by doubling leaves odd denominators $\asymp Q/2^{v_2(q)}$. Distinct images have spacing $\gg(2^{v_2(q)}/Q)^2$. Fractions with the same image differ by a multiple of $2^{-v_2(q)}$ and the prefix separates these. The displacement in (2) costs only a bounded number of grid cells. The initial bit and rounding of the endpoints have bounded cost.

Split at all endpoints and $1/4$, discarding pieces of limiting length zero at a cost of $X^{o(1)}$. Retain a largest joint box of side $1/Y$ for the vectors on the remaining pieces. For each piece $e$ let $\ell_e$ be four times its limiting length, $w_e$ the number of records containing it divided by two, $H_e$ the limiting base-two log count of distinct words per digit. Each record admits at most the product of the cardinalities of its constituent runs, up to the discarded cost. Averaging the two log bounds gives
$$
                      4s\le\sum_e\ell_e w_e H_e .                  \tag{3}
$$
This step uses no independence assumption on the pieces.

Let $p_i$ be the sum of $\ell_e$ on low pieces with $2w_e=i$ and $q_i'$ the corresponding sum on high pieces. Both are probability vectors. The full $z$ is a convex combination of the pairwise products of the two limiting vectors, one piece from each band, with weights given by products of normalized lengths. For each pair use [(2) of Two records](TWO_RECORDS.md#1-the-estimates). Summing and using (3) bounds the limiting value by
$$
                   g_k(z)\le p^\top C^{(k)}q'-4s\lambda_k .          \tag{4}
$$
Here $g_0=-u,\ g_1=v-0.08u$, with reflection allowed, and $\lambda_0=0.390,\lambda_1=0.280$.

The probabilities are piecewise affine in $(s,j)$. In addition to the four boundary lines the changes are at $s+j=1/4,\ s-2j=-0.05,\ j=0.1$. Write $p_x,q'_x,s_x$ for the data of a vertex $x$. For any convex combination of vertices in one cell the right side of (4) is a convex combination, with product weights, of
$$
 \tfrac12(p_x^\top C^{(k)}q'_y+p_y^\top C^{(k)}q'_x)
                        -2\lambda_k(s_x+s_y).
$$
The [integer comparisons](check_coupled_phases.py) bound these coefficients even across different cells. The maxima over the 66 unordered pairs with repetitions from the eleven vertices are
$$
 1416847909/3906250000 < 0.3628,\qquad
 86094797/195312500 < 0.4409
$$
respectively. Both contradict the assumed violations. This proves (2).

## 4. Prime measure

Outside $\bigcup_{q\le X^{0.1332}}\{\|q\xi\|\le5X^{-0.3}\}$ combine §§2–3 with [the local estimate](SHORT_SPECTRUM.md) and [the summation over intervals](FAR_PHASE.md#3-summing-the-intervals). For each occupied cell take a witness $\alpha$ outside that union. The cost of the interval is
$$
 X^{o(1)}\left(X^{-1/5}+\frac1{\min_{q\ge1}(q+\sqrt X\|q\alpha\|)}\right).
$$
Minima below $X^{1/5}$ supply the fractions of (2). Summing by distance in units of $X^{-1/2}$ costs $O(Y/q)$ per fraction before the factor $X^{o(1)}$. Thus this range saves a fixed power.

On the remaining arcs use [Rational tail, §§1–2](RATIONAL_TAIL.md#1-passing-to-characters), including the smoothing there. The reduction to individual near zeros and the pole is independent of the set being tested. For a primitive character of conductor $D_0$ the squared coefficient is $D_0/\varphi(q)^2$ when $D_0\mid q$ and $q/D_0$ is squarefree and coprime to $D_0$, and zero otherwise. Write $q=2^w l$ with $l$ odd. In $S\le l<2S$ the sum of $qD_0/\varphi(q)^2$ over these moduli is $O((1+\log S)^2)$, as there are at most two valuations and the sum of $D_0/q$ is bounded. It remains to bound the proportion of eligible numerators with the weight $|B_\rho(t)|^2dt$ from that reduction, where $\xi=h/q+t/X$ and $\int |B_\rho|^2\ll1$.

For $l>Y^{0.99}$, one band has mean squared norm at least $0.36$ on $\mathcal E$. Indeed $|z|\le m$ and $|g_1(z)|\le1.004|z|$. Split that band into as few nearly equal consecutive blocks as possible subject to length $\le\lfloor\log_2 l\rfloor$. Their lengths $n$ are at least $(1/2-o(1))\log_2 l$, as $l\le X^{0.1332}$. A fixed positive fraction of the length has block norm squared at least $0.35$ by convexity, with $o_b(1)$ error for class sizes. By [the single-run entropy estimate](PERIODIC_SPECTRUM.md#1-one-run-of-bits) such blocks allow at most $2^{0.68n}$ words for large $n$, since $0.941\cdot0.35>0.32$. At fixed displacement $t/X$ the starting phase as $h$ runs over *all* residues is a translated uniform grid of size at least $l$. Each word occupies proportion $O(2^{-n})$. Averaging over blocks bounds the proportion of eligible reduced numerators among all residues by $O_b(l^{-0.15})$. The dyadic sum against the coefficient bound costs $O_b(Y^{-0.14})$.

For $l\le Y^{0.99}$ apply [the three-piece estimate](RATIONAL_TAIL.md#4-small-odd-part) separately in each exponent class. More explicitly, with $U=1+|\Im\rho|$ and $i_0=\lfloor\log_2(X/U)\rfloor$, the pieces before $w$ and after $i_0$ have fourth moments $O(Y^2)$ before normalization, by counting equal sums of two powers in the numerator and displacement averages respectively. Removing $t/X$ from the middle piece costs $O(1+\log(1+|t|/U))$ in the unnormalized sum, with bounded fourth moment against the envelope there. Use the **whole** class sizes to normalize. Outside mass $O_{b,\epsilon}(Y^{-2})$ in $q^{-1}\sum_{h\bmod q}^*|B_\rho(t)|^2dt$ the vectors are arbitrarily close, to any fixed accuracy, to the normalized middle vectors at the unshifted rational. These are nonnegative fractions of the same vector up to $O_b((1+l)/Y)$, since its joint period with the class labels is at most $bl$. Their product lies within $o_b(1)$ of $[0,1]$. All parts of $\mathcal E$ stay a fixed positive distance from this segment in the $z$ variable. Summing the discarded mass costs $O_{b,\epsilon}(Y^{-2}(1+\log Y)^3)$. The density and triangle estimates of the cited reduction now give (1).

## 5. A prescribed class

For any fixed $W$ dividing $2(2^b-1)$ every $D$ is divisible by $W$. The quantities $z$ and $m$ are invariant under translation by $k/W$, as both components in each class acquire the same phase. Finite Fourier expansion therefore gives (1), with an implicit constant depending on $W$, for $F$ restricted to any one class and rescaled by any fixed factor. One can also subtract a fixed multiple of the indicator of the interval on that class. Within $X^{-3/4}$ of each $k/W$ one has $z=1+o(1)$ uniformly, and elsewhere the normalized squared integral of this indicator is $O_W(X^{-1/4})$ by geometric summation.

The argument makes no assertion that the **first** moment near $z=0$ is small. Bounding the negative tail alone leaves that part of the fixed-split question open.
