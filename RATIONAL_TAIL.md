# Rational arcs and the odd part of a denominator

We prove the small-denominator estimate used in [Far Phase](FAR_PHASE.md). Put $\mathcal E=\{-u\ge0.35435\}$, $Y=\log X$. Then

$$
 \boxed{\mu_F\left(\mathcal E\cap
  \bigcup_{q\le X^{0.1332}}\{\xi\mid \|q\xi\|\le5X^{-0.3}\}\right)
       \ll Y^{-3/2}.} \tag{1}
$$

The issue is a possible concentration from a small number of zeros near 1. We bound the contribution of **each** such zero, allowing the conductor to contain an arbitrarily large power of two within the prescribed range. The same bound applies to the principal pole.

## 1. Passing to characters

Take $v(y)$ to be $Y/\log(Xy)$ times a smooth approximation to $\mathbf1_{[1,2)}$ with transition width $Y^{-12}$, supported in $[1/2,3]$. Use a fixed rescaled smooth convolution kernel of integral one. The weight is uniformly bounded with bounded total variation. For every fixed $k$ its derivatives of order $k$ are $O_k(Y^{12k})$. The sum of squares of the difference between $\Lambda(n)v(n/X)$ and $2F(n)$ is $O(XY^{-10}+\sqrt X\,Y^{O(1)})$ by counting endpoints and higher prime powers. By Plancherel this is negligible for (1).

Reduce the fractions, which can only enlarge the cover if we allow every reduced $h/q$ with $\xi=h/q+t/X$, $|t|\le5X^{0.7}/q$. Write

$$
 U_\chi(t)=\sum_n\Lambda(n)v(n/X)\chi(n)e(tn/X),\qquad
 C_{q,h,\chi}=\frac1{\varphi(q)}
        \sum_{a\bmod q}^* e(ha/q)\overline{\chi(a)}.
$$

Sum over primitive characters of conductor $D_\chi\mid q$, including the one of conductor 1. By character orthogonality the smoothed Fourier sum equals

$$
 \sum_{\chi\, :\,D_\chi\mid q} C_{q,h,\chi} U_\chi(t)+O(qY^2).
$$

Only powers of primes dividing $q$ require correction. For $D=D_\chi$, the coefficient vanishes unless $q/D$ is squarefree and coprime to $D$. Otherwise its magnitude is $\sqrt D/\varphi(q)$. This follows by imposing the unit conditions outside $D$ by inclusion-exclusion and applying the primitive Gauss sum formula. For fixed $q$, distinct character columns are orthogonal over reduced $h$ since the $h$ dependence is through the induced character. The pointwise error is harmless after squaring and summing, since $q\le X^{0.1332}$ and each $t$ interval has length $O(X^{0.7})$. The measure uses a factor $O(X^{-2})$ against $dt$.

## 2. The two density estimates

Separate $\log_X q$ into a fixed number of intervals $[a_1,a_2]$ of width at most $10^{-5}$. Work on one of these intervals with

$$
 Q=X^{a_2},\qquad T=X^{0.7-a_1+0.00002},\qquad
 2a_2+\log_X T\le0.83323,\qquad 6a_2\le0.7992 .
$$

For $\rho=\beta+i\gamma$ let $B_\rho(t)=\int_0^\infty v(y)y^{\rho-1}e(ty)\,dy$. The smoothed explicit formula gives

$$
 U_\chi(t)=\mathbf1_{D=1}X B_1(t)
    -\sum_{\substack{\rho\text{ nontrivial}\\|\gamma|\le T}}
        X^\rho B_\rho(t)
    +O(X^{0.2}Y^{O(1)}).
$$

Use [Helfgott, Lemma 9.1.1 and its contour proof](https://arxiv.org/pdf/1501.05438#page=174). Here the Mellin transform is entire since the support stays away from 0. The residue at $s=0$ is bounded directly by $|B_0(t)|=O(1)$ when the logarithmic derivative has a pole there. On the line $\Re s=-1/2$ the error is $O(X^{-1/2}(1+|t|)Y^{O(1)})$. The omitted zeros have negligible total by repeated integration by parts in $\log y$ since $T$ exceeds the $t$ range by a fixed power. The number of zeros per unit height is $O(\log(2D(2+|\gamma|)))$ by the zero counting formula, for example [Bennett, Martin, O'Bryant and Rechnitzer](https://arxiv.org/pdf/2005.02989#page=1) for $D>1$ and the Riemann–von Mangoldt formula for $D=1$. These errors also cost a negative power after summation. Indeed even the sum of the absolute coefficient bounds over $\chi$ for a fixed $q$ is $O(q)$.

Fix sufficiently small $\eta>0$. Call a zero near if $\beta>1-\eta$. We need

$$
 \sum_{D_\chi\le Q}\ \sum_{\rho\ {\rm near}} X^{\beta-1}\ll1,\qquad
 \sum_{D_\chi\le Q}\left\|\sum_{\rho\ {\rm other}}
     X^{\rho-1} B_\rho\right\|_{L^2(\mathbb R)}^2\ll X^{-\delta}
 \tag{2}
$$

for some $\delta>0$. The height cutoff is imposed in both sums.

For the first, use [Pintz, Corollary 2, (2.17)](https://arxiv.org/pdf/1804.05552#page=4). For a sufficiently small fixed $\epsilon>0$ we have $(6a_2+2\epsilon\log_X T)(1+\epsilon)<1$. Choose $\eta<\epsilon^3/2$. At $k=\lfloor(1-\beta)Y\rfloor$ the bound for the number of zeros is $O((k+2)\exp((1-c)(k+1)))$ for some $c>0$. The factor $k+2$ allows for multiplicities by [Pintz, Lemma 1](https://arxiv.org/pdf/1804.05552#page=7). The weight is at most $e^{-k}$, proving summability.

For the second, within one character use Plancherel in $t$. The Gram entry for two zeros is at most $O(1/(1+|\gamma-\gamma'|))$ by bounded variation after the change to $\log y$. Hence each absolute row sum is $O(Y^2)$ by the unit-height count. It remains to sum $X^{2\beta-2}$ up to logarithmic losses. For $\beta\le1/2$ use the trivial zero count $O(Q^2T Y)$. Above $1/2$, use the [classical hybrid zero density bound recorded after (1.2) by Koukoulopoulos](https://arxiv.org/pdf/1405.6592#page=2). For $\beta\ge\sigma$ the count is

$$
 \ll (Q^2T)^{2.40001(1-\sigma)}Y^{O(1)}.
$$

Since $2.40001\cdot0.83323<2$, intervals of length $1/Y$ in $\beta$ up to $1-\eta$ give a fixed power saving. This proves (2).

For the second term in (2), extend to all reduced numerators and use column orthogonality. Each character has total squared coefficient weight at most

$$
 \sum_{D\mid q,\ q\le Q}\frac D{\varphi(q)}\ll Y^2.
$$

It remains to bound the near zeros and the pole by the triangle inequality. By (2) it suffices to prove uniformly in $\rho$ and its character

$$
 \sum_{q\le Q}\sum_{h\bmod q}^* |C_{q,h,\chi}|^2
 \int_{\mathbb R}|B_\rho(t)|^2
    \mathbf1_{\mathcal E}(h/q+t/X)\,dt\ll Y^{-3/2}. \tag{3}
$$

Take the coefficient to be zero unless $D\mid q$. In (3) extending the $t$ integral to the whole real line only increases the desired bound.

## 3. Large odd part

Write $q=2^v l$, with $l$ odd. For a fixed primitive character there are at most two choices for $v$ since $q/D$ must be squarefree. In any dyadic interval $R\le l<2R$ we have

$$
 \sum_{\substack{q\ {\rm allowed}\\ R\le l<2R}}
        \frac{qD}{\varphi(q)^2}\ll(1+\log R)^2 . \tag{4}
$$

Indeed $q/\varphi(q)\ll1+\log(2l)$, and for each $v$ the sum of $D/q$ is a harmonic sum over a single dyadic interval of multiples.

By [the whole-band calculation](BINARY_PRESSURE.md#2-two-whole-bands) and compactness, there is $\epsilon_0>0$ such that throughout $\mathcal E$, for all sufficiently large $X$, one band has $\mathcal H$ at most $0.4-4\epsilon_0$. Each limiting band mean has nonnegative entropy bound, and the strict gap is uniform on the compact set of limiting pairs. We may take $\epsilon_0$ as small as needed.

Suppose $l>Y^{5/2}$. For fixed $t$ divide a band of length $B$ into $\lceil B/\lfloor\log_2 l\rfloor\rceil$ consecutive blocks with lengths as equal as possible. They have lengths $k\le\log_2 l$. When $l\le Y^6$ they have $k\ge(1-o(1))\log_2 l$ uniformly. For larger $l$ they still have $k\ge(1/2-o(1))\log_2 l$ because $l\le X^{0.1332}$ and $B\sim(\log_2 X)/4$.

Use a direction realizing the small entropy bound. Its affine upper bound on the mean is the weighted average of the same affine expression for the blocks. Since the directions are finite and their expressions bounded on the unit disk, a fixed positive fraction of the band length is in blocks where this expression is at most $0.4-2\epsilon_0$. By [the one-sided word bound](BINARY_PRESSURE.md#1-a-finite-family-of-entropy-bounds), there are $O(2^{(0.4-2\epsilon_0)k})$ such words for each length. With $h$ over **all** residues modulo $q$, the point $2^i(h/q+t/X)$ at the beginning of a block runs uniformly through a translated grid of size $q/(q,2^i)\ge l$. Each word therefore has proportion $O(2^{-k})$. Average over the blocks with length weights and sum over both bands and the finite directions. Uniformly in $t$, the number of eligible reduced numerators divided by $q$ is

$$
 \ll\begin{cases}
 l^{-0.6-\epsilon_0}&Y^{5/2}<l\le Y^6,\\
 l^{-0.29}&l>Y^6 .
 \end{cases} \tag{5}
$$

By Plancherel, $\int|B_\rho(t)|^2dt\ll1$. Summing (5) using (4) costs $O(Y^{-3/2})$ since $(5/2)(0.6+\epsilon_0)>3/2$ and $6\cdot0.29>3/2$.

## 4. Small odd part

Suppose now $l\le Y^{5/2}$. We will show that for each such $q$ the average

$$
 \frac1q\sum_{h\bmod q}^*\int |B_\rho(t)|^2
                \mathbf1_{\mathcal E}(h/q+t/X)\,dt
 \ll Y^{-2}. \tag{6}
$$

Put $W=1+|\gamma|$. Uniformly for the stated $\rho$, including $\rho=1$, we have

$$
 |B_\rho(t)|^2\ll W^{-1}(1+|t|/W)^{-2}.
$$

For $|t|\le 10W$ this follows by the second derivative estimate for the phase $\gamma\log y+2\pi ty$ when $|\gamma|\ge1$, with the trivial bound otherwise. For $|t|>10W$ the first derivative is monotone and bounded away from zero by a constant times $|t|$. The amplitude has uniformly bounded variation. Let $i_0=\lfloor\log_2(X/W)\rfloor$. For both bands split into the following three consecutive pieces, with empty pieces allowed.

* **Initial part, $i<v$.** The fourth moment of its unnormalized sum averaged over all $h\bmod q$ is $O(Y^2)$ uniformly in $t$. In the expansion equal sums of two powers modulo $q$ must be equal as integers, since both are positive and at most $2^v\le q$. Each sum has at most two ordered representations by uniqueness in base 2.
* **Middle part, $v\le i\le i_0$.** Ignore the translation $t/X$ here. The change of the unnormalized sum is $O(1+\log(1+|t|/W))$ by summing $\min(2,2\pi |t|2^i/X)$. Its fourth power integrates to $O(1)$ against the displayed envelope, independently of $h$.
* **Final part, $i>i_0$.** Its unnormalized sum is periodic in $t$ with period $P=X/2^{i_0+1}\in[W/2,W]$. Its fourth moment on a period with probability measure is $O(Y^2)$ for each $h$, by the same two-power count after removing $2^{i_0+1}$. Sum over periods against the envelope to get $O(Y^2)$.

Here $v$ precedes $i_0$ for large $X$ since $v\le0.1332\log_2 X$ and $W\ll X^{0.70002}$. Divide each sum by the **whole** band length. Except for mass $O_\epsilon(Y^{-2})$ in the measure on the left of (6), both averages differ by at most $\epsilon$ from the respective middle sums at the unshifted rational, divided by the whole lengths. This follows by the fourth-moment bound and Markov's inequality.

Fix $\epsilon>0$ sufficiently small compared to the entropy gap and to the finite list of directions. If a remaining point belongs to $\mathcal E$, the two normalized middle sums have negative dot product of magnitude at least $0.34$ and one has an affine entropy expression at most $0.4-3\epsilon_0$. For $i\ge v$ the unshifted phase is $e(2^{i-v}h/l)$. Let $r$ be the multiplicative order of 2 modulo $l$ (take 1 for $l=1$). Since $h$ is reduced, the orbit has precisely this period. Each middle sum divided by the full band length $B$ equals the mean over the common period times a nonnegative fraction, with error at most $2r/B$. Their main terms have nonnegative dot product. As both the approximations and the original normalized sums have modulus at most 1, we must have $r\gg Y$.

It follows that $l\gg Y$. In the low-entropy band the middle part has length $\gg Y$ by the dot product bound. The affine expression there, now on the mean of that part **alone**, is still at most $0.4-3\epsilon_0$, since the value at zero is at least 1. To see the last assertion, Jensen's inequality applied to the orbit sum against uniform measure gives $p_\lambda\ge\log 2$ for every direction.

Divide that middle run into blocks of length $k=\lfloor\log_2 l\rfloor$ and a discarded remainder of length $O(\log Y)$. As in §3 at least $\gg Y/\log Y$ blocks have the same affine expression at most $0.4-\epsilon_0$. Any starting residue repeats only $O(1)$ times since the order is $\gg Y$. Distinct starting residues are spaced by at least $1/l$, so a word of length $k$ accounts for at most two such residues. But the one-sided word bound gives at most

$$
 O(2^{(0.4-\epsilon_0)k})\ll l^{0.4-\epsilon_0}
 \le Y^{1-(5/2)\epsilon_0}=o(Y/\log Y)
$$

eligible words. This contradiction proves (6). Multiplying by (4) and summing to $Y^{5/2}$ costs $O(Y^{-2}(1+\log Y)^3)=O(Y^{-3/2})$. This finishes (3) and (1).
