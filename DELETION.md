# Removing the prescribed prime differences from the test

The main assertion here is an asymptotic identity for **actual primes**. It uses an elementary upper sieve, without the comparison weight I1 or a hypothesis on zeros of $L$-functions. The last implication for the fixed split still uses the [conditional clipping bound](CLIPPING.md).

## 1. Data used by the new test

Use [the original independent sampling](CLIPPING.md#1-notation). Write $J=L-K$, $t=Yu$, $b=2\log 2$, $f(t)=[t]_5$ and define the symmetric set

$$
 \mathcal D=\{\pm(2^j-2^i):1\le i\le K<j\le L\}.
$$

Let $m(h)=\int e(h\xi)\,d\mu_F$. This is $Y^2/(2X)$ times the number of ordered prime pairs at displacement $h$ in $I$. Define

$$
 \Psi(\xi)=Y^{-1}\sum_{h\in\mathcal D}m(h)e(h\xi),\qquad
 d\lambda=Y^{-1}d\mu_F-\Psi(\xi)\,d\xi .
$$

The signed measure $\lambda$ is computable **without any of the data $m(h)$ for $h\in\mathcal D$**. Its density is the finite Fourier sum over $|h|<X$ outside $\mathcal D$, with coefficients $m(h)/Y$. In particular the diagonal remains. The shifts below are applied **after** these coefficients have been set to zero.

Set

$$
 \begin{aligned}
 q_X(t)&=(-t-5)_+\,\mathbf1_{-t<0.38605Y},&
 g(t)&=(t-5)_+-(t-10)_+,\\
 z&=\exp(-5/b),&
 a_*&=\frac{5+2b}{5+2b-z(10+2b)},\\
 B_X&=\int(q_X(t)+a_*g(t))\,d\lambda,&
 C^\circ(h)&=\int e(h\xi)f(t)\,d\lambda.
 \end{aligned}
$$

For any set $S_X$ of distinct nonzero integers put $E^\circ=\sum_{h\in S_X}|C^\circ(h)|^2$. The set may be chosen after inspecting the retained data.

**Theorem.** Uniformly for $|S_X|\le Y^2/(\log Y)^3$, with no restriction on the sizes of its elements,

$$
 \begin{aligned}
 \sum_{h\in S_X}|C_X(h)-C^\circ(h)|^2&=o(1), \tag{1}\\
 B_X&=N_5+\frac{a_*}{Y}\int g(t)\,d\mu_F+o(1). \tag{2}
 \end{aligned}
$$

For the sets allowed in [Clipping, §1](CLIPPING.md#1-notation) this gives the one-sided estimate

$$
 \boxed{N_5-0.400274 E_X\le B_X-0.400274 E^\circ+o(1).} \tag{3}
$$

Thus a sufficient new target is $\limsup(B_X-0.400274 E^\circ)\le0.0340367$ for one admissible sequence of sets. No cross-band prime-pair counts enter this target. The sign in (3) uses positivity of $\mu_F$ only. It would be invalid to discard a nonnegative function in an integral against $\lambda$.

The upper bound on the right of (3) remains unproved. The [spectral construction](OBSTRUCTION.md) explains why several natural size bounds alone are insufficient.

## 2. Elementary bounds on the removed data

For $0<|h|\le4\sqrt X$ put

$$
 V(h)=\prod_{p\mid h,\ p>2}(1+1/(p-2)).
$$

We use

$$
 m(h)\ll V(h)\ll 1+\log Y,\qquad
 \sum_{h\in\mathcal D}m(h)^4\ll Y^2 . \tag{4}
$$

Use a two-position upper sieve. Put $D=X^{1/10}$ and take all odd squarefree $d\le D$. For odd primes $p$ put $\rho_p=1/p$ when $p\mid h$ and $2/p$ otherwise. Define $b_p(n)=(\rho_p-\mathbf1_{p\mid n(n+h)})/(1-\rho_p)$ and form $b_d$ by multiplication. In the uniform residue model each $b_p$ has mean zero and mean square $\rho_p/(1-\rho_p)$. The $b_d$ are orthogonal by the Chinese remainder theorem. On the prime pairs their sum is $G=\sum_d\prod_{p\mid d}\rho_p/(1-\rho_p)$. Its mean square in the model is $G$. Summing the square over $n\in I$ costs at most $XG+O(D^4)$, since each pair of divisors has period at most $D^2$ and absolute product at most four.

In the Euler product restricted to odd $p\le X^\delta$, the normalized mean of $\log d$ is at most $\sum_{p\le X^\delta}2\log p/p\ll\delta Y$. Choose an absolute $\delta>0$ small enough that at least half of the product lies at $d\le D$. At $p\nmid h$ the product factor $p/(p-2)$ is at least $(1-1/p)^{-2}$. At $p\mid h$ the change costs the factor $(p-2)/(p-1)$. Mertens' product estimate gives $G\gg Y^2/V(h)$. Divide the second moment bound by $G^2$ and normalize to obtain (4)'s pointwise estimate. The elementary upper bound for $V(h)$ follows by using Mertens up to $Y^2$ and $O(Y)$ prime divisors above it.

For the fourth moment write $n=j-i$. Every odd prime divisor of the difference divides $2^n-1$. Expand the fourth power of the product up to $Y^2$ with coefficients bounded by $C^{\omega(d)}/d$ on odd squarefree $d$, where $\omega(d)$ counts prime factors. The larger primes cost a bounded factor. For $o_d=\operatorname{ord}_d(2)$, with $o_1=1$, the fraction of pairs with $o_d\mid n$ is $O(1/o_d+1/Y)$. The $1/Y$ part costs $O((\log Y)^C/Y)$ after increasing $C$. For the other part, all prime factors of all $d$ with $o_d\le T$ divide $\prod_{n\le T}(2^n-1)$. This product has $O(T^2)$ distinct prime factors. Splitting at $T^3$ and applying Mertens bounds the sum of the coefficients for $o_d\le T$ by $O((1+\log T)^C)$. Summing dyadic order ranges with weight $1/o_d$ proves (4).

In particular $P=O(1)$ and $\|\Psi\|_2=O(1)$ by Parseval. We will also need $\|\Psi\|_4=O(1)$.

## 3. Counting signed powers

A fixed nonzero integer has $O_v(Y^{v/2-1})$ representations by $v$ signed powers with exponents in $[1,L]$ for even $v\ge2$. For zero the bound is $O_v(Y^{v/2})$. Signs can be prescribed or free. To see this, sort the exponents and cut at gaps larger than $\lceil\log_2(4v)\rceil$. A group has bounded span. A nonzero group starting at $i$ has magnitude at least $2^i$, while all lower groups together have magnitude below $2^{i-1}$. Working downwards, the residual target therefore allows only boundedly many placements of each nonzero group. A zero group uses at least two powers and costs $O_v(Y)$ choices. For a nonzero target there are at most $v/2-1$ zero groups.

For fixed $h_1\in\mathcal D$, there are consequently $O(Y^2)$ choices of $h_2,h_3,h_4\in\mathcal D$ with $\sum h_i=0$, using six powers. Each signed difference identifies its pair uniquely by the 2-adic valuation. Expand $\int\Psi^4$, bound each product by the average of the four fourth powers, and use (4). This proves

$$
 \|\Psi\|_4^4\ll Y^{-4}Y^2\sum_{h\in\mathcal D}m(h)^4\ll1. \tag{5}
$$

Under Haar probability $t$ converges in moments to a centered Laplace variable $T$ of density $\exp(-|x|/b)/(2b)$. Indeed, in normalized mixed moments of the two band sums only disjoint opposite-sign pairs of equal exponents survive. Groups of size at least three lose a power of $Y^{1/2}$ or more, and distinct pair placements at bounded distance lose a factor $Y$. This gives independent standard complex Gaussians $Z_1,Z_2$ for the sums normalized by $\sqrt K,\sqrt J$. The limit of $t$ is $4\log 2\,\Re(Z_1\overline{Z_2})$, the difference of two independent mean-one exponentials times $b$. Exponential moments near zero give moment determinacy. Higher even moments give uniform integrability of every fixed polynomial.

Polynomials are dense in $L^p(T)$ for $1<p<\infty$. A dual annihilator would give a finite signed measure with an exponential moment in a neighborhood of zero by Hölder. Its Laplace transform would vanish to all orders there, so analytic continuation and Fourier uniqueness give zero. Consequently a fixed continuous function of polynomial growth can be approximated in $L^p$ under Haar at $t$, in the order of limits $X\to\infty$ first and then polynomial approximation error tending to zero.

## 4. All nonzero clipped translations

For each fixed polynomial $p$ and each $h\ne0$,

$$
 \left|\int e(h\xi)p(t)\Psi(\xi)\,d\xi\right|\ll_p(1+\log Y)/Y. \tag{6}
$$

A term of degree $k$ uses $2k+2$ signed powers, each tuple with coefficient $O_k((1+\log Y)/Y^{k+1})$ by (4). Section 3 bounds its multiplicity by $O_k(Y^k)$. On the stated sets the Euclidean norm of (6) is $O_p((\log Y)^{-1/2})$.

For the difference $f-p$, Bessel's inequality under Haar bounds the norm over **any** set by $\|\Psi\|_4\|f(t)-p(t)\|_4$. Use (5) and the approximation in §3. This proves (1). For the smaller sets in (3), the Gram matrix of the characters in $d\mu_F/Y$ has bounded row sums of absolute values by (4), the prime number theorem and the size restriction. Duality with $|f|\le5$ then gives $E_X=O(1)$. Thus (1) implies $E_X-E^\circ=o(1)$ in (3).

## 5. The zero coefficient

For each fixed continuous $H$ of polynomial growth,

$$
 \int H(t)\Psi\,d\xi
 =P\,\frac{\mathbb E[T H(T)]}{2b^2}+o(1). \tag{7}
$$

To verify this first take $H(t)=t^k$. For $h=\pm(2^j-2^i)$ with $j-i$ larger than a constant depending on $k$, the Fourier coefficients of $t^k$ at $h$ agree up to $O_k(Y^{-2})$. Here is the counting detail. Among the $2k$ powers, configurations with fewer than $k-1$ zero groups have at most $O_k(Y^{k-2})$ placements. With $k-1$ zero groups there must be two letters left, since a single letter cannot give this target. All zero groups are cancelling pairs. Two signed powers giving $h$ must be exactly its defining difference, as a sum of two positive powers has binary weight at most two. For each choice of the two slots and of the pairing of the other slots, the count of free placements is a product of $k-1$ factors $K$ or $J$, up to $O_k(Y^{k-2})$ forbidden close placements. The slot conditions depend on the bands and signs alone. Reflection handles the other sign. Degrees zero and one follow directly.

All remaining exceptional pairs have $O_k(Y)$ choices or fewer, and their coefficients are $O_k(1/Y)$ by §3. Since $t$ has the constant coefficient value $Y/(2KJ)$ on $\mathcal D$ and no other frequencies, the orthogonal projection of $H(t)$ onto the span of those characters differs in $L^2$ by $o(1)$ from

$$
 t\,\frac{\int tH(t)\,d\xi}{\int t^2\,d\xi}.
$$

Now use $\int t\Psi\,d\xi=P$, $\|\Psi\|_2=O(1)$ and $\int t^2\,d\xi\to2b^2$. Polynomial approximation in $L^2$ proves (7). Cutting off $(-t-5)_+$ at $-t=0.38605Y$ has $o(1)$ cost in this **Haar** argument by the uniform fourth moment. No cutoff estimate for the prime spectrum is needed here.

For $d>0$ direct integration gives

$$
 \mathbb E[T(T-d)_+]=\tfrac b2(d+2b)e^{-d/b}.
$$

Reflection changes the sign for $(-T-d)_+$. Thus $H(t)=(-t-5)_++a_*g(t)$ has $\mathbb E[T H(T)]=0$. Using (7) in the definition of $B_X$ proves (2). The bounded ramp costs at most $5a_*$ pointwise. As a scale check, $a_*$ is about $1.046681$ and $\mathbb E[H(T)]/2$ is about $0.0189841$. The latter is a Haar calculation only.

Without the ramp the exact asymptotic correction is
$\int q_X(t)d\lambda=N_5+\kappa P+o(1)$, with $\kappa=z(5+2b)/(4b)>0.03804$. This is why simply deleting the prescribed differences changes the zero coefficient even though it preserves the nonzero energy.

See [finite checks](check_deletion.py) and [Lean inequalities](TranslationChecks.lean). The sieve, counting estimates, approximation and limits above are written arguments.
