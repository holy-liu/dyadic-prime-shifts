# Clipping and a joint bound for shifted coefficients

The key step is to test a whole collection of translations with one trigonometric polynomial. This avoids multiplying a qualitative limit error by a growing number of shifts. Sections 1–5 use independent sampling. Section 6 treats a second sampling scheme.

## 1. Notation

Use $I,X,Y,L,K,A,B$ and $P$ from the [problem statement](README.md#the-question). On $\mathbb T=\mathbb R/\mathbb Z$ take Haar probability measure and put $e(t)=\exp(2\pi\mathrm i t)$. Define

$$
\begin{aligned}
 a(\xi)&=\mathbb E_{i\in A}e(2^i\xi),&
 d(\xi)&=\mathbb E_{j\in B}e(2^j\xi),&
 u&=\Re(a\bar d),\\
 F(n)&=(Y/2)\mathbf 1_{I\cap\mathbb P}(n),&
 \widehat F(\xi)&=\sum_n F(n)e(-n\xi),&
 d\mu_F&=(2/X)|\widehat F|^2d\xi .
\end{aligned}
$$

The identity $P=\int u\,d\mu_F$ follows by expanding the square. Write $x_+=\max(x,0)$ and $[x]_D=\min(D,\max(-D,x))$. Define

$$
\begin{aligned}
 N_5&=\int_{5/Y<-u<0.38605}(-u-5/Y)\,d\mu_F,\\
 C_X(h)&=\frac1Y\int e(h\xi)[Yu]_5\,d\mu_F,\qquad
 E_X=\sum_{h\in S_X}|C_X(h)|^2 .
\end{aligned}
$$

For each $X$, allow any set $S_X$ of distinct nonzero integers with $|h|\le2\sqrt X$ and $|S_X|=o(Y/\log Y)$. In particular the set may depend on the coefficients. Conjugate pairs of shifts are permitted.

**Conditional proposition.** Under [inputs I1–I3](INPUTS.md#independent-sampling), put $r=1.2491425$. Then

$$
\begin{aligned}
 C_X(0)^2+E_X&\le r^2+o(1),\\
 P+N_5 &\ge 1.278473+\frac{0.500343\cdot0.693147\cdot0.02714}{2}
 -\sqrt{\max(0,r^2-E_X)}-o(1).
\end{aligned} \tag{1}
$$

In particular,

$$
 \boxed{\displaystyle\liminf_{X\to\infty}(P+N_5-0.400274 E_X)>0.0340367.} \tag{2}
$$

Only the first line of (1) is needed for the new correction. The hypotheses responsible for the positive term and the upper cutoff enter in §5.

## 2. A uniform Gram bound

Write $d\omega_{J,J'}=(2/Y)(2/X)\widehat J\,\overline{\widehat{J'}}d\xi$ and $\omega_J=\omega_{J,J}$. Along an arbitrary sequence, pass to the subsequence from I1. It supplies a comparison weight $Z$, a residual $G=F-Z$ and a number $\theta\ge 0.500343$. The masses of $\omega_F,\omega_Z,\omega_G$ tend respectively to $1,\theta,1-\theta$.

Let $H_X=S_X\cup\{0\}$ and $g(\xi)=\sum_{h\in H_X}b_he(h\xi)$, where $\sum_h|b_h|^2\le1$. For $J=F,Z,G$,

$$
 \int |g|^2d\omega_J\le \omega_J(\mathbb T)+o(1). \tag{3}
$$

Indeed all nonzero differences lie in $[-4\sqrt X,4\sqrt X]$. The off-diagonal terms have absolute sum at most a constant times

$$
 \frac{1+\log Y}{Y}\left(\sum_h|b_h|\right)^2
 \le \frac{1+\log Y}{Y}|H_X|=o(1).
$$

This uses the prime-pair bound in I1 and the corresponding estimates for the terms involving $Z$. The estimate is uniform in the coefficients.

## 3. Removing the Gaussian contribution at many shifts

Set $\Xi=(\sqrt K\,a,\sqrt{L-K}\,d)$ and let $\gamma$ be the joint law of two independent standard complex Gaussians, each of density $\pi^{-1}e^{-|z|^2}$. Define

$$
 f_X(z,w)=\left[\frac{Y}{\sqrt{K(L-K)}}\Re(z\bar w)\right]_5,
 \qquad f(z,w)=[4\log 2\,\Re(z\bar w)]_5.
$$

For each of $(J,J')=(Z,Z),(F,Z),(Z,F)$ we claim, uniformly in $g$,

$$
 \int g f_X(\Xi)\,d\omega_{J,J'}
       =b_0\theta\int f\,d\gamma+o(1)=o(1). \tag{4}
$$

The last integral vanishes under $w\mapsto-w$.

### Polynomial tests

First replace $f_X,f$ by the same fixed polynomial in the coordinates and their conjugates. Consider a monomial of degree $v\ge1$. Its trigonometric expansion uses $v$ signed powers of two. Each tuple has coefficient $O_v(Y^{-v/2})$.

Sort the exponents and start a new group whenever consecutive exponents differ by more than $\lceil\log_2(4v)\rceil$. The span of a group is bounded in terms of $v$. If its smallest exponent is $i$, its sum is divisible by $2^i$, and the combined absolute contribution from all lower groups is less than $2^{i-1}$.

* For a zero sum every group sums to zero. Any group of size at least three leaves at most $(v-1)/2$ groups in total, so its contribution after normalization is $O_v(Y^{-1/2})$. A two-element group must use opposite signs and the same exponent. The remaining pairings give the independent complex Gaussian moments. Dropping the spacing condition between distinct pairs introduces $O_v(Y^{v/2-1})$ tuples for even $v$.
* For a prescribed nonzero sum, at most $\lfloor(v-1)/2\rfloor$ groups sum to zero. Each such group has $O_v(Y)$ positions. For the other groups, work downwards. If the next group starts at $i$, the absolute value of the integer still to be represented lies between $2^{i-1}$ and $O_v(2^i)$. Thus only $O_v(1)$ positions are possible. Subtract this group and continue. There are only finitely many relative patterns for fixed $v$. The resulting coefficient is $O_v(Y^{-1/2})$, uniformly in the prescribed nonzero sum.

The constant monomial is immediate. In the integral against a measure involving $Z$, all terms with nonzero resulting frequency use I1. Their frequencies are at most $(v+2)\sqrt X\le X^{3/4}$ for sufficiently large $X$, and the sum of the absolute monomial coefficients is $O_v(Y^{v/2})$. Arbitrary fixed powers of logarithmic saving suffice. In summing over $h$ the loss is at most $\sqrt{|H_X|}=o(\sqrt Y)$. This proves the polynomial version of (4).

### Approximation

For the positive measure $\omega_Z$, the same moments imply weak convergence of the image under $\Xi$ to $\theta\gamma$. The second moments give tightness and all higher even moments give uniform integrability of each polynomial. The Gaussian distribution is determined by its moments, as one can check on each real linear projection using exponential moments.

Polynomials are dense in Gaussian $L^2$. For example, if a function is orthogonal to all polynomials, its product with the Gaussian measure has a Fourier transform whose exponential series vanishes term by term. Cauchy–Schwarz and Gaussian exponential moments justify the expansion. Fourier uniqueness finishes the argument.

Choose a fixed polynomial $p$ close to $f$ in this norm. By Cauchy–Schwarz the approximation error for the left side of (4) is at most

$$
 \left(\int |g|^2d\omega_{J_0}\right)^{1/2}
 \left(\int |f_X-p|^2(\Xi)\,d\omega_Z\right)^{1/2},
$$

where $J_0$ is the other factor. The first factor is bounded by (3). The squared second factor tends to $\theta\int|f-p|^2d\gamma$ by convergence on compact sets and the moment bounds. Take the limit in $X$ first and then let the approximation error decrease to zero. This proves (4) without using a moment-determinacy argument for complex measures.

## 4. Duality and the correction

Expand $\omega_F-\omega_G=\omega_{F,Z}+\omega_{Z,F}-\omega_Z$. Equations (3) and (4) imply

$$
 \left|\sum_{h\in H_X}b_h C_X(h)\right|
 \le \frac12\left|\int g f_X(\Xi)\,d\omega_G\right|+o(1)
 \le \frac52(1-\theta)+o(1).
$$

Taking the supremum over the coefficient ball gives the first line of (1). The coefficient at zero is real. The result applies along the whole sequence since the same numerical bound holds on a further subsequence of every sequence. The uniformity in $g$ is essential here.

## 5. The one-sided tail

The same approximation argument at $g=1$ works for the continuous function $(Yu-5)_+$ of the scaled coordinates. The growth is at most quadratic. For independent standard complex Gaussians $z,w$, let $V=|(z+w)/\sqrt2|^2$ and $W'=|(z-w)/\sqrt2|^2$. These are independent exponentials of mean one and $4\log 2\,\Re(z\bar w)=2\log 2\,(V-W')$. For $x\ge0$, $\Pr(V-W'>x)=e^{-x}/2$. Integrating the tail gives

$$
 \int (u-5/Y)_+\,d\mu_F
 =\int (u-5/Y)_+\,d\mu_G
       +\frac{\theta\log 2}{2}e^{-5/(2\log 2)}+o(1). \tag{5}
$$

Input I2 supplies the fixed-period projection $Z_s$. Its positive tail contributes at least $\beta-o(1)$ to the first integral on the right. To see the comparison explicitly, write $J=G-Z_s$. In the cross term between $J$ and $Z_s$, changing $u$ to $(u-5/Y)_+$ costs at most the sum of the following two quantities.

* The multiplier $\min(u_+,5/Y)$ costs $O(Y^{-1/2})$ by the mass bounds.
* The multiplier $(-u)_+$ costs $o(1)$ by weighted Cauchy–Schwarz, since its integral for $Z_s$ tends to zero and that for $J$ stays bounded.

The change for the $Z_s$ square is also $o(1)$. The remaining square for $J$ is nonnegative. This proves the claimed lower bound.

Pointwise,
$u=[Yu]_5/Y+(u-5/Y)_+-(-u-5/Y)_+$.
By I3 the negative tail past the upper cutoff costs $o(1)$. Thus

$$
 P+N_5=C_X(0)+\int(u-5/Y)_+\,d\mu_F+o(1).
$$

Use (5), $\beta>1.278473$, $\log 2>0.693147$ and $e^{-5/(2\log 2)}>0.02714$. This gives the second line of (1). The elementary inequality $(x+r)^2\ge0$ shows that $x^2+y\le r^2+o(1)$ implies $x\ge-r+y/(2r)-o(1)$ for fixed $r>0$. The resulting intercept is at least $0.0340367286546429$, and $1/(2r)>0.400274$. This proves (2).

## 6. A signed version for synchronized sampling

Switch throughout this section to the [synchronized notation](LAYERS.md#1-sampling) and its separate analytic inputs. Put $U=\{m<\Delta_X\}$ and let $c>0$ be fixed. For sets $S_X$ as in §1 define

$$
\begin{aligned}
 D_X(h)&=\frac RY\int_U e(h\xi)[Yu_b/R]_c\,d\mu, &
 E'_X&=\sum_{h\in S_X}|D_X(h)|^2,\\
 N_X^\pm&=\int_U(\pm u_b-cR/Y)_+\,d\mu .
\end{aligned}
$$

With the additional half-mass comparison described in [input S4](INPUTS.md#synchronized-sampling), one obtains

$$
 \liminf_*\left(C_r(0)+N_X^--N_X^+-E'_X/c\right)
                \ge 0.025792903002-c/2 . \tag{6}
$$

Here $C_r(0)$ is the normalized, uncentered prime-pair statistic under matching exponent classes. The star takes the $X$ limit first, then the period parameter limit, allowing the worst unit class.

Indeed, keep the period fixed throughout §§2–4. Normalize the measure by $R/Y$ and use all $2b$ phase averages, each multiplied by the square root of its number of exponents. The counting proof still applies, and distinct coordinates have disjoint exponent sets. Reversing the sign of all high-band Gaussian variables changes the sign of the limiting cross term. The central restriction eventually contains every compact set of the scaled coordinates since $Y\Delta_X\to\infty$. Its complement costs $o(1)$ in the comparison measure for the bounded test. Subtracting the residue class indicator changes the normalized Fourier coefficients by $O_B(1/Y)$ by the bounded first moment of the prime weight. Its normalized square mass is $O_B(1/Y)$, sufficient for the approximation step by (3).

Consequently $D_X(0)^2+E'_X\le(c/2)^2+o_X(1)$. Use the same elementary inequality as in §5, with $r=c/2$. On $U$ the signed integral is $D_X(0)+N_X^+-N_X^-$. The complement contributes at least $-0.974207096998$ in the iterated lower limit by the layer bound. Including the constant term $1$ gives (6).

For $c=0.05$, failure at zero along a sequence would require

$$
 \liminf_*\big(N_X^--N_X^+-20E'_X\big)>0.0007929
$$

along that sequence. This is a necessary condition. It does not bound the independent tail $N_5$ from above.

The finite algebra appears in [DyadicChecks.lean](DyadicChecks.lean) under the prefix `cb_`. The [rational checks](check_clipping.py) include the periodic product and decimal margins.
