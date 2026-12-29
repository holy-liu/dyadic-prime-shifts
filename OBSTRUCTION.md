# A limitation of the clipped shift test

Here we construct positive measures with nonnegative Fourier coefficients and explicit small-prime factors. Their normalized laws approach Haar probability in total variation, all the permitted nonzero clipped energies tend to zero, yet the negative integral is large **inside the shrinking central region**. The construction uses an average of nonnegative trigonometric products. It supplies no prime set and no counterexample to the fixed-split question.

## 1. Statement

Use the [independent phases and normalizations](CLIPPING.md#1-notation), replacing $\mu_F$ by the positive measure $\mu$ constructed below. Put $m=(|a|^2+|d|^2)/2$, $H=\log Y$. As $X\to\infty$ it has the following properties.

* $(2/Y)\mu$ tends to Haar probability in total variation. All Fourier coefficients are real and nonnegative, and odd coefficients vanish.
* At nonzero even displacements the coefficients have explicit periodic factors. Uniformly, the multiplier of the periodic factor tends to zero on cross-band differences, to two on same-band differences, and to one everywhere else. In particular $P=\int u\,d\mu=o(1)$.
* For any set of at most $Y^2/H^3$ distinct nonzero shifts, $E_X=o(1)$ uniformly. Also $C_X(0)=o(1)$.
* For each fixed $A\ge5$,

$$
 \liminf_{X\to\infty}
 \int_{\{A/Y<-u,\ m<H^3/Y\}}(-u-A/Y)\,d\mu\ \ge 1. \tag{1}
$$

Thus the corrected expression in the question has lower limit at least one in this model. The excess in (1) can be placed above any fixed multiple of $1/Y$, yet below the moving cutoff. This feature is invisible to bounded tests of the normalized law.

## 2. Local factors

Let $W$ be the largest primorial at most $\log H$, for sufficiently large $X$. Write $R=W/\varphi(W)$ and define

$$
 B_W(h)=\tfrac12\prod_{p\mid W}
        \frac{p(p-2+\mathbf1_{p\mid h})}{(p-1)^2}.
$$

Let $\tau$ be the probability on $k/W$ with weights

$$
 \frac{1}{W\varphi(W)}
 \left|\sum_{a\bmod W,\ (a,W)=1}e(ka/W)\right|^2.
$$

Orthogonality and the Chinese remainder theorem give $\widehat\tau(h)=2B_W(h)/R$. In particular this is zero for odd $h$ and lies in $[0,1]$ for all $h$. For any fixed even $h\ne0$ these factors $B_W(h)$ eventually include each fixed odd prime. They are truncated factors, with no uniform approximation claimed for the omitted primes.

For each point $\alpha$ in the support of $\tau$, the sequence $e(2^i\alpha)$ for $i\ge1$ is periodic with period at most $W$. The two band averages differ from its period mean by $O(W/L)$. Therefore

$$
 \beta_X=\frac R2\int u\,d\tau\ge 1-O(RW/L).
$$

Indeed the period-mean products are nonnegative, and the points $0,1/2$ each have weight $1/R$ and phase product one.

## 3. A balanced product

Put $v=H^2/Y$ and use signs $\sigma_i=1$ for $i\le K$, $-1$ otherwise. Define

$$
 p_v(\xi)=\int_0^1\prod_{i=1}^L
 \big(1+2\sqrt v\,\sigma_i\cos(2\pi(2^i\xi-w))\big)\,dw .
$$

Each factor is nonnegative for large $X$. Integrating in $w$ selects equal numbers of plus and minus digits. Distinct powers of two have no nonempty signed sum equal to zero when each is used at most once. Thus $p_v$ has integral one.

For $h\ne0$ define $s(h)=\sigma_i\sigma_j$ if $h=2^i-2^j$ for distinct indices in $[1,L]$, and zero otherwise. The pair is unique. For $v\le1/8$,

$$
 |\widehat p_v(h)-v s(h)|\le32v^2. \tag{2}
$$

To see this, each sum of $2k$ distinct signed powers giving $h$ is determined by its signs in order of increasing exponent. The first exponent must be the 2-adic valuation of $h$. Subtract the signed power and repeat with the remaining target. Hence there are at most $4^k$ choices. The term $k=1$ gives $v s(h)$, and the remaining absolute sum is bounded by $(4v)^2/(1-4v)$.

Now take

$$
 \epsilon=\frac{R}{Yv(1+32v)},\qquad
 d\rho=d\tau*(p_v\,d\xi),\qquad
 d\mu=\frac Y2\big((1-\epsilon)d\xi+\epsilon\,d\rho\big)
            +\frac R2\,d\tau .
$$

We have $\epsilon\le R/H^2=o(1)$ and $R/Y=o(1)$, giving the total variation assertion. For each nonzero $h$,

$$
 \widehat\mu(h)=B_W(h)\left(1+
             \frac{\widehat p_v(h)}{v(1+32v)}\right). \tag{3}
$$

The factor in parentheses is nonnegative by (2) and differs from $1+s(h)$ by at most $64v$. In particular $0\le P\le32Rv=o(1)$. Here we used $0\le B_W(h)\le R/2$. The Haar term has zero integral against $u$.

## 4. Locating the negative mass

Write $\mu_1=(Y\epsilon/2)\rho$. By §2 and (3),

$$
 \int u\,d\mu_1=P-\beta_X\le -1+o(1).
$$

We claim $\int m^2d\rho\ll Y^{-2}+v/Y+v^2$. In the expansion of $m^2$ the coefficients are nonnegative and sum to one. Each tuple of four powers has weight $O(Y^{-4})$. At zero the count is $O(Y^2)$. At any fixed nonzero difference of two powers the count is $O(Y)$ by [the signed-power count](DELETION.md#3-counting-signed-powers), and there are at most $L^2$ such differences. On this family (2) costs $O(v)$ and all remaining frequencies cost $O(v^2)$. This proves the claim.

Since $|u|\le m$, we have

$$
 \int_{m\ge H^3/Y}|u|\,d\mu_1
 \le\frac{Y^2\epsilon}{2H^3}\int m^2\,d\rho
 \ll R/H=o(1).
$$

On the complementary region replacing $-u$ by $(-u-A/Y)_+$ loses at most $A\epsilon/2=o(1)$ in the integral against $\mu_1$. The other components are nonnegative measures. This proves (1). The Haar component itself has negligible first moment on $m\ge H^3/Y$ by the zero count above. The periodic component has negative first moment there at most $O(RW/L)$ by §2.

## 5. Why many nonzero shifts still miss it

Let $f=[Yu]_5$. For a set $S$ as in §1 and $G=\sum_{h\in S}c_h e(h\xi)$ with $\sum|c_h|^2=1$, the contribution of the periodic component to $\left|\int Gf\,d\mu/Y\right|$ is at most $5R\sqrt{|S|}/(2Y)=o(1)$.

For the Haar component approximate $f$ by a fixed polynomial in $Yu$ in Haar $L^2$ as in [Deletion, §3](DELETION.md#3-counting-signed-powers). At each nonzero frequency its coefficient is $O_p(1/Y)$ by the even signed-power count. Summing in Euclidean norm costs at most $O_p(H^{-3/2})$. Bessel's inequality controls the approximation error. At zero the Haar mean tends to zero by symmetry of the limiting Laplace distribution.

For the component $\mu_1$ we use a sharper Gram estimate than the maximum absolute coefficient bound. Set $G_0=\sum|c_h|e(h\xi)$ and $D(\xi)=\sum_{i=1}^L e(2^i\xi)$. By (2), $\widehat\tau\in[0,1]$ and uniqueness of nonzero differences,

$$
 \int|G|^2d\rho\le
  1+v\int |G_0|^2 |D|^2d\xi+32v^2|S| . \tag{4}
$$

The middle integral without $v$ is $O(L\log(2+|S|))$. Here is a short proof. For $|s|\le1/2$ and $|x|\le1$ one has $\exp(sx)\le(1+sx)\exp(s^2)$, by the logarithm series. For any of the four signed real and imaginary parts of $D$, multiply these bounds and integrate. The product of the linear factors has integral one by the signed-digit observation of §3. Thus each exponential moment is at most $\exp(Ls^2)$. Taking $s=t/(2\sqrt2 L)$ for $0<t\le L$ gives

$$
 |\{\xi:|D(\xi)|>t\}|\le 4\exp(-t^2/(8L)).
$$

Integrate this tail for $|D|^2$ with the density $|G_0|^2$ of mass one and supremum at most $|S|$, using the smaller of one and $4|S|\exp(-t^2/(8L))$.

By Cauchy–Schwarz the squared contribution of $\mu_1$ is at most

$$
 \tfrac{25}{4}\epsilon^2
 \big(1+O(vLH)+32v^2|S|\big)\ll R^2/H=o(1),
$$

since $R\le\log H$. Its contribution at zero is at most $5\epsilon/2$. Duality now proves the asserted uniform energy bound.

## 6. Finite interval version

One can remove the atoms and impose the exact Fourier support of data from an interval of length $X$. Convolve $\mu$ with the probability density

$$
 K_X(\xi)=X^{-1}\left|\sum_{j=0}^{X-1}e(j\xi)\right|^2.
$$

This multiplies (3) by $(1-|h|/X)_+$. Hence all the sign constraints survive and the stated asymptotics of the three multipliers hold uniformly for $0<|h|\le4\sqrt X$. The new density is a nonnegative trigonometric polynomial of degree at most $X-1$. Convolution preserves Haar and contracts total variation.

For clarity, $m,u$ have Lipschitz constants $O(\sqrt X)$, while $f$ has Lipschitz constant $O(Y\sqrt X)$. The first circular distance moment of $K_X$ is $O(\log X/X)$ by the geometric sum bound $K_X(\xi)\ll\min(X,1/(X\|\xi\|^2))$, where $\|\xi\|$ denotes distance to the nearest integer. Thus the $u$ and $m^2$ integrals of each component change by $O(Y^2/\sqrt X)$. This error remains negligible after multiplication by $Y/H^3$. The proof of (1) using $\mu_1$ therefore survives without any continuity assumption at the boundary of the integration region.

At each $h$, move $f$ across the convolution at an additive cost $O(Y^2/\sqrt X)$ in the normalized clipped coefficient. The resulting coefficient is the old one times $(1-|h|/X)_+$. The error tends to zero even in Euclidean norm over $Y^2/H^3$ shifts.

## 7. A version with the full local product

For the original admissible shift sets, the construction can meet a stronger arithmetic test. Change just two parameters. Take $W$ to be the product of **all** primes at most $Y^2$ and $v=H^{3/2}/Y$. Continue to set $\epsilon=R/(Yv(1+32v))$. Now $R=O(H)$ by Mertens' estimate, so $\epsilon=O(H^{-1/2})$. We use the finite interval version in §6. For all even $0<|h|<X$, it gives

$$
 \widehat\mu_{\rm fin}(h)=(1-|h|/X)\,B_\infty(h)
 \left(1+s(h)+O(H^{3/2}/Y)\right),\qquad
 B_\infty(h)=\prod_{p>2}\frac{p(p-2+\mathbf1_{p\mid h})}{(p-1)^2}.
 \tag{5}
$$

The error is uniform. Indeed $B_W/B_\infty=1+O(1/Y)$, since the omitted primes dividing $h$ number $O(Y)$ and the other omitted primes have reciprocal-square sum $O(1/Y^2)$. Thus outside **all** differences of two powers the model has the usual local prime-pair product including the interval-length factor, with a relative error tending to zero at the displayed rate. Equation (5) is a model identity. No such estimate is asserted for primes.

The periodicity argument using $W/L$ in §2 no longer applies. Instead let $W_0$ be the fixed product of primes through $50000$. For every even $h$ we have

$$
 B_W(h)\ge B_{W_0}(h)\prod_{n>50000}(1-(n-1)^{-2})
 =B_{W_0}(h)\,(1-1/50000).
$$

Averaging at the cross differences and using the [periodic lower bound](INPUTS.md#i2-the-periodic-contribution) gives $\liminf\beta_X>1.27844$. The product estimate (2) is unchanged. We still have $P=O(Rv)=o(1)$ before convolution, and the estimate in §4 for the part of the first moment of $\mu_1$ above the moving cutoff now costs $O(\epsilon Y^2v^2/H^3)=O(H^{-1/2})$. Consequently the lower bound in (1) improves to $1.27844$ for this variant.

For $|S|\le Y/H$ the elementary Gram estimate $\int|G|^2d\rho\le1+O(v|S|)$ suffices in §5. Multiplication by $\epsilon^2$ gives $O(H^{-1/2})$. The Haar and periodic parts, and the convolution error, again give $o(1)$ in the squared norm. In particular the entire range of shifts in [the clipping criterion](CLIPPING.md#1-notation) is covered. We do not claim the larger shift range of §1 or the smallness of the negative periodic tail for this variant.

**Effect on the alternative test.** Define $Q_X(r)$ as in [the all-differences criterion](ALL_DIFFERENCES.md#5-a-nearly-optimal-nonnegative-correction) using these model coefficients. For each fixed $r>1$,

$$
 \liminf_X Q_X(r)\ge1.27844.
$$

Indeed, (5) and the order estimate in [Deletion, §2](DELETION.md#2-elementary-bounds-on-the-removed-data) bound the norm of the deleted Fourier data, so the same orthogonal projection argument costs $o(1)$. The Haar component of the total integral supplies the entire limiting diagonal since $\epsilon\to0$ and $R/Y\to0$. The contribution of the convolved $\mu_1$ is bounded below by its negative signed first moment because $H_r(t,s)\ge-t$. The remaining component is nonnegative. This proves the claim.

In particular a uniform relative error of order $(\log\log X)^{3/2}/\log X$ outside the omitted differences, taken alone with spectral positivity, cannot deliver the desired upper bound. The weighted cancellation in that test is essential.

## 8. Scope

Even the finite interval version has no specified arithmetic support in physical space. In particular (3) controls the signs of pair coefficients without enforcing higher joint incidence constraints on a common set of integers. The construction rules out an inference from the properties in §1 alone. It leaves open the use of additional information about primes.

[Integer checks](check_deletion.py) enumerate the balanced products at small lengths. [Lean checks](TranslationChecks.lean) cover scalar bounds used above.
