# The logarithmic divisor weights on fixed residue classes

The estimates here concern the weights in the [two-divisor law](TRUNCATED_LAW.md) restricted to classes modulo an arbitrary **fixed** primorial. They will allow us to test a prime against a polynomial in the two band sums applied to one of those weights. Each modulus is kept fixed while taking the limit in $X$.

## 1. Result

Let $Y=\log X$, $I=[X,2X)$ and $Q_0=\exp(Y^{1/3})$. With the Möbius function $\mu$, set
$$
     L_R(n)=\sum_{d\mid n}\mu(d)(\log(R/d))_+,\qquad
     Z_c=\mathbf1_I(L_{X^c}-L_{Q_0}).
$$
Let $W$ be a fixed squarefree positive integer. For fixed $0<c,c'<6/11$ and any class $r\bmod W$,
$$
 \boxed{\begin{aligned}
   \frac1{XY}\sum_{n\equiv r\bmod W} Z_c(n)Z_{c'}(n)
     &=\mathbf1_{(r,W)=1}\frac{\min(c,c')}{\varphi(W)}+o_W(1),\\
   \frac1{XY}\sum_{n\equiv r\bmod W} Z_c(n)Z_{c'}(n+h)
     &\ll_{A,W,c,c'}Y^{-A}
                  \qquad(0<|h|\le X^{6/11}).
 \end{aligned}}                                                       \tag{1}
$$
Here $A>0$ is arbitrary. The two lines have quite different error requirements. The second is uniform in the shift. Both estimates hold also for the alternate parameter range $c,c'<13/24$ and $0<|h|\le X^{2/3}$, using the [first cutoff calculation](DIVISOR_REGION.md) in place of [the grouped one](SIX_ELEVENTHS.md).

## 2. Distinct positions

We detail the extra congruence in the proof of the power saving. Work first with two sharp divisor cutoffs, as in [the two-cutoff theorem](SIX_ELEVENTHS.md#1-result). Since the divisors are squarefree, write them as $d_0d,e_0e$ with $d_0,e_0\mid W$ and $(de,W)=1$. On the specified class only $d_0\mid r,e_0\mid r+h$ contribute. Fix these parts and take the two cutoffs on the remaining $d,e$ after division by $d_0,e_0$.

For a contributing pair put $g=(d,e)\mid h$, $d=gz,e=gq$, and $n=gzj$. If the positions must be interchanged to put the longer modulus first, translate the interval and change $r,h$ accordingly. Now
$$
     j\equiv-(h/g)\bar z\bmod q,\qquad
     j\equiv r\,\overline{gz}\bmod W .
$$
The zero mode of Poisson summation gives the expected density $1/(W[d,e])$. At frequency $k$ the exponential, up to simultaneous reversal of signs, is
$$
       e_q\big(-k(h/g)\overline{Wz}\big)\,
       e_W\big(kr\,\overline{gzq}\big) .                              \tag{2}
$$
Here $e_b(x)=\exp(2\pi i x/b)$ and the inverses use the indicated modulus. The factor $W$ in the length of the progression or the frequency range is fixed. The second exponential in (2) separates by splitting residues modulo $W$ of $k,q$ and the factors of $z$.

In the free-variable case the extra residue restriction can be implemented in the following way. After inclusion-exclusion of fixed coprimalities, take the free variable along a progression of step $W$ (times the rescaling divisor). When the rescaling divisor meets $q$ there are no admissible terms. Otherwise the affine argument has invertible slope modulo $q$. Complete that progression in its parameter. The complete sum at zero additive frequency is again a Ramanujan sum, and each nonzero additive frequency gives a Kloosterman sum of the same size as in [the free-variable bound](DIVISOR_REGION.md#3-splitting-the-larger-modulus), by the invertible affine change of variable. Hence the same estimate holds with constants depending on $W$.

In a product $z=lm$ absorb $W$ into $l$, whose coefficient is now supported on multiples of $W$. The original $l\bmod W$ restriction is imposed on $l$ before this change. The extra restriction on $q$ is absorbed in its coefficient. The lengths change by at most a fixed factor. The short factor is unchanged and still coprime to $h$ when this is needed for [the grouped estimate](GROUPED_FREQUENCIES.md#1-bound). The same choices of exponent gaps thus work in every box. This proves the power saving relative to the period main term on the class.

By partial summation insert the two logarithmic weights. After fixing $d_0,e_0$, the main term uses the [two-variable Euler product](TRUNCATED_LAW.md#2-the-local-factor) with primes of $W$ omitted and the cutoffs divided by $d_0,e_0$. In the series with $1/\zeta(1+z)$ and $1/\zeta(1+z')$ extracted as there, the omitted primes give instead the finite factors $(1-p^{-1-z})^{-1}(1-p^{-1-z'})^{-1}$. All absolute moment estimates remain valid with $W$-dependent constants. The inner sums at each choice of upper or lower logarithmic cutoff tend to the same value with arbitrary logarithmic savings. Indeed the smaller cutoff after division is at least $Q_0/W$. Subtraction cancels these common values before summing over $d_0,e_0$. This proves the second line of (1).

## 3. Equal positions

We include a proof of equidistribution for the diagonal because the product of the two cutoffs can exceed $X$. The first line of (1) summed over all residue classes follows from [Graham's estimate](WINDOW.md#3-orthogonality-at-zero). The $Q_0$ terms can be dropped on the diagonal at $o(1)$ cost by Cauchy–Schwarz.

First take a fixed smooth compactly supported function $\phi$ and the divisor sum
$$
          W_\phi(n)=\sum_{d\mid n}\mu(d)\phi(\log_X d).
$$
We show that the mass $(Y/X)\sum_I |W_\phi|^2$ is equidistributed on the unit classes up to $o_W(1)$, with $o_W(1)$ mass outside them. For $H_v(n)=\prod_{p\mid n}(1-\exp(i v\log_X p))$ one has
$$
 \begin{aligned}
       \frac YX\sum_I |H_v(n)|^2&\ll (1+|v|)^C,\\
       \limsup_X\frac YX\sum_{\substack{n\in I\\P^-(n)\le X^\eta}} |H_v(n)|^2
                 &\ll_v\eta
                 \quad\text{for fixed }v\text{ and small }\eta>0.
 \end{aligned}                                                        \tag{3}
$$
These are the single-position sieve estimates of [the compactness argument](MOVING_DEFECT.md#2-compactness-uniformly-in-the-shift) applied to the **square**. Explicitly take $Z=X^{1/(1000(1+|v|))}$. At each small prime the survival factor at zero is at most $|v|^2(\log_X p)^2\le |v|\log_X p$, so the product upper bound is $O((1+\log Z)^{-1})$. At large primes the individual cost is at most four. If there are $k$ of them, the product of the smallest $\lfloor k/5\rfloor$ is below $X^{1/2}$, so one can pay for $4^k$ by the divisor sum with coefficients $4^5\cdot1024^{\omega(d)}$ on squarefree $d\le X^{1/2}$ with all primes at least $Z$. Progressions of step $d$ leave at least order $X^{1/2}$ positions. The Euler cost is $\ll(1+|v|)^{1024}$ by Mertens. To remove a specified $p\le X^\eta<Z$ from the sieve and require $p\mid n$ costs $O_v((\log_X p)/p)$ in the normalized sum. This gives (3).

Fourier inversion of $\phi$ and the norm triangle inequality now remove all integers with a prime factor $\le X^\eta$ at a cost tending to zero as $\eta\downarrow0$ after $X\to\infty$. One may first truncate the Fourier integral by the first line of (3), then use its second line. For fixed $\eta$, integers left with repeated factors have negligible mass by the divisor bound and the estimate $O(X^{1-\eta}+\sqrt X)$ for their number.

On the remaining products of $k$ distinct primes above $X^\eta$ the function $W_\phi$ is a bounded smooth symmetric function of their logarithmic coordinates, with $k\le 2/\eta$. Sum over ordered prime factors divided by $k!$. For a fixed product $m$ of the first $k-1$ primes, apply the prime number theorem in fixed progressions modulo $W$ to the last prime in its interval in $[X^\eta,2X/m]$, with partial summation. The difference from $1/\varphi(W)$ of the unrestricted total on this interval costs $O_{A,\phi,\eta,W}(X/(mY^A))$ for arbitrary $A$. Allowing repeated factors in this calculation has the negligible cost already noted. The sum of $1/m$ over ordered tuples is bounded for fixed $\eta$ by the prime reciprocal sum on $[X^\eta,2X]$. This proves the assertion for $W_\phi$.

Finally, $Y^{-1} L_{X^c}$ uses the function $(c-x)_+$ on $0\le x\le\log_X(2X)$. Smooth it by averaging the cutoff exponent over $(c,c+\epsilon)$, and cut off smoothly outside a neighborhood of $[0,1]$. By Graham's estimate the cost in the norm with squared normalization $Y/X$ is $O(\sqrt\epsilon)+o(1)$, also on any residue class. Let $\epsilon\downarrow0$ after $X\to\infty$ and polarize (or use the same proof for a sum of two tests). This proves the first line of (1).
