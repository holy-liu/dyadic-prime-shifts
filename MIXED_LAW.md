# One actual prime and a divisor cutoff beyond the square root

The [pure divisor law](TRUNCATED_LAW.md) gives the limiting band moments without primes. We now obtain the **mixed** moments with a genuine prime for every fixed cutoff exponent below $6/11$. The argument uses the arithmetic support of the prime vector and the [restriction of a centered multiplier](SIFTED_MULTIPLIER.md). It does not require a pointwise asymptotic for the mixed count at an individual nonzero displacement.

## 1. Mixed limit law

Write $I=[X,2X)$, $Y=\log X$, $\ell=1+\log Y$. Fix $0<c<6/11$ and take
$$
     a=Y\mathbf1_{I\cap\mathbb P},\quad
     Z=\mathbf1_I(L_{X^c}-L_{Q_0}),\quad
     Q_0=\exp(Y^{1/3}),\quad g=a-Z ,
$$
where $L_D(n)=\sum_{d\mid n}\mu(d)(\log(D/d))_+$. On complex sequences take $\langle v,w\rangle=(XY)^{-1}\sum_n v(n)\overline{w(n)}$ and write $v_h(n)=v(n+h)$. Use $\Xi_X$ and Fourier conventions from [the restriction lemma](SIFTED_MULTIPLIER.md#1-statement), and let $\gamma$ be the law of two independent standard complex Gaussians, each of density $\pi^{-1}e^{-|z|^2}$. For a continuous polynomially bounded function $\psi$ on $\mathbb C^2$ let $\Psi_X$ be the multiplier by $\psi(\Xi_X)$. One can also take a sequence of tests converging locally uniformly with a common polynomial bound, with limit $\psi$.

Let $\mathcal S_X=S_X\cup\{0\}$ with $S_X$ any [admissible nonzero shifts](CLIPPING.md#1-notation), so $|S_X|=o(Y/\ell)$, $|h|\le2\sqrt X$. Then
$$
 \boxed{\displaystyle
  \sum_{h\in\mathcal S_X}
   \left|\langle\Psi_X v,w_h\rangle-\mathbf1_{h=0}c\int\psi\,d\gamma\right|^2
            =o(1),\qquad (v,w)=(Z,Z),(Z,a),(a,Z).}                  \tag{1}
$$
For the translates of the residual the Gram matrix satisfies
$$
        \big(\langle g_h,g_k\rangle\big)_{h,k\in\mathcal S_X}
                    =(1-c)\mathrm{Id}+o(1)                          \tag{2}
$$
in operator norm. In particular $\|g\|^2\to 1-c$. Also $\widehat Z(k/W+v/X)=o(X)$ for fixed $W$, uniformly for integers $k$ and bounded real $v$.

To read (1) in measure form write $d\nu_v=|\widehat v|^2d\xi/(XY)$. By subtraction,
$$
   \int_{\mathbb T}\psi(\Xi_X)\,d(\nu_a-\nu_g)
                       \ \longrightarrow\ c\int\psi\,d\gamma .      \tag{3}
$$
The analogous translated coefficients have vanishing squared sum on $S_X$. The difference of the measures need not be positive for finite $X$. These statements for fixed $c$ give [new bounds for both sides of the negative-tail comparison](SIX_MARGINS.md).

## 2. Gram estimates without a multiplier

For a vector $v$ put $A_v b=\sum_{h\in\mathcal S_X}b_h v_h$. The pure Gram matrices for $a$ and $Z$ are respectively $\mathrm{Id}+o(1)$ and $c\,\mathrm{Id}+o(1)$ in operator norm. For $a$ use the prime number theorem and the [upper sieve](DELETION.md#2-elementary-bounds-on-the-removed-data), giving $O(\ell/Y)$ per nonzero entry off the diagonal. For $Z$ use [the divisor law on the full interval](RESIDUE_LAW.md#1-result). Also $\langle a,Z\rangle\to c$ since the divisor weight is constant on primes in $I$.

We have $A_a^* A_Z=c\,\mathrm{Id}+o(1)$ in operator norm. For the upper cutoff use the [smoothing argument against primes](MIXED_ENERGY.md#4-smoothing-against-a-prime) inside $(0,6/11)$. More explicitly, smooth only $X^c$ over an interval of exponents of length $\epsilon$ to its right. The off-diagonal pairings of this smoothed upper weight with primes are $O_\epsilon(\ell/Y)$ by the two-site sieve there. The operator for the difference from the unsmoothed upper weight has norm $O(\sqrt\epsilon)+o(1)$ by Graham's estimate on its diagonal and the uniform power saving and period cancellation off the diagonal. Indeed each cutoff difference is a difference of two $Z$ weights, with exponents in a compact subset of $(0,6/11)$. The lower cutoff $Q_0$ has off-diagonal pairings with primes $O(\ell/Y)$ by the short calculation in §4. The absolute row and column sums off the diagonal of the smoothed pairing matrix are therefore $o_\epsilon(1)$. Let $\epsilon\downarrow0$ last. This proves the claim, (2), and (1) for constants. All these bounds hold for the reversed shifts too.

## 3. Proof of the mixed law

For a polynomial $p$, write $\Psi_X=R_X+p_{0,X}\mathrm{Id}$, where $p_{0,X}$ is the Haar mean of $p(\Xi_X)$. It converges to $\int p\,d\gamma$ by the [signed-power count](CLIPPING.md#3-removing-the-gaussian-contribution-at-many-shifts). For the centered multiplier, duality reduces the mixed estimate to
$$
           \left\langle\sum_{h\in\mathcal S_X} b_h (R_X Z)_{-h},a\right\rangle
                                            =o(1)
$$
uniformly on the coefficient unit ball. For fixed $z$ every prime in $I$ is coprime to $W=\prod_{p\le z}p$ once $X$ is large enough. Thus one may insert $\Pi_W$ on the first argument, use $\|a\|\to1$, and apply [the restriction lemma (1)](SIFTED_MULTIPLIER.md#1-statement), first letting $X\to\infty$ then $z\to\infty$. This proves the case $(Z,a)$. For $(a,Z)$ use the adjoint multiplier, conjugation and reversal of the shifts. The case $(Z,Z)$ follows in the same way since $\|(\mathrm{Id}-\Pi_W)Z\|=o_W(1)$ by the first line of [the class law](RESIDUE_LAW.md#1-result). The unprojected vector against it has bounded norm by (2) of the restriction lemma and the pure divisor correlations.

For general $\psi$ approximate it by a polynomial in $L^2(\gamma)$. Such polynomials are dense by the Gaussian exponential moments. For instance, a function orthogonal to them has zero Fourier transform after multiplication by the Gaussian density, by expanding the exponentials. Apply the approximation error to $Z$. Its squared norm tends to $c$ times the squared Gaussian error by the pure law, since all fixed moments converge and the higher even moments control polynomial tails. For clarity, the [proof for pure moments](TRUNCATED_LAW.md#1-joint-law) works with the [larger cutoff](SIX_ELEVENTHS.md#4-two-consequences). Taking inner products with the family of translates of $a$ or $Z$ costs only a bounded operator norm by §2. In the reversed mixed term use the adjoint as above. This proves (1), including varying tests.

Finally at a fixed reduced rational $k/W$ of denominator $q$, the mean of $e(-nk/W)$ over multiples of $d$ is zero unless $q\mid d$. On $I$ the rounding cost per divisor, also with a bounded modulation $e(-nv/X)$, is $O_{W,v}(1)$ by partial summation. For $L_D$ the main term uses
$$
          \sum_{\substack{d\le D\\q\mid d}}\frac{\mu(d)}d\log(D/d)
                                 =\frac{\mu(q)}{\varphi(q)}+o_W(1).
$$
For nonsquarefree $q$ both sides vanish. Otherwise put $d=qr$, restrict $(r,q)=1$ and use the prime number theorem for Möbius with the finite Euler factors removed. Equivalently convolve the ordinary logarithmic sum with $\prod_{p\mid q}(1-p^{-1-s})^{-1}$, absolutely convergent at $s=0$. Both cutoffs tend to infinity and the total rounding error is $O_W(X^cY)=o(X)$. The main terms cancel, proving the rational arc assertion.

## 4. An arithmetic form with an actual prime

Put $\mathcal D=\{\pm(2^j-2^i):i\in A,\ j\in B\}$, $D=|\mathcal D|$. The cross multiplier from [Clipping](CLIPPING.md#1-notation) is
$$
                   t=\frac YD\sum_{d\in\mathcal D}e(d\xi).
$$
For nonzero $k$ let $\mathfrak S(k)$ be [the even local product](LOW_ARCS.md#1-separating-two-ranges) $B(k)$ when $k$ is even and zero otherwise. Set
$$
        A_c(k)=\frac Y{2X}\sum_{\substack{p\in I\cap\mathbb P\\p+k\in I}}
                                     L_{X^c}(p+k).
$$
Then for every admissible $\mathcal S_X$ including zero,
$$
 \boxed{\displaystyle
   \sum_{h\in\mathcal S_X}\left|
      \frac1D\sum_{\substack{d\in\mathcal D\\d+h\ne0}}
           \big(A_c(d+h)-\mathfrak S(d+h)\big)\right|^2=o(1).}       \tag{4}
$$
In particular at $h=0$ the mean of the actual-prime and divisor counts tends to the same local prediction as at the half-level cutoff. The signed mean in (4) is taken **before** squaring. This does not give a vanishing mean of the individual squared errors on $\mathcal D$.

Here are details of the short cutoff used in §2 and (4). For $0<|k|\le4\sqrt X$, replace $X^c$ in $A_c$ by $Q_0$. Expanding the divisor gives only unit progression classes since every prime in $I$ exceeds $Q_0$. By [maximal Bombieri–Vinogradov, Theorem B](https://arxiv.org/pdf/1803.01689#page=3) and partial summation, the short count equals
$$
       \frac{Y}{2X}\int_{I\cap(I-k)}\frac{dx}{\log x}
             \sum_{\substack{r\le Q_0\\(r,k)=1}}
                 \frac{\mu(r)}{\varphi(r)}\log(Q_0/r)
        +O_A(Y^{-A}).
$$
The sum is $2\mathfrak S(k)+O_A(Y^{-A})$. To see the uniformity, use the [one-variable quotient in (5)](MOVING_DEFECT.md#3-the-one-coordinate-restriction) with Euler factors $(1-\mathbf1_{p\nmid k}p^{-s}/(p-1))/(1-p^{-1-s})$. Its absolute coefficient sum at $\Re s=-1/12$ is $\ll\exp(O(Y^{1/12}))$ by summing $p^{-11/12}$ at the $O(Y)$ prime factors of $k$ and a convergent series elsewhere. Therefore coefficients above $Q_0^{1/2}$ cost less than every inverse power of $Y$. At $s=0$ the absolute sum is $\ll\ell^{O(1)}$, so the prime number theorem for the remaining ordinary Möbius logarithmic sum proves the claim. At odd $k$ the factor at 2 vanishes. Thus the short count is $\mathfrak S(k)+O(\ell/Y)$, uniformly. In the normalization of §2 one multiplies the short count by $2/Y$.

Now take the polynomial giving $t$ in (1). Its Gaussian mean is zero and the coefficients in the normalized phase coordinates are bounded and convergent. The inner product at $-h$ with the prime vector is twice the average of the differences of the upper and short counts over $d+h$. If $d+h=0$ its contribution to the average is $O(Y/D)=O(1/Y)$ by the prime number theorem. This and the short-count error have vanishing array norm. This proves (4).
