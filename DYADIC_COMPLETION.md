# A distribution bound for two divisor sums at a dyadic difference

This note supplies the two-group estimate used in [the sieve for centers](CENTER_SIEVE.md). Its proof uses the factor $2^{\min(i,j)}$ of the shift. The other factor will have to be small. This restriction is acceptable for a second moment after splitting a band into shorter pieces.

## 1. Statement and first completion

Let $\theta=7/32$ and take
$$
 \begin{aligned}
 0.54\le z\le0.616,\quad 2z-1+0.00005\le t\le T(z)&=0.2321+0.638(0.616-z),\\
 A&=0.173+0.38(z-0.616).
 \end{aligned}
$$
The four inequalities we will use are
$$
 \begin{aligned}
 2z+3t+\theta(1/2-A)&<2,\\
 2z+2t+\theta(3+t-4z)+(1-\theta)A&<2,\\
 2z+2t+\theta&<2,\\
 2z+3t+\theta(3-2t-4z)&<2 .
 \end{aligned}                                                       \tag{1}
$$
They are increasing on the left in $t$ and affine along $t=T(z)$. Both endpoints are checked in the function levels in [the calculation](check_marked_center.py).

Let $k=\pm K k_0$ with $K$ a power of two, $1\le K\le X^{1/2}$ and $1\le k_0\le X^\delta$. For a fixed smooth compactly supported $\psi$ on the positive axis and sequences bounded by $X^{o(1)}$, put $z_d=\sum_{uv=d}\alpha_u\beta_v$ with $u\le X^t$, $v\le X^{z-t}$, and take $\gamma_c$ supported on $c\le X^z$. There are sufficiently small fixed $\delta,\eta>0$ for which, uniformly in even $D\le X^\eta$ and $a_0\bmod D$,
$$
 \sum_{(d,c)=1,\ (dc,D)=1} z_d\gamma_c
 \left(\sum_{\substack{n\equiv a_0\bmod D\\d\mid n,\ c\mid n+k}}\psi(n/X)
        -\frac{X\widehat\psi(0)}{Ddc}\right)
                 \ll X^{1-3\eta}.                                   \tag{2}
$$
Finite linear combinations with coefficient absolute sum $X^{o(1)}$ are allowed after shrinking the exponents. All size comparisons below have fixed slack where a saving is needed. In the exponent calculation we suppress losses $O(\delta+\eta+\kappa+\epsilon)$ from the short factor, modulus, smooth cutoffs and spectral bounds. These parameters are chosen sufficiently small at the end. Write $e(x)=\exp(2\pi i x)$.

Poisson summation gives the nonzero frequencies
$$
 \frac X{Ddc}\sum_{j\ne0}\widehat\psi(jX/(Ddc))
                  e(-kj\overline{dD}/c)e(ja_0\overline{dc}/D).
$$
An overline inside a rational phase means modular inverse at the indicated denominator. Fix the three variable classes modulo $D$ and put $l=(D/2)v$, filling missing indices with zeros. On dyadic blocks call the first divisor variable $d_1$ instead of $u$, with lengths $U,F,C,H$ for $d_1,l,c,|j|$. Denote the corresponding exponents to base $X$ by $u,f,w,h$. Separate the signs of $j$. By decay it suffices to take $H\ll X^\kappa UFC/X$. Up to the suppressed losses,
$$
 0\le u\le t,\quad 0\le f\le z-t,\quad 0\le w\le z,\quad
 0\le h\le h_0=u+f+w-1 .
$$
In particular $h<u$, $f<w$, $2h<w$ with fixed gaps. Use $f+w\le2z-t$, $w\ge1-z$, $f\le1-z-0.00005$ and $3z<2$.

After removing $X/(UFC)$ we need a power saving over $UFC$ in
$$
 \sum_{l,c:(2l,c)=1}\beta'_l\gamma'_c
    \sum_{d_1,j:(d_1,c)=1}\alpha'_{d_1}\Phi(j/H)e(\alpha j)
                      e(kj\overline{2d_1l}/c).                        \tag{3}
$$
Here $d_1$ is odd. Use smooth partitions and Fourier inversion on the normalized variables for the Poisson weight, with a fixed smooth positive-argument cutoff $\Phi$ on $j/H$. The normalized derivatives are bounded by rapid decay. The Fourier frequencies above $X^\epsilon$ are negligible to arbitrary powers, and $\alpha$ differs from a rational of denominator dividing $D$ by $O(X^\epsilon/H)$. The other three phases enter the individual coefficients.

## 2. Second completion and the level

Apply Cauchy to the outer two variables. This costs $O(FC X^{o(1)})$ before taking the square root. In the remaining sum of squares majorize the two ranges by nonnegative smooth weights **before** opening, retaining $(2l,c)=1$. Set
$$
 r=2d_1d_2\asymp R=U^2,\qquad n=k_0(j_1d_2-j_2d_1).
$$
At $n=0$ equality of the two products gives $O(UH X^{o(1)})$ choices by the divisor bound. This costs $O(UHFC X^{o(1)})$, sufficient since $h<u$. Otherwise the combined phase is $e(\pm Kn\overline{rl}/c)$ and the condition is $(rl,c)=1$. Poisson summation in $l$ gives a factor $F/c$ and the sums
$$
 S(m,\pm Kn\bar r;c)=S(Km\bar r,\pm n;c),\qquad |m|\ll X^\kappa C/F ,
$$
where $S(a,b;c)=\sum_{x\bmod c}^*e((ax+b\bar x)/c)$. The change of variables uses that $c$ is odd and prime to $r$. At $m=0$ summing the Ramanujan bound $(Kn,c)$ over $c\asymp C$ gives $O(CX^{o(1)})$. The total $O(F(UH)^2 X^{o(1)})$ is sufficient by $2h<w$.

Split nonzero $m,n$ by signs and into dyadic pieces of lengths $M,N$ with exponents $\mu,\nu$. Put $\beta=\log_X K$. We have
$$
 0\le\mu\le w-f,\qquad 0\le\nu\le u+h,\qquad
 \mathcal X=\frac{C\sqrt R}{\sqrt{KMN}},\qquad
 \log_X\mathcal X^2=2w+2u-\beta-\mu-\nu\ge1-\beta .
$$
The last quantity measures the inverse Bessel argument in Kuznetsov. Use the level $r$ and the cusps $\infty,0$, with Fricke scaling at zero. The moduli are $c\sqrt r$ with $(c,r)=1$ and the Kloosterman sums are the ones above, as in [Pascadi, Lemma B, (3.12)](https://arxiv.org/pdf/2404.04239#page=13) with $s=1$. Directly, a matrix with rows $(a,b'),(rc',c)$ multiplied by the Fricke matrix has the exponential $e((Kmb'\mp nc')/c)$ and $rb'c'\equiv-1\bmod c$.

## 3. Part of the dyadic factor at infinity

For any $J\mid K$ write $K/J=2^l$. In a squared spectral norm at infinity we can change the index $Km$ to $Jm$ at cost
$$
                         O((l+1)^2 2^{l\theta}).                     \tag{4}
$$
We keep the original Bessel scale. Use the coefficient conventions of [Lichtman, Theorem 8.2](https://arxiv.org/pdf/2309.08522#page=34), with the weight-$k$ holomorphic coefficient normalized by $m^{-(k-1)/2}$ and the corresponding spectral power included for Eisenstein series. Here is the argument at the prime dividing the level, including old forms.

Write $r=2r_0$ with $r_0$ odd. Use the weight-zero or determinant-normalized holomorphic slash operator. On level $r$ put
$$
 U_2 f=2^{-1/2}\sum_{j=0}^1 f\bigg|\begin{pmatrix}1&j\\0&2\end{pmatrix}.
$$
The normalized coefficient at $m$ of $U_2 f$ is the coefficient at $2m$ of $f$. Use the same total measure at both levels in this paragraph. Let $P$ denote orthogonal projection onto level $r_0$, and let $\mathcal W$ be the slash action of
$$
 \begin{pmatrix}2a&b'\\2r_0&2d\end{pmatrix},\qquad 2ad-b'r_0=1.
$$
This is a unitary involution by conjugation and squaring. On level $r_0$ it agrees with $Vf=f|\operatorname{diag}(2,1)$. Multiplying the matrix on the right by the two matrices defining $U_2$ and dividing by two gives determinant-one matrices with bottom rows $(1,j)$ modulo 2. With the identity they represent the three cosets. Hence
$$
 3P=1+\sqrt2 U_2\mathcal W,\qquad
 U_2f=T_2f-2^{-1/2}Vf,\qquad U_2Vf=\sqrt2 f ,
$$
with $f$ from level $r_0$ in the last two identities and $T_2$ the normalized unramified operator there.

Off constants the spectral values of $T_2$ are real and satisfy $|\lambda|\le 2^{7/64}+2^{-7/64}$ by the [Kim–Sarnak bound, see Sarnak (23)](https://web.math.princeton.edu/~sarnak/Preprints/SarnakFieldsNotes.pdf#page=10) for Maass cusp forms and the Ramanujan bound for holomorphic forms. On the continuous spectrum the bound is two. To see this on incoming constant terms, take a primitive cusp column $(a',c')$, $c'\mid r_0$, with numerator class mod $(c',r_0/c')$. Of the three Hecke images, two are primitive and one must be divided by two. Widths are unchanged. The primitive images have height factor $1/2$ and multiply the numerator class by two, while the reduced one has height factor 2 and divides the numerator class by two. For the primitive column with denominator $2c'$ the numerator gains the factor two on reduction to denominator $c'$, by the bottom row and determinant of the reducing matrix. The incoming action at parameter $\tau$ is the sum of two inverse permutation matrices multiplied by $2^{i\tau}$ and $2^{-i\tau}$. These assertions use the usual unit-width scaling at each cusp.

Since $PVf=\sqrt2\,T_2 f/3$, the angle of the two level-$r_0$ copies is bounded away from zero by $\sqrt2(2^{7/64}+2^{-7/64})/3<1$. In their sum the matrix of $U_2$ at a spectral value of $T_2$ is
$$
                \begin{pmatrix}\lambda&\sqrt2\\-1/\sqrt2&0\end{pmatrix}.
$$
The roots of its characteristic polynomial have modulus at most $2^{7/64}$. The two-term recurrence gives norm $O((l+1)2^{7l/64})$ for its $l$-th power, including a repeated root. On the orthogonal complement $\mathcal W$ preserves the complement and $U_2=-\mathcal W/\sqrt2$. All operators preserve the Laplace spectral decomposition or the holomorphic weight. Composing the Fourier functional with $U_2^l$ and using its dual norm gives (4) on each spectral space, hence also after integration over the continuous parameter. The normalization of measure can now be restored because (4) compares norms at the same level.

## 4. The additive convolution at zero

Group by $g=(d_1,d_2)\asymp G$ and put $L=U/G$. There are $O(U^2/G)$ pairs in the entire group and $X^{o(1)}$ per fixed $r$. For one pair the column is
$$
 a_n=\sum_{k_0 g(j_1d_2/g-j_2d_1/g)=n}
 \Phi_1(j_1/H)\Phi_2(j_2/H)e(\alpha_1j_1+\alpha_2j_2).
$$
Signs or interchanging the two indices allow a positive $n$ variable. The phases have rational approximations as in §1. For the exceptional spectrum first reduce the index to $n/g$ using the level.

Specifically use the unscaled hyperbolic measure and Fricke at the zero cusp. If $p^2\mid r$, the operator $U_p f(z)=p^{-1/2}\sum_{a\bmod p} f((z+a)/p)$ from level $r$ weight-zero cusp forms to level $r/p$ has norm at most one. Indeed, writing $h_a$ for the matrix with rows $(1,a),(0,p)$, the group $h_0\Gamma_0(r/p)h_0^{-1}$ contains $\Gamma_0(r)$ and the left quotient has representatives $h_a h_0^{-1}$. The numerator of the top right entry of denominator $p$ can be cleared using the top left entry, a unit mod $p$. The images by $h_a$ of the lower-level fundamental domain tile the higher-level one, up to boundaries. Right multiplication permutes the cosets, and Cauchy followed by integration proves the norm bound. The eigenvalue and cuspidality are preserved. The coefficient at $n/p$ becomes the old coefficient at $n$. Since $g^2\mid r$, repeating and passing to the dual norm gives the claimed reduction to level $r/g$ with no loss.

Now $d_i/g$ are coprime and of order $L$, and $r/g\gg L^2$. Use [Pascadi, Assumption 3.2 and Proposition 3.4](https://arxiv.org/pdf/2505.00653#page=11) with multiplier $\pm k_0$, length $N/g$ and level $r/g$. Both phase costs $T_H$ are $O(DX^{O(\epsilon)})$ by using denominator $D$. We get
$$
 A_r^2\ll \|a_n\|_2^2+(N/g)(H/L+H^2/L^2),\qquad
 Y_N\gg X^{y-O(\delta+\eta+\epsilon)},\qquad y=(\nu+h-2u)_+ .
$$
Here $k_0 g(H+L)L\ll X^\delta U^2$ and the reduced level-to-length ratio is $r/N$. We may combine pairs at the same $r$ with divisor losses. The ordinary spectrum uses the original level and coefficient norm.

Put $\sigma=\min(0,\nu-2h)$. Then, up to the suppressed losses,
$$
                       \sum_{r\asymp R}A_r^2\ll (UH)^2 X^\sigma.     \tag{5}
$$
A fixed $n$ has multiplicity $O(1+H/L)$ and $g\mid n$. Thus the first term per pair is bounded by both $O(H^2(1+H/L))$ and $O((N/g)(1+H/L)^2)$. Multiplying by $O(U^2/G)$ gives the bounds $O(U^2H^2)$ and $O(U^2N)$ since $H\ll U$. The second term summed over the group is $O(NUH/G+NH^2)$ and satisfies both bounds since $N\ll X^\delta UH$.

## 5. The other column and the combined bound

Let $\Delta=z-t-f$ and choose $J\mid K$ with exponent $\zeta=\min(\beta,(A-\Delta)_+)$, rounding down to a dyadic power. After (4) the column has length $O(JM)$, support on multiples of $J$, and squared norm $O(M)$. For fixed separated frequencies it is independent of $r$. With $\theta_j=\sqrt{1-4\lambda_j}$ on the exceptional spectrum, [Lichtman, Theorem 9.3](https://arxiv.org/pdf/2309.08522#page=37) with its argument equal to $\sqrt T$ bounds the sum of the squares with weight $T^{\theta_j}$ over levels $r\asymp R$ for $T\ge1$ by
$$
 X^{o(1)} M (K/J)^\theta
             \left(R+JM T^\theta+R(JM T/R^2)^\theta\right).          \tag{6}
$$
First change indices at the levels with $2\parallel r$, then extend the nonnegative sum to the full dyadic interval.

We detail the scale matching as it is important that only one column is independent of the level. Follow the Fourier separation and Kuznetsov step in [Pascadi, proofs of Corollaries 16 and 17, (5.30)–(5.32)](https://arxiv.org/pdf/2404.04239#page=35). Take variables $m/M,n/N,4\pi\sqrt{K|mn|}/(c\sqrt r)$ using the absolute Bessel argument in the last position. Separate the first two by Fourier inversion, so that the added phases are $e(\xi m/M)$ and $e(\xi' n/N)$. The remainder may depend on $r$, with uniform derivative bounds. In particular the first column is common to all levels for each fixed $\xi$. The Kuznetsov factor is $C\sqrt R$ and, as $\mathcal X\gg1$, the exceptional transforms have size $\ll\mathcal X^{\theta_j}$ up to logarithms. Use Cauchy over the levels and spectral indices together with
$$
          X_N=X^{2u-\nu+y},\qquad
          T=\mathcal X^2/X_N=X^{2w-\beta-\mu-y}.
$$
Indeed $y\le(2h-u)_+$ and $2w-\beta-\mu-y\ge1-u-1/2-(2h-u)_+\ge0.036$ up to the small losses by $u\le0.281$ and $h\le0.232$. In the second column the allowed base is $\max(1,R/N)Y_N$ divided by $1+|\xi'|^2$. Thus $X_N$ is available up to that factor and a small power. The losses are covered by $\theta_j\le\theta$ and the rapid decay in the separating frequencies.

For the ordinary spectrum use [Lichtman, Theorem 8.2](https://arxiv.org/pdf/2309.08522#page=34) with (4). In the spectral height sum the smooth transforms have arbitrary power decay beyond bounded height, as in the preceding Kuznetsov reference. It suffices to use (6) at $T=1$ and $(1+N/R)\sum A_r^2$, with $N/R\ll X^{O(\delta)}$. The two cusps are inequivalent, so there is no diagonal main term.

Including the factor $F/C$ from the second completion, the squared modulus of the contribution with $mn\ne0$ to the inner sum of squares is bounded, up to the small powers, by
$$
 F^2R\,(UH)^2 X^\sigma M (K/J)^\theta
             \left(R+JM T^\theta+R(JM T/R^2)^\theta\right).          \tag{7}
$$

## 6. Checking all exponents

Divide (7) by $(U^2FC)^2$. Write
$$
 D_0=2(h-h_0)+\sigma,\qquad E=2f+4u+\mu+\theta(\beta-\zeta).
$$
The three exponents of the quotient are $E_i-2$ where
$$
 \begin{aligned}
 E_0&=E+D_0,\\
 E_1&=E+D_0+\mu+\zeta-2u+\theta(2w-\beta-\mu-y),\\
 E_2&=E+D_0+\theta(2w+\zeta-\beta-4u-y).
 \end{aligned}
$$
We have $D_0\le0$ and $D_0-\theta y\le\theta(3-u-3f-3w)$ from $\sigma\le\theta(\nu-2h)$, $y\ge\nu+h-2u$ and $h\le h_0$.

* In $E_0$ use $\beta-\zeta\le1/2-A+\Delta$, $\mu\le w-f$ and $f=z-t-\Delta$. This gives the first line of (1).
* If $\zeta=0$ in $E_1$, use $\mu\le w-f$ and $w+f<1$ to obtain the third line of (1). Otherwise use $\zeta\le A-\Delta$ to get
$$
 E_1\le2w+2u+\theta(3-u-2f-2w)+(1-\theta)(A-\Delta).
$$
Substituting $f=z-t-\Delta$ leaves coefficient $3\theta-1<0$ on $\Delta$ and gives the second line.
* In $E_2$ the dyadic exponents cancel. The result is at most $f+w+4u+\theta(3-5u-3f-w)$, increasing in all three remaining variables. This gives the fourth line.

This proves a fixed saving in the inner sum of squares. After the outer Cauchy step the saving in (3) absorbs the modulus classes, the number of blocks, the suppressed powers and $3\eta$ for sufficiently small choices of the parameters. Restoring the Poisson prefactor proves (2). The argument requires no lower bound on the dyadic lengths other than the constraints after the first completion.
