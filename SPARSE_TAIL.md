# A negative tail bound on sums of at most eight powers

Here the test for the negative tail uses a polynomial of degree four. Its Fourier support is small. Apart from the separately credited energy $E_X$, the only input about primes is a linear statistic of prime-pair counts at sums of at most eight signed powers of two. In particular the sufficient inequality for $E_X=0$ requires no clipped coefficients. The bound for the linear statistic remains open.

**Correction.** The first version used $\lambda_X^2$ in the subtraction. [The density drift](DENSITY_DRIFT.md) proves that this would force the old fourth statistic to grow at least linearly in $\log X$, making its proposed upper estimates impossible. This version uses the mean of the squared smooth density.

## 1. Two different targets

Use [the density correction](DENSITY_DRIFT.md#1-the-two-predictions), $\Lambda_X=\int_1^2(Y/(Y+\log v))^2dv$. Write $R_*(h)=m(h)-\Lambda_X B(h)$ outside $\mathcal D\cup\{0\}$ and put $R_*=0$ on that set. For independent uniform $h_i\in\mathcal D$ let
$$
         U_{2k}=2Y^{2k-1}\mathbb E R_*(h_1+\cdots+h_{2k}).
$$
Thus $U_2=\mathcal T_X+o(1)$ in [the four-power estimate](SHIFT_MATRIX.md#1-a-matrix-computed-from-the-retained-data). Write $E^\circ_X$ for [the nonzero-shift energy computed after deletion](BLOCK_UPPER.md#1-the-test). The following bounds apply to the actual primes.

* On any sequence with $P\to0$,
$$
                     \boxed{\liminf U_4>302.7978.}                     \tag{1}
$$
In particular $\limsup U_4\le302.7978$ would suffice for a positive lower limit of $P$.
* For the whole negative tail,
$$
 \boxed{\displaystyle
 N_5^*-0.400274 E_X\le
 0.023334084+\frac{27}{64000}\left(U_4-948.79762 E^\circ_X\right)+o(1).}   \tag{2}
$$
Consequently a stronger **sufficient estimate** for the original upper target is
$$
             \limsup_X(U_4-948.79762 E^\circ_X)\le25.369.              \tag{3}
$$
It implies $\limsup(N_5-0.400274 E_X)<0.0340367$ since $N_5\le N_5^*$, and $\liminf P>0.0051267$ by [the lower comparison](WINDOW_TAIL.md#1-two-margins).
* A second sufficient estimate, which allows for a positive excess in $U_2$, is
$$
        \limsup_X(U_4-4.00465 U_2-863.95507 E^\circ_X)\le24.820.       \tag{4}
$$
The bounds are alternatives. They require upper control of true prime-pair errors averaged with a total factor of order $Y^3$, even though there are only $O(Y^8)$ shifts in the linear statistic.

## 2. Even moments without the cross counts

Let $b=2\log 2$, $\rho_0=0.4976203$ and use the positive residual measure $\nu=\nu_w$ of [the variable-coefficient calculation](DENSITY_DRIFT.md#2-the-residual-with-a-variable-coefficient) on an extracted subsequence. For every fixed $k\ge1$,
$$
     \int t^{2k}\,d\nu=\rho_0(2k)!\,b^{2k}+U_{2k}+o(1).              \tag{5}
$$
The error is absolute even if the moment grows. Indeed $t=(Y/|\mathcal D|)\sum_{\mathcal D}e(h\xi)$. The constant coefficient of $t^{2k}$ tends to $(2k)!\,b^{2k}$ by [the Haar moment calculation](DELETION.md#3-counting-signed-powers). At nonzero frequencies the error in (3) of [the density calculation](DENSITY_DRIFT.md#2-the-residual-with-a-variable-coefficient) beats any fixed power of $Y$ and the absolute sum of coefficients is $Y^{2k}$. All shifts lie within $2k\sqrt X$.

It remains to remove $\mathcal D$ itself. In $t^{2k}$ there are $4k$ signed powers with $2k$ slots in each band and $2k$ of each sign. Apply [the group count with two forced powers](FULL_BLOCK.md#2-two-forced-powers) with $2k-1$ in place of the odd degree there. Equivalently, each free zero group costs two or more letters. With $2k-1$ zero groups and two remaining letters, the two have opposite signs and lie in the same band. If there is only one remaining letter the target is a signed power, which in $\mathcal D$ forces $\pm2^K$. The coefficients at these two targets are $O_k(Y^{-1})$, and at every other target in $\mathcal D$ they are $O_k(Y^{-2})$. Hence the total discarded contribution is $O_k((1+\log Y)/Y)$ by the sieve bound for $2R_w(h)/Y$. This proves (5).

Cauchy–Schwarz or Hölder gives
$$
   \int t^4\,d\nu\ \ge\
    \frac{(\int t\,d\nu)^4}{\nu(\mathbb T)^3}.
$$
By [the residual first moment](DENSITY_DRIFT.md#2-the-residual-with-a-variable-coefficient), $P\to0$ forces the numerator to be $(2\beta_X)^4+o(1)$. Using $\liminf\beta_X\ge\beta_W>1.278488746030$, the lower bound for $U_4$ is
$$
       16\beta_W^4/\rho_0^3-24 b^4\rho_0>302.7978 .
$$

## 3. A family of majorants

For any fixed $r>5$ put $d=20r-3r^2$ and $K_r=32r^2(r-5)$. For every real $x$,
$$
 \begin{aligned}
 (x^2-d)^2-\tfrac12 K_r(x-5)
        &=(x-r)^2((x+r)^2+8r(r-5)),\\
                 \tfrac12 K_r(x-5)_+&\le(x^2-d)^2.
 \end{aligned}                                                       \tag{6}
$$
Use $x=-t$, integrate under $\nu$, and use (5) and [the decomposition of the negative tail](DENSITY_DRIFT.md#2-the-residual-with-a-variable-coefficient). With $\theta_0=1-\rho_0$, $n_0=b\exp(-5/b)/4$, $\kappa=0.400274$ this gives
$$
 \begin{aligned}
 N_5^*-\kappa E_X
 &\le C_r+\frac{U_4-2dU_2-\kappa K_r E^\circ_X}{K_r}+o(1),\\
 C_r&=\theta_0 n_0+\frac{\rho_0}{K_r}(24b^4-4db^2+d^2).
 \end{aligned}                                                       \tag{7}
$$
Here $E^\circ_X=E_X+o(1)$ by the [deletion and energy estimate](BLOCK_UPPER.md#2-what-the-signed-statistic-measures). All conclusions extend to the original sequence by extraction. Taking $r=20/3$ gives $d=0$, $K_r=64000/27$ and $C_r<0.023334084$, proving (2). Taking $r=6.565$ gives $d=2.002325$, $K_r=2158.409188$ and $C_r<0.022537140$, proving the implication from (4). The rounding in the coefficient of $E^\circ_X$ weakens the upper bound since the energy is nonnegative.

The [rational computation](check_matrix.py) verifies the constants. [Lean](MatrixChecks.lean) checks finite identities and inequalities including the majorant and its applications. The analytic steps are written proofs. No upper estimate (3) or (4) has been established here.
