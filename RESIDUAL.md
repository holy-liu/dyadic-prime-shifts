# A change of cutoff with the original nonzero shifts

The key is to use two cutoffs. The negative tail starts a little earlier, but the energy still uses the coefficients clipped at 5. A variance bound transfers between the cutoffs. This gives an unconditional lower bound for the **larger** tail and a new sufficient condition for both the fixed split and the original upper bound.

## 1. What is proved

Use [the independent sampling and admissible sets of shifts](CLIPPING.md#1-notation). Write $t=Yu$, $s=Y(|a|^2+|d|^2)/2$, $b=2\log 2$ and set

$$
 D=4.9965,\quad \kappa=0.400274,\quad
 q(t)=(-t-D)_+,\qquad N_D^*=\frac1Y\int q(t)\,d\mu_F .
$$

Here $N_D^*$ includes the entire negative tail. In particular $N_5\le N_D^*$. The coefficient squares in $E_X$ still use $[t]_5$, with **no change** to the family of shifts.

For actual primes we obtain, uniformly along all such choices,

$$
 \boxed{\liminf_X(P+N_D^*-\kappa E_X)>0.0340617.} \tag{1}
$$

This does not give the same inequality with the smaller tail $N_5$. We will also construct a test $R_X$ supported off zero and off the full family $\mathcal A=\{2^i-2^j:1\le i,j\le L,\ i\ne j\}$, with

$$
 \boxed{\limsup_X(N_D^*-R_X)<0.0335018.} \tag{2}
$$

Consequently the single missing estimate

$$
 \limsup_X(R_X-\kappa E_X)\le0.000534 \tag{3}
$$

for one admissible choice would give **both** $\limsup_X(N_5-\kappa E_X)<0.034036$ and $\liminf_X P>0.0000259$. In (3) one can use the [deleted version of the clipped coefficients](DELETION.md#1-data-used-by-the-new-test). We give a version deleting the within-band differences too in §5. None of (1), (2), or the projection calculation proves (3).

## 2. Half of the Gaussian law

We give details to make clear which estimates on primes are required. The comparison here uses just level $1/2$. It does not require the extra weight in [I1](INPUTS.md#i1-comparison-weight-and-fourier-estimates). Put

$$
 Q_1=\exp(\sqrt Y),\qquad Q_2=\sqrt X\exp(-\sqrt Y),\qquad
 Z(n)=\mathbf1_{n\in I,\ n\ \mathrm{odd}}
     \sum_{\substack{Q_1<q\le Q_2\\ q\ \mathrm{odd}}}
       \frac{\mu(q)c_q(n)}{\varphi(q)},\qquad G=F-Z.
$$

Here $\mu(q)$ is the Möbius function and $c_q(n)$ the Ramanujan sum. For sequences supported in $I$ put

$$
 d\omega_{J,J'}=\frac{4}{XY}\widehat J(\xi)
         \overline{\widehat {J'}(\xi)}\,d\xi,\qquad \omega_J=\omega_{J,J}.
$$

In particular $\mu_F=Y\omega_F/2$. For each of $(F,Z),(Z,F),(Z,Z)$ we have

$$
 \int d\omega_{J,J'}=\tfrac12+o(1),\qquad
 \int e(h\xi)\,d\omega_{J,J'}\ll_A Y^{-A}
       \quad (0<|h|\le X^{3/4}) \tag{4}
$$

for every fixed $A>0$. The second estimate is uniform. It follows that $\omega_G$ has mass $1/2+o(1)$ since $\omega_F$ has mass $1+o(1)$ by the prime number theorem.

For odd $h$ the coefficients in (4) vanish. For even $h$ put

$$
 S(h)=\sum_{\substack{Q_1<q\le Q_2\\ q\ \mathrm{odd}}}
                  \frac{\mu(q)^2c_q(h)}{\varphi(q)^2}.
$$

For $(Z,Z)$ the contribution of the complete periods is $(2/Y)(1-|h|/X)S(h)$. Indeed, restricting to odd integers leaves the uniform distribution on the odd moduli unchanged. Two reduced additive fractions in the expansion of the Ramanujan sums must agree to survive averaging. For the rounding errors expand

$$
 c_q(n)=\sum_{d\mid q}\mu(q/d)d\,\mathbf1_{d\mid n}.
$$

Each compatible pair of divisibility conditions, including oddness, gives one progression. Since $\sum_{d\mid q}d/\varphi(q)\ll Y^{O(1)}$, the total normalized error is $\ll Q_2^2Y^{O(1)}/X$.

For $(F,Z)$ use the [maximal Bombieri–Vinogradov theorem, Theorem B](https://arxiv.org/pdf/1803.01689#page=3) on the intersection of $I$ with its translate, with modulus $2d$. The absolute weight of a given $d$ is bounded by $\sum_{q\le Q_2,\ d\mid q}d/\varphi(q)\ll Y^{O(1)}$, using $\varphi(dl)\ge\varphi(d)\varphi(l)$. No nonunit class contains a prime in this interval. The uniform error from removing higher prime powers is $\ll\sqrt X\,Y^2$ per modulus before normalization. This error times $Q_2Y^{O(1)}/X$ saves every fixed power of $Y$. Partial summation converts the remaining estimate to prime indicators. Averaging over units gives

$$
 \frac1{\varphi(q)}\sum_{a\bmod q}^{*} c_q(a+h)
          =\frac{\mu(q)c_q(h)}{\varphi(q)},
$$

so the main term is $(2/Y)\alpha_X(h)S(h)$ with $\alpha_X(h)=(Y/X)\int_{I\cap(I-h)}dx/\log x=1+O(1/Y)$, using real intervals in the integral. For $(Z,F)$ reverse the shift.

For $h\ne0$, extending the absolute sum with a factor $(q/Q_1)^{1/4}$ bounds $|S(h)|$ by

$$
 \ll\exp\left(-\sqrt Y/4+C\sum_{p\mid h}p^{-3/4}\right)
 \le\exp\left(-\sqrt Y/4+O(Y^{1/4})\right).
$$

Here $|c_p(h)|$ equals $p-1$ or 1 and $h$ has $O(Y)$ distinct prime factors. At zero $S(0)=\tfrac12\log(Q_2/Q_1)+O(1)$. To see this, divide the Dirichlet series for $\mathbf1_{q\ \mathrm{odd}}\mu(q)^2/\varphi(q)$ by $\zeta(1+s)$. Each odd Euler factor becomes $(1+p^{-s}/(p-1))(1-p^{-1-s})$ and the factor at 2 is $1-2^{-1-s}$. The coefficients are absolutely summable even with one logarithm, and the product at zero is $1/2$. Convolution with $1/n$ gives the assertion. This proves (4).

Put $\Xi=(\sqrt K a,\sqrt{L-K}d)$ and let $\gamma$ denote the joint law of two independent standard complex Gaussians. From (4), for continuous functions $f_X$ converging locally uniformly to $f$ with a common polynomial growth bound,

$$
 \int f_X(\Xi)\,d(\omega_F-\omega_G)\ \longrightarrow\
                   \tfrac12\mathbb E_\gamma f . \tag{5}
$$

For polynomials the Haar moments converge by [counting signed powers](DELETION.md#3-counting-signed-powers). At degree $v$ all frequencies are bounded by $v\sqrt X$, with coefficient absolute sum $O_v(Y^{v/2})$. Apply (4) at the nonzero frequencies. For general tests first use moment convergence for the positive measure $\omega_Z$. The limiting Gaussian is moment determinate, and the higher even moments give uniform integrability. For a mixed measure use Cauchy–Schwarz, with the approximation error in $L^2(\omega_Z)$ and the mass bound for $\omega_F$. Gaussian polynomial density finishes the proof. This argument uses $\omega_F-\omega_G=\omega_{F,Z}+\omega_{Z,F}-\omega_Z$ and never assumes it is positive.

On any fixed collection of arcs $\xi=k/W+v/X$, $|v|\le M$, we have $\widehat Z(\xi)=o(X)$ uniformly. The complete average of each $c_q(n)$ in any fixed class modulo an even $W$ vanishes once $q>W$, by the reduced additive fractions. The divisor expansion bounds the rounding error by $O_W(Q_2Y^{O(1)})$, also after partial summation. Thus the [major-arc calculation](ALL_DIFFERENCES.md#4-returning-to-primes) holds for $G$ as well as for $F$. For any fixed $D\ge0$ it gives

$$
 \liminf_X\tfrac12\int (t-D)_+\,d\omega_G\ge \beta_W.
 \tag{6}
$$

Indeed $(u-D/Y)_+$ has the same limit as $u_+$ on those arcs. Below use $W=\prod_{p\le50000}p$ and [the certified lower bound](check_clipping.py) $\beta_W>1.2784733159593$.

## 3. The shift energy at a different cutoff

Let $\nu=\omega_G/\omega_G(\mathbb T)$ and write $\mathbb E_\nu$ for this probability average. Set

$$
 y=[t]_5+5,\quad z=[t]_D+D,\quad x=\mathbb E_\nu z,
 \quad \delta=5-D,\quad k=\kappa/16.
$$

The nonzero shifts give the variance inequality

$$
 16 E_X\le\operatorname{Var}_\nu(y)+o(1). \tag{7}
$$

For detail, (4) and [the elementary prime-pair bound](DELETION.md#2-elementary-bounds-on-the-removed-data) give, uniformly for $\sum_{h\in S_X}|b_h|^2\le1$ and $g=\sum_{h\in S_X}b_he(h\xi)$,

$$
 \mathbb E_\nu|g|^2\le 1+o(1),\qquad \mathbb E_\nu g=o(1).
$$

The total off-diagonal error is $O(|S_X|(1+\log Y)/Y)=o(1)$. Also $\int g[t]_5\,d(\omega_F-\omega_G)=o(1)$. To check this last estimate for a fixed polynomial in $\Xi$, a prescribed nonzero sum of $v$ signed powers has at most $\lfloor(v-1)/2\rfloor$ free zero groups. Thus each nonzero coefficient is $O_v(Y^{-1/2})$ after normalization. The loss $\sum|b_h|\le\sqrt{|S_X|}=o(\sqrt Y)$ is harmless. All nonzero resulting frequencies are handled by (4). For polynomial approximation use Cauchy–Schwarz as in (5), placing $g$ on the other factor where the same Gram bound holds. See [the uniform approximation argument](CLIPPING.md#3-removing-the-gaussian-contribution-at-many-shifts). Hence

$$
 \sum b_h C_X(h)=\tfrac14\mathbb E_\nu[g(y-\mathbb E_\nu y)]+o(1).
$$

Cauchy–Schwarz and duality prove (7). The centering here uses the absence of shift zero.

Pointwise $0\le z\le y$ and

$$
 y^2\le \delta^2+\frac{50}{D}z .
$$

Below $-D$ use $y\le\delta$, above $D$ use $y\le10$, and between the cutoffs use the chord bound for $(z+\delta)^2$ on $[0,2D]$. It follows that

$$
 \frac{x}{4}-\kappa E_X
 \ge kx^2+\left(\frac14-\frac{50k}{D}\right)x-k\delta^2-o(1)
 \ge -k\delta^2-\frac{(1/4-50k/D)^2}{4k}-o(1).
$$

The last cost is below $0.000001507$. The exact identity $t+q(t)=[t]_D+(t-D)_+$, (5) and (6) give

$$
 P+N_D^*\ge\frac{x-D}{4}+\beta_W+\frac{bA}{4}-o(1),
 \qquad c=D/b,\quad A=\tfrac12 e^{-c}.
$$

Indeed the limiting variable $T=b(V-U)$ is the difference of two independent exponentials of mean $b$, so the Gaussian average of $[T]_D$ vanishes and that of $(T-D)_+$ is $bA$. Inserting $bA/4>0.0047149$ proves (1).

## 4. An upper comparison off all dyadic differences

Take $r=4096$ and define

$$
 \begin{aligned}
 v&=(s+t)/(2b), & w&=(s-t)/(2b),\\
 M&=A(c+3/2)/(1-1/r),& \alpha&=2/(1+A/(2M)),\\
 C(t,s)&=bM\alpha^2r\,v\exp(-(\alpha-1)v-(r-1)w),
 & J(t,s)&=q(t)+C(t,s).
 \end{aligned}
$$

Both $v$ and $w$ are nonnegative and $\alpha>1$. The correction $C$ is bounded for fixed parameters. With $m(h)=\int e(h\xi)\,d\mu_F$ define

$$
 R_X=\frac1Y\sum_{\substack{0<|h|<X\\ h\notin\mathcal A}}
          m(h)\int J(t,s)e(h\xi)\,d\xi .
$$

In the Gaussian limit $V,U$ corresponding to $v,w$ are independent exponentials of mean one, $T=b(V-U)$ and $S=b(V+U)$. The three moment columns are

| Term $H$ | $\mathbb E H/b$ | $\mathbb E[TH]/b^2$ | $\mathbb E[(S-2b)H]/b^2$ |
| --- | ---: | ---: | ---: |
| $q$ | $A$ | $-A(c+2)$ | $A(c+1)$ |
| $C$ | $M$ | $M(2/\alpha-1/r)$ | $M(2/\alpha+1/r-2)$ |
| $J$ | $A+M$ | $0$ | $0$ |

For the first row use $\mathbb E(S\mid T)=|T|+b$. For the second, the normalized density weighted by $C$ is $\alpha^2 v e^{-\alpha v}r e^{-rw}$. The cancellations follow from $M(2/\alpha-1)=A/2$ and $M(1-1/r)=A(c+3/2)$.

The [three projections](ALL_DIFFERENCES.md#2-three-projections) therefore give

$$
 \tfrac12\int J(t,s)d\omega_F= R_X+b(A+M)/2+o(1).
$$

Here the diagonal is the full Gaussian mean divided by two. By (5) and positivity of $\omega_G$,

$$
 \tfrac12\int C(t,s)d\omega_F
   =\tfrac12\int C(t,s)d\omega_G+bM/4+o(1)\ge bM/4-o(1).
$$

Subtracting gives (2), since $b(2A+M)/4<0.0335018$. In this calculation the Gaussian comparison is used a second time, specifically on the term being subtracted.

Among nonnegative corrections cancelling the two moments, their Gaussian means divided by $b$ have infimum $A(c+3/2)$. Indeed cancellation of the $U-1$ moment requires $\mathbb E[(1-U)C]/b=A(c+3/2)$. Our family approaches that cost as $r\to\infty$. This observation gives no uniform estimate for (3).

## 5. Deleting within-band data from the shift energy

In [the coefficient deletion argument](DELETION.md#4-all-nonzero-clipped-translations) replace $\mathcal D$ by $\mathcal A$ and $\Psi$ by $Y^{-1}\sum_{h\in\mathcal A}m(h)e(h\xi)$. The fourth moment over $\mathcal A$ is $O(Y^2)$ by exactly the order count for distinct pairs in the full exponent interval. The six-power count in that argument gives the same bounded Haar fourth norm for this new polynomial.

For clarity, multiplying by a degree $j$ monomial in $t$ gives $2j+2$ signed powers. The coefficients before collection are $O_j((1+\log Y)Y^{-j-1})$ and a fixed nonzero sum has $O_j(Y^j)$ representations. Thus each nonzero coefficient is $O_j((1+\log Y)/Y)$. Polynomial approximation of $[t]_5$ in Haar $L^4$ and Parseval give a total squared error $o(1)$ on the admissible shift sets. The original energy is bounded by (7), so its change is $o(1)$. Explicitly, the alternative energy in (3) is

$$
 \sum_{h\in S_X}
 \left|\frac1Y\sum_{\substack{|n|<X\\n\notin\mathcal A}}
       m(n)\int [t]_5e((n+h)\xi)\,d\xi\right|^2 .
$$

The coefficient at $n=0$ is retained only in this expression. Thus the missing estimate (3) may be posed without any input from prime pairs at differences of two powers of two.

## 6. Consequence for the earlier positive correction

For [the test $Q_X(1024)$](ALL_DIFFERENCES.md#5-a-nearly-optimal-nonnegative-correction) the same comparison improves the lower bound without changing its definition. Apply (5) to $t+H_r=t_++G_r$, whose Gaussian mean is $b(1/2+3r/(4(r-1)))$. On $\omega_G$ the integrand is at least $t_+$, so (6) applies at cutoff zero. Removing the diagonal as above gives

$$
 \liminf_X(P+Q_X(1024))
 \ge\beta_W-\frac{\log 2}{2}\left(\frac12+\frac{256}{341}\right)
 >0.84500224.
$$

This supplies an alternative sufficient upper limit of $0.845$ for that same signed sum. The larger numerical allowance does not prove the upper limit.
