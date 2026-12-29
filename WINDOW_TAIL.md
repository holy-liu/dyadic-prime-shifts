# A larger lower bound at the original clipping level

The negative tail in this note is the **full** tail. We use the [central comparison](WINDOW.md) to retain the cutoff 5 on both the tail and the Fourier coefficients. We also give two explicit targets for an integral which omits every difference of two powers.

## 1. Two margins

Take the notation of [Clipping, §1](CLIPPING.md#1-notation) and [the change of cutoff](RESIDUAL.md#1-what-is-proved). In particular $t=Yu$, $s=Y(|a|^2+|d|^2)/2$, $d\mu_F=Y\,d\omega_F/2$, $P=\tfrac12\int t\,d\omega_F$, and $[t]_5$ clips on both sides. Write

$$
 q(t)=(-t-5)_+,\quad N_5^*=\tfrac12\int q(t)\,d\omega_F,\quad
 E_X=\sum_{h\in S_X}\left|\tfrac12\int e(h\xi)[t]_5\,d\omega_F\right|^2,
 \qquad k_1=0.401912,\quad k_0=0.400274.
$$

Here $S_X$ consists of nonzero integers of absolute value at most $2\sqrt X$, of size $o(Y/(1+\log Y))$. The following two bounds hold for actual primes.

$$
 \boxed{\liminf_X(P+N_5^*-k_1 E_X-0.064922 E_X^2)>0.0391634,\qquad
 \limsup_X(N_5^*-R_{5,X})<0.0333149.} \tag{1}
$$

The signed sum $R_{5,X}$ in §3 uses no prime-pair counts at zero or at differences of two powers of two. Consequently either one of the following **open upper estimates** would give a positive lower limit for $P$.

* If $\limsup_X(R_{5,X}-k_1 E_X-0.064922 E_X^2)\le0.0058485$ for one admissible choice, subtract the two bounds in (1) to get $\liminf_X P>0$.
* If $\limsup_X(R_{5,X}-k_0 E_X)\le0.0007218$, then $\limsup_X(N_5^*-k_0 E_X)<0.0340367$ and $\liminf_X P>0.0051267$, since $k_1>k_0$. This also gives the same upper bound for $N_5-k_0E_X$ since $N_5\le N_5^*$.

The second implication does not need the estimate I3 on the far end of the negative spectrum. Inferring the lower bound in (1) for the **shorter** tail $N_5$ in place of $N_5^*$ follows from the separate [far negative phase estimate](FAR_PHASE.md).

## 2. Keeping the square in the variance bound

Given any sequence, extract a subsequence with the central $Z=M/2$ of [Window](WINDOW.md), of mass $\theta>\theta_0=0.5023797$. Set $G=F-Z$, $\rho=1-\theta$ and $\rho_0=1-\theta_0$. Thus $\omega_G(\mathbb T)\to\rho$. Put $b=2\log 2$, $c=5/b$, $A=\exp(-c)/2$.

In [the Gaussian comparison](RESIDUAL.md#2-half-of-the-gaussian-law), replace the half-mass by $\theta$. Every polynomial of fixed degree $j$ in the normalized sums has frequencies bounded by $j\sqrt X$, even after a further shift by $h\in S_X$ the bound is $(j+2)\sqrt X$. These are within $X^{0.51}$ eventually. The argument by positive moments, polynomial approximation and Cauchy–Schwarz therefore gives

$$
 \int H(t,s)\,d(\omega_F-\omega_G)\to
 \theta\,\mathbb E H(b(V-U),b(V+U))
$$

for continuous polynomially bounded $H$, with $V,U$ independent exponentials of mean 1. In addition the [fixed rational arc calculation](RESIDUAL.md#2-half-of-the-gaussian-law) gives $\liminf\tfrac12\int(t-5)_+d\omega_G\ge\beta_W$, using $\widehat Z=o(X)$ there. Use $\beta_W>1.278488746030$ from [the period calculation](CELL_PERIOD.md).

Set $y=[t]_5+5$, $z_X=\tfrac12\int y\,d\omega_G$. Since $t+q(t)=[t]_5+(t-5)_+$ and the last two Gaussian means are $0$ and $bA$ respectively, this yields

$$
 \liminf(P+N_5^*-z_X)\ge
 \beta_W-\tfrac52\rho+\theta b A/2 >0.0391634. \tag{2}
$$

We retain the nonzero-shift square sum. Uniformly for $g=\sum_{h\in S_X}a_h e(h\xi)$ with $\sum |a_h|^2\le1$,

$$
 \int |g|^2\,d\omega_G\le\rho+o(1),\qquad
 \int g\,d\omega_G=o(1),\qquad
 \int g[t]_5\,d(\omega_F-\omega_G)=o(1).
$$

The first two bounds use the elementary prime pair estimate at shifts up to $4\sqrt X$ and the shifted estimates for $Z$. The last follows by [the polynomial approximation for many shifts](RESIDUAL.md#3-the-shift-energy-at-a-different-cutoff), using the same degree bound as above. These statements do not require a positive lower bound on $\rho$.

Subtract the $\omega_G$-mean of $y$ (use 0 for the zero measure). The subtracted constant is between 0 and 10. Cauchy–Schwarz and duality give

$$
 4E_X\le\omega_G(\mathbb T)\int y^2d\omega_G-
             \left(\int y\,d\omega_G\right)^2+o(1)
 \le20\rho z_X-4z_X^2+o(1),
$$

where $y^2\le10y$. In particular $E_X\le1.24405075^2+o(1)$. At any joint limit $e,z$ of $E_X,z_X$,

$$
 e\le 5\rho_0 z-z^2,\qquad
 z\ge L-\sqrt{L^2-e},\qquad L=5\rho_0/2=1.24405075.
$$

Thus the full function $L-\sqrt{(L^2-E_X)_+}$ can replace the two energy terms being subtracted in (1). For a polynomial bound, $5\rho_0 k_1<1$ gives

$$
 z\ge k_1 e+k_1 z^2\ge k_1 e+k_1^3e^2
 \ge k_1 e+0.064922e^2 .
$$

The bounds are uniform in the original sequence and shift sets. Equation (2) proves the first inequality in (1). There is no positive lower bound here for $E_X$ itself.

## 3. Removing the dyadic differences

Use [the two-moment correction](RESIDUAL.md#4-an-upper-comparison-off-all-dyadic-differences) at $D=5$. Explicitly put

$$
 \begin{aligned}
 v&=(s+t)/(2b), & w&=(s-t)/(2b),& r&=4096,\\
 M&=\frac{A(c+3/2)}{1-1/r},&
 \alpha&=\frac{2}{1+A/(2M)},&
 C(t,s)&=bM\alpha^2 r v e^{-(\alpha-1)v-(r-1)w}.
 \end{aligned}
$$

Here $M$ is a scalar local to this section. Write $\mathcal A=\{2^i-2^j:1\le i,j\le L_X,\ i\ne j\}$, with $L_X$ the total number of exponents, and $m(h)=\int e(h\xi)d\mu_F$. Define

$$
 R_{5,X}=\frac1Y\sum_{\substack{0<|h|<X\\h\notin\mathcal A}}
 m(h)\int(q(t)+C(t,s))e(h\xi)\,d\xi.
$$

The two zero moments in [the correction table](RESIDUAL.md#4-an-upper-comparison-off-all-dyadic-differences) imply

$$
 \tfrac12\int(q+C)d\omega_F=R_{5,X}+b(A+M)/2+o(1).
$$

For $C$ alone, nonnegativity and §2 give $\tfrac12\int C\,d\omega_F\ge\theta bM/2-o(1)$. It follows that

$$
 \limsup(N_5^*-R_{5,X})\le b(A+\rho_0 M)/2<0.0333149,
$$

as asserted. The same subsequence argument applies to this estimate. In both open targets in §1, $E_X$ can itself be evaluated up to $o(1)$ [without any nonzero dyadic differences](RESIDUAL.md#5-deleting-within-band-data-from-the-shift-energy). Boundedness of $E_X$ makes this replacement valid for the quadratic term as well.

[The numerical check](check_window.py) bounds $\log 2$ by a positive series and the exponential by two Taylor sums with opposite remainder signs. [The Lean file](WindowChecks.lean) checks the finite energy implication and the two margins.
