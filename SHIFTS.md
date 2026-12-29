# Short difference sets and simultaneous polynomial shifts

This is a conditional application of the [synchronized estimates](LAYERS.md). Its point is the quantifier on the extra shift. One parameter can work for a whole finite family of polynomials and for all unit classes. The prime pair may depend on the polynomial, its sign and the class.

## 1. Statements

Use the notation $B,b,W,R,P_r,F_r,\mu,z,m,u_b,C_r$ of [Layers, §1](LAYERS.md#1-sampling) and assume [S1–S3](INPUTS.md#synchronized-sampling). Fix $B$ sufficiently large. Write $L_0=\log Y=\log\log X$. The constants in this file can depend on $B$ and need not be effective.

**Differences of an arbitrary set.** For some $A<\infty$, for all sufficiently large $X$, every finite $S\subset W\mathbb Z$ of diameter at most $2\sqrt X$ and size at least $A L_0^3$ satisfies

$$
 \frac{1}{|S|^2}\sum_{s,t\in S}C_r(s-t)>0.0253
$$

in every unit class. In each class more than $0.0048$ of all ordered pairs have $s\ne t$ and $C_r(s-t)>0.001$.

**Simultaneous recurrence.** Fix positive integers $k,l$. There are $a>0$ and $A'<\infty$ depending only on $B,k,l$ with the following property. Take $l$ nonzero polynomials $Q_j\in\mathbb Z[x]$, each of degree at most $k$ and with $Q_j(0)=0$. The coefficients may vary with $X$. Suppose

$$
 N\ge A'L_0^3,\qquad |Q_j(n)|\le2\sqrt X
       \quad (1\le n\le N,\ 1\le j\le l).
$$

For all sufficiently large $X$, at least $aN$ positive integers $n\le N$ are multiples of $W$ and satisfy, simultaneously,

$$
 Q_j(n)\ne0,\qquad C_r^+(\pm Q_j(n))>0.025
 \quad\text{for each } j,\text{ both signs and every unit class }r.
$$

For example, one may take $n,2n,n^2,n^2-n$ subject to the size restriction. If $p$ is the first prime and $q=p+2^j-2^i+v$ the second, the two sums $p+2^j$ and $q+2^i$ differ by $v$. Dropping the matching-class restriction at fixed $B$ costs a fixed factor. Imposing the interval condition on the sums costs at most $O(Y^2\sqrt X)$ representations at the endpoints. Consequently each good shift gives $\gg_B X$ representations counted with their exponents.

## 2. Few shifts have large central errors

Choose the fixed constant from the end of [Layers, §4](LAYERS.md#4-summing-the-levels). Write $\delta=A_B L_0^3/Y$, $M=\{m\ge\delta\}$, $U=\{m<\delta\}$. Put

$$
 d\nu_r=\mathbf1_M z\,d\mu,\qquad E_r(v)=\int_U e(v\xi)z\,d\mu .
$$

The total variation of $\nu_r$ and the absolute value of $E_r(v)$ are at most a constant $K_B$ because $|z|\le m$ and $\int m\,d\mu=O_B(1)$. The negative part of $\Re\nu_r$ has mass at most $0.97421$. For $v\in W\mathbb Z$ of size at most $2\sqrt X$,

$$
 C_r^+(v)=1+\Re\int e(v\xi)d\nu_r+\Re E_r(v)+o_X(1). \tag{1}
$$

For any fixed $\epsilon>0$, at most $O_{B,\epsilon}(L_0^3)$ such shifts have $|E_r(v)|\ge\epsilon$. Indeed $\int_U|z|^2d\mu\le\delta\int m\,d\mu\ll_B L_0^3/Y$. If there are $s>0$ exceptions, choose $|c_v|=1$ so $c_vE_r(v)$ is nonnegative real at each one. By Cauchy–Schwarz and S3,

$$
 \begin{aligned}
 s^2\epsilon^2
 &\le\int_U|z|^2d\mu
       \int_{\mathbb T}\left|\sum_v c_ve(v\xi)\right|^2d\mu\\
 &\ll_B\frac{L_0^3}{Y}\left(sY+s^2(1+L_0)\right).
 \end{aligned}
$$

Absorb the last term for sufficiently large $X$. This bound survives a union over signs and unit classes since $W$ is fixed.

## 3. Averaging over a difference set

Take $\Phi(\xi)=|\mathbb E_{s\in S}e(s\xi)|^2$. Since $0\le\Phi\le1$,

$$
 \Re\int\Phi\,d\nu_r=\int_M\Phi u_b\,d\mu\ge-0.97421.
$$

Each difference occurs in at most $|S|$ ordered pairs. Take $\epsilon=10^{-4}$ in §2 and choose $A$ large enough to make the contribution of exceptional differences at most $10^{-4}$ on average. The total central cost is then at most $0.0002$. Taking the error in (1) below $0.0002$ gives the claimed $0.0253$. Interchanging $s,t$ gives the symmetrization in $C_r$.

If $p$ is the proportion with $C_r(s-t)>0.001$, S1 gives $0.0253<0.001+5p$. Thus $p>0.00486$. The diagonal occupies fraction $1/|S|=o(1)$.

## 4. Uniform recurrence for a finite family of measures

Fix $k,h\ge1$, a mass bound $K_0>0$ and a tolerance $\epsilon>0$. There is an integer $L_1$ depending only on these four parameters such that, for any $h$ finite positive measures $\sigma$ on $\mathbb T^k$ of mass at most $K_0$, one common integer $1\le n\le L_1$ satisfies

$$
 \operatorname{dist}\left(
      \int e\left(\sum_{a=1}^k n^a x_a\right)d\sigma(x),
      [0,K_0]\right)<\epsilon \tag{2}
$$

for each measure. The real number approximated can be different for each measure.

First fix the measures. The diffuse part of each oscillatory integral has mean square tending to zero over $1\le n\le M$. Expanding the square gives a double integral over $x,y$. Unless $x-y\in(\mathbb Q/\mathbb Z)^k$, the polynomial exponential average tends to zero. To see this, pass to progressions clearing the denominators of rational terms above the highest irrational coefficient. The linear case is a geometric sum. For higher degrees, replace the average by an average over $H$ consecutive shifts with boundary error $O(H/M)$ for fixed $H$. Cauchy–Schwarz and expansion reduce the off-diagonal terms to lower degrees by differencing, leaving an upper limit $1/H$ for the squared modulus. Send $H$ to infinity. The rational differences form a countable set for each fixed $x$, so dominated convergence applies to the diffuse measures. Thus all the diffuse integrals have modulus less than $\epsilon/4$ outside a set of density zero.

For each measure retain finitely many atoms, leaving total discarded atomic mass less than $\epsilon/4$. Denote the phases of the $s$ retained points by $y_i(n)=\sum_a n^a x_{ia}$. Choose $0<\rho<1/2$ with $2\pi\rho K_0<\epsilon/4$. A positive lower density of integers puts all $y_i(n)$ within $\rho$ of integers. Indeed, consider

$$
 \prod_{i=1}^s\left(\frac{1+\cos(2\pi y_i(n))}{2}\right)^m .
$$

As a trigonometric polynomial in $s$ variables it has nonnegative Fourier coefficients and constant coefficient at least $(2m+1)^{-s}$ by the central binomial coefficient bound. Choose $m$ so $(\cos^2\pi\rho)^m<(2m+1)^{-s}/2$. In the finite Fourier expansion clear all denominators of the polynomial characters with entirely rational coefficients, calling the common denominator $Q$. Averaging over multiples of $Q$ makes these characters one. All remaining averages tend to zero. The product is at most one everywhere and below half the constant coefficient outside the desired neighborhood. This gives the positive lower density. If $s=0$ every integer qualifies.

Intersecting the two conditions yields (2), with the retained mass as the target. Finally, the space of positive measures of mass at most $K_0$ is weak-star compact. For a fixed integer $n$, (2) is open on its $h$-fold product because the test is continuous and the inequality strict. A finite subcover and its largest index give the required uniform $L_1$.

## 5. From recurrence to simultaneous shifts

Use the Jordan decompositions $\nu_r=\lambda_r-\tau_r+\mathrm i(\rho_r-\rho'_r)$. All four measures are positive, $\tau_r$ has mass at most $0.97421$, and each of the others has mass at most $K_B$.

For any positive integer $d$ and each polynomial and sign write $\pm Q_j(Wdx)=\sum_{a=1}^k c_a x^a$. Push the three measures $\lambda_r,\rho_r,\rho'_r$ to $\mathbb T^k$ by $\xi\mapsto(c_1\xi,\ldots,c_k\xi)$. Apply (2) simultaneously with $h=6l\varphi(W)$ and $\epsilon=0.00003$. If $q\le L_1$ is the resulting positive integer, take $n=Wdq$. Then

$$
 \Re\int e(\pm Q_j(n)\xi)d\nu_r
    \ge-0.0001-0.97421-0.0001.
$$

The first loss bounds the real part from $\lambda_r$. The last bounds two imaginary parts. The middle loss uses only the mass of $\tau_r$.

Taking $1\le d\le N/(WL_1)$ gives at least $N/(2WL_1^2)$ different values of $n\le N$ for large $N$, since each value occurs at most $L_1$ times. Let $\mathcal E$ contain zero and the union of exceptions in §2 for both signs, all classes and $\epsilon=0.0002$. Each equation $Q_j(n)=v$ has at most $k$ roots. Discarding parameters mapping to $\mathcal E$ loses at most $kl|\mathcal E|=O_{B,k,l}(L_0^3)$ integers. Choose $A'$ large enough that at least $N/(4WL_1^2)$ survive. In (1) take the endpoint error below $0.0002$. The claimed bound follows from $1-0.97421-0.0006>0.025$.

**Why zero remains open.** The root count fails for the identically zero polynomial. The entire parameter set can map to a single exceptional shift, even when the number of exceptional shifts is tiny.

See [the finite Lean lemmas](DyadicChecks.lean) with prefix `ps_` and [the finite examples](check_shifts.py). The measure and compactness arguments above are written proofs.
