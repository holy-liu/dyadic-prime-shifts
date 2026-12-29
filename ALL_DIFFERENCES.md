# A prime-pair criterion omitting every difference of two powers

The [shifted coefficient argument](DELETION.md) removes the prescribed cross differences. A different test removes **all** nonzero differences of two powers in the exponent range, including those within either band. Its implication for the fixed split needs no hypotheses I1–I3 or S1–S4. It uses the prime number theorem in fixed arithmetic progressions and an elementary upper sieve. [Section 5](#5-a-nearly-optimal-nonnegative-correction) gives the optimized version. Its sufficient upper bound remains open.

## 1. The criterion

Use [the original notation](CLIPPING.md#1-notation) and set

$$
 \begin{aligned}
 \mathcal A&=\{2^i-2^j:1\le i,j\le L,\ i\ne j\},&
 m(h)&=\int e(h\xi)\,d\mu_F,\\
 d\lambda_0&=\frac1Y\sum_{|h|<X,\ h\notin\mathcal A}m(h)e(h\xi)\,d\xi,&
 b&=2\log 2,\\
 t&=Yu,&s&=Y(|a|^2+|d|^2)/2.
 \end{aligned}
$$

In particular $m(0)$ is retained. Define the continuous nonnegative function

$$
 H(t,s)=(-t)_++\frac{64}{27}\,t_+\exp(-t_+/(3b))
                 +18b\exp(-5s/b),
 \qquad \mathcal B_X=\int H(t,s)\,d\lambda_0 .
$$

The measure $\lambda_0$ is signed. The test $\mathcal B_X$ uses only prime-pair counts **outside** $\mathcal A$.

**Theorem.** For every fixed squarefree even integer $W$, put

$$
 B_W(h)=\tfrac12\prod_{p\mid W}
       \frac{p(p-2+\mathbf1_{p\mid h})}{(p-1)^2},
 \qquad \beta_W=\lim_X\mathbb E_{i\in A,j\in B} B_W(2^j-2^i).
$$

Then

$$
 \boxed{\liminf_{X\to\infty}(P+\mathcal B_X)\ge\beta_W.} \tag{1}
$$

The limit defining $\beta_W$ is a finite periodic average. Already $W=30$ gives $75/64$. The product of the primes up to $50000$ gives $\beta_W>1.2784733159593$ by [the periodic calculation](INPUTS.md#i2-the-periodic-contribution) and [its integer check](check_clipping.py). Consequently $\limsup\mathcal B_X\le1.2784733$ would suffice.

The contribution of the retained diagonal alone tends to $5b/6=1.1552453\ldots$. More explicitly, an upper limit of **0.12322** for the signed sum

$$
 \boxed{\frac1Y\sum_{\substack{0<|h|<X\\h\notin\mathcal A}}
       m(h)\int H(t,s)e(h\xi)\,d\xi} \tag{2}
$$

would imply $\liminf P>0$. The same conclusion with $W=30$ follows from an upper limit of $0.01662$. Neither estimate for (2) is proved here. In particular the small size of each individual off-diagonal coefficient would not by itself suffice.

## 2. Three projections

Write $J=L-K$, $Z_1=\sqrt K\,a$, $Z_2=\sqrt J\,d$. The three disjoint frequency families are the two within-band difference sets and the symmetric cross-band difference set. Consider fixed real polynomials in the four real coordinates, invariant under simultaneous conjugation and under $(Z_1,Z_2)\mapsto(-Z_1,-Z_2)$. In Haar $L^2$ their corresponding projections are, up to an error tending to zero in norm, scalar multiples of

$$
 |Z_1|^2-1,\qquad |Z_2|^2-1,\qquad t
$$

respectively.

For detail, apply [the group count in Deletion, §3](DELETION.md#3-counting-signed-powers) to a monomial with $v$ letters. For $v=2k$, outside exponent gaps at most a fixed constant depending on $v$, the leading tuples have $k-1$ cancelling pairs and two positions forced to be the defining signed difference. The free pairs must lie in their prescribed bands. Their count, up to $O_v(Y^{k-2})$ close placements, depends only on the bands of the two forced exponents. This count holds also for two forced exponents in the same band. Realness and conjugation invariance make the two orientations agree. For $v=2$ this is direct and $v=0$ contributes nothing. At the remaining $O_v(Y)$ exceptional frequencies the coefficients are $O_v(1/Y)$.

The second symmetry removes all odd total degrees. This matters because a single power is a difference of two consecutive powers. Averaging a polynomial approximant over the two symmetries preserves the required approximation in the limiting Gaussian norm.

Each displayed spanning vector has constant Fourier coefficients on its own family and vanishes on the other two. The squared norms tend to $1,1,2b^2$, respectively. Thus the asserted scalar multiples are determined in the limit by the corresponding Gaussian inner products. The vectors $(Z_1,Z_2)$ have independent standard complex Gaussian limits under Haar with convergence of moments, by [the same count](DELETION.md#3-counting-signed-powers). Approximate the limiting function of these coordinates by symmetric real polynomials in Gaussian $L^2$. Density follows by the exponential moment argument applied to real linear projections. Uniform convergence of the scaled functions on compact sets and the polynomial moment bounds justify the approximation in Haar $L^2$ as $X\to\infty$. The statement therefore applies to $H(t,s)$.

## 3. Choosing the two compensating terms

Use independent standard complex Gaussians $Z_1,Z_2$ for the limit and write

$$
 V=|(Z_1+Z_2)/\sqrt2|^2,\qquad U=|(Z_1-Z_2)/\sqrt2|^2.
$$

These are independent exponentials of mean one. The limiting variables are $T=b(V-U)$ and $S=b(V+U)$. By symmetry under exchanging $Z_1,Z_2$, the two within-band moments vanish if $\mathbb E[(S-2b)H(T,S)]=0$. The cross moment is $\mathbb E[T H(T,S)]$.

Conditionally on $T$, the mean of $S$ is $|T|+b$ because $\min(U,V)$ is exponential of rate two and independent of $V-U$. Also $\mathbb E e^{-qS/b}=(1+q)^{-2}$. Integration now gives the following table.

| Term $D$ | $\mathbb E D/b$ | $\mathbb E[TD]/b^2$ | $\mathbb E[(S-2b)D]/b^2$ |
| --- | ---: | ---: | ---: |
| $(-T)_+$ | $1/2$ | $-1$ | $1/2$ |
| $(64/27)T_+\exp(-T_+/(3b))$ | $2/3$ | $1$ | $1/3$ |
| $18b\exp(-5S/b)$ | $1/2$ | $0$ | $-5/6$ |
| Total | $5/3$ | $0$ | $0$ |

Thus the projection of $H$ on the entire deleted family has norm $o(1)$. The argument for [Deletion, (4)](DELETION.md#2-elementary-bounds-on-the-removed-data) applies unchanged to either within-band family. For each order the fraction of distinct pairs divisible in exponent difference by that order is $O(1/o_d+1/Y)$. Hence $Y^{-1}\sum_{h\in\mathcal A}m(h)e(h\xi)$ has bounded Haar norm in $L^2$. Cauchy–Schwarz proves

$$
 \mathcal B_X=Y^{-1}\int H(t,s)\,d\mu_F+o(1).
$$

The diagonal assertion follows from $m(0)/Y\to1/2$ and the first column of the table.

## 4. Returning to primes

The pointwise inequality $t+H(t,s)\ge t_+$ now yields

$$
 P+\mathcal B_X\ge\int u_+\,d\mu_F+o(1).
$$

For completeness, restrict the nonnegative integral to disjoint arcs $\xi=k/W+v/X$, $0\le k<W$, $|v|\le M$, with $M$ fixed. If $A_k$ is the period mean of $e(2^i k/W)$ for $i\ge1$, then $u_+\to|A_k|^2$ uniformly there since $2^L\le\sqrt X$. By the prime number theorem in fixed arithmetic progressions and partial summation,

$$
 \frac{\widehat F(k/W+v/X)}{X}
 \longrightarrow\frac{1}{2\varphi(W)}
 \sum_{r\bmod W,\ (r,W)=1}e(-kr/W)\int_1^2 e(-vx)\,dx .
$$

This convergence is uniform on bounded $v$ intervals. First let $X$ and then $M$ tend to infinity. Plancherel gives one for the integral of the squared continuous transform over all $v$. The resulting lower bound is

$$
 \frac{1}{2\varphi(W)^2}
 \sum_{k\bmod W}|A_k|^2
 \left|\sum_{r\bmod W,\ (r,W)=1}e(-kr/W)\right|^2=\beta_W.
$$

The equality follows by opening the two period averages and counting pairs of unit residues at the resulting differences. This proves (1). It provides a different route to the fixed split if the signed sum (2) can be bounded. It gives no upper bound on $N_5$ by itself.

## 5. A nearly optimal nonnegative correction

One can reduce the diagonal cost further. The resulting test has a more concentrated weight, so the numerical thresholds for the two different sums cannot be interchanged.

For a fixed parameter $r>1$ define

$$
 \begin{aligned}
 v&=(s+t)/(2b),& w&=(s-t)/(2b),\\
 \alpha&=\frac{6r}{4r-1}, & M&=\frac{3r}{4(r-1)},\\
 G_r(t,s)&=bM\alpha^2r\,v\exp(-(\alpha-1)v-(r-1)w),&
 H_r(t,s)&=(-t)_++G_r(t,s).
 \end{aligned}
$$

Both $v,w$ are nonnegative since $s\ge|t|$. For fixed $r$, the correction $G_r$ is nonnegative and bounded. The limiting $v,w$ are $V,U$ of §3. In the Gaussian expectation weighted by $G_r$, normalization gives the product density $\alpha^2 v e^{-\alpha v}r e^{-r w}$ on the positive quadrant. Its two means are $2/\alpha$ and $1/r$. Thus

$$
 \begin{aligned}
 \mathbb E G_r/b &= M,\\
 \mathbb E[TG_r]/b^2 &= M(2/\alpha-1/r)=1,\\
 \mathbb E[(S-2b)G_r]/b^2 &= M(2/\alpha+1/r-2)=-1/2.
 \end{aligned}
$$

These cancel the two moments of $(-T)_+$ exactly. Since the formula is symmetric under exchange of the two bands, both within-band moments vanish separately. Sections 2–4 now apply with $H_r$. Write

$$
 Q_X(r)=\frac1Y\sum_{\substack{0<|h|<X\\h\notin\mathcal A}}
       m(h)\int H_r(t,s)e(h\xi)\,d\xi .
$$

We obtain the prime-pair bound

$$
 \boxed{\liminf_X(P+Q_X(r))
 \ge \beta_W-\log 2\left(\frac12+\frac{3r}{4(r-1)}\right).} \tag{3}
$$

In particular at $r=1024$ we have $M=256/341$ and the right side for the larger fixed modulus in §1 is greater than $0.41153$. It would suffice to establish

$$
 \boxed{\limsup_X Q_X(1024)\le0.4115.} \tag{4}
$$

The margin in (3) then gives $\liminf P>0.00003$. This is a sufficient condition for the original fixed split independent of the clipped-energy approach. The bound (4) is still missing.

**Optimal diagonal cost in this class.** Consider any integrable correction $G\ge0$ with finite first moments for which $H=(-T)_++G$ has both moments zero. The identities in §3 force

$$
 \mathbb E[TG]=b^2,\qquad
 2b\,\mathbb E G=\mathbb E[SG]+b^2/2
 \ge\mathbb E[TG]+b^2/2=\tfrac32 b^2.
$$

Hence $\mathbb E H/2\ge5b/8$. Equality would require $G$ to be supported where $S=T$, an event of probability zero. The family above approaches this infimum as $r\to\infty$, with $X$ sent to infinity first for each fixed $r$. This optimality concerns the diagonal alone. It gives no monotonicity or uniform bound for $Q_X(r)$ and no assertion of optimality over other proof strategies.

## 6. Shorter displacements and divisibility by a power of two

There is a tradeoff between the diagonal and the range of required displacements. Fix $0<\alpha_0,\gamma_0\le1$ and write $n=\log_2 X$. Use the following subintervals, for sufficiently large $X$,

$$
 i_0=\lfloor(1-\alpha_0)n/4\rfloor+1,\qquad
 j_0=\lfloor(1+\gamma_0)n/4\rfloor-\lceil 3\log_2 Y\rceil,
 \qquad A'=[i_0,K],\quad B'=[K+1,j_0].
$$

As $K=\lfloor n/4\rfloor$ these lie in the original bands. Use $a',d'$ for their phase means and $k,l$ for their lengths. Write

$$
 P'=\int\Re(a'\overline{d'})\,d\mu_F,\quad
 t'=Y\Re(a'\overline{d'}),\quad
 s'=\frac{Y}{2\sqrt{kl}}(k|a'|^2+l|d'|^2),\quad
 b'=\frac{2\log 2}{\sqrt{\alpha_0\gamma_0}}.
$$

This choice ensures $s'\ge |t'|$ even for unequal lengths. In §5 replace $b$ by $b'$ and evaluate $H_r$ at $(t',s')$. Write $M_X=\lfloor X^{(1+\gamma_0)/4}\rfloor$. Define

$$
 Q'_X(r)=\frac1Y
 \sum_{\substack{0<|h|<M_X,\ 2^{i_0}\mid h\\h\notin\mathcal A}}
 \left(1-\frac{|h|}{M_X}\right)m(h)
 \int H_r(t',s')e(h\xi)\,d\xi .
$$

**The entire original family $\mathcal A$ remains excluded.** We have

$$
 \liminf_X(P'+Q'_X(r))\ge
 \beta_W-\frac{\log 2}{\sqrt{\alpha_0\gamma_0}}
       \left(\frac12+\frac{3r}{4(r-1)}\right). \tag{5}
$$

Since the prime-pair counts are nonnegative, $P\ge klP'/(KJ)$ and $kl/(KJ)\to\alpha_0\gamma_0>0$.

To prove (5), repeat §§2–5 with $Z_1=\sqrt k\,a'$, $Z_2=\sqrt l\,d'$ and $b'$. The normalized prefactor $Y/(2\sqrt{kl})$ tends to $b'$. For a target in $\mathcal A$ with either exponent outside the active subintervals, the leading forced pair is unavailable, so the projection on these extra targets tends to zero by the same count, including the exceptional small gaps. Each subinterval still averages every fixed residue class of exponents, so the major-arc lower bound is unchanged.

It remains to justify the short summation. The function $\Phi=H_r(t',s')$ is periodic modulo $2^{-i_0}$ and has Lipschitz constant $O_{\alpha_0,\gamma_0,r}(2^{j_0})$. Indeed each derivative of a phase mean is bounded by a geometric sum divided by its band length. The partial derivatives of $v\exp(-(\alpha-1)v-(r-1)w)$ on the nonnegative quadrant are bounded for fixed $r>1$. Convolution with the Fejér probability kernel of order $M_X$ changes $\Phi$ uniformly by

$$
 O_{\alpha_0,\gamma_0,r}(2^{j_0}\log(M_X)/M_X)=O_{\alpha_0,\gamma_0,r}(Y^{-2}).
$$

This uses the first-distance-moment estimate in [the finite interval construction](OBSTRUCTION.md#6-finite-interval-version). The total variation of $\lambda_0$ is bounded by its defining positive part $d\mu_F/Y$ and the Haar $L^2$ norm of the subtracted polynomial, as in §3. Hence the convolution changes the tested integral by $o(1)$. Its Fourier coefficients acquire the triangular factors in $Q'_X$, while the diagonal is unchanged. This proves (5).

Here are sufficient upper limits for three different tests with $r=1024$. All use the larger fixed modulus in §1.

| $\alpha_0$ | $\gamma_0$ | Displacement limit | Upper bound on the number of terms | Sufficient $\limsup Q'_X(1024)$ |
| ---: | ---: | ---: | ---: | ---: |
| $1$ | $1$ | $X^{1/2}$ | $O(X^{1/2})$ | $0.4115$ |
| $1$ | $1/2$ | $X^{3/8}$ | $O(X^{3/8})$ | $0.0524$ |
| $11/16$ | $11/16$ | $X^{27/64}$ | $O(X^{11/32})$ | $0.0174$ |

For the last row every displacement is divisible by $2^{\lfloor5n/64\rfloor+1}$. Only one row needs to be established. All three signed upper bounds remain open.
