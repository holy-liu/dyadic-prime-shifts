# Comparison for a general short divisor profile

Here we record the comparison formulas used in [the nonnegative finite-layer test](OCCUPANCY.md). They include both a diagonal correction for the clipped test and a different correction for the cross count.

Use the notation of [the signed composite test](EVEN_SPECTRUM.md#1-the-sequence-and-the-assertions) and the function $J_f$ of [the absolute estimate](SMOOTH_END.md#1-the-estimate), with $f$ satisfying its hypotheses. Thus $f$ vanishes at $1/2$ and is zero to the right of $1/2$. Put

$$
 \gamma=f(0),\qquad m=\int_0^{1/2} f(v)\,dv,\qquad
 l=\int_0^{1/2} f(v)^2\,dv,\qquad H=J_f-cF
$$

for fixed real $c$. For real sequences define

$$
 m_{U,V}(h)=\frac2X\sum_n U(n)V(n+h),\qquad
 P(U,V)=\mathbb E_{i\in A,j\in B}m_{U,V}(2^j-2^i),\qquad
 P(U)=P(U,U),\qquad \beta_X=\mathbb E_{i,j}B(2^j-2^i).
$$

Here $B(h)$ is the complete [local product](FOURTH.md#1-a-sufficient-estimate) and $\beta_X=O(1)$ by the order estimate in [the absolute estimate](SMOOTH_END.md#4-the-integer-interval-with-space-below-the-cutoff). Use $\mathbf C(U)$ for the vector $(C_U(h))_{h\in S_X\cup\{0\}}$, with **any** admissible $S_X$ from [the original question](CLIPPING.md#1-notation). For $N$ take either $N_5$ or the full $N_D^*$ with fixed $D\ge0$. Set

$$
     g=\frac b4\exp(-D/b),\qquad b=2\log 2,
$$

using $D=5$ for $N_5$. This is half the mean of the negative ramp under the Laplace law of scale $b$.

## 1. Formulas

We have

$$
 \begin{aligned}
 P(H)&=c^2 P+(\gamma^2-2c\gamma)\beta_X+o(1),\\
 N(H)&=c^2 N(F)+(l-2cm)g+o(1),\\
 \|\mathbf C(H)-c^2\mathbf C(F)\|_2&=o(1),\\
 \|\omega_H\|&=l+c^2-2cm+o(1).
 \end{aligned} \tag{1}
$$

Additionally the following upper bounds have absolute implied constants, with the limits taken for fixed $f,c$:

$$
 \begin{aligned}
 \limsup_X\max_{A'\in\{A,B\}}
   \left(\frac2X\sum_n\left|\mathbb E_{i\in A'}H(n-2^i)\right|^2\right)^{1/2}
           &\ll |\gamma|+\sqrt l+|c|,\\
 \limsup_X\sup_{\sum|b_h|^2\le1}
  \left(\int\left|\sum_{h\in S_X\cup\{0\}} b_h e(h\xi)\right|^2
                             d\omega_H\right)^{1/2}
           &\le \sqrt l+|c|.
 \end{aligned} \tag{2}
$$

The first bound is for the signed average, with absolute value **after** averaging.

## 2. Profiles supported strictly below the square root

First suppose $f$ vanishes for $v\ge v_0$ with $0<v_0<1/2$. For the step profile $\mathbf1_{[0,v]}$, $0<v\le v_0$, denote $J_{\mathbf1_{[0,v]}}$ by $J_v$. It is supported on odd $n\in I$ and equals $Y D_{n^v}(n)/(2\log n)$ there in [the unitary notation](UNITARY_NORMS.md#1-statement). We have $J_f=\int_0^{v_0}(-f'(v))J_v\,dv$.

For fixed $v,w>0$ in this range, uniformly for $0<|h|\le4\sqrt X$ even,

$$
 \begin{aligned}
 m_{J_v,J_w}(h)&=(1+O(1/Y)) B(h)+o(1),\\
 m_{F,J_v}(h)&=(1+O(1/Y)) B(h)+o(1).
 \end{aligned} \tag{3}
$$

Here and below the rate of convergence can depend on $v,w$. For the first line use the complete period calculation at $T=y^v$ and $T'=(y+h)^w$ in the overlapping interval. The rounding cost is at most $X^{2v_0-1}Y^{O(1)}$ by inclusion-exclusion and partial summation, exactly as in [the integer interval estimate](SMOOTH_END.md#4-the-integer-interval-with-space-below-the-cutoff), without the extra sieve. The complete main term, after taking out $Y^2/(4\log y\log(y+h))$, is

$$
                 \sum_{q\ {\rm odd}} a_q(T)a_q(T') c_q(h).
$$

For $q\le\min(X^v,X^w)\exp(-\sqrt Y)$ the [coefficient calculation](UNITARY_NORMS.md#2-complete-period-calculation) gives the same approximation $2\mu(q)/\varphi(q)$, because $\log(T/q),\log(T'/q)\ge\sqrt Y$. The absolute tail saves every power of $Y$ by [the local product estimate](EVEN_SPECTRUM.md#5-individual-shifts-and-the-signed-fourth-moment) with this new cutoff. The sum is $4B(h)+o(1)$, as required. Uniformly even for $v,w$ tending to zero, the absolute coefficient estimate bounds the sum by $O(R(h))$, where $R(h)=|h|/\varphi(|h|)$. Indeed in the absolute Euler product the odd primes dividing $h$ have factors at most $1+1/p+O(1/p^2)$, and the others $1+O(1/p^2)$. The diagonal satisfies $|m_{J_v,J_w}(0)|\ll Y$ by (2) of [the period bound](SMOOTH_END.md#2-a-complete-period-bound-including-pinned-prime-powers) and the same rounding.

For the second line of (3) use [the unitary progression calculation](UNITARY.md#3-a-decomposition-by-powerful-moduli) on one shift, with
$W_d(p)=Y(\log(p^v/d))_+/(2\log p)$.
The same change of the endpoint and log argument costs a power saving. In that calculation take the powerful part $g\le Y^C$ for a sufficiently large fixed $C$. The modulus is then at most $Y^C(2X)^{v_0}$, so the ordinary maximal Bombieri–Vinogradov estimate suffices. The terms with $g>Y^C$ remain negligible by the same elementary count. The [Moebius convolution](UNITARY.md#4-the-complete-main-term) at $T=p^v$ gives $2B(h)+o(1)$ in the inner sum. This proves (3), including the factor $1/2$ in $W_d$. For $m_{J_v,F}$ use $-h$.

For either band, (3) and the bound uniform in $v,w$ show that the normalized squared norm of the average of translates of $J_v$ is $O(1)$ by the order estimate. The same holds for primes by the [upper sieve](DELETION.md#2-elementary-bounds-on-the-removed-data). Thus the cross averages in (3) are uniformly bounded even as $v,w$ approach zero by Cauchy–Schwarz. Integrating by dominated convergence, the main terms for $P(J_f)$ and for either orientation of $P(F,J_f)$ are $\gamma^2\beta_X$ and $\gamma\beta_X$, respectively.

## 3. The Gaussian part

Define $Z_v$ as [the Ramanujan comparison](RESIDUAL.md#2-half-of-the-gaussian-law) with $Q_2$ replaced by $X^v\exp(-\sqrt Y)$, and take the empty sum if the upper cutoff is smaller than $Q_1$. For fixed $v,w>0$ the measures $\omega_{F,Z_v}$ and $\omega_{Z_v,Z_w}$ have total integrals tending to $v$ and $\min(v,w)$, respectively. All their Fourier coefficients at $0<|h|\le X^{3/4}$ are $O_A(Y^{-A})$ for each $A$. Indeed the calculation there only uses the upper cutoff as a bound on the moduli and in the reciprocal totient sum at zero. In the product of two different comparisons one takes the smaller upper cutoff. These nonzero coefficient bounds are uniform in $v,w$, and the masses of $\omega_{Z_v}$ are uniformly bounded.

With $t=Y\Re(a\bar d)$ and $s=Y(|a|^2+|d|^2)/2$ for the [two band phases](CLIPPING.md#1-notation), we have for fixed $v>0$

$$
          \|\omega_{J_v-Z_v}\|+
             \int (s-t)d\omega_{J_v-Z_v}=o(1). \tag{4}
$$

For clarity, remove $Y/\log n$ first, at cost $O(1/Y)$ in the ordinary mean square normalized by $X$, since $m_{J_v,J_v}(0)=O(Y)$. This cost remains $O(1/Y)$ after a difference of two band averages. For $D_{y^v}/2-Z_v$ on the full period, with the odd and interval restrictions understood separately, the residual coefficients $r_q$ satisfy $\sum q|r_q|^2\ll_v \sqrt Y$ by the proof of (5) in [the complete-period calculation](UNITARY_NORMS.md#2-complete-period-calculation), with the new upper cutoff. The ratio $y^v/(X^v e^{-\sqrt Y})$ is at most $2e^{\sqrt Y}$. The signed band difference gains $O(1/Y)$ in the complete-period squared norm by the orbit calculation there. In expanding the two norms on the integer interval, all rounding costs are $X^{2v_0-1}Y^{O(1)}$. In each main term the log cutoffs for translated sequences can be moved to the common center and the endpoint shifts dropped at cost $X^{-1/2}Y^{O(1)}$, by [the moving cutoff argument](UNITARY_NORMS.md#5-returning-to-the-moving-cutoff). Parseval and $s-t=Y|a-d|^2/2$ prove (4).

Both terms in (4) are uniformly bounded even for small $v$ by the bounds in §2 and the Fourier estimates for $Z_v$. Integrate the comparison using the triangle inequality and dominated convergence, writing $Z_f=\int(-f'(v))Z_v\,dv$. We get (4) with $J_f,Z_f$. The integrals of $\omega_{F,Z_f}$ and $\omega_{Z_f}$ tend to $m$ and $l$, because
$\int_0^{v_0}(-f'(v))v\,dv=m$ and
$\min(v,w)=\int_0^{v_0}\mathbf1_{u\le v}\mathbf1_{u\le w}\,du$.
Both measures still have the same rapid decay of nonzero coefficients.

It follows that $\|\omega_{J_f}\|\to l$ and $\int d\omega_{F,J_f}\to m$. For either band the diagonal in the squared norm for $J_f$ is therefore $O(l)+o(1)$ and the off-diagonal is $O(\gamma^2)+o(1)$ by integrating (3). In the second bound in (2) the off-diagonal for $J_f$ is $o(1)$ because the individual nonzero correlations are $O_f(1+\log Y)$ and $|S_X|=o(Y/\log Y)$. The same argument applies to $F$ by the upper sieve. This proves (2).

Apply the [half-Gaussian argument](RESIDUAL.md#2-half-of-the-gaussian-law) to $\omega_{F,Z_f}$ and $\omega_{Z_f}$, now with coefficients $m$ and $l$. For the ramp the factor $1/2$ is included in $g$. The moving upper cutoff at $0.38605Y$ is harmless by the fourth moment on the $Z_f$ side and Cauchy–Schwarz as in [the two negative tests](EVEN_SPECTRUM.md#3-both-negative-tests). For the clipped vector the contribution of either measure tends to zero in Euclidean norm by [the joint approximation argument](EVEN_SPECTRUM.md#4-the-whole-clipped-vector). Thus expanding the square for $Z_f-cF$ gives the last three formulas of (1) for that sequence.

Replacing $Z_f$ by $J_f$ costs $o(1)$ by (4). Indeed the negative integrands are bounded by $(s-t)/2$ before the factor $1/2$. In the vector estimate, the difference of two squared amplitudes tested against $G[t]_5$ is bounded by Cauchy–Schwarz, using (4) without the multiplier on the difference factor and the bounded Gram norms of $J_f,Z_f,F$ on the other factor. This proves (1) for the shorter profiles.

## 4. Reaching the endpoint

For $f$ as in §1 multiply it by the linear cutoff $\chi((1/2-v)/\eta)$ from [the final decomposition](SMOOTH_END.md#5-summing-the-scales). This new profile vanishes for $v\ge1/2-\eta$. The difference is supported within $2\eta$ of the endpoint and its derivative has bounded supremum and variation uniformly in small $\eta$, since $f(1/2)=0$. Its $\mathcal L$ cost in the upper limit is $O_f(\sqrt\eta)$ by that decomposition.

The ordinary and signed band norms, the Gram norms and the weighted norm with $s-t$ are all bounded by absolute multiples of $\mathcal L$. The corresponding norms for $F$ are bounded. By Cauchy–Schwarz, the effects on $P$, on both versions of the negative test, on the mass and on the whole clipped vector tend to zero as $\eta\to0$. The scalar parameters $\gamma,m,l$ converge to the claimed values. Taking the limits in that order proves (1) and (2).
