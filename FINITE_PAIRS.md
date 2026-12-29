# Individual even differences with finite layers

The [nonnegative weights](OCCUPANCY.md) also allow a comparison at **each** nonzero even difference up to a fixed power below $X$. This includes a mixed estimate in which one argument is a prime. The main tool is a gain from the width of the support of the divisor profile near the square-root cutoff.

## 1. Results

Use the definitions $U_r,V_r,D_r=V_{r+1}-V_r$ from [the occupancy calculation](OCCUPANCY.md). In particular, $D_r$ uses only integers with at least two and at most $r+1$ distinct prime factors and weights them by $Y/2$ times the probability of first completing the collection on the last draw. For $0<\epsilon<1$ write $\sup_h$ for the supremum over even $0<|h|\le X^{1-\epsilon}$. Use $m_{A,B}(h)=(2/X)\sum_n A(n)B(n+h)$, $m_A=m_{A,A}$, $F=(Y/2)\mathbf1_{I\cap\mathbb P}$ and

$$
 B(h)=\prod_{p>2}\left(1-\frac1{(p-1)^2}\right)
                \prod_{\substack{p>2\\p\mid h}}\frac{p-1}{p-2}.
$$

This is comparable to $R(h)=|h|/\varphi(|h|)$ with absolute constants, by multiplying the convergent factors at the primes not dividing $h$.

**Theorem.** For each fixed integer $r\ge2$,

$$
 \begin{aligned}
 \limsup_X\sup_h\left|\frac{m_{V_r}(h)-m_F(h)}{B(h)}-r(r-2)\right|
                 &\ll r^4 2^{-r},\\
 \limsup_X\sup_h\left|\frac{m_{F,V_r}(h)+m_F(h)}{B(h)}-r\right|
                 &\ll r^2 2^{-r},\\
 \limsup_X\sup_h\left|\frac{m_{F,D_r}(h)}{B(h)}-1\right|
                 &\ll r^2 2^{-r},\\
 \limsup_X\sup_h\left|\frac{m_{D_r}(h)}{B(h)}-1\right|
                 &\ll r^4 2^{-r}.
 \end{aligned} \tag{1}
$$

The constants after taking the limits are absolute. Reversing $h$ gives the other orientation. In particular the last two counts are bounded below by $B(h)/2$ for all sufficiently large fixed $r$ and then all sufficiently large $X$, simultaneously for the stated $h$. This proves a positive lower bound on actual numbers of pairs at each such difference, of order at least $X B(h)/Y^2$, since all weights are bounded by $Y/2$. The implicit constants here give no explicit smallest rank.

For the first two lines the unknown $m_F(h)$ remains in the formula. In particular these lines do not evaluate the number of twin primes. The last two lines involve $D_r$, which never takes a nonzero value on a prime.

## 2. A width saving in the conditional norm

Use the notation of [the absolute estimate](SMOOTH_END.md). Let $f$ be supported on an interval $[u,u+L]\subset[0,1/2]$, where $L\le5\delta$ and $Y^{-3/4}\le\delta\le1/4$. For odd squarefree $Q\le X^2$ we strengthen (2) of that note to

$$
 \mathbb E_* |J_f^{(Q)}(y;n)|^2\ll
               \delta Y A_f^2 (Q/\varphi(Q))^2 .\tag{2}
$$

All shifts of the profile to the left, truncated at zero, satisfy this estimate as well.

To prove (2) write the profile as an integral of step profiles against $-df$. Write $a_q^{(Q)}(T)$ for the Ramanujan coefficient with excluded primes and put
$H(q)=2^{\omega(b(q))}(q/\varphi(q))^2$ as in [the coefficient calculation](UNITARY_NORMS.md#2-complete-period-calculation). For $u>\delta$, $T=y^v$, $u\le v\le u+L$, $(q,Q)=1$ and $q\le y^{u-\delta}$ we have, for every fixed $A>0$,

$$
 a_q^{(Q)}(T)=\frac{2Q}{\varphi(Q)}\frac{\mu(q)}{\varphi(q)}
       +O_A\left(Y^{-A}\frac Q{\varphi(Q)}\frac{H(q)}q\right). \tag{3}
$$

Here is the detail allowing $\delta$ to shrink. Write $u_q^{(Q)}(d)$ for the coefficients after multiplication by $\zeta(1+s)$ in that calculation. At $\sigma=1/\log Y$ the absolute Euler product satisfies

$$
 \sum_d\frac{|u_q^{(Q)}(d)|}{d^{1-\sigma}}
        \ll q^{\sigma-1} H(q)\frac Q{\varphi(Q)} Y^{O(1)}.
$$

Outside $2qQ$ use the absolutely convergent factors from the table, uniformly for $\sigma\le1/4$. At $p^e\parallel q$ the bound is $p^{-e(1-\sigma)}(1-p^{-1+\sigma})^{-2}$ with an extra factor 2 if $e\ge2$. At primes dividing $Q$ use $(1-p^{-1+\sigma})^{-1}$. The denominator losses are at most a power of $Y$, since there are $O(Y)$ exceptional primes and $\sum_{2\le j\le C Y} j^{-1+\sigma}\ll\log Y$. The product at $\sigma=0$ without absolute values gives the main coefficient in (3). In the sum weighted by $1/d$, the part with $d>T\exp(-\delta Y/2)$ saves $\exp(-\delta Y/(2\log Y))$ up to these polynomial factors. For smaller $d$ use the smoothed Moebius estimate with $\log(T/d)\ge\delta Y/2\ge Y^{1/4}/2$, proving (3).

For $u>\delta$ the main term of (3) cancels on integration because $f$ vanishes near zero. For $u\le\delta$ no such range is needed. The remaining denominators satisfy

$$
       q\ge y^{\max(0,u-\delta)},\qquad q/b(q)\le y^{u+L}.
$$

As in the proof of (5) of [the coefficient calculation](UNITARY_NORMS.md#2-complete-period-calculation), write $q=a r$ with $a$ powerful and $r$ squarefree coprime to $a$. For each $a$ the reciprocal sum over the allowed $r$, with weight $(r/\varphi(r))^4$, is $O(1+\delta Y+\log a)$. Multiply by $H(a)^2/a$ and sum. The absolute coefficient bound and orthogonality give (2).

Consequently both lines of (3) in [the pinned calculation](SMOOTH_END.md#2-a-complete-period-bound-including-pinned-prime-powers) gain a factor $\delta$ for functions with the above support. For the second line we use this statement for profiles with $A_f\le C\delta M$, $B_f\le C M$ and $M$ fixed, replacing $B_f$ on the right by $M$ up to a constant. If the shift $\theta$ of the pinned block is at most $\delta$, the profile difference has support of length at most $6\delta$ and size at most $\theta B_f$. The same proof of (2) allows $6\delta$. If $\theta>\delta$, apply (2) to the two translates separately and use $A_f\ll \theta M$. Finally, the terms with $d>X$ in the expansion of $U(n)$ can use the original bound without the width saving. Their cost has a factor $O(X^{-1/2})$ by inserting $d^{1/2}$ in the convergent series there, and $d\le X$ gives $Q\le X^2$ even on adjoining $p\le z$. This proves the claimed gain.

## 3. Mixed estimates on the integer interval

Let $f_\delta$ denote a piece from [the dyadic decomposition at the endpoint](SMOOTH_END.md#5-summing-the-scales) with derivative bound $M=1$. Thus $A_{f_\delta}\ll\delta$, $B_{f_\delta}\ll1$ and its support has length at most $4\delta$, with upper endpoint at most $1/2-\delta$. For $Y^{-3/4}\le d\le\delta$ put $z=X^{d/100}$ and use $W_z$ from [the positive-weight construction](SMOOTH_END.md#3-a-positive-weight-for-cauchyschwarz). With the sum restricted to odd $n,n+h$ in $I$, set

$$
        K_d(U;h)=\frac1X\sum_n |U(n)|^2\frac{W_z(n+h)}{W_z(n)} .
$$

Then, uniformly in the ranges under consideration,

$$
 \begin{aligned}
             K_d(J_{f_\delta};h)&\ll R(h)\frac{\delta^3}d ,\\
             K_d(F;h)&\ll R(h)/d .
 \end{aligned} \tag{4}
$$

For the first bound apply the proof of (6) in [the positive-weight construction](SMOOTH_END.md#3-a-positive-weight-for-cauchyschwarz), with the sieve parameter $d$ in place of $\delta$ there and the extra factor $\delta$ from §2 here. The resulting bound is $O(R(h)\delta(\delta^2+d^2)/d)$. Rounding is valid since the total exponent loss $9d/100$ from the additional tests is less than the margin $2\delta$ from the two divisors. The exponentially small rounding cost is absorbed in (4).

For primes use $W_z(n)=1$ on their support. Majorize the prime indicator by the nonnegative sieve $S_1(n)$ of (5) in [the positive-weight construction](SMOOTH_END.md#3-a-positive-weight-for-cauchyschwarz) with $z_0=X^{1/100}$, this time using **all** odd primes below $z_0$, with no omissions for $h$. Call this majorant $S^0(n)$. To treat $W_z(n+h)$ use the original sieve with omissions. The conditional estimate there reduces the complete expectation of their product to

$$
       \ll\frac{R(h)}{\log z}\mathbb E_* S^0(n)U(n)
                      \ll \frac{R(h)}{\log z\log z_0}.
$$

In fact the mean of $U$ is bounded by $\prod_{p>2}(1+1/(p(p-1)))$. Tilting by $U$ preserves independence and changes the probability of a hit at a prime of $U$ from $1/p$ to $p/(p^2-p+1)$. This lies between $1/p$ and $1/2$, and the sum on each sieve interval stays bounded. The same relative truncation estimate therefore gives $\mathbb E_* S^0 U\ll1/\log z_0$. Rounding costs at most $O(z_0^8 z^8 Y^2/X)$ even including the factor $Y^2/4$ in $F^2$. This proves (4). The same proof with the second sieve at the fixed upper limit $z_0$ in place of the integral for $W_z$ gives $m_F(h)\ll R(h)$.

The reciprocal weights in (4) cancel in Cauchy–Schwarz. For $Y^{-3/4}\le\delta\le\eta\le1/4$ we get, using $d=\delta$,

$$
 \begin{aligned}
 m_{F,|J_{f_\delta}|}(h)&\ll R(h)\sqrt\delta,\\
 m_{|J_{f_\delta}|,|J_{g_\eta}|}(h)&\ll R(h)\sqrt\delta\,\eta^{3/2}.
 \end{aligned} \tag{5}
$$

Here $g_\eta$ can be a piece of a different profile with the same unit bound. Both orientations are allowed. These are summable on dyadic scales.

For the unsplit remainder of [the endpoint decomposition](SMOOTH_END.md#5-summing-the-scales), write $\rho=Y^{-3/4}$. The support length is at most $4\rho$ and the $A$-size is $O(\rho)$. Use (2) with $\delta=\rho$ for the main term of the ordinary mean square and the discrepancy estimate in the proof of (9) of that note. The result is

$$
        \frac1X\sum_n |J_{\rm rem}(n)|^2
               \ll Y\rho^3+(1+\log Y)^5\rho^2 .
$$

The bound multiplied by $Y$ tends to zero. Thus the contribution paired with $F$ or with the absolute value of any full profile with derivative bound one is $o(1)$ by Cauchy–Schwarz and the ordinary $O(Y)$ mean square. This also applies to a profile with the final remainder removed.

Summing (5) proves for the original continuous profiles $f,g$ with derivative bounds $M_f,M_g$,

$$
 \begin{aligned}
 \limsup_X\sup_h \frac{m_{F,|J_f|}(h)}{B(h)}&\ll M_f,\\
 \limsup_X\sup_h \frac{m_{|J_f|,|J_g|}(h)}{B(h)}&\ll M_f M_g .
 \end{aligned} \tag{6}
$$

If $f$ is supported within $\eta$ of the cutoff then both bounds gain $\sqrt\eta$. In the second line, sum separately over scales of $g$ above and below each scale of $f$.

## 4. Main terms and completion

For these same profiles

$$
          \frac{m_{F,J_f}(h)}{B(h)}=f(0)+o(1),\qquad
          \frac{m_{J_f,J_g}(h)}{B(h)}=f(0)g(0)+o(1)                \tag{7}
$$

uniformly in $h$. First take both supports strictly below $1/2$. In (3) of [the short-profile calculation](SHORT_PROFILE.md#2-profiles-supported-strictly-below-the-square-root), allow $|h|\le X^{1-\epsilon}$. The shift of the endpoint and log arguments still costs $O(X^{-\epsilon+o(1)})$, and the bound on the number of prime divisors of $h$ is unchanged. For integration in the step parameters the second line there also has a uniform $O(R(h))$ bound: use the bounded smoothed Moebius sum and the absolute convolution bound at 1 in [the unitary main term](UNITARY.md#4-the-complete-main-term), which is $O(R(h))$ by its Euler factors. This works for every $1\le T\le\sqrt{2X}$. All progression and rounding errors are uniform for those step parameters within the shorter support. Divide by $B(h)$ and apply dominated convergence to the supremum of the absolute errors for positive step parameters. This proves (7) for short supports. For profiles reaching the endpoint use the same cutoff as in [the endpoint passage](SHORT_PROFILE.md#4-reaching-the-endpoint) and the saving in (6).

Use $V_r=J_{f_r}-cF+R_r$ from (2) of [the occupancy calculation](OCCUPANCY.md#3-removing-a-prime-power-term-at-the-cutoff). The derivative sizes of $f_r$ and $b_r$ are $O(r^2)$ and $O(r^2 2^{-r})$, respectively. The higher prime powers have negligible contribution even pointwise in $h$, since each term on the other side has size at most $X^{o(1)}$ for fixed $r$ by the divisor bound. Thus (6) bounds all terms containing $R_r$ by $O(r^4 2^{-r})$ in the normalized upper limit, improved to $O(r^2 2^{-r})$ against $F$. For the other terms (7) and $m_F(h)\ll B(h)$ give, writing $\gamma=r-a_r$ as before,

$$
 \begin{aligned}
 m_{J_{f_r}-cF}(h)&=c^2m_F(h)+(\gamma^2-2c\gamma+o(1))B(h),\\
 m_{F,J_{f_r}-cF}(h)&=-c m_F(h)+(\gamma+o(1))B(h).
 \end{aligned}
$$

This proves the first two lines of (1). Subtract the second line at successive ranks for the third. For the last apply the first calculation to the **difference** of the profiles at consecutive ranks before taking the square. The new $c$ is $O(r2^{-r})$ and the new $\gamma$ is $1+c$ in terms of that new $c$. The derivative bounds used for the errors remain valid up to absolute constants. This completes the proof.
