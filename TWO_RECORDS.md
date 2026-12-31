# Entropy for two synchronized runs of bits

We give simultaneous bounds for two vectors of first moments of the doubling map. Each vector has one coordinate for each position modulo a fixed period $b$. The point of using two costs is that two rational records can charge different parts of the two runs at different rates. See [Coupled phases](COUPLED_PHASES.md) for the prime estimate.

## 1. The estimates

Use $e(x)=\exp(2\pi i x)$. For each of two runs tending to infinity take a set of distinct binary words with one arbitrary continuation per word. Positions are numbered consecutively, with arbitrary initial offsets. At a position the phase is $e(x)$ where the binary fraction $x$ starts with that bit. Average the phases over each position class $t\bmod b$. Suppose the resulting vectors converge uniformly over each set of words to $a,d$ respectively. Let $H_a,H_d$ be limiting base-two logarithms of the two cardinalities divided by their respective lengths, passing to a subsequence as needed. The runs need not have the same length. Put
$$
 z=\mathbb E_t a_t\overline{d_t},\qquad
 g_0(z)=-\Re z,\qquad g_1(z)=\Im z-0.08\Re z .
$$
Conjugating both vectors gives the reflected bound as well. Negating the binary fractions can use either expansion at dyadic endpoints. Equivalently all the estimates below cover the reflected observable by changing angle signs.

We prove
$$
 \begin{split}
 g_0(z)+0.223(H_a+H_d)&\le0.5455,\\
 g_1(z)+0.260(H_a+H_d)&\le0.6342 .                              \tag{1}
 \end{split}
$$
For $k=0,1$ set $\lambda_0=0.390,\ \lambda_1=0.280$. For $i,j\in\{0,1,2\}$ we also prove
$$
 g_k(z)+\frac{\lambda_k}2(iH_a+jH_d)\le C^{(k)}_{ij},\qquad
 \begin{aligned}
 10^4C^{(0)}&=\begin{pmatrix}
 5000&5174&6222\\5174&5298&6397\\6222&6397&7811
 \end{pmatrix},\\
 10^4C^{(1)}&=\begin{pmatrix}
 4850&5183&5922\\5183&5909&6310\\5922&6310&6485
 \end{pmatrix}.
 \end{aligned}                                                    \tag{2}
$$
All estimates are independent of $b$. Passing to the limit here always keeps $b$ fixed.

## 2. When one cost vanishes

To charge only the first word, fix one representative of the second set. Repeat its bits cyclically, truncating at a multiple of $b$ first. This changes its class means by $o(1)$, since altering a continuation changes the sum of absolute phase errors on a preceding run by at most $2\pi$. Choose the starting point in this cycle uniformly among positions matching the initial class of the first word. For any first word subtract the resulting binary fraction from that of the first word, modulo one. Its orbit now consists of the first phases times the conjugates of the aligned second phases. Averaging over the starting point and positions gives $z+o(1)$ uniformly. Class sizes differ by at most one.

With both costs zero, every such difference orbit has limiting means in the [doubling polygon, §1](DOUBLING_POLYGON.md#1-five-directions). The maximum of $g_1$ there is $0.48185$ and that of $g_0$ is at most $1/2$. For a positive cost $c$ on the first word, take $\tau>0$ with $c\tau\le\log 2$. The [pressure inequality](BINARY_PRESSURE.md#1-a-finite-family-of-entropy-bounds) for the observable $\tau g_k$ gives
$$
 \sum_x\exp\left(\tau\sum_{r=0}^{n-1}g_k(e(2^r(x-y)))\right)
             \ll_\tau \exp(n p)
$$
for each fixed starting fraction $y$ and first run of length $n$. Here $x$ ranges over the first representatives. A translated half-open binary interval of length $2^{-n}$ meets at most three original cells, allowing either endpoint convention. The bounded error for continuations therefore suffices to apply the pressure bound. Jensen over $x$ and $y$ gives $\tau g_k(z)+(\log 2)H_a\le p$ in the limit. The [check](check_coupled_phases.py) certifies these values using the outward bounds and the logarithmic interpolation from the pressure proof.

| $k$ | $c$ | $\tau$ | upper bound for $10^8p$ |
|---|---|---|---|
| 0 | 0.195 | 3.5546 | 183787100 |
| 0 | 0.390 | 1.7773 | 110530300 |
| 1 | 0.140 | 4.9500 | 256347600 |
| 1 | 0.280 | 2.4750 | 146472600 |

For a cost on the second word subtract in the other order and reflect the observable. Translation still has bounded multiplicity. This proves (2) when $ij=0$.

## 3. Conditional signs

Write $H(v)=H_2((1+\sqrt v)/2)$ where $H_2$ is binary entropy. This is concave and decreasing by its [power series](PERIODIC_SPECTRUM.md#1-one-run-of-bits). For a sequence $a$ let $s=|a_t|,\ l=|a_{t+1}|$, $\delta=2\arg a_t-\arg a_{t+1}$ modulo $2\pi$, with arbitrary angles at zero. Denote the circular distance from $\delta$ to zero by $d_0\in[0,\pi]$. Define
$$
 Q(s,l,d_0)=\sup_{A,B\ge0}
 \big\{4s(A\cos(d_0/2)+B\sin(d_0/2))-2A^2(1+l)-2B^2(1-l)\big\}.
$$
Then $Q\le1$ at each position class and $H_a\le\mathbb E_t H(Q)$. The analogous bound holds for $d$.

Indeed append zeros, use the uniform distribution on the first word set and read the bits backwards. For a uniform position in class $t$, condition on the position and suffix strictly after that bit. The phase $U$ is known up to sign. Rotate it so that its second moment is nonnegative real. Conditional on the information just specified, write the rotated phase as $\pm(C+iS)$ and let $\rho$ be the conditional mean of that sign. In the limit the second moment is $l$ in the rotated coordinates, since squaring the phase advances one position. Thus the limits of $\mathbb E C^2,\mathbb E S^2,\mathbb E CS$ are $(1+l)/2,(1-l)/2,0$ respectively. The limiting absolute values of $\mathbb E\rho C,\mathbb E\rho S$ are $s\cos(d_0/2),s\sin(d_0/2)$ with the corresponding rotation. When $l=0$ one can rotate by the selected limiting angle instead.

Use the nonnegativity of $\mathbb E(\rho\pm 2AC\pm 2BS)^2$ with either choice of each sign to obtain $Q\le\liminf\mathbb E\rho^2$. One may take limits for fixed $A,B$ before taking the supremum, including at $l=1$. The entropy chain rule and Jensen for $H$ prove the assertion, since the conditional bit entropy is $H(\rho^2)$. Truncation of the continuation and missing successors change class means by $o(1)$.

## 4. Two positive costs

At a position write $s=|a_t|,\ r=|d_t|$ and $\theta=\arg a_t-\arg d_t$. Primes denote successors. Thus $\theta'=2\theta-\delta_a+\delta_d$. For $c>0$ write $c[s,l,\delta]=cH(Q(s,l,|\delta|))$, with circular distance understood. We want a bounded function $U$ such that for all feasible transitions
$$
 g_k(sr e^{i\theta})+c_a[s,s',\delta_a]+c_d[r,r',\delta_d]
       + U(s',r',\theta')-U(s,r,\theta)\le C .                      \tag{3}
$$
Taking a periodic average cancels the last two terms. Reflection changes the sign of the imaginary part without changing the cost. Swapping the two sequences and conjugating both preserves $z$, so either order of unequal costs is available.

Use $M=34,\ N=240$ with radial nodes $R_i=i(2(M-1)-i)/(M-1)^2$ for $0\le i<M$ and angular nodes $\theta_j=2\pi j/N$. All tables are extended by linear interpolation in each variable separately. Values in the [C program](sync_entropy.c) are integers in units of $10^{-6}$.

**A cost table.** In each cell of $(s,l,|\delta|)$ select rational nonnegative $A,B$ in the display for $Q$. Replace the sine and cosine there by chords between lower bounds at the endpoints. Both functions are concave on this half-angle range. This yields a separately affine lower bound $w$ for $Q$. For $0<m<1$, concavity gives
$$
 c[s,l,\delta]\le c\left(H(m^2)+
             \frac{\log_2((1+m)/(1-m))}{4m}(m^2-w)\right)
$$
wherever $Q\le1$. Round the eight vertex values upward. At each node keep the maximum over adjacent cells and $-6$. The resulting interpolated table $C_c$ is an upper bound throughout the feasible region, including feasible points in cells containing infeasible ones.

**One maximization.** For any node table $U$ form
$$
       V_{ijk}=\max_{l,h}\{(C_c)_{il,|h|}+U_{jl,k+h}\}.
$$
Angle indices are cyclic. After interpolation we have
$$
       V(s,r,x)\ge c[s,l,\delta]+U(r,l,x+\delta).
$$
To see this, round each of the three radii independently to neighboring nodes with its linear interpolation probabilities. In grid units round the angles $x,x+\delta$ by adding the same uniform number in $[0,1)$ and taking floors. The difference has the correct mean and lands on the neighboring integers of the unrounded difference. Hence the desired inequality follows by taking expectations. Apply this operation with $c_d$ first, then with $c_a$, giving a table $W$. At $(s,r,2\theta)$ use increments $-\delta_a$ in the outer step and $\delta_d$ in the inner step. This bounds both costs plus $U(s',r',\theta')$.

**A residual test.** At fixed radial nodes let $S_j$ and $T_j$ bound $g_k+W(s,r,2\theta)$ from above at $\theta_j$ and at the midpoint to $\theta_{j+1}$ respectively. Both evaluations use nodes of $W$. Put
$$
 D_j=\max(0,T_j-\lfloor(S_j+S_{j+1})/2\rfloor),\qquad
 B_j=S_j+\max(D_{j-1},D_j)
$$
in integer units. The interpolant of $B$ bounds all endpoint and midpoint values. On a half-cell $W(s,r,2\theta)$ is affine in angle, and the second derivative of the observable has absolute value at most $1.004$. The extra error is at most $1.004(\pi/N)^2/8<0.000022$. In the radial variables the observable is separately affine. Thus the largest node difference $B_j-U_{ij'j}$, plus the 22-unit allowance, bounds the entire left side of (3).

| $k$ | $1000c_d$ | $1000c_a$ | candidates | observed upper residual in millionths before allowance |
|---|---|---|---|---|
| 0 | 195 | 195 | 38 | 529740 |
| 0 | 195 | 390 | 38 | 639650 |
| 0 | 390 | 390 | 38 | 781008 |
| 0 | 223 | 223 | 45 | 545408 |
| 1 | 140 | 140 | 44 | 590789 |
| 1 | 140 | 280 | 38 | 630860 |
| 1 | 280 | 280 | 40 | 648428 |
| 1 | 260 | 260 | 40 | 634094 |

These imply (1) and the rest of (2). The search starts at zero and tests the residual **before** changing $U$ using that residual. No assertion about convergence of the iteration is needed. A row is skipped only when its upper bound is already at most the current minimum of the row of maxima.

## 5. Rounding

The [driver](check_coupled_phases.py) compiles the C file in a temporary directory. For the cost bound, floating point proposes $A,B,m$ only. These are rounded to multiples of $10^{-5},10^{-5},10^{-3}$ respectively, with checked ranges. The program uses the following rational enclosures.

* The trigonometric scale is $10^9$. Machin's identity with 22 terms for each arctangent, argument rounding down at $10^{-20}$ and Taylor polynomials through degree 29 on the first quadrant give combined error below $10^{-18}$. The axes and exact halves are handled separately. Lower endpoints suffice for the cost and the negative cosine, and one unit is added for an upper bound on sine in $g_1$.
* Split powers of two from the logarithms and use $2\sum_{i=1,3,\ldots,45}v^i/i$ for the remaining natural log, with $v=(x-1)/(x+1)\in[0,1/3]$. The tail is below $10^{-20}$. Both directions of the tangent slope are retained at scale $10^9$. Round $w$ down at scale $10^8$ before choosing the required slope endpoint.
* In the fixed point products the radius numerator is at most $1089$, the tangent parameters $A,B$ have numerators at most $200000$ and $m$ has numerator between 1 and 998. The larger products use signed 128-bit integers. For example the scaled tangent numerator before division has magnitude below $10^{30}$. The iterated tables satisfy $|U|<60$ and $-6\le C_c\le3$, giving $-72\le W\le66$. All additions in the two maximizations and the residual test fit signed 32-bit integers.

The estimates in this file concern words. The analytic application also needs the rational count and the prime estimates.
