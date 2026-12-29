# Synchronized sampling and a numerical layer bound

This note gives a conditional bound for the part of the negative integral away from the central scale. It records the transfer estimates as hypotheses and spells out the calculation that uses them. The construction follows the approach to lacunary sums in [Han, §§5–7 and Appendix C](https://hexagonmath.org/pdf/2612.06076v1), with a pair of exponent windows.

## 1. Sampling

Keep the two exponent bands from the [problem statement](README.md#the-question). In this file $B$ denotes a period parameter. Use the words “low” and “high” for the two bands. Let

$$
 b=\operatorname{lcm}(1,\ldots,B),\qquad
 W=2\operatorname{rad}(2^b-1),\qquad R=W/\varphi(W).
$$

Here $\operatorname{rad}$ takes the product of the distinct prime divisors. Choose $t\bmod b$ uniformly, then choose $i$ from the low band and $j$ from the high band independently within that same class. Consequently $D=2^j-2^i$ is divisible by $W$. Each class is nonempty for sufficiently large $X$ with $B$ fixed.

For any unit class $r\bmod W$ put

$$
 H_r=\mathbf1_{I\cap(r+W\mathbb Z)},\quad
 P_r=(Y/R)H_r\mathbf1_{\mathbb P},\quad
 F_r=P_r-H_r,\qquad d\mu=(W/X)|\widehat F_r|^2d\xi .
$$

Use $a_t,d_t$ for the corresponding conditional means of $e(2^i\xi),e(2^j\xi)$. Define

$$
 z=\mathbb E_t d_t\overline{a_t},\quad
 u_b=\Re z,\quad m=\mathbb E_t(|a_t|^2+|d_t|^2)/2,\quad
 N=\mathbb E_t|a_t-d_t|^2/4.
$$

Thus $|z|\le m$ and $N+u_b\ge0$. Write $d=(-u_b)_+$ for the nonnegative quantity to be integrated. For $W\mid v$ let

$$
 C_r^+(v)=\frac WX\mathbb E_{i,j}\sum_n P_r(n)P_r(n+D+v),
 \qquad
 C_r(v)=\tfrac12(C_r^+(v)+C_r^+(-v)).
$$

By Plancherel and the fixed-modulus prime number theorem, uniformly for $|v|\le2\sqrt X$,

$$
 C_r^+(v)=1+\Re\int e(v\xi)z(\xi)\,d\mu(\xi)+o_X(1).
$$

Indeed, translating $H_r$ leaves its residue class unchanged. The endpoints contribute $O_B(Y^2/\sqrt X)$ and the centered mean tends to zero. Failure of the independent lower bound along a sequence forces $C_r(0)\to0$ along that sequence for every fixed $B,r$. All counts are nonnegative and imposing these restrictions costs at most a fixed factor.

Write $\limsup_*$ for $\limsup_{B\to\infty}\limsup_{X\to\infty}\max_r$ and analogously for lower limits using $\min_r$.

## 2. The layer hypotheses

For any positive $A_X\to\infty$ put $\Delta_X=A_X(\log Y)^3/Y$. The conditional estimate is

$$
 \boxed{\limsup_*\int_{m\ge\Delta_X}d\,d\mu\le0.974207096998.} \tag{1}
$$

The following are precisely the bounds used in summing the layers. See also [the input list](INPUTS.md#synchronized-sampling).

1. For every fixed $\eta>0$, $\limsup_*\mu\{d\ge\eta\}\le4.123$. For every fixed $\epsilon>0$, $\limsup_*\mu\{d>0.322522+\epsilon\}=0$.
2. For each row of [the table in the checker](check_layers.py), with the parameters defined below, assume the transfer bound

$$
  \limsup_*\mu\{d\ge s\}\le
                 D_t\max\left(\frac{127}{16},\frac{2}{3t}\right). \tag{2}
$$

3. With absolute implied constants except where indicated, assume for $0<\alpha\le1$ and fixed $A_0\ge1$ that

$$
\begin{aligned}
 \sup_B\limsup_X\max_r\mu\{m\ge\alpha\}&\ll 1/\sqrt{\alpha},\\
 \limsup_X\max_r\int_{A_0(\log Y)^3/Y\le m\le\alpha} m\,d\mu
      &\ll\sqrt{\alpha}+O_B(1/A_0).
\end{aligned}
$$

In the second line the constant on $\sqrt\alpha$ is uniform in $B$ and the constant in $O_B$ is independent of $\alpha,A_0$. These are moving-level inputs, separate from (2).

### Parameters behind (2)

The variable $t$ here is a sieve exponent, independent of the position-class label in §1. For $h=(1+t)/2$ take the step function $c$ from the corresponding [Han score table](https://github.com/AolinHAN/Linnik-Goldbach-K3/blob/70309482945fc9009e916425d70f4536e67680e5/cert/scores.txt), vanishing at and above $h$. The simplex quantity used is

$$
\begin{aligned}
 {\cal R}(x_1,\ldots,x_k)&=\mathbf1_{k=1}
 -\sum_{J\subseteq\{1,\ldots,k\}}(-1)^{|J|}
                  c\left(\sum_{j\in J}x_j\right),\\
 D_t&=\sum_{k=1}^{\lfloor1/t\rfloor}\frac{1}{k!}
   \int_{\substack{x_i\ge t\\\sum x_i=1}}{\cal R}(x)^2
       \frac{dx_1\cdots dx_{k-1}}{x_1\cdots x_k}.
\end{aligned}
$$

Eliminate the last variable by the sum condition. For $k=1$ the term is $(1-c(0))^2$. The numerical values are upper bounds from column 5 of the [source data](https://github.com/AolinHAN/Linnik-Goldbach-K3/blob/70309482945fc9009e916425d70f4536e67680e5/cert/results/integrals.txt).

The proposed transfer uses the weight $U_t=(Y/R)H_r\mathbf1_{p_-(n)\ge X^t}$, where $p_-$ is the smallest prime factor, and the divisor sum $Z_t=U_t\sum_{l\mid n}\mu_{\rm M}(l)c(\log_X l)$. Write $P_r-Z_t=U_t q_t$. The squared norm of $q_t$ with weight $U_t$ leads to $D_t$ by ordering the factors of squarefree integers. The route to (2) requires two further estimates.

* On the frequency region of interest, the pairing of $Z_t$ with a localized part of $F_r$ must be negligible.
* For the same test vector $v$, the weighted mean square $\langle U_t,|v|^2\rangle$ must be bounded by $(2/z_0)\|v\|_2^2+o(1)$ for $z_0<\min(3t,32/127)$, with inner products normalized by $W/X$.

Given these estimates and the simplex bound, Cauchy–Schwarz gives $2\Re\langle P_r-Z_t,v\rangle-\|v\|_2^2\le 2D_t/z_0+o(1)$. A frequency cutoff $\psi$ in $[0,1]$, equal to one on the target set, produces the nonnegative multiplier $2\psi-\psi^2$ for $v=\psi F_r$ after discarding the fixed-class term. The limit in $z_0$ gives the factor in (2). This argument requires valid approximation of localized vectors in both estimates. The numerical table does not prove those estimates.

## 3. Two choices of frequency test

The objective is a nonnegative trigonometric majorant $G$ for $\{d\ge s\}$ at each scale $X^\gamma\le Z\le X^{t+\epsilon}$, with fixed small $\gamma>0$. The design calls for $\int G\le Z^{-1-\epsilon}$ and $\sum_j|\widehat G(j)|\le Z^{1-\epsilon}$. The following strict tests determine which parameters are used. They are checked separately from the analytic transfer.

**Direct word counting.** The test is $s>0.099522+0.892\max(1/6,t)$. The underlying entropy bound has the form $-u_b+0.223\mathcal H\le0.545522$, where $\mathcal H$ is the sum of the two per-bit conditional entropy bounds in base two. The test makes $\mathcal H/2<\min(1-2t,4t)$. This entropy bound is an input to the direct construction.

**Hermite polynomials.** Take $0<\beta<1/3$ and put

$$
\begin{aligned}
 C&=\log(2)/0.852,\quad A=Cs,\quad v=(1-\beta)/(1-2\beta),\\
 H(\beta)&=\log v-\beta\log(v(v-1)/2),\\
 J&=A-\sqrt{A(A-2\beta)}
 +2\beta\log\frac{\sqrt A+\sqrt{A-2\beta}}{\sqrt{2\beta}}-0.00192C .
\end{aligned}
$$

The tests are $2\beta<A$, $H(\beta)<4t\log2$ and $J>2t\log2$. The additional entropy bound used in this design is $N+0.426\mathcal H\le0.85392$.

Here is how the constants enter. In two windows with a total of $n$ binary digits project the difference of their phase vectors onto a unit vector, with a factor $1/2$, and take its real part $x$. Then $x^2\le N$ for the window vectors. The entropy bound gives $\mathcal H/2\le1-(x^2-0.00192)/0.852$. The monic polynomials used for the test obey

$$
 P_0=1,\qquad P_1=x,\qquad
 P_{j+1}=xP_j-\frac{j}{2nC}P_{j-1}.
$$

For a level $r$ just below $\sqrt s$, the recurrence for successive ratios at $r$ uses the positive root $(r+\sqrt{r^2-2z/C})/2$ at $z=(j-1)/n$. The expression $J$ measures the resulting exponential gain after normalization and the entropy loss. The support estimate $H(\beta)$ uses the fact that a shortest signed binary expansion may be chosen with nonzero digits nonadjacent. For digit weight $\rho=v(v-1)/2$, the weighted count satisfies $S_j=S_{j-1}+2\rho S_{j-2}$. Its growth rate is $v$. At degree $\lfloor n\beta\rfloor$, the count is bounded up to subexponential factors by $v^n\rho^{-n\beta}$.

The [integer grid program](hermite_entropy.c) tests the potential bound for the Hermite case. It uses 34 radius nodes and 240 angle nodes. For neighboring phase means of radii $s_1,s_2$, with angle mismatch $\delta=2\arg a_j-\arg a_{j+1}$ reduced to absolute circular distance, the local entropy cost is estimated through

$$
 Q=\sup_{a,b\ge0}
 [4s_1(a\cos(\delta/2)+b\sin(\delta/2))
       -2a^2(1+s_2)-2b^2(1-s_2)] .
$$

For feasible means $0\le Q\le1$. The upper bound uses the binary entropy of $(1+\sqrt Q)/2$. The grid propagates upper estimates of this cost for both bands together with $(x^2+y^2-2xy\cos\theta)/4$ at radii $x,y$ and angle difference $\theta$. The target residual is at most $0.853900$ before the angular allowance $\pi^2/(16\cdot240^2)$. The arithmetic check and the passage from finite grids to arbitrary phase distributions are distinct steps.

## 4. Summing the levels

Each row stores $800t$, $10^{10}\overline D_t$, $10^6\beta$, $10^6s$ and $10^6M_s$, with $D_t\le\overline D_t$. A zero in the third column denotes a direct word test. The last column rounds the mass bound in (2) upwards.

| $s$ | $t$ | Test | $\overline D_t$ | $M_s$ |
| ---: | ---: | --- | ---: | ---: |
| 0.141356 | 0.0750 | Hermite | 0.4043785322 | 3.594476 |
| 0.176914 | 0.1000 | Hermite | 0.3550599469 | 2.818289 |
| 0.215053 | 0.1250 | Hermite | 0.3126137288 | 2.481372 |
| 0.248190 | 0.1650 | Direct | 0.2550871970 | 2.024755 |
| 0.277924 | 0.2000 | Direct | 0.1915633759 | 1.520535 |
| 0.320294 | 0.2475 | Direct | 0.0784052536 | 0.622342 |

First restrict to $d\ge\eta$ with $\eta$ fixed below the first threshold. Start the layer sum at zero with cap $4.123$. At each successive threshold replace the cap by $M_s$. End at $0.322522+\epsilon$ using the fixed upper cutoff and then let $\epsilon\downarrow0$. For $0\le p\le q$ the elementary inequality

$$
 (d-p)_+\le(q-p)\mathbf1_{d>p}+(d-q)_+
$$

bounds each slice by its width times the cap **at the left endpoint**. There are 62 intermediate thresholds, with 28 Hermite and 34 direct tests. The resulting 63 products, after multiplying both widths and caps by $10^6$, sum to $974207096998$. The [Lean integer calculation](DyadicChecks.lean) and the [Python checker](check_layers.py) agree.

For $d<\eta$ and $m\ge\Delta_X$, split at $m=\alpha$. The smaller values cost at most $O(\sqrt\alpha)+O_B(1/A_0)$ in the $X$ upper limit for any fixed $A_0$, since $A_X\to\infty$. The larger values cost $O(\eta/\sqrt\alpha)$. Send $A_0$ to infinity at fixed $B$, then take the outer upper limit and let $\eta,\alpha$ tend to zero in that order. This proves (1) under the stated hypotheses.

For the short-set application one needs a fixed factor instead. Choose $\alpha$ small, then $\eta$ small, then a sufficiently large fixed $B$, and finally $A_0=A_B$ large. The strict difference $0.97421-0.974207096998>0$ ensures, for all sufficiently large $X$ and every unit class,

$$
 \int_{m\ge A_B(\log Y)^3/Y}d\,d\mu\le0.97421 .
$$

This is the form used in [the shift argument](SHIFTS.md).
