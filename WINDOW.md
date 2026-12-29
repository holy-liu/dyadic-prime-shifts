# An extra part of the Gaussian comparison above the square root

We construct two comparison weights. The first works for the centers and all the frequencies that arise in fixed moments of the two dyadic sums. The second works throughout the full range of shifts. We use a particular factorization in a convolution estimate of Lichtman. This allows a factor 2 in the prefix test on the prime factors of the modulus. The more restrictive construction in [I1](INPUTS.md#i1-comparison-weight-and-fourier-estimates) used a factor 3.

## 1. Result

Let $X$ be an integer tending to infinity, $I=[X,2X)\cap\mathbb Z$, $Y=\log X$, $f=Y\mathbf1_{I\cap\mathbb P}=2F$. Use the following inner product and Fourier transform for sequences extended by zero off $I$.

$$
 \langle a,b\rangle=\frac1{XY}\sum_{n\in I}a(n)b(n),
 \qquad \widehat a(\xi)=\sum_n a(n)e(n\xi),\qquad e(x)=e^{2\pi i x}.
$$

From every sequence of $X$ one can extract a subsequence and find real $M$ on $I$ such that

$$
 \langle f,M\rangle,\ \langle M,M\rangle\ \longrightarrow\ \theta,\qquad
 \frac1X\sum_n a(n)b(n+h)\ll_A Y^{-A}
 \quad(0<|h|\le H)
$$

for every fixed $A>0$ and $(a,b)=(f,M),(M,f),(M,M)$. There are two choices, with different weights.

| Profile | $H$ | Lower bound for $\theta$ |
| --- | ---: | ---: |
| Central | $X^{0.51}$ | $0.5023797$ |
| Full | $X$ | $0.5014088$ |

In both cases $\widehat M(k/W+v/X)=o(X)$ uniformly for fixed positive integer $W$, integer $k$ and bounded $v$. Thus $Z=M/2$ gives the mixed measures in the notation of [the comparison at level one half](RESIDUAL.md#2-half-of-the-gaussian-law). The full profile supplies the shift range in I1. The central one suffices for the [stronger bound for the full negative tail](WINDOW_TAIL.md).

## 2. The two sums

Put $Q_1=\exp(\sqrt Y)$, $Q_2=\sqrt X\exp(-\sqrt Y)$. With $\mu$ the Möbius function, $c_q$ the Ramanujan sum and $\varphi$ Euler's totient, define

$$
 M_0(n)=\sum_{Q_1<q\le Q_2}\frac{\mu(q)c_q(n)}{\varphi(q)},\quad
 L_z(n)=\sum_{d\mid n}\mu(d)(\log(z/d))_+,\quad
 B_P(n)=\frac{\mu(P)c_P(n)}{\varphi(P)}
  =\sum_{D\mid P}\frac{\mu(D)D}{\varphi(P)}\mathbf1_{D\mid n}
$$

for squarefree $P$. Here $M_0$ uses **all** denominators in its range. Write $s_b=\log_X b$. Set $N=20000$, $\tau=0.034$. Choose decreasing cell numbers $j_1>\cdots>j_k>\tau N$ and put $x_i=j_i/N$, $S=\sum_i j_i$. A product $P$ takes one prime with $s_p\in(x_i-1/N,x_i]$ from each of these cells.

Each triple $(l,h,k_0)$ in the following table assigns capacity $K=k_0/1000$ when $l<1000x_1\le h$. The first row applies in both profiles. Use just the continuation for the desired profile.

| Applies to | Triples |
| --- | --- |
| Both | $(0,120,554),(120,135,559),(135,145,567),(145,155,572),(155,165,577),(165,175,582),(175,185,587),(185,195,592)$ |
| Central | $(195,205,597),(205,210,602),(210,225,604),(225,233,594),(233,239,585),(239,243,579)$ |
| Full | $(195,201,587),(201,211,572),(211,219,560),(219,221,557)$ |

Require

$$
  \sum_{a<i}x_a+2x_i\le K\qquad(1\le i\le k).
$$

If some $0.073<x_i\le0.123$ use $\gamma_P=0.536$. Otherwise use $\gamma_P=0.528$. Set

$$
 l_P=\max(0,1/2-(S-k)/N),\qquad
 r_P=\min\{\tau,(K-S/N)/2,\gamma_P-S/N\}.
$$

Retain only $r_P>l_P$, and write $J_P=(l_P,r_P]$, $t_P=r_P-l_P$. Thus

$$
 1/2<s_P+t\le\gamma_P\quad(t\in J_P).
$$

Our extra weight and its main term are

$$
 T(n)=\sum_P B_P(n)A_P(n),\quad
 A_P=L_{X^{r_P}}-L_{X^{l_P}},\qquad
 m=\sum_{\text{cell lists}}t_P\prod_{i=1}^k\log\frac{j_i}{j_i-1}.
$$

Here $T$ is a divisor sum, unrelated to the random variable used for the limiting distribution. The numbers of cells and cell lists are fixed as $X$ grows. By Mertens' prime reciprocal formula, $\sum_P t_P/\varphi(P)\to m$ and $\sum_P1/\varphi(P)=O(1)$. On primes in $I$ the weight is $Y\sum_P t_P/\varphi(P)$, so $\langle f,T\rangle\to m$ by the prime number theorem.

## 3. Orthogonality at zero

We use the uniform identity for $z,w\ge1$, $U>0$

$$
 \sum_{\substack{U\le b<2U\\b>1}}L_z(b)L_w(b)
  =U\min\{\log z,\log w,(\log U)_+\}+O(U). \tag{1}
$$

For $1\le w\le z\le y$, Graham's estimate gives $\sum_{n\le y}(L_z(n)-L_w(n))^2=y\log(z/w)+O(y)$. See [An, equation (1.1)](https://arxiv.org/pdf/2206.10104#page=1). Set $w=1$ for a single square and polarize. For $1<b\le y$, replacing either cutoff above $y$ by $y$ is exact since $\sum_{d\mid b}\mu(d)=0$. Removing $b=1$ after the replacement costs $O(\log^2 y)=O(y)$. Taking the difference of the two prefix formulas proves (1), since the positive logarithms at the endpoints differ by at most $\log 2$. Endpoints are handled by left limits. When $U\le1$ the sum is empty.

Write $Z_z=\sum_{q\le z}\mu(q)c_q/\varphi(q)$. We have $\sum_{q\le z}\mu(q)^2/\varphi(q)=\log z+O(1)$, by the Euler product argument of [the half-mass calculation](RESIDUAL.md#2-half-of-the-gaussian-law), now retaining the factor at 2. This is also the complete-period mean of $Z_z^2$ and the value of $Z_z$ on primes exceeding $z$. For $d\le z$ the complete-period mean of $Z_z\mathbf1_{d\mid n}$ is $d^{-1}\sum_{q\mid d}\mu(q)=\mathbf1_{d=1}$. Thus $Z_zL_z$ has periodic mean $\log z$. For $z\le Q_2$ the error after averaging over $I$ is $O(Q_2^2 Y^{O(1)}/X)$ in both products, by rounding once per divisor pair. Indeed $\sum_{q\le z,\,d\mid q}d/\varphi(q)\ll Y^{O(1)}$ by $\varphi(dl)\ge\varphi(d)\varphi(l)$. With (1) and $\|Z_{Q_1}\|^2=o(1)$ this proves

$$
 \|M_0-L_{Q_2}\|^2=o(1),\qquad
 \langle f,M_0\rangle,\ \langle M_0,M_0\rangle\longrightarrow1/2.
$$

The [norm estimate](WINDOW_NORM.md) below gives $\|T\|=O(1)$ so it suffices to test $T$ against $L_{Q_2}$. Expand $B_P$ and write $n=Db$ for $D\mid P$. Then $A_P(Db)=A_P(b)$, since every prime in $P$ exceeds $X^\tau$. When $(D,b)=1$,

$$
 L_{Q_2}(Db)=\sum_{R\mid D}\mu(R)L_{Q_2/R}(b).
$$

Inputs with $(D,b)>1$ have relative frequency $O(X^{-\tau})$ on the cofactor interval. Either expression is pointwise $X^{o(1)}$ by the divisor bound. Terms with $Q_2/R\le1$ vanish. Apply (1) with $U=X/D$, so $1-s_D>\tau$. For each $P$ the resulting main term times $\varphi(P)$ is

$$
 \sum_{D\mid P}\mu(D)\sum_{R\mid D}\mu(R)
     \left|J_P\cap [0,(\log_X Q_2-s_R)_+]\right|.
$$

The sum over $D$ vanishes unless $R=P$. In this case the intersection has length zero because $s_P+l_P\ge 1/2$. There are boundedly many subsets per list, so the errors sum to $o(1)$ by the bound for $\sum_P1/\varphi(P)$. This proves $\langle M_0,T\rangle=o(1)$.

## 4. Putting the weights together

The [diagonal calculation](WINDOW_NORM.md) and [integer bounds](check_window.py) give

$$
 \limsup \langle T,T\rangle\le m+0.000293966,\qquad
 m>\begin{cases}
 0.002644333 & \text{central},\\
 0.001658569 & \text{full}.
 \end{cases}
$$

Extract a subsequence on which $\langle T,T\rangle\to b$. Cauchy–Schwarz gives $b\ge m^2>0$. Put $M=M_0+(m/b)T$. The inner products in §1 have common limit

$$
 \theta=\frac12+\frac{m^2}{b}
 \ \ge\ \frac12+\frac{m^2}{m+0.000293966}.
$$

This gives the stated numbers. [The shifted estimates](WINDOW_SHIFTS.md) cover each term in the three shifted products, as well as fixed rational frequencies. No norm asymptotic on short subintervals is used.

The written argument depends on analytic number theory results cited here and in the two supporting notes. [WindowChecks.lean](WindowChecks.lean) verifies finite steps of the argument. The estimates for primes in progressions, the norm limit and the passage to the Gaussian comparison are outside that formal check.
