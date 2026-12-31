# Sets with few edges to themselves and to the primes

Take $I=[X,2X)$, $Y=\log X$ and the two bands $A,B$ in [the fixed split](README.md#the-question). Write $D=2^j-2^i$ with $i,j$ independent and uniform in $A,B$. Let $T$ average translations by $\pm D$ with a fair sign and use
$$
 H=\mathbf1_{I\cap(2\mathbb Z+1)},\qquad F=(Y/2)\mathbf1_{I\cap\mathbb P},
 \qquad \langle f,g\rangle=\frac2X\sum_{n\in\mathbb Z} f(n)g(n)
$$
for real functions. In particular $P_X=\langle F,TF\rangle$. The following bound allows the choice of an entire set of starts **after** observing all the primes.

## 1. Joint estimate

For any $0\le f\le H$ put
$$
       \alpha=\langle f,H\rangle,\quad x=\langle f,Tf\rangle,
       \quad y=\langle f,TF\rangle .
$$
Uniformly in $f$,
$$
 \boxed{\displaystyle
          (\alpha-y)^2\le 3.45\big(\|f\|_2^2-3\alpha^2+2x\big)+o(1).
 }                                                                    \tag{1}
$$
Two consequences for sets of odd integers follow on any sequence on which $x\to0$.

* If also $y\to0$, then $\limsup\alpha\le69/227<0.304$.
* If $\liminf\alpha\ge0.31$, then $\liminf y>0.036$. Thus from a uniform prime in $I$ a random signed step lands in the set with probability bounded below by more than $0.036$ in the limit.

Indeed $\|f\|_2^2\le\alpha$. At $a=0.31$ we have $(a-0.036)^2>3.45(a-3a^2)$, with the left side increasing and the right side decreasing for larger $a$. The ordinary doubling argument alone gives only $\alpha\le 1/3+o(1)$ for $x=o(1)$. The gap uses a bound for the spectrum of the actual primes. [Simultaneous tests of shared labels](SHARED_LABELS.md) apply (1) with **both** $x$ and $y$ retained.

## 2. A weighted comparison

Write $a,b$ for the means of $e(2^i\xi)$ on $A,B$ respectively, $e(t)=\exp(2\pi i t)$, and
$$
 u=\Re(a\bar b),\quad d=(|a|^2+|b|^2)/2,\quad
 d\nu_J(\xi)=\frac2X\left|\sum_n J(n)e(n\xi)\right|^2d\xi .
$$
Use Haar probability measure on the circle. Then $T$ has multiplier $u$. Put $a_0=0.35435$. The main estimate needed is
$$
              \int_{u\ge-a_0}\frac{u^2}{1+2u}\,d\nu_{F-H}
                                       \le 3.45+o(1).                \tag{2}
$$
We prove this below. Here is the deduction of (1). Uniformly in frequency, $1+2u\ge-O(1/Y)$. In fact for $c=\cos(2\pi D\xi)$,
$$
 3(1+2c)=(1+2c)^2-2(\cos(4\pi D\xi)-c).
$$
The last difference has average $O(1/Y)$ by increasing both exponents by one. For $g=f-\alpha H$ we have
$$
 \int(1+2u)\,d\nu_g=\|f\|_2^2-3\alpha^2+2x+o(1),\qquad
 \langle g,T(F-H)\rangle = y-\alpha+o(1).
$$
Here $\|H\|^2=1+O(1/X)$, $\langle F,H\rangle=1+o(1)$ by the prime number theorem, and moving the boundary costs $O(Y/\sqrt X)$. On $u<-a_0$ the mass of $\nu_F$ tends to zero by [Far Phase](FAR_PHASE.md). The same holds for $\nu_H$, by geometric summation outside neighborhoods of width $X^{-3/4}$ at $0,1/2$, and $u\to1$ uniformly inside them. Since $\|g\|_2=O(1)$, this part of the mixed integral is $o(1)$ by Cauchy. On the rest use Cauchy with weights $1+2u$ and $u^2/(1+2u)$. Extending the first integral over the discarded part costs at most $O(1/Y)$ in the upper bound. This proves (1).

## 3. Removing periodic terms

Let $Z$ be the [Ramanujan comparison](ORIGIN_VARIANCE.md#1-results) and $G=F-Z$. For odd squarefree $q$ put $t_q=\operatorname{ord}_q 2$ with $t_1=1$, and write
$$
 r_{q,h}=\left|\frac1{t_q}\sum_{j=1}^{t_q} e(h2^j/q)\right|^2,\qquad
 \Gamma_s=\sum_q\frac1{\varphi(q)^2}\sum_{h\bmod q}^{*} r_{q,h}^s,
 \qquad \beta=\Gamma_1<1.304.
$$
The inner sum uses reduced residues. We use the [comparison and two upper sieves](PRIME_PATHS.md#2-removing-the-comparison-sequence-from-the-cross-term):
$$
 \begin{aligned}
 \int d\,d\nu_F &\le 2\log2+3.416\beta+o(1)<5.841,\\
 \int d\,d\nu_G &\le \log2+2.416\beta+o(1),\\
 \int u\,d\nu_G &= P_X-\beta+o(1).
 \end{aligned}                                                       \tag{3}
$$
In particular the measures with the factor $u^2$ are bounded in mass. For every continuous $\psi$ on $[-1,1]$,
$$
 \int u^2\psi(u)\,d(\nu_{F-H}-\nu_G)
 =\sum_{q>1}\frac1{\varphi(q)^2}
       \sum_{h\bmod q}^{*} r_{q,h}^2\psi(r_{q,h})+o(1).             \tag{4}
$$
For a monomial of degree $s-2$ use the [comparison calculation for powers](ORIGIN_VARIANCE.md#2-the-ordinary-variance) with this fixed $s\ge2$. The proof there for $s\le4$ works for any fixed number of steps. The largest atom of the displacement is $O(Y^{-2})$ by conditioning on all but one step, the range is at most $s\sqrt X$, and the same order bound applies by leaving one exponent free. This gives $\Gamma_s$ before subtracting $H$. Both $\langle H,T^sH\rangle$ and $\langle F,T^sH\rangle$ tend to one, thus removing $q=1$. Uniform polynomial approximation now gives (4).

We also need
$$
                  \int_{\{u<-a_0\}\cup\{u>0.638\}}u^2\,d\nu_G=o(1). \tag{5}
$$
For the first part use [the proof of the negative cutoff for the residual](ORIGIN_VARIANCE.md#2-the-ordinary-variance). For the second, let $m$ be the product of the odd primes up to $M$ and let $Z_m$ denote $Z$ with its divisor range replaced by all divisors of $m$. The same proof gives $\|T(Z-Z_m)\|^2=\Gamma_2-\Gamma_2(m)+o_m(1)$, tending to zero as $M\to\infty$ after $X\to\infty$. Here $\Gamma_2(m)$ uses just $q\mid m$.

For clarity, the additional positive-frequency input is
$$
       \lim_{M\to\infty}\limsup_X \nu_{F-Z_m}\{d\ge0.638\}=0.
$$
Use [the top of the spectrum, §§1–3](POSITIVE_SPECTRUM.md#1-large-values-away-from-small-denominators) with period one. The prime weight $\log n/2$ differs from $F$ by $o(1)$ in squared norm. Replace the periodic comparison there by $Z_m=(m/\varphi(m))H\mathbf1_{(n,m)=1}$. At this fixed modulus the complementary arcs again cost $o_m(1)$ by geometric summation, and the nonprincipal estimate for primes has no dependence on this replacement. The poles with denominator dividing $2m$ now cancel by the same Poisson calculation. For each dyadic range $S\le l<2S$ of the odd part of a remaining denominator, the squared cost on $d\ge0.638$ is $O(S^{-0.29}(1+\log S)^2)$ by the numerator count and pole estimate in §2 there. This estimate for a pole uses $\int |B_1|^2\ll1$ and the fraction $O(l^{-0.29})$ of numerators, valid also for $l$ below the logarithmic cutoff. Nonzero coefficients require squarefree denominator, so such $l$ exceed $M$. The dyadic tail tends to zero. This gives the displayed limit, hence (5) since $|u|\le d$.

## 4. A bound for the multiplier

On $-0.35435\le u\le0.638$ and for sufficiently large $X$ we have
$$
                \frac{u^2}{1+2u}\le 0.727d-0.446u .                 \tag{6}
$$
For $u\ge0$ use $d\ge u$ and $u/(1+2u)<0.281$. For $u=-r<0$ with $r\le m_0=0.25001$ use $d\ge r$ and $r/(1-2r)<1.173$.

To deal with $r>m_0$, augment the [doubling polygon](DOUBLING_POLYGON.md#1-five-directions) for a limiting mean $w=x+iy$ by
$$
                          -2x+|y|\le 1.0001 .
$$
The integer calculation uses exactly the same interpolation and update with $g=-2\cos(2\pi t)+\sin(2\pi t)$, $|g''|<120$, 549 updates and scale $10^8$. It gives upper bound $100001014/10^8$. In the half-plane $x\le0$ the maximum squared radius of the augmented polygon is $0.25000001$ by checking its vertices. Also $|y|<1/2$ on the original polygon. Both strict bounds $|w|^2<m_0$ for $x\le0$ and $|y|<1/2$ therefore hold for sufficiently long intervals by compactness.

The real parts of $a,b$ must have opposite signs since $r>m_0$. For squared radii $U,V$ arranged with $U\le m_0$, we have $UV\ge r^2$, so $V\ge m_0$ and
$$
     2m_0 d=m_0(U+V)\ge m_0^2+UV\ge m_0^2+r^2 .
$$
After substitution it suffices that the following polynomial be positive.
$$
 (1-2r)\big(0.727(m_0+r)^2-2m_0\cdot0.281r\big)-2m_0r^2.
$$
Setting $s=0.35435-r$ gives
$$
 0.00006330366867986 + s(0.5708152972984-1.76471254s)+1.454s^3>0
$$
for $0\le s\le0.10434$. This proves (6). The right side of (6) is nonnegative at every frequency.

Finally take $\psi(u)=1/(1+2\max(u,-a_0))$ in (4). This gives an upper bound for the left side of (2). On the $G$ term, use (5) and (6), then (3) and $P_X\ge0$. On the periodic term use
$$
          \frac{t^2}{1+2t}=\frac t3-\frac{t(1-t)}{3+6t}.
$$
Keep the saving at $q=3,5,7$, with respective orbit squares $1/4,1/16,2/9$. The first two are full unit orbits. At 7 the six nonzero ordered differences of $\{1,2,4\}$ give all nonzero residues once. This gives an upper bound, up to $o(1)$, of
$$
  0.727(\log 2+3.416\beta)-0.281\beta+\frac{\beta-1}3
                 -\frac1{48}-\frac5{1152}-\frac7{1053}
          <3.45,
$$
proving (2).

[Lean](SaturatedChecks.lean) checks the scalar inequalities. The [integer and rational calculations](check_saturated.py) include the extra polygon line, the radius bound and the cost. The estimates for primes and the limiting arguments are written proofs.
