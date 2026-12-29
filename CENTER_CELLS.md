# A second moment in each residue class of the center

There are two lower bounds for the second moment of a count of representations. Projection onto a Ramanujan sum gives its squared local mean plus half its expected diagonal. The count is also a nonnegative integer, so its square is at least the count itself. We take the larger bound **before** averaging the residue classes. Low local means give a strict improvement.

## 1. Consequences for prime pairs

Use the [original two bands](README.md#the-question), $Y=\log X$, $b=\log 2$, $I=[X,2X)$, $F=(Y/2)\mathbf1_{I\cap\mathbb P}$ and
$$
           m(h)=\frac2X\sum_n F(n)F(n+h).
$$
For any exponent interval $C$ of size at least two put
$$
    M_C=\frac{1}{|C|(|C|-1)}
            \sum_{\substack{i,j\in C\\i\ne j}}m(2^i-2^j).
$$
Both orders occur. Let $M=M_{A\cup B}$ and $P$ be the average across the split. We obtain the unconditional bounds
$$
 \boxed{\liminf M>0.9331099,\qquad
                    \liminf\min(M_A,M_B)>0.60961489.}               \tag{1}
$$

There is also a joint constraint. On any subsequence with limits $(m_A,m_B,p)$ for $(M_A,M_B,P)$, let
$$
        H=1.2796834948,\qquad D=0.0052459755,\qquad
        c=H+D-b,\qquad k=H-D .
$$
Then
$$
          \boxed{(m_A-c)(m_B-c)\ \ge\ (k-p)_+^2.}                   \tag{2}
$$
Both factors on the left are positive by (1). For example, if $p=0$ their geometric mean is at least $1.2744375193$, and $(m_A+m_B)/2>1.8662198$. Quantitative upper estimates on the within-band counts are still needed to obtain a positive lower bound on $P$ this way.

A consequence for [the signed fourth moment on four distinct powers](FOURTH.md#1-a-sufficient-estimate) is
$$
         P\to0\quad\Longrightarrow\quad
                     \liminf T_X^\circ>0.432085.                    \tag{3}
$$
The earlier threshold was $0.42618185$. An upper limit of $0.432$ would suffice to prove $\liminf P>0.00001746$. No estimate in this note supplies that upper bound.

## 2. A conditional projection

Fix an even squarefree $W$. Let $r$ be an odd class modulo $W$ and let $\mathbb E_r$ be the uniform average over $m\in I$ in that class. Use a real coefficient $a_i$ for each exponent $1\le i\le L$, bounded by one fixed constant. Call $i$ allowed at $r$ if $(r-2^i,W)=1$. Write
$$
 \begin{aligned}
  J(m)&=\sum_i a_i\mathbf1_{\mathbb P\cap I}(m-2^i),\qquad c_W=W/\varphi(W),\\
  \mu_r&=\frac{c_W}{Y}\sum_{i\ {\rm allowed}}a_i,\qquad
  d_r=\frac{c_W}{Y}\sum_{i\ {\rm allowed}}a_i^2 .
 \end{aligned}
$$
We claim
$$
          \mathbb E_r J=\mu_r+o(1),\qquad
          \mathbb E_r J^2\ge \mu_r^2+\tfrac12 d_r-o(1).              \tag{4}
$$
For nonnegative coefficients there is in addition
$$
                           \mathbb E_r J^2\ge d_r-o(1).              \tag{5}
$$
Indeed the first assertion uses the prime number theorem in fixed progressions. The disallowed positions vanish for large $X$. Keeping just the diagonal gives (5). The errors are uniform in the coefficients for fixed $W$ and bound on their absolute values.

For (4), with $Q_1=\exp(\sqrt Y)$ and $Q_2=\sqrt X\exp(-\sqrt Y)$, set
$$
 Z_W(n)=\frac{c_W}Y\,\mathbf1_{n\in I}
       \sum_{\substack{Q_1<q\le Q_2\\(q,W)=1}}
                         \frac{\mu(q)c_q(n)}{\varphi(q)},\qquad
 T(m)=\sum_{i\ {\rm allowed}} a_i Z_W(m-2^i).
$$
Here $\mu(q)$ is the Möbius function. We use
$$
     \mathbb E_r T=o(1),\qquad
     \mathbb E_r T^2=\tfrac12 d_r+o(1),\qquad
     \mathbb E_r JT=\tfrac12 d_r+o(1).                               \tag{6}
$$

We detail the localization of [the half-Gaussian calculation](RESIDUAL.md#2-half-of-the-gaussian-law). A single Ramanujan sum has mean zero on the progression up to rounding. In a product of two sums, the fixed progression leaves complete averages at the other moduli unchanged, by coprimality to $W$. In the divisor expansion the total rounding cost per pair of positions after averaging is $\ll_W Q_2^2Y^{O(1)}/X$. The complete mean before multiplying by $(c_W/Y)^2$ is
$$
 S_W(l)=\sum_{\substack{Q_1<q\le Q_2\\(q,W)=1}}
                          \frac{\mu(q)^2 c_q(l)}{\varphi(q)^2}
$$
times the overlap proportion, with $l=2^i-2^j$. For $l\ne0$ it has arbitrary logarithmic saving by the same absolute tail estimate. At zero the sum is
$$
   S_W(0)=\frac{\varphi(W)}{W}\log(Q_2/Q_1)+O_W(1)
                              =Y/(2c_W)+o_W(Y).
$$
Indeed division of the associated Dirichlet series by $\zeta(1+s)$ now contributes the factors $1-1/p$ at $p\mid W$ at $s=0$. The error from each overlap proportion is $O_W(X^{-1/2})$ times the complete mean or less.

For a prime at the first position and $Z_W$ at the second, the unit class determined by $r$ at the prime position is fixed modulo $W$. In the divisor expansion use [maximal Bombieri–Vinogradov](DILATIONS.md#2-small-conductors) at moduli $Wd$ for $d\mid q$, still within the permitted range for each prescribed saving. Classes nonunit at $d$ contain no prime in the interval. The prime average over units at $q$ gives $\mu(q)c_q(l)/\varphi(q)$ exactly as in the unconditioned calculation. Thus the mixed prediction is
$$
       \frac{c_W}Y S_W(l)\cdot\frac{c_W}Y(1+O_W(1/Y))
$$
with arbitrary logarithmic saving on the progression error. All assertions are uniform in the two exponents. There are $O(Y^2)$ nondiagonal terms, and at most $O(Y)$ diagonal terms each with error $o(1/Y)$. This proves (6). Finally expand $\mathbb E_r(J-\mu_r-T)^2\ge0$ to prove (4).

## 3. A two-parameter lower bound

Let $q$ be the multiplicative order of $2$ modulo $W/2$, with order one for $W=2$. Define
$$
  R_W(r)=\frac{c_W}{2q}\sum_{i=1}^q \mathbf1_{(r-2^i,W)=1},
 \quad
  H_W(t)=\mathbb E_{\rm odd}\max(R_W^2,t R_W).
$$
The expectation is over the odd classes modulo $W$. In particular $\mathbb E_{\rm odd}R_W=1$. The second moment $\mathbb E_{\rm odd}R_W^2$ is the periodic average $\beta_W$ of [the projection calculation](ALL_DIFFERENCES.md#1-the-criterion).

Take $a_i=x$ on $A$ and $a_i=y$ on $B$, where $x,y\ge0$, $x+y>0$. Each band is equidistributed over the fixed exponent period in the limit. Put $\lambda=1/b$. Then
$$
    \mu_r=\tfrac{\lambda}2(x+y)R_W(r)+o(1),\qquad
    d_r=\tfrac{\lambda}2(x^2+y^2)R_W(r)+o(1).
$$
Averaging the larger of (4) and (5) and subtracting the expected diagonal therefore gives
$$
 \boxed{\begin{aligned}
     x^2 M_A+2xy P+y^2 M_B
           &\ge (x+y)^2\left(H_W(t)-t\right)-o(1),\\
      t&=b\,\frac{x^2+y^2}{(x+y)^2}.
 \end{aligned}}                                                      \tag{7}
$$
To check the normalization, the nondiagonal contribution averaged over odd $m$ is $\lambda^2/4$ times the left side, up to $o(1)$. Requiring the common sum to lie in $I$ costs $O(\sqrt X Y^2/X)$, and the pair averages are bounded by [the two-position sieve and order count](DELETION.md#2-elementary-bounds-on-the-removed-data). The nondiagonal lower bound in a class is $\max(0,\mu_r^2-d_r/2)-o(1)$. This gives (7).

For $W$ the product of the primes through $50000$, [the integer calculation](CELL_PERIOD.md) gives
$$
 \begin{aligned}
 H_W(t)&>H+(2D/b)(t-b/2)\qquad(t\ge b/2),\\
 H_W(b)&>1.3027620727 .
 \end{aligned}                                                       \tag{8}
$$
Take $x=y=1$ in (7) and use $M=(M_A+2P+M_B)/4+o(1)$ to get $M\ge H-b/2-o(1)$. Taking $(x,y)=(1,0),(0,1)$ and the second line of (8) proves (1).

For general $x,y$, inserting the first line of (8) into (7) and passing to limits gives
$$
    (m_A-c)x^2+(m_B-c)y^2+2(p-k)xy\ge0.
$$
If $p<k$, take $x=k-p$, $y=m_A-c$ and divide by $m_A-c>0$. This proves (2), including the trivial case $p\ge k$.

## 4. Four distinct exponents

Use $N=2K$, the two equal bands of [the fourth-moment test](FOURTH.md#2-extracting-a-fourth-moment), $U=|Z_-|^2$, $V=|Z_+|^2$ in that notation, and $G=F-Z$ from [the half-Gaussian comparison](RESIDUAL.md#2-half-of-the-gaussian-law). Here $V$ denotes a phase statistic. The first moments of $U,V$ against $\omega_F$ exceed their moments against $\omega_G$ by $1/2+o(1)$. Hence
$$
 \begin{aligned}
   \int V\,d\omega_G
     &=\frac12+\frac{M}{b}+o(1)\ \ge\ \frac{H}{b}-o(1),\\
   \int U\,d\omega_G
     &=\int V\,d\omega_G-\frac P b+o(1).
 \end{aligned}
$$
Indeed the diagonal in $\int V\,d\omega_F$ tends to one and the remaining term is $2(N-1)/Y$ times the pair mean on $[1,N]$. Deleting at most one exponent changes the pair means by $O((1+\log Y)/Y)$.

Now [the same Cauchy–Schwarz step and deletion of repetitions](FOURTH.md#3-an-arithmetic-lower-bound) give
$$
                T_X^\circ\ge 2\left(\frac{H-P}b-1\right)_+^2-1-o(1).
$$
Along subsequences where the intermediate fourth moment diverges, the distinct-index statistic tends to $+\infty$ as shown there. This proves (3) and the implication from an upper limit of $0.432$, since $H-b(1+\sqrt{1.432/2})>0.00001746$. The limits in (1)–(3) concern the actual primes and make no assumption about a prime-pair asymptotic.
