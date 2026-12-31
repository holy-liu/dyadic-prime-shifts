# A trace estimate using the actual degrees after small-prime sieving

We give two estimates for bilinear forms on translates of a sieve weight. The first uses one power per vertex. The second uses a whole difference per vertex and keeps sieve weights on **both vertices** as well as the edge. In both cases we normalize by the degrees in a graph determined by the small primes. This removes a loss at every first visit of the walk.

## 1. Notation and result

Use [the fixed modulus and order of limits](ORDER_SUMS.md) and put
$$
 Y=\log X,\quad L_1=\log Y,\quad L_2=\log L_1,\quad L_3=\log L_2,\qquad
 Z(u)=X^{1/u},\quad Z_*=\exp(Y^{1/4}).
$$
All statements are for sufficiently large $X$. For a cutoff $T$ put
$$
 \rho_T=\prod_{p<T,\ p\nmid W}(1-1/p),\qquad
 \nu_T(n)=\rho_T^{-1}\prod_{p<T,\ p\nmid W}\mathbf1_{p\nmid n}.
$$
Write $\lambda_u=\nu_{Z(u)}$, $\lambda_*=\nu_{Z_*}$. Throughout this note $J$ is fixed. Average $y$ in any prescribed class modulo $W$ on an interval of length $X$ in $[X-O(\sqrt X),2X+O(\sqrt X)]$.

Let $\mathcal A,\mathcal B$ be sets of integer offsets of magnitude $O(\sqrt X)$. Write $N=\max(|\mathcal A|,|\mathcal B|)$ and suppose the smaller size is $\gg_J N$. All sums $a+b$ on $\mathcal A\times\mathcal B$ must be distinct. In the second case below require also that the three lists $a,b,a+b$ be mutually disjoint. Here $a,b$ denote offsets, unrelated to the exponent period.

Let $\kappa\in\{0,1\}$ indicate whether we use vertex weights. Put
$$
 P=\prod_{p\le\sqrt Y,\ p\nmid W}(1-1/p),\qquad
 m(t)=\prod_{p\le\sqrt Y,\ p\nmid W}\mathbf1_{p\nmid t}.
$$
For each $y$ define
$$
 d_a=\max\left(1,\frac{\sum_{b\in\mathcal B}m(y+a+b)m(y+b)^\kappa}
                         {NP^{1+\kappa}}\right)
$$
and define $d_b$ by interchanging the sides, with the convention $m^0=1$. Let $w(t)=1$ for $\kappa=0$ and $w(t)=\lambda_v(t)$ for $\kappa=1$. Use the matrix
$$
 C_y(a,b)=
  \frac{\sqrt{w(y+a)w(y+b)}}{\sqrt{d_a d_b}}\,
                    (\lambda_u-\lambda_*)(y+a+b).
$$
The same normalization $N$ is used on both sides. Here are the parameters, with positive constants $A,B$ taken sufficiently large in that order.

| $\kappa$ | $N$ | $s$ | $v$ | $u$ |
|---|---|---|---|---|
| 0 | $\asymp_J Y$ | $\lceil2L_1/L_2\rceil$ | unused | $A L_1/L_2$ |
| 1 | $\asymp_J Y^2$ | $\lceil L_1\rceil$ | $A L_1L_2/L_3$ | $Bv$ |

For
$$
        E=\left(\mathbb E_y\|C_y/N\|_{\rm op}^{2s}\right)^{1/(2s)}
$$
the bounds are
$$
 \boxed{
 \begin{aligned}
 \kappa=0:\quad &\lim_{A\to\infty}\limsup_X E=0,\\
 \kappa=1:\quad &\limsup_X v E\ll_J B^{-1/2}
             \qquad\text{for all sufficiently large fixed } A,B .
 \end{aligned}}                                                      \tag{1}
$$
The constants are uniform for the size and offset bounds just specified. The factor $v$ in the second row will pay for using [genuine prime weights at the vertices](SIEVE_TRANSFER.md). No independence of the integer entries is assumed.

## 2. Conditioning on small primes

Freeze $y$ modulo every $p\le\sqrt Y$ outside $W$. Together with $W$ the modulus is $X^{o(1)}$ by the elementary bound on the sum of prime logarithms. All degrees and small indicators are now determined. Write $t=u$ in the first row and $t=v$ in the second. At $d\le4s$ distinct positions use any of the cutoffs in that row. In the remaining primes the joint survival probability is
$$
 (1+O(\Delta))\prod_{p>\sqrt Y,\ p\nmid W}(1-n_p/p),
 \qquad \Delta=\exp(-c\,t\log(t/s)) ,                                \tag{2}
$$
where $n_p$ is the number of distinct excluded residues among the positions using that prime. This holds conditionally in **every** frozen class, with an absolute $c>0$ for $t/s$ sufficiently large.

For details, group the remaining primes in
$[Z(t)^{2^{-j-1}},Z(t)^{2^{-j}})$, $j\ge0$. The number of nonempty groups is $O(L_1)$ and in each the sum of excluded probabilities is at most $C s$. Since $\sqrt Y\gg s$, each group survival product is at least $\exp(-C's)$. Truncate inclusion-exclusion in each group at the largest even integer $n\le t/64$ for the upper bound and one earlier for the lower bound. Use the telescoping lower bound for products in [Order sums, §3](ORDER_SUMS.md#3-simultaneous-sifting). The relative error in the independent model is at most $O(L_1)\exp(C's)(Cs)^n/n!$, bounded by $O(\Delta)$ after decreasing $c$. Here $t/s$ may be a sufficiently large constant in the first row. The retained moduli have product at most $X^{2n/t}\le X^{1/32}$. Each squarefree modulus $l$ gives at most $(4s)^{\omega(l)}=X^{o(1)}$ classes, since $l\ge\omega(l)!$ and $\log(4s)=o(\log Y)$. Conditional rounding costs $X^{-1+1/32+o(1)}$. The total survival product in (2) is at least $\exp(-O(s L_1))=X^{-o(1)}$, so this cost is absorbed.

After dividing out the marginal probabilities at these primes, the joint factor in (2) is bounded above by $C^{2s}$. Indeed from $\sqrt Y$ to $Y^4$ keep only denominators and use the bounded ratio of logarithms in Mertens' estimate. Above $Y^4$ the loss at a noncolliding prime is at most $1+O(s^2/p^2)$. There are $O(s^2Y)$ primes dividing a nonzero difference of two offsets, each costing at most $1+O(s/p)$ here. Finally one may compute this normalized joint factor using **only** primes below $Z_*$, with a relative error $O(\Delta)$. The same tail argument beyond $Z_*$ gives error $O((s^2+s^3Y)/Z_*)$. This is smaller than $\Delta$ for the displayed parameters. Hence the main factor is independent of choices between $\lambda_u$ and $\lambda_*$ at the distinct edges.

## 3. Summing one walk shape

Bound the $2s$th power of the operator norm by the trace of $(C_y C_y^\top/N^2)^s$. Its expansion is a closed alternating walk of $2s$ steps. A shape records the equality pattern on each side. Write $l$ for its number of vertices, $e$ for its number of distinct edges, and $g=e+1-l\ge0$. Each vertex $x$ appears $m_x$ times as a departure, with $\sum_x m_x=2s$. Each distinct edge $f$ has a multiplicity $n_f$ with $\sum_f n_f=2s$. The product of vertex and degree factors is
$$
                \prod_x w(y+x)^{m_x}d_x^{-m_x}.
$$
Use $p_0=\rho_{Z(u)}$ and $q_0=1$ or $\rho_{Z(v)}$ for $\kappa=0$ or 1, respectively, and put $n_0=N q_0$.

At a covered vertex the power $m_x$ gives one copy of the normalized sieve weight times $q_0^{1-m_x}$. At an edge of multiplicity $m$ expand $(\lambda_u-\lambda_*)^m$. A term with $j>0$ copies of $\lambda_u$ is, apart from its sign and binomial coefficient,
$$
         p_0^{1-j}\rho_{Z_*}^{-(m-j)}\lambda_u .
$$
For $j=0$ use $\rho_{Z_*}^{1-m}\lambda_*$. Both coefficients are at most $p_0^{1-m}$. All positions used in (2) are distinct by the offset assumptions. If any edge has multiplicity one, its two choices cancel in the common main factor of §2. This cancellation takes place **after** averaging over $y$ within the frozen class. Thus aside from the small indicators and degree factors, the bound is
$$
       C^{2s} q_0^{l-2s} p_0^{e-2s}
       \begin{cases}\Delta&\text{some edge has multiplicity one},\\
                     1&\text{otherwise}.
       \end{cases}                                                  \tag{3}
$$
The factor $C^{2s}$ includes the sum of binomial coefficients.

Each distinct edge now costs its small indicator divided by $P$, and each distinct vertex costs $(m(y+x)/P)^\kappa$. With the degree denominators, the sum of these remaining factors over all injective assignments on each side is at most
$$
                         N^l P^{-g-\kappa}.                         \tag{4}
$$
To prove this, keep the tree of first visits, discard the other $g$ indicators at cost $P^{-g}$ and relax injectivity for the resulting nonnegative bound. The root has at most $N$ choices at cost $P^{-\kappa}$. Each vertex has at most $m_x$ children since each child is discovered by a departure. Allocate one $d_x^{-1}$ for each such child and discard any excess reciprocal factors. Sum up the tree from its leaves. For a fixed parent, the sum over a child of the tree edge indicator and the child's vertex indicator, divided by $d_x P^{1+\kappa}$, is at most $N$ by definition. This proves (4) even when the unsieved degrees vary considerably. It uses the same small-prime graph on the entire walk.

Combining (3), (4) and $N^{-2s}$ gives the bound per shape
$$
 C^{2s} P^{-\kappa} n_0^{l-2s} p_0^{e-2s} P^{-g}
       \begin{cases}\Delta&\text{if there is a single occurrence},\\
                     1&\text{otherwise}.
       \end{cases}                                                  \tag{5}
$$
It is independent of the frozen residues.

## 4. Single occurrences and repeated edges

If an edge is traversed once it cannot be a bridge, so $g\ge1$. Put $r=2s-e$. The number of shapes with these parameters is at most $2^{2s}(2s)^{r+g}$. For each step specify whether it discovers a new vertex. The remaining $2s-(l-1)=r+g$ steps have at most $2s$ choices each. The resulting contribution to the trace for these parameters is bounded by
$$
  \Delta C^{2s}P^{-\kappa} n_0^{1-g}
       (2s/P)^g \big(2s/(n_0p_0)\big)^r .                           \tag{6}
$$
Here $P^{-1}\ll_J L_1$ and $n_0p_0\asymp_J u$ in row zero, $\asymp_J uv$ in row one, by Mertens. Thus $2s/(n_0p_0)\le1$ for sufficiently large constants and $2s/(P n_0)=o_X(1)$. The factor involving $g$ is at most $2s/P$. Summing over at most $O(s^2)$ choices and taking the $2s$th root costs at most $C\Delta^{1/(2s)}$ for large $X$. In row zero this tends to zero as $A$ grows after $X$. In row one, $t\log(t/s)/s\sim A L_2$ and $\log v\sim L_2$. For sufficiently large fixed $A$ this bound times $v$ tends to zero.

For the other shapes, use $p_0/P\le1$ in (5) and the identity
$$
 n_0^{l-2s}p_0^{e-2s}P^{-g}
       =(n_0p_0)^{-2s} n_0(n_0p_0)^{l-1}(p_0/P)^g .
$$
We give the moment comparison explicitly. It follows the method of [Bandeira and van Handel](https://arxiv.org/abs/1408.6185). Put $D=\lceil n_0p_0\rceil+2s$ and take an auxiliary $D$ by $D$ real matrix $B'$ with independent entries equal to $2$ with probability $1/3$ and $-1$ otherwise. The first moment is zero, and every integer moment of order at least two is at least one. Thus all shape contributions to $\mathbb E\operatorname{tr}((B'B'^\top)^s)$ are nonnegative. Each shape with no single occurrence contributes at least $D(n_0p_0)^{l-1}$ by assigning its vertices injectively on each side. Consequently the sum of (5) over these shapes is bounded by
$$
     (C/(n_0p_0))^{2s}P^{-\kappa}\frac{n_0}{D}
                       \mathbb E\operatorname{tr}((B'B'^\top)^s).
$$
For any fixed real unit vectors the bilinear form of $B'$ has tail at most $2e^{-c x^2}$ at $x>0$ by the exponential moment bound for centered bounded entries, since the squared coefficients sum to one. A $1/4$-net of each unit sphere of size at most $9^D$ by volume comparison gives $\|B'\|_{\rm op}$ at most twice the largest absolute value on the two nets. A union bound and tail integration yield $(\mathbb E\|B'\|_{\rm op}^{2s})^{1/(2s)}\ll\sqrt D+\sqrt s\ll\sqrt D$. The trace is at most $D$ times that operator norm to the power $2s$. Hence the contribution after taking the root is
$$
         \ll(P^{-\kappa}n_0)^{1/(2s)}
                    \frac{\sqrt{n_0p_0+s}}{n_0p_0}.                 \tag{7}
$$
In row zero this is $O_J(L_1^{1/4+o(1)}/\sqrt u)=o_X(1)$. In row one, $n_0\asymp_J Yv$ so the first factor stays bounded. The remaining quotient times $v$ is $O_J(\sqrt{v/u})=O_J(B^{-1/2})$. This proves (1).

## 5. Scope

The bounds compare two growing sieve limits, with the degrees defined at a much smaller scale. They do not compare prime indicators with constants at a single unsmoothed shift. [Transferring two weights](SIEVE_TRANSFER.md) explains how the degree denominators are removed in the tests needed for [the two intermediate integers](TWO_MIDDLES.md).
