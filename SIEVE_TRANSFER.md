# Transferring two sieve weights in a prime pair

Use $I,Y,b,W,R,J,H,F$ and synchronized differences $D$ as in [the projection estimate](DIVISOR_PROJECTION.md). Use $L_i,Z(u),Z_*,\lambda_u,\lambda_*,\rho_Z$ from [the trace estimate](DEGREE_TRACE.md). To avoid conflicts with the two bands, name the three large constants $K_1,K_2,K_3$. Set
$$
       u_1=K_1 L_1/L_2,\qquad v=K_2 L_1 L_2/L_3,\qquad u_2=K_3 v .
$$
Write $o_\circ(1)$ for a quantity whose absolute upper limit is zero when the following parameters tend to infinity in order:
$$
                    X,\quad K_3,\quad K_2,\quad K_1,\quad J .
$$
Thus one can choose $J$ sufficiently large first, then $K_1$, then $K_2,K_3$, and finally take all sufficiently large $X$. The bounds are uniform over unit classes and the indicated choices of functions. An estimate at a fixed $J$ with the same inner limits will be specified as such.

## 1. Two statements

A step average acts by translating the argument by $\pm D$, with either sign fixed, or mixed independently. A walk operator is a product of a fixed positive number of these averages with independent draws. Take $f$ with $0\le f\le H\lambda_{u_1}$. For $J_i$ chosen among $H,F,f$ and walk operators $S_i$ we prove
$$
   \boxed{\quad
     \langle H,(\lambda_{u_1}-1)(S_1J_1)(S_2J_2)\rangle=o_\circ(1).
       \quad}                                                       \tag{1}
$$
The factors may use different choices of $f$. A single factor is allowed by using a walk applied to $H$ in place of the other factor. We also prove for independent $D_1,D_2$ and $q=p+D_1+D_2$ that
$$
 \boxed{\quad
 \frac WX\sum_p\mathbb E\,
 F(p)F(q)\big(\lambda_{u_1}(p+D_1)\lambda_{u_2}(p+D_2)-1\big)
                           =o_\circ(1).
 \quad}                                                             \tag{2}
$$
The summation variable $p$ in this formula ranges over integers. The functions $F$ restrict the two ends to actual primes. This second estimate uses the same two steps at both intermediate positions.

We can change an interval by $O(\sqrt X)$ at each end and insert or remove the corresponding endpoint cutoffs at cost $o_X(1)$. Indeed every fixed product used in the bilinear forms is bounded by a fixed power of $Y$ up to constants. Use the class average interchangeably with summation times $W/X$ on this interval. Traces are estimated on the resulting fixed interval, with no endpoint change made inside a growing moment.

## 2. Changing the first cutoff to the smaller one

We start with a claim for any fixed $J$. For bounded functions $g_1,g_2$ and two averages $A_i$ over a single signed power, each in one exponent class in one band, we have
$$
 \lim_{K_1\to\infty}\limsup_X
       \left|\langle H,(\lambda_{u_1}-\lambda_*)(A_1 g_1)(A_2g_2)\rangle\right|=0.
                                                                    \tag{3}
$$
The bounds on the functions are fixed. If the exponent domains coincide, exclude coinciding draws at cost $O_J(1/Y)$ times the bounded mean absolute sieve weights and test bounds. Randomly split that domain into disjoint labeled halves of sizes differing by at most one. Averaging the split recovers the law conditioned on exclusion. Now $a,b$ below range over signed powers in disjoint domains and $a+b$ are distinct, by the largest differing power. Change variable to $y=n+a+b$. The tests are $g_1(y-b),g_2(y-a)$ and the centered sieve weight is at $y-a-b$. The class of $y$ is fixed for these choices of exponent residues. Apply the $\kappa=0$ estimate of [Degree trace](DEGREE_TRACE.md#1-notation-and-result) with offsets $-a,-b$.

In the bilinear test this introduces factors $\sqrt{d_a}$ and $\sqrt{d_b}$ next to the bounded functions. The mean of the average left degree over $y$ is at most two plus $o_X(1)$ since each small indicator has mean $P+o_X(P)$ by counting the classes modulo the small-prime product. The same holds on the right. In this case both mean degrees for a given $y$ are at most $1+P^{-1}$. Therefore their geometric mean has bounded norm of order $2s/(2s-1)$ by interpolation between the first moment and the supremum, since $P^{-1/(2s-1)}=O_J(1)$. Hölder with the $2s$ norm in that trace estimate proves (3). The ratio between $N$ and either domain size is bounded.

Fixing the signs and exponent classes in the walk operators of (1), keep one exponent in the first difference of each as the outer average $A_i$. The remaining function $g_i$ has at least one independent single-power average. It has eighth norm $O_J(1)$ on the relevant class by [Order sums, §3](ORDER_SUMS.md#3-simultaneous-sifting) and Jensen for the other averages. The bound in the large $X$ limit is uniform for $K_1\ge1$. For $w=\lambda_{u_1}$ or $\lambda_*$, Jensen and Cauchy give
$$
             \langle Hw, |A_i g_i|^4\rangle
      \le \langle A_i^*(Hw),|g_i|^4\rangle
      \le \|A_i^*(Hw)\|_2\|g_i\|_8^4=O_J(1).
$$
The squared norm of the average of $g_i\mathbf1_{|g_i|>D_0}$ with respect to $Hw$ is $O_J(D_0^{-2})$ by the same proof with $|g_i|^2\mathbf1_{|g_i|>D_0}\le |g_i|^4/D_0^2$. Thus one can truncate both tests, apply (3), and take $D_0\to\infty$ after $K_1$. Averaging the fixed signs and classes proves (1) with $\lambda_{u_1}-\lambda_*$ in place of $\lambda_{u_1}-1$ at each fixed $J$.

## 3. A four-step trace with an optional weight at the root

We prove the remaining $\lambda_*-1$ estimate and a form needed for (2). In (1) with $\lambda_*-1$ write the two walk offsets as $a,b$, the tested functions as $J_1(n+a),J_2(n+b)$ and change variable to $y=n+a+b$. Relabel the offset sets with signs reversed, so that the centered entry is at $y+a+b$ and the two vertex functions are evaluated at $y+a,y+b$. The root carries weight $h(y)=H(y)$. We allow also $h(y)=H(y)\lambda_{u_1}(y)$ when $a=-D_1,\ b=D_2$ and the vertex functions are both $F$. This is exactly the smaller-cutoff error at the opposite middle in (2).

Fix signs and residue classes as above. First discard repeated exponents in the draws of the two walks. Here are details justifying the deletion and the subsequent use of disjoint domains.

* With root $H$, the three relevant shifts are $a,b,a+b$. At distinct positions the crude bound in [Order sums, §2](ORDER_SUMS.md#2-averages-of-local-factors), with the simultaneous sieve of §3 there, costs $O_J((\log Y)^3)$, since $F\le C D\lambda_D$ on its support for any sufficiently large fixed $D$. Repeated exponents have probability $O_J(1/Y)$. Equality of two positions costs another $O_J(Y)$ in height but has probability $O_J(Y^{-2})$, by conditioning on all but one whole difference. A triple equality requires $a=b=0$ and has probability $O_J(Y^{-4})$.
* With root $H\lambda_{u_1}$ the four shifts are $0,-D_1,D_2,D_2-D_1$. Only the two middles can coincide. This has probability $O_J(Y^{-2})$, and costs at most one additional factor $O_J(Y)$. At distinct positions the crude bound is $O_J((\log Y)^4)$. This argument also allows $\lambda_{u_2}$ in place of $\lambda_*$ for the later comparison.

These errors all tend to zero. Split each common domain randomly into labeled disjoint parts as in §5 of [Divisor projection](DIVISOR_PROJECTION.md#5-four-and-six-positions-for-a-bounded-test). Let the row and column sizes be $N_a,N_b\gg_J Y^2$, since each vertex has at least a full difference. The individual lists of offsets $a,b$ have no repetitions. The lists $0,a,b,a+b$ are pairwise disjoint and each edge sum is distinct. This follows by cancelling identical powers first, then using that each domain is disjoint from all the others and has fixed sign.

Choose a large fixed $D$ and put $w(t)=1+\lambda_{u_1}(t)+\lambda_D(t)$. The vertex functions are bounded by $C D w$. At a fixed $y$ use $L=\mathbb E_a w(y+a)$, $R'=\mathbb E_b w(y+b)$ and
$$
 M_{ab}=(\lambda_*-1)(y+a+b),\qquad
 Q_y=\mathbb E_{a,a',b,b'}
     w(y+a)w(y+a')w(y+b)w(y+b')
                 M_{ab}M_{a'b}M_{a'b'}M_{ab'} .
$$
The four indices are sampled independently. This is the nonnegative fourth trace of the matrix with the two vertex weights inserted by square roots and entries divided by $\sqrt{N_aN_b}$. Hence the absolute value of the bilinear average over $a,b$ is at most $C^2D^2(LR')^{1/2}Q_y^{1/4}$. We have $\mathbb E_y h=1+o_X(1)$ and $\mathbb E_y h LR'=O(1)$ in the iterated limit by the same fixed-position sieve and order estimate. Cauchy and Jensen bound the total error by
$$
                         O(D^2)(\mathbb E_y h Q_y)^{1/4}.
$$

In this trace, if $l<4$ vertices and $e$ edges are distinct, the probability is $O_J(Y^{-2(4-l)})$. Each repeated vertex costs $O_J(Y)$ and each repeated edge $O_J(Y^{1/4})$. Since $(l,e)$ is $(3,2)$ or $(2,1)$ the total cost
$$
                   O_{J,D}\big((\log Y)^9Y^{-(4-l)+(4-e)/4}\big)
$$
tends to zero. At four distinct vertices discard shared individual exponents in distinct vertices by the crude bound and their proportion $O_J(1/Y)$. The remaining products have at most nine distinct positions including the optional root. Each difference of shifts has an exponent occurring once. Apply [the order estimate and fixed-position sieve](ORDER_SUMS.md#2-averages-of-local-factors) to each term in the expansion, using $X^{1/D}$ as the maximum cutoff for large $X$. This gives a mean of one up to $O(\exp(-cD\log D))+o_\circ(1)$ per normalized product. The constant terms cancel upon expanding the four centered entries. Taking $D$ arbitrarily large after the indicated limits proves the desired replacement, including with the optional root. Together with §2 this proves (1).

## 4. The larger cutoff at the opposite middle

It remains to replace $\lambda_{u_2}$ by $\lambda_*$ at $p+D_2$ in (2). Set $y=p+D_1,\ a=-D_1,\ b=D_2$. The root weight is $h(y)=H(y)\lambda_{u_1}(y)$, the endpoints are $y+a,y+b$ and the opposite position is $y+a+b$. Remove coincident exponents and separate their domains as justified in §3. Now $N_a,N_b\asymp_J Y^2$ and all offsets meet the hypotheses of the second row of [Degree trace](DEGREE_TRACE.md#1-notation-and-result). Use that row with $A=K_2,\ B=K_3$. The vertex sieve weight is $w=\lambda_v$ and the edge entry is $\lambda_{u_2}-\lambda_*$.

Since $F$ is zero away from primes in the prescribed class, Mertens gives
$$
                   \frac{F(t)^2}{w(t)}\le C v F(t),
$$
with zero quotient where both are zero. Thus the absolute bilinear test at $y$ is at most
$$
            C_J v\,\|C_y/N\|_{\rm op}\sqrt{L_y R_y},\qquad
 L_y=\mathbb E_a F(y+a)d_a,\quad R_y=\mathbb E_b F(y+b)d_b .
$$
Here only **one** factor $v$ is lost. The degrees are the actual small-sieve degrees relative to $NP^2$ from the trace estimate.

We have
$$
         \mathbb E_y h(y)\big(L_y^2+R_y^2\big)=O_J(1) .              \tag{4}
$$
The limiting bound is independent of $K_1,K_2,K_3$. For the left side use
$$
 L_y\le \mathbb E_a F(y+a)+
         \mathbb E_{a,b} F(y+a)\frac{m(y+b)m(y+a+b)}{P^2}.
$$
Square each term separately. In the second the distinct positions are among $0,a,a',b,b',a+b,a'+b'$. The factors $m/P$ are normalized sieve weights, using the cutoff just above $\sqrt Y$. Bound the two prime factors by a constant times $\lambda_D$ for large fixed $D$ and use (2) and (3) of Order sums. For repeated individual exponents but distinct vertex choices the crude local bound suffices. If $a=a'$ the extra cost at a prime is $O_J(Y)$ and the probability $O_J(Y^{-2})$. Repetitions of $b$ or of an edge cost at most powers of $P^{-1}\ll_J\log Y$ and require equality of vertices. This proves (4) on the left, and exchanging the roles of the two vertex lists proves the right side.

Use Hölder with exponent $2s$ for the operator norm in measure $h(y)$ times the class measure. The other norm of $\sqrt{L_yR_y}$ is bounded by (4) and the bounded total mass of that measure. For the operator norm the extra cost is at most
$$
           \|h\|_\infty^{1/(2s)}\ll_J Y^{1/(2s)}=O_J(1)
$$
because $s=\lceil L_1\rceil$ here. Consequently the $\limsup_X$ of the tested error is $O_J(K_3^{-1/2})$ by (1) of Degree trace, for sufficiently large fixed $K_2,K_3$. First take $K_3$ large at fixed $K_2$. This proves the comparison with $\lambda_*$ without omitting the root weight.

Finally §3 replaces $\lambda_*$ by one with that same root. The remaining difference is
$$
    \big\langle H,(\lambda_{u_1}-1)
             (\mathbb E_D F(\cdot-D))(\mathbb E_D F(\cdot+D))\big\rangle ,
$$
which tends to zero by (1). This finishes (2).

The two results are used separately for [both intermediate positions](TWO_MIDDLES.md) and for [sets of rough starts](ROUGH_STARTS.md). Here the inverse exponents $u_1,u_2$ grow without bound. The trace argument does not give (1) or (2) for a fixed positive exponent of $X$ in either cutoff.
