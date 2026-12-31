# A transfer with a fixed power cutoff and unequal walk lengths

The difference between paths of length two and three is visible in a fourfold sum. One can remove the repeated row directly before the last Cauchy inequality. When the other arm contains two steps, the repeated column then costs a negative power of $\log X$. This permits a **fixed** upper bound for the number of prime factors at selected intermediate positions. See [Marked paths](ISOLATED_MARKS.md).

## 1. Setup

Use $I,X,Y,b,W,R,J,H,F$ and the aligned sampling of [Aligned steps](ALIGNED_STEPS.md) and [Divisor projection](DIVISOR_PROJECTION.md). For a constant $V$ write
$$
  Z_V=X^{1/V},\quad \rho_V=\prod_{p<Z_V,\ p\nmid W}(1-1/p),\qquad
  \lambda_V(n)=\rho_V^{-1}\prod_{p<Z_V,\ p\nmid W}\mathbf1_{p\nmid n}.
$$
Subscripts on $\rho$ in this note are inverse exponents. Thus $\rho_V\sim R V e^{-\gamma}/Y$ at fixed $V,J$. Write $o_\dagger(1)$ for a quantity tending to zero in absolute value as $X$, then $V$, then $J$ tend to infinity in that order. In particular $V$ can be chosen sufficiently large after choosing $J$ and before taking $X$ large.

Let $S_1,S_2$ average walks of $k_1,k_2$ steps respectively with any prescribed signs and independent draws. The lengths are fixed. For real functions supported on $H$ satisfying
$$
       |f|\le F+H\lambda_V+H,\qquad |g|\le F+H\lambda_V+H ,
$$
we prove
$$
 \boxed{\qquad
             \langle H,(\lambda_V-1)(S_1 f)(S_2 g)\rangle
                    =o_\dagger(1)\qquad(k_1\ge1,\ k_2\ge2).
       \qquad}                                                       \tag{1}
$$
The bound is uniform in $f,g$. The same holds for $k_1=k_2=1$ if $|g|\le H$. This last version requires a bounded second test. It does not allow both one-step tests to start at the primes. In (1) one can also take a fixed multiple of each indicated majorant, by linearity and rescaling.

## 2. Separating the exponent domains

Write $A$ for the shift of $f$ and $B$ for the shift of $g$. Change variable from $n$ to $y=n+A+B$. Then $n+A=y-B$ and $n+B=y-A$. In (1) take the rows $x=-A$ and columns $t=-B$. Thus the row test $f_1$ is $g$ and the column test $f_2$ is $f$. The centered entry is at $y+x+t$. In the bounded version with $k_1=k_2=1$ interchange the two sides so $f_2=g$ is bounded. In both cases the row and column sizes after partitioning are $N_1\asymp_J Y^{2k_1}$ and $N_2\asymp_J Y^{2k_2}$.

The variable $y$ stays in the same class since all steps are multiples of $W$. Replacing its interval by $I$ has error $o_X(1)$, as every fixed product has at most polynomial growth in $Y$ and the shift is $O(\sqrt X)$. Fix the residue class of each difference. As in [Sieve transfer, §3](SIEVE_TRANSFER.md#3-a-four-step-trace-with-an-optional-weight-at-the-root), draws with repeated exponents can first be discarded. Indeed, for large fixed $D$ and $V\ge D$, use
$$
              F\le C D H\lambda_D .
$$
At distinct shifts the crude bound in [Order sums, §§2–3](ORDER_SUMS.md#2-averages-of-local-factors) gives a cost $O_{D,J}((\log Y)^3)$ while a repeated exponent has probability $O_J(1/Y)$. For an equality of two positions, condition on all but one complete difference to get probability $O_J(Y^{-2})$. For a triple equality both independent walk sums must be zero, of probability $O_J(Y^{-4})$. Each merger costs at most one height $O_J(Y)$.

Split common domains randomly into disjoint labeled parts, as equal in size as possible. Averaging over the split recovers the conditioned sampling law. The offset lists $x,t,x+t$ are disjoint and every edge $x+t$ is distinct, by the largest differing power of two. In every product below the variable offsets from one row, one column and their sum are interpreted with these same disjoint domains. If several different rows or columns share individual exponents, their proportion is $O_J(1/Y)$ and they obey the crude local bound after any identical positions have been merged. In the other assignments every difference of distinct positions has at least one free exponent. Thus the mean estimate (2) of Order sums is available. All bounds are uniform over the partitions.

## 3. Remove equal rows first

In class averages the endpoint cutoffs may now be retained or dropped in upper bounds. Take $D$ sufficiently large, fixed independently of $J$, and $V\ge D$. Use vertex weights
$$
      w_1=1+\lambda_D+\lambda_V,\qquad
      w_2=w_1\ \text{in (1)},\qquad w_2=1\ \text{in the bounded version}.
$$
Then $|f_i|\le C D w_i$. Denote the centered entry by $M_{xt}=\lambda_V(y+x+t)-1$. We must estimate
$$
                L=\mathbb E_{y,x,t} f_1(y+x) f_2(y+t) M_{xt}.
$$
Cauchy in $y,t$ gives
$$
 \begin{split}
 |L|^2 &\le \mathbb E_{y,t}\frac{f_2(y+t)^2}{w_2(y+t)}
       \cdot\mathbb E_{y,t} w_2(y+t)
                           \left(\mathbb E_x f_1(y+x) M_{xt}\right)^2,\\
 \mathbb E_{y,t} w_2(y+t)\left(\mathbb E_x f_1(y+x) M_{xt}\right)^2
       &=\mathbb E_{y,x,x'} f_1(y+x)f_1(y+x')K_y(x,x'),\\
 K_y(x,x')&=\mathbb E_t w_2(y+t)M_{xt}M_{x't}.
 \end{split}                                                       \tag{2}
$$
The first factor is $O(D^2)$ in the limits by the one-position sieve. In the last average over $y,x,x'$ keep the normalization by $N_1^2$ throughout.

On $x=x'$ use $f_1^2\ll D^2 Y w_1$ and
$$
                  M_{xt}^2\ll (Y/V)(1+\lambda_V(y+x+t)).
$$
The latter bound holds at fixed $V$ for sufficiently large $X$ by Mertens. The mean of the resulting product of normalized weights at $x,t,x+t$ is bounded in the limits by (2) and (3) of Order sums. In particular one must use the **averaged** local bound, since a fixed power of $\log Y$ in this step would not be harmless. The repeated row costs
$$
                     O_{J,D}\left(\frac{Y^2}{N_1 V}\right).
$$
It tends to zero as $V\to\infty$ after $X$ at each fixed sufficiently large $J$.

## 4. Distinct rows

Write $L'$ for the part with $x\ne x'$ of the second factor in (2). Another Cauchy inequality gives
$$
 \begin{split}
 |L'|^2
 &\le O(D^4)\mathbb E_{y,x,x'}\mathbf1_{x\ne x'}
                     w_1(y+x)w_1(y+x')\\
 &\qquad{}\cdot
   \mathbb E_{y,x,x'}\mathbf1_{x\ne x'}
                     w_1(y+x)w_1(y+x')K_y(x,x')^2 .                 \tag{3}
 \end{split}
$$
The first average is bounded in the limits. In the second expand $K^2$ with columns $t,t'$.

For $t=t'$ the two edge positions are distinct but each appears twice. Use the preceding bound on $M_{xt}^2$ and the analogous one on $M_{x't}^2$. For the column weight we have $w_2^2\ll Y w_2$ in (1), and $w_2^2=1$ in the bounded version. The average of the remaining products at the five possible distinct positions is bounded as in §3. Thus the cost inside the second average is at most
$$
        \begin{cases}
         O_{J,D}(Y^3/(N_2 V^2))&\text{in (1)},\\
         O_{J,D}(Y^2/(N_2 V^2))&\text{with a bounded column test}.
        \end{cases}                                                 \tag{4}
$$
The first tends to zero already at fixed $V$ since $N_2\gg_J Y^4$. The second tends to zero in the order $X$ and then $V$ because $N_2\gg_J Y^2$.

For $t\ne t'$ all four vertices and four edges are distinct. After expanding weights and centered entries, each term has normalized mean
$$
                    1+O(\exp(-cD\log D))+o_\dagger(1)
$$
by [Order sums, §§2–3](ORDER_SUMS.md#2-averages-of-local-factors). Here $c>0$ is absolute for the at most eight positions, the number of terms is bounded absolutely, and the restrictions $x\ne x',t\ne t'$ remove a proportion $o_X(1)$ of the assignments in the constant term. The four centered edges cancel the constants. Thus the upper limit of the second average in (3) is $O(\exp(-cD\log D))$ after taking $X,V,J$ to infinity in that order. Equations (2) and (3) cost only a fixed power of $D$ and two square roots. Now let $D$ grow to prove the claims.

## 5. What stops at length two

The first Cauchy inequality leaves the small row diagonal in its original scale, before taking a square on the other side. If the column test is a prime indicator with its full normalization and only one difference is sampled in each arm, (4) gives a cost of order $Y/V^2$ up to constants. For fixed $V$ this does not yield a vanishing error. The [growing trace argument](DEGREE_TRACE.md) supplies two weaker cutoffs for two steps. The estimates here instead lead to a fixed cap on the number of prime factors for [all but one interior position](ISOLATED_MARKS.md).
