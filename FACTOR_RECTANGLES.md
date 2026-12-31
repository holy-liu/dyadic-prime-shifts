# What a failure at the midpoint would force on two sets of prime factors

This paper argument gives a necessary condition for failure. It does **not** exclude that condition. The starting bound has [separate sieve details](MARKED_SIEVE.md) and a [rational check](check_rectangles.py). The [five finite Lean lemmas](RectangleChecks.lean) cover the half penalty, degree trimming and extracting a complete rectangle from neighbor counts. The analytic estimates and the full argument here remain outside Lean.

A semiprime witness $pq$ ordinarily gives just one center $pq+2^i$. We show that in the failure case one can vary $p$ and $q$ independently over two growing lists of primes and use the **same growing list of pairs** $(i,j)$ at every entry. In particular every number

$$
                          p_a q_b + 2^{i_s}-2^{j_s}
$$

in this three-index array must be prime. The witnesses can be required to have many other representations at each center. This is a restriction on actual primes across different displacements, beyond the [separate divisor averages](MARKED_PARITY.md).

## 1. Statement and antecedents

We build on Neutron-ICEY's [fixed split with a prime or a product of two primes](https://github.com/CGandGameEngineLearner/goldbach-proofs/discussions/6562#discussioncomment-20365949) and [multiplicity on arbitrary dense subsets](https://github.com/CGandGameEngineLearner/goldbach-proofs/discussions/6562#discussioncomment-20368128). The use of ranks in arbitrary orders is inspired by [cyanseek's argument](https://github.com/CGandGameEngineLearner/goldbach-proofs/discussions/6562#discussioncomment-20409753) and [fixed version of the notes](https://gist.github.com/cyanseek/2c8839710aeb13a18bb300d4435d6262/a36e6f6ec49d11d137578aa59b74d367e546265c). We use no verification result from those posts as a premise. We impose no condition on the binary digit of a center.

Use the [fixed bands](README.md#the-question), $Y=\log X$, $L=\lfloor(\log_2 X)/2\rfloor$, $K=\lfloor L/2\rfloor$, $A=[1,K]$ and $B=[K+1,L]$ in integer indices. Let $J_Z(m)$ count prime values of $m-2^i$ for $i\in Z$. Suppose along a sequence of integers $X\to\infty$ we have

$$
               \sum_{X\le m<2X}J_A(m)J_B(m)=o(X).                \tag{1}
$$

Fix $k\ge1$, $\eta>0$ and $0<\varepsilon<1$. Orient the bands as $Z,Z'$ in either order. Choose $U\subseteq Z$, $V\subseteq Z'$ each of size at least $\eta Y$ and put them in arbitrary orders. Choose either row of [the sieve table](MARKED_SIEVE.md#1-a-bound-at-each-displacement). Give each $(i,j)\in U\times V$ its own forbidden set $F_{ij}$ within that row's budget. Call $n$ good for $(i,j)$ if it is a product of **two** distinct primes with the stated size restrictions and both outside $F_{ij}$.

For all sufficiently large $X$ on the sequence, all but at most $\varepsilon|U||V|$ of the ordered pairs can serve as the first pair $(i_1,j_1)$ in the following construction. Set

$$
                t=\left\lfloor\sqrt{\frac{Y}{1000 k\log Y}}\right\rfloor .
$$

There exist $t$ distinct smaller primes $p_a$, $t$ distinct larger primes $q_b$ and $t$ pairs $(i_s,j_s)\in U\times V$ with these properties.

1. Every $n_{ab}=p_aq_b$ lies in $[X,2X-\sqrt X)$ and is good for **every** $(i_s,j_s)$. The $i_s$ have pairwise rank distances $\gg Y/t$ in $U$ and the $j_s$ have pairwise rank distances $\gg Y/t$ in $V$.
2. All $t^3$ centers $m_{abs}=n_{ab}+2^{i_s}$ are distinct odd composites in $[X,2X)$ with $J_Z(m_{abs})=0$. All $t^3$ numbers $m_{abs}-2^{j_s}$ are distinct primes.
3. For each $s$ there are sets $I_s\subset U$, $D_s\subset V$ of size $k$ containing $i_s,j_s$ respectively. They work simultaneously for all $a,b$. Within either set the rank gaps are $\gg Y$ in its given order. At $m=m_{abs}$ every $m-2^v$ for $v\in D_s$ is prime, and every $m-2^u$ for $u\in I_s$ is good for **every** $(u,v)$ with $v\in D_s$.

Constants are uniform in the subsets, orders and exclusions. They may depend on the fixed parameters. The table may depend on the first pair. We prove the assertion by retaining many incidences, finding many different labels on each retained semiprime, and finally selecting a common list of labels before extracting a complete bipartite graph on the prime factors.

## 2. Two elementary moment bounds

Take a large fixed $y\ge3$, the primorial $W=\prod_{\ell\le y}\ell$, $C=W/\varphi(W)$ and

$$
 S=\{X\le m<2X:m\equiv W/2\bmod W\}.
$$

Each $m\in S$ is odd and divisible by $3$. All $m-2^i$ with $1\le i\le L$ are units modulo $W$. Let $R(m)$ count the indices for which $m-2^i$ has no prime factor below $X^{1/8}$. The same count without any condition on $m$ is denoted by the same letter. We need

$$
 \sum_{m\in S}R(m)^2\ll C^2 X/W,\qquad
 \sum_{X\le m<2X}R(m)^4\ll X .                                  \tag{2}
$$

The first implied constant is absolute once $X$ is sufficiently large depending on $W$.

Here are details of the sieve bounds. For $d\ne0$ write $G(d)=|d|/\varphi(|d|)$. For any fixed $l>0$,

$$
       \sum_{1\le i,j\le L,\ i\ne j}G(2^i-2^j)^l\ll_l L^2 .        \tag{3}
$$

Indeed the odd prime divisors are those of $2^{|i-j|}-1$. Expand the product over odd squarefree $d$ with coefficients at most $D_l^{\omega(d)}/d$ for a fixed $D_l$. The probability cost of $d\mid 2^r-1$ in $1\le r\le L$ is at most $1/\operatorname{ord}_d(2)$. The sum of the coefficients with order at most $T$ is at most
$\prod_{\ell\mid\prod_{r\le T}(2^r-1)}(1+D_l/\ell)\ll_l(\log(2T))^{O_l(1)}$.
Use Mertens up to $T^3$ and the $O(T^2)$ bound for the logarithm of the integer product beyond that point. Summing on dyadic order ranges proves (3), counting $d=1$ separately.

For $r\le4$ distinct offsets $e_1,\ldots,e_r$ of size $O(\sqrt X)$, the count on an interval of length $X$ where all $m+e_i$ survive is

$$
       \ll_r \frac{X}{Y^r}\prod_{\alpha<\beta}G(e_\alpha-e_\beta)^r . \tag{4}
$$

On one progression of step $W$ an upper bound is the same expression times $C^r/W$, for fixed $W$ and large $X$. To see this use the [fixed dimension upper bound sieve](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/) at a sufficiently small fixed power of $X$ below $X^{1/8}$, with level $X^{1/3}$. Omit primes dividing $W$ and primes at most $2r$. The number of forbidden classes is $r$ except at divisors of differences, and at most $r$ everywhere. The inverse local products are bounded by the dimension $r$ Mertens bound. At a collision prime the ratio to the independent product is at most $(1-1/\ell)^{-r}$. The rounding errors sum to $O_r(X^{1/3}(\log X)^{O_r(1)})$ by counting at most $r^{\omega(d)}$ forbidden classes at each squarefree $d$. These estimates also apply without a class by setting $W=1$. Expanding the moments by distinct offsets, using (3) and Hölder for the finitely many differences, proves (2).

Two further uses will be helpful.

* For any fixed orders of $U,V$, the number of centers admitting a pair of distinct surviving indices within rank distance $\rho Y$ in either list is $O(\sqrt\rho X)$ for fixed $\rho>0$ and large $X$. Indeed there are $O(\rho Y^2)$ such pairs, so (4), Cauchy–Schwarz and (3) give this bound. The total of $R(m)^2$ on those centers is $O(\rho^{1/4} X)$ by (2).
* For a surviving $n\in[X,2X)$, form a graph on $U,V$ by joining $i,j$ when $n+2^i-2^j$ is prime. Here surviving means $n$ itself has no prime factor below $X^{1/8}$. The sum over these $n$ of the sums of squared degrees on **both** sides is $O(X)$. For the $i$ side use $\sum_m R(m)^3\ll X$ on the slightly enlarged center interval, or expand the squares directly. For the $j$ side the off-diagonal terms use (4) on offsets $0,2^i-2^j,2^{i'}-2^j$ with $i\ne i'$. Their differences up to sign are the three dyadic differences among $i,i',j$, so Hölder and (3) give $O(XY^3/Y^3)$. The diagonal uses two offsets and gives $O(XY^2/Y^2)$. The same direct argument works with the sides interchanged.

## 3. Keep many centers, then many labels at each product

An incidence is a triple $(n,i,j)$ with $i\in U,j\in V$, $n\in[X,2X-\sqrt X)$, $m=n+2^i\in S$, $n$ good for $(i,j)$, and $m-2^j$ prime. First allow $n$ prime as well. Apply [the sieve](MARKED_SIEVE.md) with $h=2^j-2^i$, $a=W/2-2^i\bmod W$. Both classes are units. Each pair starts with at least

$$
                   d_0 C^2 X/(WY^2)
$$

incidences for an absolute $d_0>0$. Set $M=C^2X/W$. We will lose fewer than $\varepsilon\eta^2 d_0 M/2$ incidences in aggregate.

First remove all centers with $J_Z(m)>0$. Every contributing such center has $J_{Z'}(m)>0$, so (1) bounds their number by $o(X)$. Their incidence cost is $o(X)$ by (2) and Cauchy–Schwarz. This also removes every prime $n$.

At each remaining center form a bipartite graph of its incidences on the surviving labels in $U,V$. Discard edges lying in no copy of $K_{k,k}$, the graph with two sets of $k$ vertices and all edges between them. The discarded graph is $K_{k,k}$-free. On at most $R$ vertices it has at most $\xi R^2+D_{\xi,k}$ edges for any fixed $\xi>0$. Indeed for large $R$ a larger edge count would give at least $\xi R/2$ vertices on one side of degree at least $\xi R/2$. Counting $k$-subsets of their neighbors gives some $k$-subset with at least $k$ common neighbors. The total loss is therefore

$$
                          O(\xi M)+D_{\xi,k}|S|.
$$

Choose $\xi$ small, then $y$ sufficiently large so $C$ is large. This makes both terms as small a fixed fraction of $M$ as required. Now fix $W$. Delete the centers with rank collisions at distance $\rho Y$ as in Section 2, choosing $\rho>0$ small enough after fixing $W$. Each surviving edge has a witness $K_{k,k}$ at its center with the required rank gaps.

Regroup the surviving incidences by $n$. In the graph at $n$, discard all edges touching a vertex of degree above a large fixed $D$. The squared-degree bound of Section 2 makes this cost $O(X/D)$. Discard all $n$ with fewer than $\delta Y$ remaining edges. The cost is $O(\delta X)$ since there are $O(X/Y)$ eligible $n$ by (4) with one offset. Take $D$ large and $\delta>0$ small after fixing $W$. These last deletions restrict the choice of distinguished edges only. The earlier witnesses at their centers remain valid in the original center graphs.

All costs fit the indicated budget by making each fixed fraction small and then taking $X$ large along (1). Thus except for at most $\varepsilon |U||V|$ pairs, each pair still occurs at

$$
                         \ge d_0 M/(2Y^2)                            \tag{5}
$$

different products $n$. Every such $n$ has at least $\delta Y$ surviving edges and maximum degree at most $D$.

## 4. One list for an entire table

Fix an initial pair satisfying (5). At each of its products choose $t$ distinguished edges starting with that pair. After choosing an edge forbid ranks within distance $\delta Y/(16Dt)$ of either endpoint on its respective side. In $t$ steps this costs at most $2Dt(2\delta Y/(16Dt)+1)<\delta Y$ edges for large $X$. Record also one witness $K_{k,k}$ for each chosen edge, placing the distinguished endpoints first in the lists of its vertices. There are at most $Y^{2kt}$ records since $L\le Y$. By pigeonholing, one fixed record works for $\gg_W X/Y^{2+2kt}$ different $n$.

Thin this set to prevent collisions between different products. Two products conflict if they could share a center or a prime of the form $n+2^i-2^j$ with the given bands. The possible differences are differences of powers or differences of two such differences. There are $O(Y^4)$ of them, so greedy selection costs a factor $O(Y^4)$. Within one product the centers are distinct by the ranks, and $2^i-2^j$ identifies the ordered pair by its sign and 2-adic valuation followed by the odd part. Thus the distinguished primes there are distinct as well.

Select a dyadic interval $[P,2P)$ for the smaller prime factor by pigeonholing over $O(Y)$ intervals. Use the integers in this interval as one vertex set and the integers in $[X/(2P),2X/P]$ as the other. Draw the prime factor pairs for the retained products in the chosen interval. The two sizes $M_1,M_2$ are $\asymp P,\asymp X/P$, both $\gg X^{1/8}$, and the edge density $\alpha$ satisfies

$$
                            \alpha\gg_W Y^{-7-2kt}.
$$

For large $X$, $\alpha M_1\ge 2t$. Counting $t$-subsets of neighbors of the second vertex set, discrete convexity of $\binom{d}{t}$ gives a $t$-subset in the first set with at least

$$
            M_2\,\frac{\binom{\lfloor\alpha M_1\rfloor}{t}}{\binom{M_1}{t}}
                       \ \ge\ M_2(\alpha/2)^t
$$

common neighbors. Indeed every numerator factor is at least $\alpha M_1-t$. This number of neighbors exceeds $t$, since

$$
       t\log(2/\alpha)\le 2kt^2\log Y+O_W(t\log Y)
                         \le (2/1000+o(1))Y .
$$

All endpoints of the resulting complete bipartite graph are primes. Each selected product has the same recorded labels, proving the three assertions.

The argument rules out failure supported by a collection of isolated semiprimes or by factors confined to the allowed deletion budgets. It does not give an upper bound on how many such tables can occur. In particular a lower bound for the number of entries in these tables is compatible with (1) until a further relation between genuine prime values at the different displacements is established.
