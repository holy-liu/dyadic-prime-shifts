# A three-prime test at a fixed primorial

In the [three-corner theorem](THREE_CORNERS.md) the lower bound of four uses an iterated limit. Here the modulus can be fixed once and for all. We use integrality of the two center degrees and condition on additional small primes. An independent calculation bounds the average of the local factors. It does not bound the actual three-prime count.

## 1. Results

Use $P_X$ from [the question](README.md#the-question), and $T_{X,w}$ from [the three-corner normalization](THREE_CORNERS.md#2-normalization). The latter counts triples with no cross-band difference among the three primes. The support restriction on the root and the normalization depend on $W=\prod_{\ell\le w}\ell$. Write $L_{X,w}$ for the average of the local product (11) in the three-corner note, with excluded tuples given weight zero.

For each row of the table we obtain
$$
      \liminf_X (T_{X,w}+C P_X)>B,\qquad
      \limsup_X L_{X,w}<D .                                         \tag{1}
$$

| $w$ | $W$ | $B$ | $C$ | $D$ |
|---:|---:|---:|---:|---:|
| 5 | 30 | 1.709762 | 37.855079 | 1.513184 |
| 7 | 210 | 1.970942 | 244.744668 | 1.262329 |
| 11 | 2310 | 2.112695 | 2528.354006 | 1.214060 |
| 13 | 30030 | 2.232447 | 25852.045686 | 1.180704 |

For example $\limsup T_{X,5}\le1.52$ would give $\liminf P_X>0.005$. The alternative $\limsup T_{X,7}\le1.27$ would give $\liminf P_X>0.00286$. Both upper estimates for $T$ remain open. If the split fails, even at $W=210$ the actual three-prime count exceeds the local prediction by more than $0.7086$ in this normalization along a failing sequence.

## 2. Using the integer degrees

Keep the notation of the three-corner note. In particular $M_C$ is the size of the trimmed band of color $C$, $d_C=M_C/b$ and $\lambda_C=M_C R/Y$. Below $C$ as a band label is independent of the coefficient in (1). Both $\lambda_C$ tend to
$$
                         \lambda=R/(4\log 2).
$$
Choose $n$ uniformly in $\mathcal V$, then $i,j$ independently in $A_t,B_t$ for its class $r_t$. Set $x=J_A(n+2^i)$ and $y=J_B(n+2^j)$. These are positive integers. Removing the original hit from each degree gives
$$
            \lambda_A\lambda_B T_{X,w}
              =\mathbb E[(x-1)(y-1)]+o_W(1).                         \tag{2}
$$
Indeed, the product counts all $k\ne i,l\ne j$ producing the two additional primes. This leaves only the distance-one exclusions to enforce. The resulting offsets are distinct even for adjacent indices since the two bands are disjoint. There are $O(Y^3)$ excluded index tuples, each costing $O(X(\log Y)^{O(1)}/Y^3)$ by [the three-position sieve bound](THREE_CORNERS.md#5-sieve-estimates-and-the-local-benchmark) and $G(d)\ll\log Y$ for nonzero $|d|\ll\sqrt X$. For the latter estimate use Mertens up to $Y^3$ and count the remaining prime divisors. The total is $o_W(Nd_A d_B)$.

Put $f(s)=u(3-s)_++v(2-s)_+$ with the following constants.

| $W$ | $a$ | $b_0$ | $u$ | $v$ | $k=b_0-2f(1)+f(2)$ |
|---:|---:|---:|---:|---:|---:|
| 30 | 12 | 12 | 0 | 0 | 12 |
| 210 | 20 | 24 | $8/5$ | $4/5$ | $88/5$ |
| 2310 or 30030 | 27 | 36 | 4 | 1 | 22 |

For all positive integers $x,y$,
$$
        (x-1)(y-1)+\frac{b_0-f(x)}x+\frac{b_0-f(y)}y\ge a .           \tag{3}
$$
One short verification treats $x\le y$. For $x=1$ its own fraction is $a$. For $x\ge2,y\ge a+1$ the product suffices. The remaining finite range is checked by the [rational script](check_fixed_corners.py). The [Lean proof](FixedCornerChecks.lean) instead separates small degrees and uses inequalities between consecutive integers. For instance in the second row, when $x,y\ge3$ one uses $24/x\ge14-2x$ and the same inequality for $y$.

Let $h(s)=b_0-f(s)$ for $s>0$ and $h(0)=0$. For nonnegative integer counts $s,t$ at **one** center,
$$
             h(s)+h(t)\le b_0-f(s+t)+kst .                           \tag{4}
$$
With either count zero this follows from $f(0)\le b_0$. At $(1,1)$ it is equality. Otherwise $st\ge2$ and $2k\ge b_0$, while $f(s+t)\le f(s)+f(t)$.

In taking expectations in (3), the first fraction contributes exactly
$$
        \frac{1}{N d_A}\sum_{m\equiv c\bmod W} h(J_A(m)).
$$
In fact each center with $s$ hits appears $s$ times. The other fraction has the corresponding formula for $B$. Both $Nd_C$ are asymptotic to $\lambda X/W$. Since $h$ is bounded, we may use those asymptotics and discard the $O(\sqrt X+1)$ boundary centers. Write $\mathbb E_c$ for uniform averaging over $m\in I$ in this class. By (2)–(4),
$$
 \lambda^2 T_{X,w}\ \ge\
   a-\frac{b_0}{\lambda}+\frac{\mathbb E_c f(J_A+J_B)}{\lambda}
    -\frac{kW}{8\lambda(\log 2)^2}P_X+o_W(1).                        \tag{5}
$$
Here we used the bound on the full number of cross pairs from the definition of $P_X$. The normalization replacements are valid since both $T_{X,w}$ and $P_X$ are bounded for fixed $W$ by the same upper sieve and order estimates, in dimensions three and two.

## 3. The extra contribution from small primes

Use the primes greater than $w$ in
$$
  \{11,13,17,19,23,31,41,43,73,89,113,127,151,241,257,331\}.
$$
For each such prime $\ell$ let $t_\ell=\operatorname{ord}_\ell(2)$. Record whether the center modulo $\ell$ belongs to the subgroup generated by two. In the limit over the center class the records are independent, with success probabilities $t_\ell/\ell$, by the Chinese remainder theorem. Define $Z_\ell$ to be
$$
 \frac{\ell}{\ell-1}
 \begin{cases}
      1-1/t_\ell &\text{on success},\\
      1 &\text{otherwise}.
 \end{cases}
$$
For each fixed exponent, conditional on success there is one forbidden residue out of the $t_\ell$ choices. On failure there is none. Thus the conditional mean of $J_A+J_B$ given **only these records** tends to $2\lambda\prod Z_\ell$. This follows from the prime number theorem on the finitely many resulting progressions. Changing the endpoints by $O(\sqrt X)$ is harmless uniformly in the exponent. We average the center residue within each record, so no independence of the orders or of the different exponents is needed.

The function $f$ is convex. Jensen gives
$$
     \liminf_X\mathbb E_c f(J_A+J_B)\ge
     \Delta_W:=\mathbb E f\left(2\lambda\prod Z_\ell\right).
$$
For the four rows, lower bounds for $\Delta_W$ are respectively $0,0.184804,0.183186,0.072595$. Thus the first part of (1) follows by rounding
$$
       (a-b_0/\lambda)/\lambda^2+\Delta_W/\lambda^3
            \quad\text{down and}\quad
       \frac{kW}{8\lambda^3(\log 2)^2}\quad\text{up}.                 \tag{6}
$$

## 4. Bounding the local product

Write $d_1=2^i-2^k,d_2=2^j-2^l,d_3=d_1-d_2$ and $G_W(d)=\prod_{\ell\mid d,\ \ell>w}\ell/(\ell-1)$. For nonzero differences the product in [equation (11)](THREE_CORNERS.md#5-sieve-estimates-and-the-local-benchmark) is bounded by $G_W(d_1)G_W(d_2)G_W(d_3)$. With no collision the local factor is at most one. With one colliding pair it is at most $\ell/(\ell-1)$. With all three positions equal modulo $\ell$ it is $(\ell/(\ell-1))^2$.

For odd squarefree $m$ set
$$
 c_\ell=(\ell/(\ell-1))^{3/2}-1,\qquad
 c(m)=\prod_{\ell\mid m}c_\ell,\qquad
 Q_w=\sum_{(m,W)=1}\frac{c(m)}{\operatorname{ord}_m(2)}
$$
where the sum is over those squarefree integers, and $m=1$ has order one and weight one. Then
$$
                        \limsup_X L_{X,w}\le Q_w^2 .                \tag{7}
$$
Indeed, hold $t,i,j$ fixed. For any two different labels $a,b'$ from $\{1,2,3\}$ the two divisibilities $m\mid d_a$ and $m'\mid d_{b'}$ together have probability at most
$$
 (1/\operatorname{ord}_m(2)+O_W(1/Y))
 (1/\operatorname{ord}_{m'}(2)+O_W(1/Y)).
$$
For $d_1,d_2$ this follows by independent choices of $k,l$. When one label is three, first choose the index for the other difference, then use the remaining free index in $d_3$. Insert spacing by discarding assignments. As in the three-corner argument, cut the products at $Y^3$, at a uniform multiplicative cost $1+o(1)$. The errors after expansion are $o_W(1)$ since $\prod_{\ell\le Y^3}(1+c_\ell)$ is at most a fixed power of $\log Y$. This gives the bound $Q_w^2+o_W(1)$ for the mean of $(G_W(d_a)G_W(d_{b'}))^{3/2}$ on the retained assignments, using the original denominator. Hölder over the three unordered pairs gives (7).

### A numerical upper bound with a tail estimate

Take $H=2^{20}$. For primes at most 43 and greater than $w$ group the squarefree products by order, with total coefficient $B_t$ at order $t$. Starting with $B_1=1$, each prime $\ell$ adds $c_\ell B_t$ to the old table at index $\operatorname{lcm}(t,t_\ell)$. The contribution from this part is $\sum_t B_t/t$. For a largest prime $43<p<H$ the additional contribution is at most
$$
 c_p\prod_{43<\ell<p}(1+c_\ell)
                  \sum_t\frac{B_t}{\operatorname{lcm}(t,t_p)} .
$$
We keep the order of the small product and that of the largest prime, ignoring all intermediate order restrictions.

For $p>H$, $c_p\le1.501/p$ by differentiating $(1-x)^{-3/2}$. In each dyadic interval $(M,2M]$ with $M\ge H$, the product of its primes divides $\binom{2M}M\le4^M$. Thus the sum of their reciprocals is at most $2/\log_2 M$ and the product of $1+c_p$ is below $\exp(3.002/20)<1.17$. Also
$$
       \sum_{M<p\le2M}\frac1{p t_p}
                \le \frac3{\sqrt M\log_2 M}.
$$
For orders above $\sqrt M$ use the preceding reciprocal bound. For each $t\le\sqrt M$, primes of order $t$ divide $2^t-1$ and there are at most $t/\log_2 M$ of them in this interval.

The contribution with largest prime above $H$ is consequently less than
$$
  \prod_{w<\ell<H}(1+c_\ell)
   \cdot 6\cdot1.17\cdot\frac{3\cdot1.501}{20\cdot1024}.
$$
Here the successive bounds have ratio at most $1.17/\sqrt2<5/6$. The [script](check_fixed_corners.py) rounds coefficients and products upward at scale $10^{22}$, then squares the upper bound for $Q_w$. It checks the last column in (1) by rational comparisons. In (6) it uses a lower and upper sum for $2\operatorname{atanh}(1/3)=\log 2$. Decimal printing is separate from those checks.
