# Prime grids at one factored origin

In the [three-corner theorem](THREE_CORNERS.md) the common origin can be composite. Here we restrict its factorization and obtain many configurations **at one and the same origin**. We also extract [Cartesian products of primes](GRID_TABLES.md) with identical prescribed positions of prime outputs.

Write $Y=\log X$, $I=[X,2X)\cap\mathbb Z$ and use the [low and high bands](README.md#the-question) $A,B$. Let $h_{ij}=2^j-2^i$ for $i\in A,j\in B$. Fix a sign $\sigma\in\{-1,1\}$, positive integers $r,g$ and a real $\beta>0$. Consider the array
$$
                    y+\sigma h_{ij}\qquad(i\in A,\ j\in B).
$$

## 1. Results

In a block choose $r+1$ low and $r+1$ high indices and distinguish one of each, $i,j$. Require every entry in **row $i$ or column $j$** of the block to be prime. Thus there are $2r+1$ prescribed primes. For instance, with $r=2$ the pattern is
$$
        \begin{pmatrix}
            P & P & P\\ P & * & *\\ P & * & *
        \end{pmatrix}.
$$
All the other entries of the block, and all entries between different selected blocks, must have a prime factor below $X^\beta$. The indices of all blocks together must have pairwise distances at least $g$.

**Theorem.** Use the [marked origins](MARKED_ORIGIN.md#1-two-choices-of-the-factor-range)
$$
 y=sd\in I_*,\qquad
 d\text{ prime or a product of two distinct primes},\qquad P^-(d)\ge X^{1/8}.
$$
The prime $s$ lies in one of the two ranges below. With $M$ its range's reciprocal prime sum, there are $\gg XM/Y$ distinct such $y$ for which we can select $\gg Y$ disjoint blocks satisfying all the conditions simultaneously.

* For $\exp(Y^{1/4})\le s<\exp(Y^{1/2})$ the number of origins is $\gg X\log Y/Y$.
* For a sufficiently small **fixed** $\delta>0$ one can require $X^\delta\le s<X^{1/1000}$. There are then $\gg X/Y$ origins, all of whose prime factors are at least $X^\delta$.

The constants may depend on the fixed parameters. The sign can be chosen either way. We do not claim that the same origins work for both signs. The count of origins has the same order as the size of the candidate set. Each prime output in a selected array is distinct since the differences are distinct.

For any other row $k$ and column $l$ of a block, put
$$
  n=y+\sigma h_{ij},\quad p=y+\sigma h_{kj},\quad q=y+\sigma h_{il},
  \quad z'=y+\sigma(h_{ij}+h_{kl}).
$$
The three primes also equal $z'-\sigma h_{kl},z'-\sigma h_{il},z'-\sigma h_{kj}$ respectively. We can require **every** such opposite origin $z'$ to have a prime factor below $X^\beta$.

**If the split fails.** Suppose $P_X\to0$ on a sequence. For every prescribed prime $y+\sigma h_{uv}$ the selection on this sequence may also impose
$$
 \begin{aligned}
  y+\sigma 2^v-\sigma 2^a&\notin\mathbb P &&(a\in B),\\
  y-\sigma 2^u+\sigma 2^b&\notin\mathbb P &&(b\in A).
 \end{aligned}                                                       \tag{1}
$$
Thus each of the two centers has no prime hits from the opposite band. The exclusions here use the full bands. The unconditional assertion does not require these exclusions.

## 2. An upper bound with one or two marked positions

Write $\mathcal Z$ for the candidate set of origins. We give the estimates for the counting arguments below. For a fixed number $s_0$ of distinct positions $x+e_u$, $|e_u|\ll\sqrt X$, take $x$ in an interval of length $O(X)$ near $X$. Require one or two of the positions to be in $\mathcal Z$ and all others to have no prime factor below $X^\gamma$ for a fixed sufficiently small $\gamma>0$. Use $a_0\in\{1,2\}$ for the number of marked positions. For any fixed even squarefree $W$ restrict $x$ to a specified class modulo $W$. The upper bound is
$$
  \ll_{s_0,\gamma}
       \frac XW (R/Y)^{s_0} M^{a_0}\Sigma_W(e),
       \qquad R=W/\varphi(W),                                      \tag{2}
$$
where $\Sigma_W$ is defined in [the order estimate](GRID_ORDERS.md#2-the-estimate-needed-for-three-positions). The implied constant is independent of $W$ and the second range's lower exponent once $X$ is sufficiently large depending on them. Positions required to be prime can use the same bound.

To prove (2), sum over the marked prime divisors $s$ or $s,t$. They are at most $X^{1/1000}$ and exceed every fixed power of $Y$. Impose the divisibilities by the Chinese remainder theorem. Distinct marks leave one class of step $Ws$ or $Wst$. Sieve the positions by primes up to $X^{\gamma'}$ omitting primes of the step. Take $\gamma'$ sufficiently small depending on $s_0$, below both $\gamma$ and $1/8$. This is valid at the marked positions by the cofactor condition. The [fixed-dimension upper sieve](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/) has the required level, for instance $X^{1/3}$, with $O_{s_0}(X^{1/3}Y^{O_{s_0}(1)})$ rounding error per progression. Indeed the number of forbidden classes at any sieve prime is at most $s_0$, and the product for the inverse local densities has the dimension $s_0$ bound by Mertens, treating primes up to $2s_0$ separately. A zero local factor outside $W$ makes the count zero. The omitted marks change the normalized product by $1+o(1)$, as do primes above the sieve cutoff, by counting divisors of the differences. The product of the independent densities gives $\ll_{s_0,\gamma}(R/Y)^{s_0}$. Nonzero normalized products are bounded below in terms of $s_0$ since the noncollision factors at large primes are $1+O_{s_0}(\ell^{-2})$.

For equal marks the prime must divide the nonzero difference of the two marked positions. Its reciprocal sum is smaller than any fixed negative power of $Y$, and only a step $Ws$ is used. Summing the progression bounds costs $O(M^{a_0})$ in all cases. The total rounding error is negligible even after the $O(X^{2/1000})$ possible choices.

## 3. Supply of entries with large degrees in both directions

Use the integer $B_0$, period $2b$, moduli $W,V$ and factors $R,Q$ from [the simultaneous congruences](GRID_ORDERS.md). Put $c=W/2$. In this section use only linked $i,j$, meaning $j-i\equiv b\bmod 2b$. Require
$$
        y\equiv c-\sigma2^j\equiv c+\sigma2^i\bmod W .
$$
Then $y$ and $n=y+\sigma h_{ij}$ are both units modulo $W$. Both centers
$$
        m=y+\sigma2^j=n+\sigma2^i,\qquad
        m'=y-\sigma2^i=n-\sigma2^j
$$
are $c\bmod W$. There are $\gg Y^2/b$ linked pairs for fixed $B_0$ and large $X$. By [the marked lower bound](MARKED_ORIGIN.md) and $S_W(h_{ij})\gg Q$, the count of $(y,i,j)$ satisfying these restrictions with $y\in\mathcal Z$ and $n$ prime is at least an absolute constant times
$$
                    N_0=\frac XW\,\frac{R^2 Q M}{b}.                \tag{3}
$$

Call a hit at $m$ any low index $i$ with $m-\sigma 2^i$ prime. At $m'$ count high indices $j$ with $m'+\sigma 2^j$ prime. We claim that for any fixed integer $K_0$, both hit counts can be required to be at least $K_0$ while retaining $\gg N_0$ entries. The following second moment prevents all the linked pairs from concentrating at low-degree centers.

For an incidence $(m,i)$ with $m\equiv c\bmod W$ and a low hit, let
$$
       D(m,i)=\sum_{\substack{j\in B\\j-i\equiv b\bmod 2b}}
                           \mathbf1_{\mathcal Z}(m-\sigma2^j).
$$
Use centers within $I$, as ensured by the interior margin. Then
$$
 \sum_{m,i\ {\rm incident}}D(m,i)^2
 \ll N_0+\frac XW\,\frac{R^3 Q^2 M^2}{b^2}(\log B_0)^{3/16}.          \tag{4}
$$
For the repeated index use (2) for two positions and the pair estimate in [the order calculation](GRID_ORDERS.md#2-the-estimate-needed-for-three-positions), summing over $O(Y^2/b)$ pairs. For distinct $j,j'$ use (2) for three positions with two marks and that note's triple estimate, summing over $O(Y^3/b^2)$ choices. The proof for the center $m'$ interchanges the bands and reverses signs. The constants in (3)–(4) can be taken absolute since only primality and the fixed cofactor cutoff are required there.

There are at most $O(K_0 X/W)$ incidences at centers with fewer than $K_0$ hits. Cauchy and (4) show that the fraction lost, measured against $N_0$, is
$$
   \ll\sqrt{K_0\left(\frac{b}{R^2 Q M}
                    +\frac{(\log B_0)^{3/16}}R\right)} .            \tag{5}
$$
First take $B_0$ so large that the second term is sufficiently small, using $R\gg(\log B_0)^{1/4}$. For the first range $M$ tends to infinity. For the second, now fix $\delta$ small enough to make its limiting value sufficiently large. This proves the claim for both centers by a union bound. In the rest of the proof all these choices are fixed. We have $\gg XM$ entries left.

## 4. Removing exceptional entries

For each $y\in\mathcal Z$ form a bipartite graph $G_y$ on $A,B$ by joining $u,v$ if $y+\sigma h_{uv}$ has no prime factor below $X^{\gamma}$, where $0<\gamma<\min(\beta,1/8)$ is fixed. This includes every prime entry. Let $e_y$ be its edge count and $d_y$ its degree function. The entries from §3 are candidates for the distinguished edge of a block.

We will use the following counting rule with no congruence restriction other than parity. A fixed simple bipartite graph on $v$ labeled indices with $e$ edges contributes
$$
                       O(XM Y^{v-e-1})                              \tag{6}
$$
embeddings over all the origins, when vertices on either side have distinct indices. To see this apply (2) with $W=2$ to the marked origin and the $e$ different outputs. There are at most $O(Y^v)$ assignments. The singular factors have bounded average by [the order argument for free indices](THREE_CORNERS.md#5-sieve-estimates-and-the-local-benchmark). Every nonzero difference here has a free power with coefficient $1$ or $-1$, including when the two edges share a vertex. Index exclusions can be applied after bounding the divisibility counts. If a walk identifies vertices, first pass to its simple graph of distinct vertices and distinct edges. There are boundedly many patterns for any fixed length.

Consequently
$$
 \sum_y e_y\ll XM,\qquad \sum_y e_y^2\ll XMY,\qquad
 \sum_y\sum_{uv\in E(G_y)}d_y(u)d_y(v)\ll XM .                        \tag{7}
$$
The last sum counts three-edge walks. Each graph obtained from one is connected, so $v\le e+1$. There are only $O(XM/Y)$ four-cycles by (6). Discard every candidate edge on any such cycle. A remaining candidate has no rough edge from a second row neighbor to a second column neighbor.

Also discard a candidate $ij$ if two other incident prime entries $kj,il$ give a rough opposite origin $z'=y+\sigma(h_{ij}+h_{kl})$. The additional position is distinct from $y$ and the three prime outputs. Its differences with the three outputs are signed single displacements, and its difference with $y$ contains four distinct powers. Thus the same proof with five positions and four free indices costs only $O(XM/Y)$.

### Extra exclusions along a failing sequence

Only for the conditional conclusion, call a prime edge bad if it violates (1). Over all $y$ there are $o(XM)$ bad edges. For the first line, write $m=y+\sigma2^v$. Summing the number of low prime hits over centers with at least one high prime hit is $o(X)$ since each hit is charged to a cross pair. For the reflected orientation the same estimate follows by translating to prime pairs at the same differences. The interior margin places all tested primes in $I$. For each low hit give it weight $\sum_{v\in B}\mathbf1_{\mathcal Z}(m-\sigma2^v)$. The sum of squared weights over all low hits is $O(XM^2)$ by (2) with $W=2$, separating repeated and distinct indices and using the free-index order bound. Cauchy gives $o(XM)$. The second line follows with signs and bands exchanged.

Discard candidate edges equal or adjacent to bad edges. Indeed their number is at most the sum of $d_y(u)+d_y(v)$ over bad edges $uv$. By Cauchy this is $o(XM)$, since
$$
    \sum_y\sum_{uv\in E(G_y)}(d_y(u)+d_y(v))^2\ll XM .
$$
The bound follows from (6) for the stars with at most three edges obtained by expanding the squares.

## 5. Selecting the blocks

For an edge $uv$ let its cost be the sum of degrees at all neighbors of $u$ and all neighbors of $v$, including the two endpoints. Summed over all edges and origins this is exactly twice the last sum in (7). Discard candidates of cost above a sufficiently large fixed $D$. We retain $\gg XM$ candidates, each having both endpoints and every neighbor of those endpoints of degree at most $D$ in $G_y$.

Take $K_0> (2r+2)(2g+1)$ in §3. The number of linked pairs with $|i-j|<g$ is bounded in terms of $g$ since the bands are adjacent. Their total contribution is at most $O_g(|\mathcal Z|)=o(XM)$. At each remaining candidate choose $r$ more prime entries in its column and $r$ in its row, avoiding indices at distance less than $g$ from any already chosen index. This is possible by the choice of $K_0$, since the two centers in §3 give exactly those lists of prime entries. The four-cycle exclusion guarantees the required small factor at every unprescribed position within the block.

For each origin choose such blocks greedily. After a selection, forbid all indices too close to any index just selected and all neighbors in $G_y$ of any selected index. This rules out only $O_{D,r,g}(1)$ vertices. Any of these vertices used by a candidate block has degree at most $D$, and can belong to only $O_D(1)$ candidate blocks. Indeed the distinguished edge is incident to that vertex or to one of its neighbors of degree at most $D$ in that block. Hence one selection costs only a bounded number of candidates. The resulting blocks have the stated separation, and no rough edge joins different blocks.

If $b_y$ counts the selected blocks, then $\sum b_y\gg XM$ and $b_y\le Y/\log 2$. Since $|\mathcal Z|\ll XM/Y$, at least $\gg XM/Y$ origins have $b_y\gg Y$. This proves the theorem.

## 6. Limits of the result

All the displayed prime entries for one origin use exactly the same integer $y$ and the exact displacements $h_{ij}$. The selection of a sign is made before the proof. The small prime factor of $y$ is essential to the extra mass $M$ in (5). A prime origin has no such factor. The argument therefore gives no lower bound for the original prime-prime entry. See [the product tables](GRID_TABLES.md) for what can be retained simultaneously at many origins.

The proof uses the [linear sieve and switching](MARKED_ORIGIN.md) and a [multiplicative order estimate](GRID_ORDERS.md). The [finite Lean checks](PrimeGridChecks.lean) and [exact computations](check_prime_grids.py) cover selected steps. The asymptotic theorem is a written argument.
