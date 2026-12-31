# Four origins for the same two primes

Use the [low and high bands](README.md#the-question) $A,B$, $Y=\log X$, $h_{ij}=2^j-2^i$ and $I=[X,2X)\cap\mathbb Z$. Fix a spacing $g\ge2$ and a small-factor exponent $0<\beta<1$. All constants below may depend on these. The result holds for **every sufficiently large scale** at which
$$
                             P_X\le0.18.                              \tag{1}
$$

## 1. The simultaneous result

A configuration consists of two primes $p<q$ in $I$ and two unordered pairs of indices $\{i,k\}\subset A,\ \{j,l\}\subset B$, with all four indices pairwise at distance at least $g$, satisfying
$$
                       q-p=h_{ij}+h_{kl}=h_{il}+h_{kj}.
$$
Its four origins are the numbers $y_{uv}=p+h_{uv}$ indexed by the four choices of $(u,v)$ in this rectangle. If $(u',v')$ is the complementary choice, then
$$
      p=y_{uv}-h_{uv},\qquad q=y_{uv}+h_{u'v'},\qquad
      y_{ij}+y_{kl}=y_{il}+y_{kj}=p+q.                               \tag{2}
$$
All four origins are distinct. A **hit** is the data $(y,\sigma,u,v)$ with $y+\sigma h_{uv}$ prime, $\sigma\in\{-1,1\}$. Each configuration uses eight hits, two at each origin.

**Theorem.** Under (1) there is a family of $\gg XY^2$ distinct ordered prime pairs with the following properties throughout the same family.

* Each origin that occurs belongs to $\asymp Y^2$ configurations. There are $\gg X$ origins.
* Each prime that occurs in a given role, smaller or larger, occurs in that role $\asymp Y^3$ times. Each role uses $\gg X/Y$ distinct primes.
* Every hit used at any of the four origins has $\gg Y$ choices of its partner hit, still in the family. Each four-index pattern that occurs has $\gg X/Y^2$ pairs. Hence the four origins can be changed using (2), and either prime can then be kept fixed while changing the other one in many ways.
* At each of the four origins the two specified hits are the only prime outputs among the eight positions $y\pm h_{uv}$ using that rectangle's two rows and two columns. The other six positions each have a prime factor below $X^\beta$.

One can also require, for any fixed $d\ge1$ and $0<\eta<1/2$, that **every** origin have at least $d$ distinct prime factors in $[X^\delta,X^\eta)$ for some fixed $0<\delta<\eta$. The remaining factor is unrestricted. The [product construction](COMMON_MULTIPLIER.md) makes use of this freedom.

At each retained origin we can select $\gg\log Y$ negative hits and $\gg\log Y$ positive hits such that **every** negative-positive pair belongs to the family at this origin. All selected indices can be mutually spaced by $g$. In the two signed subarrays on these indices, only the selected hits are prime. Each remaining output has a prime divisor below $X^\beta$. The three other origins for each of these pairs are mutually distinct over the entire selection. We can alternatively keep $\gg Y$ disjoint pairs of hits with the same spacing and small-factor properties if we only require the paired choices to belong to the family.

**Extra conclusion on a failing sequence.** If $P_X\to0$, every hit $(y,\sigma,u,v)$ used anywhere may satisfy
$$
       y+\sigma2^v-\sigma2^a\notin\mathbb P\quad(a\in B),\qquad
       y-\sigma2^u+\sigma2^b\notin\mathbb P\quad(b\in A).             \tag{3}
$$
These are exclusions at both associated centers, with no restriction on the test indices in the opposite band.

## 2. Counting first

By [the opposite-direction estimate](TWO_DIRECTIONS.md), the normalized average with the spacing condition is eventually greater than $0.0721-0.386\cdot0.18=0.00262$. Multiplying by $2X|A|^2|B|^2/Y^2$ and dividing by four gives $\gg XY^2$ configurations. A pair determines its indices uniquely. Indeed a sum of signed powers with gaps at least two has unique digits. Reduce modulo two to detect the last digit, and modulo four to decide its sign if nonzero. Subtract and divide by two. This also proves uniqueness when a signed sum is a difference of two of the selected powers. We can require the primes to be at least $5\sqrt X$ from the ends of $I$ at a loss $O(\sqrt X Y^4)$, keeping all subsequent tests within $I$.

We use the following bound repeatedly. For fixed $m$ and distinct offsets of size $O(\sqrt X)$, the number of integers in $I$ on which all $m$ translates have no prime factor below $X^\beta$ is
$$
                  \ll_{m,\beta} X Y^{-m}\Sigma_2(e)                 \tag{4}
$$
for the odd-prime singular factors of [the order estimate](GRID_ORDERS.md#2-the-estimate-needed-for-three-positions). This is the usual upper sieve as in [the grid proof](PRIME_GRIDS.md#2-an-upper-bound-with-one-or-two-marked-positions) with no marks, using a smaller fixed cutoff exponent if needed. Prime conditions are allowed. The factors have bounded mean over free indices when every nonzero difference has a free power with coefficient $\pm1$ or $\pm2$. This follows from [the order argument](THREE_CORNERS.md#5-sieve-estimates-and-the-local-benchmark), since 2 is invertible at the odd primes. For assignments with identified indices, first fix the pattern of identifications, sum only over distinct remaining positions, and count the free variables of that pattern.

For each $y$ in $I$ form the signed bipartite graph of all positions $y+\sigma h_{uv}$ free of prime factors below $X^\beta$. Write $e_y$ for its size, $d_y(t)$ for the degree of an exponent $t$, counting signs. For every fixed positive integer $s$,
$$
          \sum_y e_y^s\ll_s XY^s,\qquad
          \sum_y\sum_t d_y(t)^2\ll XY .                              \tag{5}
$$
For the first bound, $r$ distinct signed hits in the expansion have at most $2r$ free indices. Distinct signed offsets are different integers. For the second bound two different hits at a vertex have at most three free indices, and a repeated hit has two. In both bounds use (4). In particular the total number of configurations is $O(XY^2)$.

Let $b_p$ be the number of configurations at a prime in one given role. In either role
$$
                            \sum_p b_p^2\ll XY^5.                     \tag{6}
$$
The repeated-partner terms cost $O(XY^2)$ by uniqueness. For the others there are at most eight indices and three different prime positions. After cancellations the two distinct displacements differ by a nonempty sum with a free exponent of coefficient $\pm1$. Use (4) with $m=3$.

A configuration with an extra rough output at any one of its origins costs a total of $O(XY)$ over the family, since there are four free indices but three different rough outputs at that origin. Discard all such configurations.

## 3. Deleting small exceptional sets

Fix a large constant $C$. Remove all configurations touching an origin with $e_y>CY$ or a prime in a role with $b_p>CY^3$. By (5) with $s=3$ and (6) the total cost is $O(XY^2/C)$. On the remaining set each hit has at most $CY$ partners at its origin.

Now choose $D$ sufficiently large after $C$. Remove any configuration using a hit with at least one exponent of degree greater than $D$ in the original signed graph at that origin. There are $O(XY/D)$ such hits by (5), hence the loss is $O(CXY^2/D)$.

We can also discard any set of $\epsilon X$ origins at cost at most $\epsilon C^2 XY^2$. For the factor condition let $Z(n)$ count the distinct prime divisors in $[X^\delta,X^\eta)$. Its mean on $I$ is $M+o(1)$ and its variance at most $M+o(1)$, where $M=\log(\eta/\delta)$. Count multiples of one prime and of two distinct primes. All rounding errors in the normalized second moment cost $O(X^{2\eta-1})$, and Mertens gives the main terms. Choose $M$ large enough for the fraction with $Z(n)<d$ to be below $\epsilon$ by Chebyshev.

For (3) the total number of bad hits before pruning is $o(XY)$ on the given sequence. For a violation in the first test, the prime output and the other prime differ by a signed $2^a-2^u$. The total number of these prime pairs with their two indices is $o(X)$ by definition of $P_X$. There are $O(Y)$ choices for $v$, after which $y$ is fixed. Similarly use $v,b$ and the free choice of $u$ for the second test. Thus removing configurations touching a bad hit costs $o(XY^2)$ under the degree cutoff.

Choose the constants in this order to retain at least a fixed positive multiple of $XY^2$ configurations.

## 4. Simultaneous lower bounds

Delete configurations iteratively when they touch any of the following objects of current positive degree less than the indicated threshold. The degree counts configurations still present. Use a small constant $\tau>0$.

| Object | Number of possible objects | Threshold |
|---|---:|---:|
| origin | $O(X)$ | $\tau Y^2$ |
| prime in one role | $O(X/Y)$ | $\tau Y^3$ |
| prime hit | $O(XY)$ | $\tau Y$ |
| four-index pattern | $O(Y^4)$ | $\tau X/Y^2$ |

Delete the whole star of that object. The bound on hit counts follows from (5). Each object is charged at most once so the total cost is $O(\tau XY^2)$. There is a positive proportion left for sufficiently small $\tau$. This is one family for all the conclusions. The upper bounds for degrees remain valid. In particular the number of distinct origins and the number of distinct prime endpoints in either role have the asserted orders of magnitude.

## 5. Large simultaneous selections

Fix a retained origin $y$. Create a bipartite graph $H_y$ with the retained negative and positive hits as its two sides. An edge is a retained configuration through $y$. There are at most $CY$ vertices on either side and at least $\tau Y^2$ edges. Two hits conflict if their indices violate the required spacing, or there is any rough signed entry between the row of one and the column of the other. Here and below the rough entries are tested on the original graph in §2. Each hit has at most $O_{D,g}(1)$ conflicts. For spacing, only boundedly many indices are forbidden and any index occurring in a retained hit has degree at most $D$. For the other conflicts there are at most $D$ neighbors of either endpoint and each neighbor occurring in a retained hit has degree at most $D$. By the extra-output deletion and spacing, no edge of $H_y$ joins conflicting vertices. A retained hit also has no rough entry of the other sign at its own position.

Greedily select edges, each time deleting all edges meeting either endpoint or one of its conflicts. Each step costs $O_{C,D,g}(Y)$ edges. Thus $\gg Y$ disjoint paired choices can be retained.

For the complete bipartite selection color the conflict graph on each side with boundedly many colors, using greedy coloring. Some color pair still contains $\gg Y^2$ edges. Both color classes have sizes between positive constant multiples of $Y$, and the edge density is at least some $c>0$. Choose $k=\lfloor c'\log Y\rfloor$ independent vertices with replacement on the first side. The expected common neighbor fraction on the other side is at least $c^k$ by Jensen. Choose $c'$ so small that $c^k\ge Y^{-1/3}$. Repetition on the first side has probability $O(k^2/Y)$ and the fraction is bounded by one. Thus we may choose distinct vertices with at least $k$ common neighbors. These give the required selection. Conflicts within a side are excluded by the coloring, and across sides by membership in $H_y$.

In either selection write the indices of a negative and a positive hit joined by a selected edge as $(i,j)$ and $(k,l)$ respectively. The other three origins relative to $y$ are translated by
$$
                 2^i-2^k,\qquad 2^l-2^j,\qquad
                 2^i-2^k+2^l-2^j .                                  \tag{7}
$$
Their signed digits have the required gaps. They distinguish the three types and the edge, since each selected index belongs to a single hit. This proves the assertions about distinct origins.

The proof does not put a prime at any of those origins. In fact all four may be required to have many prime divisors. The prime pair lies at the two endpoints of (2), with a different displacement on each side of an origin. Equal displacements would give a different question.
