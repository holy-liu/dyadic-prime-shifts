# Simultaneous choices at a middle prime

We use the [prime path estimate](PRIME_PATHS.md). Fix $0<\eta<1$, a spacing $g\ge2$ and an integer $m\ge2$. Write $Y=\log X$ and suppose $P_X\le0.4$ at a sufficiently large scale.

There are $k,l\in\{2,3\}$ and $\gg X/Y$ primes $p\in I$ such that each $p$ has
$$
 \begin{array}{ll}
   \gg Y^{2k-1}&\text{distinct primes }q=p-\sum_{i\in U,j\in V}^{\rm paired} h_{ij},\\
   \gg Y^{2l-1}&\text{distinct primes }r=p+\sum_{i\in U',j\in V'}^{\rm paired} h_{ij}.
 \end{array}                                                        \tag{1}
$$
Here a lower partner uses a $k$-element set $U$ of low indices and a $k$-element set $V$ of high indices. Pair them by **any** bijection and add the resulting $h_{ij}=2^j-2^i$. The upper partner uses two $l$-element sets in the same way. All primes belong to $I$. The lengths can depend on $X$ and are common to these middle primes at that scale.

There are $\gg XY^{2k+2l-3}$ distinct increasing triples $(q,p,r)$ of this kind whose combined indices have minimum spacing $g$ and whose following path property holds. For every pair of subsets $T\subset U\cup U'$, $W\subset V\cup V'$ of equal size consider
$$
                  q+\sum_{j\in W}2^j-\sum_{i\in T}2^i.                \tag{2}
$$
Exactly three of the $\binom{2k+2l}{k+l}$ distinct positions are prime, namely $q,p,r$. All others have a prime divisor below $X^\eta$. This permits every change of partners
$$
                  h_{ij}+h_{ab}=h_{ib}+h_{aj}
$$
across the entire path, including switches that use one step from each side of the middle prime.

**Simultaneous selection.** At each of $\gg X/Y$ such $p$, we can select
$$
                      \gg_m Y^{1/(m-1)}
$$
partners on each side with all indices mutually spaced by at least $g$. From any set of at most $m$ of the selected partners on either or both sides, pool their indices in a set $J$. Among the integers
$$
               p+\sum_{j\in J}\epsilon_j2^j,\qquad
                           \epsilon_j\in\{-1,0,1\},                  \tag{3}
$$
the only primes are $p$ and those partners. Every other integer in (3) has a prime divisor below $X^\eta$. In particular for $m=2$ we get $\gg Y$ choices on each side with (2) valid for every pair of opposite choices. The order $Y$ for this selection is best possible under disjointness of indices.

## 1. How many partners?

Require spacing $g$ within each partner from the start. This changes the bound on $H_X$ by $o(1)$, since deleting a fraction $O_g(1/Y)$ of the terms costs $O_g((\log Y)/Y)$ by the upper sieve at nonzero displacements. All four averages can also be restricted to middle primes at distance at least $10m\sqrt X$ from the endpoints, by the trivial bound $O(Y)$ per average. This ensures that (3) remains in $I$.

For a prime $p$ let $b_{p,j}^\pm$ count partners of length $j$ and sign $\pm$, keeping the unordered exponent sets, with $j=2,3$. The displacement determines these sets. In fact any expansion with signed binary digits and no adjacent nonzero digits is unique, by reducing successively modulo two and four. The corresponding restricted $L_j,R_j$ at $p$ equal
$$
        \frac{Y(j!)^2}{2|A|^j|B|^j}\,b_{p,j}^\pm .
$$
We have
$$
              \sum_p (b_{p,j}^\pm)^2\ll X Y^{4j-3}.                 \tag{4}
$$
For different partners there are at most $4j$ free indices and three distinct prime positions. The [tuple upper sieve and order estimate](FOUR_ORIGINS.md#2-counting-first) give (4) since every nonzero difference has a free power with coefficient $\pm1$ or $\pm2$. First fix any identifications of indices. For repeated partners there are $2j$ indices and two prime positions, costing $O(XY^{2j-2})$.

Thus the four normalized counts have bounded second moments for the measure giving mass $Y/X$ to each prime. This measure has total mass $1+o(1)$. By (1) of [the path estimate](PRIME_PATHS.md), the minimum of the two mixtures has integral bounded below by a positive constant. Remove the part on which the minimum is smaller than a sufficiently small fixed constant. Cauchy–Schwarz shows that a set of primes of mass bounded below remains. On each side some length reaches the threshold. Choosing the most frequent pair of lengths gives (1).

## 2. Excluding extra positions

Fix one of the middle primes just found and draw partners independently and uniformly from the two lists, with a given sequence of $a$ side choices, $1\le a\le m$. Write $j_1,\ldots,j_a$ for their lengths and $n=2\sum j_i$. Call a draw bad if spacing fails anywhere, or if an additional position in (3) has no prime divisor below $X^\eta$. Averaging also over those middle primes, we claim that the bad probability is $O_m(1/Y)$.

The denominator in the probability for each fixed $p$ is $\gg Y^{n-a}$. Hence it suffices to bound the total number of bad draws including $p$ by $O_m(XY^{n-a-2})$. Here and below constants can also depend on the fixed $g,\eta$.

* A repeated partner can be charged by probability $O_m(Y^{-3})$ directly from the list sizes.
* With distinct partners, a repeated index or a gap below $g$ costs at least one free choice of index. For an equality of indices, fix its pattern first. The $a+1$ positions are distinct and their nonzero differences use coefficients $\pm1,\pm2$ after cancellation. Thus the tuple sieve gives $O_m(XY^{n-1-(a+1)})$. For close but unequal indices we give the order argument below to keep the full $1/Y$.
* For a spaced draw, every new sign pattern in (3), apart from the middle and partner patterns, gives a distinct additional position by uniqueness. There are at most $3^n$ patterns. The $a+2$ positions now require the upper sieve with cutoff at most $X^\eta$. Their pairwise differences have at least one free power with coefficient $\pm1$ or $\pm2$, so the same estimate gives $O_m(XY^{n-(a+2)})$.

For the close unequal case first dispose of all draws with any repeated indices as above. Fix two indices at distance $b$ with $0<b<g$, replacing the larger by the smaller plus $b$. Every difference is a sum of powers in the remaining variables. A coefficient from combining the two indices is of the form $c+2^b c'$ with $c,c'\in\{-2,-1,0,1,2\}$. Each nonzero difference has a nonzero coefficient bounded in terms of $g$. Omit from the singular product the finitely many primes dividing any of these possible nonzero coefficients, at bounded cost. The [order bound](THREE_CORNERS.md#5-sieve-estimates-and-the-local-benchmark) now works unchanged. For each pair it fixes all but one index and uses invertibility of that coefficient to get at most one class modulo the order. The free indices can be summed over a full interval of length $O(Y)$, retaining distinctness and the band conditions only in the numerator. This proves the claim without a logarithmic loss.

Discard at most half the middle primes by averaging the sum of the finitely many bad probabilities. At each remaining prime all these probabilities are $O_m(1/Y)$. In particular for one lower and one upper choice a proportion $1-O_m(1/Y)$ works. Every position in (2) has the form (3), by subtracting $p-q$ from the two sums in (2). The disjointness and spacing prove uniqueness, and summing the products of the two list sizes proves the triple count.

## 3. A growing selection

At one remaining prime draw $s=\lfloor c Y^{1/(m-1)}\rfloor$ partners on each side, independently with replacement. The expected number of bad subtuples of size at most $m$ is
$$
                 O_m\big((s+s^2+\cdots+s^m)/Y\big).
$$
Choose $c>0$ sufficiently small so this is less than $s/2$ for large $X$. Fix a choice with fewer than $s/2$ bad subtuples and delete one member of each. Both sides retain at least $s/2$ partners. Repetitions and spacing violations would be witnessed by at most two members, so all selected indices are disjoint and spaced. The other requirements also hold by construction.

## 4. A finite instance

For $X=2^{32}$ take the low indices $(1,3,6,8)$ and high indices $(10,12,14,16)$. Pair the first two low and high indices for the first step of the path, the remaining two for the second. The gaps are $5110$ and $81600$. Among the 70 positions (2), [trial division](check_prime_paths.py) finds precisely the primes
$$
                    4294969807,\quad 4294974917,\quad 4295056517 .
$$
The example checks (2) only. It is not used to deduce any asymptotic bound or a statement about one difference.
