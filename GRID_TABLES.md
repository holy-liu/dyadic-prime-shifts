# Cartesian products of primes with common prime entries

Here we use [the second range of the grid theorem](PRIME_GRIDS.md#1-results). The restriction that every factor exceed a fixed power of $X$ lets us vary each prime factor independently over a growing set.

## 1. Statement

Fix a sign $\sigma$, block parameter $r\ge1$, spacing $g$ and cutoff $\beta>0$ as in that theorem. There is a fixed $\delta>0$ such that, for every sufficiently large $X$, one of $d=2,3$ works as follows. There exist disjoint sets of primes $P_1,\ldots,P_d$, each of size
$$
                         \gg (Y/\log Y)^{1/d},\qquad Y=\log X ,
$$
and at least that order of magnitude of common blocks. Every product
$$
                 y=p_1\cdots p_d,\qquad p_a\in P_a
$$
lies in $I_*$, with $X^\delta\le p_1<X^{1/1000}$ and $p_a\ge X^{1/8}$ for $a>1$. In **every** such product cell, $y+\sigma h_{ij}$ is prime at exactly the prescribed entries of the common selected subarray. Each remaining entry there has a prime divisor below $X^\beta$. The opposite origins satisfy the same small-factor conclusion as in the grid theorem. The integer products can be spaced by more than $4\sqrt X$, so all prescribed primes in the entire construction are distinct.

On a sequence where the fixed split fails one may also impose [both exclusions at each prescribed prime](PRIME_GRIDS.md#1-results). This statement still permits either two or three factors, with the choice made for the whole table. It does not assert a common table for the two signs.

More generally, take $k\ge2$ primes per coordinate and $l\ge1$ common blocks, with
$$
                        k^{d-1}l\le c\,Y/\log Y ,                   \tag{1}
$$
where $c>0$ depends only on the fixed parameters.

## 2. A dense set of cells

There are $\gg X/Y$ origins in the second range of the grid theorem. Give the prime factors their increasing order. First choose a common number $d$ of factors retaining at least half the origins. Split each factor into dyadic intervals, with at most $O(Y^d)$ boxes. Some box contains $\gg X/Y^{d+1}$ of the origins. Write $D_a$ for its lower endpoints and regard **all integers** in $[D_a,2D_a)$ as coordinate sets. Then $D_a\ge X^\delta/2$, and $\prod D_a\asymp X$ since the box contains at least one cell.

Choose $l$ of the blocks already selected at each retained origin. This is possible by (1) and the linear supply in $Y$. A block is described by $2r+2$ indices, recording the distinguished indices first. The number of possible lists is at most $Y^{O_r(l)}$. Keeping the most frequent list gives a subset $E$ of the box with density
$$
                              \rho\ge Y^{-C l}                       \tag{2}
$$
for a fixed $C$. Each representation by a cell of $E$ is unique. Conditions at the unused entries of the retained subarray persist when blocks are dropped.

## 3. Extracting a full product while keeping the outputs distinct

Sample $k$ independent uniform coordinates with replacement in each of the first $d-1$ positions. Let $F$ be the fraction of last coordinates completing every partial product to a cell of $E$. Then
$$
                            \mathbb E F\ge\rho^{k^{d-1}} .
$$
Indeed, for a fixed last coordinate use the same assertion for a complete box of the first $d-1$ coordinates. For one coordinate the probability is the $k$-th power of the density. For the induction sample the first coordinates and raise the common completion fraction to the $k$-th power. Jensen gives the next exponent. Finally average the fixed last coordinate by Jensen again.

Take $c$ so small that $Cc<\delta/4$. The last expectation is then at least $X^{-\delta/4}$. Exclude partial arrays in which two distinct index tuples give products with ratio within $X^{-1/3}$ of one. For an ordered pair of different tuples, fix every sampled value except one appearing only in the numerator. The remaining integer must lie in an interval of length $O_d(D_a X^{-1/3})$. Thus the probability lost is at most
$$
         O_d\left(k^{2(d-1)}(X^{-1/3}+X^{-\delta})\right)
                               =o(X^{-\delta/4}).
$$
This also excludes repetition of any sampled coordinate within a list. Since $0\le F\le1$, some remaining partial array has $F\ge X^{-\delta/4}/2$.

Choose the $k$ last coordinates successively among the common completions. At each step exclude ratios within $X^{-1/3}$ of one between a new product and a previously chosen one. For the same interval reason, even the union of these restrictions costs a fraction $O_d(k^{2d}(X^{-1/3}+X^{-\delta}))$ of the full last coordinate set. Products sharing the new coordinate were already separated at the partial stage. The surviving products in $I_*$ have differences at least $X^{2/3}$, which exceeds $4\sqrt X$ for large $X$. All coordinates must be prime and different across the lists since every resulting cell is in $E$. This proves (1) and the claim by taking $k=l$ of the indicated size.

## 4. Two finite examples

Take $X=2^{22}$ and use 29 as the small-factor cutoff. These illustrations have their own finite ranges for the factors. For each sign, take all four products of one prime in each list. At each product $y$ the three numbers corresponding to $(i,j),(k,j),(i,l)$ are prime, with a small factor at $(k,l)$ and at the opposite origin.

| Sign | First list | Second list | $(i,j,k,l)$ |
|---|---|---|---|
| $-1$ | $971,1321$ | $4657,5077$ | $(1,7,3,11)$ |
| $+1$ | $137,151$ | $33617,46567$ | $(3,9,1,11)$ |

For instance the positive shifts are $504,510,2040$, the fourth shift is $2046$, and the shift to the opposite origin is $2550$. The [check](check_prime_grids.py) verifies all 24 required primality tests by trial division, the small factors and the product spacings.
