# Two directions on one product table

Assume $P_X\le0.18$ and use the [family of four origins](FOUR_ORIGINS.md) at this scale, with the same fixed spacing and small-factor exponent. Let $Y=\log X$. The same origin $y$ now supports all the positive and negative shifts in a selected list. We also allow the integer multiplying the prime factors to vary independently over a large set.

## 1. Result

Fix $d\ge1$ and $0<\epsilon<1/2$. For suitable constants $c>0$ and $0<\delta<\eta<\epsilon/(4d)$, for all sufficiently large scales as above and integers $k\ge2,\ l\ge1$ satisfying
$$
                            k^d l\le c\, Y/\log Y                      \tag{1}
$$
there are

* pairwise disjoint lists $P_1,\ldots,P_d$ of $k$ primes each in $[X^\delta,X^\eta)$,
* a set $\mathcal M$ of at least $X^{1-\epsilon}$ distinct positive integers,
* $l$ negative hits and $l$ positive hits specified by their exponent pairs, with a matching of the two lists,

such that for **every** product
$$
             y=m p_1\cdots p_d,\qquad m\in\mathcal M,\quad p_a\in P_a ,
$$
the same $2l$ signed shifts give primes in $I$. Every matched pair belongs to the family through $y$. All selected exponents have the stated spacing, and all other positions on their two signed subarrays have a prime divisor below $X^\beta$. We may require all the prime outputs across the entire table to be distinct. In particular all the products $y$ are distinct.

If $l\le c\log Y$, we may require that **every** negative-positive pair, with no matching restriction, belongs to the family. Each such pair uses the same two actual primes at all four of its origins. All the other origins in (7) of the four-origin argument can also be required distinct across cells and different from the selected base products. On a sequence with $P_X\to0$ the exclusions [(3) there](FOUR_ORIGINS.md#1-the-simultaneous-result) apply to all the retained hits at all these origins.

For example $d=1$ permits $k=l$ of order $\sqrt{Y/\log Y}$ with a matching. With all pairings one may take $l$ of order $\log Y$ and $k$ of order $Y/(\log Y)^2$. The multiplier $m$ is unrestricted as to primality. The two lists of displacements are different. The common product removes the translation between bases while retaining this distinction.

## 2. Keeping the same choices of exponents

Choose $\eta$ as in the statement and obtain $\delta$ from the factor conclusion in the four-origin theorem. There are $\gg X$ different origins. At each, write the $d$ smallest distinct prime divisors in the specified interval in increasing order and take $m$ to be the remaining cofactor. This gives one tuple per origin. Choose a list of $l$ pairs at each origin by §5 of that theorem, using the complete selection in the second case. The bounds on $l$ allow this for sufficiently small $c$.

Split the $d+1$ coordinates into dyadic intervals, including $m$. Keep a box with $\gg X/Y^{d+1}$ tuples. Denote its lower endpoints by $D_1,\ldots,D_d,M$. Their product lies between $2^{-d-1}X$ and $2X$, and $D_a\ge X^\delta/2$, $M\ge X^{1-d\eta}/2$. Use all integers of each interval as its coordinate set. Lists of matched pairs of hits have at most $Y^{O(l)}$ possible descriptions, since each pair needs only four indices. Thus for one common description the set $E$ of retained tuples inside this box has density
$$
                               \rho\ge Y^{-C l}                        \tag{2}
$$
for a fixed $C$ independent of $k,l$. In the complete case use any matching to record the two lists.

## 3. Many common multipliers

In each prime coordinate sample $k$ independent integers in its dyadic interval with replacement. Let $F$ be the fraction of the last interval $[M,2M)$ completing **all** $k^d$ products to tuples of $E$. As in [the earlier product argument](GRID_TABLES.md#3-extracting-a-full-product-while-keeping-the-outputs-distinct), successive applications of Jensen give
$$
                   \mathbb E F\ \ge\ \rho^{k^d}\ge X^{-\kappa},
              \qquad 0<\kappa<\min(\epsilon/4,\delta/4).
$$
Fix $\kappa$ first and take $Cc\le\kappa$. To see the exponent, for a fixed multiplier sample the first $d-1$ lists. Raise the common completion fraction in the last prime coordinate to the $k$-th power, and use Jensen and induction on $d$. Average over multipliers and use Jensen once more.

Remove samples in which two different index tuples give prime-coordinate products with ratio within $X^{-1/3}$ of one. For an ordered pair of tuples, leave free just one sampled integer occurring only in the numerator. It must fall in an interval of length $O(D_a X^{-1/3})$. The total probability lost is
$$
              O_d(k^{2d}(X^{-1/3}+X^{-\delta}))=o(X^{-\kappa}).
$$
Since $F\le1$, a surviving choice has $F\ge X^{-\kappa}/2$. Its lists consist of primes and are disjoint across coordinates, by completing with any one multiplier and using the ordering in $E$. Repetitions within lists were excluded by the ratio test. There are $\gg X^{1-d\eta-\kappa}$ admissible multipliers.

For one multiplier all the products in $I$ are separated by at least $X^{2/3}$. Thus their selected outputs and other origins cannot collide across those cells. Within each cell distinctness follows from the two signs, distinct differences and the uniqueness in [the four-origin argument](FOUR_ORIGINS.md#5-large-simultaneous-selections). If desired one may also check that the other origins cannot equal the prime outputs, since the origins have the factor condition and are composite for large $X$.

For distinct multipliers, form the list of all the requested integers in each multiplier slice, including the base origins. Every entry is of the form $mP+h$ with $P>0$ fixed by the sampled lists and $h$ fixed by the exponent choices. There are $O(k^d(1+l)^2)$ entries per slice, including the three extra origins per requested pair. After keeping one multiplier, each equality with the next slice forbids at most one integer multiplier. A greedy choice therefore loses at most $O(k^{2d}(1+l)^4)$ multipliers per selection. This is only a power of $Y$, so the number left to keep exceeds $X^{1-\epsilon}$. No primality estimate for an individual system of linear forms is used.

## 4. A small example

At $X=2^{22}$ take $m\in\{510861,580845\}$ and $a\in\{11,13\}$. At every $y=ma$ the integers $p=y-254$ and $q=y+56$ are prime. The low indices are $1,3$ and the high indices $6,8$, with
$$
                      254+56=62+248=310 .
$$
For example $y=5619471$ gives $p=5619217$ and $q=5619527$. The four origins are $5619273,5619279,5619465,5619471$. At each of them the eight signed outputs using $56,62,248,254$ include those same two primes. The six remaining outputs and the origin itself each have a factor below 2048. The [trial divisions](check_bidirectional.py) verify the same facts for the other three cells, with 16 different origins and eight different prime endpoints in all. This illustrates the identities and the common lists independently of the small-overlap hypothesis and its large-scale conclusions.
