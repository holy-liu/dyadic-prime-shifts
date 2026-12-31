# Common displacements in two product tables

We investigate whether the growing tables in [the earlier necessary condition](FACTOR_RECTANGLES.md) can be excluded by using the factorization of their entries. We obtain three results.

* If the midpoint fails, the two directions must give **the same growing list of displacements**. Every sum of one base product from each table has many prescribed representations by two actual primes.
* Without assuming failure, one can synchronize two tests on the same prime rows. In one test the column is prime. In the other the shifted output is prime. At worst the two columns differ and each test needs one additional prime factor on the other side.
* At the original lower threshold $X^{1/8}$ for prime factors, two mirrored tables of genuine semiprimes exist unconditionally with outputs in the prime-or-semiprime class. They even share the same prime rows. This gives a direct test of how much a proof by exclusion would need to detect.

The last two assertions do not imply the first. The midpoint remains open. This is a working paper, with [finite Lean checks](SynchronizedChecks.lean) described in [the reproduction guide](CHECKS.md). The [two-column sieve](TWO_COLUMN_SIEVE.md) and the limiting arguments need independent review.

## 1. Parameters

Use the [original bands and counts](README.md#the-question). Write $Y=\log X$ and $h_{ij}=2^j-2^i$ for $i\in A,j\in B$. Take **any** family $\mathcal H$ of at least $\eta Y^2$ such pairs, with $\eta>0$ fixed. Identify pairs with their displacements, which are distinct by the 2-adic valuation. Put the two bands in arbitrary orders.

Set $y=(\log Y)/32$, $W=\prod_{\ell\le y}\ell$ over primes, and $C=W/\varphi(W)$. We use $W\le Y^{1/8}$ and $C\asymp\log\log Y$ for large $X$ by the prime number theorem and Mertens' product. For a sufficiently small fixed $c_\eta>0$ put

$$
       r=\lfloor c_\eta C\rfloor,\qquad
       t=\left\lfloor\frac{Y}{10000\,r\log Y}\right\rfloor .
$$

Both grow with $X$. In both assertions one can take $r$ labels $(i_s,j_s)\in\mathcal H$, with any two chosen $i_s$ separated by more than $\sqrt Y$ ranks and likewise for the $j_s$. Write $h_s=h_{i_s j_s}$.

## 2. Mirrored prime outputs under failure

Suppose that along a sequence of $X$,

$$
                    \sum_{m\in[X,2X)}J_A(m)J_B(m)=o(X).          \tag{1}
$$

For all sufficiently large $X$ on the sequence there are two $t$ by $t$ product tables

$$
                      n_{ab}=p_aq_b,\qquad n'_{cd}=p'_cq'_d
$$

in $[X,2X-\sqrt X)$ with all factors prime and distinct within each list. We may use either [size window for the smaller factors](MARKED_SIEVE.md#1-a-bound-at-each-displacement). The same $r$ labels work at every entry of both tables. For every $a,b,c,d,s$,

$$
 \begin{gathered}
    n_{ab}-h_s,\quad n'_{cd}+h_s\quad\text{are prime},\\
    J_A(n_{ab}+2^{i_s})=0,\qquad J_B(n'_{cd}+2^{j_s})=0,\\
    n_{ab}+n'_{cd}\equiv0\bmod W,\qquad |n_{ab}-n'_{cd}|>3\sqrt X .
 \end{gathered}                                                   \tag{2}
$$

In particular each $N=n_{ab}+n'_{cd}$ has at least $r$ distinct unordered Goldbach representations

$$
             N=(n_{ab}-h_s)+(n'_{cd}+h_s).
$$

Separation of the tables prevents interchanging the two primes. This concerns only the indicated sums. The construction below gives a larger intermediate conclusion. With one fixed list of labels there are two sets of at least $X/Y^{3r+10}$ admissible semiprimes each, and (2) holds on their entire Cartesian product before selecting factor tables.

### 2.1. Producing the two lists for each label

For each $h$ there are at least $cW/C^2$ classes $a\bmod W$ with $a,a-h$ units, for an absolute $c>0$. Indeed the number is $\prod_{\ell\mid W}(\ell-\nu_\ell)$ with $\nu_\ell$ the number of distinct residues $0,h$ modulo $\ell$. Dividing by $W/C^2$ leaves local factors bounded below in product by the twin-prime product over odd primes. The even prime contributes two.

For each such class take the two lists in the [shifted sieve](MARKED_SIEVE.md), first with class $a$ and shift $h$, then class $-a$ and shift $-h$. Thus $n-h$ and $n'+h$ are prime respectively, with $n,n'$ initially allowed to be primes or the indicated semiprimes. The sieve proof there applies uniformly to this growing $W$. The extra factor $W\le Y^{1/8}$ in all distribution moduli and in the relative scale of the error is absorbed by increasing the arbitrary log saving and the log loss in the sieve level. All primes of $W$ lie below the thresholds. The local product tail and the dimension condition there are uniform, and the switched residue classes are reduced. We can include the same exclusions as in that sieve separately on the two sides at each label.

Trim each list to exactly $m_0=\lfloor c_0 C^2 X/(WY^2)\rfloor$ entries for a small absolute $c_0>0$. Pair the lists in full. The total number of triples $(n,n',h)$ is at least

$$
               \gg_\eta Y^2 (W/C^2)m_0^2
                      \asymp_\eta C^2 X^2/(WY^2).              \tag{3}
$$

For fixed $n,n',h$ its class is unique, so this does not count a triple several times.

Remove entries where either vanishing condition in (2) fails. Across all labels and classes the number of offending single entries on either side is $o(X)$. Indeed the corresponding centers already have a true hit on the other side, so by (1) at most $o(X)$ centers are involved. Their total number of incidences is bounded by the sum of $R(m)^2$ there, with $R$ the count of shifts rough to $X^{1/8}$. Apply Cauchy–Schwarz and [the unrestricted fourth moment](FACTOR_RECTANGLES.md#2-two-elementary-moment-bounds). Each lost entry costs at most $m_0$ triples. This is $o(Xm_0)$ overall, negligible in (3) **even if (1) has no rate**. The trimming before this deletion is important. All remaining bases are semiprimes.

### 2.2. Forcing many common labels

The number of possible pairs $(n,n')$ in (3) is

$$
                            \ll \frac{X^2}{\varphi(W)Y^2}.       \tag{4}
$$

Each variable survives the sieve to $X^{1/8}$. On one unit class the elementary upper sieve gives $O(CX/(WY))$, uniformly for this $W$. Sum the product of the two bounds on opposite classes over $\varphi(W)$ classes. Hence (3) exceeds (4) by a factor $\gg_\eta C$.

There is very little cost to imposing the rank gaps. At a fixed pair of bases delete every label which clashes in either rank with a different label there. For two distinct labels $h,h'$ the number of base pairs carrying both is

$$
                           \ll X^2 Y^{-6}(\log Y)^{O(1)} .       \tag{5}
$$

Drop the class relation. Each variable must survive at three distinct positions with offsets $0,\pm h,\pm h'$ using the same sign for its two nonzero offsets. Use [the three-position upper sieve](FACTOR_RECTANGLES.md#2-two-elementary-moment-bounds). Every difference $d\ne0$ involved has $|d|/\varphi(|d|)\ll\log Y$ by Mertens, separating primes at $Y^2$. There are $O(Y^{7/2})$ pairs of labels with a rank clash. Twice their total contribution to (5) is $o(C^2X^2/(WY^2))$ since $W\le Y^{1/8}$.

Pairs with fewer than $r$ remaining labels cost at most $r$ times (4). Choose $c_\eta$ small enough. A fixed fraction of (3) survives. Dividing by $Y^2$ bounds below the number of surviving pairs. Select an ordered $r$-tuple of labels at each such pair. At most $Y^{2r}$ records occur, so one record works on at least

$$
                    \gg_\eta \frac{C^2 X^2}{W Y^{4+2r}}
$$

pairs. Fix also the class of $n$ modulo $W$ at cost at most $W$. The projection of this collection on each coordinate has at least $X/Y^{2r+6}$ elements for large $X$. All primality and vacancy conditions now hold separately on each projection, and the class relation holds for every combination of the projections. To separate them, take the lower half of the set with smaller median and the upper quarter of the other, deleting a distance of $3\sqrt X$ from the separating median on the upper side. This removes at most $O(\sqrt X)$ further integers. The two sizes exceed $X/Y^{3r+10}$, proving the intermediate conclusion.

### 2.3. Extracting factor tables

On each side select a dyadic interval $[D,2D)$ for the smaller factor, losing at most $O(Y)$ in size. Form the bipartite graph on integer ranges of lengths $\asymp D,X/D$ as in [the earlier extraction](FACTOR_RECTANGLES.md#4-one-list-for-an-entire-table). Its density is at least $Y^{-3r-12}$ and both vertex counts are $\gg X^{1/8}$. The following elementary fact will also be used below.

For a graph of density $\alpha$ on $M,N$ vertices, at least $\alpha N/2$ columns have degree at least $\alpha M/2$. If $\alpha M\ge 4t$, counting $t$-subsets of their neighbors yields $t$ rows with at least

$$
                           (\alpha N/2)(\alpha/4)^t             \tag{6}
$$

common columns. Indeed the ratio of the two binomial coefficients is at least $(\alpha/4)^t$. See [the finite counting lemmas](RectangleChecks.lean). For $\alpha\ge Y^{-3r-12}$ we have $t\log(4/\alpha)\le (3/10000+o(1))Y$, giving more than $t$ columns on each side. This proves (2).

## 3. Two tests with the same prime rows, without (1)

Use $P=X^{1/50}$, $Q=X/P$, $J=[1.2Q,1.4Q)$ as in [the two-column sieve](TWO_COLUMN_SIEVE.md). For all sufficiently large $X$ there are $t$ distinct prime rows $p_a\in[P,1.001P)$ and $t$ column pairs $(u_b,v_b)\in J^2$, with all $2t$ entries distinct, such that on the same $r$ labels

$$
 \begin{array}{c|c|c}
       &\text{column}&\text{output for every }a,b,s\\ \hline
    \text{first}& u_b\ \text{prime}&p_a u_b-h_s\in\mathcal B(X)\\
    \text{second}&v_b\in\mathcal B(Q)&p_a v_b-h_s\ \text{prime}
 \end{array}                                                     \tag{7}
$$

Here $\mathcal B(R)$ allows a prime or a product of two distinct primes at least $R^{1/8}$. We can require $u_b\equiv v_b\bmod W$. We can also require one of the following alternatives uniformly throughout the selected arrays.

* One whole table has both its columns and every shifted output prime.
* Every $v_b$ and every $p_au_b-h_s$ is a product of precisely two primes in the stated ranges.

In the second case all primes in the first column test are genuine, as are all prime outputs of the second test. The extra factor changes sides. This does not force a prime column in the second test. No vacancy assumption is made here.

### 3.1. Synchronizing the two filters

Outside $o(P/Y)$ exceptional markers, take the lists counted by $A_p(h,b),B_p(h,b)$ for a fixed $p$, for all $h\in\mathcal H$ and all eligible $b\bmod W$. For a fixed label there are $\gg W/C^2$ eligible $b$, since multiplication by $p$ permutes the unit classes. Both lists have size $\gg C^2Q/(WY^2)$ by (1) of [the two-column sieve](TWO_COLUMN_SIEVE.md). Form all pairs $(u,v)$ from the two lists within each class. For this $p$ the number of triples $(u,v,h)$ is $\gg_\eta C^2Q^2/(WY^2)$. The number of possible pairs is $O(Q^2/(\varphi(W)Y^2))$ by the single-variable upper sieve on each unit class. Pairs with $u=v$ cost at most $O(QY^2)$ triples and can be dropped.

The clash estimate (5) holds with $Q$ instead of $X$ for each such $p$. Here the three linear forms are $x,px-h,px-h'$ in each variable. Use the same fixed-dimensional upper sieve at a sufficiently small power of $Q$ below both thresholds and below $P$. Away from primes dividing $hh'(h-h')$ there are three distinct roots. The rounding cost comes from at most $3^{\omega(d)}$ residue classes and is independent of the coefficient $p$. Thus the same proof deletes all rank clashes at negligible expense.

Retain pairs supporting at least $2r$ labels after deletion, decreasing $c_\eta$ if needed. By pigeonholing, $r$ can be chosen so that $pu-h$ is always prime or always semiprime on those labels. Record the labels, this type, and whether $v$ is prime. The prime number theorem gives $\gg P/Y$ available markers. Summing over them and selecting a common record gives at least

$$
                       \gg_\eta \frac{C^2 P Q^2}{W Y^{5+2r}}
$$

triples $(p,u,v)$ with that record.

Use (6) with the integers in the marker interval as potential rows and the integer pairs in $J^2$ as potential columns. The density is $\ge Y^{-3r-12}$ for large $X$, so $\alpha M\ge4t$ since $M\asymp X^{1/50}$. The number of common columns from (6) exceeds $Q^{3/2}$. Selecting $t$ pairs with disjoint coordinates costs at most $O(tQ)$ pairs by greedy deletion. The record gives (7) and the two alternatives. The selected rows and columns work for **all** combinations of their indices, even though the initial pairs were chosen separately at each marker.

## 4. Unconditional mirrored tables with prime factors at least $X^{1/8}$

Take the [larger marker](TWO_COLUMN_SIEVE.md#5-moving-the-marker-into-the-first-midpoint-window), with $P=X^{1/8}$ and $Q=X^{7/8}$. For every sufficiently large $X$ choose $r$ common labels in $\mathcal H$, $t$ distinct prime rows $p_a\in[P,1.000001P)$ and $2t$ distinct **prime** columns $u_b,v_b\in[1.2Q,1.4Q)$ such that

$$
 \begin{aligned}
    u_b+v_d&\equiv0\bmod W\quad\text{for every }b,d,\\
    p_a u_b-h_s&\in\mathcal B(X),\qquad
    p_a v_b+h_s\in\mathcal B(X)\quad\text{for every }a,b,s .
 \end{aligned}                                                      \tag{8}
$$

Each of the two output arrays can be made homogeneous in factor count. Thus either a whole array has prime outputs on a growing semiprime table, or both arrays have outputs with exactly two distinct prime factors each at least $X^{1/8}$. For matching row $a$ the two outputs sum to $p_a(u_b+v_d)$ for each choice of columns and each label. The common row divides the sum.

Apply Section 3.1 with $A_p(h,b_0)$ and $A_p(-h,-b_0)$ in place of the two lists there, using (2) of the two-column calculation. The allowed marker classes are identical in the two counts, since negating both the displacement and the column class negates the output class. In the clash estimate the forms in the second column become $x,px+h,px+h'$, with the same determinant bounds. Keep at least $4r$ labels before selecting $r$ on which both output types are constant. Record also $b_0\bmod W$, the class of the first column. This is a single class for all labels at a fixed column pair. The extra cost in the pigeonhole bound is at most $W\le Y^{1/8}$. The same density bound $Y^{-3r-12}$ and (6) still suffice, now with $M\asymp X^{1/8}$ and $N\asymp Q^2$. This proves (8) and homogeneity.

In particular, coprimality of **every** output to every prime below $X^{1/8}$ is consistent with the common displacements, true prime factors of the bases, opposite column classes and even shared rows. An argument using only these properties cannot exclude the tables. No absence of other prime hits at the corresponding centers has been imposed in (8).

## 5. What is missing

The results isolate different constraints. Section 2 requires prime outputs on two semiprime tables, with opposite displacements and specified absences at the centers. Section 3 shows that simultaneous hits in large product tables can survive tests which allow one extra prime factor. Its row scale is smaller than the window in Section 2, and the two columns need not agree. Section 4 reaches the first window for both tables with one extra factor allowed in the outputs.

The arithmetic identity in (2) controls a **sum** of primes. The midpoint question concerns their **difference**. For two bases $n,n'$ at the same label, the difference of the prime outputs is $n'-n+2h_s$. For labels away from the two band endpoints, $2h_s$ is itself an allowed difference of powers of two. The translation $n'-n$ is uncontrolled by the congruence on $n+n'$. No passage to zero translation, or estimate excluding (2), follows from the argument.
