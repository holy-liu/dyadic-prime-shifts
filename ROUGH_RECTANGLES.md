# A test on rectangles of rough integers for the original single difference

Use [the fixed split](README.md#the-question) with $Y=\log X$, the two bands $A,B$, $I=[X,2X)$ and $P=P_X$. A prime at $n=y-2^i-2^j$ has two centers, $y-2^i$ and $y-2^j$. Under $P\to0$ almost every such incidence must agree with a label at **each** center. We use these two requirements on an array whose entries satisfy the rectangle identity
$$
 n_{ij}+n_{kl}=n_{il}+n_{kj},\qquad n_{ij}=y-2^i-2^j.
$$
In particular, changing a row by a cross-band difference changes every column by that same difference. The identity for $h_{ij}=2^j-2^i$ is the corresponding difference of two column shifts. We also use the doubling of these changes when both exponents increase by one.

## 1. A necessary condition using only roughness

Here are the parameters for the arrays. Fix $d\ge1$, $u\bmod d$, and an even squarefree $W$. Choose an odd class $C\bmod W$ so that
$$
    C-2^i-2^j\ \text{is a unit modulo }W
    \qquad(i,j\ge1,\quad j\equiv u\bmod d).                          \tag{1}
$$
This condition permits sieving out every fixed initial segment of primes. For example choose $d$ divisible by the orders of 2 at all odd primes in the segment, put these primes into $W$ and take $C\equiv 2^u$ at them. At the prime 2 use $C\equiv1$. One may then adjoin as many other primes $\ell\equiv7\bmod8$ as desired, with $C\equiv0$ there. The order of 2 divides the odd number $(\ell-1)/2$, by the supplementary law for 2, so two powers cannot sum to zero. Write $R=W/\varphi(W)$. The divergence of the sum of reciprocals of these primes allows $R/d$ to be arbitrarily large after fixing $d$. The limit in $X$ always comes first.

For $a,t\in\{A,B\}$ use the rows $i\in a$ and columns $j\in J_t=\{j\in t:j\equiv u\bmod d\}$. Average uniformly on each index set. Average $y$ uniformly in $I$ on the class $C$. For an arithmetic function $Q$ write $Q_{ij}=(Y/R)Q(n_{ij})$ and set
$$
 \begin{aligned}
 \mathcal C_X(Q,c)
   &=\mathbb E_y\sum_{a,t}\max_{U\subset a,\ V\subset J_t}
         \mathbb E_{i\in a,j\in J_t}\mathbf1_U(i)\mathbf1_V(j)(Q_{ij}-c).
 \end{aligned}                                                       \tag{2}
$$
Each rectangle can depend on the origin and on the block. Empty rectangles are allowed. This is the positive part of the cut discrepancy, summed over the four blocks. In particular the four block averages are **added**, with no factor $1/4$. A fractional rectangle with both factors in $[0,1]$ is bounded by the same maximum, by integration over the two thresholds.

Put $Q_v(n)=\mathbf1_{\{p_{\min}(n)\ge X^v\}}$. Along any unbounded sequence with $P\to0$, for every fixed choice satisfying (1),
$$
 \boxed{\begin{aligned}
       \liminf_X\mathcal C_X(Q_{1/5},2.807275)&>0.078731,\\
       \liminf_X\mathcal C_X(Q_{5/26},2.919575)&>0.001874 .
 \end{aligned}}                                                       \tag{3}
$$
The tests use just a smallest-factor cutoff. A limsup at or below either displayed lower margin for even one fixed admissible choice would prove $\liminf_X P>0$. Neither upper bound is proved here. The [density calculation](RECTANGLE_WEIGHTS.md) shows that the subtracted constants are slightly **above** the limiting entry means. It also gives tests with equal normalization for the two parities of the number of factors, and with a signed sum over divisors.

The conclusion is stronger than separate maxima in (2) in one respect. The same four fractional rectangles work simultaneously for both lines and for all the further tests. Their column sets come from a single function of the center. Their row weights come from choosing between two occurrences of that center. Section 5 explains how to make these choices without testing the primality of the entry being counted, at an arbitrarily small additional cost.

## 2. Choosing an occurrence of each row

Let $G(z)$ take values $A,B$ on all integer centers. For the main argument use $A$ if there is any prime $z-2^l$ with $l\in A$, and $B$ otherwise. Define
$$
       p_t(y)=\mathbb E_{j\in J_t}\mathbf1_{\{G(y-2^j)=A\}} .
$$
Let $b$ be the least common multiple of $d$ and the order of 2 at the odd part of $W$, taking the latter as one for $W=2$. Write $h_s=2^i\bmod W$ for $i\ge1$ in class $s\bmod b$. For sampling a row, choose $s$ uniformly, then $i\in A,\ k\in B$ independently and uniformly in that class. Choose $x$ uniformly in $I$ on $C-h_s$. We have two origins
$$
         y_0=x+2^i,\qquad y_1=x+2^k,\qquad D=2^k-2^i .
$$
At either one the entries in the proposed row are exactly $x-2^j$. Take $t=G(x)$. Choose the first row at $y_0$ if $p_t(y_0)\le1-p_t(y_1)$, and the second row at $y_1$ otherwise. At the chosen origin keep only the columns $j\in J_t$ for which $G(y-2^j)$ equals the chosen row band.

For a chosen row, average over **all** $j\in J_t$ with the indicator of this last condition inserted. Denote the resulting average over the experiment by $S_X(Q)$ for entries $Q_{ij}$, and by $M_X$ for entries identically one. Then
$$
         M_X=\mathbb E\min(p_t(y_0),1-p_t(y_1)).
$$
For the bounded arithmetic functions here assume a bounded first absolute moment of the normalized entries in every block. For each fixed origin and block the weight on an entry is a row factor times the indicator of the specified column set. Indeed, given $y$ and the row index, $x$ and $s$ are determined. The row factor is zero if $G(x)$ is wrong, and otherwise the probability over the unused row index of making that choice. Consequently for each such $Q$ and constant $c$,
$$
               S_X(Q)-cM_X\le\mathcal C_X(Q,c)+o_X(1).               \tag{4}
$$
Here and below one can replace the row sampling by uniform sampling in each band at a relative cost $O_b(1/Y)$ since each class size differs from the average by at most one. For (4) we use $\mathbb E|Q_{ij}|=O_W(1)$ in each block, as holds for all the weights used below. Moving the interval when changing variables between $x$ and $y$ costs $O_W(Y/\sqrt X)$ for the bounded arithmetic weights in this note. Profiles and choices are defined beyond the interval too.

## 3. The area and the prime mass

Let $\gamma=605/884$. We have
$$
           M_X\le\gamma+o_X(1),\qquad
           S_X(\mathbf1_{\mathbb P})\ge2-o_X(1)
                 \quad\text{if }P\to0.                              \tag{5}
$$
For the area take $v_r=y_0+rD$, $0\le r\le6$, in [the seven-point inequality](SEVEN_POINTS.md). The starting point can be taken uniform on the origin class independently of $i,k$ up to $O_W(X^{-1/2})$ in total variation. Translation by a fixed number of steps preserves this law up to the same error. The step has invariant law under doubling up to $O_b(1/Y)$, since replacing $(i,k)$ by $(i+1,k+1)$ cycles the common class and loses only endpoints. The ordered pairs at distances $1,2,4$ therefore have the same law up to $o_X(1)$. This proves the first assertion for every $G$.

For the prime mass start with both column bands at $x$. Their expected normalized prime counts add to $2+o_X(1)$ by (1) and the prime number theorem in fixed progressions, uniformly in the translates of size $O(\sqrt X)$. For a center $z$, the number of prime hits whose band disagrees with $G(z)$ is at most $J_A(z)J_B(z)$ in the notation of the fixed split. For clarity, here $J_A(z),J_B(z)$ denote **counts** over the full bands, whereas $J_t$ without an argument denotes a set of column indices. On the failing sequence the sum of these products is $o(X)$, still true on extending the interval by $O(\sqrt X)$.

Thus using only $t=G(x)$ loses $o_X(1)$, since $Y/(R|J_t|)$ stays bounded for fixed data. The choice of row occurrence costs nothing at this stage, as it does not change any entry. In the final column test bound the loss by the sum of losses in both possible rows and both column bands. For each fixed $j$, changing variables to $z=y-2^j$ and summing over the row index again bounds the number of wrong hits by the sum of the full products. The normalization $Y/(R|a|)$ is bounded, and the origin class has fixed positive density. This proves (5).

If $d=1$ one can take $\gamma=2/3$. Indeed, conditional on $y_0$, the probability of $G(x)=A$ is $p_A(y_0)$ up to errors tending to zero in mean. Conditional on $y_1$ it is $p_B(y_1)$. This uses precisely the full row and column bands and the same function $G$. Apply [the specified-label inequality](SEVEN_POINTS.md#3-when-the-labels-are-shared). For restricted columns these identities may be lost. The example modulo 15 in that note explains why we keep the more general bound.

## 4. Consequences

One can retain $P_X$ explicitly. Let $o$ be the order of 2 modulo the odd part of $W$, with $o=1$ for $W=2$, and let $q=o/\gcd(o,d)$. Put
$$
            K_{W,d}=\frac{\varphi(W)}{2\log 2}
                      \left(\frac{d}{o}+\frac{2}{q}\right).
$$
For a nonnegative weight $Q$ of the type in (4), at least $w$ on primes and with $w,c\ge0$ fixed, we have
$$
   \boxed{\liminf_X\left(\mathcal C_X(Q,c)+w K_{W,d}P_X\right)
                     \ge 2w-\gamma c .}                              \tag{6}
$$

It suffices to consider $w>0$ and sequences where $P_X$ stays bounded. On such a sequence write $B_X=X^{-1}\sum_z J_A(z)J_B(z)$ over $I$ enlarged by $O(\sqrt X)$ at the endpoints. Then $B_X=P_X/(8(\log 2)^2)+o_X(1)$ by the normalization of $P_X$. In the row loss in §3 the class of $x$ is uniform over $o$ distinct possibilities. The bound for the sum of wrong hits uses the larger of the two normalization factors $Y/(R|J_t|)$, so this loss is at most
$$
                 (4\log 2)\varphi(W)(d/o) B_X+o_X(1).
$$
In the column loss fix a column band and combine the two row bands, using $Y/(R\min(|A|,|B|))$ for the two. At a given $z$ only one of the two row bands can disagree with $G(z)$. As $j$ varies, the class of $z=y-2^j$ is asymptotically uniform on $q$ distinct classes. Thus the two column bands together cost at most $(4\log 2)\varphi(W)(2/q) B_X+o_X(1)$. These estimates give $S_X(\mathbf1_{\mathbb P})\ge2-K_{W,d}P_X-o_X(1)$. Inserting this bound into (4) proves (6).
All normalized prime entries have $n\in[X-O(\sqrt X),2X]$, where $Q_v$ is one on primes for the two stated exponents. Using $w=1$ gives (3). In the special case $d=1$ the two bounds increase to $0.12848$ and $0.05361$, respectively.

Here is a size observation for (3). For each fixed set of congruence data a positive proportion of origins have a discrepancy bounded below by a positive constant. The same holds with the row and column sizes each required to be $\gg_W Y$ (the constants can also depend on $d$). To see this, the first two moments of the row and column averages of $Q_{ij}$ are bounded for fixed data. The equal-index part in a second moment is $O_W(Y/|J_t|)$ or $O_W(Y/|a|)$ by the first moment. For distinct indices the elementary two-position upper sieve gives $O_W(\prod_{p\mid 2^l-2^j,\ p>2}(1+1/(p-2)))$ after normalization. This follows as in [the two elementary moment bounds](FACTOR_RECTANGLES.md#2-two-elementary-moment-bounds), sifting up to a sufficiently small fixed power. The product has bounded mean by [the order sum](CENTER_SIEVE.md#2-proof-of-1), with the fixed index restrictions costing a constant. Jensen gives bounded second moment for the whole block. Cauchy now bounds the expected contribution of any rectangles with a side of relative size at most $\eta$ by $O_{W,d}(\sqrt\eta)$, even for sets depending on $y$. Discard these and apply Cauchy once more to the remaining positive discrepancies.

## 5. Hiding the tested entries

Independently mark each exponent with probability $\tau$, $0<\tau<1$. Compute $G$ using only marked exponents, choosing $A$ on any marked low-band hit and $B$ otherwise. Keep the profiles $p_t$ defined using every column index. Run the same comparison, now giving zero weight to a test if **any** of $i,k,j$ was marked. The new area is at most the old area bound for this $G$. For fixed marks, (4) still applies. The two row-index exclusions go into the row factor and the last exclusion goes into the column set.

For unmarked $i,k,j$ the indicator of primality at $x-2^j$ is never consulted in deciding whether to keep it. A query at $x$ would need a marked exponent equal to $j$. A query inside a profile or final label at $y_0$ could hit it only if $2^l+2^r=2^i+2^j$ for a marked $l$. Equality of two sums of two powers of two determines the unordered pairs including repetitions, by binary expansion. The argument at $y_1$ uses $k$ in place of $i$. This is a statement about which entries are read. No probabilistic independence of the resulting arithmetic quantities is assumed.

For a center with $h$ prime hits in a set of exponents of one band, the expected number lost because none of these hits was marked is
$$
                  h(1-\tau)^h\le1/\tau .
$$
A wrong label in spite of a marked hit in the specified set requires a hit in the opposite band. Charge these losses to the same cross products as in §3. For the row choice the two contributions from missing marks are bounded by $(8\log2+o(1))d/(R\tau)$, using $|J_t|\sim Y/(4d\log2)$. For the column test, first replace the marginal row distribution by uniform sampling as in (4). For each of the four combinations of row and column bands the cost is at most $(4\log2+o(1))/(R\tau)$, this time using $|a|\sim Y/(4\log2)$. These bounds apply before the three exclusions. The expected extra cost of those exclusions is at most $3\tau(2+o_X(1))$ by comparison with the two original prime counts at $x$, even though the row choice uses the marks. Hence on a failing sequence the expectation over the marking satisfies
$$
     \mathbb E_{\rm marks} S_X(\mathbf1_{\mathbb P})
              \ge 2-6\tau-\frac{18d}{R\tau}-o_X(1).                 \tag{7}
$$
The area bound applies to every realization. For fixed $d$ we can take $\tau$ small and then increase $R$ as in §1, making the losses arbitrarily small. The four fractional rectangles in (3) can therefore use these separate tests, in expectation over the marking. Positive lower bounds on this expectation also imply existence of a realization. The rule itself can be sampled without using the primality tests it holds out.

This calculation leaves an upper-bound problem for actual arithmetic arrays. In particular, the large number of admissible rows does not establish that their counts on selected columns approach the unselected mean. The [next note](RECTANGLE_WEIGHTS.md) records exactly how much discrepancy is needed in several different weights.
