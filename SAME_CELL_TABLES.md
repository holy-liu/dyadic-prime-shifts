# Prime columns and prime outputs in the same cells

The [two earlier column tests](SYNCHRONIZED_TABLES.md#3-two-tests-with-the-same-prime-rows-without-1) could use different columns. Here the column prime $q$ and the prime output occur at the **same** integer $n=dq$, and the two outputs have difference exactly $2h$. The price is essential for the full count. The row $d$ is unrestricted at the start, and the rows selected below have about $\log\log X$ distinct prime factors. Requiring both $d$ and $q$ to be large primes would cost the main order of magnitude by [the midpoint bound](ZERO_TRANSLATION.md#1-two-obstructions-to-taking-the-old-diagonal).

## 1. Results

Let $Y=\log X$, $I_*=[X+2\sqrt X,2X-2\sqrt X)$ and
$$
   \mathcal H=\{2^j-2^i:1\le i<K,\ K<j<L\},\qquad
   \mathcal Q=\{q\text{ prime}:X^{1/200}\le q\le X^{1/100}\}.
$$
Use the [original $K,L,A,B$](README.md#the-question). Write $\mathcal B$ for primes together with products of two distinct primes both at least $X^{1/8}$. Fix either orientation $\sigma=1$ or $-1$.

**Individual columns.** For every fixed $D$ and every dyadic interval $[P,2P)$ inside the column range, outside $O_D(P/Y^D)$ exceptional column primes, every $h\in\mathcal H$ satisfies
$$
 \#\{d:dq\in I_*,\ dq-\sigma h\text{ prime},\ dq+\sigma h\in\mathcal B\}
       \ \ge\ 0.04\,\frac{\mathfrak S(2h)X}{(q-2)Y^2} .             \tag{1}
$$
Here and in (1) we omit $q\mid h$, which can also be excluded for every label by deleting $O(Y^2)$ columns. The same exceptional set works for both orientations. The row sets can depend on the label and orientation.

**Common cells.** For every sufficiently large $X$ there are $t$ distinct positive integers $d_a$, $t$ distinct prime columns $q_b\in\mathcal Q$, and $r$ distinct displacements $h_s=2^{j_s}-2^{i_s}$ in $\mathcal H$ such that
$$
 \boxed{\begin{gathered}
        n_{ab}=d_a q_b\in I_*,\qquad \omega(d_a)=(1+o(1))\log Y,\\
        n_{ab}-\sigma h_s\text{ is prime},\qquad
        n_{ab}+\sigma h_s\in\mathcal B\quad\text{for all }a,b,s .
 \end{gathered}}                                                    \tag{2}
$$
Here $\omega$ counts distinct prime divisors. The second outputs may be made homogeneous, either all prime or all strictly semiprime. One may take $r\asymp\log\log Y$ and $t=\lfloor Y/(10000\,r\log Y)\rfloor$. The $i_s$ are pairwise separated by more than $\sqrt Y$ ranks in any prescribed ordering of the low indices, and likewise for the $j_s$ in the high ones.

**Under failure.** If the target count is $o(X)$ along a sequence, then on this sequence (2) holds with $r\to\infty$ possibly more slowly, with **all** second outputs strictly semiprime, and with the following extra restriction at every cell. Put $m=n_{ab}+2^{i_s}+2^{j_s}$. Then
$$
      J_A(m)=0\quad(\sigma=1),\qquad
      J_B(m)=0\quad(\sigma=-1).                                   \tag{3}
$$
The orientations can have different arrays. These are statements about a growing number of actual integers. They do not give a positive lower bound on the number of prime-prime cells.

## 2. The sieve on an actual midpoint progression

We prove a slightly more general form of (1). Take an even primorial $W\le Y^{1/8}$, $C=W/\varphi(W)$ and a class $a\bmod W$ with $a-h,a+h$ units. Add $dq\equiv a\bmod W$ to (1), replacing $\mathfrak S(2h)X/Y^2$ by
$$
                  U=\frac{C^2S_W(2h)X}{WY^2}.
$$
This notation agrees with [the sampling estimate](MIDPOINT_SAMPLING.md). The class $a$ need not be a unit. With $W=2,a=1$ this gives (1).

Take $q\nmid 2Wh$. For $x=dq-\sigma h$, the two arguments are $x$ and $x+2\sigma h$, prescribed to be $-\sigma h,\sigma h\bmod q$. Both classes are reduced. We follow [the shifted sieve](MARKED_SIEVE.md) on the single class of the midpoint modulo $Wq$. The local normalization is exactly
$$
 \frac{((Wq)/\varphi(Wq))^2 S_{Wq}(2h)X}{WqY^2}
                         =\frac{U}{q-2}.                         \tag{4}
$$
In fact the local factor removed from $S_W$ is $q(q-2)/(q-1)^2$. The prime $q$ is below all the sieve thresholds used for the initial roughness and for the switched upper sieve. Removing it from the sieve product thus gives (4), with no large-prime tail from this omission.

Use $z=1/8$, $u=7/24$ for the half penalty, and level $X^v$ on both sides with $v=0.489$. The forward sieve of the other argument, starting with $x$ prime, has lower coefficient after the penalty
$$
      F(v)=\frac2v\log(v/z-1)
          -\frac1v\log\frac{u(v-z)}{z(v-u)} .
$$
Indeed $2<v/z<4$ and $1<(v-u)/z<(v-z)/z<3$. For each penalty prime $l$ use level $X^v/l$. Positive residual triples have the [ordered integral $T$](MARKED_SIEVE.md#3-the-switched-terms) at $z,u$. The boundary quadruples have zero limiting integral since $z+3u=1$ and $4u>1$. Sieve $x$ from these products at level $X^v$ with threshold $X^{v/2}$. Its cost in the same units is $(2/v)T+o(1)$. The [rational calculation](check_midpoint.py) gives
$$
                       F(v)-(2/v)T>0.0468.                        \tag{5}
$$

For the distribution errors the marker $q$ is in the modulus in **both** applications. In each case $WqX^v\le Y^{1/8}X^{0.499}$ lies within the [ordinary and convolution Bombieri–Vinogradov ranges](https://terrytao.wordpress.com/2015/01/10/254a-notes-3-the-large-sieve-and-the-bombieri-vinogradov-theorem/). Residue classes are units, with sieve divisors coprime to $2hWq$. Each total modulus has $O(1)$ choices of $q\ge X^{1/200}$ and, where relevant, $O(1)$ choices of a penalty prime. Thus absolute errors sum over all $q$ in the interval and all sieve divisors to $O_A(X/Y^A)$ for every fixed $A$. The prime main term uses the logarithmic integral before applying the sieve. The switched product sets do not depend on $q$ before the congruence restriction. Use the ordered boxes of [the earlier proof](MARKED_SIEVE.md#3-the-switched-terms) with ratio $1+Y^{-B}$ for arbitrarily large $B$. Endpoint strips, near ties and repeated factors can be discarded directly in the final counts. On summing over $q$ each discarded integer occurs only $O(1)$ times since $q\mid n$. The class density argument, replacement of coprime mass and linear sieve error terms are uniform after removing the primes of $Wq$ as in (4). The boundary changes from the interval $I_*$ are $O(\sqrt X)$ integers for each label before summing the columns. For the exceptional set estimate, $U/(q-2)\gg X/(PWY^2)$ on $[P,2P)$. Divide the summed error by a small fixed multiple of this quantity and use the slack in (5). Taking $A$ large allows the union over both signs, all labels and all the classes. A partial dyadic interval may be treated by the same upper bound for its exceptions.

## 3. Producing many labels at one integer

Take $W$ the product of primes through $y\le(\log Y)/32$ with $y\to\infty$. Thus $W\le Y^{1/8}$ for large $X$, $C\asymp\log y$, and $a=W/2$ is odd. Use labels for which $(j-i,W)=1$. There are $\gg Y^2/C$ such labels, by counting complete periods of length $W$ in the high band for each low index. If an odd prime $l\mid W$ divided $h$, the order of $2\bmod l$ would divide $j-i$. That order exceeds one and divides $l-1$, so all its prime factors divide $W$. This is impossible. Hence $a-h,a+h$ are units. In particular, both signs now refer to the **same** midpoint class.

The reciprocal mass of $\mathcal Q$ tends to $\log 2$. The exceptional columns in Section 2 have negligible reciprocal mass by dyadic summation. Summing its bound over these labels and good columns gives at least
$$
                \gg (Y^2/C)\frac{C^2 X}{WY^2} = CX/W             \tag{6}
$$
incidences $(n,q,h)$ with $q\mid n$. Here $S_W(2h)$ is bounded below by an absolute positive constant. Each $n$ has at most $201$ distinct prime divisors in $\mathcal Q$ for large $X$. Thus there are $O(X/W)$ potential pairs $(n,q)$ in our class. We have gained an unbounded mean number of labels.

We next justify three deletions from (6).

* **Near labels.** Delete labels at a pair $(n,q)$ that have another hit there within $\sqrt Y$ ranks in either ordering. There are $O(Y^{7/2})$ pairs of distinct labels to test. Each requires four rough values $n\pm h,n\pm h'$. Dropping the progression, the [four-position sieve](FACTOR_RECTANGLES.md#2-two-elementary-moment-bounds) costs $O(XY^{-4}(\log Y)^{O(1)})$ per pair, since all nonzero differences are at most $2\sqrt X$ in absolute value. Counting both ends of each clash and allowing the bounded number of markers gives $o(CX/W)$.
* **Atypical rows.** Let $R_*(n)$ count labels with both outputs rough to $X^{1/8}$. On $n\equiv W/2\bmod W$,
$$
             \sum R_*(n)^2\ll C^4 X/W .                            \tag{7}
$$
Use the two- and four-position upper sieves on the progression and the bounded singular moments proved in [Section 1 of the diagonal argument](ZERO_TRANSLATION.md#1-two-obstructions-to-taking-the-old-diagonal). The constants are uniform here since the extra progression modulus is at most $Y^{1/8}$, its primes are omitted, and the rounding errors are unchanged. Write $n=(W/2)b$ with $b$ odd. On this interval of odd $b$, the number of distinct prime factors of $b$ has mean $\log Y+O(1)$ and variance $O(\log Y)$. Indeed truncate to odd primes through $X^{1/4}$, count single and double divisibility by rounding, and use Mertens. The omitted number of factors is bounded. Thus outside a proportion $O((\log Y)^{-1/2})$ it differs from $\log Y$ by $O((\log Y)^{3/4})$. The number of prime factors of $W$ is $o(\log Y)$ and removing $q$ changes the count by at most one. By (7) and Cauchy–Schwarz the incidence cost is $O((X/W)C^2(\log Y)^{-1/4})=o(CX/W)$, and the remaining $d=n/q$ have the asserted factor count.
* **Only under failure.** Suppose the original count is $o(X)$. Any violation of (3) gives a center $m$ with a prime hit in each band. These centers number $o(X)$. For each, the total number of possible labels is bounded by the square of the count of its shifts rough to $X^{1/8}$. The [unrestricted fourth moment](FACTOR_RECTANGLES.md#2-two-elementary-moment-bounds) and Cauchy–Schwarz bound their incidence cost by $o(X)$, including the marker multiplicity. For this version choose $y$ growing sufficiently slowly that this is $o(CX/W)$. More explicitly, if the original count is $\delta_X X$, it suffices to have $W\sqrt{\delta_X}=o(1)$, possible along any sequence with $\delta_X\to0$. All previous estimates hold for that choice. At the remaining centers the other output must be strictly semiprime because the two corresponding exponent indices are $i+1,j+1$.

## 4. Making the columns and rows common

Set $r=\lfloor c_1 C\rfloor$ for a small enough absolute $c_1>0$. Pairs with fewer than $2r$ labels cost $O(c_1 CX/W)$, using the bound on potential pairs. Thus a positive fraction of (6) remains. In the unconditional version use $y=(\log Y)/32$. At each retained pair choose $r$ labels on which the second output has constant type, recording also the type. There are at most $2Y^{2r}$ records and at most $Y^2$ labels per pair. Pigeonholing the record and then a dyadic interval $[P,2P)$ for $q$ gives at least $X/Y^{2r+5}$ edges $(q,d)$ for one common record, for sufficiently large $X$.

The two integer ranges have lengths $\asymp P,X/P$. Form the bipartite graph on these ranges, enlarging a partial last interval to a full dyadic one. Its edge density $\alpha$ is at least $Y^{-2r-6}$. Use [the common-neighbor estimate (6)](SYNCHRONIZED_TABLES.md#23-extracting-factor-tables) with the primes on the smaller side of the ranges. We count all integers there as potential vertices. Both vertex counts are $\gg X^{1/200}$ and $t\log(4/\alpha)\le(2/10000+o(1))Y$, so the estimate produces a complete $t$ by $t$ rectangle. This proves (2) and its conditional refinement.

The change to unrestricted rows eliminates the translation and keeps a prime column and a true prime output together. Even on the same cell, demanding that the **other** output also be prime is a remaining condition. The lower bound (6) alone is consistent with every second output being composite.
