# A fixed bound on the number of prime factors at all but one interior position

Take $I,Y,J,b,W,R,H,F$ and the signed aligned steps of [Aligned steps](ALIGNED_STEPS.md). Use $\lambda_V,\rho_V,o_\dagger(1)$ as in [Asymmetric transfer](ASYMMETRIC_TRANSFER.md), in particular $Z_V=X^{1/V}$ with $V$ a large **constant**. Let $k\ge3$ be fixed, choose signs $\epsilon_i=\pm1$, and draw independent aligned differences $D_i$. Write
$$
 S_0=0,\qquad S_j=\sum_{i=1}^j\epsilon_iD_i .
$$
Choose **any proper subset** $M\subsetneq\{1,\ldots,k-1\}$. Consecutive marks are permitted. In particular $M=\{1\}$ works for three steps and $M=\{1,2,4\}$ works for five. Only one interior position needs to remain unmarked.

## 1. Results

For real endpoint tests $|f|,|g|\le F$ we have, uniformly in the tests,
$$
 \boxed{\qquad
 \frac WX\sum_p \mathbb E f(p)g(p+S_k)
          \left(\prod_{j\in M}\lambda_V(p+S_j)-1\right)
                    =o_\dagger(1). \qquad}                          \tag{1}
$$
The $X$ limit comes first, followed by $V$, then $J$. The statement also holds when only marked paths with exponents pairwise separated by at least a fixed integer $h\ge3$ are counted, and every marked position is required to be composite. The reference term without weights on the right of the comparison can keep all paths. Equivalently one can choose arbitrary subsets of the primes at the two ends before comparing the two counts. A useful consequence for fixed $g$ is the absolute first-moment estimate
$$
 \frac WX\sum_p F(p)\left|
        \mathbb E g(p+S_k)\left(\prod_{j\in M}\lambda_V(p+S_j)-1\right)
                      \right|=o_\dagger(1),                         \tag{2}
$$
by choosing $f$ according to the sign of the inner expectation. Again one can include the extra restrictions in the weighted term.

Thus for every sufficiently large fixed $J$, then sufficiently large fixed $V$, and all sufficiently large $X$, put $m=|M|$. There are
$$
                    \gg X Y^{2k-2-m}                                \tag{3}
$$
different ordered prime pairs $p,q$ in the chosen unit class in $I$ with $q=p+S_k$, with separated exponents and with
$$
       p+S_j\in I\ \text{composite},\qquad p_{\min}(p+S_j)\ge X^{1/V}
                         \quad(j\in M).
$$
Each such marked integer has at most $\lfloor V\rfloor$ prime factors with multiplicities for sufficiently large $X$. Indeed a product of $\lfloor V\rfloor+1$ factors each at least $X^{1/V}$ exceeds $2X$ eventually. All unmarked positions can also be required to lie in $I$. For all positive steps the primes are ordered $p<q$. With $k=4$ and $M=\{1,3\}$ this supplies $\gg XY^4$ pairs and bounds the number of prime factors of the two integers immediately next to the prime ends.

There are $\gg X/Y$ prime starts each with $\gg Y^{2k-1-m}$ different prime endpoints as in (3). At each such start one can select $\gg Y$ of these paths with spacing at least $h$ among **all** their exponents. All constants may depend on the fixed data. The proof gives no small numerical value of $V$.

## 2. A moment observation for finite trees

We give the details needed for truncating the intermediate tests in (1). Consider a fixed finite tree rooted at an integer variable $n$. Each edge supplies an independent signed aligned step in the direction away from the root. A vertex $v$ is evaluated at $n+T_v$ where $T_v$ is the sum along the path to $v$. At any vertices use one of the nonnegative weights $H,F,H\lambda_V$, or just one. Then
$$
 \frac WX\sum_{n\in I,\ n\equiv r\bmod W}
      \mathbb E\prod_v G_v(n+T_v)=O(1)                              \tag{4}
$$
in the iterated limits, uniformly in the fixed choices of signs and classes. The constant may depend on the tree. Endpoints can be trimmed or extended by $O(\sqrt X)$ with an error $o_X(1)$ for these fixed products.

To prove (4), fix sufficiently large $D$ for the tree size and use $F\le C D H\lambda_D$. Work at $V\ge D$. At distinct shifts use [Order sums, §§2–3](ORDER_SUMS.md#2-averages-of-local-factors). Any difference of two distinct formal vertices is the signed sum over a nonempty path, with a free exponent, so the mean of the local factors is bounded. The bound also holds on the subcollection with all positions distinct, taking the expectation before conditioning on that subcollection.

For the remaining assignments reveal vertices with parents before children. Each coincidence of the newly revealed integer with one already present has conditional probability $O_J(Y^{-2})$ by uniqueness of the two exponents of a positive difference. For any specified $l$ such coincidences the probability is $O_J(Y^{-2l})$, since the new edge is independent of all preceding ones. Apply the crude upper sieve after merging equal factors. Each merger costs at most $O_J(Y)$, and the crude local bound at the remaining positions costs at most a fixed power of $\log Y$. Thus every pattern with at least one coincidence has negligible contribution. This proves (4).

## 3. Deleting one mark at a time

First omit spacing and compositeness. Insert $H$ at every vertex at negligible cost. Fix an unmarked interior position $u$. As long as a mark remains, select a mark $j$ **nearest to $u$** among those still present, breaking ties either way. The position immediately next to $j$ toward $u$ is unmarked and interior. If it is not $u$ itself, a mark there would be nearer to $u$. This is the only property needed for the deletion.

Compare the path with its current marks to the path with this $j$ deleted. Re-root at $n=p+S_j$, reversing signs on the arm to the old start. The two arms have independent steps. In each direction stop at the nearest marked vertex or endpoint. Let $a,b'$ be the distances to these stops, with $b'$ measured toward $u$. Then $a\ge1$ and $b'\ge2$. The same choice of $u$ works throughout the deletion process.

For a stop at an endpoint the test there is $f$ or $g$. For a stop at a mark the test has the form $H(t)\lambda_V(t) L(t)$, where $L$ is the average weight of the rest of that arm given the stop $t$. Thus the difference in the two path averages is
$$
           \langle H,(\lambda_V-1)(S^{(1)} f_1)(S^{(2)} f_2)\rangle
$$
up to endpoint errors, with walk lengths $a,b'$ and the indicated tests.

At each marked stop truncate $L$ in absolute value at a fixed $B$. The error is $O(1/B)$ in the iterated limits. Indeed $|L|\le L_+$, the corresponding average with absolute endpoint weights. Beyond $B$ we can use $L_+^2/B$ as an error bound. Two independent continuations from the stop realize this square. The resulting configuration is a finite tree and all weights are bounded by those in (4), using $\lambda_V+1$ at the root. One can truncate the stops successively, since truncation never increases the absolute values. At fixed $B$ apply [Asymmetric transfer (1)](ASYMMETRIC_TRANSFER.md#1-setup) and then let $B$ grow. This deletes the chosen mark. Repetition proves (1).

For the extra restrictions, a fixed spacing failure has probability $O_J(1/Y)$ with constant depending also on $h,k$. When all positions are distinct the fixed-power logarithmic loss of the crude sieve is harmless. Coincidences are covered by the proof of (4). On a marked prime the corresponding weight $H\lambda_V$ is $O(1/V)$ times $F$ for sufficiently large $X$ by Mertens. Bound the resulting path by (4) and take $V$ to infinity after $X$. The cost of any prime at a marked position is $o_\dagger(1)$. This finishes the proof of (1) and (2).

## 4. From the smoothed count to different prime pairs

Apply (1) with $f=g=F$. The lower bound in [Aligned steps (1)](ALIGNED_STEPS.md#1-a-lower-bound-independent-of-the-one-step-count) is positive for every fixed length considered here. A successful ordered tuple has probability $\asymp_J Y^{-2k}$ and weight $\asymp_{J,V}Y^{2+m}$ at the two prime ends and the $m$ marked positions. This gives the number in (3) before accounting for multiplicity. Since the signed binary expansions have no adjacent nonzero digits, they are unique. Hence the total $S_k$ determines the signed support and at most $(2k)!$ orderings can give the same difference. In particular $S_k\ne0$.

The second-moment bound (4) for two copies joined at the same starting prime gives
$$
      \sum_p d(p)^2\ll X Y^{4k-3-2m},
$$
where $d(p)$ counts successful tuples at $p$. Here the constant can depend on $J,V$. We need a factor $1/Y$ saving when the two copies share at least one exponent. Write $b(p)$ for the count of such ordered pairs including identical paths. We claim
$$
                   \sum_p b(p)\ll X Y^{4k-4-2m}.                     \tag{5}
$$
Indeed classify the shared exponents as in [Two middles, §3](TWO_MIDDLES.md#3-degrees-and-pairs-of-rectangles-at-a-common-prime). Fix the step classes, then identify the $c\ge1$ shared exponents. The cost is $O_J(Y^{-c})$ before restricting to the remaining inequalities. Two nonzero partial sums can be equal only at the same depth $l$ and with identical signed support by the spacing. Across the two paths this requires $c\ge2l$. Thus at most $\lfloor c/2\rfloor$ of the marked or final positions can merge, costing at most $O_J(Y^{\lfloor c/2\rfloor})$. No two distinct vertices along one spaced path coincide. For any remaining difference of distinct positions there is a free exponent with coefficient in $\{1,-1,2,-2\}$. The order proof applies also to coefficients $\pm2$ because all relevant moduli are odd. Hence the remaining mean local factors cost only a constant. This gives at least the claimed $1/Y$ saving. The powers of $Y$ in (5) use the $3+2m$ weights and the $4k$ exponent draws in the expansion at a common prime.

As in [Two middles, §4](TWO_MIDDLES.md#4-disjoint-choices-of-exponents), use Cauchy and then (5) to retain $\gg X/Y$ starts with $d(p)\gg Y^{2k-1-m}$ and $b(p)\ll Y^{4k-3-2m}$. In the conflict graph of paths at a retained start the sum of closed degrees is at most $2k(2h-1)b(p)$ by counting exponent incidences. The reciprocal closed-degree bound supplies $\gg Y$ paths with all exponents spaced as claimed.

If **every** interior position is marked, no first deletion is available. This includes the only possible nonempty marking at length two, where the two adjacent vertices are prime endpoints. The [two-middle result](TWO_MIDDLES.md) uses growing inverse exponents in that case. Neither result forces a prime at an intermediate position.
