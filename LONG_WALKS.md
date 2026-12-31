# Many binary differences from the same prime

Use $I,X,Y,L,A,B$ from [the question](README.md#the-question), and set $h_{ij}=2^j-2^i$ with $i\in A$, $j\in B$. For a uniformly random pair of indices write $D=h_{ij}$. In the simplest case, for any $k_0(X)\to\infty$ and fixed $0<\delta<1/2$, **all but $o(X/Y)$ primes $p\in I$** satisfy
$$
 \boxed{\displaystyle
 \Pr\left(p+\sum_{\nu=1}^k\epsilon_\nu D_\nu\in I\cap\mathbb P\right)
                    =\frac{2+o(1)}Y}                                \tag{1}
$$
simultaneously for all $k_0\le k\le X^{1/2-\delta}$ and every choice of signs $\epsilon_\nu$. Here the $D_\nu$ are independent. The exceptional primes and the $o(1)$ are common to all these choices. For example one may test walks going entirely left and walks going entirely right at the same prime. The conclusion requires the lower cutoff to diverge. It leaves the [one-step question](README.md#the-question) open.

## 1. Residue constraints and starting translations

Fix a positive integer $b$ and put $M=2\operatorname{rad}(2^b-1)$. At each step use any law of $(s,t,\epsilon)$ on two residues modulo $b$ and a sign, with $s$ and $t$ separately uniform. Given the three choices, draw the indices independently and uniformly in their respective bands subject to $i\equiv s$, $j\equiv t\bmod b$. Move by $\epsilon h_{ij}$. The laws may differ between steps. Draw all steps independently and call their sum $S$. Then for the same range of lengths, outside a common set of $o(X/Y)$ primes, uniformly over all the laws,
$$
 \boxed{\displaystyle
   \frac Y2\Pr(p+h+S\in I\cap\mathbb P)
             =\frac M{2\varphi(M)}\Pr((p+h+S,M)=1)+o(1).}           \tag{2}
$$
Here $h$ can be one prescribed integer of size at most $\sqrt X$, possibly depending on $X$. The probability on the right is computed entirely from the residues and signs since $2^i\bmod M$ is periodic of period dividing $b$ for $i\ge1$. At $b=1,h=0$ we get (1). If $s=t$ at each step and $h=0$, the right hand side is $M/(2\varphi(M))+o(1)$.

Two stronger uniformities are available at longer lengths.

* For $k\ge(\log Y)^3$ we may simultaneously take $h$ from any prescribed list of $\le Y^A$ integers of size at most $\sqrt X$, for any fixed $A>0$.
* For $k\ge Y^3$ we can take all integers $|h|\le\sqrt X$ simultaneously.

The probability formula holds also for all but $o(X)$ integer starts, with $p$ there replaced by an integer $n\in I$. These are absolute errors in (2). In particular no positive prediction is asserted for a forbidden residue.

## 2. The mean square estimate

Use $F_*,H_b,m$ from [Positive Spectrum](POSITIVE_SPECTRUM.md) and let $J=F_*-H_b$. If $T$ is a step average, $Tf(n)=\mathbb E f(n+\epsilon h_{ij})$, its Fourier multiplier has magnitude at most
$$
       \mathbb E|d_s||a_t|\le\mathbb E (|d_s|^2+|a_t|^2)/2=m.
$$
This uses conditional independence inside the classes and uniform marginals. Write $\|f\|_r^r=X^{-1}\sum_{n\in\mathbb Z}|f(n)|^r$. Thus for every composition $W$ of $k\ge1$ steps and fixed $C>0$,
$$
                     \|WJ\|_2^2\ll_{b,C}e^{-c_b\sqrt k}+Y^{-C}         \tag{3}
$$
by that note. To restrict to prime starting points we show for $k\ge2$ that
$$
       X^{-1}\sum_n F_*(n)|WJ(n+h)|^2
                        \ll_{b,C}e^{-c'_b\sqrt k}+Y^{-C}.             \tag{4}
$$
There is no loss of a logarithm even for slowly growing $k$.

First, $\|TF_*\|_8+\|T^*F_*\|_8\ll_b1$ uniformly for one step and its reflected law. By averaging translations and the triangle inequality it suffices to bound the eighth moment for a single class of the low band with either sign. Condition on the two classes, the sign and the high index. For the eight draws of low indices group terms by the pattern of coincidences. With $r$ distinct indices, repetitions have probability cost $O_b(Y^{r-8})$ and repeated prime factors in the product of indicators cost at most $O(Y^{8-r})$ after restoring the log weights. For the distinct shifts the upper sieve gives a bounded mean using [Four Origins, §2](FOUR_ORIGINS.md#2-counting-first). In detail, discard the restriction to a class at bounded cost, majorize the local product over primes dividing some difference by a sum of fixed powers of products over individual differences, and fix one of the two indices in each such mean. The probability of divisibility by odd squarefree $q$ is at most $1/\operatorname{ord}_q 2+O(1/Y)$. The [order sum](VARIANCE_WEIGHTS.md#1-local-averages) gives a bounded result with the differences required nonzero. All the relevant $n$ are in an interval of length $O(X)$. The same proof gives a bounded second moment.

Write $W=T W'$ and $y(n)=W'J(n+h)$. Jensen followed by Cauchy bounds the left side of (4) by
$$
   X^{-1}\sum_n (T^*F_*)(n)|y(n)|^2
             \le\|T^*F_*\|_2\|y\|_4^2
             \le\|T^*F_*\|_2\|y\|_2^{2/3}\|y\|_8^{4/3}.
$$
The eighth norm is bounded by using just one step of $W'$ and contraction under the others, since $H_b$ already has bounded eighth norm. Apply (3) at $k-1$ with $3C$ in place of $C$. This proves (4).

## 3. All the choices at once

Each allowed step law is a convex combination of at most $N=b!\,2^b$ types. In a type, $t$ is a permutation of $s$ and each matched pair has a prescribed sign. Indeed the support of the two-residue matrix has a perfect matching since any subset of rows has at least as many neighboring columns, by the uniform margins. For completeness, a maximum matching missing a row would give a contradiction by following alternating paths from that row. Every reached column must be matched to a reached row, and the initial row is unmatched. Subtract the least mass on the matching from each matched cell and iterate on the equal remaining margins. Finally split the conditional sign choices into deterministic assignments.

Convolution commutes. Every length $k$ law is therefore a convex combination of at most $(k+1)^N$ common compositions, indexed by multiplicities of these types. For $k_0\le k\le Y^3$ bound the squared maximum by the sum of squared errors over these compositions. In (3) and (4) the exponential tail is summable even with this polynomial factor and tends to zero as $k_0\to\infty$. Take $C>3(N+1)+A+2$ for the other term. For the list of $Y^A$ translations, start the sum at $(\log Y)^3$, where the exponential term beats every fixed power of $Y^{-1}$. These are estimates of the mean of a squared maximum tending to zero.

For $k\ge Y^3$ apply [the maximal bound](MANY_STEPS.md) directly. Multiplying by $F_*$ costs only $O(Y)$ in this range. Delete the two boundary strips of width $3X^{1-\delta}$, containing $o(X/Y)$ integers, for all lengths under consideration. Every sampled argument now lies in $I$. Chebyshev with a threshold tending to zero sufficiently slowly and $F_*(p)\ge Y/2$ give the simultaneous assertions with $\log n$ at the prime endpoints. Since $H_b$ is bounded and $\log n=Y+O(1)$ there, replacing that weight by $Y$ costs $O_b(1/Y)$ in the normalized prediction. This proves (2).

See [the prime triples](WALK_TRIPLES.md) for a use of the common starting point and an exclusion of all additional prime sites across all re-pairings.
