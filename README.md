# Prime pairs at differences of powers of two

**English research note · 1 January 2027 · holy-liu**

Can the same integer have a representation as a prime plus a small power of two and another as a prime plus a larger power of two, often enough to give a linear count? We study a particular split of the exponents. The result sought is a lower bound for a **weighted count of representations**. The fixed split remains open in this work.

This repository studies the fixed split by Fourier analysis and sieve methods. It includes 1,031 finite Lean lemmas and numerical checks. This is an AI-assisted working note, with no claim of peer review or priority.

## The question

Let $X$ be a large integer, $Y=\log X$ (natural logarithm), $L=\lfloor(\log_2 X)/2\rfloor$ and $K=\lfloor L/2\rfloor$. Set $A=\{1,\ldots,K\}$ and $B=\{K+1,\ldots,L\}$. For $m$ in $I=[X,2X)\cap\mathbb Z$ write

$$
J_A(m)=\#\{i\in A:m-2^i\text{ is prime}\},
\qquad J_B(m)=\#\{j\in B:m-2^j\text{ is prime}\}.
$$

The desired estimate is

$$
\sum_{m\in I}J_A(m)J_B(m)\gg X.
$$

A collision $p+2^j=q+2^i$ gives $q-p=2^j-2^i$. Thus we can count pairs of primes in $I$ at these differences. Requiring both primes to lie in $I$ instead of the common sum changes the total by $O(\sqrt X\,Y^2)=o(X)$. For the normalized statistic

$$
P=\frac{Y^2}{2X}\mathbb E_{i\in A,\ j\in B}
       \#\{p\in I\cap\mathbb P:p+2^j-2^i\in I\cap\mathbb P\},
$$

the count divided by $X$ is $2K(L-K)P/Y^2+o(1)$. We seek $\liminf P>0$.

## The same prime starts for all lengths from five onward

Under [aligned sampling](ALIGNED_STEPS.md), for each fixed $0<\delta<1/2$ and sufficiently large fixed period parameter $J$, more than 1.5 percent of the primes in each prescribed unit class in $I$ satisfy a [common lower bound](COMMON_LENGTHS.md) for every length $5\le k\le X^{1/2-\delta}$ and every sign pattern, once $X$ is large enough. From any of these starts, the chance of a prime endpoint in $I$ is at least $0.01(W/\varphi(W))/\log X$.

The [joint covariance estimate](PRIME_WALK_NORM.md) gives a single quadratic bound for 51 short walks and a summable estimate for the longer walks. The [integer certificate](check_walk_norm.py) checks the finite inequalities. The argument leaves the one-step question open.

## Prime paths with a fixed cap on prime factors at intermediate positions

Take any fixed number $k\ge3$ of signed steps of the form $\pm(2^j-2^i)$, one exponent in each band, and choose any $m\le k-2$ interior positions. There are $\gg X(\log X)^{2k-2-m}$ **different prime pairs** joined by such paths with a composite integer at every chosen position and all its prime factors at least $X^{1/V}$ for a sufficiently large constant $V$. One can mark all but one interior position, including consecutive positions.

[The comparison for arbitrary prime subsets](ISOLATED_MARKS.md) uses [a fourfold sum with unequal walk lengths](ASYMMETRIC_TRANSFER.md). It also gives $\gg X/\log X$ prime starts with $\gg\log X$ paths each using disjoint exponent sets. The proof gives no small value of $V$. With two steps the same argument loses a logarithm.

## Many rectangles sharing a prime and two sifted middles

There are $\gg X/\log X$ primes $p$ in the interval for which one can choose $\gg\log X$ larger primes $q$ with
$$
                q-p=h_{ij}+h_{lm}=h_{im}+h_{lj},
                \qquad h_{ij}=2^j-2^i,
$$
using pairwise separated exponents **across the whole selection at that prime**. In [the simultaneous count](TWO_MIDDLES.md) the four intermediate integers are composite, with $p+h_{ij}$ and $p+h_{lm}$ both free of prime factors below growing cutoffs. The proof uses [degree normalization in two matrix estimates](DEGREE_TRACE.md) and a [transfer with genuine primes at both ends](SIEVE_TRANSFER.md).

There is also a [one-step estimate for sets of rough starts](ROUGH_STARTS.md). For a sufficiently large fixed $K$, among integers with no prime factor below $X^{\log\log\log X/(K\log\log X)}$, a subset of relative size at least $0.29$ must have many cross differences internally or with the primes. The primes alone have vanishing relative size on this scale.

## Two or more steps inside a prescribed class

The [aligned step estimate](ALIGNED_STEPS.md) gives a positive count of prime pairs at the sum of **any fixed number of independent signed differences from two onward**, with the two exponents of each step sampled in a common random residue class. In each unit class for the associated fixed modulus the normalized lower bound for two positive steps is $0.13911$ in the iterated limit. It is independent of the one-step count. A shorter proof gives $0.015$.

In particular, for all sufficiently large fixed parameters and then all sufficiently large $X$, there are $\gg X(\log X)^2$ different pairs of primes with
$$
                 q-p=h_{ij}+h_{lm}=h_{im}+h_{lj},
                 \qquad h_{ij}=2^j-2^i.
$$
This uses [two lengths of divisor sums](DIVISOR_PROJECTION.md) and an [order estimate in the prescribed residue classes](ORDER_SUMS.md). It leaves open whether an intermediate integer is prime often enough to give the one-step bound.

## Exponents in matching residue classes

Take a fixed period $b$, choose a class modulo $b$ uniformly and sample one exponent in each band independently within that class. Write $z=\mathbb E e((2^j-2^i)\xi)=u+iv$. In the [squared Fourier measure of the primes](COUPLED_PHASES.md) the union
$$
             \{u\le-0.3672\}\ \cup\ \{|v|-0.08u\ge0.442\}
$$
has mass $O_b((\log X)^{-0.14})$. This holds also within any fixed unit class modulo $2(2^b-1)$. The proof uses [conditional bit entropy with two different costs](TWO_RECORDS.md) and two records of each rational approximation. It is the imaginary part that distinguishes the two-step counts at $D_1+D_2$ and $D_1-D_2$.

## Many differences tested with the same labels

For $0\le f\le H$, where $H$ indicates the odd integers in $I$, let $F=(Y/2)\mathbf1_{I\cap\mathbb P}$, let $T$ average over a signed cross difference with a fair sign, and set $\alpha=\langle f,H\rangle$ using the sum normalized by $2/X$. We obtain the [joint bound](SATURATED_STARTS.md)
$$
 (\alpha-\langle f,TF\rangle)^2
          \le 3.45\big(\|f\|^2-3\alpha^2+2\langle f,Tf\rangle\big)+o(1).
$$
In particular, a set with vanishing edge densities to itself and to the primes has relative upper density at most $69/227<0.304$ among the odd integers.

If $P\to0$ along a sequence, [one pair of label functions](SHARED_LABELS.md) accepts almost every prime start on almost every ten by ten grid of differences, while the proportion of ordinary odd starts accepted on average is at most $0.307006+o(1)$. The proof gives a necessary excess on the same grids for integers with no prime factor below $X^{5/29}$, including a test giving the two parities of the number of prime factors equal total weight. A matching upper estimate remains open.

## Many differences from one prime

Let $D_\nu$ be independent differences $2^j-2^i$ with $i,j$ uniform in the low and high bands. For any $k_0(X)\to\infty$ and fixed $0<\delta<1/2$, all but $o(X/Y)$ primes $p\in I$ satisfy
$$
  \Pr\left(p+\sum_{\nu=1}^k\epsilon_\nu D_\nu\in I\cap\mathbb P\right)
                   =\frac{2+o(1)}Y
$$
simultaneously for $k_0\le k\le X^{1/2-\delta}$ and all sign choices. The [general result](LONG_WALKS.md) allows coupled residue classes of the exponents. Its proof uses [decay after removing a periodic function](POSITIVE_SPECTRUM.md) and [a maximal estimate for long walks](MANY_STEPS.md).

For $k\to\infty$ with $16^k=o(Y)$, almost every such prime has
$$
                (1+o(1))\frac{4(|A||B|)^{2k}}{Y^2(k!)^4}
$$
distinct pairs of prime partners, one on either side, obtained using $k$ positive differences on each side with separated exponents. We may require that among **all** $2^{4k}$ subset sites only these three are prime, with [small factors at every other site](WALK_TRIPLES.md). The identity for two ways of matching a rectangle extends to all matchings of the chosen exponents. Neither assertion gives the requested single difference.

## Variance of two counts at the same origin

Let $F$ be $Y/2$ times the indicator of primes in $I$ and let $T$ average over the two signs of a cross difference. Form $U=TF-2.822T^2F$ and remove its mean separately in each class of a sufficiently large fixed odd primorial. Write $V_1$ for the resulting variance at a uniform odd origin. Using the same procedure with [two sieve weights](VARIANCE_WEIGHTS.md), we get
$$
 \begin{aligned}
  \liminf_X(V_{Q_S}-1.20V_1+1.700922P)&>0.0047587,\\
  \liminf_{v\downarrow0}\liminf_X(V_{Q_v}-1.48V_1+2.097803P)&>0.0079602.
 \end{aligned}
$$
Thus failure of the fixed split forces excess variance under both weights. In the [proof](ORIGIN_VARIANCE.md) the same inequalities also hold at every fixed modulus with a common comparison using Ramanujan sums. The [expansion in prime pairs](VARIANCE_PAIRS.md) permits all four, six or eight exponents in each product to be separated. We lack an upper bound that would contradict either inequality.

## Testing a single difference on rectangles

For fixed admissible congruences consider entries $n_{ij}=y-2^i-2^j$ and their four blocks according to the two bands. Write $\mathcal C_X(Q,c)$ for the sum of the four maximal positive rectangle discrepancies of the normalized entries of $Q$ from $c$, averaged over origins $y$. Let $Q_v$ indicate integers with no prime factor below $X^v$. We show in [the rectangle argument](ROUGH_RECTANGLES.md) that
$$
 \liminf_X\big(\mathcal C_X(Q_{1/5},2.807275)+K_{W,d}P\big)>0.078731
$$
with an explicit fixed coefficient $K_{W,d}$. Here the baseline exceeds the limiting mean. If $P\to0$, the same four fractional rectangles also give excesses above $0.001874$ for $Q_{5/26}$ at baseline $2.919575$ and above $0.01714$ for [a signed sum over divisors](RECTANGLE_WEIGHTS.md) at baseline $2.279977409$.

The selection uses both centers of each prime and a [seven-point inequality](SEVEN_POINTS.md) for the area. With a small loss one can make the selection without reading the primality of the tested entry. The missing step is an upper estimate for the selected entries.

## Prescribing all three signs

Let $D=2^j-2^i$ and form three independent copies. For a random shift $V$ let $H(V)$ be $Y^2/(2X)$ times the sum over primes $p\in I$ of the smaller of the two probabilities that $p+V$ or $p-V$ belongs to $I\cap\mathbb P$. We obtain
$$
 \begin{aligned}
 \liminf_X\big(H(D_1+D_2+D_3)+0.104P\big)&\ge0.01296385,\\
 \liminf_X\big(H(D_1+D_2-D_3)-0.076P\big)&\ge0.180999012 .
 \end{aligned}
$$
For $P\le0.12$ and sufficiently large $X$, at least a constant times $X/Y$ primes each have $\gg Y^5$ smaller and $\gg Y^5$ larger prime partners at sums of exactly three differences. The [second inequality](SIGNED_PATHS.md) gives partners of both signed orientations unconditionally, with no restriction on which partner is larger. See the [matrix calculation and exceptional frequencies](SIGNED_PATH_MATRICES.md).

## A prime with partners on both sides

Using the minimum of two counts **at each prime**, we prove a [two-sided estimate](PRIME_PATHS.md). For $D=2^j-2^i$, choose a sum of two independent copies with probability $0.29$ or three copies with probability $0.71$. At a prime $p$, take the smaller of the probabilities that subtracting or adding this random sum gives another prime in $I$. Let $H_X$ be the sum of these minima times $Y^2/(2X)$. Then
$$
                  \liminf_X(H_X+0.275P)\ge0.111250472 .
$$
At every sufficiently large scale with $P\le0.4$, at least a constant times $X/Y$ primes each have $\gg Y$ smaller and $\gg Y$ larger prime partners with mutually spaced exponents. For any pair of these choices, [all additional signed positions](PATH_SELECTION.md) can simultaneously be required to have a small prime divisor. This leaves open the case of a single $D$.

## Opposite exponent gaps in any fixed progression

Suppose the fixed split fails along a sequence. Fix a reduced residue $r\bmod N$ and write $o$ for the order of 2 modulo the odd part of $N$. For any fixed $a,D$ divisible by $o$, we obtain $\gg_{N,D}X(\log X)^2$ distinct prime pairs $p<q$ along that sequence with
$$
 q-p=h_{ij}+h_{kl}=h_{il}+h_{kj},\qquad
 j-i\equiv a,\quad l-k\equiv-a\pmod D ,
$$
where $h_{ij}=2^j-2^i$ uses one low and one high index. Both primes and both origins $p+h_{ij},p+h_{kl}$ lie in the chosen progression. The [local alternative](PERIODIC_CENTERS.md) gives a joint inequality with a positive margin of $78391/16000000$ in its own normalization. It does not give a prime at either origin.

For [each fixed period](PERIODIC_SPECTRUM.md) we bound the prime spectrum where the average squared length of the two vectors of phase means reaches $0.638$ and their squared distance reaches $1.4$. A [marked divisor calculation](MARKED_CENTER.md) bounds the prime center second moment below $3.048$ under the stated modulus and density conditions. Its proof uses [two completions](DYADIC_COMPLETION.md) and [averaging over a band](CENTER_SIEVE.md).

The [new Lean file](PeriodicCenterChecks.lean) proves the joint inequality for a Hermitian operator on a complex inner product space and selected finite steps. The analytic estimates remain written arguments. See [the checks](CHECKS.md) for the two numerical calculations.

## Opposite directions and four origins

Let $U_X$ count prime pairs at the **sum of two independent cross differences** with the same normalization as $P=P_X$. The [two-direction estimate](TWO_DIRECTIONS.md) gives
$$
                       \liminf_X(U_X+0.386P_X)>0.0721.
$$
It uses an [inequality for every frequency](DOUBLING_POLYGON.md) and [two upper sieve bounds](PAIR_DISTRIBUTION.md).

At any sufficiently large scale with $P_X\le0.18$ there are $\gg X(\log X)^2$ distinct pairs of primes with four common origins. If $q-p=h_{ij}+h_{kl}=h_{il}+h_{kj}$ and $y_{uv}=p+h_{uv}$, then $y_{ij}+y_{kl}=y_{il}+y_{kj}=p+q$. The [simultaneous selection](FOUR_ORIGINS.md) gives $\gg(\log X)^2$ configurations through **every** retained origin and $\gg(\log X)^3$ partners for each retained prime in its role.

There are also [tables with both directions at the same product](COMMON_MULTIPLIER.md). For example, the same positive and negative shifts give primes at $ma$ for every choice from a growing list of primes $a$ and a common set of at least $X^{1-\epsilon}$ integers $m$. The matched lists can have length of order $\sqrt{Y/\log Y}$. The positive and negative displacements are different. The estimate leaves open whether one can use the same displacement or put a prime at the origin.

See [the finite Lean checks](BidirectionalChecks.lean), [integer verification](check_bidirectional.py) and [a table of four products](COMMON_MULTIPLIER.md#4-a-small-example). The analytic arguments are working drafts.

## Many prime rows and columns at one origin

Write $h_{ij}=2^j-2^i$ for $i\in A,j\in B$. Fix a sign and form the array $y\pm h_{ij}$. For $\gg X/\log X$ origins with two or three prime factors we can select $\gg\log X$ disjoint square blocks of any prescribed fixed size. In each block a full row and a full column are prime. All other entries within and between the selected blocks can be required to have a small prime factor. The [grid theorem](PRIME_GRIDS.md) uses a [sieve with a marked factor](MARKED_ORIGIN.md) and [two simultaneous congruences](GRID_ORDERS.md).

For $d=2$ or $3$ one can even vary all $d$ factors independently. There are [product tables](GRID_TABLES.md) with $\gg(Y/\log Y)^{1/d}$ primes per coordinate and that many common blocks, with all prescribed prime outputs distinct. We choose the sign in advance. The proof needs a small prime factor at the origin and leaves open what happens at a prime origin.

## Three prime corners and a shared vertex

There are $\gg X\log X$ distinct ordered triples of primes $n,p,q\in I$ with
$$
 p=n+2^i-2^k,\qquad q=n+2^j-2^l,
 \qquad i,k\in A,\quad j,l\in B ,
$$
even when all four indices are pairwise at distance at least two. These are [three corners of one rectangle](THREE_CORNERS.md). Both origins $n-h_{il},n+h_{kj}$ and the fourth corner $p+q-n$ can be required to be composite, where $h_{ij}=2^j-2^i$.

Counting from the shared prime gives an additional constraint. If the split fails, the normalized lower bound rises from one to four. The same lower bound of four then holds after [subtracting two counts from the opposite origins](THREE_CORNERS.md#4-one-signed-comparison-for-both-orientations). We have no matching upper bound for actual primes.

The [tree argument](PRIME_TREES.md) gives $\gg_T X(\log X)^{s-1}$ prime embeddings of any fixed tree with $s$ edges, with a band prescribed on each edge. Each individual edge stays within its band. See the [sixteen finite Lean results](CornerChecks.lean) and the [enumeration](check_corners.py).

The [fixed-modulus test](FIXED_CORNERS.md) gives $\liminf_X(T_{X,7}+244.744668 P_X)>1.970942$ at modulus 210. The corresponding average of the local factors has upper limit below $1.262329$. We do not know this upper bound for real prime triples. The [equality analysis](CORNER_STABILITY.md) also shows that, under failure, approaching the factor of four in the iterated limit is equivalent to a vanishing mean-square deviation of the normalized total center degree from its mean. See the [finite inequalities](FixedCornerChecks.lean) and [rational calculations](check_fixed_corners.py).

## One arithmetic midpoint and two outputs

There is a counting obstruction to identifying the bases of the two earlier tables. Midpoints with no prime factor below $X^{1/8}$ contribute only $O(X/\log X)$ prime-pair incidences, even summed over the interior displacements. We therefore use an ordinary midpoint $n=dq$ with a prime column $q$ and allow composite rows $d$. The outputs $dq-h$ and $dq+h$ have the exact difference $2h$.

The [mean-square estimate](MIDPOINT_SAMPLING.md) compares all four counts for prime and semiprime outputs before and after conditioning on a prime column. The [zero-translation argument](ZERO_TRANSLATION.md) gives a determinant test. A [new marking interval](COMPOSITE_COLUMNS.md#1-a-larger-obstruction-under-failure) improves the one-sided constant to $0.228$. Failure forces the average determinant to have limsup at most $-0.051984$ along the failing sequence, even after a nonnegative correction.

The [two divisor sums](COMPOSITE_COLUMNS.md#2-two-functions-with-the-same-composite-support-restriction) transfer the determinant to rows in which all four outputs have at least three prime factors. Pairs of fully marked triples cancel at either end. The lower bound for the [surviving signed sum](COMPOSITE_COLUMNS.md#5-what-cancels-and-what-remains) is open.

A [logarithmic mark](LOG_MARK.md) gives a different test. In the second coordinate we can delete **all** products of three primes. At least one output on each side of each contributing pair of rows must have four or more prime factors. This changes the semiprime weights. The two thresholds are on different scales. See the [finite Lean checks](CompositeChecks.lean) and [rational bounds](check_composite.py).

The [complementary pair calculation](EVEN_DETERMINANT.md) expresses this logarithmic determinant using even numbers of distinct prime factors. The four-block contribution has a nonnegative bilinear formula. The [sieve bounds](EVEN_SIEVE.md) place the signed self-correlation from four blocks onward between $-4.035$ and $4.680$ up to vanishing errors.

The [two-direction estimate](JOINT_CHANNELS.md) separates the signs of the sixth layer. A [marked square and a penalty for single marks](MARKED_SQUARE.md) give a lower estimate of $-199.709$ for the logarithmic determinant and a sufficient threshold of $-0.52041796$. The gap remains large. A [parity model](JOINT_PARITY.md) satisfies these normalized constraints in both directions and violates the threshold. This is a limitation of the estimates, with no counterexample for actual primes.

The [common-cell construction](SAME_CELL_TABLES.md) keeps a prime column and one prime output together across a growing table. The other output may still be a product of two large primes. The [ten finite Lean lemmas](MidpointChecks.lean) and [exact checks](check_midpoint.py) verify parts of these working arguments.

## Two product tables with the same displacements

The [two-table argument](SYNCHRONIZED_TABLES.md) brings the positive and negative displacements together. If the midpoint fails, two growing tables of semiprimes $n$ and $n'$ must share a list of differences $h_s=2^{j_s}-2^{i_s}$ with both $n-h_s$ and $n'+h_s$ prime throughout. Every cross sum $n+n'$ then has a growing number of prescribed Goldbach representations. The prime difference still contains the unknown translation $n'-n$.

The [two-column sieve](TWO_COLUMN_SIEVE.md) also gives a comparison without assuming failure. Even the stronger requirement of common prime rows is feasible when the shifted outputs may be primes or products of two distinct primes each at least $X^{1/8}$. This leaves the exact primality and the missing hits at the centers to explain. The [eight finite Lean lemmas](SynchronizedChecks.lean) and [rational calculations](check_synchronized.py) cover parts of this working draft.

## What if the entire mixed count comes from semiprimes?

The [factor rectangle argument](FACTOR_RECTANGLES.md) gives a new necessary condition in this investigation. Suppose the fixed split fails along a sequence. There must then be two growing lists of primes $p_a,q_b$ and a growing list of exponent pairs $(i_s,j_s)$ across the split such that **every** $p_aq_b+2^{i_s}-2^{j_s}$ is prime. Each center $p_aq_b+2^{i_s}$ has no prime hit in the band of $i_s$. The lists can have length of order $\sqrt{\log X/\log\log X}$, with any fixed multiplicity of witnesses at each center. The same exponent pairs work for the whole product table.

The [shifted sieve](MARKED_SIEVE.md) allows exclusions on both prime factors, separately for each exponent pair. The [parity construction](MARKED_PARITY.md) shows why even extremely accurate separate divisor averages do not suffice to isolate the prime contribution. Whether the common tables can be ruled out for actual primes remains open. The [five finite Lean checks](RectangleChecks.lean) and [rational script](check_rectangles.py) cover parts of the argument. The full proof is a working draft.

## Marked divisors and the remaining upper bound

The [spectral comparison draft](MARKED_MARGINS.md) studies a comparison weight built from one or two specified prime factors. The [finite grid calculation](MARKED_CELLS.md) gives a comparison mass above $0.565329$. The [reproduction script](check_marked.py) checks the arithmetic. The passage to prime correlations uses the [spectral estimate](LCM_LEVEL.md), [divisor split](MARKED_SHIFT.md), [diagonal calculation](MARKED_GRAM.md) and [restriction argument](MARKED_RESTRICTION.md). These analytic steps need independent review.

The missing estimate is $\limsup_X(N_5-0.400274 E_X)\le 0.0340367$. Together with the proposed comparison it would imply $\liminf_X P>0.1630920826$. The fixed split remains open.

## A formula using two signed composite weights

[The new transfer](ODD_CROSS.md) recovers the fixed-split statistic $P$ and the clipped quantities from two different weights on **odd squarefree composites with an odd number of prime factors**, at least three. Fix any $1/2<\theta<6/11$. Every prime factor of a retained integer $n$ is smaller than $n^\theta$. The [coefficients](ODD_FACTORS.md) on three prime factors are nonnegative. On five factors they can be negative.

Let $m_{12}$ be the cross count of the two weights, and let $N_\times,E_\times$ use their real cross spectrum in the normalization of [the transfer](ODD_CROSS.md#1-statements). Then

$$
    P=\mathbb E_{h\in\mathcal D}m_{12}(h)+O(Y^{-1/2}),\qquad
    N_5=N_\times+o(1),\qquad E_X=E_\times+o(1).
$$

Here $\mathcal D$ contains the cross differences with both signs. The proof uses [a smooth divisor cutoff on squarefree integers](ODD_RESTRICTION.md) and matches the diagonal by choosing two densities with overlap two. The [absolute error estimates](ODD_TAILS.md) allow a truncation to finitely many odd factor counts. The signed upper bound $\limsup(N_\times-0.400274E_\times)\le0.0340367$ remains **open**.

## How much negative mass must remain?

[The sign bound](SIGN_COST.md) applies to $H(n)=\sum_{d\mid n}\lambda_X(d,\log(n/X))$ on odd squarefree integers in $I$, with divisor support $d\le X^{6/11}$, $\lambda_X(1,t)=1$ and the stated size and variation bounds. If $(Y/X)\sum H(n)=o(1)$ then the composite weight $O=\mathbf1_{\mathbb P}-H$ satisfies
$$
              \liminf_X \frac YX\sum_n(-O(n))_+>0.00626596849 .
$$
This obstruction allows even numbers of prime factors. With [absolute cancellation on even factor counts](DIVISOR_RIGIDITY.md), one can also recover the short divisor coefficients locally in mean absolute error by [a lemma on deletion sums](DELETION_SUM.md). These results explain some limitations of sign changes in the composite formula. They do not estimate a shifted product.

## Necessary bounds on four even moments

[The new matrix bound](DYADIC_MATRIX.md) applies on every fixed residue class to any set of shifts formed from a bounded number of signed powers of two. It uses [uniform even moments for arbitrary coefficients](SIGNED_MOMENTS.md) and the mixed restriction estimate below.

If $P\to0$ along any sequence, the [corrected moments after deleting the cross differences](MOMENT_FLOORS.md) must satisfy

$$
    \liminf U_2>12.64877487,\qquad \liminf U_4>415.63957,\qquad
    \liminf U_6>12116.78,\qquad \liminf U_8>207319.48 .
$$

This uses [a conditional second moment at thirteen primes](CLASS_PERIOD.md). The smaller statistic $U_2$ uses raw prime counts only at differences of two cross differences, omitting the diagonal and the cross differences themselves. An **open** bound $\limsup U_2\le11$ would imply $\liminf P>0.07493803$.

## Squaring mixed errors at individual shifts

[The restriction estimate on the primes](PRIME_RESTRICTION.md) controls an actual prime against a logarithmic divisor sum with a cutoff that can vary from shift to shift. For fixed $1/4<c_0<6/11$, put

$$
 A_c(h)=\frac Y{2X}\sum_{\substack{p\in I\cap\mathbb P\\p+h\in I}}
       \sum_{d\mid p+h}\mu(d)(\log(X^c/d))_+,\qquad
 \mathcal R(h)=|h|/\varphi(|h|).
$$

With the notation there for the density and the local product, every set $\mathcal H$ of at most $Y^B$ distinct nonzero shifts up to $X^{6/11}$ in absolute value satisfies

$$
  \sum_{h\in\mathcal H}
   \frac{\sup_{1/4\le c\le c_0}|A_c(h)-\lambda_X\mathfrak S(h)|^2}
        {\mathcal R(h)}
                                \ll_{B,c_0} Y .
$$

For the [cross differences](SHIFT_RMS.md) this gives mean absolute error $O(Y^{-1/2})$ and mean square error $O((1+\log Y)/Y)$, uniform also under translation by any $|h|\le2\sqrt X$ after omitting zero. The proof uses [a power saving in short progressions](PROGRESSIONS.md) and [a two-position diagonal estimate](PRIME_DIAGONAL.md). In the latter, retaining two distinct frequencies at the nonsmooth position avoids a log-log loss. These estimates do not give the same bounds with a second prime replacing the divisor sum.

## One prime and a moving divisor cutoff

[The mixed limit law](MIXED_LAW.md) gives joint Gaussian band moments when one of the two integer weights is the actual prime indicator times $Y$ and the other is a difference of logarithmic divisor weights. The upper cutoff exponent can be any fixed $c<6/11$. [The arithmetic form](MIXED_LAW.md#4-an-arithmetic-form-with-an-actual-prime) averages a signed error over the cross differences **before** squaring over translations.

The key step [restricts a centered polynomial in the band sums](SIFTED_MULTIPLIER.md) to the integers coprime to a fixed primorial. It uses the [pure divisor estimates on each residue class](RESIDUE_LAW.md), followed by the distribution of a single free power of two modulo each prime.

For actual primes this gives [two bounds at the original clipping level](SIX_MARGINS.md) with $E_X$ the [squared nonzero coefficients](CLIPPING.md#1-notation) and $R_{5,X}$ a sum omitting all differences of two powers.

$$
 \begin{aligned}
 \liminf_X(P+N_5-0.44 E_X-0.085184 E_X^2)&>0.1472557053,\\
 \limsup_X(N_5^*-R_{5,X})&<0.0312452623 .
 \end{aligned}
$$

The **upper bound on the prime tail remains open**. The estimate $\limsup_X(N_5-0.400274 E_X)\le0.0340367$ would now imply $\liminf_X P>0.1132190053$. An upper limit at most $0.0027914377$ for $R_{5,X}-0.400274 E_X$ would suffice for both conclusions.

[The cutoff region](SIX_ELEVENTHS.md) holds for $0<|h|\le X^{6/11}$ with both divisor exponents at most $13/22$ and sum strictly below $12/11$. The proof [groups two frequencies](GROUPED_FREQUENCIES.md) before Kuznetsov and uses [a fourth moment of Hecke coefficients](HECKE_COLUMN.md) to handle the multiplier. An earlier [ellipse argument](LONGER_INTERVAL.md) uses only the overlap at shift zero and gives a weaker bound.

## Two moving divisor cutoffs

[The divisor calculation](DIVISOR_REGION.md) gives a power saving for two shifted Möbius divisor sums with cutoff exponents at most $7/12$ and total exponent strictly below $13/12$. It holds uniformly for $0<|h|\le X^{2/3}$. The [reciprocal estimate](RECIPROCAL.md) uses the average over levels in a spectral bound of Pascadi. It extends a calculation of Pouly for the shift 2.

As applications, [the limiting distribution of the divisor coordinates](MOVING_DEFECT.md) agrees with the reference distribution off $[1/2,1]^2\cap\{x+y\ge13/12\}$, and [the logarithmic weights](TRUNCATED_LAW.md) have the joint Gaussian band moments up to every fixed cutoff exponent below $13/24$. With one actual prime, the change in the mixed count from raising the other cutoff from just below the square root to that range has limiting root mean square at most $0.135465$ on the original differences. This does not yet bound the error from replacing the other endpoint by a prime.

## How the nonzero shifts affect the upper bound

[The integer projections](ESCAPE.md) recover the entire nonzero clipped energy from output positions having a prime divisor below $X^\epsilon$ for any fixed $0<\epsilon<1$. The coefficient at zero comes from the complementary positions. [The oriented calculation](SHIFT_CLASSES.md) keeps the starting class and permits a rescaling that eliminates the unknown cross count separately in each class.

A [sufficient test](RESCALED.md) now combines the four-power error $U_2$, the clipped second moment $H_X$ and a square sum $\mathcal A_X$ of translated prime-pair errors. An upper limit at most $0.3974624$ for

$$
              U_2+\tfrac{35}{18}(H_0-H_X)-3.69\mathcal A_X
$$

would yield the bound $0.0340367$ for the corrected negative tail and hence a positive lower limit for $P$. The three statistics use no prime-pair counts on the original cross block. The required upper limit is open.

## Conditioning on the starting point

[The class test](BASE_CLASSES.md) uses prime pairs at displacements $h-k$ with $h,k$ in the cross block, after erasing all prescribed displacements and zero. A failure of the split would force a positive average error of order at least $(W/\varphi(W))/\log X$ in almost every unit class modulo the primorial $W$. The result holds simultaneously for all sufficiently large subsets of [the available displacements](AVAILABLE.md), first taking $X$ large for fixed $W$ and then increasing $W$.

The [aggregate test](SIFTED_BASE.md) requires the starting point of the two displacements to be prime to $W$. Its lower limit under failure exceeds $13.08096$, including a strict contribution from variation modulo 31. An upper limit at most 13 along arbitrarily large fixed primorials would imply $\liminf P>0.00385$. That upper estimate remains open.

## Correcting the fourth moment for the changing density

[The density calculation](DENSITY_DRIFT.md) shows that squaring the interval mean gives a spurious term of size at least $0.07842944\log X$ in the fourth statistic. This rules out the proposed upper bounds in the first version of the eight-power test with that normalization. [The corrected test](SPARSE_TAIL.md) subtracts the interval mean of the **squared** smooth density. The change in the second statistic and the matrix bounds is $o(1)$.

## Testing all weighted subsets of shifts

The [Gram matrix after deletion](SHIFT_MATRIX.md) uses counts outside the prescribed displacements. If $P\to0$, its off-diagonal part must have a largest eigenvalue with lower limit above $3.82410$. [The small-denominator calculation](LOW_ARCS.md) gives the rational contribution to the clipped vector on the whole block. It also removes that part from the negative tail.

A [fourth-degree majorant](SPARSE_TAIL.md) gives a separate sufficient test on sums of at most eight signed powers. For the retained prime-pair errors $U_2,U_4$ defined there, failure would force

$$
                    \liminf U_2>11.226135,\qquad \liminf U_4>302.7978.
$$

The stronger estimate $\limsup(U_4-948.79762 E^\circ_X)\le25.369$ would give the upper bound $0.0340367$ for the corrected negative tail. These upper estimates on prime-pair errors are open.

## An upper bound from the full cross block

[Deleting the target pair counts](FULL_BLOCK.md) changes the clipped coefficients by a vector of norm $o(1)$ on the **entire** cross block. The result extends to $o((\log X)^4)$ nonzero shifts outside the two within-band blocks. [The row formula and a four-power test](BLOCK_RESPONSE.md) describe the exceptions.

[The resulting upper estimate](BLOCK_UPPER.md) uses the retained input data. In particular, if $P\to0$, a sum $L_X^+$ of squared positive deviations of the clipped coefficients must satisfy

$$
      \liminf (L_X^+-8.2686 Q_X-4.2026 Q_X^2)>4.06715 ,
$$

where $Q_X$ includes the original small-set energy and a centered square at zero, both evaluated after deletion. The note gives a separate sufficient upper bound for $N_5-0.400274 E_X$. Proving the remaining inequality is open.

## The original shorter tail

[The far negative phases](FAR_PHASE.md) have mass $\mu_F\{-u\ge0.35435\}\ll(\log X)^{-3/2}$. The proof combines [a local mean square estimate for primes](SHORT_SPECTRUM.md), [binary word counts](BINARY_PRESSURE.md) and [estimates near rational frequencies](RATIONAL_TAIL.md). The resulting inequality for the original tail is

$$
 \liminf_X(P+N_5-0.401912 E_X-0.064922 E_X^2)>0.0391634 .
$$

Here $N_5$ only integrates over $5/\log X<-u<0.38605$. Its upper endpoint can also be reduced to $0.35435$ in this inequality. It remains to bound the negative contribution near the center from above.

## A larger comparison at the central scale

[The new comparison weight](WINDOW.md) gives a Gaussian contribution of mass above $0.5023797$ for the shifts needed in fixed moments, and above $0.5014088$ in a second version valid throughout $0<|h|\le X$. The argument uses [a two-group allocation after setting aside a prefix](WINDOW_SHIFTS.md) and [two corrections to the diagonal norm](WINDOW_NORM.md).

Write $N_5^*$ for the whole negative tail beyond 5 on the scale $t=Yu$. Keeping the square in the variance bound gives

$$
 \liminf_X\big(P+N_5^*-0.401912 E_X-0.064922 E_X^2\big)>0.0391634 .
$$

[The two margins](WINDOW_TAIL.md) distinguish the open upper estimate sufficient for the fixed split from the stronger one that would also bound the shorter tail $N_5$ at $0.0340367$. Neither upper estimate follows from this lower bound.

## Lower bounds within the bands

[The second moment in each center class](CENTER_CELLS.md) gives a lower limit above $0.9331099$ for the normalized pair mean over distinct indices from the full interval, and above $0.60961489$ within **each** of the two bands. The proof takes the larger of a variance estimate and the elementary integer bound in each odd residue class before averaging. [The finite calculation](CELL_PERIOD.md) uses the exponent period 360 for the individual classes and a positive sum over multiplicative orders for the remaining primes.

If the average $P$ across the bands tends to zero, the average of the two within-band means must have lower limit above $1.8662198$. The [joint constraint](CENTER_CELLS.md#1-consequences-for-prime-pairs) also bounds their product after subtracting a constant from each. It does not exclude this possibility.

## Testing each multiplier separately

[The prime fibers](PRIME_FIBERS.md) group a composite $dq$ by the actual value of $d$, with $q$ its largest prime factor and all factors above a fixed small power of $X$. For each prescribed nonzero even displacement in a power range, the weighted mean absolute error in the sum of the prime and signed composite statistics tends to zero. The absolute value is taken separately at each multiplier. [A simultaneous variance bound](FIBER_ENERGY.md) controls the clipped coefficients over the fibers and the chosen shifts together.

[Eight prime factors](EIGHT_BLOCKS.md) give a strict gap in a related mean square. At equal logarithmic sizes their signed weight is $-5$ in units of the prime weight. The relative deficit of a nonnegative prime count cannot fall below $-1$. Integrating the resulting discrepancy over a neighborhood of this point gives a contribution greater than $0.0002284$.

If $P$ tends to zero, [a test on differences of two cross-band shifts](CROSS_SQUARE.md) must have lower limit greater than $11.155633$. This test uses prime pairs at other displacements and retains the within-band differences. Its upper bound remains open.

## Where the square mass goes

[The exact distribution by number of prime factors](RANK_MASS.md) concerns the signed composite weight $V$ below. The layers with two, four and six prime factors together carry $96.14057\%$ of its limiting square mass. Keeping all even layers through ten leaves $0.75123\%$ or less. The limiting mass above even rank $r$ is asymptotic to $64(2/3)^r/(15\pi^2)$. These are single-position statistics.

[The joint variance inequality](RANK_CLIP.md) uses the separate correlations of a true prime with each layer. Denote their squared deviation from proportionality by $\mathcal Q_r$ with the weights specified there. For the original nonzero-shift energy $E_X$ we get

$$
 \liminf_X(P+N_{4.9965}^*-0.400274 E_X-0.200137\mathcal Q_r)>0.0340617.
$$

The proof uses [orthogonality to the Ramanujan sum](RANK_PROJECTION.md). For a cutoff by number of factors alone, [explicit errors for the clipped vector](RANK_CLIP.md#3-explicit-euclidean-errors) decay as $O((2/3)^{r/2})$. [The absolute mass calculation](ABSOLUTE_MASS.md) also bounds the discarded prime versus composite correlation at each nonzero displacement by $O(r^{5/4}(2\sqrt2/3)^r)$ after division by the local factor and passage to the upper limit. An upper bound for the negative tail or a positive lower bound for the fixed split remains open.

## A comparison at every nonzero shift

[The critical interval argument](CRITICAL_WINDOW.md) gives, for every fixed $0<\delta<1$ and **every** even $0<|h|\le X^{1-\delta}$,

$$
  |m_V(h)-m_F(h)|+
  |m_{F,V}(h)+m_F(h)-2\alpha_X B(h)|
     \ll_\delta Y^{-0.0430356}.
$$

Here $F$ is the prime weight, $V$ is the signed even composite weight, $m_{H,K}(h)=(2/X)\sum_n H(n)K(n+h)$ and $m_H=m_{H,H}$. The factor $\alpha_X$ tends to one and $B(h)$ is the full local product. The proof combines [a support estimate on shifted primes](SHIFTED_SUPPORT.md) with [distribution in progressions for products of unitary divisor sums](UNITARY_MOMENTS.md). The latter works for any fixed number of factors, up to moduli $\sqrt X/Y^D$ with a sufficiently large fixed $D$.

This removes the possible exceptional shifts from the earlier comparison. It still allows both self-correlations to vanish asymptotically at the same shifts. The fixed-split lower bound requires a separate argument.

## Keeping finitely many even layers

[Absolute truncation at each shift](ABSOLUTE_PAIRS.md) keeps $V$ on the layers with $2,4,\ldots,2\lfloor r/2\rfloor$ distinct prime factors and sets it to zero elsewhere. One can also require squarefreeness and every prime factor to be at least $X^{\exp(-9r/25)}$. At each nonzero even shift in the power range above, the resulting self-correlation differs from the prime-pair count by at most $O(e^{-9r/2551})$ in upper limit after division by $B(h)$. Uniformity includes shifts that vary with $X$. The discarded products are bounded in absolute value.

The upper-limit error is also $O(e^{-9r/2551})$ for the cross count and negative tail. It is $O(e^{-9r/250})$ for the vector of clipped coefficients in Euclidean norm and the clipped energy. The proof uses [square estimates with a specified prime factor](PROFILE_SQUARES.md) and [tests at a second position](SHIFTED_TESTS.md). It strengthens [the earlier band-averaged result](EVEN_TAIL.md), which uses [nearby divisors](THIN_STRIPS.md) and [rough integer moments](ROUGH_MOMENTS.md). No numerical guarantee for small $r$ follows. The retained weights can have either sign.

## Nonnegative weights on finitely many layers

[The collection probability](OCCUPANCY.md) assigns weights $V_r$ to odd composites with between 2 and $r$ distinct prime factors. Each draw selects a prime-power block with probability proportional to its logarithm. The weight uses the chance that $r$ independent draws visit all the blocks. There are explicit corrections for the cross count and the negative tail. After those corrections the error in the upper limit is $O(r^3 2^{-r})$, taking $X$ to infinity first. The same construction preserves the clipped vector to within $O(r^{5/2}2^{-r})$ in Euclidean norm.

[Estimates for individual differences](FINITE_PAIRS.md) use $D_r=V_{r+1}-V_r$, the weight for first finishing on draw $r+1$. For each sufficiently large fixed $r$, both the prime versus $D_r$ count and the $D_r$ versus $D_r$ count have positive lower bounds of the predicted order, uniformly at nonzero even $|h|\le X^{1-\epsilon}$ for every fixed $\epsilon>0$. Neither estimate treats a pair of primes.

The proofs use [absolute bounds near the square-root cutoff](SMOOTH_END.md) and [formulas for general divisor profiles](SHORT_PROFILE.md). The lower bound still needed for $V_r$ against itself requires an excess over an explicit positive main term when $r>2$.

## A signed version supported on composites

[Transfer of the clipped test](EVEN_SPECTRUM.md) gives an explicit signed sequence $V$ supported on odd composites with an even number of distinct prime factors. It preserves the normalized cross count, the negative tail $N_5$, and the full vector used in $E_X$, up to errors tending to zero. The vector estimate is uniform for shift sets selected after seeing the coefficients.

The earlier estimate in [§5](EVEN_SPECTRUM.md#5-individual-shifts-and-the-signed-fourth-moment) bounds a sum of squared errors across displacements. This remains useful for the four-power test, whose signed weights have growing total variation. The individual version above works even at a single specified displacement.

[Two norm estimates](UNITARY_NORMS.md) control the transfer error before and after averaging with opposite signs on the bands. Proving a sufficiently small negative tail for $V$ or a positive cross count for $V$ remains open.

## Divisors of the shifted primes

[The large-sieve estimate](DILATIONS.md) controls primes in progressions averaged over the prescribed differences. The sum of absolute errors over moduli up to $\sqrt X\,(\log X)^{1/2-\epsilon}$ is $o(X)$ for each fixed $0<\epsilon<1/2$. The multiplier of the differences can be chosen separately for each modulus, including the fixed choice $-1$ that tests divisibility of $p+h$.

[The unitary divisor identity](UNITARY.md) applies the estimate with the signed four-power weights below. The remaining correlation involves one true prime and one integer with an even number of **distinct** prime factors. The weights handle repeated prime factors by taking each full prime power as a single block. A one-sided estimate for this composite term is still missing.

## Where the negative tail can come from

[The rational-arc calculation](RATIONAL_ARCS.md) evaluates the negative tail on a family of arcs for the actual prime sum. For example take all reduced fractions with $q\le X^{0.415}$ and radius $X^{-0.17}/q^2$. Their union carries at least $0.415-o(1)$ of the normalized prime spectral mass. Each unit of that mass contributes $0.0094060921\ldots$ to the original negative tail in the aggregate formula. The nonzero clipped coefficients from the union have squared norm $o(1)$ over the admissible shift sets.

The argument uses classical Dirichlet zero-density theorems. It treats the overlapping arcs and includes denominators divisible by arbitrarily high powers of two. [The estimate still needed](RATIONAL_ARCS.md#1-result-and-remaining-estimate) is on the complement. The mass here overlaps the half-Gaussian contribution in the comparison method below.

## A test on four distinct powers

[The signed fourth moment](FOURTH.md) is a test on only $O(Y^4)$ displacements. They have the form $2^i+2^j-2^k-2^l$ with all four indices distinct. We omit zero and all differences of two powers in the exponent range. Each index contributes a sign according to its side of the split.

If $P$ tends to zero along any sequence, [the conditional calculation](CENTER_CELLS.md#4-four-distinct-exponents) shows that the signed average of the prime-pair errors, with the normalization in [§1](FOURTH.md#1-a-sufficient-estimate), has lower limit greater than $0.432085$ on that sequence. An upper limit of $0.432$ would give $\liminf P>0.00001746$. **The upper estimate is open.**

[Cancellation of the complete local product](LOCAL_PRODUCT.md) shows that replacing the errors by the prime-pair counts themselves changes the normalized statistic by $o(1)$. This uses a finite-field additive energy bound and a separate estimate for composite moduli.

## A bound using the nonzero shifts

[Changing the negative cutoff](RESIDUAL.md) leaves the original clipped energy $E_X$ intact. With $D=4.9965$, let $N_D^*=\int(-u-D/Y)_+\,d\mu_F$. This includes the full negative tail. Using Bombieri–Vinogradov at level $1/2$ we obtain

$$
 \liminf_X(P+N_D^*-0.400274 E_X)>0.0340617.
$$

We also prove $\limsup_X(N_D^*-R_X)<0.0335018$ for [an explicit test](RESIDUAL.md#4-an-upper-comparison-off-all-dyadic-differences). The unproved upper limit $0.000534$ for $R_X-0.400274 E_X$ would imply both the desired upper bound on the smaller tail below and the fixed split. The lower bound for the larger tail does not by itself give a lower bound for the smaller one.

## A test using other prime differences

[A criterion omitting every difference of two powers](ALL_DIFFERENCES.md) gives a new route using the prime number theorem in fixed progressions and an elementary upper sieve. Let $Q_X(1024)$ be the signed sum in [§5](ALL_DIFFERENCES.md#5-a-nearly-optimal-nonnegative-correction). It excludes the diagonal and every difference $2^i-2^j$ with both indices in $[1,L]$, including pairs within either band. The written argument gives

$$
 \liminf_X\big(P+Q_X(1024)\big)>0.41153.
$$

The [half-Gaussian comparison](RESIDUAL.md#6-consequence-for-the-earlier-positive-correction) improves this lower bound to $0.84500224$ with the same test. Thus $\limsup_X Q_X(1024)\le0.845$ would suffice. This upper bound remains open. The optimality statement in the earlier argument concerns only the diagonal cost in a restricted class.

[Shorter tests](ALL_DIFFERENCES.md#6-shorter-displacements-and-divisibility-by-a-power-of-two) suffice as well. One uses only displacements below $X^{3/8}$. Another has at most $O(X^{11/32})$ terms by imposing divisibility by a power of two. Each has its own weight and unproved threshold.

[Deleting the cross differences](DELETION.md) also shows that their removal changes the whole vector of nonzero clipped coefficients by $o(1)$ in Euclidean norm over the stated shift sets. A bounded positive correction handles the coefficient at zero.

[A spectral obstruction](OBSTRUCTION.md) explains why the energy argument needs more arithmetic information. Even with nonnegative Fourier coefficients, finite spectral support and small relative errors in the local products outside the dyadic differences, the model can miss the fixed split. The model is not a set of primes.

## Conditional estimates and nonzero shifts

| Sampling | Estimate | Interpretation |
| --- | --- | --- |
| Independent exponents | $\liminf(P+N_5-0.400274 E_X)>0.0340367$ | The clipped coefficient at zero shares a finite sum-of-squares bound with a growing set of nonzero shifts. [Derivation](CLIPPING.md) |
| Matching exponent classes | $0.974207096998$ | Upper bound for the negative contribution **outside** a shrinking central region, conditional on the layer estimates. [Calculation](LAYERS.md) |
| Matching classes with an extra shift | $C_r^+(\pm Q_j(n))>0.025$ | Simultaneous recurrence for a fixed number of nonconstant integer polynomials vanishing at zero. The parameter range may be as short as a constant times $(\log\log X)^3$. [Argument](SHIFTS.md) |

Here $N_5$ is a one-sided negative tail. The correction $E_X$ is a sum of squares of nonzero Fourier coefficients after **two-sided** clipping. Both are defined in [Clipping, §1](CLIPPING.md#1-notation). The two sampling schemes use different measures. Their constants cannot be substituted for one another.

The unresolved sufficient condition for the first row is

$$
\limsup_{X\to\infty}\big(N_5-0.400274 E_X\big)\le 0.0340367
$$

for some admissible sequence of shift sets. No lower bound away from zero for $E_X$ is assumed or obtained. The recurrence argument can discard the shift zero as an exception. It gives no conclusion for that shift.

## Reading and reproducing the work

1. [Clipping and a joint bound for shifted coefficients](CLIPPING.md) gives the main argument, including the order of the limits and the uniformity in the chosen shifts.
2. [Analytic inputs and references](INPUTS.md) identifies where the constants come from and which estimates require further validation.
3. [The synchronized layer calculation](LAYERS.md) explains the two sets of frequency tests and reproduces their numerical sum.
4. [Finite sets and simultaneous polynomial shifts](SHIFTS.md) separates the counting argument from the analytic inputs.
5. [Reproduction guide](CHECKS.md) lists the dependencies, commands, expected output and limits of the checks. [DyadicChecks.lean](DyadicChecks.lean) imports only Mathlib.

## Relation to earlier work

The classical Romanoff problem studies the density of integers with a representation $p+2^k$. In [On Romanov's constant](https://doi.org/10.1007/s00209-017-1908-x), Elsholtz and Schlage-Puchta also prove that for every fixed positive integer $r$, a positive proportion of integers have at least $r$ distinct representations (Theorem 3). That theorem puts no restriction on how the exponents are distributed across our two bands. Even many representations could all lie on one side of the prescribed split. The statistic $J_A(m)J_B(m)$ counts exactly the pairs that cross it.

[Ding and Verwee](https://arxiv.org/abs/2602.14368) study a related short-interval question for Romanoff-type sumsets. A lower bound for the number of integers represented in each band separately would still leave the size of their intersection undetermined.

The Linnik–Goldbach literature studies sums of two primes with extra powers of two. See [Johnston and Trudgian](https://arxiv.org/abs/2605.17825), [Li and Liu](https://arxiv.org/abs/2610.15784) and [Han](https://hexagonmath.org/2612.06076v1). We draw on techniques for lacunary exponential sums and on Han's numerical table. The conclusions here concern differences of powers and do not imply the binary Goldbach conjecture.
