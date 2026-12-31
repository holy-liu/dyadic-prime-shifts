# Prime endpoints for every number of aligned steps from two onward

Let $Y=\log X$, $I=[X,2X)\cap\mathbb Z$ and $A,B$ be the low and high bands in [the question](README.md#the-question). Take
$$
 b=\operatorname{lcm}(1,\ldots,J),\qquad W=2\operatorname{rad}(2^b-1),
 \qquad R=W/\varphi(W).
$$
Fix a unit class $r\bmod W$. A single step $D$ is obtained by choosing a uniform class $t\bmod b$ and drawing $i\in A,\ j\in B$ independently and uniformly in that class. Set $D=h_{ij}=2^j-2^i$. Every step preserves $r$.

For independent steps $D_1,\ldots,D_k$ and any prescribed signs $\epsilon_\nu\in\{-1,1\}$ put
$$
 S=\sum_{\nu=1}^k\epsilon_\nu D_\nu,\qquad
 P_r(S)=\frac{W}{X}\left(\frac YR\right)^2
      \mathbb E\#\{p\equiv r\bmod W:p,p+S\in I\cap\mathbb P\}.
$$
Write $\liminf_*$ for the lower limit first in $X$, then in $J$, minimizing over the unit classes. The period is fixed throughout the $X$ limit.

## 1. A lower bound independent of the one-step count

For every fixed $k\ge2$,
$$
 \boxed{\qquad
 \liminf_* P_r(S)\ \ge\ 1-4.37\,c_k,\qquad
 c_k=\begin{cases}
 0.197 & k=2,\\
 0.157 & k=3,\\
 0.638^k & k\ge4 .
 \end{cases}\qquad}                                                \tag{1}
$$
In particular the lower bound is at least $0.13911$ for two steps, including **two positive steps**. For opposite signs with $k=2$ it can be replaced by one. All signs are allowed, and no upper bound on the [one-step count](README.md#the-question) is needed. A version using only the first two rows of [Divisor projection](DIVISOR_PROJECTION.md#2-the-projection) has $5$ in place of $4.37$. Even this gives $0.015$ for two positive steps and positive lower bounds for every $k\ge2$.

For each fixed $k$ the estimate still holds if one retains only samples with the $2k$ exponents pairwise separated by at least any fixed positive integer, keeping the original denominator. In §4 we also give a version uniform in unbounded $k$, allowing for the ends of the interval.

As a consequence of the two-positive-step case there are $\gg XY^2$ ordered tuples
$$
 (p,q,i,j,l,m),\qquad
 q-p=h_{ij}+h_{lm}=h_{im}+h_{lj},
 \qquad p,q\in I\cap\mathbb P,\quad p\equiv q\equiv r\bmod W        \tag{2}
$$
for every sufficiently large fixed $J$ and then all sufficiently large $X$. The first pairing of exponents is aligned, $i\equiv j,\ l\equiv m\bmod b$. One may require $i,l$ distinct and $j,m$ distinct. Constants can depend on $J$. The four possible intermediate integers are
$$
             p+h_{ij},\quad p+h_{lm},\quad p+h_{im},\quad p+h_{lj}.
$$
They are distinct and lie strictly between $p$ and $q$. The first two lie in $r$. The crossed ones may lie in other classes. Each ordered prime pair gives at most four such tuples for separated exponents with gaps at least three. Indeed the signed binary expansion with digits $0,\pm1$ and no adjacent nonzero digits is unique. At an odd integer the digit at zero is fixed by the residue modulo four. At an even integer that digit is zero. Subtract it and divide by two, and continue. Thus there are $\gg XY^2$ different **prime pairs**, and also $\gg X/Y$ starting primes with $\gg Y^3$ different larger prime endpoints by the moment bound in §3.

## 2. The proof

Use $F,H,F_0,\mu_{F_0},z=u+iv$ of [Divisor projection](DIVISOR_PROJECTION.md). If $d$ of the signs are positive, put $w=z^d\bar z^{k-d}$. Plancherel and the real symmetry of the measure give
$$
                  P_r(S)=1+\int \Re w\,d\mu_{F_0}+o_X(1)             \tag{3}
$$
for fixed $k,J$. Indeed translations preserve the class, the loss at the ends is $O_{k,J}(Y/\sqrt X)$ in the cross term with $H$, and $\langle H,F\rangle\to1$ by the fixed-modulus prime number theorem. The integral is unchanged by conjugating the multiplier.

For $0<\eta<1$ the contribution from $|z|<\eta$ is bounded in absolute value by the integral of $|z|^2$ there. Its iterated upper limit tends to zero as $\eta\downarrow0$ by [the second estimate in (1)](DIVISOR_PROJECTION.md#1-the-estimates). On $|z|\ge\eta$ the limiting upper mass is at most $4.37$, or $5$ for the shorter version. By [Coupled phases](COUPLED_PHASES.md) the conditions
$$
        u\ge-0.3672,\qquad |v|\le0.442+0.08u                         \tag{4}
$$
hold apart from mass tending to zero at fixed $J$. For $|z|\ge0.638$ every point outside another such set has distance less than any prescribed $\epsilon>0$ from $[0,1]$. There $\Re w\ge-k\epsilon$ by telescoping. For fixed $k$ take $\epsilon\downarrow0$ after the two limits.

We use one more estimate on all frequencies:
$$
               |v|+0.22u\le0.5126+o_X(1),\qquad
               |v|+0.52u\le0.6149+o_X(1).                            \tag{5}
$$
For a fixed positive integer $N$, incrementing both exponents by $j$ changes the step law on the index pairs in total variation by $O_{N,b}(1/Y)$ for $0\le j<N$, since it permutes the classes and shifts each interval by at most $N$. Hence $z$ is within $o_X(1)$ of a convex combination of $N$-term doubling averages, one starting at each $D\xi$. Apply [the doubling polygon, §1](DOUBLING_POLYGON.md#1-five-directions) and let $N$ grow after $X$. Equivalently its two bounded telescoping corrections can be averaged directly.

On the remaining set use $|z|\le0.638$. The following are limiting inequalities, so (5) is used without an error by compactness.

* For $k=2$ with opposite signs, $\Re w=|z|^2\ge0$. With equal signs,
$$
        u^2-v^2\ge u^2-(0.442+0.08u)^2
            \ge-\frac{0.442^2}{1-0.08^2}>-0.197 .
$$
* For $k=3$ with mixed signs, $\Re w=u|z|^2\ge-0.3672\cdot0.638^2>-0.157$. With equal signs $\Re w=u^3-3uv^2$. For $u\le0$ this is at least $-0.3672^3$. For $0\le u\le0.34$ use the first line of (5), giving $u^3-3u(0.5126-0.22u)^2$. This polynomial decreases on the interval. Its derivative is convex and negative at both endpoints. For $0.34\le u\le0.638$ use the second line, giving $u^3-3u(0.6149-0.52u)^2$. This one increases there since its derivative has positive quadratic and linear coefficients and is positive at the left endpoint. Both values at $0.34$ exceed $-0.157$.
* For $k\ge4$ use $|\Re w|\le0.638^k$.

Combining these bounds with the mass and small-multiplier estimates proves (1). In the case of opposite signs at length two, the nonnegative square in (3) works without the mass estimate.

## 3. Separation and common starting primes

For fixed $J$ an exact cancellation $S=0$ has probability $O_J(Y^{-2})$ by conditioning on all steps but one. Its normalized prime-pair cost is $O_J(Y)$. Any nonzero $S$ has cost $O_{J,k}((\log Y)^2)$ by dominating both prime indicators by normalized sieve weights at $X^{1/D_0}$ for fixed sufficiently large $D_0$, using [Order sums, §§2–3](ORDER_SUMS.md#2-averages-of-local-factors). This also applies when some individual exponents are repeated, since the two shifts are distinct. Violating a fixed spacing requirement has probability $O_{J,k}(1/Y)$ apart from the cancellation already handled. This proves the assertion about separation.

For the conversion in (2), each tuple of indices has probability $O_J(Y^{-4})$. Conversely each tuple in the aligned support has probability $\gg_J Y^{-4}$. At a start $p$ put $G(p)=\mathbb E F(p+D_1+D_2)$ with the desired spacing condition inserted as an indicator in the expectation. Then
$$
                      \langle F,G^2\rangle=O(1)
$$
in the iterated limit. For completeness, expand with two independent displacements $s,t$. At distinct shifts $0,s,t$ use the same upper sieve with three positions. Every difference has a free exponent before the spacing condition, and one may drop that condition in an upper bound. Use (2) of Order sums or discard shared exponents by the crude local bound. For $s=t$ the probability is $O_J(Y^{-2})$ and the repeated factor costs at most $O_J(Y)$ in addition to the two-position crude bound. Both displacements are positive. This proves the second moment estimate. Since $\langle F,G\rangle$ is bounded below and $\langle F,H\rangle\to1$, Cauchy on the set $G$ above half a fixed positive lower bound gives positive normalized prime mass there. The multiplicity and probability bounds in §1 now give the asserted degree.

## 4. Arbitrarily many steps

Write $B_X(S)=\mathbb E(1-|S|/X)_+$. A version covering all lengths at once is
$$
 \liminf_*\inf_{k\ge2,\ \epsilon_\nu=\pm1}
             \big(P_r(S)-B_X(S)+4.37\,c_k\big)\ge0 .                 \tag{6}
$$
The shorter version again allows $5$. In fact for each fixed $J$, $P_r(S)=B_X(S)+o(1)$ along every sequence $X,k\to\infty$, uniformly in signs. To see this, in [Positive spectrum](POSITIVE_SPECTRUM.md) restrict the difference of the log prime weight and its periodic comparison to $r$ and multiply by $2/R$. The resulting comparison is $H$. The multiplier bound $|z|\le m$ is invariant under translation by $1/W$, so finite Fourier expansion gives the same estimate up to constants depending on $J$. Replacing the log prime weight by $F$ in this normalization costs $O_J(1/Y)$ in squared norm. With the exponent $2\lfloor k/2\rfloor$ there this gives $\int |z|^k\,d\mu_{F_0}=o(1)$. Cauchy bounds each term with one copy of $H$ and one of $F_0$ by $o(1)$, since $\|H\|_2$ is bounded. The term with two copies of $H$ is $B_X(S)+O(W/X)$ by counting a translated interval.

For (6) at each fixed $J$ a sequence of nearly minimizing choices has a subsequence with $k$ constant or $k\to\infty$. For constant $k$ one first obtains a bound on the error at that $J$. To see that no lack of uniformity in the next limit arises, on $|z|\le0.638$ use the same scalar bounds for all $k$ and use $|z|^2$ near zero. On $|z|>0.638$ the integral of the negative part of $\Re w$ tends to zero **uniformly** for each fixed $J$. Indeed for bounded $k$ use (1) of Coupled phases and $\int |z|^2\,d\mu_{F_0}=O_J(1)$, then send $\epsilon$ to zero. For unbounded $k$ use the preceding paragraph. The mixed terms in (3) are likewise uniformly negligible by the two cases. Thus the only remaining limiting errors are the two from (1) of Divisor projection, independent of $k$, proving (6). In particular $B_X(S)\to1$ uniformly if $k=o(Y\sqrt X)$, by the geometric sum giving $\mathbb E D\ll_J\sqrt X/Y$.

The [finite inequalities](AlignedStepChecks.lean) and [rational checks](check_aligned_steps.py) accompany these written estimates. The method uses two full powers of $|z|$ at the origin. For a single step the needed integral has only one, and even the mass bound $4.37$ times $0.3672$ exceeds one. The four intermediate integers in (2) need not be prime by any conclusion here. This is the remaining distinction from the fixed split.
