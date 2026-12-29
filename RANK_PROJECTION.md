# Removing the Ramanujan terms against a single layer

We prove an orthogonality property used in [the rank-by-rank inequality for the clipped vector](RANK_CLIP.md). The cutoff on the least prime factor will be removed only after a bounded test has been estimated.

## 1. Mixed coefficients

Use $Y=\log X$, $I=[X,2X)$ and the conventions of [the residual comparison](RESIDUAL.md#2-half-of-the-gaussian-law). In particular

$$
 \begin{aligned}
 Q_1&=\exp(\sqrt Y),\qquad Q_2=\sqrt X\exp(-\sqrt Y),\\
 Z(n)&=\mathbf1_{n\in I,\ n\ {\rm odd}}\sum_{\substack{Q_1<q\le Q_2\\ q\ {\rm odd}}}
                               \frac{\mu(q)c_q(n)}{\varphi(q)},\\
 d\omega_{J,K}&=\frac4{XY}\widehat J(\xi)\overline{\widehat K(\xi)}\,d\xi,
 \qquad \omega_J=\omega_{J,J},\\
 C(J,K;h)&=\frac12\int e(h\xi)[t]_5\,d\omega_{J,K}.
 \end{aligned}
$$

Here $c_q$ is the Ramanujan sum, $e(v)=\exp(2\pi\mathrm i v)$ and $[t]_5$ is [the original two-sided clip](CLIPPING.md#1-notation). Use $\mathbf C(J,K)$ for the vector at the shifts $S_X\cup\{0\}$ with any admissible $S_X$. Let $V_{[k]}$ be [a fixed even layer](RANK_MASS.md#1-statements).

**Lemma.** For each fixed even $k\ge2$,

$$
 \boxed{\|\mathbf C(V_{[k]},Z)\|_2+
                   \|\mathbf C(Z,V_{[k]})\|_2=o(1).}               \tag{1}
$$

One also has $\int d\omega_{V_{[k]},Z}=b_k/2+o(1)$. Indeed
$\|\omega_{F+V-2Z}\|=o(1)$ by [the two norm estimates](UNITARY_NORMS.md#1-statement) and the negligibility of higher prime powers. The supports of $F$ and the different layers are disjoint, so the last claim follows by Cauchy–Schwarz and [the square masses](RANK_MASS.md).

## 2. A fixed number of large prime factors

Fix $\epsilon>0$. Write $U$ for $V_{[k]}$ restricted to squarefree integers with $P^-(n)\ge X^\epsilon$. In terms of the [unit-class discrepancy](UNITARY_MOMENTS.md#1-a-maximal-estimate), for any fixed $A>0$,

$$
                  \sum_{q\le Q_2}\mathcal E_q(U)
                                \ll_{k,\epsilon,A} XY^{-A}.        \tag{2}
$$

We give the proof to specify the uniformity. Expand into ordered tuples of $k$ primes divided by $k!$, with product in $I$. The extra terms from allowing repeated primes force $p^2\mid n$ with $p\ge X^\epsilon$. In each unit class there are $O(X^{1-\epsilon}/q+\sqrt X)$ such integers, by counting multiples of the squares. The weight per integer is $O_k(Y)$. The sum of these errors in (2) is negligible.

The coefficient besides $Y/(2k!)$ is $H$ of [the mass calculation](RANK_MASS.md#2-the-limiting-integrals), evaluated on the log coordinates divided by their sum. This is a bounded Lipschitz function, with constants depending on $k,\epsilon$, of $\log p_i/Y$ in the allowed range. Partition those coordinates into intervals of length at most $Y^{-B}$ by a regular grid with $B>A+5$. The uniform error per integer is $O_{k,\epsilon}(Y^{1-B})$ and costs $O_{k,\epsilon}(XY^{2-B})$ in (2) by counting the integers in unit classes. This leaves a polynomial number in $Y$ of products of prime intervals with an additional interval restriction on the full product.

Use dyadic boxes on the primes and character orthogonality, writing $q=sj$ for the primitive conductor $s>1$ of a nonprincipal character and the induction factor $j$. When $s\le Y^D$ with $D$ fixed, sum in the last prime. Apply [maximal Bombieri–Vinogradov](DILATIONS.md#2-small-conductors) at its dyadic scale. Since that scale is $\gg X^\epsilon$, each individual unit progression modulo $s$ has any fixed logarithmic saving in its error relative to the length of the full interval at that scale. Summing the errors over at most $s$ classes against the nonprincipal character preserves arbitrary savings. Excluding divisors of $j$ removes only $O(Y)$ primes. Fixing all other coordinates leaves an interval for this argument. The [small-conductor count](UNITARY_MOMENTS.md#4-small-primitive-conductors) costs a further $O(Y^{D+1})$, which can be absorbed.

For $S<s\le2S$, $S\ge Y^D$, group the first prime and the product of all remaining primes into two variables of sizes $M,N$. In contributing boxes both are $\gg_k X^\epsilon$ and $MN\asymp_k X$ since $k\ge2$. Separate the full product interval by [the finite Fourier expansion on logarithms](UNITARY_MOMENTS.md#5-large-primitive-conductors), at cost $O_k(Y)$ uniformly in its endpoints. The same large-sieve argument gives, for each $j,S$ and box,

$$
  \ll_{k,\epsilon} \frac{X Y^{O_{k,\epsilon}(1)}}{\varphi(j)}
       \left(\frac1S+\frac1{\sqrt M}+\frac1{\sqrt N}
                                      +\frac{S}{\sqrt X}\right).
$$

The induction factors are included separately on each prime. Here $S\le Q_2$, and all box counts and the sum over $j$ cost only fixed powers of $Y$. Choose $D$ large enough to prove (2).

## 3. Nonzero coefficients of the mixed measure

We claim uniformly for $0<|h|\le X^{3/4}$ and any fixed $A>0$ that

$$
                 \int e(h\xi)d\omega_{U,Z}\ll_{k,\epsilon,A} Y^{-A}.
                                                                    \tag{3}
$$

Reverse the shift for the other orientation. Use the integer correlation with $n,n+h\in I$. Odd shifts give zero. For even $h$, expand $c_q(n+h)=\sum_{d\mid q}\mu(q/d)d\mathbf1_{d\mid n+h}$. For each $d$, the sum over multiples $q$ of the absolute coefficients $d/\varphi(q)$ is at most a fixed power of $Y$ as in [the prime calculation](RESIDUAL.md#2-half-of-the-gaussian-law).

First, nonunit terms with $(d,h)>1$ force a prime $p\ge X^\epsilon$ of $h$ to divide $n$. There are $O(Y)$ such primes, giving $O(Y X^{1-\epsilon})$ possible integers. On each, the entire expansion is bounded by $Y^{O(1)}\tau(n+h)$ in absolute coefficient sum. This is negligible after normalization. For $(d,h)=1$, replace the progression count by its unit-class prediction using (2), with a sufficiently large exponent.

In each prediction we can replace the sum of $U$ over $(n,d)=1$ by the full sum on the overlap, since any discrepancy requires a prime of $d$ at least $X^\epsilon$ to divide $n$. Before division by $\varphi(d)$ the change is $O_k(Y^2 X^{1-\epsilon})$ per $d$, and $\sum_{d\le Q_2}1/\varphi(d)\ll Y$. This is again negligible. The result is the full normalized sum of $U$ multiplied by

$$
                  \sum_{\substack{Q_1<q\le Q_2\\q\ {\rm odd}}}
                             \frac{\mu(q)^2c_q(h)}{\varphi(q)^2}.
$$

This follows by averaging $c_q(n+h)$ over the units modulo $q$, or multiplying the factors at the primes of the squarefree $q$. The sum is $\ll\exp(-\sqrt Y/4+O(Y^{1/4}))$ by [the nonzero-shift bound](RESIDUAL.md#2-half-of-the-gaussian-law), proving (3).

## 4. From polynomials to the clipped test

For a fixed polynomial in the two scaled band phases and their conjugates, (3) treats every nonzero frequency even after translating by any shift in the specified set. The total coefficient norm costs only a fixed power of $Y$. At frequency zero the mixed mass is bounded by Cauchy–Schwarz. After a nonzero translation its polynomial multiplier is $O(Y^{-1/2})$ by [the signed-power count](RESIDUAL.md#3-the-shift-energy-at-a-different-cutoff). These translated multipliers have Euclidean norm $o(1)$ because $|S_X|=o(Y/\log Y)$. At the unshifted coordinate use convergence of the Haar polynomial moments to the two independent complex Gaussian moments. The limiting Gaussian mean of the clip is zero.

For clarity, take the polynomial approximation in the Gaussian $L^2$ norm and use moment convergence for $\omega_Z$. For a linear combination $G$ of the selected characters with coefficient norm at most one, place $G$ on the $U$ side in Cauchy–Schwarz. We have $\int|G|^2d\omega_U\ll1$ by [the absolute pair bound](ABSOLUTE_PAIRS.md#1-the-result), including the ordinary square at zero. The mixed approximation error is thus bounded by a constant times the approximation error in $L^2(\omega_Z)$. This gives (1) for $U$ by [the uniform approximation argument](CLIPPING.md#3-removing-the-gaussian-contribution-at-many-shifts).

Finally the omitted part of $V_{[k]}$ has normalized squared norm tending to zero as $\epsilon\downarrow0$ after $X\to\infty$, by [the fixed-layer integral](RANK_MASS.md#2-the-limiting-integrals). Use $|[t]_5|\le5$ and place $G$ on the $Z$ side where $\int |G|^2d\omega_Z\ll1$. This proves (1) in both orientations.
