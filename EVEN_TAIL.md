# A finite truncation of the even-factor test

This gives a direct approximation to the [signed composite test](EVEN_SPECTRUM.md). Keep the original weight on the first few even layers and put it equal to zero elsewhere. There is **no main term to subtract** in this approximation. The price is that the weights can have either sign. A version with nonnegative weights and explicit subtractions is [available separately](OCCUPANCY.md).

## 1. Result

Let $I=[X,2X)$ and $Y=\log X$. For $n\in I$ odd with an even number of distinct prime factors let

$$
 V(n)=\frac{Y}{\log n}\sum_{d\parallel n}(-1)^{\omega(d)}
                                \left(\log\frac{\sqrt n}{d}\right)_+,
$$

and let $V(n)=0$ elsewhere. Here $\omega(n)$ counts distinct prime factors and $d\parallel n$ means $d\mid n$ and $(d,n/d)=1$. For each integer $r\ge 2$ we give two choices for the retained part,

$$
 \begin{aligned}
 W_r^{(1)}(n)&=V(n)\mathbf1_{\omega(n)\le r},\\
 W_r^{(2)}(n)&=V(n)\mathbf1_{\omega(n)\le r,\ P^-(n)\ge X^{a_r},\
                                  n\ {\rm squarefree}},\qquad a_r=e^{-r/12}.
 \end{aligned}
$$

The second choice is supported on products of $2,4,\ldots,2\lfloor r/2\rfloor$ different primes, all at least a fixed positive power of $X$ for each fixed $r$. For example at $r=6$ or $10$ the displayed roughness threshold can remove most or all of the layers. The statements below concern the limit as $r$ increases.

Let $W_r$ denote either choice. Write $\|\cdot\|_2$ for the integer norm with measure $1/X$ at each point and $\mathcal A_J$ for averaging translates by $-2^i$ over $i$ in the indicated band. We prove

$$
 \boxed{\displaystyle
   \limsup_{X\to\infty}\left(
        Y^{-1/2}\|V-W_r\|_2
        +\max_{J=A,B}\|\mathcal A_J |V-W_r|\|_2\right)
                                  \ll e^{-r/2448}.}                  \tag{1}
$$

The absolute value is taken **inside** the average. We also obtain $\limsup_X\max_J\|\mathcal A_J |V|\|_2\ll1$. All implied constants in the displayed upper limits are absolute. They are ineffective for choosing a small numerical rank in this application.

Use the [original prime weight and tests](EVEN_SPECTRUM.md#1-the-sequence-and-the-assertions) $F,P,N_5,N_D^*,E$, where $\mathbf C$ collects the clipped coefficients on $S_X\cup\{0\}$ and $E$ omits zero. Let $N=N_5$ or $N=N_D^*$ for any fixed $D\ge0$. For any admissible choice of $S_X$ we have

$$
 \boxed{\begin{aligned}
  \limsup_X\big(&|P(W_r)-P(F)|+|N(W_r)-N(F)|\\
        &+\|\mathbf C(W_r)-\mathbf C(F)\|_{\ell^2}
                     +|E(W_r)-E_X|\big)\ll e^{-r/2448}.
 \end{aligned}}                                                     \tag{2}
$$

In particular, for $\kappa=0.400274$ we have exact limit identities

$$
 \begin{aligned}
  \liminf_X P(F)&=\lim_{r\to\infty}\liminf_X P(W_r),\\
  \limsup_X(N_5(F)-\kappa E_X)
      &=\lim_{r\to\infty}\limsup_X(N_5(W_r)-\kappa E(W_r)).
 \end{aligned}
$$

A positive value in the first line would give the fixed split. The bound $0.0340367$ in the second line with $N_{4.9965}^*$ in place of $N_5$ would give both the requested upper bound and the fixed split, by the [larger-tail lower bound](RESIDUAL.md#1-what-is-proved). These estimates remain open. The rate in (1) does not justify discarding the layers beyond six for a particular numerical target.

## 2. Summing the strips

Write $\mathcal D$ for the norm in (1) and use $H_f$ from the [strip estimate](THIN_STRIPS.md#1-strip-estimate). Thus $V=H_f$ for $f=2$ on $[0,1/2]$. Let $\chi(x)$ be zero through $1$, linear from $1$ to $2$, and one thereafter. For $v=1/2-t$ decompose the constant two on this interval into

$$
 \begin{aligned}
 f_\delta(t)&=2(\chi(v/\delta)-\chi(v/(2\delta))),
                  &&\delta=1/4,1/8,\ldots,2\rho,\\
 f_{\rm end}(t)&=2(1-\chi(v/(2\rho))),
                  &&\tfrac12Y^{-50/51}<\rho\le Y^{-50/51}.
 \end{aligned}
$$

Here $\rho$ is dyadic. The sum telescopes since $\chi(2v)=0$. For $\delta\le\delta_0$, including the final width $\rho$, the norm of $H_{f_\delta}$ or $H_{f_{\rm end}}$ is $O(\delta^{1/200})$ with $\rho$ used for the latter. The finitely many larger widths are bounded by the [absolute profile estimate](SMOOTH_END.md#1-the-estimate), since their profiles vanish at $1/2$. Summing proves $\limsup_X \mathcal D(V)\ll1$.

Fix sufficiently large $r$, set $a=a_r$ and $\eta=a^{50/51}$. We can assume $\eta<\delta_0$ and then $\rho<\eta$ for all sufficiently large $X$. On the strips with widths at most $\eta$, even restricting $n$ arbitrarily costs at most

$$
          O\left(\sum_{\delta\le\eta,\ {\rm dyadic}}\delta^{1/200}\right)
                                     =O(\eta^{1/200}).
$$

On the remaining strips $a/\delta\le a^{1/51}<1/100$ for sufficiently large $r$. For the part with a prime below $X^a$, sum [the small-factor estimate (3)](THIN_STRIPS.md#2-ordinary-mean-square-and-small-prime-factors) with $b=a$. Each strip has width at most $4\delta$ and vanishes above $1/2-\delta$. Its contribution is $O((a/\delta)^{1/4}+Y^{-4})$. Summing over $\delta>\eta$ proves

$$
  \limsup_X\mathcal D(V\mathbf1_{P^-(n)<X^a})
          \ll \eta^{1/200}+(a/\eta)^{1/4}
          =2e^{-r/2448}.                                           \tag{3}
$$

On the remaining rough integers with $\omega(n)>r$ use the original expression for $V$ and $2^{\omega(n)}\le 2^{-r}4^{\omega(n)}$. The last two bounds of [the rough moment estimates (4)](ROUGH_MOMENTS.md#4-averaging-over-an-exponent-band) give

$$
    \limsup_X\mathcal D(V\mathbf1_{P^-(n)\ge X^a,\ \omega(n)>r})
                   \ll 2^{-r}a^{-8.1}\le e^{-r/2448},                \tag{4}
$$

since $\log 2-8.1/12>1/2448$. Among integers with at most $r$ blocks and no prime below $X^a$, all repeated prime factors can be discarded for $o_r(1)$ in $\mathcal D$. The pointwise bound is $2^rY$, the number of exceptions is $O(X^{1-a})$ by summing over prime squares, and translation averages are contractions in the ordinary norm. This proves (1) for both choices. Smaller fixed $r$ are covered by monotonicity of $\mathcal D$ and the bound for $V$.

## 3. A bound at each displacement for a fixed number of blocks

The Gram estimate needed below follows from

$$
       \frac1X\sum_n |W_r(n)W_r(n+h)|\ll_r |h|/\varphi(|h|)
                       \qquad (0<|h|\le4\sqrt X).                   \tag{5}
$$

Here constants may depend on $r$. For odd $h$ the left side is zero. Fix $b=1/(100r)$ and discard the integers at either endpoint having a full power $p^j>X^b$ with $j\ge2$. Their proportion is $O(YX^{-b/2})$, by summing $1/p^j$ for $j\le\log(2X)/\log2$. This is harmless with $|W_r|\le 2^rY$.

At one endpoint take $d$ to be the product of the full blocks with prime at most $X^b$, so $d\le X^{rb}$. Pair subsets with and without any chosen block $p^j$. The ramp $(1/2-t)_+$ is 1-Lipschitz, so the weight divided by $Y$ is at most a constant depending on $r$ times the least of $j\log p/Y$ over the chosen small blocks. With the empty product interpreted as one this gives

$$
        |W_r(n)|/Y \ll_r c(d):=
                     \prod_{p^j\parallel d}(j\log p/Y)^{1/r}.
$$

In the product the index is over single full prime powers. Indeed there are at most $r$ factors in $(0,1]$, so the product with the indicated exponent bounds their minimum from above.

Use $e$ for the corresponding divisor at $n+h$. Require $d\mid n$, $e\mid n+h$, which implies $(d,e)\mid h$. Sieve out primes up to $X^b$ outside $2deh$. The proof of [the progression upper bound](ROUGH_MOMENTS.md#2-counting-with-prescribed-divisors) applies with a single prescribed class modulo $[d,e]$ and two forbidden classes at each retained prime. Here $[d,e]\le X^{1/50}$ and the additional moduli are at most $X^{8b}$. Omitting primes of $de$ costs $O_r(1)$ since there are at most $2r$ of them. At an odd prime of $h$ outside $de$ retain the **one** forbidden class, instead of discarding the prime. Its local ratio to $(1-1/p)^2$ is $(1-1/p)^{-1}$. Hence the normalized count is

$$
                 \ll_r \frac{R(h)}{Y^2[d,e]}.
$$

Finally the sum of $c(d)c(e)/[d,e]$ over these divisors is bounded in terms of $r$ alone. Drop the compatibility restriction and use an Euler product. At $p$ a block of exponent one on either side or on both costs $O((\log p/Y)^{1/r}/p)$. All configurations with maximum exponent at least two cost $O(1/p^2)$, since the local weights are at most one. The first costs also have bounded sum for fixed $r$ by partial summation. This proves (5).

## 4. Transport of the tests

For $P$ expand the difference from $V$ as two mixed products of band averages, using (1) on one side and the bound for $\mathcal D(V)$ on the other. Then use [the signed comparison (2)](EVEN_SPECTRUM.md#1-the-sequence-and-the-assertions) to return to $F$. For the two negative tests the nonnegative multiplier before the factor $1/2$ is at most $Y|a(\xi)-d(\xi)|^2/4$ in terms of the original two band phases. Parseval bounds the resulting weighted norm by a constant times $\mathcal D$. Cauchy–Schwarz on the two mixed products gives the same error.

For the vector write $G(\xi)=\sum_{h\in S_X\cup\{0\}}b_h e(h\xi)$, $\sum|b_h|^2\le1$. Use $d\omega_J=4|\widehat J|^2d\xi/(XY)$. By (5),

$$
      \int |G|^2d\omega_{W_r}
       \le \|\omega_{W_r}\|+O_r\left(\frac{(1+|S_X|)(1+\log Y)}Y\right).
$$

Here $R(h)\ll1+\log Y$ in the required range by Mertens. The second term goes to zero for each fixed $r$, and the mass has bounded upper limit **uniformly in $r$** by $\mathcal D(V)$.

For the other endpoint use $H_0=2Z-F$ of [the amplitude comparison](EVEN_SPECTRUM.md#2-a-reflection-of-the-prime-amplitude). It has bounded Gram norm, $\|\mathbf C(H_0)-\mathbf C(F)\|_{\ell^2}=o(1)$, and $\|\omega_{H_0-V}\|=o(1)$. By (1) this gives
$\limsup_X\|\omega_{H_0-W_r}\|^{1/2}\ll e^{-r/2448}$.
In the difference of the two squared Fourier amplitudes put $G$ on the $H_0$ or $W_r$ factor in each mixed product. Bound the clip by five and apply Cauchy–Schwarz. Taking the supremum over the coefficients proves (2) for the vector. The squared norms after removing coordinate zero satisfy the same estimate, since the vector for $F$ is bounded. This proof permits the nonzero shifts to be chosen from the data at each $X$.
