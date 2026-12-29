# Nonnegative weights with at most r distinct prime factors

The [signed comparison](EVEN_SPECTRUM.md) uses every even number of prime factors. We give a different reduction using **nonnegative** weights, with a fixed finite number of layers for each requested accuracy. There is an explicit main term to subtract. The error after that subtraction is exponentially small in the number of layers, in the order of limits specified below.

## 1. A probability attached to an integer

Write an odd integer $n\in I=[X,2X)$ as a product of its full prime-power blocks $b_1,\ldots,b_k$, one per distinct prime. Put $x_i=\log b_i/\log n$. Draw independently $r$ times from $\{1,\ldots,k\}$ with probabilities $x_i$. Denote by $U_r(n)$ the probability that every index is drawn at least once. Then

$$
 U_r(n)=\sum_{S\subseteq\{1,\ldots,k\}}(-1)^{|S|}
                         \left(1-\sum_{i\in S}x_i\right)^r
       =\sum_{d\parallel n}(-1)^{\omega(d)}
                         \left(1-\frac{\log d}{\log n}\right)^r .
$$

This is inclusion-exclusion over the missed indices. In particular $0\le U_r\le1$, $U_r=0$ for $k>r$ and $U_r=1$ for $k=1$. For $k=2$ it is $1-x_1^r-x_2^r$. For $k=r$ it is $r!\prod x_i$. Define

$$
             V_r(n)=\frac Y2\mathbf1_{n\in I,\ n\ {\rm odd},\
                                  2\le\omega(n)\le r} U_r(n),
             \qquad Y=\log X .
$$

Use zero off this support. No primes or prime powers occur. In particular $V_2$ uses only products of two distinct prime-power blocks.

On squarefree integers $(\log n)^r U_r(n)$ is the generalized von Mangoldt weight $\sum_{d\mid n}\mu(d)(\log(n/d))^r$. The classical precedent for a large-rank approximation at difference 2 with a prime on one side is [Enrico Bombieri, *On twin almost primes*, Acta Arithmetica 28 (1975), 177–193](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/28/2/100668/on-twin-almost-primes). Here we use full prime powers as blocks, isolate the event of finishing on a specified draw and track two frequency tests as well as the cross count. [A separate argument](FINITE_PAIRS.md) treats individual shifts. We make no claim of priority.

## 2. Four comparisons

Use the notation $P(H),\beta_X,\mathbf C(H),N,g$ of [the profile formulas](SHORT_PROFILE.md), including the original admissible sets $S_X$ of nonzero shifts. The vector $\mathbf C$ includes zero as one additional coordinate, whereas $E$ sums only over $S_X$. The letter $N$ can denote either the original $N_5$ with its upper cutoff, or any full $N_D^*$ with fixed $D\ge0$. In these two cases $g$ is $g_5$ or $g_D$, respectively, where

$$
                g_D=\frac{2\log 2}{4}\exp\left(-\frac{D}{2\log 2}\right).
$$

**Theorem.** With $F$ the original prime weight, $P=P(F)$ and $E_X=E(F)$, for every integer $r\ge2$,

$$
 \boxed{\begin{aligned}
 \limsup_X |P(V_r)-r(r-2)\beta_X-P|
                                    &\ll r^3 2^{-r},\\
 \limsup_X \left|N(V_r)-\left(\frac{r^2}{2r-1}-2\right)g-N(F)\right|
                                    &\ll r^3 2^{-r},\\
 \limsup_X \|\mathbf C(V_r)-\mathbf C(F)\|_2
                                    &\ll r^{5/2}2^{-r},\\
 \limsup_X |E(V_r)-E_X|              &\ll r^{5/2}2^{-r}.
 \end{aligned}} \tag{1}
$$

The implied constants are absolute. First let $X$ grow with $r$ fixed. The bounds apply to choices of $S_X$ made after examining the coefficients. The estimates do not specify a numerical cutoff $r$ for any given tolerance.

For example let $\kappa=0.400274$ and

$$
       L_r(D)=\limsup_X\left\{N_D^*(V_r)-
                \left(\frac{r^2}{2r-1}-2\right)g_D-\kappa E(V_r)\right\}.
$$

For any one admissible choice $S_X$ used throughout, (1) shows that
$\lim_{r\to\infty}L_r(D)=\limsup_X(N_D^*(F)-\kappa E_X)$.
With the original $N_5$ on both sides and $g_5$ in the correction we have the corresponding equality for the requested upper bound. In particular, either of the following would suffice for the fixed split:

* $\displaystyle\lim_{r\to\infty}\liminf_X(P(V_r)-r(r-2)\beta_X)>0$.
* $\displaystyle\lim_{r\to\infty}L_r(4.9965)\le0.0340367$.

The second would also prove the requested clipped upper bound, by monotonicity and [the larger-tail lower bound](RESIDUAL.md#1-what-is-proved). **Both estimates remain open.** Positivity of $V_r$ alone supplies no surplus over the subtracted term. In particular the first line of (1) at $r=2$ does not give an error small enough to reduce the problem to ordinary semiprime positivity.

## 3. Removing a prime-power term at the cutoff

For any profile $f$ on $[0,1]$ extend the definition of $J_f$ in [the absolute estimate](SMOOTH_END.md#1-the-estimate) to that interval. With $G_r(v)=r(1-v)^{r-1}$, the identity above gives

$$
                 J_{G_r}=F+J+V_r,\qquad
                 J=\frac Y2\mathbf1_{\text{odd higher prime powers in }I}.
$$

In particular $J_{G_1}=F+J$ for the constant profile one. The key is to subtract $a_r=G_r(1/2)=r2^{1-r}$ before splitting the profile. This changes no composite with at least two blocks. Set $c=1-a_r$ and

$$
  f_r(v)=G_r(v)-a_r,\qquad b_r(v)=r v^{r-1}-a_r
                         \quad(0\le v\le1/2),
$$

with both profiles zero to the right. Both are continuous at the cutoff. By complementing each unitary divisor in the contribution above $1/2$,

$$
        V_r=H_r+R_r,\qquad H_r=J_{f_r}-cF,\qquad
        R_r(n)=(-1)^{\omega(n)+1}J_{b_r}(n)-cJ(n). \tag{2}
$$

Indeed for $t=\log d/\log n$ the upper contribution to the integral is
$\int_0^{1/2} b_r(v)\,dv-\int_{1-t}^{1}b_r(v)\,dv$.
The constant cancels in the alternating sum since $n>1$. In the second integral $1-t$ corresponds to the complementary divisor, reversing the subset sign exactly when $\omega(n)$ is odd.

The derivative of $b_r$ has supremum and variation $O(r^2 2^{-r})$. By [the absolute bound through the cutoff](SMOOTH_END.md), with $\mathcal L$ controlling absolute band averages and the Gram norm,

$$
                    \limsup_X\mathcal L(R_r)\ll r^2 2^{-r}. \tag{3}
$$

This is where the absolute values inside the average are needed. The higher powers cost $o(1)$ even with the trivial bound $\|G\|_\infty\le\sqrt{|S|}$ on the Gram polynomial, since there are $O(\sqrt X Y)$ such powers. The argument retains all numbers with a repeated prime factor and at least two distinct prime factors.

## 4. Finishing the comparisons

For $f_r$ the three scalars of the [short-profile comparison](SHORT_PROFILE.md#1-formulas) are

$$
 \begin{aligned}
 \gamma&=r-a_r,\qquad m=1-2^{-r}-a_r/2,\\
 l&=\frac{r^2}{2r-1}(1-2^{1-2r})-2a_r(1-2^{-r})+a_r^2/2 .
 \end{aligned}
$$

In particular
$\gamma^2-2c\gamma=r(r-2)+1-c^2$ and

$$
 l-2cm=\frac{r^2}{2r-1}-2
             +2^{1-r}+a_r-a_r^2/2-\frac{r^2}{2r-1}2^{1-2r}.
$$

Apply (1) of [that comparison](SHORT_PROFILE.md#1-formulas) to $H_r$. This gives all the main terms in (1) here, with errors in the upper limit $O(r2^{-r})$ for the first three comparisons at $H_r$. The quantities $P,\beta_X,N(F),\|\mathbf C(F)\|_2$ are bounded by the band and Gram estimates for primes.

It remains to replace $H_r$ by $V_r$. The signed band norms of $H_r$ have upper limits $O(r)$ by (2) in the same comparison. Cross counts are inner products of two band averages, so (3) gives an error $O(r^3 2^{-r})$ in the upper limit. The same holds for the negative tests since their integrands before the factor $1/2$ are bounded by $(s-t)/2$ and $s-t=Y|a-d|^2/2$. Here $a,d$ are the two band phases, unrelated to $a_r$. The corresponding weighted norms are bounded by the sum of the two signed band norms.

For the vector, test with an arbitrary unit vector of coefficients on $S_X\cup\{0\}$. Use $|[t]_5|\le5$ and Cauchy–Schwarz on the two mixed terms and the error square. The Gram norm of $H_r$ on that set is $O(\sqrt r)$ in the upper limit. The error has both mass to the power $1/2$ and Gram norm bounded by (3). This gives $O(r^{5/2}2^{-r})$ for the Euclidean difference. Since this is bounded uniformly in $r$ and the original vector has bounded norm, the same estimate holds for the difference of the squared norms after deleting coordinate zero. This proves (1).

## 5. The extra draw alone

One can isolate the event that the last missing block is first drawn on draw $r+1$. Define $D_r=V_{r+1}-V_r$. This is a nonnegative weight without any prime powers. For $r\ge2$ the preceding proof also gives

$$
 \begin{aligned}
 \limsup_X |P(D_r)-\beta_X|
 +\limsup_X |P(F,D_r)-\beta_X|
 +\limsup_X |P(D_r,F)-\beta_X|
                          &\ll r^2 2^{-r},\\
 \limsup_X \left|N(D_r)-\frac{r}{4r^2-1}g\right|
 +\limsup_X\|\mathbf C(D_r)\|_2 &\ll r^2 2^{-r}.
 \end{aligned}\tag{4}
$$

To verify this, subtract (2) at the two ranks before applying the profile formulas. The new coefficient $c$ is $O(r2^{-r})$, the new $\gamma$ equals $1+c$, and the new profile has integral $O(r2^{-r})$. Its squared integral differs by $O(r2^{-r})$ from

$$
 \int_0^1(G_{r+1}-G_r)^2
       =\frac{(r+1)^2}{2r+1}+\frac{r^2}{2r-1}-(r+1)=\frac{r}{4r^2-1}.
$$

Indeed the removed constant is $O(r2^{-r})$ and the squared tail on $[1/2,1]$ is $O(r4^{-r})$. Both signed band and Gram norms of the new main term stay bounded. Use §2 of [the profile comparison](SHORT_PROFILE.md#2-profiles-supported-strictly-below-the-square-root) and its endpoint passage for the two mixed cross counts. This proves (4) by the same Cauchy–Schwarz estimates.

In particular all three cross counts in (4) have positive lower limits for every sufficiently large **fixed** $r$, because the odd-prime local product is bounded below by $\prod_{p>2}(1-(p-1)^{-2})>0$. The comparison for a late draw does not control the first few draws. The prime event itself is the one-block event.
