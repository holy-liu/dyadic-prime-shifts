# The comparison at every nonzero shift

The signed composite weight and the prime weight have asymptotically equal pair counts at **each** prescribed displacement in a power range. The argument treats the last logarithmic window of the unitary sum by combining a small support with a bound for its signed square on shifted primes. There is no averaging over the displacements here.

## 1. Statement and limitation

Write $I=[X,2X)$, $Y=\log X$, $\ell=1+\log Y$, $f(d)=(-1)^{\omega(d)}$ with $\omega$ counting distinct prime factors, and $d\parallel n$ for $d\mid n$ with $(d,n/d)=1$. Define

$$
 \begin{aligned}
 F(n)&=(Y/2)\mathbf1_{n\in I\cap\mathbb P},\\
 V(n)&=\mathbf1_{n\in I,\ n\ {\rm odd},\ \omega(n)\ {\rm even}}\,
             \frac{Y}{\log n}
          \sum_{d\parallel n} f(d)\left(\log\frac{\sqrt n}{d}\right)_+,\\
 m_{H,K}(h)&=\frac2X\sum_n H(n)K(n+h),\qquad m_H=m_{H,H}.
 \end{aligned}
$$

Use zero outside the indicated supports. Let $B(h)$ be [the complete local product](FOURTH.md#1-a-sufficient-estimate), $\alpha_X=(Y^2/X)\sum_{p\in I}1/\log p$ with $p$ prime, and $\Delta=1-(1+\log\log 2)/\log 2$.

**Theorem.** For fixed $0<\delta<1$, uniformly for even $0<|h|\le X^{1-\delta}$,

$$
 \boxed{\begin{aligned}
 m_F(h)+m_{F,V}(h)&=2\alpha_X B(h)+O_\delta(Y^{-\Delta/2}\ell^{O_\delta(1)}),\\
 m_V(h)-m_F(h)&=O_\delta(Y^{-\Delta/2}\ell^{O_\delta(1)}).
 \end{aligned}} \tag{1}
$$

The second identity is exact with zero difference at odd shifts for large $X$. In particular the exceptional set allowed by [the earlier squared bound](EVEN_SPECTRUM.md#1-the-sequence-and-the-assertions) is empty for any fixed positive error tolerance once $X$ is sufficiently large. The squared bound remains useful for signed tests with large total variation.

These identities do not determine $m_F(h)$. For example, if the two-prime count at a given even shift were zero, (1) would give an asymptotically zero signed composite self-correlation and a prime versus composite correlation close to $2\alpha_X B(h)$. We have no contradiction to that possibility. In particular a zero-density set of exceptions in a comparison of the two weights and an exceptional **cut** for the fixed-split problem are different questions.

## 2. The critical interval

Fix $B_0>0$ and set $M=\sqrt X/Y^{B_0}$. For $M\le t\le\sqrt{2X}$ put

$$
                  T_t(n)=\sum_{\substack{d\parallel n\\M<d\le t}} f(d).
$$

For every integer $0<|h|\le X$ we claim, uniformly in $t$,

$$
 \begin{aligned}
  \frac1X\sum_{n\in I} T_t(n)^2&\ll_{B_0} \ell^{O_{B_0}(1)}, \tag{2}\\
  \frac YX\sum_{\substack{p\in I\\p+h\in I}} T_t(p+h)^2
                  &\ll_{B_0} \ell^{O_{B_0}(1)}, \tag{3}\\
  \frac YX\sum_{\substack{p\in I\\p+h\in I}} |T_t(p+h)|
                  &\ll_{B_0} Y^{-\Delta/2}\ell^{O_{B_0}(1)}. \tag{4}
 \end{aligned}
$$

All $p$ sums here and below are over primes. The last estimate follows from (3) and Cauchy–Schwarz since $T_t(p+h)\ne0$ requires a divisor counted by [the support estimate](SHIFTED_SUPPORT.md#1-a-moving-shift), with exponent $-\Delta$. In (3) the square is taken **after** summing with signs. A bound of this size for the unsigned square has not been used.

## 3. Ordinary mean square

For $d\parallel n$, $e\parallel n$ write $g=(d,e)$, $d=ga$, $e=gb$. Compatibility requires $g,a,b$ pairwise coprime, and then the joint condition is $gab\parallel n$, of complete density $\varphi(gab)/(gab)^2$. The sign is $f(a)f(b)$. In replacing the normalized count on $I$ by the density, the total absolute discrepancy is $\ll_{B_0}\ell^3$. Here are the details.

For $g>Y^{20}$ use the ordinary discrepancy $O(\tau(d)\tau(e))$ before normalization, from inclusion-exclusion. Summing costs

$$
       \ll \frac{t^2}{X}Y^2\sum_{g>Y^{20}}\frac{\tau(g)^2}{g^2}\ll1
$$

by $\tau(n)\ll n^{1/8}$ and the mean upper bound for $\tau$. For $g\le Y^{20}$ use the alternative $O(1+X/(gab))$ by counting multiples. The first term costs $O(t^2/X)$ after normalization. The second costs at most

$$
        \sum_{g\le Y^{20}}\frac1g
              \left(\sum_{M/g<a\le t/g}\frac1a\right)^2
                  \ll_{B_0}\ell^3 .
$$

We still need cancellation in the complete mean. It is

$$
  \sum_{g\le t}\frac{\varphi(g)}{g^2}
   \sum_{\substack{M/g<b\le t/g\\(b,g)=1}} f(b)\frac{\varphi(b)}{b^2}
   \sum_{\substack{M/g<a\le t/g\\(a,bg)=1}} f(a)\frac{\varphi(a)}{a^2}.
$$

Use [the uniform Möbius convolution estimate (3)](UNITARY_MOMENTS.md#2-two-preliminary-estimates) with $r=s=1$, $j=bg$, extra weight $\varphi(a)/a$ and exponent 5. Partial summation with $1/a$ on dyadic intervals bounds the inner sum by

$$
              \ll \ell^{O(1)}(1+\log_+(M/g))^{-4},
              \qquad \log_+ x=\max(0,\log x).
$$

The absolute $b$ sum costs $O_{B_0}(\ell)$, also when $g>M$. The sum over $g\le M$ with weight $1/g$ and the fourth power decay is bounded by grouping by the integer part of $\log(M/g)$. The remaining reciprocal sum costs $O_{B_0}(\ell)$. This proves (2).

## 4. Sieving the squared sum

For $n\in I$ with $n-h\in I$ prime, sieve out the class $h\bmod r$ for each prime $3\le r<X^{1/1000}$ with $r\nmid h$. Apply [dyadic upper Bonferroni sums](ROUGH_MOMENTS.md#2-counting-with-prescribed-divisors). Their product is nonnegative and majorizes the indicator in (3), even if we let $n$ run over the whole of $I$. It has an expansion

$$
            \sum_q c_q\mathbf1_{n\equiv h\bmod q},\qquad
  q\le X^{8/1000},\quad |c_q|\le1,\quad (q,h)=1,
$$

with squarefree odd moduli. By [the distribution estimate (1)](UNITARY_MOMENTS.md#1-a-maximal-estimate) for $T_t^2$ the sum weighted by $T_t(n)^2$ differs by $O(XY^{-5})$ from

$$
               \sum_{n\in I} T_t(n)^2
                    \sum_q \frac{c_q}{\varphi(q)}\mathbf1_{(n,q)=1}.
$$

For each fixed $n$, the inner expression is the same product of truncated inclusion-exclusion factors with independent event probabilities $1/(r-1)$ at $r\nmid n$ and zero at $r\mid n$. Each probability is at most $1/2$ and the sum over each dyadic logarithmic interval is bounded. As in the Bonferroni argument the product is at most a constant times

$$
 \prod_{\substack{3\le r<X^{1/1000}\\r\ {\rm prime},\ r\nmid nh}}
              \left(1-\frac1{r-1}\right)
               \ll \frac{\ell^{O(1)}}Y
$$

by Mertens' theorem, omitting primes of $nh$ as in [the support calculation](SHIFTED_SUPPORT.md#2-a-positive-sieve-with-two-kinds-of-residue-classes). Now use (2). This proves (3) and hence (4).

## 5. The two pair identities

Write $D_0=F+V+J_0$ as in [the reflection calculation](EVEN_SPECTRUM.md#2-a-reflection-of-the-prime-amplitude), where $J_0$ is supported on higher prime powers. On odd $n\in I$, $D_0$ is the unrestricted unitary sum with logarithmic weight in the definition of $V$. Use the even shift in (1). In $m_{F,D_0}(h)$ the part with $d>M$ has weight, for $n=p+h\in I$,

$$
                  \frac{Y}{\log n}\int_M^{\sqrt{2X}}
                              \mathbf1_{n\ge t^2}T_t(n)\frac{dt}{t}.
$$

By (4) its contribution is $\ll_{B_0}Y^{-\Delta/2}\ell^{O_{B_0}(1)}$ since the logarithmic length is $O_{B_0}(\ell)$. In particular we have not used a bound for the maximum over $t$ inside the prime sum.

For $d\le M$ replace $\log n$ and $\sqrt n$ in the weight by $\log p$ and $\sqrt p$, and remove the endpoint condition $p+h\in I$. This costs $O(X^{-\delta+o(1)})$ by [the Lipschitz and divisor bounds](UNITARY.md#3-a-decomposition-by-powerful-moduli). Expand $d\parallel p+h$ using the moduli $ad$ with $a\mid d$ and coefficients $\mu(a)$. Replace the prime count in each class by its fraction of the total among units, zero if $(h,d)>1$. To justify this with error $O(Y^{-3})$, use the following choices.

* For the actual and predicted contributions with $a>Y^{20}$, one has
  $\sum 1/(ad)\ll Y\sum_{a>Y^{20}}a^{-2}\ll Y^{-19}$ by writing $d=av$. There are $O(MY)$ pairs. Counting integers for the actual sum and using $1/\varphi(ad)\ll Y/(ad)$ for the prediction suffices even with both factors $Y$ from normalization and weight.
* For $a\le Y^{20}$ one has $ad\le\sqrt X/Y^{B_0-20}$ with at most $Y^{20}$ pairs per modulus. Apply [maximal Bombieri–Vinogradov, (3)](DILATIONS.md#2-small-conductors) with saving $Y^{-30}$, choosing $B_0$ large enough once and for all. Partial summation costs $O(Y)$ for the monotone weight $Y(\log(\sqrt p/d))_+/\log p$.

The identity $\sum_{a\mid d}\mu(a)/\varphi(ad)=1/d$ therefore gives the prediction

$$
 \frac{Y^2}{X}\sum_{p\in I}\frac1{\log p}
        \sum_{\substack{d\le M\\(d,h)=1}}
                        \frac{f(d)}d\log\frac{\sqrt p}d.
$$

We can extend the inner sum to $d\le\sqrt p$ with error $O(Y^{-3})$, by partial summation and [estimate (3)](UNITARY_MOMENTS.md#2-two-preliminary-estimates) without the extra totient weight. The extended sum equals $2B(h)+O(Y^{-3})$ by [the complete main term, (7)](UNITARY.md#4-the-complete-main-term). Thus $m_{F,D_0}(h)=2\alpha_X B(h)+O_\delta(Y^{-\Delta/2}\ell^{O_\delta(1)})$. Removing $J_0$ costs only $O(X^{-1/2+o(1)})$, by counting higher powers. This proves the first line of (1).

Finally [the integer pair calculation, (6)](EVEN_SPECTRUM.md#5-individual-shifts-and-the-signed-fourth-moment) gives $m_{D_0}(h)=4\alpha_X B(h)+O_\delta(Y^{-3})$. Expand $V=D_0-F-J_0$ in the self-correlation. The terms with a higher power are again negligible by the divisor bound. The two mixed terms use the estimate for $m_{F,D_0}$ at $h$ and $-h$. Their main terms cancel $4\alpha_X B(h)$ and give the second line of (1).
