# Grouping the two frequencies before Kuznetsov

We strengthen one range of the [moving reciprocal estimate](RECIPROCAL.md). The point is to keep the sum over the two frequencies produced by Cauchy–Schwarz inside the spectral estimate. This gains a power of their length $K$ when the short factor has size near $X^{1/4}$. The result will give [a shift range and a cutoff range both reaching exponent $6/11$](SIX_ELEVENTHS.md).

## 1. Bound

Use $\mathcal B,T,M,Q,K,H$ and $\lesssim$ as in [the first estimate](RECIPROCAL.md#1-the-two-estimates). Explicitly
$$
 \mathcal B=\sum_{\substack{l\sim T,\ m\sim M,\ q\sim Q,\ k\sim K\\(lm,q)=1}}
       \alpha_l\beta_m\gamma_q\delta_k\,e_q(Hk\overline{lm}),
 \qquad N=\frac{TM^2}Q .
$$
The coefficients have modulus at most one. In addition assume $\beta_m$ vanishes unless $(m,H)=1$. We take $H>0$ by conjugation. All lengths are between 1 and a fixed power of the large parameter $X$, as is $H$. Suppose
$$
        T\ll Q,\quad N\gg1,\quad HK\ll TMQ,\quad K\ll M^{1/2}.
$$
With $\theta=7/64$ one has
$$
 \boxed{\begin{aligned}
 \frac{|\mathcal B|^2}{(TMQK)^2}\lesssim\
     &\frac1{KM}+\frac1{TM}\\
     &+\frac{\sqrt N}{T\sqrt K}
             \left(1+\frac H{M^2}\right)^{1/4}
             \left(1+\frac{T^2}{K M^3}\right)^\theta .
 \end{aligned}}                                                       \tag{1}
$$
The proof uses two applications of Hecke multiplication in [a fourth-moment estimate](HECKE_COLUMN.md) and the Deshouillers–Iwaniec large sieve averaged over levels. In particular the coefficient sequence on the other side of Kuznetsov must be made independent of the level.

## 2. The determinant count

For $m_1,m_2\sim M$ let $s=m_1m_2$ and
$$
      A_{m_1,m_2}(u)=\#\{k_1,k_2\sim K:k_1m_2-k_2m_1=u\}.
$$
Write $d_s(u)$ for the largest divisor of $|u|$ supported on primes dividing $s$ for $u\ne0$. For $U\gg1$, $U\ll KM$,
$$
 \boxed{\displaystyle
  \sum_{m_1,m_2}\sum_{|u|\sim U} A_{m_1,m_2}(u)^2 d_s(u)^{1/2}
                       \lesssim KM U.}                               \tag{2}
$$
In fact, with $g=(m_1,m_2)$, the spacing between solutions gives $A_{m_1,m_2}(u)\ll1+Kg/M$. To sum the other copy, write $m_i=g b_i$, $u=g v$. Then $d_s(u)=g d_s(v)$. For any $d\mid d_s(v)$ put $r_g(d)=\prod_{p\mid d,\ p\nmid g}p$. Every prime of this product divides $b_1b_2$ and $v=k_1 b_2-k_2 b_1$. Therefore $r_g(d)$ divides $k_1b_2$ and $k_2b_1$. With $v$ fixed, count the first of these positive products and factor both. This costs $\lesssim KM/(g r_g(d))$. For an upper bound we may sum over all $d\mid v$ with this cost and weight $\sqrt d$, since the actual $d=d_s(v)$ is included.

There are $O(U/(gd))$ possible nonzero $v$ divisible by $d$. Also
$$
        \sum_{d\ge1}\frac1{\sqrt d\, r_g(d)}\lesssim1.
$$
Indeed away from $g$ the Euler factors are $1+O(p^{-3/2})$ and at primes dividing $g$ they are $(1-p^{-1/2})^{-1}$, with product $X^{o(1)}$. The left side of (2) is thus at most
$$
     \lesssim KM U \sum_{g\ll M}\frac{1+Kg/M}{g^{3/2}}
           \ll KM U (1+K/\sqrt M).
$$
This proves (2), including large prime powers in $d_s(u)$.

## 3. Completion and separation

As in [the first completion in the modulus](RECIPROCAL.md#3-completion-in-the-modulus), apply Cauchy–Schwarz on $l,q$, majorizing the square sum by fixed smooth weights on these variables. Now take absolute values only **after** grouping $k_1,k_2$ for each pair $m_1,m_2$. The outside factor is $O(TQ)$. Inside, the phase is $e_q(Hu\overline{ls})$ with the determinant $u$ of §2. The coefficient of $u$ is bounded by $A_{m_1,m_2}(u)$. For $u=0$ or for the zero frequency in the Poisson sum in $q$ use exactly the [two elementary bounds](RECIPROCAL.md#2-cauchyschwarz-and-common-divisors), which supply $1/(KM)$ and $1/(TM)$ in (1). These bounds permit arbitrary signs or phases of the coefficients.

For $u\ne0$ use a dyadic split $|u|\sim U$ and take signs separately. Do the same for the nonzero frequency $|n|\sim N'$ with $1\ll N'\ll X^\epsilon N$, taking $\epsilon$ arbitrarily small. As in [equation (5) of the first estimate](RECIPROCAL.md#3-completion-in-the-modulus), all longer pieces are negligible. Convert $1/l$ to $s/(sl)$, canceling the $1/s$ in front of the Poisson sum. Up to the factor $Q$ the remaining sum at each pair has the form
$$
       \sum_{u\sim U} a_u\sum_{n\sim N'}\sum_{l\ge1}
         \frac{S(Hu,\pm n;sl)}{sl}
                  F_{s}\left(\frac uU,\frac n{N'},\frac lT\right),   \tag{3}
$$
where the positive $u$ now means the absolute value, $|a_u|\le A_{m_1,m_2}(\pm u)$ with the appropriate sign, and $S$ is the classical Kloosterman sum. The functions in (3) may depend on the pair. They have fixed compact support within the positive octant and uniformly bounded derivatives of every fixed order. In fact $Hu/(sTQ)\ll1$, and derivatives in $n/N'$ and $l/T$ are handled by the uniform decay of the Poisson transform. Smooth cutoffs can be inserted equal to one on the dyadic boxes. To include 1 as the smallest integer with $n\sim N'$ one may start at $N'=1/2$.

Put $S_0=M^2$ and $\mathcal X=S_0 T/\sqrt{H U N'}$, which is bounded below up to $X^{O(\epsilon)}$ by $HK\ll TMQ$. Write the three variables of the smooth function instead as $u/U,n/N'$ and $\mathcal X\,4\pi\sqrt{H u n}/(sl)$. This change is smooth on the support since $s\asymp S_0$. Fourier inversion in the first two variables gives additive phases $e(\alpha u/U),e(\beta n/N')$, and a test of $4\pi\sqrt{H u n}/(sl)$ at scale $1/\mathcal X$. Its scaled derivatives decay faster than any fixed power in $|\alpha|+|\beta|$. We may fix $\alpha,\beta$ and estimate with those derivative bounds, integrating at the end. In particular the entire sequence on the $n$ side is now $e(\beta n/N')$ on one dyadic interval, **the same for every level**. The phase on $u$ can be absorbed into $a_u$.

## 4. The two large sieves

Use [Pascadi, Lemma B, Lemma D and Proposition E](https://arxiv.org/pdf/2404.04239#page=13) at both infinity cusps of $\Gamma_0(s)$ with identity scaling. This is the form of Kuznetsov with a test on the geometric side and no separate diagonal. The regular transforms at bounded height are $O(X^{O(\epsilon)})$, with decay $O(X^{O(\epsilon)}V^{-5/2})$ on height or weight blocks $\asymp V\ge1$, by (3.20)–(3.21) there. The exceptional transform costs at most $X^{O(\epsilon)}\max(1,\mathcal X^2)^{\theta_f}$, by (3.19). We use $\theta_f=\sqrt{1/4-\lambda_f}$ on exceptional Maass forms and zero otherwise. All bounds include the integrable decay just described.

Take
$$
       Z_2=\max(1,S_0^2/N'),\qquad Z_1=\max(1,T^2/(HU)).
$$
Since $\mathcal X^2\le Z_1 Z_2$, after Cauchy–Schwarz over pairs and spectrum we use weights $Z_i^{2\theta_f}$ in the two square sums. For the $n$ side the result at bounded height or up to height $V\ge1$ is
$$
     \sum_{m_1,m_2}\sum_f^\dagger Z_2^{2\theta_f}
        \left|\sum_{n\sim N'} e(\beta n/N')\rho_f(n)\right|^2
                                  \lesssim V^2 (S_0+N')N'.           \tag{4}
$$
Complex conjugation or a change of sign in the phase gives the same estimate. Each $s$ occurs at most $\tau(s)$ times. Use [Deshouillers–Iwaniec, as stated in Pascadi, Theorem J](https://arxiv.org/pdf/2404.04239#page=19), with level scale comparable to $S_0$, for the exceptional part and Lemma H there for the regular spectra. The coefficient conventions are those of [the column estimate](HECKE_COLUMN.md#2-spectral-conventions-and-input). For the opposite sign in (3) one can use reflection on the Maass spectrum or an orthonormal parity basis. On the continuous spectrum reflection permutes the cusps. Thus negative indices do not change a square-sum bound. We have $N'\ll X^\epsilon S_0$ by $T\ll Q$.

For the $u$ side apply [the column estimate (1)](HECKE_COLUMN.md#1-statement) separately at each pair, so no uniformity of the $a_u$ in the pair is needed. The support restriction on $m$ gives $(H,s)=1$. Using (2) and the version without the last factor when $Z_1=1$ yields
$$
 \begin{aligned}
   \sum_{m_1,m_2}\sum_f^\dagger Z_1^{2\theta_f}
           \left|\sum_{u\sim U}a_u\rho_f(Hu)\right|^2
      \lesssim\ &V^2 KM U
      \left(1+\frac{U^2}{S_0}\right)^{1/2}
      \left(1+\frac H{S_0}\right)^{1/2}
      \left(1+\frac{T^2}{US_0}\right)^{2\theta}.                     \tag{5}
 \end{aligned}
$$

The product of square roots of (4) and (5) costs $V^2$ on each regular block, absorbed by the transform decay. For the exceptional spectrum take $V=1$. The bound is nondecreasing in $U$ since $2\theta<1$. Take $U\ll KM$, $N'\ll X^\epsilon N$ and absorb the dyadic decompositions and the arbitrarily small losses. The sum of absolute values over pairs in (3) is bounded by
$$
       \lesssim M^2 K^{3/2}\sqrt N
          \left(1+\frac H{M^2}\right)^{1/4}
          \left(1+\frac{T^2}{KM^3}\right)^\theta.
$$
Restore $Q$ from Poisson and $TQ$ from Cauchy–Schwarz. This proves (1).

The final [two-cutoff argument](SIX_ELEVENTHS.md#2-the-split) arranges coprimality before splitting the longer divisor. It uses (1) only in the range $K\ll\sqrt M$. No such restriction is imposed on the other estimates.
