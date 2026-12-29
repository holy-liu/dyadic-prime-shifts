# Absolute mass of the even layers and a mixed correlation

Here we keep the absolute value **after** forming the signed unitary sum. A direct bound on each sine in its integral representation would lose too much. Instead, we single out the least block in logarithmic coordinates and integrate the square in the other coordinates.

## 1. Absolute mass

Use $H,V_{[k]},a_k$ from [the layer calculation](RANK_MASS.md). For even $k\ge2$,

$$
             \boxed{\displaystyle
             a_k\ll k^{1/4}\lambda^k,\qquad
                       \lambda=\frac{2\sqrt 2}{3}<1.}              \tag{1}
$$

Write $d\lambda_j=\prod_{i\le j} e^{-x_i}dx_i/x_i$ and $E(a)=\int_a^\infty e^{-x}dx/x$. In [the integral (3)](RANK_MASS.md#2-the-limiting-integrals) on the full orthant, distinguish the smallest $x_i=a$. Ties have zero measure. By Cauchy–Schwarz and enlargement of the integration domain for the square,

$$
 a_k\le\frac1{(k-1)!}\int_0^\infty
  e^{-a} E(a)^{(k-1)/2}
  \left(\int_{(0,\infty)^{k-1}} H(a,x)^2\,d\lambda_{k-1}(x)\right)^{1/2}
               \frac{da}{a}.
$$

Let $\theta=3/4$ and $r=(1+(t+u)^2)/(1+(t-u)^2)$. In [the sine formula (4)](RANK_MASS.md#3-the-sine-product) keep the two sine factors of the marked coordinate and integrate the other $k-1$ pairs. Use
$|\sin(at)\sin(au)|\le a^{2\theta}(tu)^\theta$
**after** this integration. The inner square integral above is bounded by

$$
  \frac{4a^{2\theta}}{\pi^2} I_k,\qquad
  I_k=\int_0^\infty\int_0^\infty
               \frac{(\log r)^{k-1}}{(tu)^{2-\theta}}\,dt\,du .
$$

The absolute bounds in the sine calculation justify Fubini for fixed $a$, with the additional sines supplying the missing powers at zero. By [the general change of variables (6)](RANK_MASS.md#4-summing-the-squares), using $e^y-v\ge e^y-1$ and the finite integral of $v^{-3/4}(1-v)^{-1/2}$,

$$
 I_k\ll\int_0^\infty y^{k-1}e^{-3y/4}(1-e^{-y})^{-7/4}\,dy
                  \ll (k-1)!\,(4/3)^k .
$$

The part through 1 is bounded uniformly by a constant times the integral of $y^{k-1-7/4}$. The rest uses the gamma integral. Also

$$
 \int_0^\infty e^{-a}a^{\theta-1}E(a)^{(k-1)/2}\,da
           \ll \Gamma((k+1)/2)(4/3)^{(k+1)/2}.
$$

For $a\le1$ put $u=\log(1/a)$ and use $E(a)\le u+1$ before translating the gamma integral by 1. For $a\ge1$ use $E(a)<1$. The constants are independent of $k$. Combining gives

$$
   a_k\ll (4/3)^k\frac{\Gamma((k+1)/2)}{\sqrt{(k-1)!}}
        \ll k^{1/4}\lambda^k
$$

by Stirling's formula. This proves (1).

Let $W_r=\sum_{2\le k\le r,\ k\ {\rm even}} V_{[k]}$, with no other cutoffs. We obtain

$$
 \lim_X\frac2X\sum_n |V(n)-W_r(n)|
        =\sum_{k>r,\ k\ {\rm even}}a_k\ll r^{1/4}\lambda^r.         \tag{2}
$$

Indeed the exchange with the infinite sum is justified by [the earlier uniform absolute bound (1)](ABSOLUTE_PAIRS.md#1-the-result). Sum that bound for a larger rank $r'$ over all $0<|h|\le X$, retaining $F(n+h)$ at the second position. The zero term vanishes by disjointness. Use $\sum_{h\le X,\ h>0}R(h)\ll X$ by expansion over squarefree divisors, and $\sum F(n)\sim X/2$. The resulting upper limit on the total absolute error at rank $r'$ goes to zero as $r'\to\infty$. This proves (2) by the fixed-layer limits.

## 2. A true prime at the second position

For $F=(Y/2)\mathbf1_{I\cap\mathbb P}$ and $m_{H,K}(h)=(2/X)\sum_n H(n)K(n+h)$,

$$
 \boxed{\begin{aligned}
  \limsup_X\sup_{0<|h|\le X}
   \frac{m_{|V_{[k]}|,F}(h)}{R(h)}&\ll k a_k,\\
  \limsup_X\sup_{0<|h|\le X}
   \frac{m_{|V-W_r|,F}(h)}{R(h)}&\ll r^{5/4}\lambda^r.
 \end{aligned}}                                                     \tag{3}
$$

All constants in (3) are absolute. The first bound is for even $k\ge2$ and the second for $r\ge2$. The second follows from the first by (1) and the same [absolute bound at a larger rank](ABSOLUTE_PAIRS.md#1-the-result), now used directly without summing over $h$. Thus (3) is a faster asymptotic truncation estimate in the mixed correlation of [the individual comparison](CRITICAL_WINDOW.md). The constants here have not been optimized.

To prove the first estimate, fix $k$ and restrict first to squarefree integers $n$ all of whose prime factors are at least $X^\epsilon$, for fixed $\epsilon>0$. The cost from $P^-(n)<X^\epsilon$ divided by $R(h)$ is $O(\epsilon^{25/2551})$ in upper limit by [the least-prime version of (1)](ABSOLUTE_PAIRS.md#1-the-result). Among the remaining integers the square exception has normalized count $O(X^{-\epsilon})$, harmless with the elementary bound $|F V_{[k]}|\ll_k Y^2$.

Keep a largest prime $p$ free and write $n=dp$, with $d$ the product of the remaining $k-1$ primes taken in order. Divide by $(k-1)!$. For $T=X/d$ we have $T\ge X^{1/k}/2$ on contributing tuples. For each fixed $d$, the number of possible primes $T\le p<2T$ with $dp+h\in I$ prime is

$$
                \ll\frac{T R(h)R(d)}{(\log T)^2}.                  \tag{4}
$$

Apply [the two-class sieve](SHIFTED_SUPPORT.md#2-a-positive-sieve-with-two-kinds-of-residue-classes) at scale $T$ to $p$ and $dp+h$. At odd primes below $T^{1/1000}$ outside $dh$ there are two distinct forbidden classes. At a prime of $dh$ retain the single condition on $p$, costing exactly $(1-1/q)^{-1}$ relative to the product density $(1-1/q)^2$ at that prime $q$. At the other odd primes the relative density is at most one. This proves (4) with an absolute constant by Mertens' estimate. For each fixed $k,\epsilon$, $R(d)=1+o(1)$ uniformly here.

Write $x_i=\log p_i/Y$ on the first $k-1$ primes and $x_k=1-\sum_{i<k}x_i$. Uniformly on the residual interval the actual normalized log coordinates differ by $O(1/Y)$, so $H$ has error $O_k(1/Y)$. Allow $x_i\le x_k+O(1/Y)$ for the largest-prime restriction. Using (4) and the reciprocal prime integrals in [the mass calculation](RANK_MASS.md#2-the-limiting-integrals), we obtain for the upper limit after division by $R(h)$ at most an absolute constant times

$$
  \frac{1}{(k-1)!}
    \int_{\substack{x\in\Sigma_k,\ x_i\ge\epsilon\\ x_i\le x_k\ (i<k)}}
               \frac{|H(x)|}{x_k}\,\frac{dx}{x_1\cdots x_k}.
$$

All replacement errors vanish for fixed $k,\epsilon$, since $x_k\ge1/k$ in the limiting domain and boundary hyperplanes have zero measure. Use $1/x_k\le k$ there. The remaining integral, including its factorial, is at most $a_k$ by symmetry and uniqueness of the largest coordinate almost everywhere. Sending $\epsilon$ down to zero proves (3).

This estimate allows the higher even layers to be deleted in a prime versus composite test with arbitrarily small absolute error in upper limit. It does not control the sign of the mixed sum over the retained layers.
