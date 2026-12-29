# A two-position square bound without a log-log loss

Let $X$ be a large integer, $Y=\log X$, $I=[X,2X)$. For a fixed real $\phi\in C_c^\infty(\mathbb R)$ put
$$
   W_\phi(n)=\sum_{d\mid n}\mu(d)\phi(\log_X d),\qquad
   L_z(n)=\sum_{d\mid n}\mu(d)(\log(z/d))_+ .
$$
For all $0<|k|\le X^{2/3}$ set $\mathcal R(k)=|k|/\varphi(|k|)$. We prove, uniformly for $0\le c\le1$,
$$
 \boxed{\displaystyle
   \sum_{n,n+k\in I}|W_\phi(n)|^2|L_{X^c}(n+k)|^2
                           \ll_\phi X\mathcal R(k).}                 \tag{1}
$$
It follows also for the [weight $V_c$ with small denominators removed](PROGRESSIONS.md#2-removing-low-denominators-exactly), $1/4\le c\le c_0$. Indeed apply (1) to each cutoff and use (3) there for the correction, bounding $|W_\phi|\ll_\phi\tau$ and using Cauchy–Schwarz and the fourth divisor moment.

If $\phi(0)=1$ with support in $(-1,1)$ then $W_\phi$ equals one on all primes in $I$. The smooth factor is important in the proof. The unsmoothed logarithmic weight has a corner in the divisor coordinate. We keep two separate frequencies at this position instead of taking the norm inside both Fourier integrals.

## 1. Multiplicative upper bound

We use [Henriot's uniform upper bound, New Theorem 5 of the erratum, p. 377](https://doi.org/10.1017/S0305004114000280), with the notation of [the original paper, §§2–3](https://arxiv.org/pdf/1102.1643#page=5). We spell out the local calculation, including the condition (0.1) in the erratum.

Let $F,G$ be nonnegative multiplicative functions equal to one at 1, each with $F(p^j)=F(p)\le4$, $G(p^j)=G(p)\le4$ for $j\ge1$. Then
$$
 \begin{aligned}
  \sum_{n,n+k\in I} F(n)G(n+k)
   &\ll \frac{X}{Y^2}\mathcal R(k)
       \exp\left(\sum_{p\le X}\frac{5F(p)+G(p)}p\right).              \tag{2}
 \end{aligned}
$$
Apply the theorem to the two primitive linear polynomials $n,n+k$, and to the function $F(m)G(l)$. The degree of the product is two, the factors are distinct and the coefficient norm is $1+|k|$. Take $\alpha=\delta=1/2$ and a sufficiently small fixed growth exponent, for instance $1/2000$. The growth condition follows from $4^{\omega(m)+\omega(l)}\ll_\epsilon(ml)^\epsilon$ and the corresponding bound by $4^{\Omega(ml)}$. The constants are uniform in the functions. One may enlarge the interval to a full dyadic interval, handling an endpoint at cost $X^{o(1)}$.

The product over $2<p\le X$ has factors $1-2/p$ except $1-1/p$ at $p\mid k$. It is $O(\mathcal R(k)/Y^2)$ by Mertens, since $(p-1)/(p-2)$ divided by $p/(p-1)$ is $1+O(1/p^2)$. Extend the remaining nonnegative sum to its Euler product up to $X$. For $p\nmid k$, the positive valuations at the two positions cannot occur together, so the local sum is at most $1+(F(p)+G(p))/p$. For $p\mid k$ a positive valuation at either position requires one at both positions by (0.1). All such exact valuation events are disjoint with total density $1/p$. Their contribution is at most $F(p)G(p)/p\le4F(p)/p$. The prime 2 is harmless, also when $k$ is odd. This proves (2).

## 2. Fourier factors at the nonsmooth position

For $s\in\mathbb R$ put $H_s(n)=\prod_{p\mid n}(1-\exp(i s\log_X p))$, $h_s(p)=|1-\exp(i s\log_X p)|$. Write
$$
   B(s)=\sum_{p\le X}h_s(p)^2/p,\qquad
   J(s,t)=\sum_{p\le X}h_s(p)h_t(p)/p .
$$
The following bounds hold with absolute constants.
$$
 \begin{aligned}
 B(s)&=2\log(1+|s|)+O(1) && (|s|\le 2Y),\\
 \exp(B(s)/2)&\ll Y(1+\log(2+|s|/Y))^{C} && (|s|\ge Y),\\
 \exp J(s,t)&\ll(1+s)(1+t)(1+|s-t|)^{-1/8}
                                     && (0\le s,t\le Y).             \tag{3}
 \end{aligned}
$$
For the first estimate use the prime number theorem with partial summation. Uniformly for $|s|\le 2Y$ one has
$$
    \sum_{p\le X}\frac{\cos(s\log_X p)}p
         =\int_{\log 2}^{Y}\cos(su/Y)\frac{du}u+O(1)
         =\log Y-\log(1+|s|)+O(1).
$$
The first error is bounded since the derivative of the test in the original variable $x$ is $O(x^{-2})$. For the integral, split at $Y/|s|$ when appropriate and integrate by parts on the oscillating range. For larger $|s|$ put $\tau=|s|/Y\ge1$. Below $Z=\exp(C_1\log^2(2+\tau))$ bound the cosine sum in absolute value by $O(1+\log\log(2+\tau))$ using Mertens. Above $Z$ use the same partial summation, now with derivative $O((1+\tau)x^{-2})$. The classical error $O(x\exp(-a\sqrt{\log x}))$ for the prime number theorem makes the cost bounded for a large enough fixed $C_1$, and the integral is bounded too. This proves the second estimate even when $Z>X$.

For the last estimate write $C_s(p)=\cos(s\log_X p)$. Since $h_s+h_t\le4$ and $h_s^2-h_t^2=2(C_t-C_s)$,
$$
   J(s,t)\le\frac{B(s)+B(t)}2-
          \frac18\sum_{p\le X}\frac{(C_s(p)-C_t(p))^2}p .
$$
The cosine calculation evaluates the last sum without $1/8$ as
$$
    \log(1+|s-t|)+
       \log\frac{1+s+t}{\sqrt{(1+2s)(1+2t)}}+O(1).
$$
The second logarithm is nonnegative. This proves (3). In particular
$$
 \int_{\mathbb R^2}\frac{\exp J(s,t)}{(1+|s|)^2(1+|t|)^2}\,ds\,dt
                               \ll 1 .                              \tag{4}
$$
Here are details on the tails in this deduction. On $0\le s,t\le Y$ use the last line of (3). In a square annulus with $\max(s,t)\asymp R\ge1$ the part $|s-t|\ge R/4$ costs $O(R^{-1/8}\log(2R))$, and the rest costs $O(R^{-1/8})$ by integrating in the difference. Sum dyadically. For the other ranges, $\exp J(s,t)$ is a positive semidefinite kernel, since $J$ is a Gram kernel and each term in its exponential series is a Gram kernel of tensor powers. Hence the integral across two different ranges is bounded by the geometric mean of their two square integrals. On $s,t>Y$, use $J\le(B(s)+B(t))/2$. Its square integral with the weights in (4) is at most
$$
     \left(\int_Y^\infty\frac{Y(1+\log(2+s/Y))^C}{(1+s)^2}ds\right)^2
                O(1)=O(1).
$$
Use finite intervals first, then monotone convergence. Reflection gives (4) on the whole plane. Using only $J\le(B(s)+B(t))/2$ also in the small square would lose two logarithms.

## 3. Applying the square estimate

Choose a fixed smooth cutoff equal to one on $[0,2]$ and multiply it by $(c-u)_+$, obtaining a continuous compactly supported function $\psi_c(u)$. Its derivative has uniformly bounded variation, so $|\widehat\psi_c(s)|\ll(1+|s|)^{-2}$ in the angular convention. By Fourier inversion $L_{X^c}/Y$ on $I$ is the integral of $H_s$ against the Fourier coefficients of $\psi_c$, up to the fixed normalization. Similarly $W_\phi$ is the integral of $H_v$ with rapidly decreasing coefficients.

For fixed $v$ apply (2) with $F=|H_v|^2$ and $G=|H_s H_t|$. It gives the bound
$$
    \sum_{n,n+k\in I}|H_v(n)|^2|H_s(n+k)H_t(n+k)|
        \ll X\mathcal R(k)Y^{-2}\exp(5B(v)+J(s,t)).
$$
Now (4) bounds the two absolute Fourier integrals for the square of $L/Y$. Finally apply the norm triangle inequality to the integral at the smooth position. By (3), $\exp(5B(v)/2)$ is bounded by an absolute polynomial in $1+|v|$ uniformly in $X$, which is sufficient against $\widehat\phi$. This proves (1).

The constants in (1) are independent of $X,k,c$. The argument gives an upper bound at the diagonal. It gives no asymptotic for an individual shifted prime correlation.
