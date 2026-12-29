# The signed and squared masses on each even layer

We compute the share of the signed composite weight carried by each possible number of distinct prime factors. The square masses form a probability distribution with an explicit positive series. There is also a formula for the signed masses. Their absolute values and the masses of the absolute weights are different quantities.

For related background, [Granville, Koukoulopoulos and Maynard, *Sieve weights and their smoothings*, Theorem 1.6](https://arxiv.org/pdf/1606.06781#page=12) study the contribution of integers with many small prime factors to even moments of truncated Möbius sums. We use full prime-power blocks, a moving cutoff at the square root, and count the distinct factors of the whole integer. The computations below are direct.

## 1. Statements

Write $I=[X,2X)$, $Y=\log X$, $\omega(n)$ for the number of distinct prime factors, and $d\parallel n$ for $d\mid n$ and $(d,n/d)=1$. For even $k\ge2$ let

$$
 V_{[k]}(n)=\mathbf1_{n\in I,\ n\ {\rm odd},\ \omega(n)=k}
       \frac Y{\log n}\sum_{d\parallel n}(-1)^{\omega(d)}
                                  \left(\log\frac{\sqrt n}d\right)_+.
$$

Use zero off the indicated support. The brackets distinguish a single layer from the [occupancy weights](OCCUPANCY.md). Their sum over even $k$ is the [signed weight $V$](EVEN_SPECTRUM.md#1-the-sequence-and-the-assertions). Define

$$
 s_k=\lim_X\frac2X\sum_n V_{[k]}(n),\quad
 b_k=\lim_X\frac4{XY}\sum_n V_{[k]}(n)^2,\quad
 a_k=\lim_X\frac2X\sum_n |V_{[k]}(n)|.
$$

**Theorem.** The limits exist. For $c_m=\sum_{j=0}^{m-1}(m-j)/(2j+1)$ the formulas are

$$
 \boxed{\begin{aligned}
 s_k&=\frac{(-1)^{k/2+1}2^k}{\pi k!}
                  \int_0^{\pi/2}\frac{v^k}{\sin^2 v}\,dv,\\
 b_k&=\frac8{\pi^2}\sum_{m=1}^{\infty}\frac{c_m}{(m+1/2)^{k+1}}.
 \end{aligned}}                                                    \tag{1}
$$

In particular $s_2=2\log 2$, $b_2=4\log 2-2$, and
$\sum_{k\ {\rm even},\ k\ge2}s_k=\sum_{k\ {\rm even},\ k\ge2}b_k=1$.
The absolute moment satisfies the [separate bound](ABSOLUTE_MASS.md)

$$
                  a_k\ll k^{1/4}(2\sqrt2/3)^k .
$$

Put $\tau_r=\sum_{k>r,\ k\ {\rm even}} b_k$ for even $r\ge2$. The first term of the positive series and its geometric tail give

$$
  b_k=\frac8{\pi^2}(2/3)^{k+1}+O((2/5)^k),\qquad
  \tau_r=\frac{64}{15\pi^2}(2/3)^r+O((2/5)^r).                      \tag{2}
$$

For example $c_m\le m(1+\log m)$, so after removing $m=1$ we can bound the rest by a constant times $(2/5)^k$ using convergence at $k=2$. Also $b_{k+2}<(4/9)b_k$ for every even $k\ge2$. The total square mass $\lim_X(4/(XY))\sum V^2=1$ follows from the [uniform absolute truncation at zero displacement](ABSOLUTE_PAIRS.md#6-zero-displacement) and (1).

| $k$ | $b_k$ | $\tau_k$ |
| ---: | ---: | ---: |
| 2 | 0.7725887222 | 0.2274112778 |
| 4 | 0.1376012114 | 0.0898100663 |
| 6 | 0.0512157787 | 0.0385942876 |
| 8 | 0.0216281325 | 0.0169661551 |
| 10 | 0.0094539316 | 0.0075122235 |
| 12 | 0.0041778669 | 0.0033343566 |
| 16 | 0.0008230217 | 0.0006582180 |
| 20 | 0.0001625160 | 0.0001300077 |

Entries have absolute error below $10^{-10}$. The [rational verification](check_rank.py) uses the recurrence $c_m-c_{m-1}=\sum_{j=0}^{m-1}1/(2j+1)$ with $c_0=0$. It rounds each reciprocal down in units of $10^{-36}$, so the error in $c_m$ is at most $m(m+1)/2$ units. For $k\ge4$, the tail of the sum before $8/\pi^2$ above $M=2^{15}$ is bounded by the integral of $(1+\log t)t^{-k}$ from $M$ to infinity. The value for $k=2$ uses the separate logarithmic formula. The table refers to ordinary square mass. [Bounds on the clipped coefficients](RANK_CLIP.md) require an additional argument.

## 2. The limiting integrals

For $x_i>0$ let $s=\sum_{i=1}^k x_i$ and $x_A=\sum_{i\in A}x_i$. Put

$$
    H(x)=\sum_{A\subseteq\{1,\ldots,k\}}(-1)^{|A|}(s-2x_A)_+ .
$$

At the full blocks $p_i^{j_i}$ of $n$ use $x_i=\log(p_i^{j_i})/\log n$. Then $s=1$ and $V_{[k]}(n)=(Y/2)H(x)$ on its support. Pairing the terms with and without one coordinate gives $|H(x)|\le 2^k\min_i x_i$ by the Lipschitz bound for the positive part.

Let $\Sigma_k$ be the positive simplex of sum one, with $dx=dx_1\cdots dx_{k-1}$ and $x_k=1-\sum_{i<k}x_i$. The three limits, in the order $s_k,b_k,a_k$, are

$$
               \frac1{k!}\int_{\Sigma_k}
                         \Phi(x)\frac{dx}{x_1\cdots x_k},
                \qquad \Phi=H,\ H^2,\ |H|.                         \tag{3}
$$

We detail the limit. For fixed $\epsilon>0$ first keep only blocks at least $X^\epsilon$. A block $p^j\ge X^\epsilon$ with $j\ge2$ occurs on $O(YX^{1-\epsilon/2})$ integers by summing $1/p^j$. Thus we may work with ordered distinct primes and divide by $k!$. Hold the first $k-1$ primes fixed with product $d$. In the last interval $[X/d,2X/d)$ use the prime number theorem uniformly when $X/d\ge X^\epsilon/2$. Each log coordinate divided by $\log n$ differs by $O(1/Y)$ from its value using $Y$, and the last coordinate differs by $O(1/Y)$ from $1-\log d/Y$. The normalized count with $Y/X$ gives weight $1/(d(1-\log d/Y))$ up to a uniform relative $o(1)$ away from the cutoff. Coincidences are negligible by the square count above. The remaining reciprocal prime sums converge to the integrals $dx_i/x_i$ by partial summation. The boundary of the truncated simplex has measure zero in these variables, so a shrinking last-coordinate transition contributes $o(1)$, by enclosing it first in a fixed neighborhood. This proves (3) with the cutoffs.

If $\min x_i\le\epsilon$, all three absolute integrands before division by the coordinates are $\ll_k\sqrt\epsilon\prod_i x_i^{1/(2k)}$. This gives an integrable bound on the simplex after division. On the integers choose a largest block, of size at least $X^{1/k}$. With the others fixed of product $d$ there are $O_k(X/(dY))$ possibilities for the largest, by the prime number theorem and elementary counting of higher powers. Drop its weight $x_i^{1/(2k)}\le1$. Each remaining block costs

$$
        \sum_{p^j\le2X}\frac1{p^j}
                \left(\frac{j\log p}{Y}\right)^{1/(2k)}\ll_k1
$$

by partial summation and the convergent sum for $j\ge2$. Hence the discarded part is $O_k(\sqrt\epsilon)$ even in absolute value. This proves (3).

For later use let $d\lambda_k(x)=\prod_i e^{-x_i}dx_i/x_i$ on the full positive orthant. By homogeneity of degree $j=1,2,1$ respectively, the integral in (3) can be replaced by $\int \Phi(x)\,d\lambda_k(x)$, since the radial factor is $\int_0^\infty e^{-s}s^{j-1}\,ds=1$ in all three cases.

## 3. The sine product

Complementing a subset preserves its sign for even $k$. Replacing the positive part by half the absolute value and using
$|z|=(2/\pi)\int_0^\infty(1-\cos(tz))dt/t^2$
gives the exact identity

$$
           H(x)=\frac{(-1)^{k/2+1}2^k}{\pi}
                       \int_0^\infty\prod_i\sin(t x_i)\frac{dt}{t^2}.
                                                                    \tag{4}
$$

Indeed the constant terms cancel and the signed exponential sum factors into $\prod_i 2\mathrm i\sin(t x_i)$. The absolute-value integral follows by scaling and integration by parts, evaluating $\int_0^\infty\sin v\,dv/v=\pi/2$ by inserting $e^{-\epsilon v}$ and letting $\epsilon$ decrease to zero. The damped integral is $\arctan(1/\epsilon)$ by differentiation and the tails are uniformly $O(1/T)$ above $T$ by the alternating integral estimate.

In the first moment the one-variable integral is
$\int_0^\infty e^{-x}\sin(tx)dx/x=\arctan t$. In the second it is

$$
 K(t,u)=\int_0^\infty e^{-x}\sin(tx)\sin(ux)\,\frac{dx}{x}
        =\frac14\log\frac{1+(t+u)^2}{1+(t-u)^2}.
$$

Both follow by differentiation in a parameter. For absolute convergence with fixed $k$, the first integral with absolute values is $O(t)$ below 1 and $O(1+\log t)$ above. For the second, on $t,u\le1$ the absolute integral is $O(tu)$, on $t\le1\le u$ it is $O(t)$ and on $1\le t\le u$ it is $O(1+\log t)$. These bounds to the $k$th power are integrable with the indicated inverse-square measures for $k\ge2$. Thus Fubini applies to (4) and its square.

The substitution $v=\arctan t$ now proves the first formula of (1). Its sum over even $k$ has integrand $(1-\cos(2v))/(\pi\sin^2 v)=2/\pi$, with the series integrable absolutely term by term by the corresponding hyperbolic cosine bound. The values at $k=2$ follow directly from (3) using $H(x,1-x)=2\min(x,1-x)$.

## 4. Summing the squares

Set $r=(1+(t+u)^2)/(1+(t-u)^2)$. We have obtained

$$
           b_k=\frac1{\pi^2 k!}\int_0^\infty\int_0^\infty
                          (\log r)^k\,\frac{dt\,du}{t^2u^2}.         \tag{5}
$$

Summing over even $k\ge2$ by monotone convergence replaces the power divided by $k!$ by $\cosh(\log r)-1$. After dividing by $t^2u^2$ this equals
$8/((1+(t+u)^2)(1+(t-u)^2))$. The change $p=t+u$, $q=|t-u|$ folds the two halves onto $0<q<p$ with combined Jacobian one. The total integral divided by $\pi^2$ is
$(8/\pi^2)\cdot\tfrac12(\pi/2)^2=1$.

More generally, for $0\le\theta<1$ use the same change, then $b=1+q^2$, $1+p^2=rb$, and finally $v=1/b$, $y=\log r$. For nonnegative measurable $\Psi$ this gives

$$
 \begin{aligned}
 \int_0^\infty\int_0^\infty \Psi(\log r)
                    \frac{dt\,du}{(tu)^{2-\theta}}
  &=4^{1-\theta}\int_0^\infty \Psi(y)
          \frac{e^y}{(e^y-1)^{2-\theta}}
          \int_0^1\frac{v^{-\theta}\,dv}
                     {\sqrt{1-v}\sqrt{e^y-v}}\,dy .
 \end{aligned}                                                       \tag{6}
$$

Indeed $tu=(p^2-q^2)/4=(r-1)b/4$ and
$dp\,dq=b\,dr\,db/(4\sqrt{rb-1}\sqrt{b-1})$ in the folded region.

At $\theta=0$ the inner integral is
$\log((e^{y/2}+1)/(e^{y/2}-1))$, by substituting $\sqrt{1-v}$. Its nonnegative series is $2\sum_{j\ge0}e^{-(j+1/2)y}/(2j+1)$. Also $e^y/(e^y-1)^2=\sum_{l\ge1}l e^{-ly}$. Group the terms by $m=l+j$ and integrate $y^k e^{-(m+1/2)y}$ to obtain the second series in (1). This completes the mass computation.
