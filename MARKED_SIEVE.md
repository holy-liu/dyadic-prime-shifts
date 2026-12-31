# A shifted sieve with exclusions on both prime factors

This is a paper argument with a [rational check](check_rectangles.py) of the constants. It supplies the starting count for [a common table of semiprimes](FACTOR_RECTANGLES.md). It uses the classical linear sieve and switching. It is independent of the spectral estimates elsewhere in this repository.

## 1. A bound at each displacement

Write $Y=\log X$, $I=[X,2X)$, $C=W/\varphi(W)$ for any fixed even squarefree $W$. Take $0<|h|\le\sqrt X$ even and a class $a\bmod W$ such that $a,a-h$ are units. We count $n\in I$ in this class with $n-h$ prime. One may restrict to $[X,2X-\sqrt X)$ throughout. Put

$$
 S_W(h)=\prod_{\ell\nmid W}\left(1-\frac1{(\ell-1)^2}\right)
         \prod_{\ell\mid h,\ \ell\nmid W}\frac{\ell-1}{\ell-2},
 \qquad U_W(h)=\frac{C^2 X}{WY^2}S_W(h).
$$

Products indexed by $\ell$ here run over primes. In particular $S_W(h)$ is bounded below by a positive absolute constant. Use either row, with all decimals exact.

| $z$ | $b$ | $H$ | budget $B$ | lower coefficient $c$ |
|---|---|---|---|---|
| $1/8$ | $7/24$ | $0.49$ | $0.01$ | $0.01$ |
| $1/6$ | $0.236$ | $0.49975$ | $0.00025$ | $0.002$ |

For each displacement and class one may choose a different set $F$ of forbidden prime factors in $[X^z,2X^{1-z}]$. Require

$$
                   \sum_{r\in F}\frac{1}{r(1-\log_X r)}\le B .
$$

Call $n$ admissible if it is prime or if

$$
 n=pq,\qquad p,q\ \text{prime},\quad X^z\le p\le X^H,\quad p<q,\quad p,q\notin F .
$$

For all sufficiently large $X$ the count with $n$ admissible is at least $c U_W(h)$, uniformly in $h,a,F$ for each fixed $W$. Both the lower and upper endpoints for the smaller factor are relevant. The statement still allows all the count to come from products.

The underlying idea comes from [Chen's switching argument as presented by Halberstam](https://www.numdam.org/item/AST_1975__24-25__281_0.pdf). For the inputs see [Ford, Theorem LS](https://ford126.web.illinois.edu/Sieve_methods_notes_part6.pdf#page=1), [Tao, Theorems 16 and 17](https://terrytao.wordpress.com/2015/01/10/254a-notes-3-the-large-sieve-and-the-bombieri-vinogradov-theorem/) and [the linear sieve and Chen's theorem](https://terrytao.wordpress.com/2015/01/29/254a-supplement-5-the-linear-sieve-and-chens-theorem-optional/). The uniform moving displacement, deletions and window are specified here to avoid extrapolating from a fixed gap.

## 2. Forward sieve

Sieve $n$ in the starting sequence $n-h$ prime on the indicated progression. Its size has main term $X/(\varphi(W)Y)$ up to relative $o(1)$. In the distribution estimates use the logarithmic integral over the translated interval in place of $X/Y$. The local density for divisibility by $\ell\nmid Wh$ is $1/(\ell-1)$. All prime factors of $Wh$ are already excluded from $n$ since $n-h>|h|$ for large $X$. Mertens' formula gives

$$
 \prod_{\ell<t,\ \ell\nmid Wh}\left(1-\frac1{\ell-1}\right)
     =(1+o(1))\frac{e^{-\gamma} C S_W(h)}{\log t}
$$

for the fixed positive powers $t$ used below. The factors of $h$ above $t$ cost $O(Y/t)$. Deleting local factors can only decrease the inverse products in the dimension-one sieve condition. The leading factor follows by dividing by the ordinary Mertens product, including the primes of $W$.

Keep integers free of prime factors below $X^z$. Write $S$ for their count and $S_r$ for the count with the additional condition $r\mid n$. Give each survivor weight one minus half the number of its distinct prime factors in $[X^z,X^b)$. At level $D=X^{1/2}/Y^A$, with $A$ sufficiently large, the linear lower sieve at $s=1/(2z)+o(1)$ and upper sieve at $s=(1/2-u)/z+o(1)$ for $u=\log_X r$ give

$$
 \frac{S-\tfrac12\sum_{X^z\le r<X^b} S_r}{U_W(h)}
 \ge f-g-o(1),\quad
 f=4\log(1/(2z)-1),\qquad
 g=2\log\frac{b(1/2-z)}{z(1/2-b)} .
$$

Indeed the lower linear sieve function is $2e^\gamma\log(s-1)/s$ for $2\le s\le4$ and the upper one is $2e^\gamma/s$ for $1\le s\le3$. The latter uses level $D/r$ and main density $1/(r-1)$. Completing the nonnegative main sum even at $r\mid h$ gives the integral $\int_z^b du/[u(1/2-u)]$ after the half penalty.

The forward errors follow by Bombieri–Vinogradov for primes, using reduced classes modulo $Wd$ or $Wrd$ and partial summation. The endpoint shifts may also be removed at total cost $O_W(\sqrt X\log X+D)$ over the moduli, up to bounded multiplicities, by counting integers in a progression. Each $rd$ has boundedly many choices of $r\ge X^z$, and $W$ is fixed. A repeated prime factor above $X^z$ affects $O(X^{1-z})$ integers, negligible even with the bounded weights.

## 3. The switched terms

Only numbers with at most one factor below $X^b$ have positive weight. Among these at most four factors can occur since $z+4b>1$. For triples and quadruples order the logarithms of the primes increasingly. With smallest coordinate $u$, set $v_0(u)=\max(u,b)$ and $w(u)=1/2$ for $u<b$, $1$ otherwise. The two masses in units of $X/Y$ before imposing primality of $n-h$ and the class are

$$
 \begin{aligned}
 T&=\int_z^{1/3}\frac{w(u)}{u(1-u)}
                  \log\frac{1-u-v_0(u)}{v_0(u)}\,du,\\
 Q&=\int_z^{1/4}\frac{w(u)}{u}
       \int_{v_0(u)}^{(1-u)/3}
       \frac{\log((1-u-2v)/v)}{v(1-u-v)}\,dv\,du .
 \end{aligned}
$$

Empty inner ranges count as zero. Here $Q=0$ in the first row since $z+3b=1$ and $4b>1$, with boundary points having zero limiting measure. In the second row both inner ranges extend from the displayed lower endpoints. To get the formulas, sum the last prime by the prime number theorem and each earlier one with measure $dt/t$ in its exponent. For example after fixing $u,v$ in the quadruple, the third exponent ranges from $v$ to $(1-u-v)/2$ with integrand $1/[t(1-u-v-t)]$. All exponents are bounded below by $z$. One can first omit a fixed small neighborhood of equality in the ordering of the last two primes. The crude bound $O_z(X/(mY))$ for the last prime with earlier product $m$ and Mertens' formula make the limiting cost tend to zero with the neighborhood width.

For any of these nonnegative weighted sets of products of total size $(J+o(1))X/Y$, the upper bound after fixing $a\bmod W$ and sieving $n-h$ for primality is

$$
                          (4J+o(1))\,U_W(h).                   \tag{1}
$$

Here and below the error is absolute inside the coefficient, even when $J$ varies. We give the details also for the sets used in the deletions.

* Split the ordered prime variables into multiplicative intervals of ratio $1+Y^{-12}$, with extra endpoints at the fixed thresholds. Use boxes inside the interval and ordering constraints. The two endpoint strips for the product have total length $O(XY^{-12})$. Omitting them costs $o(X/Y^2)$ even before sieving. Ties of two factors in a common small interval also cost $o(X/Y^2)$. To see this, a pair $r,s$ within relative distance $O(Y^{-12})$ has total reciprocal sum $O(Y^{-11}+Y X^{-z})$ by counting integers, and each product divides at most $2X/(rs)$ integers. Thus the box decomposition incurs negligible error. There are only a fixed power of $Y$ boxes.
* In each box isolate one unrestricted prime variable and group the other variables into one product. Its coefficients are bounded by a fixed factorial. The unrestricted prime interval satisfies the Siegel–Walfisz hypothesis of the convolution theorem by subtraction at its endpoints, with the scale taken to be the upper endpoint. Removing primes dividing an additional integer of size $O(X)$ costs $O(Y)$, and for larger than polylogarithmic moduli the trivial progression bound suffices with the log power chosen for the required accuracy. Both convolution lengths are at least a fixed power of $X$ and their product is $O(X)$. The general Bombieri–Vinogradov theorem for convolutions gives a total absolute error $O(XY^{-A'})$ summed over $Wd$ for $d\le D$, taking $A$ large enough for any required $A'$ and the box count. The error is uniform in the reduced classes. In the main terms one may replace counts coprime to $Wd$ by the full counts. Each prime factor $\ell$ is at least $X^z$ and $\sum_{d\le D,\ \ell\mid d}1/\varphi(d)\ll Y^2/\ell$.
* Take squarefree $d$ coprime to $Wh$ and use the class $n\equiv h\bmod d$ together with $n\equiv a\bmod W$. The local density is again $1/(\ell-1)$. Omitting the sieve primes dividing $h$ is allowed for this upper bound. The linear upper sieve on $n-h$ at threshold $X^{1/4}$ and level $D$ gives (1), with initial main size $(J+o(1))X/(\varphi(W)Y)$. The prime $n-h$ itself lies above the threshold.

## 4. Removing the balanced end and marked factors

The cost of discarding all semiprimes with smaller factor above $X^H$ is at most

$$
           \left(4\int_H^{1/2}\frac{du}{u(1-u)}+o(1)\right)U_W(h)
           =\big(4\log((1-H)/H)+o(1)\big)U_W(h)
$$

by (1). For the arbitrary exclusions sum over the marked prime $r\in F$ and an unrestricted prime $s$ with $rs\in I$. No ordering is needed, since double counting here increases the upper bound. By the prime number theorem the total mass in units of $X/Y$ is at most $B+o(1)$ uniformly. In fact $X/r\ge X^z/2$ and the prime count on $[X/r,2X/r)$ is $(1+o(1))X/(r\log(X/r))$. In the box proof the marked variable can have an arbitrary indicator. Use the **other** prime for the Siegel–Walfisz input. If the free prime falls slightly below $X^z$, the same estimates hold with $X^z/2$.

Consequently a lower coefficient before the vanishing errors is

$$
                   f-g-4(T+Q)-4\log((1-H)/H)-4B .              \tag{2}
$$

The [integer calculation](check_rectangles.py) gives lower bounds $0.013926$ and $0.002792$ in row order. It uses left sums on each side of $b$. For $T$ the numerator decreases and $u(1-u)$ increases. For $Q$ the integrand including $1/u$ decreases in each variable since the logarithm decreases and $u(1-u-v)$ and $v(1-u-v)$ increase in the relevant variables. The inner domains shrink as $u$ grows. The log bounds sum 18 terms of the series for $2\operatorname{atanh}((a-b)/(a+b))$ for $\log(a/b)$ with outward integer rounding and a geometric bound for the remainder. The positive slack in (2) gives the stated coefficients after all asymptotic errors.

The [parity example](MARKED_PARITY.md) explains why even very accurate separate divisor averages leave a gap here.
