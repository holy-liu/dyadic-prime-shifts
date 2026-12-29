# Uniform even moments on sums of a bounded number of signed powers

The estimate here lets us apply [a sum of individual squared errors](PRIME_RESTRICTION.md) to **matrices** on the dyadic frequencies. Counting pairs of indices in the matrix separately can lose too much at frequencies with many representations. We use the $L^4$ norm of the corresponding trigonometric polynomial. The underlying argument is a binary martingale estimate.

## 1. Statement

Write $\Gamma_v$ for the set of integers that are a sum of **at most** $v$ signed powers of two with nonnegative exponents. Include zero and allow repetitions. All coefficient sequences are finitely supported, with equal frequencies combined. On the circle use Haar probability measure and $e(x)=\exp(2\pi i x)$. For integers $v\ge0$ and $m\ge1$,
$$
  \boxed{\displaystyle
    \left\|\sum_{h\in\Gamma_v} b_h e(h\xi)\right\|_{2m}
          \le(4m-2)^{v/2}\left(\sum_h|b_h|^2\right)^{1/2}.}          \tag{1}
$$
The same bound holds with a common integer translation of the support. In particular every array $E$ on $H-H$ for a finite $H\subset\Gamma_v$ gives
$$
  \left\|\big(E(h-k)\big)_{h,k\in H}\right\|_{\rm op}
                     \le 6^v\left(\sum_{l\in H-H}|E(l)|^2\right)^{1/2}. \tag{2}
$$
Indeed in the bilinear form with unit coefficient sequences the multipliers on the circle have $L^4$ norms at most $6^{v/2}$. Apply Parseval to their product and then Cauchy–Schwarz in $l$. Neither statement requires independence of the phases.

## 2. Removing one power

Separate the constant and group nonzero frequencies by $r=\nu_2(h)$, the largest integer with $2^r\mid h$. Write $D_r$ for the polynomial at that valuation and $F$ for the sum of the constant and the groups with larger valuation. Translation by $2^{-r-1}$ leaves $F$ unchanged and changes the sign of $D_r$. Thus
$$
     \|F+D_r\|_{2m}^2
             \le \|F\|_{2m}^2+(2m-1)\|D_r\|_{2m}^2 .               \tag{3}
$$
To see this, average the two signs in $|F\pm D_r|^{2m}$. In the expansion of $(F\pm D_r)^m(\bar F\pm\bar D_r)^m$ only even total degrees $2j$ in the second argument survive. By absolute values their coefficients are bounded by $\binom{2m}{2j}$. Apply Hölder after integration. The binomial inequality
$$
   \frac{\binom{2m}{2j}}{\binom mj}
        =\prod_{i=0}^{j-1}\frac{2m-2i-1}{2j-2i-1}\le(2m-1)^j
$$
gives (3) by the binomial theorem.

In each representation cancel opposite signs at equal exponents and combine two equal terms of the same sign into one power. Each operation reduces the number of terms. At the end the least exponent is $r$ and appears only once. Split $D_r$ into two parts according to its sign, using one representation for each frequency. After modulation by $e(\mp2^r\xi)$ the corresponding supports lie in $\Gamma_{v-1}$. Inside either part distinct frequencies remain distinct. By induction, the triangle inequality and $(a+b)^2\le2(a^2+b^2)$,
$$
     \|D_r\|_{2m}^2\le
       2(4m-2)^{v-1}\sum_{\nu_2(h)=r}|b_h|^2 .
$$
The base case $v=0$ is constant. Add the groups in decreasing order of valuation using (3). This proves (1).

## 3. An arbitrary additional set

For a finite set $S$ of arbitrary integers, disjoint from $H$, suppose $E$ is defined on all differences of $H\cup S$. Write $M=\sum |E(l)|^2$ on that difference set. The rectangular matrix on $H\times S$ has squared Hilbert–Schmidt norm at most $|S|M$ by summing one column at a time. The same applies to $S\times H$ and $S\times S$. Hence the bound in (2) on the union becomes
$$
                          (6^v+3\sqrt{|S|})\sqrt M .
$$
For $M\ll(1+\log Y)/Y$ this is $o(1)$ whenever $|S|=o(Y/(1+\log Y))$. This is the range used for [the nonzero clipped coefficients](CLIPPING.md#1-notation).
