# Joint moments of logarithmic divisor weights past the square root

We study the real integer weights
$$
 L_z(n)=\sum_{d\mid n}\mu(d)(\log(z/d))_+,\qquad
 Z_c(n)=\mathbf1_I(n)(L_{X^c}(n)-L_{Q_0}(n)),\qquad
 Q_0=\exp(Y^{1/3}),
$$
where $I=[X,2X)$ and $Y=\log X$. Use the real inner product $(XY)^{-1}\sum_n u(n)v(n)$ over the integers and write $a=Y\mathbf1_{I\cap\mathbb P}$. We will separate what follows for **two divisor weights** from the statement with **one actual prime**.

## 1. Joint law

Fix any finite list of positive parameters $c<13/24$. For two entries $c,d$ we have
$$
 \begin{aligned}
  \langle a,Z_c\rangle&\to c,\qquad
  \langle Z_c,Z_d\rangle\to\min(c,d),\\
  \langle Z_c,Z_d(\cdot+h)\rangle
          &\ll_A Y^{-A}\qquad(0<|h|\le X^{2/3})
 \end{aligned}                                                       \tag{1}
$$
for every fixed $A>0$. In particular the increments on disjoint subintervals of the parameter range are orthogonal in the limit. The same off-diagonal estimate holds for an individual pair of unequal cutoffs satisfying the hypotheses of [the two-divisor theorem](DIVISOR_REGION.md#1-result).

For the [cross-band multiplier](CLIPPING.md#1-notation) $t=Y\Re(a_{\rm low}\overline{a_{\rm high}})$, write $a_{\rm low},a_{\rm high}$ for the two normalized phase sums, to keep them separate from the prime weight. For any continuous polynomially bounded function $f$,
$$
 \int_0^1 f(t)\frac{\widehat Z_c(\xi)\overline{\widehat Z_d(\xi)}}{XY}d\xi
           \longrightarrow \min(c,d)\,\mathbb E f(T),                \tag{2}
$$
where $T$ has the Laplace law of scale $b=2\log2$. The corresponding result for polynomials in both scaled band sums and their conjugates is their joint Haar limit multiplied by $\min(c,d)$.

Indeed for fixed polynomials all frequencies are $O(\sqrt X)$ and their coefficients have total absolute sum bounded by a fixed power of $Y$. Use (1) and the [Haar moment calculation](RESIDUAL.md#2-half-of-the-gaussian-law). For continuous tests pass first to positive measures from squares of real linear combinations, using moment determinacy and higher moments for the tails. In (2) the imaginary part integrates to zero by symmetry. Polarization then gives the mixed assertion.

## 2. The local factor

The two zero-shift limits in (1) follow from the prime number theorem and [the polarized calculation using Graham's estimate](WINDOW.md#3-orthogonality-at-zero). For nonzero shifts put
$$
    M_h(d,e)=\frac{\mu(d)\mu(e)\mathbf1_{(d,e)\mid h}}{[d,e]}.
$$
For complex variables with positive real part write
$$
 \sum_{d,e\ge1}\frac{M_h(d,e)}{d^z e^{z'}}
     =\frac{\sum_{i,j\ge1} b_h(i,j)i^{-z}j^{-z'}}
            {\zeta(1+z)\zeta(1+z')}.
$$
In this display $e$ in a denominator denotes the second integer variable. With $U=p^{-1-z},V=p^{-1-z'}$, the local factor for $b_h$ is
$$
    1+\frac{(p\mathbf1_{p\mid h}-1)UV}{(1-U)(1-V)} .
$$
This is the moving-displacement version of the factorization in [Pouly, Proposition 3.3](https://hexagonmath.org/pdf/2611.01206v1#page=10). At $z=z'=0$ the product is $2B(h)$ for [the complete local factor](LOW_ARCS.md#1-separating-two-ranges). It is zero for odd $h$.

For $\ell=1+\log Y$ we use the bounds
$$
 \sum |b_h(i,j)|(ij)^{1/12}\ll\exp(O(Y^{1/6})),\qquad
 \sum |b_h(i,j)|(1+\log(ij))^k\ll_k\ell^{O_k(1)}                 \tag{3}
$$
for each fixed $k\ge0$. The absolute Euler factors off $h$ multiply to a bounded number. At primes of $h$ the first estimate uses $\sum_{p\mid h}p^{-5/6}\ll Y^{1/6}$, since there are $O(Y)$ distinct factors. For the second insert $(ij)^{1/\ell}$ for large $X$. At $p\mid h$ up to $Y^2$ the logarithms of the absolute factors sum to $O(\log\ell)$ by Mertens, and the larger prime factors cost $O(1)$. Powers of the logarithm cost an additional $O_k(\ell^k)$.

By the prime number theorem for the Möbius function,
$$
      \sum_{r\le z}\frac{\mu(r)}r\log(z/r)
                  =1+O_A((\log z)^{-A})\qquad(z\ge2).
$$
This follows by partial summation and the value and derivative of $1/\zeta$ at 1. In the convolution for the main term of two weights $L_D,L_E$ with $D,E\ge Q_0$ in the allowed range, the two inner sums are of this type at $D/i,E/j$, interpreted as zero below 1. By the first bound of (3), the terms with $ij>Q_0^{1/2}$ save every power of $Y$. For the remaining terms use the last display and the second bound of (3). Therefore
$$
     \sum_{d,e} M_h(d,e)(\log(D/d))_+(\log(E/e))_+
                              =2B(h)+O_A(Y^{-A}).
$$
Apply [the power saving](DIVISOR_REGION.md#1-result) on $I\cap(I-h)$ and take the four terms in the difference defining the two $Z$ weights. The four period main terms cancel. This proves (1).

## 3. A mean square with an actual prime

Let $R=\sqrt X\exp(-\sqrt Y)$. Take a fixed partition $1/2=c_0<c_1<\cdots<c_j<13/24$, put $D_0=R$, $D_i=X^{c_i}$ for $i>0$, and define
$$
  U_i=\mathbf1_I(L_{D_i}-L_{D_{i-1}}),\quad
  \Delta_i=c_i-c_{i-1},\qquad
  A_i(h)=\frac1{2X}\sum_{n\in I}a(n)U_i(n+h).
$$
For **every** set $\mathcal H$ of nonzero shifts of absolute value $\le X^{2/3}$ and cardinality $\le Y^C$ with any fixed $C$,
$$
 \boxed{\displaystyle
   \frac4{Y^2}\sum_{i=1}^j\frac1{\Delta_i}
                  \sum_{h\in\mathcal H}|A_i(h)|^2\le1-c_j+o(1).}      \tag{4}
$$
To use (1) on differences up to $2X^{2/3}$, observe that the proof of [the two-divisor theorem](DIVISOR_REGION.md#4-the-two-ranges) allows any fixed factor in the shift bound, at cost $O(1/\log X)$ in the exponents. The proofs of (1) also apply with $R$ as the first cutoff, of limiting exponent $1/2$.

Apply Bessel's inequality to $a-Z_{c_j}$, of squared norm $1-c_j+o(1)$, against $U_i(\cdot+h)/\sqrt{\Delta_i}$. For a fixed $h$ their Gram matrix tends to the identity. Entries between distinct shifts save every logarithmic power by (1), so the entire Gram matrix differs from the identity by $o(1)$ in operator norm. The term $Z_{c_j}$ disappears from every inner product at nonzero $h$ by (1) with the same savings. This proves (4) since $\langle a,U_i(\cdot+h)\rangle=2A_i(h)/Y$.

For the cross set $\mathcal D$ in [the original problem](FULL_BLOCK.md#1-the-two-tables), $Y^2/|\mathcal D|\to2b^2$. In particular, with a single interval ending at any fixed $1/2<c<13/24$,
$$
  \limsup_X\left(\mathbb E_{h\in\mathcal D}|A_1(h)|^2\right)^{1/2}
        \le b\sqrt{\frac{(c-1/2)(1-c)}2}
        \le b\sqrt{\frac{11}{1152}}<0.135465 .                       \tag{5}
$$
This measures the change in a mixed prime and divisor count upon increasing the cutoff. The individual prime-pair count is not identified with the divisor count. In particular (1) does not assert superlogarithmic cancellation against a prime once $c$ exceeds one half.
