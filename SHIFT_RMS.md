# Squaring each mixed error before averaging over dyadic differences

Let $Y=\log X$, $\ell=1+\log Y$, and let $A,B$ be the [two exponent bands](README.md#the-question). Write
$$
     \mathcal D=\{\pm(2^j-2^i): i\in A,\ j\in B\},\qquad
     D=|\mathcal D|=2|A||B|\asymp Y^2 .
$$
For $1/4<c_0<6/11$ put
$$
 A_c(k)=\frac Y{2X}\sum_{\substack{p\in I\cap\mathbb P\\ p+k\in I}}
          L_{X^c}(p+k),\qquad
 \Delta(k)=\sup_{1/4\le c\le c_0}|A_c(k)-\mathfrak S(k)| \quad(k\ne0).
$$
Here $I=[X,2X)$, $L_z(n)=\sum_{d\mid n}\mu(d)(\log(z/d))_+$ and $\mathfrak S$ is the [local factor](PRIME_RESTRICTION.md#3-the-prime-and-divisor-count-separately-at-each-displacement). Recall $\mathcal R(k)=|k|/\varphi(|k|)$ for $k\ne0$.

## 1. Individual shifts

Uniformly for $|h|\le2\sqrt X$ one has
$$
 \boxed{\begin{aligned}
  \frac1D\sum_{\substack{d\in\mathcal D\\d+h\ne0}}
          \frac{\Delta(d+h)^2}{\mathcal R(d+h)}&\ll_{c_0} Y^{-1},\\
  \frac1D\sum_{\substack{d\in\mathcal D\\d+h\ne0}}
                           \Delta(d+h)^2&\ll_{c_0}\ell/Y,\\
  \frac1D\sum_{\substack{d\in\mathcal D\\d+h\ne0}}
                           \Delta(d+h)&\ll_{c_0}Y^{-1/2}.
 \end{aligned}}                                                       \tag{1}
$$
In particular $h=0$ is allowed. This gives an estimate on separate squares where [the earlier mixed formula (4)](MIXED_LAW.md#4-an-arithmetic-form-with-an-actual-prime) had a signed mean before squaring.

For each fixed $r>0$,
$$
       \frac1D\sum_{d\in\mathcal D,\ d+h\ne0}\mathcal R(d+h)^r\ll_r1.
$$
In fact the [order argument](DELETION.md#2-elementary-bounds-on-the-removed-data) works for these translates. Remove primes above $Y^2$ at bounded cost, omit 2 at bounded cost, and expand the rest with coefficients at most $C_r^{\omega(q)}/q$ at odd squarefree $q$. For fixed $i$ and sign, divisibility of $d+h$ by $q$ allows at most one class of $j$ modulo the order of 2. Thus the proportion is $O(1/\operatorname{ord}_q(2)+1/Y)$, with order one at $q=1$. The order sum converges as in the cited argument and the $1/Y$ term costs $O_r((\log Y)^{C_r}/Y)$. The omitted term $d+h=0$ is never used in the product.

Apply [the restriction estimate (3)](PRIME_RESTRICTION.md#3-the-prime-and-divisor-count-separately-at-each-displacement) on these $O(Y^2)$ distinct nonzero shifts. Its main term differs from ours by $O(\mathcal R(k)/Y)$ since $\lambda_X=1+O(1/Y)$ and $\mathfrak S(k)\ll\mathcal R(k)$. This gives the first line of (1). The uniform bound $\mathcal R(k)\ll\ell$ gives the second, and Cauchy–Schwarz with the first moment of $\mathcal R$ gives the third.

For arbitrary coefficients $|w_d|\le1$ and cutoffs $1/4\le c_d\le c_0$, we also obtain
$$
 \boxed{\displaystyle
  \frac YX\sum_{p\in I\cap\mathbb P}
     \left|\frac1D\sum_{\substack{d\in\mathcal D\\ d+h\ne0}}
       w_d\mathbf1_I(p+d+h)
        \big(L_{X^{c_d}}-L_{X^{1/4}}\big)(p+d+h)\right|^2
                                   \ll_{c_0}1/Y .}                   \tag{2}
$$
Use the [primal form (1)](PRIME_RESTRICTION.md#1-two-inequalities) for the difference of logarithmic weights and the first moment just proved. In (2) the coefficients and cutoffs are shared across the primes. The square is taken separately for each prime.

## 2. Many simultaneous translates

Let $\mathcal S$ be any set of distinct integers of absolute value at most $2\sqrt X$, of size at most $Y^M$ for fixed $M>0$. Zero is allowed. To avoid systematic drift, use
$$
    e(k)=\sup_{1/4\le c\le c_0}|A_c(k)-\lambda_X\mathfrak S(k)|,\quad
    \lambda_X=\frac YX\int_X^{2X}\frac{dx}{\log x},\quad e(0)=0.
$$
Then
$$
  \boxed{\displaystyle
    \sum_{h\in\mathcal S}\left(\frac1D\sum_{d\in\mathcal D}e(d+h)\right)^2
                              \ll_{c_0,M}\frac{\ell^3}{Y}.}          \tag{3}
$$
In particular arbitrary signs inside the mean are harmless. With $\Delta$ and the zero terms omitted the right side becomes $O_{c_0,M}(\ell^3/Y+|\mathcal S|/Y^2)$ by the uniform first moment. This tends to zero for $|\mathcal S|=o(Y^2)$.

Here are the details allowing so many translates. Write $e_1(x)=\exp(2\pi i x)$, and on the circle put
$$
   T(\xi)=\frac YD\sum_{d\in\mathcal D}e_1(d\xi),\qquad
   B_0(\xi)=\sum_{h\in\mathcal S}b_h e_1(h\xi),\qquad\sum |b_h|^2=1 .
$$
For every integer $m\ge2$ we have $\|T\|_{2m}\ll m$ with Haar probability measure. Indeed for a consecutive set $J$ of powers the real part of $\sum_{i\in J}e_1(2^i\xi)$ has exponential moment bounded by $\exp(|J|s^2/2)$ at real argument $s$. Integrate over the binary digit at the smallest index plus one, keeping later digits fixed. The corresponding term changes sign with this digit while later terms stay fixed. The conditional expectation is at most $\cosh(s)\le\exp(s^2/2)$. Repeat, and use the same proof for the imaginary part. Optimizing the exponential tail estimate and integrating yields $L^{4m}$ norm $O(\sqrt{m|J|})$ for the complex sum. Now express $T$ as $Y/(|A||B|)$ times the real part of the product of the first sum and the conjugate of the second. Hölder gives the asserted bound.

Interpolate $\|B_0\|_2=1$ with $\|B_0\|_\infty\le\sqrt{|\mathcal S|}$ and take $m=\lceil 2+\log(1+|\mathcal S|)\rceil$. Then
$$
       \|T B_0\|_2\le\|T\|_{2m}\|B_0\|_{2m/(m-1)}
             \ll m|\mathcal S|^{1/(2m)}\ll_M\ell .
$$
The coefficients of $TB_0/Y$ are $q_k=D^{-1}\sum_{d+h=k} b_h$. By Parseval their squared sum is $O_M(\ell^2/Y^2)$. On the union of the nonzero shifts $k=d+h$ we have $\sum e(k)^2\ll_{c_0,M}Y\ell$ by the restriction estimate and the uniform bound for $\mathcal R$. Cauchy–Schwarz on $\sum_k e(k)q_k$ and duality prove (3).

These estimates concern one prime and a divisor sum. In particular (2) bounds the change from a lower cutoff at almost every prime in mean square. It does not evaluate the number of second primes there. [Lean](RestrictionChecks.lean) verifies finite inequalities and [the exact checks](check_restriction.py) test the period calculation and the coefficient identities. The analytic limits and their application to primes are written arguments.
