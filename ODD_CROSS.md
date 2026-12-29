# A two-composite formula for the actual prime tail

The [two explicit sequences](ODD_FACTORS.md) below use only products of an odd number of distinct odd primes, at least three. No prime pairs or semiprimes enter their defining sums. We show that the original prime-pair statistic, the clipped nonzero coefficients and the negative tail can all be recovered from these two sequences, up to an error tending to zero. The conversion preserves the constants in the upper-bound problem. It leaves a signed correlation estimate open.

## 1. Statements

Take $1/2<\theta<6/11$ fixed and $\chi_1,\chi_2$ as in [the choice of weights](ODD_FACTORS.md#3-choosing-the-two-weights), so $\int\chi_1\chi_2=2$. Write $O_i=O_{\chi_i}$, $H_i=H_{\chi_i}$ and $a=Y\mathbf1_{I\cap\mathbb P}$, $Y=\log X$, $I=[X,2X)$. On their support $O_i$ have largest prime factor smaller than $n^\theta$.

Use
$$
    m_{ij}(h)=\frac1{2X}\sum_n O_i(n)O_j(n+h),\qquad
    m(h)=\frac1{2X}\sum_n a(n)a(n+h).
$$
For every fixed $B>0$, every set $\mathcal H$ of at most $Y^B$ distinct nonzero shifts of absolute value at most $X^{6/11}$, and all $i,j\in\{1,2\}$, we have
$$
 \boxed{\displaystyle
       \sum_{h\in\mathcal H}
           \frac{|m_{ij}(h)-m(h)|^2}{\mathcal R(h)}\ll Y ,
       \qquad \mathcal R(h)=|h|/\varphi(|h|).}                       \tag{1}
$$
Constants can depend on $B$ and the fixed choices of densities. The estimate also holds with either one of the two $O$ weights replaced by $a$. On the [cross differences](README.md#the-question) $\mathcal D=\{\pm(2^j-2^i):i\in A,\ j\in B\}$,
$$
    \mathbb E_{h\in\mathcal D}|m_{ij}(h)-m(h)|\ll Y^{-1/2},\qquad
    P=\mathbb E_{h\in\mathcal D}m_{ij}(h)+O(Y^{-1/2}).                \tag{2}
$$

For the spectral conclusions use $\widehat u(\xi)=\sum_n u(n)e(-n\xi)$ and
$$
   d\nu_\times=\frac{\Re(\widehat O_1\overline{\widehat O_2})}{XY}d\xi,
   \qquad d\nu_a=\frac{|\widehat a|^2}{XY}d\xi,\qquad
   t=\frac Y{|\mathcal D|}\sum_{h\in\mathcal D}e(h\xi),\qquad
   f=[t]_5 .
$$
Write $S_X$ for any admissible set of [nonzero shifts](CLIPPING.md#1-notation) and take
$$
 \begin{aligned}
  C_\times(h)&=\tfrac12\int e(h\xi) f\,d\nu_\times,\quad
      E_\times=\sum_{h\in S_X}|C_\times(h)|^2,\\
  N_\times&=\tfrac12\int_{5<-t<0.38605Y}(-t-5)\,d\nu_\times .
 \end{aligned}
$$
Define $N_\times^*$ by dropping the upper cutoff on $-t$. Taking $\nu_a$ instead gives $C_X(h),E_X,N_5,N_5^*$ with the original normalization. Then
$$
 \boxed{\begin{aligned}
   \sum_{h\in S_X\cup\{0\}}|C_\times(h)-C_X(h)|^2&=o(1),\\
             E_\times-E_X&=o(1),\\
             N_\times-N_5&=o(1),\qquad N_\times^*-N_5^*=o(1).
 \end{aligned}}                                                       \tag{3}
$$
For any fixed $k\ge0$, also $\int t^k\,d(\nu_\times-\nu_a)=o(1)$, even if the two moments themselves are unbounded.

In particular the problem of proving
$$
       \limsup_X(N_\times-0.400274 E_\times)\le 0.0340367              \tag{4}
$$
is **equivalent** to the corresponding prime upper bound. By [the lower comparison](SIX_MARGINS.md), (4) would imply $\liminf P>0.1132190053$. For positivity alone, a strictly positive lower limit of the composite average in (2) would suffice. Neither estimate is established here.

## 2. Separate errors

By [the smooth estimates (1)–(2)](ODD_RESTRICTION.md#1-estimates), the two $a,H_i$ cross terms in the expansion of $m_{ij}-m$ satisfy (1) individually. Use $v_p=1$ and reverse the shifts for one orientation. The $H_i,H_j$ term on the nonzero shifts is smaller than every inverse power of $Y$ even after summation. This proves (1). Cauchy–Schwarz gives (2) since $|\mathcal D|\asymp Y^2$ and the [mean of the local weight](SHIFT_RMS.md#1-individual-shifts) is bounded. Likewise at any fixed positive tolerance there are only $O(Y)$ shifts in the entire range where the error divided by $\sqrt{\mathcal R(h)}$ exceeds the tolerance, by the [subset argument](PRIME_RESTRICTION.md#3-the-prime-and-divisor-count-separately-at-each-displacement).

## 3. Why the mixed diagonal matters

Use $\langle u,v\rangle=\sum_n u(n)\overline{v(n)}/(XY)$ and $v_h(n)=v(n+h)$. On any of the shift sets $\mathcal J$ of [the dyadic matrix estimate](DYADIC_MATRIX.md#1-the-matrices), here without the restriction to unit classes, one has in operator norm
$$
 \begin{aligned}
    (\langle (H_i)_h,(H_j)_k\rangle)_{h,k\in\mathcal J}
                              &=K(\chi_i,\chi_j){\rm Id}+o(1),\\
    (\langle a_h,(H_j)_k\rangle)_{h,k\in\mathcal J}
                              &={\rm Id}+o(1).
 \end{aligned}                                                       \tag{5}
$$
The first statement follows from the pure estimates and polynomial cardinality. In the second, the squared sum of the **distinct** normalized off-diagonal entries, indexed by the difference $k-h$, is $O((1+\log Y)/Y)$ by (2) of [the smooth estimates](ODD_RESTRICTION.md#1-estimates), including the scale factor $2/Y$ before squaring. Use [the fourth moment of signed powers](SIGNED_MOMENTS.md#1-statement) and its [extra-set estimate](SIGNED_MOMENTS.md#3-an-arbitrary-additional-set), then the diagonal limit in (1) of the smooth estimates. This proves (5).

On subtracting, the difference between the translated Gram matrices for $(O_1,O_2)$ and $(a,a)$ is $(K(\chi_1,\chi_2)-2){\rm Id}+o(1)$. This is where the choice $K=2$ is used. An individual composite square would instead give a positive excess of more than 9 on the diagonal.

For every fixed polynomial $p(t)$, its frequency support lies in $\Gamma_{2\deg p}$ up to shifts of absolute value $O_p(\sqrt X)$, and its coefficients have bounded Euclidean norm by the [Haar moments](DELETION.md#3-counting-signed-powers). Take the union of this support with $S_X\cup\{0\}$ in (5). Multiplying by the coefficients and restricting the output to the latter set gives
$$
  \sum_{h\in S_X\cup\{0\}}\left|
      \int e(h\xi)p(t)\,d(\nu_\times-\nu_a)\right|^2=o(1).            \tag{6}
$$
The two orientations are averaged to obtain the real cross density. Signs of the shifts can be reversed without affecting the proof. In particular the zero coefficient gives the polynomial assertion above.

## 4. Passing through the clip

The measures $d\nu_{H_i}=|\widehat H_i|^2d\xi/(XY)$ have all their fixed $t$ moments converging to those of the centered Laplace law of scale $2\log2$ times $K(\chi_i,\chi_i)$. This follows from (5) applied to a polynomial and the constant, and the same Haar calculation. These moments determine the law by its exponential tails. Higher even moments give uniform integrability for each polynomial order.

Approximate the clipped function in squared norm of the Laplace law by a polynomial. Polynomial density follows, for instance, by the analytic Fourier transform of a hypothetical orthogonal function times the law in a strip about the real axis. For the approximation error applied to $H_i$ the norm tends to the corresponding Laplace error times $\sqrt{K(\chi_i,\chi_i)}$. In each term of $\nu_\times-\nu_a$ at least one argument is an $H_i$. Put the approximation error on that side. The other side has a bounded synthesis operator for its translates on $S_X\cup\{0\}$, by (5) for $H_j$ or by the prime-pair upper bound and $|S_X|=o(Y/(1+\log Y))$ for $a$. For the reversed orientation use the adjoint and reverse the shifts. Thus (6) passes to $f$, giving the first line of (3). The prime array has bounded norm by the same argument with $|f|\le5$, so the energy difference is $o(1)$.

The function $(-t-5)_+$ is also continuous with polynomial growth. The same proof at the zero shift gives the uncapped tail identity. To insert the cap at $0.38605Y$ in the **difference**, bound the squared norm of the discarded multiplier on each $H_i$ by
$$
       \frac1{(0.38605Y)^2}\int t^4\,d\nu_{H_i}=O(Y^{-2}).
$$
Pair with the bounded norm of the other argument by Cauchy–Schwarz. This proves (3) without a tail assumption on the signed measure. For either sign of a tail the same comparison applies.

The [truncation bounds](ODD_TAILS.md) allow the use of a limited number of prime factors. They do not justify keeping only the three-factor term.
