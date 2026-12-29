# Recovering the rational contribution on the cross block

The comparison weight above the square root captures a Gaussian part of the prime spectrum. There is a second part with asymptotically zero mass. It still contributes a nonzero **vector** to the clipped Fourier coefficients over the cross block. We compute it in Euclidean norm. This will let us [use the Gram matrix on the whole block](SHIFT_MATRIX.md) and [bound the negative tail by even moments](SPARSE_TAIL.md).

## 1. Separating two ranges

Use the [two bands and the Fourier normalization](CLIPPING.md#1-notation), $t=Y\Re(a\overline d)$, $s=Y(|a|^2+|d|^2)/2$, $f(t)=[t]_5$ and $q_-(t)=(-t-5)_+$. In particular $F=(Y/2)\mathbf1_{\mathbb P\cap I}$. For real weights set
$$
 d\omega_{U,V}=\frac4{XY}\widehat U\overline{\widehat V}\,d\xi,\quad
 m_{U,V}(h)=\frac Y2\int e(h\xi)\,d\omega_{U,V},\quad
 C_{U,V}(h)=\frac12\int e(h\xi)f(t)\,d\omega_{U,V}.
$$
Use a single subscript for squares and abbreviate $m_F=m$, $C_F=C$. Write $\mathcal D$ for the [symmetric cross block](FULL_BLOCK.md#1-the-two-tables), $D=|\mathcal D|=2KJ$, $\lambda_X=Y\#(I\cap\mathbb P)/X$. For $h\ne0$ let
$$
 B(h)=\mathbf1_{2\mid h}\prod_{p>2}(1-(p-1)^{-2})
                    \prod_{p\mid h,\ p>2}\frac{p-1}{p-2},
 \qquad R(h)=m(h)-\lambda_X^2B(h),\qquad
 \beta_X=D^{-1}\sum_{h\in\mathcal D} B(h).
$$

From any sequence extract a subsequence with the [central weight](WINDOW.md#1-result) $Z=M/2$ and limiting mass $\theta>\theta_0=0.5023797$. In $M_0$ there, lower the starting point from $\exp(\sqrt Y)$ to $Q=\exp(Y^{1/3})$. Define
$$
 Z_l(n)=\frac{\mathbf1_I(n)}2\sum_{q\le Q}\frac{\mu(q)c_q(n)}{\varphi(q)},
 \quad G=F-\lambda_X Z_l-Z,\quad
 d\nu=d\omega_G+(\theta-\theta_0)d\xi,\quad \rho_0=1-\theta_0.
$$
Both Ramanujan ranges use all denominators, with $c_q$ the sum over reduced residues. The following estimates hold:
$$
 \begin{aligned}
 \|\omega_{Z_l}\|&=O(Y^{-2/3}),\quad
 \|\omega_Z\|\to\theta,\quad \nu(\mathbb T)\to\rho_0,\\
 m_G(h)&=R(h)+O_A(Y^{-A}),\\
 m_{G,Z}(h),\ m_{Z,G}(h),\ m_Z(h)&=O_A(Y^{-A})
 \qquad(0<|h|\le X^{0.51}).
 \end{aligned}                                                    \tag{1}
$$
The two mixed measures on the last line have mass $o(1)$ at frequency zero, in the sense of their integrals. They need not have small total variation.

Here are the details of the cutoff change. The added range has squared norm $O(Y^{-1/2})$ by [the diagonal sum](WINDOW.md#3-orthogonality-at-zero), so it preserves all limiting inner products. For nonzero shifts the absolute Ramanujan tail satisfies
$$
 \sum_{q>Q}\frac{\mu(q)^2 |c_q(h)|}{\varphi(q)^2}
 \ll\exp(-Y^{1/3}/8+O(Y^{1/8})).
$$
Insert $(q/Q)^{1/8}$ and use the Euler product as in [the period bound](WINDOW_SHIFTS.md#1-period-means). This gives arbitrary logarithmic savings. In mixed products of a range below $\exp(\sqrt Y)$ with any other divisor weight, rounding the two divisor expansions costs $O(X^{0.536+o(1)})$ before division by $X$, and disjoint reduced denominators give zero period mean. For the prime against the lower ranges use [maximal Bombieri–Vinogradov as in the comparison calculation](RESIDUAL.md#2-half-of-the-gaussian-law), with all moduli. The main terms for $m_{Z_l}$ and $m_{F,Z_l}$ at $h\ne0$ are $B(h)$ and $\lambda_X B(h)$ up to $O_A(Y^{-A})$, in either orientation. Indeed the full series over all denominators is $2B(h)$ and our normalization supplies a factor $1/2$. The endpoint loss $O(Y|h|/X)$ before the local factor is harmless, and the prime number theorem with logarithmic savings permits the exact $\lambda_X$. Expansion proves (1). Keeping $\lambda_X$ in $R$ matters in high moments.

## 2. Three estimates for the small denominators

We claim
$$
 \boxed{\begin{aligned}
 &\sum_{h\in\mathcal D}\left|C_{Z_l}(h)-5B(h)/Y\right|^2=o(1),\\
 &\int q_-(t)\,d\omega_{Z_l}=o(1),\qquad
                \int s\,d\omega_{Z_l}=O(1).
 \end{aligned}}                                                   \tag{2}
$$

For the first line, expand into the reduced fractions $v/q$ for squarefree $q\le Q$. The arcs of radius $X^{-3/4}$ are disjoint. With $D_I(\xi)=\sum_{n\in I}e(-n\xi)$ the squared norm of $D_I/\sqrt X$ outside its arc is $O(X^{-1/4})$ by the geometric series. There are only $X^{o(1)}$ terms, with weights at most one. The triangle inequality in $L^2$ and Cauchy–Schwarz allow us to keep just the corresponding translate on each arc and then restore its full squared norm. On the arc the tests $e(h\xi) f(t)$ for $|h|\le 2\sqrt X$, $s$ and $q_-(t)$ differ from their center values by $O(Y X^{-1/4})$ by the Lipschitz bound. Thus uniformly,
$$
 Y C_{Z_l}(h)=\frac12\sum_{q\le Q}\frac{\mu(q)^2}{\varphi(q)^2}
               \sum_{v\bmod q}^* e(hv/q) f(t(v/q))+o(1).            \tag{3}
$$
For the other two integrals in (2) the corresponding prefactor is $1/Y$ in place of $1/2$, and the phase is absent.

For fixed squarefree $q$ the two phase averages at a reduced fraction have the same nonzero limit. Write $q'$ for its odd part and $o_q=\operatorname{ord}_{q'}(2)$, taking order 1 for $q'=1$. The mean is the mean over one orbit of the powers of two modulo $q'$ at a primitive additive character. If it were zero, all its conjugates would vanish. But summing the orbit sums over primitive characters gives $o_q\mu(q')\ne0$. Thus $t(v/q)\to+\infty$ and $f=5$, $q_-=0$ eventually.

For the tail of (3), take the root mean square over $h\in\mathcal D$. Its distribution modulo $q$ has maximum atom $O(1/o_q+1/Y)$ by fixing one exponent and varying the other. Parseval on the residue classes gives the following bound for the term at $q$, for any multipliers of absolute value at most 5:
$$
 \ll \frac{\mu(q)^2}{\varphi(q)}\left(\frac q{\varphi(q)}\right)^{1/2}
               (o_q^{-1/2}+Y^{-1/2}).                              \tag{4}
$$
The order part is summable by [the count of moduli of small order](DELETION.md#2-elementary-bounds-on-the-removed-data). Indeed the weights without the order factor are at most $C^{\omega(q)}/q$ for squarefree $q$. For the other part the Euler product up to $Q$ is $O(\log Q)$ since each prime term is $1/p+O(1/p^2)$. Thus its sum after multiplying by $Y^{-1/2}$ tends to zero. Use Minkowski's inequality and compare with the multiplier 5 throughout, then apply the absolute tail bound in §1. The mean square error for $YC_{Z_l}$ is $o(1)$. Since $D=O(Y^2)$ this proves the first part of (2).

For $s/Y$ the average over reduced fractions at denominator $q$ is
$$
 \ll (q/\varphi(q))(1/o_q+1/Y).
$$
Enlarge the sum to all numerators and count equal powers in each band modulo $q$. After multiplication by $\mu(q)^2/\varphi(q)$ this has the same summability properties as (4). Since $0\le q_-(t)\le s$ and the negative test eventually vanishes at each fixed denominator, the remaining assertions follow.

## 3. A positive measure for the negative tail

Let $b=2\log2$, $n_0=b\exp(-5/b)/4$. Then
$$
 \boxed{\displaystyle N_5^*=\theta_0 n_0+\frac12\int q_-(t)d\nu+o(1),\qquad
       \frac12\int t\,d\nu=P-\lambda_X^2\beta_X+o(1).}              \tag{5}
$$
In [the comparison for continuous tests](WINDOW_TAIL.md#2-keeping-the-square-in-the-variance-bound) applied to $F$ and $F-Z$, the difference of their negative tails tends to $\theta n_0$. To remove $\lambda_X Z_l$ from $F-Z$ use (2) and Cauchy–Schwarz with weight $q_-$. In detail, $\int s\,d\omega_F=O(1)$ by expanding the two squares and using the [sieve and order bound](DELETION.md#2-elementary-bounds-on-the-removed-data) for pairs in each band. The diagonal uses $K,J\asymp Y$. The same bound for $Z$ follows from (1), so $\int q_-\,d\omega_{F-Z}=O(1)$. Finally the Haar negative tail tends to $n_0$ by the Laplace limit. This proves the first formula. The second follows from (1) with $t=(Y/D)\sum_{h\in\mathcal D}e(h\xi)$.

The small mass in (2) alone would not imply (5), since the test grows with $Y$. Both the sign at fixed denominators and the order estimate in the tail are used.
