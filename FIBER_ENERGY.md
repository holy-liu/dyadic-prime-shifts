# The energy of the clipped coefficients on prime fibers

The number of [prime fibers](PRIME_FIBERS.md#1-prime-fibers) can grow as a power of $X$. The same variance bound that controls the shifts also controls the variation across these fibers, with an explicit term for the part of the signed weight outside their span.

## 1. Statement

Use the [bands and admissible shift sets](CLIPPING.md#1-notation), $t=Y\Re(a\bar d)$ and the [mixed clipped vector](RANK_PROJECTION.md#1-mixed-coefficients)
$$
 \mathbf C(J,K)=\left(\frac12\int e(h\xi)[t]_5\,d\omega_{J,K}\right)_{h\in S_X\cup\{0\}},
 \qquad d\omega_{J,K}=\frac4{XY}\widehat J\overline{\widehat K}\,d\xi .
$$
Write $\mathbf c=\mathbf C(F,F)$, $E_X=\sum_{h\in S_X}|c_h|^2$, $G=F-Z$ with $Z$ the upper Ramanujan range, and $\nu=\omega_G/\|\omega_G\|$. For fixed $0<\epsilon<1/10$ use the multipliers, weights and means of [the fiber construction](PRIME_FIBERS.md). Set
$$
 \begin{aligned}
 \alpha_d&=\frac{2}{Y}A_d V(0), &
 \mathbf U_d&=\frac{\mathbf C(F,H_d)}{w_d},&
 \rho&=1-\sum_d w_d\alpha_d^2,\\
 \mathbf e_d&=\mathbf U_d+\alpha_d\mathbf c, &
 \mathcal Q_\epsilon&=\sum_d w_d\|\mathbf e_d\|^2+
                     \frac1\rho\left\|\sum_d w_d\alpha_d\mathbf e_d\right\|^2.
 \end{aligned}                                                       \tag{1}
$$
For example if $T(n)=\int e(n\xi)[t]_5\widehat F(\xi)d\xi$, then $U_{d,h}=A_d T(h)/Y$. These are averages of a filtered **prime** count with a separate value for every $d,h$. They can have either sign.

**Theorem.** For large $X$ one has $\rho\gg_\epsilon1$ and
$$
 \boxed{\displaystyle 16E_X+8\mathcal Q_\epsilon
                 \le\operatorname{Var}_\nu([t]_5)+o_\epsilon(1).}       \tag{2}
$$
The conclusion is uniform along admissible choices, including choices made after seeing all the prime counts. With $D=4.9965$, $\kappa=0.400274$ and the [full negative tail](RESIDUAL.md#1-what-is-proved), this implies
$$
 \boxed{\displaystyle
 \liminf_X(P+N_D^*-\kappa E_X-0.200137\,\mathcal Q_\epsilon)>0.0340617.}  \tag{3}
$$
In particular there is a cost even for deviations in the zero coordinate. A simpler lower bound for the new term is
$$
 \mathcal Q_\epsilon\ge
       \sum_d w_d\left(\|\mathbf U_d\|-\tfrac54|\alpha_d|\right)_+^2-o_\epsilon(1).
                                                                        \tag{4}
$$
The improvement in (3) helps with a sufficient condition for $P>0$ in lower limit. It gives no upper bound for $N_5-\kappa E_X$.

## 2. Simultaneous Gram estimates

Use the normalized transform $\widetilde J=2\widehat J/\sqrt{XY}$, and the columns $e(-h\xi)\widetilde H_d/\sqrt{w_d}$ for all $d$ and all selected $h$, including zero. We claim that their Gram matrix is $I+o_\epsilon(1)$ in operator norm. At equal shifts this is exact by disjointness.

For $0<|l|\le4\sqrt X$ the number of $n\in\mathcal I_d$ with $n+l$ in the union of the fibers is
$$
             \ll_\epsilon N_d R(l)/Y,\qquad R(l)=|l|/\varphi(|l|).       \tag{5}
$$
Indeed write $n=dq$ and sieve $q$ and $dq+l$ at $3\le p<X^{\epsilon/1000}$. No such prime divides $d$. There are two forbidden classes unless $p\mid l$, when there is just one. The [upper sieve with two classes](SHIFTED_SUPPORT.md#2-a-positive-sieve-with-two-kinds-of-residue-classes) works at this cutoff since the length is $X/d\ge X^\epsilon$ and the total rounding cost is $O(X^{8\epsilon/1000+o(1)})$. The product is $\ll_\epsilon Y^{-2}R(l)$ by Mertens' theorem and the bounded product of the $1+O(1/p^2)$ corrections. This proves (5). It works as well with any fixed positive least-prime exponent at the second position by decreasing the cutoff.

In the off-diagonal Gram matrix use the positive vector with entries $\sqrt{w_d}$ repeated for each shift. At row $(d,h)$ the weighted row sum divided by $\sqrt{w_d}$ is a sum of the proportions in (5) over $h'\ne h$, since the other fibers are disjoint. It is $\ll_\epsilon |S_X|\ell/Y=o(1)$ with $\ell=1+\log Y$. The symmetric weighted row bound proves the claim.

Adjoin all translates of $\widetilde F$ and $\widetilde V$. Their own Gram matrix is $I+o(1)$ by [the absolute pair estimates](ABSOLUTE_PAIRS.md#1-the-result), disjointness and the prime and [even square masses](RANK_MASS.md#1-statements). For the block between the fibers at one shift and $F$ or a fixed rough truncation $W_r$ of $V$ at another, (5) gives entries $O_{\epsilon,r}(\sqrt{w_d}\,\ell/Y)$, since those weights are $O_r(Y)$ and supported on rough numbers. The Euclidean norm of this column over $d$ is $O_{\epsilon,r}(\ell/Y)$. The full block of unequal shifts therefore has norm $o_{\epsilon,r}(1)$. The translates of the error $V-W_r$ have squared synthesis norm with upper limit $O(e^{-9r/125})$ by the diagonal estimate in [the same absolute bounds](ABSOLUTE_PAIRS.md#1-the-result) and the $O(|S_X|\ell/Y)$ off-diagonal bound. Here synthesis sends a coefficient vector to the corresponding linear combination of the columns. Cauchy–Schwarz and then $r\to\infty$ give the claim for $V$ at unequal shifts. Removing equal shifts in this error block costs at most another copy of the operator norm, by restricting one block at a time.

At equal shifts $F$ is orthogonal to every fiber, and the inner products of $\widetilde V$ with the fiber columns are $\sqrt{w_d}\alpha_d$. Thus
$$
             V_\perp=V-\sum_d\alpha_d H_d
$$
is orthogonal to them at the same shift, with normalized squared norm $\rho+o(1)$. This norm stays bounded below. In fact semiprimes whose smaller factor has log coordinate in $[\epsilon/3,\epsilon/2]$ are omitted, and contribute a strictly positive limiting mass by [the simplex formula](RANK_MASS.md#2-the-limiting-integrals). Also $\sum_d w_d\alpha_d^2\le1+o(1)$ by ordinary Bessel. The change of columns is bounded, so the Gram matrix for the fibers together with all translates of $\widetilde F$ and $\widetilde V_\perp/\sqrt\rho$ is $I+o_\epsilon(1)$.

## 3. Removing the upper Ramanujan range

We have
$$
                    \sum_d\frac{\|\mathbf C(Z,H_d)\|^2}{w_d}=o_\epsilon(1).
                                                                        \tag{6}
$$
First replace the clip by a fixed polynomial in the two scaled band phases and their conjugates from [the Gaussian comparison](RESIDUAL.md#2-half-of-the-gaussian-law). For each nonzero frequency after translation, (3) of [the fiber calculation](PRIME_FIBERS.md#3-two-ramanujan-ranges) bounds the Euclidean norm over $d$ of the normalized mixed coefficients by an arbitrary negative power of $Y$. Their frequencies are $O(\sqrt X)$ with a constant depending on degree. The absolute sum of polynomial coefficients and the number of shifts cost fixed powers of $Y$.

At frequency zero the corresponding vector over $d$ has bounded norm by the equal-shift Gram calculation and $\|\omega_Z\|=1/2+o(1)$. For nonzero translations the multiplier of this vector is $O(Y^{-1/2})$ by [counting signed powers](RESIDUAL.md#3-the-shift-energy-at-a-different-cutoff), giving $o(1)$ in Euclidean norm over those translations. For the zero translation the multiplier tends to the Gaussian mean of the approximating polynomial. The desired clip has Gaussian mean zero.

Finally approximate the limiting clip in Gaussian $L^2$. The same approximation works in $L^2(\omega_Z)$ in upper limit by moment convergence. In duality against an arbitrary array of coefficients of square sum one, put the approximation error on the $Z$ side and use §2 for the whole array on the fiber side. This proves (6), without a loss proportional to the number of fibers.

## 4. The remainder of the signed weight

Let $\mathbf z$ denote $\mathbf c$ restricted to the zero coordinate, extended by zeros. The [centering calculation](RANK_CLIP.md#2-proof-by-disjoint-supports-and-centering) gives $\mathbb E_\nu[t]_5=4c_0+o(1)$ and $\mathbf C(G,V)=-\mathbf c+o(1)$. Apply the Gram bound to $\widetilde G([t]_5-\mathbb E_\nu[t]_5)/2$. Its squared norm is $\operatorname{Var}_\nu([t]_5)/8+o(1)$. Against the columns in §2 the three blocks of inner products are, up to $o_\epsilon(1)$ in joint Euclidean norm,
$$
 \mathbf c-\mathbf z,\qquad
       \left(\sqrt{w_d}(\mathbf U_d+\alpha_d\mathbf z)\right)_d,\qquad
 \frac{-\mathbf c-\sum_d w_d\alpha_d\mathbf U_d+\rho\mathbf z}{\sqrt\rho}.
$$
For the uncentered parts use (6) and the centering calculation just cited. For the centering terms use $\widetilde G=(\widetilde F-\widetilde V)/2+o(1)$ in $L^2$ and the simultaneous Gram bound. All three blocks have bounded norm.

Put $\mathbf x=\mathbf c-\mathbf z$ and $\mathbf y=\sum_d w_d\alpha_d\mathbf e_d$. The squared norm of the last two blocks is
$$
       \sum_d w_d\|\mathbf e_d-\alpha_d\mathbf x\|^2
                      +\frac{\|\mathbf y+\rho\mathbf x\|^2}{\rho}
                         =\mathcal Q_\epsilon+\|\mathbf x\|^2 .
$$
Since $\|\mathbf x\|^2=E_X$, Bessel's inequality proves (2). Using it in [the change of cutoff](RESIDUAL.md#3-the-shift-energy-at-a-different-cutoff) proves (3). Finally $16E_X\le 25-16|c_0|^2+o(1)$ follows from (2) and the squared clip bound. Hence $\|\mathbf c\|\le5/4+o(1)$. The reverse triangle inequality, $\sum w_d\alpha_d^2\ll1$ and (2) give (4).
