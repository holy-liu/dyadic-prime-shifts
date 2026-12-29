# Additional projections for the nonzero shifts

The [joint law beyond the square root](TRUNCATED_LAW.md) controls two divisor weights. With a prime on one side we do not have a corresponding law in that range. Here the extra divisor weights are used as test vectors instead. We retain their projections at the nonzero shifts and exploit their overlap with the primes at zero.

## 1. Prime and divisor data

Throughout this note $X$ is an integer tending to infinity, $I=[X,2X)$, $Y=\log X$, $\ell=1+\log Y$. Use the real inner product
$$
          \langle u,v\rangle=\frac1{XY}\sum_{n\in\mathbb Z} u(n)v(n),
          \qquad v_h(n)=v(n+h).
$$
All input vectors are zero outside $I$ before translation. Write $\widehat v(\xi)=\sum_n v(n)e(-n\xi)$ and $d\nu_v=|\widehat v|^2d\xi/(XY)$. Put $a=Y\mathbf1_{I\cap\mathbb P}$, let $T$ have the [cross multiplier](CLIPPING.md#1-notation) $t=Yu$ (with $u$ the real cross product there), and set $f(t)=[t]_5$. Thus $f(T)$ is a self-adjoint Fourier multiplier commuting with translation. Use any set $S_X$ of distinct nonzero shifts with $|h|\le2\sqrt X$ and $|S_X|=o(Y/\ell)$. Set
$$
     C(h)=\tfrac12\langle f(T)a,a_h\rangle,\qquad E_X=\sum_{h\in S_X}|C(h)|^2.
$$

Take a fixed finite partition
$$
        1/2=c_0<c_1<\dots<c_j=13/24,\qquad
        d_i=c_i-c_{i-1},\qquad d=\sum_i d_i=1/24 .
$$
Put $L_z(n)=\sum_{r\mid n}\mu(r)(\log(z/r))_+$,
$$
 \begin{aligned}
       U_i&=\mathbf1_I(L_{X^{c_i}}-L_{X^{c_{i-1}}}),&
       U&=\sum_i U_i,\\
       B_i(h)&=\tfrac12\langle f(T)a,(U_i)_h\rangle,&
       B(h)&=\sum_i B_i(h).
 \end{aligned}
$$
Here $B$ denotes a mixed coefficient, distinct from a singular series. The endpoint $13/24$ in the **definition** is literal. The proof takes that endpoint by continuity only where a norm estimate suffices.

With $\rho=1/2$ define
$$
 \boxed{\displaystyle
   \mathcal F_X=\rho\sum_{h\in S_X}
       \left(\sum_i\frac{|B_i(h)|^2}{d_i}+
                  \frac{|C(h)-B(h)|^2}{\rho-d}\right).}             \tag{1}
$$
Refining the partition increases this statistic weakly by weighted Cauchy–Schwarz. With one interval it equals
$$
          E_X+\frac{144}{11}\sum_{h\in S_X}|B(h)-C(h)/12|^2.
$$
In particular $\mathcal F_X\ge E_X$ for every $X$. The new entries $B_i$ use an actual prime at just one end.

## 2. The projection bound

Use the [half-level weight with all denominators](WINDOW.md#2-the-two-sums)
$$
 M=\mathbf1_I\sum_{Q_1<q\le Q_2}\mu(q)c_q/\varphi(q),\qquad
 Q_1=\exp(\sqrt Y),\quad Q_2=\sqrt X\exp(-\sqrt Y),\quad g=a-M ,
$$
where $c_q$ is the Ramanujan sum. Then $\|g\|^2\to\rho$, $\langle g,U\rangle\to d$. For any fixed real numbers $u,s$ and either sign,
$$
 \boxed{\displaystyle
   8\mathcal F_X\le\|((5-u)\mathrm{Id}\pm f(T))g+sU\|^2+o(1).}       \tag{2}
$$
The freedom in $s$ is important. The vector $U$ can be added to the right side without altering any of the limiting nonzero projections. Its inner product with $g$ stays positive. The [ellipse bound](ELLIPSE.md) uses both properties.

## 3. Gram matrices strictly below the endpoint

Temporarily take $1/2<c_j<13/24$ with $d=c_j-1/2$ and the same definitions otherwise. Include zero in the shift set for the Gram calculation. For any vector $v$ let $A_v$ take a sequence $(z_h)$ to $\sum_h z_h v_h$ for these shifts. We claim
$$
 \begin{aligned}
    A_g^*A_g&=\rho\,\mathrm{Id}+o(1),\\
    A_{U_i}^*A_{U_k}&=\mathbf1_{i=k}d_i\,\mathrm{Id}+o(1),\\
    A_g^*A_{U_i}&=d_i\,\mathrm{Id}+o(1)
 \end{aligned}                                                       \tag{3}
$$
in operator norm. The estimates also apply with the signs of all the shifts reversed.

For the first line use the [zero-shift calculation](WINDOW.md#3-orthogonality-at-zero), the estimates for $M$ in [Window shifts](WINDOW_SHIFTS.md#1-period-means), and the [elementary prime-pair bound](DELETION.md#2-elementary-bounds-on-the-removed-data). Each off-diagonal entry is $O(\ell/Y)$, so their row and column sums in absolute value are $o(1)$. The second line follows at once from [the joint law (1)](TRUNCATED_LAW.md#1-joint-law), since the off-diagonal entries save every logarithmic power.

For the third line, first
$$
                         A_M^* A_{U_i}=o(1).
$$
Here are details to avoid multiplying a qualitative diagonal estimate by the number of shifts. Put $Q_0=\exp(Y^{1/3})$, $V=\mathbf1_I(L_{Q_2}-L_{Q_0})$. We have $\|M-V\|=o(1)$ by [Graham's estimate and the half-level calculation](WINDOW.md#3-orthogonality-at-zero). For $V$ in place of $M$ the assertion follows from the joint law, using $Q_2$ of limiting exponent $1/2$. To see that $\|A_M-A_V\|=o(1)$ it suffices to show that the mixed $M,V$ entries at nonzero shifts save every logarithmic power. For each term $L_z$ in $V$, expand $M$ and $L_z$ into divisor sums. Rounding the number in a residue class costs $O(Q_2^2Y^{O(1)})$ in total, as in the half-level calculation. The coefficient of $c_q$ in $L_z$ has modulus at most
$$
           \sum_{r\le z,\,q\mid r}\frac{\log(z/r)}r\ll Y^2/q.
$$
Thus the complete-period term is bounded by $Y^{O(1)}\sum_{q>Q_1}\mu^2(q)|c_q(h)|/\varphi(q)^2$, which has the [required savings](WINDOW_SHIFTS.md#1-period-means). This proves the assertion and also bounds the norms of all operators used here.

It remains to pair $a$ with $U_i$. Their inner product at zero tends to $d_i$ by the prime number theorem. We give the estimate for the off-diagonal part next.

## 4. Smoothing against a prime

For $1/2\le c<13/24$ replace $\mathbf1_I L_{X^c}$ by its average at $c+z$ over $0<z<\epsilon$ against a nonnegative smooth density of integral one supported inside this interval. Take $\epsilon$ sufficiently small that every shifted exponent is still below $13/24$. Denote the resulting version of $U_i$ by $U_i^\epsilon$. By the [Gram formula for divisor weights](TRUNCATED_LAW.md#1-joint-law),
$$
       \limsup_X\|A_{U_i}-A_{U_i^\epsilon}\|\ll\sqrt\epsilon .
$$
Indeed each difference between a cutoff and its perturbation has squared norm at most $\epsilon+o(1)$ by Graham's estimate. Off-diagonal entries for the difference save every logarithmic power uniformly in the perturbation. One can apply the operator triangle inequality before integration. The superlogarithmic estimates are uniform on this compact exponent range by the proof of the two-divisor theorem and the local bounds for its main term.

The smoothed weight is $\mathbf1_I Y\sum_{r\mid n}\mu(r)\phi(\log_X r)$ with a fixed smooth $\phi$ for fixed $\epsilon$, cut off smoothly outside a neighborhood of $[0,1]$. For $0<|h|\le4\sqrt X$,
$$
        |\langle a,(U_i^\epsilon)_h\rangle|
                    \ll_\epsilon \frac{|h|}{Y\varphi(|h|)}.           \tag{4}
$$
In fact put $H_v(n)=\sum_{r\mid n}\mu(r)\exp(i v\log_X r)$. On primes in $I$, $|H_\pi(n)|\ge1$ for large $X$. Fourier inversion of $\phi$ and the [absolute two-site bound (3)](MOVING_DEFECT.md#2-compactness-uniformly-in-the-shift) now give (4). For odd shifts use the same proof of that bound with $|h|/\varphi(|h|)$ in place of the even singular factor. The proof omits 2, and the product of corrections at the odd prime factors of $h$ is at most an absolute multiple of this ratio.

For fixed $\epsilon$ the absolute row and column sums off the diagonal in (4) are $o(1)$. The operator $A_a$ has bounded norm by the prime-pair bound, so the above approximation costs $O(\sqrt\epsilon)$ in the upper limit in operator norm, also after dropping the diagonal. Letting $\epsilon$ tend to zero proves (3).

## 5. Applying the clipped multiplier

In the rest of the proof all arrays of coefficients on $S_X$ use the ordinary sum of squared absolute values. The [many-shift argument](RESIDUAL.md#3-the-shift-energy-at-a-different-cutoff) gives
$$
      \tfrac12\langle f(T)g,g_h\rangle=C(h)+o_{\ell^2}(1).
$$
Its hypotheses for $M$ follow from the first line of (3) and the half-level estimates above. We also have
$$
      \tfrac12\langle f(T)g,(U_i)_h\rangle=B_i(h)+o_{\ell^2}(1).
$$
To see the second assertion, approximate $f$ by polynomials in $L^2$ of the Laplace law of scale $2\log 2$. The error on $M$ in norm is arbitrarily small in the upper limit by its Gaussian band moments. Applying $A_{U_i}^*$ costs a bounded factor by (3). For a fixed polynomial first replace $M$ by $V$ as in §3. In fact $\|p(T)(M-V)\|=o(1)$ for a fixed polynomial $p$, by the mixed estimates in §3 applied to the finitely many degrees in $|p|^2$, with frequencies $O_p(\sqrt X)$. The zero coefficient of $|p(t)|^2$ is bounded by the Haar moment calculation and the sum of all absolute coefficients grows only polynomially in $Y$. For $\langle p(T)V,(U_i)_h\rangle$ the off-zero correlations of $V,U_i$ again have arbitrary logarithmic savings. The diagonal correlation is $o(1)$ times the array of Fourier coefficients of $p(t)$, of bounded norm by Parseval. This proves the second assertion.

Take the translates of $U_1,\ldots,U_j,g-\sum_i U_i$, only at $h\in S_X$. After division by $\sqrt{d_i}$ or $\sqrt{\rho-d}$, respectively, their joint Gram matrix is the identity up to $o(1)$ in operator norm, by (3). In the vector on the right of (2), the terms $(5-u)g+sU$ contribute $o_{\ell^2}(1)$ to the array of inner products by the zero column of (3). The clipped term contributes the arrays just computed. The resulting squared norm of the coefficient vector is $4\mathcal F_X/\rho+o(1)$. Bessel's inequality with the Gram error proves (2).

## 6. Passing to the endpoint

Keep all the interior breakpoints fixed. Approach $13/24$ from below with $c_j$. The norm of the change of $U_j$ is at most $\sqrt{13/24-c_j}+o(1)$ by Graham. In the array $B_j$ we can pass the change to the unshifted side because $f(T)$ is self-adjoint and commutes with translations. Use $A_a$ for the reversed shifts, of uniformly bounded norm, and $\|f(T)\|\le5$. This bounds the norm of the change of that array by $O(\sqrt{13/24-c_j})+o(1)$, uniformly for $S_X$. The array norms are bounded by the same argument. The denominators in (1) stay bounded away from zero. Thus both sides of (2) pass to the endpoint. The pairings with $g$ at zero pass by norm continuity. Also for any bounded continuous $\psi$,
$$
       \int\psi(t)\,d\nu_U\longrightarrow
                   \frac1{24}\mathbb E\psi(T_0),                    \tag{5}
$$
where $T_0$ has the Laplace law of scale $2\log 2$, by [the joint law](TRUNCATED_LAW.md#1-joint-law) and the same norm continuity. This argument gives no power saving or operator-norm assertion for shifted Gram matrices at the endpoint itself.
