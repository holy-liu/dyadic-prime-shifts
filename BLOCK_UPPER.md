# An upper estimate using a complete block of clipped shifts

The columns in this test come from **one** clip at 5. In the input table of prime pairs set all the sought cross-band counts to zero. Two statistics of the resulting table suffice for an upper estimate for $N_5-0.400274 E_X$. The remaining inequality is quantitative and open.

## 1. The test

Use [the two tables](FULL_BLOCK.md#1-the-two-tables), with $f(t)=[t]_5$, $C^\circ(h)=\int e(h\xi) f(t)d\lambda$. Keep the [original admissible set](CLIPPING.md#1-notation) $S_X$ as well. Put
$$
 H_X=\int f(t)^2d\lambda,\qquad E^\circ_X=\sum_{h\in S_X}|C^\circ(h)|^2 .
$$
Here $H_X$ is a signed integral. It can also be evaluated from the clipped coefficients by the Fourier series of $f(t)$ in $\xi$, understood for example with Fejér summation at fixed $X$.

Take $W$ to be the product of primes at most $50000$, $B_W(h)$ the [finite local factor](ALL_DIFFERENCES.md#1-the-criterion), and $\beta_W$ its limiting average on $\mathcal D$. Put $b=2\log2$, $c=5/b$, $z=e^{-c}$ and
$$
 n_0=bz/4,\qquad H_0=b^2(1-(1+c)z),\qquad T_0=H_0+10 n_0 .
$$
For $h\in\mathcal D$ define a centered coefficient and its positive square sum by
$$
 D_X(h)=C^\circ(h)-\frac{5B_W(h)+T_0}{Y},\qquad
 L_X^+=\sum_{h\in\mathcal D\setminus\mathcal L_X}(D_X(h)_+)^2 .
$$
The simplest choice is $\mathcal L_X=\varnothing$. One may also discard a union of the following sets, chosen after seeing the data.

* Delete all entries in any $o(Y)$ rows and $o(Y)$ columns of the cross block, with both orientations.
* Also delete any $o(Y^{3/2}/\sqrt{1+\log Y})$ individual entries.

With $\kappa=0.400274$, both the original tail $N_5$ and the full tail $N_5^*$ satisfy the upper bound
$$
 \boxed{\displaystyle
 N_5^*-\kappa E_X\le
       \frac{Y}{5\sqrt{2KJ}}\sqrt{L_X^+}
       +\frac{H_0-H_X}{5}-\kappa E^\circ_X+0.01408676+o(1).}        \tag{1}
$$

For the requested upper bound and a positive lower limit for $P$, it would therefore suffice to prove
$$
 \boxed{\displaystyle
 \limsup_X\left(\frac{Y}{\sqrt{2KJ}}\sqrt{L_X^+}
              +H_0-H_X-2.00137E^\circ_X\right)\le0.099749.}         \tag{2}
$$
The resulting upper limit would be less than $0.0340367$. Use [the lower bound for the full tail](WINDOW_TAIL.md#1-two-margins) to get $\liminf P>0.0051267$. One may replace the square root term in (1) and (2), before the factor $1/5$ in (1), by the **signed** statistic
$$
                U_X=\frac{Y}{2KJ}\sum_{h\in\mathcal D}D_X(h).
$$
In particular (2) with that substitution is a weaker sufficient condition.

For the fixed split alone, define
$$
 \rho_0=0.4976203,\qquad
 Q_X=E^\circ_X+\left(C^\circ(0)+5\rho_0/4\right)^2 .
$$
A separate necessary condition on **any subsequence with $P\to0$** is
$$
 \boxed{\displaystyle
 \liminf (U_X-4.01912 Q_X)>3.953809,\qquad
 \liminf (L_X^+-8.2686 Q_X-4.2026 Q_X^2)>4.06715.}                \tag{3}
$$
All the quantities inside these limits use the deleted table. In (3) the uniform constant applies even after the deletions allowed above in $L_X^+$. One does not get the larger-set bound by applying an almost orthogonal Gram estimate to $2KJ$ shifts. We use [a parity property of the multiplier](FULL_BLOCK.md) and the signed first moment over that block.

## 2. What the signed statistic measures

Put $M_5=\tfrac12\int(t-5)_+\,d\omega_F$ and $H=\tfrac12\int f^2\,d\omega_F$, where $d\omega_F=2d\mu_F/Y$. The pointwise identity
$$
        t f(t)-f(t)^2=5\big((t-5)_++(-t-5)_+\big)
$$
and the constant Fourier coefficients of $t$ on $\mathcal D$ give
$$
       T:=\frac{Y}{2KJ}\sum_{\mathcal D} C(h)
        =\tfrac12\int t f(t)d\omega_F=H+5(M_5+N_5^*).               \tag{4}
$$
The factor $Y/\sqrt{2KJ}$ stays bounded, so [full block deletion](FULL_BLOCK.md#1-the-two-tables) gives
$$
      T=5\beta_W+T_0+U_X+o(1).
$$
By [the zero projection](DELETION.md#5-the-zero-coefficient) applied to the even test $f^2$, $H_X=H+o(1)$. Also $E^\circ_X=E_X+o(1)$ by the same deletion theorem and boundedness of the original energy. At zero the single projection gives
$$
             C^\circ(0)=C(0)-(T_0/b^2)P+o(1).
$$

Use $\theta_0=0.5023797$. By [the central comparison and rational arcs](WINDOW_TAIL.md#2-keeping-the-square-in-the-variance-bound),
$$
              M_5\ge\beta_W+\theta_0 n_0-o(1).                       \tag{5}
$$
Here $n_0,H_0,T_0$ are the expectations of $(t-5)_+/2$, $f(t)^2/2$, $t f(t)/2$ in the centered Laplace law of scale $b$. Inserting (5) into (4) proves
$$
         N_5^*\le (U_X+H_0-H_X)/5+(2-\theta_0)n_0+o(1).            \tag{6}
$$
The last constant is less than $0.01408676$. Notice the direction of (5). A lower estimate on the **positive** tail is needed here.

## 3. Omitting rows and sparse outliers

We show
$$
       U_X=\frac{Y}{2KJ}\sum_{h\in\mathcal D\setminus\mathcal L_X}D_X(h)+o(1)
                  \le\frac{Y}{\sqrt{2KJ}}\sqrt{L_X^+}+o(1).          \tag{7}
$$
By (1) of [full block deletion](FULL_BLOCK.md) it suffices to show the equality for $C$ in place of $C^\circ$. The deterministic centering terms are bounded by $O_W(1/Y)$ each and we remove $o(Y^2)$ of them.

On either band the Gram matrix of the characters $e(2^i\xi)$ under $\omega_F$ has bounded operator norm. The diagonal is bounded and the sum of the squares of all off-diagonal entries is $O(1)$ by [the order count](DELETION.md#2-elementary-bounds-on-the-removed-data) applied to the full exponent interval. Multiplication by $f/2$ has norm at most $5/2$. Consequently the rectangular matrix of entries $C(2^i-2^j)$ has bounded operator norm. The sum over $r$ entire rows has size $O(\sqrt{rJ})$, which is $o(Y)$ if $r=o(Y)$. The same argument applies to deleted columns on the remaining rows.

For $d$ individual entries left to remove, the Gram matrix of their characters under $\omega_F$ has maximum absolute row sum $O(1+d(1+\log Y)/Y)$ by the [two-prime upper bound](DELETION.md#2-elementary-bounds-on-the-removed-data), since the shifts are distinct. Thus their absolute coefficient sum is $O(\sqrt{d+d^2(1+\log Y)/Y})=o(Y)$ by duality. This proves the equality in (7). Drop negative summands and use Cauchy–Schwarz for the inequality. Now (6) proves (1).

## 4. If the fixed split fails

For the clipped second moment we will use the lower estimate
$$
      H\ge\theta_0 H_0+\frac2{\rho_0}(E_X+C(0)^2)-o(1).            \tag{8}
$$
Indeed on any subsequence take the further comparison $G$ of [Window Tail](WINDOW_TAIL.md#2-keeping-the-square-in-the-variance-bound). The mass of $\omega_G$ is at most $\rho_0+o(1)$ and the Gram matrix on $\{0\}\cup S_X$ has operator norm at most $\rho_0+o(1)$ by the row bound there. The clipped vector for $G$ differs by $o(1)$ in Euclidean norm from the prime vector, including zero by symmetry of the Gaussian term. Applying Bessel to $f/2$ under $\omega_G$ gives
$$
       E_X+C(0)^2\le\frac{\rho_0}4\int f^2\,d\omega_G+o(1).
$$
The comparison on $f^2$ supplies the term $\theta_0 H_0$ in (8). This proof never divides by the actual mass of the residual measure.

Since $P=C(0)+M_5-N_5^*$, we can use (4), (5) and (8) together. Completing the square gives
$$
 \begin{aligned}
 5P+U_X
  &\ge 5\beta_W-\rho_0(T_0+25/8)
       +\frac2{\rho_0}\left(E_X+(C(0)+5\rho_0/4)^2\right)-o(1).
 \end{aligned}                                                       \tag{9}
$$
By [the finite local calculation](CELL_PERIOD.md), $\beta_W>1.278488746030$. The constant on the right of (9) exceeds $3.9538093$ and $2/\rho_0>4.019128$. When $P\to0$ the square bracket equals $Q_X+o(1)$. This gives the first part of (3). For the second, apply (7), square the positive lower bound and use $2KJ/Y^2\to1/(2b^2)$ and $Q_X=O(1)$. The [rational check](check_block.py) certifies the three coefficients with slack. [Lean](BlockChecks.lean) checks the finite identities and implications. It does not certify the estimates on primes or prove (2).
