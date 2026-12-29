# An oriented test for each translate

The test here keeps the residue class of **one** of the primes. Its choice matters at nonzero translations. We first prove the formulas in the original integer coordinates, with the two primes distinguished. They give a [separation by least prime factor](ESCAPE.md) and [two upper tests for the negative tail](RESCALED.md).

## 1. The oriented data

Use the [original bands](README.md#the-question), $Y=\log X$, $I=[X,2X)$, $\ell=1+\log Y$, $\mathcal D=\{\pm(2^j-2^i): i\in A,\ j\in B\}$ and $D=|\mathcal D|$. Fix a primorial $W\ge2$. Write $v=\varphi(W)$, $c=W/v$ and average over the $v$ units $r\bmod W$. Put
$$
 \begin{aligned}
 m_r(s)&=\frac{vY^2}{2X}\#\{p\equiv r\bmod W : p,p+s\in I\cap\mathbb P\},\\
 b_r(s)&=\tfrac c2\mathbf1_{(r+s,W)=1}B^{(W)}(s)\qquad(s\ne0),\\
 p_r&=D^{-1}\sum_{d\in\mathcal D}m_r(d),\qquad
 b_r=D^{-1}\sum_{d\in\mathcal D}b_r(d).
 \end{aligned}
$$
Here $B^{(W)}$ is [the local product away from $W$](BASE_CLASSES.md#1-the-class-test). At allowed nonzero displacements our $m_r(s)$ is $c/2$ times the two-argument count $m_r(0,s)$ there. The averages are $\mathbb E_r m_r(s)=m(s)$ and $\mathbb E_r b_r(s)=B(s)$ for $s\ne0$, by the [unit count](AVAILABLE.md#1-the-upper-tail). We have kept the notation for the [means $p_r,b_r$](SIFTED_BASE.md#2-keeping-the-initial-class-through-the-projection).

Use $t=(Y/D)\sum_{d\in\mathcal D}e(d\xi)$, $f(t)=[t]_5$ and $K(j)=\int_0^1 f(t)e(-j\xi)d\xi$, a real even kernel. Define the following two entries from the retained counts, with $\Lambda_X$ the [mean squared density](DENSITY_DRIFT.md#1-the-two-predictions):
$$
 \begin{aligned}
 A_r(h)&=\frac1D\sum_{\substack{d\in\mathcal D\\d-h\notin\mathcal D\cup\{0\}}}
        (m_r(d-h)-\Lambda_X b_r(d-h))
                         -\mathbf1_{h=0}\Lambda_X b_r ,\\
 C_r^\circ(h)&=\frac1Y\sum_{s\notin\mathcal D}m_r(s)K(h+s).
 \end{aligned}                                                        \tag{1}
$$
In $A_r(0)$ the sum is empty. The second line includes the diagonal. In the first line the prime at $n+h$ sets the class $r$ and the other prime is $n+d$. Thus the residual displacement is $d-h$. The plus sign in $K(h+s)$ follows from the very same convention. Averaging $C_r^\circ$ over $r$ gives [the deleted coefficient $C^\circ$](FULL_BLOCK.md#1-the-two-tables). Write $\bar A(h)=\mathbb E_r A_r(h)$. Both averages are independent of $W$ once $X>W$.

## 2. Testing an integer vector

Write $a(n)=Y\mathbf1_{I\cap\mathbb P}(n)$, with inner product $\langle u,v'\rangle=(XY)^{-1}\sum_n u(n)v'(n)$ on real vectors over all integers. This is the normalization of [Window](WINDOW.md#1-result), so $a=2F$ in [Clipping](CLIPPING.md). Write $T$ for the operator $Tu(n)=(Y/D)\sum_{d\in\mathcal D}u(n+d)$ and $f(T)$ for its Fourier multiplier $f(t)$. Define
$$
 \begin{aligned}
 Q&=\sqrt X\exp(-\sqrt Y),\qquad w(n)=Y/\log n\quad(n\in I),\\
 Z(n)&=c\,\mathbf1_{n\in I,\ (n,W)=1}w(n)
             \sum_{\substack{q\le Q\\ (q,W)=1}}\mu(q)c_q(n)/\varphi(q),\\
 g&=a-Z,\qquad g_{r,h}(n)=\mathbf1_{n+h\equiv r\bmod W}\,g(n+h).
 \end{aligned}
$$
Here $c_q$ denotes the Ramanujan sum. Define $L_h(u)_r=(v/2)\langle u,g_{r,h}\rangle$. Take $\mathcal S=S_X\cup\{0\}$ for **any** set of distinct nonzero shifts $|h|\le2\sqrt X$ with $|S_X|=o(Y/\ell)$. The norm of an array is $\|x\|_{\mathcal S}^2=\sum_{h\in\mathcal S}\mathbb E_r |x_{r,h}|^2$.

**Proposition.** Uniformly for these choices,
$$
 \boxed{\begin{aligned}
 L_h(Tg)_r&=A_r(h)+\mathbf1_{h=0}p_r+o_{\mathcal S}(1),\\
 L_h(f(T)g)_r&=C_r^\circ(h)+\mathbf1_{h=0}\gamma p_r+o_{\mathcal S}(1),\\
 \sum_{h\in\mathcal S}\mathbb E_r |L_h(u)_r|^2
                           &\le (1/8+o(1))\|u\|^2
                      \qquad\text{for all }u .
 \end{aligned}}                                                       \tag{2}
$$
Here $\gamma=T_0/b^2$, with [the Laplace constants](BLOCK_UPPER.md#1-the-test) $b=2\log2$, $n_0=b e^{-5/b}/4$, $H_0=b^2(1-(1+5/b)e^{-5/b})$, $T_0=H_0+10n_0$. The two errors tend to zero in the indicated array norm. In particular the multiplier $T-\gamma^{-1}f(T)$ **removes $p_r$ in every class**, including at displacement zero.

## 3. Correlations at one displacement

For fixed $W$, nonzero $|s|\le X^{0.51}$ and any fixed $A>0$ we have
$$
      \frac v2\langle g(\cdot+s),g_{r,0}\rangle
        =\frac1Y(m_r(s)-\Lambda_X b_r(s))+O_{A,W}(Y^{-A}),\qquad
      \|g_{r,0}\|^2=(1/2+o_W(1))/v.                                  \tag{3}
$$
For an inadmissible class at $r+s$ the left side and both terms on the right vanish. Otherwise use [the unit class projection](BASE_CLASSES.md#2-a-projection-in-a-unit-class) with the two positions $0,s$. Its proof uses only the displacement bound and the unit conditions. The smooth overlap error is $O(|s|/X)$ before multiplication by the local factor. In changing normalizations multiply its Gram entries by $1/v$ since on a unit class our vector is $c$ times its vector. The pair upper bound and the elementary bound for the product give $m_r(s)+b_r(s)\ll_W\ell$.

The Gram matrix of $\sqrt v\,g_{r,h}$ on the full array is $\tfrac12 I+o_W(1)$ in operator norm. At equal shifts use disjointness of classes. At distinct shifts the pair of classes is either incompatible or determined by one class and the displacement, so (3) applies and the off-diagonal row sums are $O_W(|S_X|\ell/Y)=o(1)$. This proves the last line of (2).

Expand $T$ and use (3). At $h=0$ the result is $p_r-\Lambda_X b_r+o(1)$. At $h\ne0$ the possible diagonal costs $O_W(Y/D)$. There are $O(Y)$ terms with $d-h\in\mathcal D$ by [the signed-power count](DELETION.md#3-counting-signed-powers) on four letters with nonzero target. Their cost is $O_W(\ell/Y)$ per shift. Squaring and summing proves the first line of (2).

## 4. Clipped terms

Split $Z=Z_l+Z_u$ at $Q_l=\exp(Y^{1/3})$, with $Z_l$ using $q\le Q_l$. We give details since even a bounded clip needs uniformity on the array.

* We have $\|Z_l\|^2\ll_W Y^{-2/3}$ by the periodic square and rounding as in (3). For either range, each individual family of translates of $a$ or a range, with or without a class restriction, has bounded Gram norm on the array. Indeed their norms are bounded and the off-diagonal correlations are $O_W(\ell/Y)$ by exactly the period and progression calculations of (3). Hence any occurrence of $Z_l$ in the clipped vector costs $o(1)$ in array norm. If it occurs in the translated position, transfer the shift to the other vector by translation invariance, leaving one fixed low vector per class, and use the same Gram bound.
* For products of $a$ and $Z_u$ in either order or two copies of $Z_u$, again restricting one position to a class, all coefficients with $0<|s|\le X^{0.51}$ save every power of $Y^{-1}$. In (3) the absolute Ramanujan tail beyond $Q_l$ has [that saving](LOW_ARCS.md#1-separating-two-ranges), unchanged on excluding factors in $W$. At zero the upper square has mass $1/(2v)+o_W(1)$ per unit class. For an odd polynomial in $t$ the clipped-vector claim with this polynomial in place of the clip follows now for all mixed terms with an upper range. Indeed its Fourier coefficients have polynomial absolute sum in $Y$, its nonzero Haar coefficients are $O(1/Y)$ by the signed-power count, and its Haar mean tends to zero by the symmetric Laplace law.
* To approximate the odd clip use odd polynomials in the limiting Laplace $L^2$ space. Place the approximation error on a fixed upper vector, reversing the shifts if necessary. Its squared norm converges to the corresponding Laplace integral times its limiting mass, by moment convergence from the preceding bounds. Use the bounded Gram norm on the other translates. This is the [shift comparison argument](RESIDUAL.md#3-the-shift-energy-at-a-different-cutoff) with finitely many fixed classes.

Consequently one may replace both $g$'s in $L_h(f(T)g)_r$ by $a$ with error $o_{\mathcal S}(1)$. This gives $Y^{-1}\sum_s m_r(s)K(h+s)$ exactly. The [deletion argument for nonzero shifts](DELETION.md#4-all-nonzero-clipped-translations) applies to each class since $0\le m_r(s)\le v\,m(s)$. In particular the fourth moment of the polynomial of removed counts stays bounded by expanding it and majorizing its nonnegative coefficients. The [zero-shift projection](DELETION.md#5-the-zero-coefficient) gives $\gamma p_r+o(1)$ for the removed contribution at zero. The projection treats both signs equally, and the coefficient norm bound follows from the same domination. No symmetry of the individual class counts is needed. This finishes (2).
