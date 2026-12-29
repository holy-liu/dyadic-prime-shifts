# Conditioning on the first integer in a prime pair

We use the same starting point for a whole family of displacements $h=\pm(2^j-2^i)$. A failure of the split forces a lower bound on prime-pair errors at differences $h-k$ in almost every unit class of the starting point. The bound is simultaneous for all sufficiently large subsets of the available displacements, even if the subsets are chosen after seeing the data. No pair count at a prescribed cross displacement enters this test.

There are two further results. A [local calculation](AVAILABLE.md) shows why most classes have enough displacements. An [aggregate test](SIFTED_BASE.md) gives a numerical bound using the variation between classes modulo 31.

## 1. The class test

Use the [original split](README.md#the-question), $Y=\log X$, $b=2\log2$, $\mathcal D=\{\pm(2^j-2^i):i\in A,\ j\in B\}$ and $D=|\mathcal D|=2K(L-K)$. Thus $Y^2/D\to2b^2$. Take a primorial $W=\prod_{p\le z}p$, $z\ge2$, write $c=W/\varphi(W)$, and let $r$ run over the units modulo $W$. Use the sets
$$
         \mathcal D_r=\{h\in\mathcal D:(r+h,W)=1\},\qquad
         \mathcal J_r=\mathcal D_r\cup\{0\}.
$$
At different $h,k\in\mathcal J_r$ put
$$
 \begin{aligned}
 m_r(h,k)&=\frac{W Y^2}{Xc^2}
       \#\{n\equiv r\bmod W:n+h,n+k\in I\cap\mathbb P\},\\
 B^{(W)}(l)&=\prod_{p\nmid W}\left(1-\frac1{(p-1)^2}\right)
                     \prod_{\substack{p\mid l\\p\nmid W}}\frac{p-1}{p-2}
                       \qquad(l\ne0),\\
 R_r(h,k)&=m_r(h,k)-\Lambda_X B^{(W)}(h-k),\qquad
          \Lambda_X=\int_1^2\left(\frac Y{Y+\log v}\right)^2dv .
 \end{aligned}
$$
Primes in $W$ are accounted for by the allowed classes. The integral is [the smooth density correction](DENSITY_DRIFT.md). The starting point $n$ need not be in $I$ and need not be prime.

For a nonempty $\mathcal H\subseteq\mathcal D_r$, let $N=|\mathcal H|$ and form
$$
 \mathcal S_{r,X}(\mathcal H)=
 \frac{Y}{cN^2}\sum_{\substack{h,k\in\mathcal H\\
                      h-k\notin\mathcal D\cup\{0\}}} R_r(h,k).
$$
The sum is ordered. It uses a subset of the shifts on four signed powers.

**Theorem.** On any sequence $X\to\infty$ with $P\to0$, fix $\epsilon>0$. The proportion of units $r$ satisfying **both** of the following conditions tends to one in the indicated order of limits:
$$
 \boxed{\begin{aligned}
   |\mathcal D_r|&\ge Y^2/c^{3/2},\\
   \mathcal S_{r,X}(\mathcal H)&\ge 2-\epsilon
      \quad\text{for every }\mathcal H\subseteq\mathcal D_r
                                \text{ of size at least }Y^2/c^{3/2}.
 \end{aligned}}                                                       \tag{1}
$$
Take a lower limit in $X$ on the sequence for each fixed $W$, then let $z\to\infty$. Equivalently the average of the retained errors, with denominator $N^2$, must exceed $(2-\epsilon)c/Y$. The coefficient of $1/Y$ becomes arbitrarily large. One may replace $c^{3/2}$ in both thresholds by $c^\alpha$ for any fixed $1<\alpha<2$.

There is also a smaller size threshold. For fixed $M>0$ and all sufficiently large fixed $z$, every unit class satisfies
$$
    \mathcal S_{r,X}(\mathcal H)\ge2-1/(2M)-\epsilon
                 \qquad (N\ge M Y^2/c^2)                            \tag{2}
$$
eventually on the sequence, whenever such a subset exists. In particular this bound survives keeping only order $1/c$ of the typical number of displacements. Both estimates are necessary conditions. We have no corresponding upper estimate.

## 2. A projection in a unit class

All errors in this section are for fixed $W$. Put $f(n)=(Y/c)\mathbf1_{I\cap\mathbb P}(n)$ and use the real inner product $(W/X)\sum_{n\equiv r\bmod W}$ on the whole integer line. A subscript $h$ means evaluation at $n+h$. Define
$$
 w(n)=Y/\log n,\quad Q=\sqrt X\exp(-\sqrt Y),\quad
 Z(n)=\mathbf1_I(n)w(n)
       \sum_{\substack{q\le Q\\(q,W)=1}}\frac{\mu(q)c_q(n)}{\varphi(q)},
 \qquad g=f-Z ,
$$
where $w$ is used only on $I$ and $c_q(n)$ is the Ramanujan sum. Then uniformly for $h,k\in\mathcal J_r$,
$$
 \frac cY\langle g_h,g_k\rangle_r
 =\begin{cases}
  1/2+o_W(1)& h=k,\\
  (c/Y) R_r(h,k)+O_{A,W}(Y^{-A})&h\ne k ,
 \end{cases}                                                          \tag{3}
$$
for arbitrary fixed $A>0$.

For clarity we give the main terms. The sum $\sum_{q\le Q,(q,W)=1}\mu(q)^2/\varphi(q)$ equals $(\log Q)/c+O_W(1)$ by the Euler product in [the projection on a class](CENTER_CELLS.md#2-a-conditional-projection). It is both the Ramanujan sum weight on primes before multiplying by $w$ and its periodic mean square in a fixed class. Thus $\langle f_h,f_h\rangle_r=(1+o_W(1))Y/c$ by the prime number theorem for fixed progressions, while both $\langle f_h,Z_h\rangle_r$ and $\langle Z_h,Z_h\rangle_r$ equal $(1+o_W(1))Y/(2c)$.

For $h\ne k$ the three products involving $Z$ have common main term $\Lambda_X B^{(W)}(h-k)$. In the square the complete-period mean before smooth weights is
$$
             \sum_{\substack{q\le Q\\(q,W)=1}}
                     \mu(q)^2c_q(h-k)/\varphi(q)^2.
$$
Rounding the two divisor expansions costs $O_W(Q^2 Y^{O(1)}/X)$. The absolute tail beyond $Q$ has arbitrary logarithmic saving by [the Ramanujan estimate](LOW_ARCS.md#1-separating-two-ranges). The infinite product is exactly $B^{(W)}$. In the mixed products use [maximal Bombieri–Vinogradov, Theorem B](https://arxiv.org/pdf/1803.01689#page=3) with moduli $W d$, $d\mid q$, as in [the class projection](CENTER_CELLS.md#2-a-conditional-projection). The class at the prime position is a unit, the sum of absolute coefficients at any $d$ is $Y^{O(1)}$, and the mean over units at $q$ of $c_q(n+k)$ with $n+h$ the prime position is $\mu(q)c_q(k-h)/\varphi(q)$. The factor $1/c$ in $f$ compensates for the prime density in a unit class. Partial summation therefore gives the same smooth factor as in the square. Replacing the overlap integral by $\Lambda_X$ costs $O(|h-k|/X)$ before the local product, by [the variable-coefficient calculation](DENSITY_DRIFT.md#2-the-residual-with-a-variable-coefficient). This proves (3). No estimate beyond the square root is needed.

## 3. A uniform inequality on subsets

For fixed $W$ and any fixed $\delta>0$ one has, even without $P\to0$,
$$
 \boxed{\displaystyle
 \mathcal S_{r,X}(\mathcal H)\ \ge\
       2\left(\frac1N\sum_{h\in\mathcal H} R_r(0,h)\right)^2
               -\frac{Y^2}{2c^2N}-o_{W,\delta}(1)
                   \quad(N\ge\delta Y^2).}                          \tag{4}
$$

To prove this, use (3) for the vectors $(c/Y)^{1/2}g_h$. In the block on $\mathcal D_r$, erase all entries with displacement in $\mathcal D$. This changes the Gram matrix by $o_W(1)$ in operator norm. Each row has at most three such entries by [the binary carry argument](SHIFT_MATRIX.md#2-deleting-edges), and each costs $O_W((1+\log Y)/Y)$ by the prime-pair upper bound after dropping the fixed congruence restriction. The remaining entrywise errors off the diagonal in (3) cost $o_W(1)$ in operator norm as well. Apply Cauchy–Schwarz to the average over $\mathcal H$ and the vector at zero. The squared norm of the latter tends to $1/2$. Multiplying by $(Y/c)^2$ gives (4), since the squared Euclidean norm of the averaging vector is $1/N$. The means of $R_r(0,h)$ are bounded uniformly for $N\ge\delta Y^2$ by [the sieve and order count](DELETION.md#2-elementary-bounds-on-the-removed-data), so the factor 2 incurs only $o_{W,\delta}(1)$ error. This also explains uniformity for adaptive subsets.

If $P\to0$, every nonnegative mean $N^{-1}\sum_{\mathcal H}m_r(0,h)$ tends uniformly to zero for fixed $W,\delta$. Indeed dropping the class restriction and summing over the whole of $\mathcal D$ costs at most $2WDP/(c^2N)$. Put $C_W=\prod_{p\nmid W}(1-(p-1)^{-2})$. Since $B^{(W)}(h)\ge C_W$, we have
$$
     \mathcal S_{r,X}(\mathcal H)\ge 2C_W^2-Y^2/(2c^2N)-o_{W,\delta}(1).
$$
Now $C_W\to1$, $c\to\infty$. This proves (2) and the second assertion of (1). The [availability estimate](AVAILABLE.md) gives its first assertion. All limits are iterated. The constants in (3) and (4) need not be uniform in a growing modulus.

[Lean](BaseChecks.lean) and [integer checks](check_base.py) cover finite parts of the proof. A bound $\mathcal S_{r,X}(\mathcal H)\le2-\epsilon$ for some qualifying subset on a positive proportion of the classes, uniformly in sufficiently large fixed primorials and sufficiently large $X$ depending on them, would rule out failure by applying (1) with $\epsilon/2$.
