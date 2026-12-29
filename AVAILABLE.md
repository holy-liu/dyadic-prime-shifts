# How many displacements are available at a unit class?

Use $W=\prod_{p\le z}p$, $c=W/\varphi(W)$ and the [classes of the starting point](BASE_CLASSES.md#1-the-class-test). For $r$ uniform on the units modulo $W$ put
$$
       d_W(r)=\lim_{X\to\infty}\frac{|\mathcal D_r|}{D}.
$$
The limit exists. Let $b_W=\operatorname{ord}_{W/2}(2)$ with order 1 at modulus 1. For purposes of this limit take $i,j$ independently uniform modulo $b_W$ and let $h=2^j-2^i$ modulo $W/2$, with even lift to $W$. Negating $h$ does not change its law, so $d_W(r)=\Pr_h((r+h,W)=1)$. This uses only the asymptotic equidistribution of the two exponent intervals modulo a fixed period.

We prove that $c d_W$ stays bounded in probability **and bounded away from zero in probability**:
$$
 \boxed{\displaystyle
     \lim_{\eta\downarrow0}\limsup_{z\to\infty}
           \Pr_r\{c d_W(r)<\eta\ \text{or}\ c d_W(r)>1/\eta\}=0.}    \tag{1}
$$
In particular for every fixed $\alpha>1$,
$$
    \lim_{z\to\infty}\liminf_{X\to\infty}
           \Pr_r\{|\mathcal D_r|\ge Y^2/c^\alpha\}=1 .                \tag{2}
$$
Indeed $Y^2/D\to2b^2$ with $b=2\log2$, while $2b^2c^{1-\alpha}\to0$. Use a strict margin in (1) before taking $X$ large.

## 1. The upper tail

Write $B_W(h)$ for the product over $2<p\le z$ in [the local factor](LOW_ARCS.md#1-separating-two-ranges), including the corresponding divisibility factors. All $h$ here are even and the finite product also makes sense for $h=0$. For fixed $h$, each odd prime $p\mid W$ leaves all $p-1$ unit choices of $r\bmod p$ if $p\mid h$, otherwise $p-2$ choices. Consequently
$$
          \frac c2\,\Pr_r((r+h,W)=1)=B_W(h),\qquad
          \frac c2\,\mathbb E_r d_W(r)=\beta_W=\mathbb E_h B_W(h).
$$
These $\beta_W$ are bounded by expanding over divisibility conditions on $j-i$ and using [the order sum](DELETION.md#2-elementary-bounds-on-the-removed-data). Markov's inequality proves the upper bound in (1).

## 2. Forcing the small primes

Fix $z_0\ge3$ and $W_0=\prod_{p\le z_0}p$, $b_0=\operatorname{ord}_{W_0/2}(2)$, $c_0=W_0/\varphi(W_0)$. Let $z\ge z_0$. Restrict the average over $h$ to the event $j-i\equiv0\bmod b_0$ of probability $1/b_0$. Write $\mathbb E'$ for this conditional expectation. It guarantees $(r+h,W_0)=1$ at every unit $r$. Crucially $i$ is still uniform modulo $b_W$ independently of $j-i$ in this conditional sample.

For $z_0<p\le z$ define
$$
 L_p(r,h)=\begin{cases}
 1 & p\mid h,\\
 \dfrac{p-1}{p-2}\mathbf1_{r\ne-h\bmod p} & p\nmid h,
 \end{cases}
 \qquad Z(r)=\mathbb E'_h\prod_{z_0<p\le z}L_p(r,h).
$$
The product has mean 1 over the units for each $h$, by the Chinese remainder theorem. Also
$$
 \frac p{p-1}\mathbf1_{r\ne-h\bmod p}
       \ge (1-(p-1)^{-2})L_p(r,h).
$$
Thus
$$
        c\,d_W(r)\ge
       \frac{c_0}{b_0}\prod_{p>z_0}(1-(p-1)^{-2})\,Z(r).            \tag{3}
$$
The coefficient can be very small but is strictly positive for fixed $z_0$.

## 3. A uniform second moment

At one prime the average over $r$ of $L_p(r,h)L_p(r,k)$ equals 1 if either shift vanishes there. If both residues are nonzero and equal, the factor is $1+1/(p-2)$. If both are nonzero and distinct, it is $(p-1)(p-3)/(p-2)^2\le1$. Therefore, with $h,k$ independent conditional samples, expansion gives
$$
 \mathbb E_r Z(r)^2
 \le 1+\sum_{\substack{d>1\ \mathrm{squarefree}\\p\mid d\ \Rightarrow\ z_0<p\le z}}
  \left(\prod_{p\mid d}\frac1{p-2}\right)
          \Pr'(h\equiv k\bmod d,\ (h,d)=1).
$$
Fix $k$ and $j-i$ for the first sample. If $h$ is a unit modulo $d$ the multiplier $2^{j-i}-1$ is a unit there. Hence the required congruence for $h=2^i(2^{j-i}-1)$ specifies at most one class of $i\bmod\operatorname{ord}_d(2)$. The order divides $b_W$. This gives the uniform bound
$$
        \mathbb E_r (Z(r)-1)^2
          \le \sum_{\substack{d>z_0\\d\ \mathrm{odd,\ squarefree}}}
           \frac1{\operatorname{ord}_d(2)}\prod_{p\mid d}\frac1{p-2}
                                    =o_{z_0\to\infty}(1).           \tag{4}
$$
The series converges by [the same order sum](DELETION.md#2-elementary-bounds-on-the-removed-data). This estimate is independent of how many additional primes occur in $W$. The condition $(h,d)=1$ in this argument matters. A shared zero at a prime costs nothing in the normalized product.

For any error tolerance choose $z_0$ large enough that the right side of (4) times four is below the tolerance. Except on that proportion of classes $Z(r)\ge1/2$. Apply (3) and then take $\eta$ small depending on this fixed $z_0$. This proves the lower tail in (1). [The finite check](check_base.py) computes this conditional average on small products, including cases with nontrivial common factors of the orders.
