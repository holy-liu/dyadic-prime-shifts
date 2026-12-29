# Recovering a symmetric function from sums over deletions

This is a local $L^1$ lemma. The measures may be discrete and may change at each step. The [divisor application](DIVISOR_RIGIDITY.md) uses prime atoms at logarithmic coordinates.

## 1. Statement

Let $D$ be a nonempty open convex permutation-invariant subset of $\mathbb R^{r+1}$, $r\ge0$. Let $D'$ be its projection deleting the last coordinate. Write $z_{\widehat i}$ for deletion of coordinate $i$. Suppose that positive measures $\sigma_X$ on the coordinate axis have the following property on every fixed bounded interval $I$ of positive length in the coordinate range with closure in that range:
$$
       0<\liminf_X\sigma_X(I)\le\limsup_X\sigma_X(I)<\infty.
$$
There may be additional parameters $w$ with arbitrary positive finite measure $\eta_X$. Take symmetric locally integrable functions $f_X(v;w)$ of the $r$ coordinates $v\in D'$, with all local integrals below finite. Then
$$
 \boxed{\displaystyle
 \sum_{i=1}^{r+1} f_X(z_{\widehat i};w)=o_{L^1_{\rm loc}}(1)
       \quad\Longrightarrow\quad
          f_X(v;w)=o_{L^1_{\rm loc}}(1).}                             \tag{1}
$$
Here the absolute values are integrated over each fixed compact subset of $D$ or $D'$ using the relevant product of $\sigma_X$, and over the whole parameter space using $\eta_X$. No densities or continuity of the functions are required.

More precisely each output integral is bounded by a constant times the input integral on a possibly larger compact subset of $D$, for all sufficiently large $X$. The compact sets and the constant can depend on $D$, the original compact set and the interval bounds. The argument also applies to pointwise identities, replacing local integrals by suprema and using fixed intervals.

## 2. Proof

Induct on $r$. For $r=0$ integrate on one compact interval in $D$ and use its lower mass bound.

Let $r\ge1$ and fix $(x,u)\in D'$, with $u$ of length $r-1$. Choose $t$ with $(x,u,t)\in D$ and a small open interval $I$ about $x$ whose two endpoints $x_-,x_+$ still give points of $D$ with $(u,t)$. Put
$$
 V=\{v\in\mathbb R^r:(x_-,v),(x_+,v)\in D\}.
$$
It is open, convex, symmetric and contains $(u,t)$. Moreover $\overline I\times V\subset D$. Write $g_X$ for the deletion sum in (1).

Subtract the inputs $g_X(b,v;w)-g_X(c,v;w)$ for $b,c\in I$. The term deleting the first coordinate cancels. The result is the deletion sum on $V$ of
$$
          f_X(b,u';w)-f_X(c,u';w)
$$
as a function of $u'$ of length $r-1$. Use the induction hypothesis with the two extra parameters $b,c$ integrated over $I$ using $\sigma_X$. For any compact box $J$ around $u$ inside the projection of $V$, this gives
$$
  \int_{I^2\times J}\int
      |f_X(b,u';w)-f_X(c,u';w)|\,d\eta_X(w)\,d\sigma_X^{\,r+1}=o(1).
$$
Indeed the corresponding input is bounded by twice $\sigma_X(I)$ times the integral of $|g_X|$ over a compact set. When $r=1$ the empty tuple has mass one.

By symmetry and shrinking around the point there is a box $B$ of positive side lengths where the same conclusion holds for changing any single coordinate between two values in its interval. We always choose boxes whose closure lies in the projection and whose interiors contain the indicated points. Change the coordinates one at a time between two independent points in $B$, integrate and divide by $\sigma_X^r(B)$. The triangle inequality gives
$$
       \int_B\int |f_X(v;w)-m_{B,X}(w)|\,d\eta_X(w)\,d\sigma_X^r(v)=o(1),
$$
where $m_{B,X}$ is the spatial average over the box with parameters held fixed. Only bounded factors from interval masses and their reciprocals were used.

On two such boxes with overlapping interiors the averages differ by $o(1)$ in $L^1(\eta_X)$ by integrating over a smaller common box. The projection $D'$ is convex. Every fixed compact subset can be covered by finitely many such boxes, each joined by a finite chain of overlapping boxes to a box about a common diagonal point $(d,\ldots,d)$ with $(d,\ldots,d)\in D$ in dimension $r+1$. A diagonal point exists by averaging the permutations of one point of $D$. For the finite chains use compact line segments in $D'$.

Take a small interval $I_0$ about $d$ with $I_0^{r+1}$ compactly contained in $D$ and $I_0^r$ in the diagonal box. In the deletion sum on that cube, each term can now be replaced in integrated absolute error $o(1)$ by the diagonal-box average. This bounds $r+1$ times the $L^1(\eta_X)$ norm of that average by $o(1)$ after division by the cube mass. Propagating along the chains proves (1). Every step used finitely many inequalities on fixed compact subsets, giving the quantitative statement as well.

## 3. A domain for factorization

Let $1/2<\theta<1$, $\alpha=1-\theta$, $b=2\theta-1$. For $r\ge2$ take
$$
 D=\left\{z_i>b,\quad \sum_i z_i>\theta,\quad
                 \sum_{j\ne i} z_j<\alpha\ \text{for every }i\right\}.
$$
Then
$$
         D'=\left\{x_i>b,\quad\sum_{i=1}^r x_i<\alpha\right\}.
$$
The only assertion needing proof is extension. With $s=\sum x_i$ and $m=\min x_i$, append any point in
$$
             \big(\max(b,\theta-s),\ \alpha-s+m\big).
$$
The interval is nonempty since $m>b=\theta-\alpha$ and $s<\alpha$. If the projection is empty the application at this order is vacuous. In $D$ the sum of all coordinates is below $(r+1)\alpha/r<1$, so there is a strictly positive complementary coordinate.
