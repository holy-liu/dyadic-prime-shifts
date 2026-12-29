# Higher moments that a failure of the fixed split would require

Write $\rho=5/11$, $Y=\log X$, $b=2\log 2$ and $I=[X,2X)$. Use the [original cross differences](README.md#the-question) $\mathcal D=\{\pm(2^j-2^i):i\in A,j\in B\}$, $D=|\mathcal D|$, $Y^2/D\to2b^2$. Keep the [corrected smooth density](DENSITY_DRIFT.md) throughout. Define
$$
 \begin{aligned}
    R_*(l)&=m(l)-\Lambda_X B(l)\quad(l\notin\mathcal D\cup\{0\}),\\
    R_*(l)&=0\quad(l\in\mathcal D\cup\{0\}),\\
    U_{2k}&=2Y^{2k-1}\mathbb E_{h_1,\ldots,h_{2k}\in\mathcal D}
                     R_*(h_1+\cdots+h_{2k}) .
 \end{aligned}
$$
The samples are independent uniform. Here $m(l)=Y^2\#\{p,p+l\in I\cap\mathbb P\}/(2X)$, $P=\mathbb E_{h\in\mathcal D}m(h)$ and $\Lambda_X=\int_1^2(Y/(Y+\log v))^2\,dv$. The local product $B$ is $B^{(2)}$ in [the matrix bound](DYADIC_MATRIX.md). All the displacements needed here are even.

## 1. Consequences for the retained data

On any sequence with $P\to0$ we have the simultaneous necessary conditions
$$
 \boxed{\begin{aligned}
          \liminf U_2&>12.64877487,&\quad \liminf U_4&>415.63957,\\
          \liminf U_6&>12116.78,&\quad \liminf U_8&>207319.48 .
 \end{aligned}}                                                       \tag{1}
$$
In the [sifted version](SIFTED_BASE.md#1-test-and-implication) the lower bound is
$$
       \liminf_{z\to\infty}\liminf_{X\to\infty}\mathcal T_W(X)
                           >14.39587674,\qquad W=\prod_{p\le z}p.     \tag{2}
$$
The inner limit is along the same sequence. In the [matrix test](SHIFT_MATRIX.md#1-a-matrix-computed-from-the-retained-data), already on the principal block $\mathcal D$, the lower limit of the largest eigenvalue of the off-diagonal matrix $A$ must exceed $4.27672767$.

Two sufficient **open** upper estimates, each implying a positive lower bound for the original fixed split, are
$$
 \boxed{\begin{aligned}
     \limsup_X U_2\le11
            &\quad\Longrightarrow\quad \liminf_X P>0.07493803,\\
     \liminf_{z\to\infty}\limsup_X\mathcal T_W(X)\le13
            &\quad\Longrightarrow\quad \liminf_X P>0.06305765 .
 \end{aligned}}                                                       \tag{3}
$$
These tests do not settle the upper estimate for the clipped negative tail.

## 2. The first two moments on the starting classes

Take any fixed even squarefree $W$ and average over the units $r\bmod W$. Write $C=W/\varphi(W)$, $V=\varphi(W)$, $\mathcal D_r=\{h\in\mathcal D:(r+h,W)=1\}$ and
$$
   p_r=\frac C{2D}\sum_{h\in\mathcal D_r}m_r(0,h),\qquad
   b_r=\frac C{2D}\sum_{h\in\mathcal D_r}B^{(W)}(h).
$$
Their means are $P,\beta_X=\mathbb E_{h\in\mathcal D}B(h)$ and $b_r=O_W(1)$ by [the class calculation](SIFTED_BASE.md#2-keeping-the-initial-class-through-the-projection). The latter reference gives
$\beta_X\to\beta>1.278488746030$. Let
$$
      (Tu)(n)=\frac YD\sum_{h\in\mathcal D} u(n+h),\qquad
      t(\xi)=\frac YD\sum_{h\in\mathcal D}e(h\xi).
$$
Use the odd part $g_o$ of the residual $g$ of [the Gram representation (2)](DYADIC_MATRIX.md#1-the-matrices), at fixed $1/4<c<6/11$. Thus $g_o=\mathbf1_{n\ {\rm odd}}g$, with $\|g_o\|^2=\rho_c+o(1)$ for $\rho_c=1-c$. At a general fixed $W$ take instead $g_W=\mathbf1_{(n,W)=1}g$. We evaluate its norm after one application of $T$ by summing over **all** base classes. Its restriction to unit base classes gives the additional lower bound.

For $u_r=\sqrt V\,\mathbf1_{n\equiv r}Tg_W$ the uniform Gram representation gives
$$
     \langle u_r,g_{r,0}\rangle
                      =2(p_r-\Lambda_X b_r)+o_W(1).                 \tag{4}
$$
In fact the coefficients $Y/D$ over the allowed shifts have bounded Euclidean norm. Also
$$
 \begin{aligned}
   \mathbb E_r\|u_r\|^2
          &=\mathcal T_W(X)
               +\rho_c\,\frac{Y^2}{D^2}\mathbb E_r|\mathcal D_r|
               +o_W(1),\\
   \mathcal T_W(X)
          &=\frac{YC}{D^2}\mathbb E_r
                \sum_{\substack{h,k\in\mathcal D_r\\h-k\notin\mathcal D\cup\{0\}}}
                                              R_r(h,k).
 \end{aligned}                                                       \tag{5}
$$
The deletion in (5) costs $o_W(1)$ since the [deleted graph has degree at most three](SHIFT_MATRIX.md#2-deleting-edges) and $|R_r(h,k)|\ll_W1+\log Y$ by the elementary prime-pair bound. By Cauchy–Schwarz on (4), with $\|g_{r,0}\|^2\to\rho_c$,
$$
        \mathbb E_r\|u_r\|^2\ge
               \frac4{\rho_c}\mathbb E_r(p_r-\Lambda_X b_r)^2-o_W(1). \tag{6}
$$
All these estimates take $X\to\infty$ first with $c,W$ fixed. The diagonal in (5) tends to $4b^2\rho_c\beta_W/C$ by [the unit count](AVAILABLE.md#1-the-upper-tail), where $\beta_W$ is the bounded period mean of the local product over the odd primes of $W$.

Now let $r$ range over **all** classes modulo $W$, adding their squared norms with weight $1/V$ each. This sum equals $\|Tg_W\|^2$ and dominates the average over the units. The matrix formula applies also on these other classes after keeping just the shifts $h$ for which $r+h$ is a unit. The same calculation as in (5) gives
$$
        \|Tg_W\|^2=\rho_c Y^2/D+U_2+o_W(1) .                         \tag{7}
$$
Indeed each $h$ occurs in exactly $V$ classes. For distinct $h,k$ one has
$$
   \frac C V\sum_{\substack{r\bmod W\\(r+h,W)=(r+k,W)=1}}
           m_r(h,k)=2m(h-k).
$$
This follows from the normalizations and the fact that all primes in $I$ are units. Replacing $m_r$ on the left by $B^{(W)}(h-k)$ gives $2B(h-k)$ on the right by the same unit count applied to the class of $n+h$. The deletion bound holds on all classes. Thus (7) applies at every fixed $W$, in particular at $W=2$ where $g_W=g_o$.

## 3. All fixed even moments

For each fixed $k\ge1$,
$$
     \|T^k g_o\|^2=\rho_c(2k)!\,b^{2k}+U_{2k}+o(1).                  \tag{8}
$$
Use the Gram representation for $W=2$ on the support of $t^k$, contained in $\Gamma_{2k}$ with $|h|\le k\sqrt X$. The coefficient vector has squared norm tending to $(2k)!\,b^{2k}$ by the [Haar moment calculation](DELETION.md#3-counting-signed-powers). Hence the operator error costs $o(1)$ even if the resulting prime statistic is unbounded. The diagonal is already accounted for. Deleting differences in $\mathcal D$ from the rest uses [the even-power count](SPARSE_TAIL.md#2-even-moments-without-the-cross-counts). The coefficients of $t^{2k}$ on $\mathcal D$ are $O_k(Y^{-2})$ except at two shifts with bound $O_k(Y^{-1})$, and each entry to delete is $O((1+\log Y)/Y)$. This proves (8).

On a sequence with $P\to0$, each fixed $p_r$ tends to zero by nonnegativity. Take the [thirteen-prime modulus](CLASS_PERIOD.md) in (6). The limit $Q=\lim_X\mathbb E_r b_r^2$ there exceeds $1.635895084790$. Using (7) twice at this modulus and at 2 gives $\liminf\|Tg_o\|^2\ge4Q/\rho_c$. Hölder in the Fourier measure of $g_o$ gives
$$
         \|T^k g_o\|^2\ge
                \frac{\|Tg_o\|^{2k}}{(\|g_o\|^2)^{k-1}}.
$$
Combine this with (8), and only now let $c\uparrow6/11$. We get
$$
   \boxed{\displaystyle
      \liminf U_{2k}
        \ge \frac{(4Q)^k}{\rho^{2k-1}}-\rho(2k)!\,b^{2k}.}           \tag{9}
$$
The first four cases give (1). For (2) take the primorials containing the same thirteen primes in (5)–(6), use the conditional mean in [the period calculation](CLASS_PERIOD.md#1-a-finite-lower-sum), and then let $z\to\infty$. The diagonal tends to zero since $C\to\infty$.

For (3) take a subsequence on which $P\to p=\liminf P$. Jensen in (6) gives $4(\beta-p)^2/\rho$ as a lower bound for both the lower limit of $U_2+2\rho b^2$ along this subsequence and the iterated lower limit in (2) along it. This uses (7) for the first bound, and (5) with the vanishing diagonal for the second. Solving the two resulting quadratic inequalities gives (3).

## 4. The principal block

Use the same matrix with $W=2$ on $\mathcal D\cup\{0\}$, and let $c\uparrow6/11$ as in [the matrix bound (1)](DYADIC_MATRIX.md#1-the-matrices). Delete entries within the principal block on $\mathcal D$ at the prescribed differences by the degree bound above. Replacing $\Lambda_X$ by $\lambda_X^2$ inside this block costs $o(1)$ in operator norm by the [density drift of order $Y^{-2}$](DENSITY_DRIFT.md) and the row sum bound. With $P\to0$ the off-diagonal column at zero is $-p+o(1)$ in Euclidean norm, $p_h=2B(h)/Y$, by [the first and fourth moment interpolation](SHIFT_MATRIX.md#2-deleting-edges). Taking the Schur complement gives
$$
       \rho\,{\rm Id}+A\succeq pp^*/\rho-o(1){\rm Id}.
$$
Apply this to $p/\|p\|$ and use [the squared local product](SHIFT_MATRIX.md#3-weighting-by-the-local-factor) to obtain
$$
        \liminf\lambda_{\max}(A)
           \ge \liminf\|p\|^2/\rho-\rho
           >\frac{2\cdot2.0665040307}{b^2\rho}-\rho>4.27672767.
$$
[The exact script](check_moment_floors.py) verifies the numerical bounds. [Lean](MomentFloorChecks.lean) checks finite algebra and implications. The analytic Gram and prime estimates remain written proofs.
