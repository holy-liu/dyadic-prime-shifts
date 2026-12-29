# A strict gap from eight prime factors

The signed weight on eight factors of equal logarithmic size is $-5$ in units of the prime weight. A relative deficit of a nonnegative count is at worst $-1$. We quantify the resulting obstruction to an equality case in Cauchy–Schwarz. A consequence is a [four-power test using genuine prime counts](CROSS_SQUARE.md).

## 1. A one-sided constraint for prime fibers

Let $\pi_X$ be any probability distribution on the even integers $0<|h|\le X^{1-\delta}$ for fixed $0<\delta<1$. Use the [prime and composite weights and pair counts](CRITICAL_WINDOW.md#1-statement-and-limitation), the [multipliers and fiber means](PRIME_FIBERS.md#1-prime-fibers), and set
$$
 \begin{aligned}
 \beta&=\mathbb E_{\pi_X} B(h), &
 P_\pi&=\mathbb E_{\pi_X} m_F(h), &
 \zeta&=1-P_\pi/\beta,\\
 p_d&=\mathbb E_{\pi_X} A_d F(h), &
 \Pi_d&=p_d/\beta-1, &
 \alpha_d&=(2/Y)A_d V(0).
 \end{aligned}
$$
Thus $\beta\gg1$ and $\Pi_d\ge-1$. The following statements use iterated limits, first $X\to\infty$ with the cutoff $\epsilon$ fixed, then $\epsilon\downarrow0$. Subsequence statements always take the inner limit along the given sequence.

**Theorem.** If $\zeta\to z$ then
$$
 \boxed{\displaystyle
 \liminf_{\epsilon\downarrow0}\liminf_X
        \sum_d w_d\Pi_d^2\ \ge\ z^2+\Gamma(z),\qquad
 \Gamma(z)=\sum_{\substack{k\ge2\\k\ \mathrm{even}}}
                \frac1{k!}\int_{\Sigma_k}
                    (-1-zH_k(x))_+^2\,\frac{dx}{\prod_i x_i}.}        \tag{1}
$$
Here $\Sigma_k$ is the positive simplex of sum one, $dx=dx_1\cdots dx_{k-1}$ and $H_k(x)=\sum_{A\subseteq[1,k]}(-1)^{|A|}(1-2\sum_{i\in A}x_i)_+$. In particular
$$
                   \Gamma(1)>0.0002284 .                            \tag{2}
$$
So if $P_\pi/\beta\to0$, the squared deviations in (1) must exceed $1.0002284$ in iterated lower limit. The conclusion holds even for a single moving displacement. It does not give the missing upper estimate for these deviations.

## 2. Recovering the signed moment

We will use
$$
 \lim_{\epsilon\downarrow0}\limsup_X
   \left(\left|\sum_d w_d\alpha_d^2-1\right|
       +\left|\sum_d w_d\alpha_d-1\right|
       +\left|\sum_d w_d\alpha_d\Pi_d-\zeta\right|\right)=0.          \tag{3}
$$
For fixed $\epsilon$ the number of prime factors on the fibers is bounded. At $n=dq$ use the log coordinates of its prime factors divided by $\log n$. For even $k=\omega(d)+1$ we have $2V(n)/Y=H_k(x)$ and this varies by $O_\epsilon(1/Y)$ on a fiber, since each coordinate varies by $O(1/Y)$ and the functions are Lipschitz for fixed $k$. For odd $k$ it is zero. Hence $\alpha_d$ differs from the corresponding value by $O_\epsilon(1/Y)$. Also $A_d F(h)\ll_\epsilon B(h)$ uniformly by [the two-class estimate](FIBER_ENERGY.md#2-simultaneous-gram-estimates), which in that counting argument only requires $0<|h|\le X$ and that the second position lie in $I$. In particular this approximation to $\alpha_d$ is valid even under multiplication by $p_d/\beta$ and summation with weights $w_d$.

The fibers include every squarefree composite in $I$ with all primes $\ge X^\epsilon$ except possibly when the product $d$ of all but the largest satisfies $X\le dP^+(d)<2X$. These exceptional $d$ have
$$
                      \sum_{d\ {\rm exceptional}}\frac1d\ll_\epsilon1/Y .
$$
Indeed write $d=vp$ with $p=P^+(d)$. Then $vp^2\in[X,2X)$, so the reciprocal sum over $p\ge X^\epsilon$ for fixed $v$ is $O_\epsilon(1/Y)$ by the prime number theorem and $\sum_v1/v\ll_\epsilon1$ on the allowed rough $v$. The same upper sieve on the last prime, now using $X/d\ge X^\epsilon/2$, bounds the exceptional contribution to the mixed count divided by $\beta$ by $O_\epsilon(1/Y)$ as well. The nonsquarefree integers with the least-prime cutoff have size $O(X^{1-\epsilon})$ in number by counting multiples of $p^2$. Bounded rank gives weights $O_\epsilon(Y)$, so their contributions are negligible.

For the first two terms in (3) use [the single-layer integrals and their sums](RANK_MASS.md#1-statements) with the least-prime cutoff, then let $\epsilon\downarrow0$. Passage through the sum is justified for squares by $\sum b_k=1$ and for signed masses by [summability of the absolute masses](ABSOLUTE_MASS.md). For the third term we have, uniformly in $\pi_X$,
$$
 \sum_d w_d\alpha_d p_d/\beta
            =\frac1\beta\,\mathbb E_{\pi_X}m_{V,F}(h)
                               +O(\epsilon^{25/2551})+o_\epsilon(1).
$$
This follows from the preceding bounds and [the absolute least-prime truncation](ABSOLUTE_PAIRS.md#1-the-result) at nonzero shifts. By [the individual comparison](CRITICAL_WINDOW.md#1-statement-and-limitation), the main term on the right is $2-P_\pi/\beta+o(1)$. Subtracting $\sum w_d\alpha_d$ proves (3).

Now for every $d$,
$$
 \Pi_d^2=2z\alpha_d\Pi_d-z^2\alpha_d^2+(\Pi_d-z\alpha_d)^2
       \ \ge\ 2z\alpha_d\Pi_d-z^2\alpha_d^2+(-1-z\alpha_d)_+^2 .
$$
Apply (3), retaining any fixed finite number of ranks in the last term. On each, the limit follows from the same simplex integral. Then use monotone convergence over ranks. The integral series is bounded by $z^2\sum b_k=z^2$. This proves (1).

## 3. An explicit neighborhood on the eight-factor simplex

Write $x_i=1/8+y_i$, $\sum y_i=0$, $r=\|y\|_2$ and $x_A=\sum_{i\in A}x_i$. Put
$$
                 C=70\sqrt2\,\frac5{16},\qquad R=\frac4C
                                =\frac{16\sqrt2}{175}.
$$
For $r\le R$, $|y_i|\le\sqrt{7/8}\,r<1/8$ and $x_A<1/2$ for pairs by $x_A\le1/4+\sqrt{3/2}\,r$. Complementing the subsets in $H_8$ gives exactly
$$
 H_8(x)=-5+\sum_{|A|=4}|x_A-1/2|
                -2\sum_{|A|=3}(2x_A-1)_+.                          \tag{4}
$$
Indeed the constant from sizes zero through three using the linear terms is
$1-8(3/4)+28(1/2)-56(1/4)=-5$. When a triple crosses $1/2$, the correction from it and its complement is nonpositive. This matters because the ball need not avoid all triple crossings.

For the uniform sphere in the seven-dimensional sum-zero space the mean of $|x_A-1/2|$ for each four-set equals $\sqrt2\,r(5/16)$. The projected indicator of the set has length $\sqrt2$, and a coordinate on the unit sphere has density $(15/16)(1-v^2)^2$ for $-1<v<1$. This density follows by spherical sections, or polar coordinates. Using (4) and convexity of $a\mapsto (4-a)_+^2$ gives the spherical mean lower bound
$$
                   \mathbb E_r(-1-H_8)_+^2\ge(4-Cr)^2
                                  \quad(0\le r\le R).              \tag{5}
$$

For the density we use, with $a=\sqrt{8/7}\,r$,
$$
               \prod_i x_i\le 8^{-8}(1+7a)(1-a)^7.                 \tag{6}
$$
To see this for $r>0$, take the quadratic interpolating $\log v$ at $1-a$ with derivative there and at $1+7a$. It majorizes $\log v$ on $0<v\le1+7a$, since the error of the function minus the interpolant has the sign of $(v-1+a)^2(v-1-7a)$ by positivity of the third derivative. This error formula follows by subtracting a multiple of the displayed cubic to make a further zero at $v$ and applying Rolle's theorem three times. The eight numbers $8x_i$ lie in that range and have the same sum and sum of squares as one copy of $1+7a$ and seven of $1-a$. Summing the quadratic majorant proves (6), with equality also at $r=0$.

The volume of the Euclidean unit ball in dimension seven is $v_7=16\pi^3/105$. The simplex measure $dx$ is $1/\sqrt8$ times Euclidean volume on the hyperplane, by the determinant of the coordinate Gram matrix. Applying (5) and (6), then taking $r=Rt$, yields
$$
 \Gamma(1)\ \ge\
 \frac{8^8}{8!\sqrt8}\,7v_7 R^7\cdot16
   \int_0^1 \frac{t^6(1-t)^2}{(1+7a_0t)(1-a_0t)^7}\,dt,\qquad
                 a_0=\frac{64}{175\sqrt7}.
$$
The reciprocal denominator increases with $a_0t$. Replace $a_0$ by the smaller rational $0.138227$, use its left-endpoint reciprocal on each of 4096 equal intervals and integrate the numerator exactly there. Since $R^7/\sqrt8=4(16/175)^7$, only a lower bound on $\pi$ is needed in addition to rational arithmetic. The [finite check](check_fibers.py) gives (2) from this single rank.
