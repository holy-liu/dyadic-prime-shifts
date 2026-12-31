# A second moment below 3.048 for prime centers

Use [the center operator and the order of parameter choices](CENTER_SIEVE.md#1-the-averaging-operator), including the permitted fixed periodic restrictions on the exponents and either sign of the shifts. Write $a=\mathcal A(\mathbf1_{\mathbb P})$. For sufficiently large $Z$ and $\delta R$ and then all sufficiently large $X$ we obtain
$$
               \boxed{\mathbb E a^2<3.0479,\qquad
                  \mathbb P(a>0.00002)>0.334.}                      \tag{1}
$$
Here the probability is for a center in the fixed class. The first bound enters [the estimate for two directions](PERIODIC_CENTERS.md). The second implies that among **any three** such segments for the same center class, each of length at least a fixed positive fraction of the full range, two have an intersection of positive density. In particular one can take the center divisible by the odd part of a large primorial and odd, with no restriction on the exponent classes. Taking three separated subsegments inside the three pieces cut out by two specified, separated interior cuts rules out simultaneous failure at both cuts. This leaves open failure at the single prescribed midpoint.

The proof uses a sum over divisors of an integer. Its coefficients remember individual prime factors of the divisor as well as its size. We bound the cost of negative values separately. The finite estimates are reproducible with [a Python program](check_marked_center.py) and [a C enumeration](center_slices.c).

## 1. Two costs

Set $v=1/40$. On squarefree integers with no prime divisor below $X^v$ put
$$
 D(n)=1+\sum_{\substack{d\mid n\\1\le e=\Omega(d)\le14}}
            (-1)^e g_e(s,\mathbf x),\qquad
 d=p_1\cdots p_e,\quad x_i=\log_X p_i,\quad s=\sum_i x_i .
$$
Elsewhere put $D=0$. Write
$$
 g_e(s,\mathbf x)=G_e(s)+\sum_i H_e(s,x_i),\qquad
 H_e(s,x)=\sum_{(p,h,c)}c(x-p)_+\min(1,(S_e-s)_+/h).
$$
All numbers are specified by WEIGHTS in the program. The first two lists per row are paired knots of $G_e$, with abscissas divided by 80 and ordinates by $10^7$. Interpolate linearly up to the last knot $S_e$, then use zero. Divide the entries of each triple in the third list by $80,80,10^7$, respectively. Here $p$ in a triple is a real knot. All $S_e\le9/16$.

Put $N_D=(-D)_+$. At primes in the range $D=1$, so $\mathbf1_\mathbb P\le D+N_D$. We show
$$
 \mathbb E\,w\mathcal A(D)\le U\alpha+\epsilon,\quad U<2.3614,
 \qquad \lim_X\mathbb E\,\mathcal A(N_D)<0.21123,                    \tag{2}
$$
where $\alpha=\mathbb E w$, and either $w=a$ or $0\le w\le1$ with $\alpha\ge1/3.25$. The error can be made arbitrarily small. By [the upper sieve](CENTER_SIEVE.md#4-the-linear-sieve-in-this-setting) the excess of $a$ above $3.25$ is arbitrarily small in $L^2$, and $\mathbb E a=1+o(1)$ by fixed-modulus prime counting. The average of the repair term has bounded $L^2$ norm, since $N_D$ is bounded and supported on rough integers. For example, use an ordinary upper sieve for roughness to $X^v$ with fixed level exponent $0.616$ and [the same placement argument](CENTER_SIEVE.md#4-the-linear-sieve-in-this-setting). Thus (2) gives $\mathbb E a^2\le U+3.25\cdot0.21123$ up to arbitrarily small errors, which proves the first part of (1).

For the second, the upper sieve actually bounds the excess above $2/0.616+\epsilon<3.248$ with arbitrarily small $L^2$ error. Take $w=\mathbf1_{a>0.00002}$. The mean of $wa$ is at least $1-0.00002+o(1)$, so $\alpha\ge1/3.25$. Apply (2) using the single mean of the repair term. Since $0.334\cdot2.3614+0.21123+0.00002<1$, this proves (1). For three such segments the sum of their support probabilities exceeds $1.002$, so some pair has intersection probability greater than $1/1500$.

## 2. Available levels and pure densities

Write $z_0=0.616$, $T(z)=0.2321+0.638(0.616-z)$ and $R(z)=1-z-0.00005$. Abbreviate $T_0=T(z_0), R_0=R(z_0)$. A divisor is usable at $0.54\le z\le z_0$ if its factors can be split with sums at most $T(z),R(z)$ and $r=z-s\ge0.027$. Indeed, for a first-group sum $x$ use $t=\max(x,2z-1+0.00005)$ in [the distribution estimate](DYADIC_COMPLETION.md). Rounding $t$ up in a fixed mesh containing the endpoints and of width less than $0.027$ is harmless. The unused capacity then suffices for the remaining sieve factors as in [the center sieve](CENTER_SIEVE.md#4-the-linear-sieve-in-this-setting).

One sufficient criterion is that all original factors have exponent at most $R(z)$, at most one exceeds $T(z)$, and $2(s-R(z))\le T(z)$. If $s>R(z)$, exclude the one large factor if present. Choose one remaining factor in $[s-R(z),T(z)]$ if possible. Otherwise accumulate the small ones to the first sum at least $s-R(z)$, which stays below twice that threshold. There is enough available total. In particular $R(z)+T(z)/2\ge1/2$.

At a divisor with coefficient $q=(-1)^e g_e$ keep the small roughness condition $R_{c_0}(n)$ for sufficiently small fixed $c_0$. Use the upper or lower Rosser sieve for the cofactor from $X^{c_0}$ to $X^v$ according to the sign. The upper and lower rates at remaining exponent $r$ are $\mathfrak a(r),\mathfrak l(r)$ of [the center sieve](CENTER_SIEVE.md#4-the-linear-sieve-in-this-setting). The term $d=1$ uses the upper rate. Freeze the continuous coefficients on a sufficiently fine fixed mesh **before** separating the signs. The error on the original rough set is bounded by the uniform mesh error times a fixed multiplicity, so its center norm is small by the rough majorant in §1. The error in the density calculation also tends to zero since $r\ge0.027$. All other comparisons on logarithmic coordinates are linear on fixed pieces, and can be separated by the rank expansion in that note. Squareful errors are negligible.

Consequently, after multiplication by $w$ and averaging, the contribution of a usable region is bounded above by $\alpha$ times the corresponding signed integral with upper or lower rate, plus arbitrarily small errors. The measure for the divisor is $\prod_i(dx_i/x_i)/e!$ on labeled coordinates, by Mertens' formula. The finitely many linear boundaries have measure zero. A region left without a distribution estimate can instead use rates $75,0$. Indeed the true mean of the remaining rough cofactor has rate $\omega((1-s)/v)/v\le40\cdot0.57$, with $\omega$ Buchstab's function. For $(1-s)/v\ge2$ the bound follows from $(1+\log(u-1))/u$ on $[2,3]$ and the delay equation thereafter. The rate follows by integrating over the remaining prime factors, using fixed-modulus prime counting on the final factor, as in §5. Since $3.25\cdot40\cdot0.57<75$, this works for bounded $w$ by $3.25\alpha\ge1$ and for $w=a$ by the upper sieve and $\alpha=1+o(1)$. We now factor out $\alpha$.

## 3. Evaluating the default integral

First take every level equal to $z_0$ and assign the upper rate at even orders, the lower rate at odd orders. This defines a reference integral. We will add the costs of changing level or sign below. For $f_p(x)=\mathbf1_{x\ge p}/x$ put $m_e=f_v^{*e}/e!$, with primitive $M_e$ vanishing to the left of the support, and $M_0(s)=\mathbf1_{s\ge0}$. Put $b_{1,p}=f_p$, $b_{e,p}=f_p*m_{e-1}$ for $e\ge2$. Multiplication of the convolution by the sum of its coordinates gives
$$
 s m_e(s)=M_{e-1}(s-v),\qquad
 s b_{e,p}(s)=M_{e-1}(s-p)+\int_0^{s-v} b_{e-1,p}(u)\,du\quad(e\ge2).
$$
The density of the term marking one factor by $(x_i-p)_+$, summed over the possible positions, is $h_{e,p}(s)=M_{e-1}(s-p)-p b_{e,p}(s)$. Use $k_e=\mathfrak a$ for even $e$ and $k_e=\mathfrak l$ for odd $e$. Thus the reference integral is
$$
 \begin{aligned}
 U_0={}&\mathfrak a(z_0)+\sum_{e=1}^{14}(-1)^e\int_{ev}^{S_e}
 \left[G_e(s)m_e(s)+
 \sum_{(p,h,c)}c\min(1,(S_e-s)/h)h_{e,p}(s)\right] k_e(z_0-s)\,ds\\
 &<2.354847 .
 \end{aligned}                                                       \tag{3}
$$
For reproducibility, the program uses $s=(j+u)/n$, $n=10000,\ 0\le u\le1$ and stores degree-six polynomials with uniform errors in units of $10^{-22}$. In dividing by $s$ it recursively matches the low coefficients and bounds the error by the absolute coefficient sum of $(j+u)Q-nP$, plus the rescaled input error, divided by $j$. Integration carries the previous endpoint error, the input error divided by $n$, rounding and the discarded seventh term. For the reversed arguments use $\int_0^1 u^i(1-u)^jdu=i!j!/(i+j+1)!$. The same recursion runs to $s=1$ for the tail of §5.

For coefficient $q=(-1)^e g_e$ put $k=k_e(z_0-s)$. If the new upper and lower rates are $a',l'$, the additional cost is bounded by
$$
                 q_+(a'-k)_++(-q)_+(k-l')_+.                         \tag{4}
$$
Use a lower bound on the new remaining level, rounded down, and an upper bound on the old remaining level, rounded up. Take suffix maxima and minima for the new upper and lower rates, respectively, and prefix lower or upper bounds for the old $k$ according to its parity. If the new level is below $0.54$ or the new remaining level is below $0.027$, the rates are $75,0$.

## 4. Exceptions to the default rule

Sort the exponents $x_1\ge x_2\ge\cdots$, using zero for missing ones.

**A large individual factor.** The cases $x_1>R_0$ and $x_2>T_0$ are disjoint, with $e\le8$. In each take $x$ to be the indicated coordinate and $u=s-x$. Use cells of width $1/10000$ in $s,u$. Superscripts $+$ denote upper endpoints and levels are rounded down to the mesh.

* For $x=x_1$ try $z=\min(z_0,0.9999-x^+)$. The remaining factors sum to less than $0.179$. If $x^+\le1/2$ also try the largest $z\le0.611$ with $x^+/2\le T(z)$ and $2(s^+-R(z))\le T(z)$. Use the better level. The second option can require expansion of the largest prime, as described below.
* For $x=x_2$ take the largest $z\le z_0$ with $x^+\le T(z)$. Put that factor in the first group. The others sum to at most $9/16-0.2321<R_0$.

In the second option for $x_1$, keep all comparisons and cofactor sieve decisions on the original product. Replace the largest prime indicator at $P$ by $\Lambda(P)/\log P$ and use the order-two [Heath–Brown identity](https://www.cambridge.org/core/journals/canadian-journal-of-mathematics/article/prime-numbers-in-short-intervals-and-a-generalized-vaughan-identity/D6C21FF61C1489E5856AA5ED276CB0A9) for $P\le\sqrt X$,
$$
 \Lambda=2\log*\mu_{\le Z_*}-\log*\mathbf1*\mu_{\le Z_*}*\mu_{\le Z_*},
 \qquad Z_*=\lfloor X^{1/4}\rfloor .
$$
Indeed the difference from $\Lambda$ is supported at $(Z_*+1)^2$ and above by expanding $\Lambda*(\mathbf1_{\{1\}}-\mathbf1*\mu_{\le Z_*})^{*2}$. Prime powers beyond the primes are negligible both in harmonic measure and on the rough support by the squareful estimate. No arbitrary prime subset condition is imposed on this position.

If one variable remains larger in exponent than $R(z)\ge0.38895$, it is an unrestricted integer or logarithm variable. Use [the long variable estimate](CENTER_SIEVE.md#3-a-long-unrestricted-integer-variable) with the other factors, including sieve factors, in the complementary product. For each decomposition of that product all comparisons on the long variable give intervals and the logarithmic weight is smooth. The rough test on the full number automatically restricts this variable, and the main term restores the same restriction. Otherwise the second largest of the newly split factors has exponent at most $x_1/2$, and the other original factors sum to less than $0.179$. The grouping criterion of §2 now applies. The sign parts of the identity can be estimated separately in center norm, and the identity recombined in the main term. Smooth weights in logarithmic coordinates may be frozen on a fine fixed mesh with the rough support error of §2, or on a polylogarithmic mesh with negligible error.

The first large-factor case has density $m_{e-1}(u)/x$ for $e\ge2$, and measure $ds/s$ for $e=1$. In the second case there must be another factor at least $x$. Bound its reciprocal by $1/x$ and integrate the remaining $e-2$ coordinates. This gives at most $M_{e-2}(u-x)/x^2$ for $e\ge3$, and $1/(xu)$ for $e=2$.

To bound the coefficients at fixed $s,u$, extremize the remaining coordinates with their given total. By piecewise linearity all but at most one are at the lower endpoint or marking knots. Relaxing the ordering only enlarges the bounds. As $u$ varies the additional breakpoints are sums of knots or $u=s-p$. All knots are mesh points. Along these lines or the cell edges, at most one coordinate varies with $s$ with slope one. Linear interpolation from the four corners has absolute error at most $\sum |c|/(4hn^2)$ from the quadratic terms. In the one-coordinate case use the ordinary linear interpolation. This gives a total increase below $0.005481$ by (4).

**Signs in the remaining region.** Here $x_1\le R_0<31/80$. Fix all but one coordinate at $v,31/80$ or a marking knot as above. Check the extrema of the remaining piecewise quadratic, including interior critical points. The coefficients $g_e$ are nonnegative except possibly $g_8$, which is at least $-0.00403$ and nonnegative when $x_1\le27/80$. Charging the possible shortfall at the full upper rate costs at most
$$
             0.00403\cdot75\,\frac{80}{27}
                      \frac{40^7(0.05)^8}{7!\,8!}<0.00000003 ,
$$
by choosing the largest coordinate and using the simplex volume with slack $S_8-27/80-7v=0.05$.

**Three or four coordinates.** Grouping can now fail only when $s>1/2$, with at least three factors. For $e=3,4$ take $n=1600,800$ respectively and enumerate decreasing $j_i=\lfloor nx_i\rfloor$. Skip cells where some subset and its complement fit at upper endpoints in $T_0,R_0$. Partial enumeration can stop when a chosen subset already has sum between $S_e-R_0$ and $T_0$ throughout the cell. Try all subsets on remaining cells and take the largest admissible level for their upper endpoints. Bound $g_e$ at total-exponent mesh points by taking for each $H_e$ the larger value at the two coordinate endpoints, then use piecewise linearity and convexity of the maximum. The measure of a cell is at most $1/(\prod_i j_i\prod_j m_j!)$ where $m_j$ are the multiplicities of equal integer parts. The respective costs in (4) are below $0.000519$ and $0.000401$.

**At least five coordinates.** If those above $d_e=R_0+T_0-S_e$ fit, place the rest greedily. Indeed the available total is at least $d_e$ plus the current size. Hence failure requires at least three large coordinates of total above $1/2$, leaving $l\le2$ small ones. Enumerate only the large ones with $n=480$ for $e=5$ and $320$ otherwise. The omitted small-coordinate measure is at most
$$
          \frac1{(l!)^2}\left(\frac{S_e-\sum_i j_i/n-lv}v\right)^l .
$$
Charge unresolved boxes at $75$ in even orders and the old lower rate bounded by $23$ in odd orders. The list Ufee in the program bounds $g_e$ above by $u_e(S_e-s)$ for $s\ge1/2$. To check, bound $H_e(s,x)/(x-v)$ by its maximum at the marking knots and $31/80$ or by zero if larger. Multiply by $S_e-ev$ and add $G_e(s)$. The resulting function is convex between breakpoints in $s$, so test each breakpoint. This last cost is below $0.000147$.

The large-factor rate and density bounds round up to units of $10^{-6}$ before taking products rounded up at $10^{-7}$. The three- and four-coordinate cell costs round up at $10^{-15}$. In the vectorized signed 64-bit calculations the large-factor quantities before multiplication are at most $10^9$ and $4\cdot10^8$, with fewer than $10^6$ cells in a block. The small-cell denominators are at least $(n/40)^e$. The common denominator for weights at mesh points is $10^7 n(36n/80)$, with the integer ranges given by WEIGHTS. Block totals are combined with arbitrary-precision integers. From (3) and the five additions,
$$
 U<2.354847+0.005481+0.00000003+0.000519+0.000401+0.000147<2.3614 .
$$

## 5. The negative part

For the second bound in (2), fixed-modulus prime counting gives
$$
 \lim_X\mathbb E\mathcal A(N_D)
 =\sum_{k=2}^{39}\frac1{k!}\int_{\substack{x_i\ge v\\\sum_i x_i=1}}
            \frac{(-D(\mathbf x))_+}{\prod_i x_i}\,dx_1\cdots dx_{k-1}.
$$
Here $D(\mathbf x)$ is the same sum over subsets of the $k$ coordinates. To justify the integral, count ordered tuples of distinct prime factors. Fix the first $k-1$ with product $d$ and use the prime number theorem in the required unit class on $[X/d,2X/d)$ for the last one. After normalization its main term is $1/(d(1-\log_X d))$. The last exponent varies by $O(1/Y)$ and the boundary strip at $v$ has limiting measure zero. The other coordinates give $dx_i/x_i$ by partial summation. This proof also gives the rough cofactor density used in §2, by summing over its possible numbers of prime factors. That sum is $\omega(u/v)/v$ at total exponent $u$ by the convolution recurrence in §3. The term $k=40$ has limiting volume zero, and $k=1$ requires no repair.

For each row $|g_e|<6$, as seen by using the absolute coefficients and bounding the sum of $(x_i-p)_+$ by $(S_e-p-(e-1)v)_+$. The cost for $k\ge17$ is at most $6\sum_{k=17}^{39}2^k m_k(1)<0.000127179$. For $k=2,\ldots,16$ the successive mesh denominators are
$$
 800,\ 1200,\ 800,\ 520,\ 320,\ 240,\ 200,\ 160,\ 120,\ 80,\ 80,\ 80,\ 40,\ 40,\ 40 .
$$
Write $nx_i=j_i+y_i$ with $0\le y_i\le1$. Enumerate nondecreasing integer parts $j_i\ge n/40$ where $r=n-\sum j_i\in[1,k-1]$. The slice $\sum y_i=r$ has volume $V=f_k(r)$ in the first $k-1$ coordinates, now using $f_k$ for the convolution of $k$ unit interval indicators,
$$
 f_k(w)=\frac1{(k-1)!}\sum_{0\le l<w}(-1)^l\binom kl(w-l)^{k-1}
 \qquad(0<w\le k).
$$
Use zero outside this interval. In uniform probability on the slice set $\rho=r/k,\ Y_i=y_i-\rho,\ v_0=\operatorname{Var}(y_i)$. For a proper nonempty subset $I_0$ of size $e$, the sum $u=\sum_{i\in I_0}y_i$ has mean $\mu=e\rho$ and density $f_e(u)f_{k-e}(r-u)/V$. Truncated moments through degree two are rational polynomial integrals.

**Affine approximation.** In $-D$ let $\sigma=(-1)^{e+1}$, $l=\sum_{i\in I_0}j_i$ and $s=(l+u)/n$. The marking knots in the individual coordinates are on mesh lines. Thus the subset contribution is
$$
 \begin{aligned}
 &\sum_{i\in I_0}\big(F_i(u)+Y_i C_i(u)\big),\\
 F_i(u)&=\sigma\big(G_e(s)/e+H_e(s,(j_i+\rho)/n)\big),\\
 C_i(u)&=(\sigma/n)\,\partial_x H_e(s,(j_i+\rho)/n).
 \end{aligned}
$$
Both functions are piecewise linear in $u$. Approximate $F_i$ at $\mu$ by its right tangent. To bound the error from above retain only positive slope jumps times the nonnegative residual
$$
              (u-z)_+-(\mu-z)_+-\mathbf1_{z\le\mu}(u-\mu).
$$
Integrate it with the truncated moments. For $C_i$ retain $C_i(\mu)$ only. The absolute error multiplied by $|Y_i|$ has expectation at most $\sqrt{v_0\,\mathbb E(C_i(u)-C_i(\mu))^2}$. The square includes the signed cross terms. We obtain
$$
       -D\le m+\sum_i b_iY_i+E,\qquad E\ge0,\quad\mathbb E E\le h .
$$
Exchangeability and the fixed sum give
$$
 v(b)=\operatorname{Var}\left(\sum b_iY_i\right)
     =\frac{v_0}{k-1}\left(k\sum b_i^2-\left(\sum b_i\right)^2\right).
$$
For $V'=v(b)$ and $Z=(m+\sum b_iY_i)_+$ we have $\mathbb E Z\le\phi=(m+\sqrt{m^2+V'})/2$ by Cauchy, and $\operatorname{Var}(Z)\le V'$ by the Lipschitz property of positive part.

**Reciprocal weights.** Write $\ell_i=\log(1+1/j_i)$. Concavity of the logarithm gives
$$
 \frac1{\prod(j_i+y_i)}\le B e^L,\quad
 B=\prod_i[j_i^{1-\rho}(j_i+1)^\rho]^{-1},\quad
 L=-\sum_i\ell_iY_i,\quad d=\max L=\rho\sum_i\ell_i-\sum_{i>k-r}\ell_i .
$$
Taylor's formula and $\mathbb E L=0$ give $\mathbb E e^L\le1+e^d v(\ell)/2$. Also $\operatorname{Var}(e^L)\le e^{2d}v(\ell)$. Use Cauchy on the covariance with $Z$ and $e^L E\le e^d E$. Including all permutations and the $1/k!$ factor, the cost per cell is at most
$$
 \frac{nVB}{\prod_j m_j!}
 \left[\left(1+\tfrac12 e^d v(\ell)\right)\phi+
         e^d(\sqrt{v(\ell)V'}+h)\right].                             \tag{5}
$$

## 6. Reproducing the bounds

Run `python check_marked_center.py` with assertions enabled, NumPy and a Clang or GCC supporting signed 128-bit integers. The script builds the companion C program in a temporary directory. The enumeration can take several minutes or longer on a single core.

The affine tables use scale $10^8$ and round all intercepts, slopes and costs upwards. At fixed $l$ and within one marking interval, the intercept and both slopes are affine in $j_i$. The cost from positive jumps is convex and the square root term independent of $j_i$. Linear interpolation of upper endpoint values with upward rounding is therefore valid. Add $2(e+1)$ units per coordinate to the intercept to cover both slope roundings on potentially negative deviations.

Round the individual factors of $B$ upward by comparing integer $k$-th powers. Accumulate $B/\prod m_j!$ upward in units of $10^{-22}$. Compute a log interval of width $10^{-8}$ using the inverse hyperbolic tangent series at $1/(2j_i+1)$ with geometric tail. Use upper endpoints for the sum of squares and lower endpoints for the subtracted square of the sum. Round $d$ up to a multiple of $1/200$ and use repeated multiplication from a Taylor bound of degree five with geometric tail. Floating square roots serve as initial guesses checked by integer squares. The C program rounds (5) without the factor $V$ up to $10^{-15}$. It uses range checks on the affine data and indices, signed 128-bit products for the large squares, and factors at most $10^{16}$ and $10^{22}$ in the last multiplication with $n$ included.

The finite part is below $0.211099679$, including less than $0.176342051$ from $k=4$. With the tail the total is below $0.211226857$, giving (2). These calculations certify only the finite bounds. The distribution arguments, limiting densities and passage to (1) are mathematical arguments outside the programs.
