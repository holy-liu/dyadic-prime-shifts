# Two divisor cutoffs of total exponent below 13/12

We give a power saving for the discrepancy from the complete-period prediction of two shifted Möbius divisor sums. The shift may grow as fast as $X^{2/3}$. The proof combines [two bounds for the same reciprocal sum](RECIPROCAL.md) with a decomposition on the **longer** of the two divisors. This choice allows unequal exponents.

The method draws on [Pouly, §3.2](https://hexagonmath.org/pdf/2611.01206v1#page=9), who studies a shift of 2 in a limiting distribution of divisor coordinates. In the square with both coordinates at least $1/2$, the condition there is $7\min(x,y)+6\max(x,y)<7$. We obtain $x+y<13/12$ there, extending the equal-coordinate boundary from $7/13$ to $13/24$. This uses [Pascadi's spectral estimate, Corollary 4.5](https://arxiv.org/pdf/2611.34917#page=35). These comparisons concern the indicated arguments in the linked preprints. We make no priority claim.

## 1. Result

Let $I=[X,2X)$, let $0<|h|\le X^{2/3}$ be an integer, and let $J$ be any interval with $J,J+h\subset I$. Write $|J|$ for its real length. For
$$
     0\le\sigma,\tau\le 7/12,\qquad \sigma+\tau<13/12
$$
take $D\le X^\sigma$, $E\le X^\tau$. There is $\delta>0$, depending only on the exponent bounds, such that
$$
 \boxed{\displaystyle
 \sum_{n\in J}\sum_{\substack{d\mid n\\d\le D}}\mu(d)
              \sum_{\substack{e\mid n+h\\e\le E}}\mu(e)
  = |J|\sum_{\substack{d\le D,\ e\le E\\(d,e)\mid h}}
                     \frac{\mu(d)\mu(e)}{[d,e]}
       +O_{\sigma,\tau}(X^{1-\delta}).}                              \tag{1}
$$
Here $[d,e]$ is the lcm. By partial summation one can attach a multiplier to each divisor, at the cost of the product of the two bounds for supremum plus total variation. This includes the standard truncated logarithmic weight. The power saving is uniform for exponent pairs in a fixed compact subset of the stated region.

There are two applications in this repository. [The logarithmic weights](TRUNCATED_LAW.md) give the mixed Gaussian moments of a family of arithmetic weights beyond the square root. [The support theorem](MOVING_DEFECT.md) gives an exponential decay estimate in the order of two generalized von Mangoldt functions. Neither settles the correlation at order one.

## 2. The first completion

We give the exponent calculation in detail. Letters for the lengths in [the reciprocal bounds](RECIPROCAL.md#1-the-two-estimates) retain their meaning. All $O(\epsilon)$ changes in exponents below may be made arbitrarily small. Take a smooth approximation $w(n/X)$ to $\mathbf1_J$ by convolution at scale $X^{-\epsilon}$ in the rescaled variable. The boundary error is $O(X^{1-\epsilon+o(1)})$ by the divisor bound and $\int w=|J|/X$. For short $J$ this still works. Its transform satisfies $|\widehat w(y)|\ll_A (1+X^{-\epsilon}|y|)^{-A}$ for any fixed $A$, and $\widehat w$ and its first few derivatives are uniformly bounded.

Write $g=(d,e)$, so $g\mid h$ in the contributing terms. There are $X^{o(1)}$ choices for $g$. Remove nonsquarefree $g$. Put $d=gz$, $e=gq$ with $(z,q)=1$ and $(zq,g)=1$. On dyadic boxes write $z\asymp Z$, $q\asymp Q$. If necessary interchange the positions, replacing $h$ by $-h$ and translating the test, so $Z\ge Q$. Write
$$
       Z=X^u,\quad Q=X^v,\quad g=X^w,\quad s=u+v,\quad k_0=s+w-1.
$$
In exponents, $w$ denotes $\log_X g$, distinct from the smooth function. We have $v\le u$, $u+w\le7/12$, $s+2w\le\sigma+\tau$, up to $O(1/\log X)$ if a dyadic endpoint is used. The coefficients are $\mu(z)\mu(q)$ with the fixed coprimality and interval restrictions.

With $n=gzj$ the congruence on $j$ is $j\equiv-(h/g)\bar z\bmod q$. Poisson summation gives
$$
       \frac X{gzq}\sum_{k\in\mathbb Z}
           \widehat w\left(\frac{kX}{gzq}\right)e_q(-k(h/g)\bar z).
$$
The zero frequency is exactly the corresponding term on the right of (1). For a translated test use the transformed translate in this same formula. Truncate at $|k|\ll X^{k_0+2\epsilon}$ with negligible error. Thus for exponent purposes $k_0\ge0$ up to $O(\epsilon)$. In particular $Q$ is large on the remaining blocks. Treat signs separately.

All the remaining smooth factors separate with cost $X^{O(\epsilon)}$. For example in a dyadic block of $k$ use Fourier inversion on a bounded interval of $\log(|k|/K)-\log(z/Z)-\log(q/Q)$ after a smooth extension. Two derivatives cost $O(X^{4\epsilon})$, giving the required bound on the integral of the absolute transform. Inserting a dyadic partition changes the number of blocks by a power of $\log X$. Each twist of a product is a product of twists.

## 3. Splitting the larger modulus

For clarity write $U=Z^{1/3}$, $\mu_0=\mu\mathbf1_{[1,U]}$, $\mu_1=\mu-\mu_0$. The identity
$$
       \mu=2\mu_0-\mathbf1*\mu_0*\mu_0+\mathbf1*\mu_1*\mu_1
$$
follows from $\mathbf1*\mu$ being the convolution identity. Here $\mathbf1$ is the constant arithmetic function. The first term vanishes in the large blocks. In the second term group the two short variables into $r$. When $r\le U$ this gives a free variable $l$ with $z=rl$.

In that case keep the original smooth weight and sum incomplete reciprocals over $l$. For each $k$, after summing over $q$ and $r$ the cost before the common factor $X/(gZQ)$ is
$$
                     \lesssim X^{O(\epsilon)}(Z+Q^{3/2}U).           \tag{2}
$$
Indeed the classical completion bound for one interval of length at most $O(Z/r)$ is $\lesssim (k h/g,q)(1+Z/(rq))+\sqrt q$ when $(r,q)=1$. To see this, remove complete periods by the Ramanujan sum and complete the remainder by finite Fourier inversion and the Weil bound. The zero term is bounded by the gcd and the nonzero terms cost at most $q^{1/2+o(1)}$ by summing $(j,q)^{1/2}/j$ over $1\le j\le q$. See also [Pascadi, Lemma 2.4](https://arxiv.org/pdf/2611.34917#page=7). The condition $(l,g)=1$ is imposed by summing over divisors of $g$ and rescaling. A divisor that is not a unit modulo $q$ gives an empty sum. Smooth variation costs $X^{O(\epsilon)}$ by partial summation. Finally $\sum_{q\asymp Q}(k h/g,q)\lesssim Q$ since the numerator is a nonzero integer of polynomial size. This proves (2). Summing over frequencies cancels the power of $X$ in the common factor. Both exponents are strictly below one since
$$
        u\le7/12,\qquad 3v/2+u/3\le11s/12\le143/144 .
$$

For $r>U$ both $r$ and its complementary factor are $\gg Z^{1/3}$, since $r\le U^2$. In the last convolution group the free variable with one of the two factors $>U$. In either case, after dyadic splitting, write $z=lm$ with $l\asymp T$, $m\asymp M$, $T\ge M$, $TM\asymp Z$. The two coefficients factor and are divisor bounded. Coprimality with $g$ is imposed separately. A product cutoff on $lm$ separates at cost $X^{o(1)}$ by truncated Perron inversion with half-integer endpoints and height $X^{10}$. Indeed over the polynomial ranges here $lm\ll X$, the pointwise truncation error is $O(X^{-8})$ on the line $1/\log X$, with kernel integral $O(\log X)$ after absolute values. One may alternatively use smoothed Fourier inversion in $\log(lm)$ resolving the gap between consecutive integers.

We can now use (1) or (2) of [the reciprocal estimates](RECIPROCAL.md#1-the-two-estimates). Put $a=\log_X M$ and $t=\log_X T=u-a$ up to $O(1/\log X)$. The following calculation is on the closed set after ignoring vanishing or $O(\epsilon)$ losses:
$$
 \begin{gathered}
     0\le w,\qquad v\le u,\qquad u+w\le7/12,\qquad
     1\le s+w,\qquad s+2w\le \sigma+\tau<13/12,\\
                      u/3\le a\le u/2 .
 \end{gathered}                                                       \tag{3}
$$
Use $K\le X^{k_0+2\epsilon}$ and $|H|=|h|/g\le X^{2/3}$. Where (1) of that note is used, each bound after restoring the factor $K$ is nondecreasing in $K$. The same holds for its (2). Thus the top length suffices. The total trivial exponent with the Poisson prefactor included is $s$.

## 4. The two ranges

**For $a\le 1/4$ use the spectral estimate.** We have $a\ge11/72$ since $w\le1/12$ and $u\ge(1-w)/2$. Also
$$
     t-v\le 5u/3+w-1\le-1/36,\qquad
     0<u+a-v=t+2a-v\le2a.
$$
Thus $T\ll Q$, $N=TM^2/Q\gg1$, and $|H|K/(TMQ)\ll X^{-1/3+O(\epsilon)}$ by $H=h/g$.

Taking square roots in the spectral estimate, the two elementary terms give exponents
$$
       s-(a+k_0)/2\le139/144,\qquad s-u/2\le13/16 .
$$
With $x_+=\max(x,0)$ the spectral term gives
$$
 \begin{aligned}
   E&=\frac{3(s+a)}4+\frac{(2/3+k_0-3a)_+}8
                               +\frac7{128}(s-5a)_+\\
    &\le\frac{3s}4+\frac3{16}-\frac{13}{128}(1/4-a)<1 .             \tag{4}
 \end{aligned}
$$
Indeed $k_0\le1/12$, so the two positive parts are bounded respectively by $3(1/4-a)$ and $5(1/4-a)$. The use of the whole dyadic level average is what keeps the last term this small.

**For $a\ge1/4$ use the fourth moment.** Now $k_0+t-v=2u+w-1-a\le-1/12$. Both terms in (2) of the reciprocal estimates must be kept, since the split divisor was the longer one. Their exponents are
$$
    \frac{1-w+2u+4v-a}4<1,\qquad
    \frac{1-w+3s-u+a}4\le191/192.                                  \tag{5}
$$
For the first use $2u+4v\le3s$. For the second use $u-a\ge u/2\ge s/4$.

The gaps from 1 in (4)–(5) are uniform with $\sigma+\tau$ bounded away from $13/12$. All the exponents and length tests are continuous on the compact parameter sets, so one can first fix the gap and then use sufficiently small $\epsilon$ throughout the proof. This treats also the blocks with $-2\epsilon+O(1/\log X)\le k_0<0$. The boundary error remains power saving, completing (1).

[Lean](RegionChecks.lean) verifies the exponent inequalities. An [independent rational calculation](check_region.py) checks the vertices of the two closed regions, including their common boundary, and tests the finite period formula. These checks leave the analytic input and the summation estimates as written arguments.
