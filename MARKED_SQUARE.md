# A single extra penalty and a marked Selberg square

This supplies the two inequalities in [the directional calculation](JOINT_CHANNELS.md#3-two-inequalities-with-retained-terms). The notation $T_\pm,A,B,x_\pm,\Gamma,H,H_1$ is from that note. We use the [distribution estimates and normalization](EVEN_SIEVE.md#1-distribution-inputs) there and in the preceding sieve calculation. In particular the partner of the tested integer is a prime at displacement $\pm2h$.

## 1. Switching off the extra penalty

Take
$$
 z=203/2000,\quad a=141/500,\quad l=3/10,\quad \alpha=2a.
$$
On $X^z$-rough integers let $k$ count distinct prime factors below $X^l$. Use weight
$$
 D_*(x)=1-\frac{k}{2}
  -\mathbf1_{k=1}\sum_{\substack{p\mid x\\X^z\le p<X^{a/2}}}
                           (1/2-\log_X p/a)
$$
and zero elsewhere. The additional penalty vanishes when two or more marks are present. Let $J_3$ be its positive part on distinct triples. As in [the variable-penalty sieve](EVEN_SIEVE.md#2-a-variable-penalty), except for negligible repeated factors we have
$$
                       B+\alpha P\ge\alpha(D_*-J_3+\Gamma).          \tag{1}
$$
Indeed for one mark of exponent $u$ the weight is $\min(1/2,u/a)$, and an unmarked sifted semiprime has smaller exponent at least $l\ge a$. At least four factors on the sifted support require two marks because $z+3l>1$. When $k\ge2$ the contribution is $1-k/2\le0$, exactly canceled on the selected set by $\Gamma$. Replacing the base $x$ by $X$ in the semiprime logarithm costs $o(1)$ in the normalized correlation by the [two-block comparison](EVEN_DETERMINANT.md#3-transferring-the-whole-table), since $B$ occurs on the left. On the right any repetitions on the rough support affect $O(X^{1-z})$ integers.

Use the [linear sieve](https://ford126.web.illinois.edu/Sieve_methods_notes_part6.pdf#page=1) at level $\sqrt X/Y^D$ with sufficiently large fixed $D$. In the notation of [equation (3) of the previous calculation](EVEN_SIEVE.md#2-a-variable-penalty), keep $f,T_3$ and replace $g$ by
$$
 g_*=\int_z^l
 \frac{1+J_0((1/2-u)/z)+2(1/2-u/a)_+}{u(1/2-u)}\,du,\qquad
 J_0(v)=\int_1^{\max(1,v-2)}\frac{\log t}{1+t}\,dt .               \tag{2}
$$
The first two numerator terms are the half-penalty on every mark. To bound the last term, fix $p$ of exponent $z\le u<a/2$. With exactly one mark the cofactor $x/p$ has no prime divisor below $X^l$, apart from the discarded repetitions. Sieve this cofactor at level $\sqrt X/(pY^D)$. The primes in the sieve other than $p$ have the original density $1/(\ell-1)$ away from $2h$. Omitting $p$ changes the leading product by $1+O(X^{-z})$. The new parameter $(1/2-u)/l+o(1)$ lies strictly between one and three, where the upper sieve has **no** $J_0$ term. The marked errors still have bounded multiplicity. This saves the integral of $2(1/2-u/a)_+J_0((1/2-u)/z)/(u(1/2-u))$ compared with charging the full penalty at the smaller sifting exponent.

The positive triple weights have not changed. By [switching](EVEN_SIEVE.md#1-distribution-inputs), $T_\pm(J_3)\le4T_3+o(1)$. The [rational calculation](check_joint_channels.py) gives
$$
 f\ge5.519786,\quad g_*\le3.770501,\quad 4T_3\le1.429485,\qquad
             8a(f-g_*-4T_3)\ge0.721473 .
$$
The last bound uses unrounded intervals. The code uses 40,000 subdivisions as in [the preceding interval calculation](EVEN_SIEVE.md#6-reproducible-bounds), bounding the two penalty terms separately. Consequently (1) gives the lower estimate with $c=0.7214/4$.

## 2. Responses to the prime factors

Put $r=819/1000$. For $v(t)=\sum_{i=1}^9 v_i t^i$ use
$$
 \begin{aligned}
 10^5(v_1,\ldots,v_9)={}&(-440532,\ 4944195,\ -36465914,\\
  &162757535,\ -450979465,\ 779858631,\\
  &-817029482,\ 473583987,\ -116258377).
 \end{aligned}
$$
The polynomial was chosen by numerical minimization. The proof uses only these coefficients. For a finite list of prime exponents $u_i=\log_Xp_i$ and a subset $S$ let $t_S=4\sum_{i\in S}u_i$. Define
$$
 \begin{aligned}
 L(S)&=(1-t_S)_+\left[
 r+\sum_{i\in S} v(4u_i)
   +\sum_{j=1}^9 v_j\,\frac{(1-t_S)_+^j-1}{j(j+1)}\right],\\
 \Psi&=\sum_S(-1)^{|S|}L(S),\qquad
 \Psi_0=\sum_S(-1)^{|S|}(1-t_S)_+ .                               \tag{3}
 \end{aligned}
$$
These are used on $\mathcal C$ with the actual exponents. On primes the responses are $r,1$. On squarefree semiprimes of smaller exponent $u$ put $t=\min(4u,1)$. Their responses are $h(t),t$, where
$$
 h(t)=rt-(1-t)v(t)+\sum_{j=1}^9v_j
                   \frac{(1-t)-(1-t)^{j+1}}{j(j+1)}.              \tag{4}
$$
Here $h(t)$ is a polynomial, separate from the displacement $h$. Only the empty set and possibly the smaller prime occur. Define $J_1$ on distinct odd semiprimes by $h(t)t$, zero elsewhere.

## 3. Realizing the responses by a single square

Use the [Selberg diagonalization](MIDPOINT_SAMPLING.md#2-a-short-nonnegative-upper-weight) with squarefree support away from $2h$, local density $g(p)=1/(p-1)$, $\rho(p)=1/(p-2)$ and $G(Z)=\sum_{d\le Z}\rho(d)$, with multiplicative extension on this support. Set $Z=X^{1/4}/Y^D$. For any fixed real $\lambda$ define
$$
 \begin{aligned}
 V(d)&=r-\sum_j\frac{v_j}{j(j+1)}
                  +\sum_{p\mid d}v(4\log_X p),\\
 \xi_d&=\frac{\mu(d)\rho(d)}{G(Z)}(V(d)+\lambda),\\
 \lambda_d g(d)&=\sum_{\substack{j\le Z\\d\mid j}}\mu(j/d)\xi_j,\qquad
 S_\lambda(x)=\sum_{\substack{d\mid x\\d\le Z}}\lambda_d.
 \end{aligned}
$$
The sum of the arguments of $v$ on $d$ is at most one. Since $v(t)=O(t)$, the functions $V(d)$ and the coefficients $\lambda_d$ are bounded for fixed $\lambda$, the latter by comparison with the absolute coefficients of the unmarked optimal square. Möbius inversion gives $\sum_{d:j\mid d}\lambda_d g(d)=\xi_j$. Thus the quadratic main term before the factor $Y/\mathfrak S(2h)$ is
$$
       \sum_{j\le Z}\xi_j^2/\rho(j)=
            G(Z)^{-2}\sum_{j\le Z}\rho(j)(V(j)+\lambda)^2 .
$$
The discrepancy is $o(1)$ after normalization by the [Bombieri–Vinogradov estimate with divisor multiplicities](EVEN_SIEVE.md#3-a-square-that-covers-most-semiprime-weights). This is a square **on the partner of a prime**. Its divisor moduli are at most $Z^2$.

Here are the limiting moments. Under probabilities $\rho(d)/G(Z)$, the expectation of the sum of $v$ over prime divisors tends to $\int_0^1v(t)(1-t)\,dt/t=\sum_jv_j/(j(j+1))$. The diagonal in the second moment uses $v(t)^2$ instead. The ordered distinct pairs use the integral of $v(t)v(s)(1-t-s)_+/(ts)$ over the unit square. In particular
$$
 \begin{aligned}
 \nu=r^2+\sum_{i,j=1}^9 v_i v_j\left[
 \frac1{(i+j)(i+j+1)}
 +\frac{(i-1)!(j-1)!}{(i+j+1)!}
 -\frac1{i(i+1)j(j+1)}\right].
 \end{aligned}                                                       \tag{5}
$$
The first moment of $V$ is $r+o(1)$ and the second is $\nu+o(1)$.

To verify the integral passage, first take primes above $X^\eta$ for fixed $\eta>0$. For each selected prime divisor or distinct pair of product $m$, the remaining sum has cutoff $Z/m$ and excludes the primes of $m$. By the [uniform asymptotic for $G$](EVEN_SIEVE.md#3-a-square-that-covers-most-semiprime-weights), the ratio to $G(Z)$ is $(1-4\log_X m)_++o_\eta(1)$, setting the sum to zero above $Z$. The finitely many exclusions change this by $o_\eta(1)$. More precisely the probability of divisibility is this ratio times $\rho(m)$. Mertens on the fixed power intervals gives the integrals, since primes of $2h$ there have negligible reciprocal sum. Prime marks below the cut have total expected absolute contribution $O(\eta)+o(1)$ by $\sum_{p\le X^\eta}\rho(p)|v(4\log_X p)|\ll\eta+o(1)$, excluding $p=2$. Boundedness gives the same control in second moments.

For a fixed subset with product $d$ of primes above $X^\eta$, inversion gives
$$
 \lambda_d=\frac{\mu(d)\rho(d)}{g(d)G(Z)}
         \sum_{\substack{j\le Z/d\\(j,d)=1}}\rho(j)(V(dj)+\lambda).
$$
For $d\le Z$, $\rho(d)/g(d)=1+o_\eta(1)$, including $d=1$. Write $w=(1-4\log_Xd)_+$. With the same argument the constant part gets factor $w$ and the new marks from $j$ contribute $\int_0^w v(t)(w-t)\,dt/t=\sum_i v_i w^{i+1}/(i(i+1))$. Convergence is uniform in $w$ by the uniform estimate for $G$, or by a fixed mesh and the Lipschitz property of $(w-t)_+$. For $d>Z$ the limiting coefficient is $o(1)$ in the sliver where $w>0$. Thus $S_\lambda=\Psi+\lambda\Psi_0+o_\eta(1)$ on the retained rough squarefree profiles. Primes of $2h$ cannot divide a tested integer paired with a prime larger than $2h$.

Combining the normalization $Y/(\mathfrak S(2h)G(Z))=4+o(1)$ with (5) yields
$$
                  T_\pm(S_\lambda^2)
                    =4(\nu+2r\lambda+\lambda^2)+o(1).             \tag{6}
$$
Here and below $D$ can be fixed sufficiently large. All individual estimates in (6) can be taken uniform on bounded intervals of $\lambda$ by expanding the quadratic.

## 4. A second profile

In (6) keep primes, squarefree semiprimes with smaller prime at least $X^\eta$, and $\mathcal C$. These sets are disjoint. The counts on fixed rough supports are bounded in the chosen normalization by the two-position upper sieve. Let $Y_\pm$ be the contribution at $\lambda=0$ on these sets in the limit of removing the small cut, evaluated with the explicit responses. Thus it is $r^2 A+T_\pm(H)$ plus the semiprime count with weight $h(t)^2$. The linear coefficient after division by two is
$$
              L_\pm=rA+T_\pm(H_1)+T_\pm(J_1).
$$
Since the coefficient of $\lambda^2$ on the retained side is nonnegative, (6) gives
$$
        Y_\pm+2\lambda L_\pm
            \le 4\nu+8r\lambda+4\lambda^2+o(1).
$$
For the small-cut limit use $h(t)=O(t)$ and the [small-factor estimate](EVEN_DETERMINANT.md#3-transferring-the-whole-table). In detail, at a prime partner a fixed smaller prime $p<X^\eta$ leaves two linear forms in a variable of scale $X/p$, costing $O(U_h/p)$ for $\eta<1/20$, where $U_h=\mathfrak S(2h)X/Y^2$. Weighting by $\log_Xp$ gives $O(\eta)+o(1)$ after normalization. This works also for the cross term and the unmarked profile. All coefficients are bounded, so we can use $\lambda=(L_\pm-4r)/4$ separately in the two directions. This gives
$$
                  Y_\pm+(4r-L_\pm)^2/4\le4\nu+o(1).
$$

On a semiprime the possible deficit from $B$ has profile
$$
       \delta(u)=(2u-h(\min(4u,1))^2)_+,\qquad
       m=\int_0^{1/2}\frac{\delta(u)}{u(1-u)}\,du.
$$
The switched upper bound is $4m+o(1)$ by [the product estimate](EVEN_SIEVE.md#1-distribution-inputs), first at fixed small cut and then by the preceding argument. The change from full prime powers to ordinary primes in $B$ and from base $x$ to $X$ costs $o(1)$ as in [the two-block comparison](EVEN_DETERMINANT.md#3-transferring-the-whole-table). Thus
$$
       x_\pm+r^2 A+T_\pm(H)+(4r-L_\pm)^2/4
                         \le4(\nu+m)+o(1).                        \tag{7}
$$
This is the upper bound used in [the joint estimate](JOINT_CHANNELS.md#4-the-joint-estimate).

## 5. Outward arithmetic

The [script](check_joint_channels.py) evaluates (5) in fractions. On $u\le1/4$ use $t=4u$. The integral there becomes
$$
      \int_0^1\frac{(1/2-h(t)^2/t)_+}{1-t/4}\,dt .
$$
The expression inside the positive part extends to a polynomial at zero. Convert its power coefficients $c_i$ to degree-$n$ Bernstein coefficients $\sum_{i\le k}c_i\binom{k}{i}/\binom{n}{i}$. Subdivide into $2^{10}$ cells by exact midpoint averaging. On each cell the positive part is bounded by the Bernstein polynomial with each coefficient replaced by its positive part. The integral of that polynomial is the cell length times the mean coefficient. Use the right endpoint for the inverse denominator. The code stores common integer denominators and rounds the final contribution from each cell upward.

On $1/4<u\le1/2$ set $w=r^2$. Since $1/2<w<1$ the integral is
$$
          \int_{w/2}^{1/2}\frac{2u-w}{u(1-u)}\,du
               =(2-w)\log(2-w)+w\log w .
$$
The logarithm bounds use the same outward series as [the rectangle script](check_rectangles.py). The resulting upper bounds in millionths are 763331 for $\nu$, 9461 for the first integral and 110447 for the second. Using unrounded fractions together gives $4(\nu+m)\le3.532951<3.53296$. The example profiles and the sign formula in [Section 2 of the joint calculation](JOINT_CHANNELS.md#2-complementary-pairs-and-the-sign-of-the-sixth-layer) are tested separately. Enumeration of profiles makes no assertion about their frequency among shifted integers.
