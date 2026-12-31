# Prime paths with the same middle prime

Let $Y=\log X$, let $I=[X,2X)\cap\mathbb Z$, and let $D=2^j-2^i$ use one uniform exponent from each of the [two bands](README.md#the-question), $i$ low and $j$ high. Denote by $D^{(k)}$ the sum of $k$ independent copies of $D$. Set
$$
 F(n)=\frac Y2\mathbf1_{I\cap\mathbb P}(n),\qquad
 L_k(n)=\mathbb E F(n-D^{(k)}),\quad R_k(n)=\mathbb E F(n+D^{(k)}).
$$
Write $L=0.29L_2+0.71L_3$, $R=0.29R_2+0.71R_3$. Here $L$ denotes a function. For the fixed split statistic $P_X=(2/X)\sum_n F(n)R_1(n)$ put
$$
                   H_X=\frac2X\sum_n F(n)\min(L(n),R(n)).
$$
We prove
$$
       \boxed{\liminf_{X\to\infty}(H_X+0.275P_X)\ge0.111250472.}       \tag{1}
$$
Thus $H_X>0.00125$ at every sufficiently large scale with $P_X\le0.4$. Taking the minimum **before** summing over primes excludes a separation where the left and right counts are supported on essentially disjoint sets of primes.

At these scales there are $\gg X/Y$ middle primes with many distinct smaller **and** larger prime partners. In fact at each of them we can keep $\gg Y$ partners on each side with disjoint, spaced exponent sets. For any two retained partners, every additional signed position formed from the two sets can be required to have a small prime factor. See [the path count and simultaneous exclusions](PATH_SELECTION.md). In particular, the statistics concern sums of **two or three** differences. The question for one difference remains open here.

## 1. The signed test

Use the positive Fourier transform $\widehat J(\xi)=\sum_n J(n)e(n\xi)$ with $e(t)=\exp(2\pi i t)$, $\int'=(2/X)\int_0^1$ and $d\nu_J=(2/X)|\widehat J|^2\,d\xi$. Write $a,b$ for the low and high means of $e(2^i\xi)$ and
$$
   z=a\bar b=\mathbb E e(-D\xi),\quad u=\Re z,\quad
   d=(|a|^2+|b|^2)/2,\quad f+ig=h=0.29z^2+0.71z^3 .
$$
The two translates $R,L$ have multipliers $h,\bar h$. Use a single signed function on the actual primes,
$$
             S(n)=F(n)\operatorname{sgn}(R(n)-L(n)).
$$
The minimum identity gives
$$
      H_X=\int f\,d\nu_F+\int' g\,\Im(\widehat F\overline{\widehat S}).       \tag{2}
$$
Indeed the second term is $-(2/X)\sum_n S(n)(R(n)-L(n))/2$. It is important that $S$ may depend on the prime and the entire system of differences. There is no distribution hypothesis for $S$ in progressions.

## 2. Removing the comparison sequence from the cross term

Use $Z,G=F-Z$ and $\beta$ from [the comparison with odd Ramanujan sums](TWO_DIRECTIONS.md#1-the-comparison-sequence). For $k=2,3$ define
$$
 \Gamma_k=\sum_{q\ {\rm odd,\ squarefree}}\frac1{\varphi(q)^2}
     \sum_{r\bmod q}^{*}
       \left|\frac1{t_q}\sum_{j=1}^{t_q} e(r2^j/q)\right|^{2k},
 \quad t_q=\operatorname{ord}_q2,\quad t_1=1.
$$
We have
$$
 \begin{aligned}
   \int f\,d(\nu_F-\nu_G)&=0.29\Gamma_2+0.71\Gamma_3+o(1),\\
   \int |z|^2\,d\nu_Z&=\Gamma_2+o(1),
   &\int\Re(z^2)\,d\nu_Z&=\Gamma_2+o(1).
 \end{aligned}                                                       \tag{3}
$$
For clarity, the comparison there applies to the same fixed multiples of $\sqrt X$ in the range of shifts, since the deleted endpoints still cost $O(\sqrt X)$ in length. Its [local factor argument](TWO_DIRECTIONS.md#2-two-averages-of-local-factors) applies to the three sums $D^{(2)},D^{(3)},D_1-D_2$. For any odd squarefree modulus fix all but one exponent. The probability of divisibility is at most $1/t_q+O(1/Y)$. For a fixed finite prime set the two bands have the same limiting orbit mean, so either orientation of a difference contributes the same squared modulus. The product expansion and order bound in that argument allow the finite set to increase. The only possible zero is $D_1-D_2=0$. Its probability is $1/(|A||B|)=O(Y^{-2})$ by uniqueness, and its comparison value is $O(Y)$. This proves (3), including the vanishing diagonal error. We use
$$
         \beta<1.304,\qquad \Gamma_2>1.0524,\qquad\Gamma_3>1.0124 .
$$
For $\Gamma_3$ keep 1 and the same nineteen moduli as for $\Gamma_2$ and use the histogram of sums of three powers in [the exact calculation](check_prime_paths.py).

Since $|S|\le F$ and both $d,u$ are averages of shift multipliers with nonnegative coefficients,
$$
 \begin{aligned}
  \int d\,d\nu_S&\le\int d\,d\nu_F\le 2\log 2+3.416\beta+o(1),&
  \int u\,d\nu_S&\le P_X,\\
  \int d\,d\nu_G&\le\log 2+2.416\beta+o(1),&
  \int u\,d\nu_G&=P_X-\beta+o(1).
 \end{aligned}                                                       \tag{4}
$$
The bounds use [the two upper sieves](PAIR_DISTRIBUTION.md) and the diagonal evaluation for $d$ in [the prime comparison](TWO_DIRECTIONS.md#3-the-inequality-for-primes).

Now $2(\Im z)^2=|z|^2-\Re(z^2)$, so (3) gives $\int(\Im z)^2d\nu_Z=o(1)$. Both powers in $h$ have degree at least two. Thus $|g|\le3|z||\Im z|$ and $g^2/d\le9(\Im z)^2$, with value zero at $d=0$. Consequently
$$
   \left|\int' g\,\Im(\widehat Z\overline{\widehat S})\right|^2
            \le \int (g^2/d)\,d\nu_Z\ \int d\,d\nu_S=o(1).          \tag{5}
$$
This justifies using $G$ in the cross term of (2) even though the sign was chosen from the original prime counts. The same reasoning would not justify substituting $h=z$.

## 3. A matrix on two doubling averages

The next section verifies for every frequency and sufficiently long bands that the real symmetric matrix
$$
 \begin{pmatrix}
     0.214d+0.213u+f & g/2\\
     g/2             & 0.063d+0.062u
 \end{pmatrix} \succeq 0 .                                           \tag{6}
$$
Apply this quadratic form to $(\Im\widehat G,\Re\widehat S)$ and $(\Re\widehat G,-\Im\widehat S)$ and add. After integrating, (2) through (5) give
$$
 \begin{aligned}
 H_X+0.275P_X
 &\ge 0.29\Gamma_2+0.71\Gamma_3
  -0.214(\log 2+2.416\beta)+0.213\beta\\
 &\hspace{30mm} -0.063(2\log 2+3.416\beta)+o(1).
 \end{aligned}
$$
The total coefficient of $\beta$ is negative. Substituting the bounds above and $\log 2<0.69315$ proves (1).

## 4. Verifying the matrix on the whole polygon

Every limit point of either average lies in the closed twelve-sided [doubling polygon](DOUBLING_POLYGON.md#1-five-directions) $K$, with zero in its interior. First work on $K^2$. Interchanging $a,b$ only changes the sign of the off-diagonal entries. We can write
$$
          a=\sqrt s\,v,\qquad b=\sqrt s\,t w,\qquad
          0\le s,t\le1,\qquad v,w\in\partial K
$$
after interchanging if needed. Indeed use the larger of the two radial fractions of the boundary as $\sqrt s$, and their ratio as $t$. Divide (6) by $s$, using the polynomial extension at zero. Replace $d,z,h$ in the entries by
$$
  d_0=(|v|^2+t^2|w|^2)/2,\qquad z_0=t v\bar w,\qquad
                       h_0=0.29s z_0^2+0.71s^2 z_0^3 .
$$
On two linearly parametrized edges this has Bernstein degrees at most $(3,3,3,2)$ in the edge parameters, $t$ and $s$, respectively.

Here are details of the [integer certificate](check_prime_paths.py). Store a symmetric matrix as $(A,B,C)$ with **twice** its off-diagonal in $B$. Let $D_0$ clear denominators of all vertices. On one edge with integer endpoints after scaling by $D_0$, the coefficient of index $j$ at degree three is evaluated on a list of $3-j$ left and $j$ right endpoints. The coefficients of $v,v^2,v^3,|v|^2$ are respectively the mean entry, mean pair product, triple product and mean pair dot product, with the appropriate powers of $D_0$ divided out. This follows by expanding the Bernstein basis or taking three independent endpoint choices. Store these with common denominator $T=3D_0^3$. Apply the same rule on the conjugated second edge.

At index $i$ for $t$ the coefficients of $1,t,t^2,t^3$ have numerators $3,i,\binom i2,3\mathbf1_{i=3}$ over 3. At index $l$ for $s$ those of $s,s^2$ are $l/2,\mathbf1_{l=2}$. With these rules the script forms all 192 coefficient triples per edge pair with common positive multiplier $2000\cdot3T^2$. Test $A>0$, $4AC>B^2$ for each. Where the test fails subdivide successively along the four axes at one half, using repeated pair averages and clearing the common power of two. Bernstein basis functions are nonnegative and sum to one, so positive definite coefficient matrices give a positive definite matrix throughout each cell. All 144 ordered pairs pass in 1,211 final cells with maximum depth 11.

This proves strict positivity on the polygon away from $(0,0)$. For actual averages approaching $(0,0)$, both diagonal linear terms are at least $0.001d$ and $|h|\le d^2$. Thus (6) holds for all sufficiently small $d$, including zero. Any other sequence of violations as both lengths tend to infinity would give a nonzero limit in $K^2$ violating strict positivity, which is impossible.

The [Lean checks](PrimePathChecks.lean) cover finite algebra, including the signed comparison, the matrix test, the subdivision identities and the last constant. The enumeration, Fourier analysis, sieve applications and asymptotic statements are separate arguments.
