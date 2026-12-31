# Two divisor sums and the mass at nonzero multipliers

Let $b,W,R,J$ and the order of limits be as in [Order sums](ORDER_SUMS.md). Take the synchronized difference of [Coupled phases](COUPLED_PHASES.md). On a prescribed unit class $r\bmod W$ set
$$
 H=\mathbf1_{[X,2X)\cap(r+W\mathbb Z)},\qquad
 F=(Y/R)H\mathbf1_{\mathbb P},\qquad F_0=F-H,\qquad Y=\log X .
$$
Use the inner product given by summation over all integers times $W/X$, and the same normalization for $d\mu_G=(W/X)|\widehat G|^2d\xi$. Let $U h(n)=\mathbb E_D h(n-D)$ and write $z=\mathbb E e(D\xi)$ and $x=|z|^2$. Every displacement is a multiple of $W$. Let $\limsup_*$ mean first $\limsup_{X\to\infty}$, then $\limsup_{J\to\infty}$, taking the worst unit class if desired.

## 1. The estimates

For every fixed $\eta>0$ and every integer $m\ge0$,
$$
 \boxed{\quad
 \limsup_*\mu_{F_0}(|z|\ge\eta)\le C,\qquad
 \limsup_*\int x(1-x)^m\,d\mu_{F_0}\le\frac{11.5}{m+1}.
 \quad}                                                            \tag{1}
$$
Here $C=5$ using divisor products at two positions of individual length strictly below $X^{1/2}$, together with shorter products at four and six positions. With [the two-group distribution estimate](DYADIC_COMPLETION.md#1-statement-and-first-completion) we get $C=4.37$. In particular
$$
 \lim_{\eta\downarrow0}\limsup_*\int_{|z|\le\eta}|z|^2\,d\mu_{F_0}=0 .
$$
The total mass of $\mu_{F_0}$ is unbounded even at fixed $J$. These conclusions apply to the complex multiplier, without first symmetrizing the step.

## 2. The projection

Work with the following operators $S$. The numbers $w$ and $2s$ are respectively the number of exponent choices per draw of $S$ and the length of a closed walk used in §5.

| $S$ | $w$ | $2s$ | short cutoff $a$ | long set |
|---|---|---|---|---|
| $U$ | 2 | 6 | $0.08$ | through $0.08$ |
| $U^*U$ | 4 | 4 | $\lambda/8$ | through $3\lambda/8$, $0<\lambda<1$ |
| $U^*U$ | 4 | 4 | $0.12499$ | §6 |

Fix a sufficiently small $c>0$. In addition to the ordinary measure use
$$
 V(G)(n)=\frac YR H(n)\mathbf1_{p_{\min}(n)\ge X^c}G(n),
 \qquad \langle G,L\rangle_c=\langle V(G),L\rangle .
$$
All tests below are real. We use squarefree denominators with all prime factors at least $X^c$, including 1. Define
$$
 \tau(q)=\log_X q,\quad L_c=c e^\gamma,\quad
 B_q(n)=\prod_{p\mid q}\frac{1-p\mathbf1_{p\mid n}}{p-1},\qquad
 A=L_c\sum_{q\in\mathcal A} B_q,\qquad Z=L_c\sum_{q\in\mathcal Z} B_q ,
$$
where $\gamma$ is Euler's constant. The short set $\mathcal A$ consists of $\tau(q)\le a$ and the long set $\mathcal Z$ contains $\mathcal A$. In the first two rows it has the indicated upper cutoff on $\tau(q)$. On primes in the interval these sums are constants
$$
           \alpha=L_c\sum_{\mathcal A}1/\varphi(q),\qquad
           \theta=L_c\sum_{\mathcal Z}1/\varphi(q).
$$

For the auxiliary estimates the limits are $X\to\infty$, $J\to\infty$, then $c\downarrow0$, with $\lambda$ fixed. In this order the following hold with $P=\mathbf1_{\mathbb P}$, $v=S h$ and arbitrary $h$ supported on $H$ with $|h|\le D_0$ for any fixed $D_0$:
$$
 \begin{aligned}
  \|P-Z\|_c^2&=1-\theta+o(1),\\
  \langle Z,A v\rangle_c&=\alpha\langle H,v\rangle+o(1),\\
  \|A v\|_c^2&=\alpha\|v\|_2^2+o(1).
 \end{aligned}                                                       \tag{2}
$$
We prove them below. The use of different lengths in the second and third lines is essential to the constants.

Since $\langle P,A v\rangle_c=\alpha\langle F,v\rangle$, Cauchy applied to $P-Z$ and $A v$ gives
$$
      \alpha^2|\langle F_0,v\rangle|^2
                      \le (1-\theta)\alpha\|v\|_2^2+o(1).
$$
By §§3 and 6, $\alpha\to a$ and the upper bounds on $(1-\theta)/\alpha$ in the limit are $11.5,\ 8/\lambda-3,\ 4.37$ in the three rows. Since the tested functions can be chosen independently of $c,\lambda$, we obtain
$$
      |\langle F_0,S h\rangle|^2\le C_S\|S h\|_2^2+o_*(1)               \tag{3}
$$
uniformly over the stated bounded tests, with $C_U=11.5$ and $C_{U^*U}=5$ or $4.37$ after taking $\lambda\uparrow1$ where applicable.

## 3. The one-point computation

The measures placing mass $L_c/\varphi(q)$ at $\tau(q)$ over our rough squarefree denominators tend on compact intervals to Lebesgue measure. To see this, first take all squarefree denominators with masses $1/(Y\varphi(q))$. The summatory estimate
$$
           \sum_{q\le t}\mu(q)^2/\varphi(q)=\log t+O(1)
$$
follows by convolution with $1/n$. The other factor has prime and prime-square coefficients $1/(p(p-1))$ and $-1/(p(p-1))$, zero at higher powers, with absolutely summable logarithmic moment and total sum one. Thus these unrestricted measures converge to Lebesgue measure. Splitting off primes below $X^c$ gives the convolution of the rough measure with a probability distribution times
$$
                \frac1{Y L_c}\prod_{p<X^c}(1-1/p)^{-1}=1+o_X(1)
$$
by Mertens. The extra nonnegative displacement is the sum of $\log_X p$ included independently with probability $1/p$, hence has mean $c+o_X(1)$. The rough mass on $[0,t]$ is at least the unrestricted mass there up to the normalization. An upper bound uses the unrestricted mass on $[0,t+\sqrt c]$ divided by the probability that the extra displacement is at most $\sqrt c$, with the same normalization. This proves convergence in the indicated order, including for cumulative masses uniformly on compact intervals by monotonicity.

For $G=A^2,AZ,Z^2$, expand $G(n)=\sum_{l\mid n}\beta_l$ and put
$$
                  M(G)=L_c^{-1}\sum_l\beta_l/l .
$$
In the model of independent uniform residues at the large primes, $B_p$ has mean zero and squared mean in the sense $\mathbb E B_p^2=1/(p-1)$. Therefore $\mathbb E B_qB_{q'}=\mathbf1_{q=q'}/\varphi(q)$, giving
$$
              M(A^2)=M(AZ)=\alpha,\qquad M(Z^2)=\theta .
$$
In this computation and below keep the original two denominators when expanding. At a prime appearing once the two coefficients, for 1 and for the divisibility indicator, are $1/(p-1),-p/(p-1)$. At a prime appearing twice they are $1/(p-1)^2,p(p-2)/(p-1)^2$. Counting absolute values even before collecting terms gives
$$
             \sum_l|\beta_l|/l\ll c^{-O(1)},\qquad
             |\beta_l|\ll_c1,\qquad |G(n)|\ll_c1\quad(n\asymp X).   \tag{4}
$$
For the sum each prime has total factor $1+O(1/p)$ across possible roles, including omission. For fixed $l$ there are $O(1/c)$ prime factors and only the constant choices for primes outside $l$. For $n\asymp X$ the number of its large prime divisors is also bounded in terms of $c$.

The largest exponent of a divisor in any of the products is at most $0.974$ in the third row, at most $3/4$ in the others. The segmented inclusion-exclusion of [Order sums, §3](ORDER_SUMS.md#3-simultaneous-sifting) with fixed residual exponent gives
$$
                       \langle V(G),H\rangle=M(G)+o(1).
$$
The small-prime density times $Y/R$ is $1/L_c+o_X(1)$. Its relative error from truncation beats any fixed power of $c$ and absorbs (4). Rounding with the extra divisor sum still saves a power of $X$. By the fixed-modulus prime number theorem $\|P\|_c^2=1+o_X(1)$ and $\langle P,Z\rangle_c=\theta+o_X(1)$. This proves the first line of (2).

## 4. Several positions below total exponent one

Suppose $G$ has the preceding expansion and bounds, with $l\le X^\beta$. For fixed $d$ with $d\beta<1$, take distinct shifts $h_1,\ldots,h_d$ divisible by $W$ and $O(\sqrt X)$. For $y$ in the selected class in the interval,
$$
 \mathbb E_y\prod_{i=1}^d V(G)(y-h_i)
       =S(\mathbf h)\big(M(G)^d+O(\varepsilon_c)\big)+o_X(1),       \tag{5}
$$
where all cutoffs in the local factor are $X^c$ and $\varepsilon_c$ tends to zero faster than any fixed power of $c$. The shifts can be reduced to any nonempty subset, with the corresponding $d$ and local factor.

Indeed the prescribed large divisors together cost at most $X^{d\beta}$. Use the same small sieve with fixed room below one. When two large divisors share a prime it must divide a nonzero shift difference, giving $O_{d,c}(1)$ possible primes. The total contribution on the integer side is $o_X(1)$, by counting at most $O(X^{1-c}+1)$ integer hits for each such prime and using (4) also with absolute coefficients. In restoring the independent main term, coincidences of large primes cost $\sum_{p\ge X^c}O_{d,c}(1/p^2)=o_X(1)$ by the same Euler product argument as in (4). For pairwise coprime divisors the Chinese remainder theorem gives precisely the independent large-prime densities. Absolute sums handle the small sieve errors. Removing an endpoint zone of length $O(\sqrt X)$ costs $o_X(1)$ by the pointwise bounds. These arguments also bound fixed products in absolute value by $O_c(S(\mathbf h))+o_X(1)$.

For $G=AZ$ in the first two rows we have $2\beta<1$. Write $M_0=V(AZ)-\alpha H$. Expanding $\|S^* M_0\|_2^2$ gives the correlation at the difference of two independent draws of $S$. An exact collision has probability $O_J(Y^{-2})$ by conditioning on all but one complete cross difference, since $2^j-2^i$ determines $i,j$. Its cost is at most $O_{c,J}(Y)$ by the pointwise and first absolute moment bounds. Nonzero differences sharing exponents have probability $O_J(1/Y)$ and can use the crude local bound. Otherwise (5) and [the order average](ORDER_SUMS.md#2-averages-of-local-factors) give cancellation of the constant terms, up to an error tending to zero. Thus $\|S^*M_0\|_2=o(1)$, giving the second line of (2) for both rows.

## 5. Four and six positions for a bounded test

We prove the last line of (2) with $G=A^2$ and $M_1=V(G)-\alpha H$. Here $2s\beta=4sa<1$ in every row. Expand $\langle M_1,(S h)^2\rangle$. Fix the exponent class of every difference in this expansion. Coincidences among the $2w$ individual exponents cost $O_J(1/Y)$ times a bounded first absolute moment for fixed $c$ and $D_0$. After excluding them, randomly divide each common exponent domain into as many labeled disjoint parts as there are draws from it, with sizes as equal as possible. Drawing independently in these parts and averaging the partition recovers exactly the law conditioned on no coincidences, by symmetry. The following bounds are uniform in the partitions.

Denote the two shifts by $a',d'$ so the tests are $h(n+a'),h(n+d')$. There are $N_1,N_2\asymp_J Y^w$ equiprobable choices. Changing variable to $y=n+a'+d'$ gives the matrix
$$
                M_y(a',d')=M_1(y-a'-d')
$$
tested against $h(y-d'),h(y-a')$. Different edges give different shifts. Indeed the exponent domains are disjoint and each has fixed sign. In the difference of two distinct assignments the largest remaining power cannot be cancelled by smaller powers with coefficients $0,\pm1$. Endpoints cost $o_X(1)$ as before.

The operator norm of $M_y/\sqrt{N_1N_2}$ to the power $2s$ is bounded by the trace of $(M_y M_y^\top/(N_1N_2))^s$. We estimate the averaged trace. Each term is a closed alternating walk with $v$ distinct vertices and $e$ distinct edges. If $v<2s$, the proportion of tuples is $O_J(Y^{-w(2s-v)})$ for that shape. Bound each repeated entry by $O_{J,c}(Y)$ and use (5) in absolute value on the distinct edges. The cost is
$$
         O_{J,c}\left(Y^{2s-e-w(2s-v)}(\log Y)^{2s}\right).
$$
For a connected shape $v\le e+1$. If $v=e+1$ it is a tree and each edge is used at least twice, so $v\le s+1$. These alternatives make the exponent at most $-1$ for $(s,w)=(3,2),(2,4)$ when $v<2s$.

When $v=2s$ every edge is distinct. Assignments where different vertices share an individual exponent cost $o_X(1)$ by the crude local bound and their proportion $O_J(1/Y)$. For the other assignments each difference of distinct edges has a free exponent as in [Order sums, §2](ORDER_SUMS.md#2-averages-of-local-factors). Apply (5) to each subset in the expansion of the centered product. The local factors tend to one in mean absolute deviation before $c\downarrow0$. The constants cancel by the binomial theorem. The limiting averaged trace is thus at most $O(\varepsilon_c)$ with fixed powers of $1/c$ absorbed into that error. Hölder gives an $o(1)$ bound for the original bilinear form since the test vectors have normalized norms at most $D_0$. Finally $\langle H,(S h)^2\rangle=\|S h\|_2^2+o_X(1)$ by the endpoint estimate. This proves the third line of (2).

## 6. Additional denominators for the bound 4.37

This section is needed only in the last row. Take $\mathcal Z$ through $0.437$. For $j=1,\ldots,5$ include also the denominators with
$$
     b_j-0.01<\tau(q)\le b_j=0.437+0.01j,\qquad
      \text{some }p\mid q\ \text{has }\ 0.02j\le\tau(p)\le0.105 .
$$
In that interval let $N(q)$ count the qualifying primes. Its first and second factorial moments with respect to the denominator measure tend to
$$
              0.01\,l_j,\qquad 0.01\,l_j^2,\qquad
                   l_j=\log(0.105/(0.02j)).
$$
For one or two ordered distinct marked primes, remove them and sum the remaining denominator mass in a translated interval of length $0.01$. Its left endpoint stays positive since $0.437>2\cdot0.105$. Uniform cumulative convergence in §3 applies. Repeated primes and a marked prime dividing the remaining denominator cost $o_X(1)$ by the bound with $1/p^2$ in §4. The marked weights sum using Mertens over the stated fixed exponent intervals. Cauchy applied to $N$ and $\mathbf1_{N>0}$ therefore gives
$$
 \liminf\theta\ \ge\ 0.437+0.01\sum_{j=1}^5\frac{l_j}{1+l_j}
             >0.45434,\qquad \frac{1-0.45434}{0.12499}<4.37 .       \tag{6}
$$

**Splitting the large divisors.** To prove the second line of (2) use the [dyadic distribution estimate (2)](DYADIC_COMPLETION.md#1-statement-and-first-completion) with capacities $(t,z_0-t)$. Through $0.437$ use $t=a=0.12499$, $z_0=a+0.437$. In each further interval select the smallest qualifying prime. Place its scale in a bin $[l,r]$ of width at most $0.0002$ with ties resolved consistently. Put it with the short denominator and put the rest of the long denominator in the other group. Use
$$
                t=a+r,\qquad z_0=t+b_j-l .
$$
In every case
$$
 0.54\le z_0\le0.616,\qquad
 2z_0-1+0.00005\le t\le0.2321\le 0.2321+0.638(0.616-z_0).
$$
For the lower bound use $l\ge0.02j$ and $r-l\le0.0002$. Removing primes not retained in the divisor expansion or counting a shared prime just once cannot exceed either capacity.

Here are details on the convolution requirement. First split into these finitely many capacity groups and positive and negative signs of individual terms of the expansion, retaining separate nonnegative sequences. Fix the number of prime positions in the ordered union of the two original denominators, their memberships, which are retained in the divisor, the selected position when present and the group assignment of every shared retained prime. Use a deterministic choice among its original groups. There are $O_c(1)$ patterns. Fix the primes not retained in the divisor, whose summed absolute coefficients are $O_c(1)$ by (4). All order, bin, membership and first-qualifying tests on the remaining primes reduce to a bounded number for fixed $c$ of comparisons between a function of group one and a function of group two. Indeed the scale tests are linear in the prime logarithms, and Boolean combinations can be expanded into disjoint cases. Within each group the product identifies its ordered primes. A comparison can be separated with logarithmic cost by giving the possible values joint ranks, tied values having the same rank. On a cyclic group of length more than twice the number of ranks use the Fourier expansion of the required interval of differences of ranks. Its coefficients have absolute sum $O(\log X)$ by geometric summation, since there are at most polynomially many ranks. Thus the required sequences are linear combinations of the permitted convolutions with absolute coefficient sum $X^{o(1)}$ and entries $X^{o(1)}$. This argument does not require a distribution bound for an arbitrary sequence of that length.

**Two positions.** For any such nonnegative group $G$ the formula (5) with $d=2$ holds whenever the nonzero difference is
$$
           k=\pm 2^a k_0,\qquad 2^a\le\sqrt X,\quad 1\le k_0\le X^\delta ,
$$
for sufficiently small fixed $\delta>0$, using $a$ here only as a valuation. To check this, use the same small sieve as in §4 with a modulus exponent strictly below the $\eta$ of the dyadic distribution estimate. The large divisors on the two sides may be required to be coprime by §4. The small sieve and $W$ are coprime to both. Apply the distribution estimate to each retained small residue class, with the convolution on the first side. The number of classes per modulus and the coefficient cost are $X^{o(1)}$, so the summed error still saves a fixed power. As in [Center sieve, §2](CENTER_SIEVE.md#2-proof-of-1), bound the interval using nonnegative smooth envelopes with integrals arbitrarily close to one from above and below. Their integral error can be made arbitrarily small after fixing $c$, before taking $X$ large. This proves the claimed asymptotic, with the relative small-sieve error absorbing fixed powers of $1/c$.

For the transfer set $M_G=V(G)-M(G)H$. We need
$$
                      \int |z|^4\,d\mu_{M_G}=o(1).
$$
Since $|z|^4\le\mathbb E_t|d_t|^4$ where $d_t$ is the low-band mean in a class, use convexity to split the low band into finitely many shorter segments of length $\gg Y$ and at most $(\delta/2)\log_2 X$. The number of segments and capacity groups is independent of $c$. In one segment and class the fourth power expands with differences
$$
                     k=2^{i_1}+2^{i_2}-2^{i_3}-2^{i_4}.
$$
Equality to zero has probability $O_J(Y^{-2})$ by uniqueness of unordered sums of two powers. Its second-moment cost is $O_{c,J}(Y)$. Otherwise extract the largest power of two dividing $k$. It is at most $2X^{1/4}\le\sqrt X$ and the remaining factor is at most $X^\delta$ by the segment length. Thus the two-position calculation applies. Shared exponents at nonzero $k$ cost $o_X(1)$ by the crude local bound. For the rest use (2) of Order sums to cancel the centered main terms as in §4. This proves the required integral estimate uniformly over the classes. Combining the finitely many groups by the triangle inequality gives $\|(U^*U)(V(AZ)-\alpha H)\|_2=o(1)$ and completes (2).

## 7. Recovering the two spectral estimates

For any fixed polynomial in $U,U^*$ with real coefficients and zero constant term, its application to $F_0$ is bounded in fourth norm in the iterated limit. This follows for a single step from [Order sums, §3](ORDER_SUMS.md#3-simultaneous-sifting), and for further steps by contraction. Thus we may take $h$ to be any such expression in (3). First trim $h$ to the class in the interval and set it to zero where $|h|>D_0$. The squared norm removed is $o_X(1)+O(D_0^{-2})$ for each polynomial, because the support beyond the endpoints has length $O(\sqrt X)$ for fixed degree with height $O_J(Y)$ there. In (3) move $S$ to $F_0$ in the linear functional and use boundedness of $\|S^*F_0\|_2$ and contraction in the norm term. Let $D_0$ tend to infinity after the two limits. This argument allows the polynomial to depend on a fixed test parameter.

For the mass estimate put $Q=U^*U$, $q_m(x)=1-(1-x^2)^m$ for $m\ge1$. Use $S=Q$ and $h=(q_m(Q)/Q)F_0$ where the quotient denotes a polynomial with zero constant term. By (3) and completing the square,
$$
        \limsup_*\int(2q_m(x)-q_m(x)^2)\,d\mu_{F_0}\le C .
$$
The integrand is nonnegative and at least $1-(1-\eta^4)^{2m}$ on $|z|\ge\eta$ for $0<\eta\le1$. Take $m\to\infty$ after the limits.

For the second estimate put $S=U$ and $h=U^*(1-Q)^mF_0$. Write $I_m=\int x(1-x)^m\,d\mu_{F_0}$. Then
$$
       I_m^2\le 11.5\int x^2(1-x)^{2m}\,d\mu_{F_0}+o_*(1)
             \le\frac{11.5}{m+1}I_m+o_*(1).
$$
Here $(m+1)x(1-x)^m\le1$ follows by summing the first $m+1$ terms of a geometric progression. This proves (1). For $|z|\le\eta<1$ the squared contribution is bounded in the limit by $11.5/((m+1)(1-\eta^2)^m)$. Take $\eta$ to zero first, then $m$ to infinity. In particular no assumption about boundedness of a sharp Fourier projection in supremum norm is required.

[Finite checks](check_aligned_steps.py) cover the cutoff choices, the mass lower bound, all trace equality patterns and small examples of the divisor identities. The applications to walks between primes and the distinction between the first and second moments are in [Aligned steps](ALIGNED_STEPS.md).
