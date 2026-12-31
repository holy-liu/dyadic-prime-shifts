# A prime spectrum estimate for every fixed period

Use $X,Y,I,A,B$ from [the question](README.md#the-question). Throughout, $b$ is any fixed positive integer. With $e(x)=\exp(2\pi i x)$, define vectors indexed by $t\bmod b$ by
$$
 a_t(\xi)=\mathbb E_{j\in B,\ j\equiv t\bmod b}e(2^j\xi),\qquad
 d_t(\xi)=\mathbb E_{i\in A,\ i\equiv t\bmod b}e(2^i\xi).
$$
Use the mean inner product $v^*w=b^{-1}\sum_t\overline v_t w_t$. Set
$$
 m=\tfrac12(\|a\|^2+\|d\|^2),\qquad u=\Re(d^*a),\qquad
 \mathcal E_b=\{m\ge0.638,\ m-u\ge0.7\}.
$$
For $F=(Y/2)\mathbf1_{I\cap\mathbb P}$ and $d\mu_F=(2/X)|\sum_n F(n)e(n\xi)|^2d\xi$, we obtain
$$
                   \boxed{\mu_F(\mathcal E_b)\ll_b Y^{-3/2}.}       \tag{1}
$$
In particular the estimate permits a different direction for every residue of the exponent. The second test in $\mathcal E_b$ matters. At $\xi=0$ the first test holds and the second fails. The constants in (1) need not be uniform as $b$ grows.

We use the [short interval bound](SHORT_SPECTRUM.md) and the two zero density estimates in [Rational Tail, §§1–2](RATIONAL_TAIL.md#1-passing-to-characters). Below we give the changes needed for vector means, including new bounds for the two binary records. The [integer calculations](check_periodic_spectrum.py) use exact rational comparisons.

## 1. One run of bits

Consider a consecutive run of $N$ digits. At a position $i$ the first digit of $2^i\xi\bmod 1$ is the bit being read. Group the phase means on the run by $i\bmod b$ to get $w$. For any sequence of sets of words with one representative per word and with these vectors converging uniformly to $w$, we have
$$
          \limsup_{N\to\infty}N^{-1}\log_2(\#\text{words})
                         \le 1-0.941\,\|w\|^2 .                      \tag{2}
$$
The starting position of the run can vary. One can use boxes of side $1/N$ and compactness to pass to such a limit. This argument also bounds the entropy per digit of any distribution on a run when the vector of **expected** phase means tends to $w$.

To prove the entropy form, append zeros at the end of the run. The sum of changes to all its phases is bounded in absolute value by the sum of a geometric series. Read the run backwards. Conditional on the suffix, the phase $U$ has two possible values differing by sign and its square is known. Let $\rho$ be the conditional bias, so the conditional entropy is
$$
 H(\rho^2),\qquad H(v)=H_2((1+\sqrt v)/2)
      =1-\frac1{\log 2}\sum_{k\ge1}\frac{v^k}{2k(2k-1)}
$$
in terms of binary entropy $H_2$. For a uniform position of class $t$, keep the position in the conditioning. Rotate $U$ so its mean is real and nonnegative. Since its real part is a signed variable with known magnitude, Cauchy gives
$$
 |\mathbb E U|^2\le\mathbb E\rho^2\cdot\mathbb E(\Re U)^2
                    \le \mathbb E\rho^2\,(1+|\mathbb E U^2|)/2 .
$$
In the limit the two moduli are $r_t=|w_t|$ and $r_{t+1}$, respectively. The chain rule and the concavity and monotonic decrease of $H$ bound the entropy rate by
$$
 \mathbb E_t H(2r_t^2/(1+r_{t+1}))
 \le \mathbb E_t H(2r_t^2/(1+r_t))
 \le 1-0.941\,\mathbb E_t r_t^2 .
$$
For the first inequality, pair larger numerators with smaller multipliers. Indeed, if $x\le y,\ A\le B$ and $By\le1$ with all entries nonnegative then
$H(Ax)+H(By)\le H(Bx)+H(Ay)$ by the power series. Each exchange stays in the domain. For the last inequality keep 24 terms, divide the entropy loss by $r^2$ for $r>0$, and on each interval $[i/8192,(i+1)/8192]$ use the lower endpoint for numerator powers and the upper for $1+r$. The minimum lower bound exceeds $0.9412$. At zero the original inequality is exact. For a uniform distribution on the words this proves (2).

A consequence used twice below is that, for all sufficiently long runs, the number of words admitting **any** representative with $\|w_{\rm run}\|^2\ge0.6378$ is at most $2^{0.3999 N}$. Indeed $1-0.941\cdot0.6378=0.3998302$ and partitioning the vectors into boxes costs only $N^{O_b(1)}$.

## 2. All digits and two records at rational points

Write $J=\log_2 X$. The first $L$ digits of $2\xi$ on $\mathcal E_b$ give at most $O_b(X^{1/5-\delta})$ words for some $\delta>0$. Apply (2) on both bands after passing to boxes. The two entropy rates add to at most
$$
                    2-2\cdot0.941\cdot0.638=0.799284<0.8,
$$
and each band has length $(1/4+o(1))J$. The words give a cover by intervals of length $O(X^{-1/2})$.

We also need the following estimate in each dyadic range $Q\le q<2Q$. The number of reduced fractions $h/q\bmod 1$ satisfying
$$
 X^{0.1332}\le q\le X^{1/5},\qquad
 \operatorname{dist}(h/q,\mathcal E_b)\le 5X^{-0.3}/q
$$
is $O_b(QX^{-\delta'})$ for some $\delta'>0$. Suppose otherwise and take $X^{s-o(1)}$ such fractions along a sequence with $\log_X Q\to s$. Pass to a common value of $v_2(q)$ within each scale at logarithmic cost. Write $j=\lim\log_X(q/2^{v_2(q)})$ on a further subsequence, so $0\le j\le s$. Use one witness per fraction. As in [the two records](FAR_PHASE.md#2-two-records-of-binary-digits), consider digit positions measured in units of $J$ on
$$
        D_1=[0,s+j],\qquad D_2=[0,s-j]\cup[s+0.3-2j,s+0.3].          \tag{3}
$$
Use the parameters before passing to the limit and round endpoints to integers. Both records distinguish the fractions up to $X^{o(1)}$ possibilities. For the first use spacing at least $2^{v_2(q)}/(4Q^2)$. For the second multiply by the power of two at the start of its last interval, leaving only odd denominators of order $Q/2^{v_2(q)}$. Distinct images have spacing at least $(2^{v_2(q)}/(2Q))^2$. Equal images come from fractions differing by a multiple of $2^{-v_2(q)}$ and are separated by the prefix. The displaced witness has error at most a constant times the corresponding resolution in each record. Endpoint shifts by boundedly many digits have no effect on the argument.

Split $[0,1/2]$ at $1/4$ and all endpoints in (3). The first bit of $\xi$ and any rounding discrepancy cost only $O(1)$ bits. Place the phase vectors of all the positive length pieces in boxes of side $1/Y$, keeping the largest joint box. This costs $X^{o(1)}$. Write $r_e$ for the norm of the limiting vector on piece $e$, $\ell_e$ for four times its length, and $I_{ke}$ for its indicator of membership in $D_k$. Each record has entropy at least $(s-o(1))J$ for a uniform choice of retained fraction. Subadditivity, (2), and the length $s+j$ of each record give
$$
               0.941\sum_e\ell_e I_{ke} r_e^2\le 4j\quad(k=1,2).     \tag{4}
$$
Here the norm of the whole low or high vector is at most the corresponding sum of $\ell_e r_e$. Denote these two sums by $R_A,R_B$.

For a nonnegative direction $(x,y)$ write $t_e=x$ on the low band and $t_e=y$ on the high band. Use the following parameters according to the odd part of the denominator.

| range of $j$ | $\lambda$ | $v$ |
|---|---|---|
| $[0,0.1]$ | $3/2$ | $2/5$ |
| $[0.1,s]$ | $17/20$ | $9/20$ |

Put $w_e=0.941\lambda(v I_{1e}+(1-v)I_{2e})$. Multiplying (4) by $\lambda v,\lambda(1-v)$ and maximizing over $0\le r_e\le1$ gives
$$
 xR_A+yR_B\le4\lambda j+\sum_e\ell_e
 \begin{cases}
    t_e-w_e& t_e\ge2w_e,\\
    t_e^2/(4w_e)&t_e<2w_e .
 \end{cases}                                                         \tag{5}
$$
For each direction this is piecewise affine in $(s,j)$. In addition to the boundaries $s=0.1332,0.2$, $j=0,s$, the lines of changes are $s+j=1/4$, $s-2j=-0.05$, $j=0.1$. This follows by ordering the endpoints of (3) and $1/4$. There are seven vertices for each row of the table, counting shared vertices in both rows.

To cover the unit quarter circle use the intersections of consecutive tangents at rational circle parameters $a=k/64,\ c=(k+1)/64$ for $0\le k<64$. The intersection is
$$
                   (x,y)=((1-ac)/(1+ac),(a+c)/(1+ac)).
$$
Its inner product with every unit direction on the intervening arc is at least one, since the intersection lies on the angular bisector. Apply this to the direction of $(R_A,R_B)$ when nonzero. The [896 comparisons](check_periodic_spectrum.py) at these directions and vertices bound the square of the right hand side of (5) divided by two by $0.632$ and $0.636$ respectively. This contradicts $m\ge0.638$, proving the rational count.

## 3. The contribution of small denominators

On the union of $\|q\xi\|_{\mathbb R/\mathbb Z}\le5X^{-0.3}$ for $q\le X^{0.1332}$ apply [Rational Tail, §§1–2](RATIONAL_TAIL.md#1-passing-to-characters) with the set $\mathcal E_b$. Those sections are independent of the definition of the exceptional set. In particular, by the triangle inequality for the near zeros and pole it suffices to prove its (3) for each such term. We supply the counting argument here.

Write $q=2^v l$ with $l$ odd, let $D$ be the conductor, and let $B_\rho(t)$ be the Mellin integral in that note. For a fixed primitive character only $q$ with $D\mid q$ and $q/D$ squarefree and coprime to $D$ occur. For these, each reduced numerator has coefficient of squared modulus $D/\varphi(q)^2$. In a dyadic interval $R\le l<2R$,
$$
                  \sum_{q\ {\rm allowed}} qD/\varphi(q)^2
                       \ll(1+\log R)^2,                              \tag{6}
$$
since there are at most two choices of $v$, $q/\varphi(q)\ll1+\log l$, and the sum of $D/q$ over the remaining multiples is bounded. We use $\int|B_\rho(t)|^2dt\ll1$.

If $l>Y^{5/2}$, divide either band into $\lceil N/\lfloor\log_2 l\rfloor\rceil$ consecutive blocks of lengths as equal as possible, where $N$ is its length. On $\mathcal E_b$ at least one band has squared norm at least $0.638$. In that band at least a fixed positive fraction of the length belongs to blocks of squared norm at least $0.6378$. This follows from the triangle inequality and the fact that the class sizes on a block of length $k$ differ from $k/b$ by at most one, giving $o_b(1)$ error overall. For fixed $t$, as $h$ ranges over all residues mod $q$, the point $2^i(h/q+t/X)$ at the start of such a block runs through a translated grid of size at least $l$. Each word therefore accounts for proportion $O(2^{-k})$. Use the last consequence of (2) and average over blocks with weights proportional to length. The proportion of eligible reduced numerators among all residues is
$$
 \ll_b\begin{cases}
  l^{-0.60005}&Y^{5/2}<l\le Y^6,\\
  l^{-0.29}&l>Y^6 .
 \end{cases}
$$
Indeed $k\ge(1-o(1))\log_2 l$ in the first case and $k\ge(1/2-o(1))\log_2 l$ in the second. Summing with (6) costs $O_b(Y^{-3/2})$.

For $l\le Y^{5/2}$ use the [initial, middle and final pieces](RATIONAL_TAIL.md#4-small-odd-part) with $U=1+|\Im\rho|$ and $i_0=\lfloor\log_2(X/U)\rfloor$. The envelope $|B_\rho(t)|^2\ll U^{-1}(1+|t|/U)^{-2}$ is uniform. In each residue class separately the initial piece $i<v$ has unnormalized fourth moment $O(Y^2)$ over all $h\bmod q$. The final piece $i>i_0$ has the same fourth moment bound in $t$ over its period $X/2^{i_0+1}$, which is comparable to $U$. Both follow by counting equal sums of two powers. In the initial piece the sums are positive and at most $2^v\le q$, so equality mod $q$ suffices. In the middle piece the error from dropping $t/X$ is $O(1+\log(1+|t|/U))$. Its fourth power has bounded integral against the envelope.

Normalize each class by its size in the **whole** band. Apart from mass $O_{b,\epsilon}(Y^{-2})$ in the measure $q^{-1}\sum_{h\bmod q}^* |B_\rho(t)|^2dt$, each component of both bands is within $\epsilon$ of its middle sum at $h/q$ with this normalization. Choose $\epsilon$ sufficiently small and fixed. We claim none of the remaining points lie in $\mathcal E_b$ when $X$ is sufficiently large.

In the middle piece $i\ge v$, the rational phase has period $r=\operatorname{ord}_l 2$ (take $r=1$ for $l=1$). Together with the class index it has period at most $br$. On each band the middle vector is a fraction in $[0,1]$ times the same period vector, up to $O_b(r/Y+1/Y)$ per component. Since that vector has norm at most one, the main terms satisfy $\tfrac12\|a-d\|^2\le1/2$. Therefore $m-u\ge0.7$ requires $r\gg_b Y$, so also $l\gg_b Y$.

In a band of squared norm at least $0.638$ the middle run must now have length $\gg_b Y$. Its vector with the run's own normalizations has squared norm at least $0.6379$, by choosing $\epsilon$ small. Split this run into blocks of length $k=\lfloor\log_2 l\rfloor$, discarding a remainder of length $O(\log Y)$. As above $\gg_b Y/\log Y$ blocks have squared norm at least $0.6378$. Their starting residues repeat at most $O_b(1)$ times because $r\gg_b Y$, and distinct ones have spacing at least $1/l$. Each word accounts for at most two residues. By (2) there are at most
$$
                        2^{0.3999 k}\le Y^{0.99975}=o(Y/\log Y)
$$
such words. This contradiction proves the claim. Using (6), the exceptional mass for $l\le Y^{5/2}$ costs $O_b(Y^{-2}(1+\log Y)^3)$. This completes the small denominator estimate.

## 4. Combining the ranges

Outside the small denominator union, use the cover of §2 and choose one witness $\alpha$ in each occupied binary grid interval. The [local prime bound](SHORT_SPECTRUM.md) costs
$$
      X^{o(1)}\left(X^{-1/5}+1/D(\alpha)\right),\qquad
      D(\alpha)=\min_{q\ge1}(q+\sqrt X\,\|q\alpha\|_{\mathbb R/\mathbb Z}).
$$
The first term and all $D\ge X^{1/5}$ terms have a power saving in total. A smaller minimizing denominator gives a reduced fraction in the rational count of §2. Writing the distance to that fraction as $d$, the remaining cost before $X^{o(1)}$ is $1/(q(1+\sqrt X\,d))$. At each integer value of $\lfloor\sqrt X\,d\rfloor$ there are only boundedly many grid intervals. The total per fraction is $O(Y/q)$, and the rational count saves a fixed power in every dyadic range. Together with §3 this proves (1).

All estimates above allow deletion of a fixed initial segment of the low band. Such a deletion changes the word lengths by $O(1)$ and the same proof applies with the shortened run. For any fixed even modulus $W$, take $b$ divisible by the order of two modulo its odd part, and retain only exponents at least $v_2(W)$. Then both tests in $\mathcal E_b$ are invariant under translation of $\xi$ by $k/W$. Thus (1) also holds with a constant depending on $W$ for restriction of $F$ to any residue modulo $W$, by finite Fourier expansion. Subtracting a fixed multiple of the interval indicator on that class preserves the bound. Indeed near $k/W$ within $X^{-3/4}$ the two vectors differ by $o(1)$, and outside those neighborhoods the normalized integral for the indicator is $O_W(X^{-1/4})$ by geometric summation.

This is an estimate on one exceptional set. It gives no bound of this size for every frequency with negative $u$. See [the joint estimate](PERIODIC_CENTERS.md) for its application to two directions at a common origin.
