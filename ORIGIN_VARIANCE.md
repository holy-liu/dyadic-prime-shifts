# Testing the variance of two prime counts at a common origin

Use the [fixed split](README.md#the-question), with $I=[X,2X)$, $Y=\log X$ and $D=2^j-2^i$ sampled uniformly in the two bands. Take a fair random sign on $D$ and write $T$ for the resulting averaging operator. Set
$$
 F=(Y/2)\mathbf1_{I\cap\mathbb P},\qquad k=2.822,\qquad
 U=TF-kT^2 F .
$$
The second count uses two independent signed differences. Throughout, inner products and squared norms on the integer axis use the factor $2/X$. In particular $P_X=\langle F,TF\rangle$. We ask how the variance of $U$ changes when the origin is given a sieve weight. All the values used to compute $U$ are **actual prime indicators**.

## 1. Results

Use any fixed odd squarefree $m$, including 1. For a nonnegative weight $Q$ on the odd integers in $I$, write $\mathbb P_Q$ for the law proportional to $Q$ there. Define
$$
 V_Q(m)=\mathbb E_Q\left(U-\mathbb E_Q[U\mid n\bmod m]\right)^2 .
$$
Empty classes contribute zero. Write $V_1(m)$ for the ordinary version with uniform sampling on odd integers in $I$. To give a statement for each fixed $m$ we also use
$$
 V_*=\|(T-kT^2)(F-Z)\|_2^2,\qquad
 Z=\mathbf1_{I\cap(2\mathbb Z+1)}
     \sum_{d\le \sqrt X/Y^{B_0},\ d\ \mathrm{odd}}
                   \frac{\mu(d)c_d(n)}{\varphi(d)} ,
$$
where $c_d$ is the Ramanujan sum and $B_0$ is a sufficiently large fixed constant as in [the comparison](TWO_DIRECTIONS.md#1-the-comparison-sequence). For $m$ the product of odd primes up to $M$,
$$
                 \lim_{M\to\infty}\limsup_X |V_1(m)-V_*|=0 .         \tag{1}
$$

Here are two estimates. Both apply separately for **every** fixed $m$.

* For the square $Q_S$ of a sum on moduli up to $X^{1/4}/Y^{B_0}$ in [the sieve proof](VARIANCE_WEIGHTS.md#2-a-square-on-short-moduli),
$$
 \boxed{\liminf_X\big(V_{Q_S}(m)-1.20V_*+1.700922P_X\big)
                                         >0.0047587.}                \tag{2}
$$
* For the upper linear sieve $Q_v$ of level $X^{0.583}$ after removing prime factors below $X^v$, as defined in [§3 of that proof](VARIANCE_WEIGHTS.md#3-a-sieve-with-three-groups-of-factors),
$$
 \boxed{\liminf_{v\downarrow0}\liminf_X
       \big(V_{Q_v}(m)-1.48V_*+2.097803P_X\big)>0.0079602.}          \tag{3}
$$

In particular if $P_X\to0$ on a sequence, the weighted variances must exceed the indicated multiples of the ordinary variance after removing periodic means, with a **positive additive gap**. This includes the case $V_*\to0$. The two estimates use the very same signed count $U$. A corresponding upper limit of zero for either variance difference, even at one fixed $m$, would give $\liminf_X P_X>0$. We do not obtain either upper bound.

By (1) the comparisons also hold with $V_1(m)$ in place of $V_*$ for every sufficiently large fixed primorial $m$, with room in the stated constants. In this form the variance difference is a weighted sum of covariances of **two distinct prime indicators**. We can omit all pairs of shifts with a shared exponent and all pairs using exponents too close together, as shown in [the calculation with separated indices](VARIANCE_PAIRS.md). In particular the tests do not require counting prime pairs at the original single difference inside either variance.

## 2. The ordinary variance

Put $G=F-Z$ and
$$
 E=\|TG\|_2^2,\qquad
 u(\xi)=\mathbb E\cos(2\pi D\xi).
$$
Use $d\nu_f=(2/X)|\widehat f(\xi)|^2\,d\xi$ on the unit circle. With $t_d$ the order of 2 modulo odd $d$ and $t_1=1$, put
$$
 \Gamma_s=\sum_{d\text{ odd and squarefree}}\frac1{\varphi(d)^2}
        \sum_{a\bmod d}^{*}\left|
          \frac1{t_d}\sum_{j=1}^{t_d}e^{2\pi i a2^j/d}\right|^{2s},
 \qquad \beta=\Gamma_1,\qquad \Gamma=\Gamma_2 .
$$
All terms are nonnegative. The order sum for $\beta$ converges by [the two local averages](TWO_DIRECTIONS.md#2-two-averages-of-local-factors). The first term in [the finite calculation](CELL_PERIOD.md#3-values) gives
$$
                         \beta>1.278488746030 .                       \tag{4}
$$
Indeed the mean square of the local density in that calculation is $\Gamma_1$ restricted to divisors of the finite primorial, by expansion in primitive characters of the additive group.

For $1\le s\le4$,
$$
 \int u^s\,d\nu_Z=\Gamma_s+o(1),\qquad
 \int u^s\,d(\nu_F-\nu_G)=\Gamma_s+o(1).                              \tag{5}
$$
Here are details of the extension from [the comparison for paths](PRIME_PATHS.md#2-removing-the-comparison-sequence-from-the-cross-term). The sum of $s$ independent signed differences has largest atom $O(Y^{-2})$, since each positive difference determines both indices by its binary valuation. Thus zero shifts, at cost $O(Y)$, give $o(1)$. The shift size is at most $4\sqrt X$. For nonzero shifts use the two correlation formulas in [the comparison](TWO_DIRECTIONS.md#1-the-comparison-sequence), unchanged by this fixed multiple. In the singular series, conditioning on all but one exponent gives divisibility probability at most $1/t_d+O(1/Y)$ for odd $d$. The same order sum bounds the tails. With finitely many local factors, independent sampling gives the $s$-th power of the squared orbit mean, since the low and high means have the same limit. This proves (5). In particular
$$
                  \|TF\|_2^2=E+\Gamma+o(1),\qquad E=O(1).            \tag{6}
$$
Boundedness follows also from $u^2\le d$ with $d$ the average of the two squared phase means, and [the two bounds on $d$](PRIME_PATHS.md#2-removing-the-comparison-sequence-from-the-cross-term).

For a fixed modulus $m$, the mean of $F$ in each odd class modulo $m$ tends to $m/\varphi(m)$ on units and to zero elsewhere. Each shift can move an endpoint by $O(\sqrt X)$ at a cost $o(1)$, uniformly for the finitely many classes. The mean of $U$ is obtained by applying $T-kT^2$ on that finite group, with the orbit averages in the limit. Hence the squared norm of its conditional mean tends to
$$
        \Gamma_2(m)-2k\Gamma_3(m)+k^2\Gamma_4(m)
$$
where the sum in each term uses just $d\mid m$. In fact the Fourier coefficients of the local prime density at primitive fractions of denominator $d\mid m$ are $\mu(d)/\varphi(d)$. Also $\mathbb E_1 U^2=\|U\|_2^2+o(1)$ since the boundary costs $O(Y^2/\sqrt X)$. Subtracting the conditional term and using (5) proves (1).

The choice of $k$ uses the [far negative phase estimate](FAR_PHASE.md). We claim
$$
                            V_*\le 4E+o(1).                           \tag{7}
$$
In fact $|1-ku|\le2$ for $-0.35435\le u\le1$. The mass of $\nu_F$ on the excluded set tends to zero. For $Z$, the measures $u^2d\nu_Z$ have negligible mass away from the fixed periodic frequencies in the following precise sense. For fixed $m$, replace $Z$ by $Z_m'$ using all divisors of $m$ instead of the size restriction. Then
$$
                 \|T(Z-Z_m')\|_2^2=\Gamma-\Gamma_2(m)+o_m(1).
$$
For the mixed term one can compute $\langle Z,T^2 Z_m'\rangle$ by periodic averaging. Only the matching primitive frequencies survive. To see the error directly, expand $c_q(n)=\sum_{d\mid(q,n)}d\mu(q/d)$ on each fixed residue modulo $2m$ and use a rounding error of one. The normalized total error is $O_m(X^{-1}\sum_{q\le\sqrt X}\sum_{d\mid q}d/\varphi(q))=o_m(1)$. The finite periodic sum itself has negligible Fourier mass at $u<-0.35435$, since $u$ tends to a nonnegative value at its frequencies, uniformly in neighborhoods of radius $X^{-3/4}$, and the complementary mass tends to zero by geometric summation. Letting $m$ increase through primorials proves the claim for $Z$, hence (7) by Plancherel. We use only a weighted assertion for $Z$.

## 3. A variance lower bound from the primes

The [two weights](VARIANCE_WEIGHTS.md) have the following properties. Write $c_X=(2/X)\sum Q$ and use $C=4$ for $Q_S$ or $C=2/0.583$ for $Q_v$. For the latter, limits in $X$ precede those as $v\downarrow0$. In this section $o(1)$ denotes a quantity tending to zero in the corresponding sense.
$$
 \begin{aligned}
 Q&\ge F,\qquad c_X\le C+o(1),\\
 \mathbb E_Q U&=\beta-k\Gamma+o(1),\\
 \mathbb P_Q(n\equiv a\bmod m)&=\mathbf1_{(a,m)=1}/\varphi(m)+o_m(1).
 \end{aligned}                                                       \tag{8}
$$
For the second weight the residue law converges already with $v$ fixed, as shown in [the proof of the class law](VARIANCE_WEIGHTS.md#3-a-sieve-with-three-groups-of-factors).

Let $f_X=(2/X)\sum F=1+o_X(1)$ and $p=f_X/c_X$. Put $J=F/Q$ on the support of $Q$, so $0\le J\le1$ and $\mathbb E_Q J=p$. If $B=\mathbb E_Q[U\mid n\bmod m]$, then
$$
                   \mathbb E_F B = \mathbb E_Q U+o(1).
$$
Indeed the two laws on units converge to the same fixed distribution with positive mass on each unit. The nonunit contribution under $Q$ tends to zero by Cauchy and the second moment bound in [the pair calculation](VARIANCE_PAIRS.md). In the $v$ case these estimates may depend on fixed $v$ since the class law already converges with $v$ fixed. The law under $F$ gives nonunits zero weight eventually. Now
$$
 \begin{aligned}
 p^2\big(\mathbb E_F U-\mathbb E_F B\big)^2
   &=\left(\mathbb E_Q (J-p)(U-B)\right)^2\\
   &\le p(1-p)\,V_Q(m).
 \end{aligned}
$$
Using $\mathbb E_F U=P_X-k(E+\Gamma)+o(1)$ from (6), this gives for every fixed $t\ge0$
$$
       V_Q(m)\ \ge\ 2t(\beta-P_X+kE)-(C-1)t^2-o(1).                 \tag{9}
$$
Indeed expand the nonnegative expectation of $(U-B+t(J-p)/p)^2$ and use $\mathbb E_Q(J-p)^2\le p(1-p)$. This avoids division by $1-p$ and also works when $V_Q$ is large.

For $\lambda\ge0$ put $t=2\lambda/k$. By (7),
$$
 \boxed{
 V_Q(m)-\lambda V_*+\frac{4\lambda}{k}P_X
    \ \ge\ \frac{4\lambda}{k}
          \left(\beta-\frac{(C-1)\lambda}{k}\right)-o(1).
 }                                                                    \tag{10}
$$
One can keep the further term $\lambda(4E-V_*)$ on the right. The estimate holds for every fixed $\lambda$. Inserting (4) gives (2) and (3) by rounding the coefficients on the nonnegative $P_X$ upwards. For $\lambda=1$ the two margins exceed $0.30533$ and $0.59136$. In particular even a bound $V_{Q_v}(m)\le V_*+0.59+o(1)$ in the same limits would give a positive lower bound for $P_X$.

The choice of $k$ is close to optimal for this particular multiplier bound. If $u\in[-a,1]$ with $a=0.35435$, the best uniform bound for $|1-ku|$ at $k\ge0$ is $b=\max(1+ka,|1-k|)$. Using $b^2$ in place of 4 in (7), the threshold for the variance factor in (10) becomes $4k\beta/((C-1)b^2)$. Since $4k/(1+ka)^2\le1/a$ and $1/a<3$, the maximum occurs at $k=1/a$. With our rounded $k$ we have $b\le2$ and $ka=0.9999757$.

The use of the whole prime law in the covariance with $J$ is essential. Only the mean of $U$ on the primes was used, so its variance there would give an additional gain. The comparison still leaves a question about two simultaneous prime outputs, which single-prime distribution in progressions does not settle.

[Lean](OriginVarianceChecks.lean) verifies the finite algebra and margins. [The independent script](check_origin_variance.py) also tests the covariance calculation, the local identities and the sum over separated indices. The estimates for prime sums, the sieve and passage to limits are written arguments.
