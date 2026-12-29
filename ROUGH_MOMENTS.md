# A moment estimate for translates of rough numbers

This elementary sieve estimate is used in the [square-root strip argument](THIN_STRIPS.md). The small extra exponent can be made arbitrarily small. We include details because even a fixed loss in the exponent on the factor count can defeat that argument.

## 1. A joint estimate

Let $I=[X,2X)$, $Y=\log X$, and let $\omega(n)$ count distinct prime divisors. Write
$R(h)=|h|/\varphi(|h|)$ for $h\ne0$. Define

$$
 B_{a,z}(n)=\mathbf1_{n\in I,\ P^-(n)\ge X^a}\,z^{\omega(n)}
$$

where $P^-$ is the least prime divisor. Use zero off the support. For fixed integer $q\ge1$, fixed $1\le z_i\le z_*$, and $\epsilon>0$, the following holds for $aY\ge1/4$ and $a$ sufficiently small in terms of these fixed parameters. For **distinct** integer translates $|h_i|\le 2\sqrt X$,

$$
 \boxed{\displaystyle
 \frac1X\sum_m\prod_{i=1}^q B_{a,z_i}(m-h_i)
 \ll_{q,z_*,\epsilon}
   \frac{a^{-\sum_i(z_i+\epsilon)}}{Y^q}
   \prod_{i<j} R(h_i-h_j)^{C(q,z_*)}.} \tag{1}
$$

For all $z_i=1$ the losses $\epsilon$ can be dropped. We require no uniformity in $q$.

## 2. Counting with prescribed divisors

Suppose $d_i\mid m-h_i$ are imposed, with squarefree $d_i$ having primes at least $X^a$ and $\prod_i d_i\le X^{1/4}$. When compatible these conditions give a single class modulo $D=[d_1,\ldots,d_q]$. The fraction of integers, normalized by $X$, in this class with all $m-h_i$ rough as above and in $I$ is at most

$$
       \ll_q \frac{1}{D(aY)^q}\prod_{i<j}R(h_i-h_j)^{C_q}.       \tag{2}
$$

Here and below we only use positive integers inside $I$. To see (2), ignore primes up to $2q$ and the primes dividing any nonzero $h_i-h_j$. At each remaining prime $p<X^a$, exactly $q$ classes are forbidden. In each interval $[(X^a)^{2^{-j-1}},(X^a)^{2^{-j}})$ use inclusion-exclusion up to the even order $2j+2$ on the primes retained. This gives a nonnegative upper bound, and the product of all such bounds only uses moduli up to $X^{8a}$. Over complete periods the bound for each interval exceeds the true survival probability by at most $C_q^{2j+3}/(2j+3)!$, by the next term and the bounded reciprocal prime sum on that interval. The true probability is bounded below in terms of $q$ since $q/p<1/2$. The product of the relative losses is bounded. Mertens' product estimate gives the right side of (2), with the factors $R$ paying for the omitted primes. For $X^a$ bounded the same upper bound follows by enlarging the constant.

For each extra modulus $d\le X^{8a}$ there are at most $q^{\omega(d)}$ extra classes, and $(d,D)=1$. Rounding on the interval costs at most $X^{-1+8a+o_q(1)}$ after normalization, which is absorbed in (2) since $D\le X^{1/4}$ and $a$ is small. This argument with $d_i=1$ already proves the unweighted case.

## 3. Short lists of prime divisors

Put $H=\log(1/a)$, $U=H^2$, and $\eta=1/(32q)$. We may suppose $H$ is sufficiently large. Split the possible prime factors into the two ranges

$$
        X^a\le p<X^{1/U},\qquad X^{1/U}\le p\le 2X.
$$

At one position let $v$ count the primes from a given range dividing the integer there. In **either** range the product of the smallest $j=\lfloor\eta v\rfloor$ such primes is at most $(2X)^\eta$, by averaging their logarithms. If $x=z_*^{1/\eta}$, then $z_i^v\le x^{j+1}$. Thus on the second range we may majorize $z_i^v$ by $x$ times the sum of $x^{\omega(d)}$ over all squarefree divisors from this range up to $(2X)^\eta$.

On the first range, when $v\le\eta U$, expand $z_i^v$ by choosing subsets with weights $(z_i-1)^{\omega(d)}$. Every divisor used is at most $X^\eta$. When $v>\eta U$, use the smallest-primes bound instead. In this case $j\ge\eta^2 U-1$, so this second majorant can use weight $(2x)^{\omega(d)}$ multiplied by $x 2^{1-\eta^2U}$. Adding the two majorants on the first range works without knowing $v$. Combining both ranges and all positions uses products of divisors at most $(2X)^{2q\eta}\le X^{1/4}$.

After (2) we can discard the size restrictions in the sums of the positive weights divided by $D$. A prime may be chosen at several positions only if it divides a difference between the corresponding translates. If its weights are $u_i$, its local factor is bounded by

$$
       1+\frac{\sum_i u_i}{p}+
         \frac{C(q,z_*)}{p}\mathbf1_{p\mid\prod_{i<j}(h_i-h_j)} .
$$

Thus the extra collision cost is a fixed power of the product of the $R$ factors. This argument includes repetitions across different positions.

By Mertens' reciprocal prime estimate, the second range costs $\exp(O_{q,z_*}(1+\log U))$. The first range costs at most $\exp((\sum_i(z_i-1))H+O_{q,z_*}(1))$ when no exceptional majorant is used. Any term with an exceptional majorant is bounded, apart from the collision factor, by $\exp(-\eta^2 U\log2+O_{q,z_*}(H+\log U))$. Since $\log U=o(H)$, (2) proves (1). All bounds apply also when $a$ depends on $X$.

## 4. Averaging over an exponent band

Write $\mathcal A f(m)=\mathbb E_{i\in J}f(m-2^i)$ for either band $J$ of the [fixed split](README.md#the-question). All norms in the rest of this note use counting measure divided by $X$. For each fixed positive $C$,

$$
         \mathbb E_{i\ne j\in J} R(2^i-2^j)^C\ll_C 1.             \tag{3}
$$

Indeed expand the odd part with local nonconstant coefficients $(1-1/p)^{-C}-1\ll_C 1/p$. For each odd squarefree $d$ the divisibility probability is at most a constant times $1/\operatorname{ord}_d(2)$, since $i-j$ is nonzero. The coefficients for orders at most $T$ sum to $O_C((\log(3T))^{O_C(1)})$ by taking the Euler product over primes dividing $\prod_{j\le T}(2^j-1)$. Up to $T^2$ use Mertens, and above it use the $O(T^2)$ bound on the number of prime divisors. Summing dyadically in the order proves (3). Hölder now bounds the average of the entire product of $R$ factors in (1), for any fixed number of distinct indices.

We record bounds with the exponents used later. Put
$a=\delta^{51/50}$, $aY\ge1/4$, $H_0=\log(1/\delta)$, and

$$
        B=B_{a,1},\qquad B^+=B\mathbf1_{\omega(n)>(13/10)H_0}.
$$

For any fixed integer $p\ge2$ we have, as long as $\delta$ is sufficiently small,

$$
 \begin{aligned}
       \|\mathcal A B\|_p       &\ll_p \delta^{-51/50}/Y,\\
       \|\mathcal A B^+\|_p     &\ll_p \delta^{-0.986}/Y,\\
       \|\mathcal A B_{a,4}\|_2 &\ll a^{-8.1}/Y,
             \qquad X^{-1}\sum_n B_{a,4}(n)^2\ll a^{-16.001}/Y .
 \end{aligned}                                                       \tag{4}
$$

For the first two statements expand the $p$th power and group by the $q$ distinct indices. Their proportion is $O_p(Y^{q-p})$. Repetitions of an indicator have no cost. At a distinct position use (1) with weight one for the first bound. For the second use
$B^+\le (5/4)^{-1.3H_0}B_{a,5/4}$. With $\epsilon=0.001$ the cost in powers of $1/\delta$ per position is at most

$$
         (51/50)(5/4+0.001)-1.3\log(5/4)<0.986 .
$$

As $q\le p$, these bounds give the stated $p$th roots. In the last line the two distinct positions have total exponent $8.002$ on $1/a$. At equal indices, of proportion $O(1/Y)$, use (1) with $z_1=16$. This gives both remaining estimates, which also hold for any sufficiently small $a$ with $aY\ge1/4$ independently of the notation $\delta$.
