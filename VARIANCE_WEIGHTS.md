# Two weights at the origin

This supplies (8) of [the variance comparison](ORIGIN_VARIANCE.md#3-a-variance-lower-bound-from-the-primes). All weights vanish outside the odd integers in $I=[X,2X)$. Use the notation there, including $F$, the operator $T$, $U=TF-kT^2F$ and $Y=\log X$. Write $F_r(n)=F(n+r)$.

## 1. Local averages

For an even nonzero $r$ put
$$
 \mathfrak S(r)=\prod_{p>2}\left(1-\frac1{(p-1)^2}\right)
           \prod_{p\mid r,\ p>2}\left(1+\frac1{p-2}\right).
$$
At a prime $p>2$ the local factor is $1+c_p(r)/(p-1)^2$. We shall average at a signed difference $r$ or a sum of two independent signed differences. For these two laws one has
$$
 \mathbb E_{r\ne0}^{\,\prime}\mathfrak S(r)=
       \begin{cases}\beta+o(1)&\text{one difference},\\
                     \Gamma+o(1)&\text{two differences}.
       \end{cases}                                                   \tag{1}
$$
The prime on the expectation means that the zero terms are dropped with their original probabilities. This follows from [the order calculation](TWO_DIRECTIONS.md#2-two-averages-of-local-factors). A zero term in $\mathbb E_r\mathbb E_Q F_r$ costs $O(Y^{-1})$ in total since the largest atom is $O(Y^{-2})$.

We record also a version for the tail used below. For fixed $A>0$,
$$
 \lim_{L\to\infty}\limsup_X\mathbb E_{r\ne0}^{\,\prime}
     \sum_{\substack{q>L,\ q\text{ odd squarefree}\\q\le X}}
        A^{\omega(q)}\frac{|c_q(r)|}{\varphi(q)^2}=0 .                \tag{2}
$$
In the sum write $q=de$ with $d=(q,r)$. A term is bounded by
$B^{\omega(d)+\omega(e)}/(de^2)$ with $B$ a fixed constant. For $d$ the divisibility probability is at most $1/t_d+O(1/Y)$. The main series converges since $\sum_d B^{\omega(d)}/(dt_d)$ over odd squarefree $d$ is finite by [the order bound](CENTER_SIEVE.md#2-proof-of-1) or its proof without a lower cutoff on primes. For the error we may restrict $d$ to primes at most $Y^3$. Indeed for each nonzero $r$ the sum of $B/p$ on its larger prime divisors is $O_B(Y^{-2})$, and the product on the smaller primes is $(\log Y)^{O_B(1)}$. With this restriction the $O(1/Y)$ error is summable at cost $O_B((\log Y)^{O_B(1)}/Y)$. The $e$ series is absolutely summable even without that restriction. This proves (2).

## 2. A square on short moduli

Fix sufficiently large $B_0$ and use $D_0=X^{1/4}/Y^{B_0}$. Let $q$ range over odd squarefree integers. Define
$$
 b_q(n)=\frac{\mu(q)c_q(n)}{\varphi(q)},\quad
 Z_D(n)=\sum_{q\le D} b_q(n),\quad
 L_D=\sum_{q\le D}\frac1{\varphi(q)},\qquad
 Q_S(n)=\frac{Y}{2L_{D_0}^2}Z_{D_0}(n)^2.
$$
Here $Z_D$ has no interval cutoff within the displayed definition. At primes in $I$ one has $Z_D=L_D$ for $D<X$. In particular $Q_S=F$ there.

In the independent residue model $b_p$ has mean zero and squared norm $1/(p-1)$. Its values are $-1$ at zero and $1/(p-1)$ elsewhere. Write
$$
 Z_{D_0}^2=\sum_{q\le D_0^2}B_q b_q,\qquad
 B_1=L_{D_0},\quad |B_q|\le 3^{\omega(q)} L_{D_0},\quad
 B_q/L_{D_0}\longrightarrow1 \quad(q\text{ fixed}).                    \tag{3}
$$
To check this, use $b_p^2=1/(p-1)-(p-2)b_p/(p-1)$. A pair of input moduli has the form $ghs,ght$, with the four indices pairwise coprime. Use the constant on $g$ and the linear term on $h$. It contributes to $q=hst$. The sum over $g$ is
$$
        \sum_{\substack{g\le D_0/\max(hs,ht)\\(g,q)=1}}
                             1/\varphi(g).
$$
There are $3^{\omega(q)}$ assignments for the other three parts. For fixed $q$ each sum over $g$, divided by $L_{D_0}$, tends to $\varphi(q)/q$. This follows from $L_D=\tfrac12\log D+O(1)$ by the convolution in [the comparison](TWO_DIRECTIONS.md#1-the-comparison-sequence), with finitely many Euler factors deleted. The resulting factor for each $p\mid q$ is $(1-1/p)(2-(p-2)/(p-1))=1$.

For clarity, passage from the residue model to the interval uses
$$
 b_q(n)=\frac{\mu(q)}{\varphi(q)}
          \sum_{d\mid(q,n)}d\mu(q/d).
$$
The sum of absolute coefficients is at most $\prod_{p\mid q}(p+1)/(p-1)\le3^{\omega(q)}$. Thus the rounding error in any fixed class, after normalization, is $O_m(X^{-1}D_0^2Y^{O(1)})$. This proves $c_X=Y/(2L_{D_0})+o(1)=4+o(1)$. In a fixed class modulo $m$ only $q\mid m$ survive in the model, so (3) gives limiting density $\sum_{q\mid m}b_q(n)=\mathbf1_{(n,m)=1}m/\varphi(m)$ relative to the uniform law.

For each even $|r|\le2\sqrt X$ the residue model for a prime at $n+r$ has mean $c_q(r)/\varphi(q)^2$ for $b_q(n)$. Indeed use a uniform nonzero residue for $n+r$ modulo each $p\mid q$ and multiply the means. For $r\ne0$, the prime number theorem in aggregate gives
$$
 \mathbb E_{Q_S}F_r=(1+O(1/Y))\sum_{q\le D_0^2}
              \frac{B_q}{L_{D_0}}\frac{c_q(r)}{\varphi(q)^2}+o(1),    \tag{4}
$$
uniformly in $r$. To justify the error, use [Bombieri–Vinogradov with a maximum over reduced classes and endpoints](https://terrytao.wordpress.com/2015/01/10/254a-notes-3-the-large-sieve-and-the-bombieri-vinogradov-theorem/) on the overlap interval. After expanding $b_q$, the coefficient at each divisor $d$ in the normalized density is bounded by
$$
 \sum_{q\le D_0^2,\ d\mid q}3^{\omega(q)}d/\varphi(q)
                    \ll 6^{\omega(d)}Y^{O(1)}.
$$
To allow this factor, use Cauchy with the absolute discrepancy as the measure. Its sum is $O_A(XY^{-A})$ for any required fixed $A$ by taking $B_0$ large. Its sum weighted by $36^{\omega(d)}$ is $O(XY^{O(1)})$ by trivial counting and the Euler product. For unreduced classes no prime of $I$ can divide $d\le D_0^2$. The overlap length and replacement of the prime density by $1/Y$ give the common multiplicative error in (4). Equations (2)–(4) now yield (1) for the two averages of $\mathbb E_{Q_S}F_r$, proving the first-moment assertion in (8).

## 3. A sieve with three groups of factors

Set $\chi=0.583$, $\eta=10^{-9}$ and take $0<v<\eta/4$. Set $z=X^{\chi/2}$. Use the upper linear sieve weights $\lambda^+$ on $X^v\le p<z$ at level $X^\chi$, precisely the large-prime part of [the convolution estimate](PAIR_DISTRIBUTION.md#2-applying-the-convolution-estimate), with no prime removed. Thus the coefficient at 1 is one. With distinct primes $p_1>\cdots>p_j$ it is $(-1)^j$ if $p_1\cdots p_{i-1}p_i^3<X^\chi$ for every odd $i\le j$, and zero otherwise. Set
$$
 Q_v(n)=\frac Y2\mathbf1_{p_{\min}(n)\ge X^v}
                       \sum_{d\mid n}\lambda^+(d).
$$
It is nonnegative, equals $F$ on primes, and is $O_v(Y)$ on its support.

First, for each fixed $v$, the law on classes modulo $m$ has the limit in (8). To see this, expand only the large-prime sum. With $n=du$, the condition on $u$ is roughness to $X^v$ in $[X/d,2X/d)$, with $d<X^\chi$. The count of these $u$ is equidistributed on the units modulo $m$, up to $o_{v,m}(X/(dY))$ uniformly in $d$. Indeed the number of prime factors is bounded in terms of $v$. Split by the number of factors and first count ordered factorizations, applying the prime number theorem in fixed progressions to the last prime. Its lower endpoint is at least $X^v$. The sum of reciprocal products of the earlier factors is $O_v(1)$ by Mertens' theorem. Dividing by the factorial of the number of factors incurs negligible error because repeated prime factors cost $O((X/d)X^{-v}+\sqrt{X/d})$. Finally $\sum_d|\lambda^+(d)|/d=O_v(1)$ by the same reciprocal sum. Since $c_X\ge 1+o(1)$, the assertion follows.

To calculate the mass and the mean with a prime at $n+r$, put
$$
 V_v=\prod_{2<p<X^v}(1-1/p),\quad L=\sum_d\lambda^+(d)/d,\quad
 L_r=\sum_{(d,r)=1}\lambda^+(d)/\varphi(d).
$$
One has $L_r=L+o_v(1/Y)$ uniformly for $0<|r|\le2\sqrt X$. Indeed each nonempty prime part has at most $1/v$ factors $\ge X^v$. Replacing $1/d$ by $1/\varphi(d)$ costs $O_v(X^{-v})$ in the absolute sum. The at most $O_v(1)$ primes in this range dividing $r$ cost the same amount.

Sieve the small primes by upper and lower linear weights at level $X^\eta$. They can be multiplied by the nonnegative large-prime divisor sum. On ordinary integers in the odd class the Chinese remainder theorem gives
$$
              c_X=(Y/2)V_v L\,(1+O(\epsilon_v))+o_v(1),             \tag{5}
$$
where $\epsilon_v\to0$ as $v\downarrow0$. The rounding costs $O(YX^{\chi+\eta-1})$. Here $L$ is nonnegative by evaluating the upper sieve in the independent model. The small-prime estimates use $F_{\rm lin}(\eta/v),f_{\rm lin}(\eta/v)\to1$, where the two functions are those of the linear sieve. The large-prime pure upper bound at parameter two, $F_{\rm lin}(2)=e^\gamma$, gives
$$
          c_X\le 2/\chi+o(1)
$$
by Mertens' formula on the odd primes below $z$. Equations (5) and $Q_v\ge F$ also give $L\gg_v1$ for small fixed $v$.

Now take $r\ne0$. When $n+r$ is prime in $I$, no prime below $z$ dividing $r$ divides $n$. Delete those primes in both sieve parts. With the prime variable $l=n+r$ each modulus $q$ thus tests the single reduced residue $r\bmod q$ in the overlap interval. The estimate [in (4) of the distribution proof](PAIR_DISTRIBUTION.md#2-applying-the-convolution-estimate) works for either sign and $|r|\le2\sqrt X<X^{0.5001}$ eventually. The residue is fixed throughout the modulus sum. The same proof allows lower small-prime weights, since that whole part is attached to the second group and uses only its level, the bound one on its coefficients and coprimality. By partial summation and the same normalization as [in that proof](PAIR_DISTRIBUTION.md#4-normalization),
$$
 \frac2X\sum_n Q_v(n)F_r(n)
      =\frac Y2\, L_r
         \prod_{\substack{2<p<X^v\\p\nmid r}}\left(1-\frac1{p-1}\right)
           (1+O(\epsilon_v)+o_v(1))+o_v(1).                          \tag{6}
$$
The linear sieve inequalities for the two small-prime products are uniform in the deleted primes. The standard dimension-one upper product condition remains valid on deleting primes, and the parameter is fixed before taking the limit in $X$. See [the linear sieve statement](https://arxiv.org/pdf/2109.02851#page=8). Dividing the product in (6) by $V_v$ gives $(1+o_v(1))\mathfrak S(r)$ uniformly. The missing primes above $X^v$ contribute $1+O_v(X^{-v})$. Divide by (5), then use (1). This proves (8) in the stated order of limits.

The only estimate here beyond the square-root distribution level is the earlier three-group estimate for a **single** prime in a progression. No distribution theorem for a pair of primes in one progression is used.
