# Simultaneous congruences at two centers

This note supplies a uniform estimate for [the prime grids](PRIME_GRIDS.md). The two centers impose opposite signs on powers of two. Making their residues agree can greatly increase the number of collision primes. We keep the increase that occurs already in the lower bound and estimate the additional cost separately.

## 1. The choice of period

For a large integer $B_0$ put
$$
 \begin{aligned}
 b&=2\operatorname{lcm}\{d\le B_0:d\text{ odd}\},\\
 W&=2\operatorname{rad}(2^b+1),\quad V=\operatorname{rad}(2^b-1),\\
 c&=W/2,\quad R=W/\varphi(W),\quad Q=V/\varphi(V).
 \end{aligned}
$$
Here $\operatorname{rad}$ is the product of the distinct prime divisors. Fix $B_0$ before taking $X$ large. We call two indices linked if their difference is $b$ modulo $2b$, in either order. For linked $i,j$,
$$
             2^j\equiv-2^i\bmod W,\qquad 2^j\equiv2^i\bmod V .     \tag{1}
$$
Both indices are positive. In particular the [pair singular series](MARKED_ORIGIN.md#1-two-choices-of-the-factor-range) at $2^j-2^i$ satisfies $S_W(2^j-2^i)\gg Q$, with an absolute constant.

For an odd prime $\ell\equiv5\bmod 8$ the order of 2 has 2-adic valuation two, by the supplementary law for the quadratic residue of two. If $\ell\le B_0$ its odd part divides $b$. Thus $2^b\equiv-1\bmod\ell$ and [Mertens' theorem in fixed progressions](https://people.math.carleton.ca/~williams/papers/pdf/057.pdf) gives
$$
                            R\gg(\log B_0)^{1/4}.                    \tag{2}
$$

## 2. The estimate needed for three positions

For distinct offsets $e=(e_1,\ldots,e_s)$ let
$$
 \Sigma_W(e)=\prod_{\ell\nmid W}
        \frac{1-\#\{e_1,\ldots,e_s\bmod\ell\}/\ell}{(1-1/\ell)^s}.
$$
The numerator uses the number of distinct residues. Let $Y=\log X$. Fix $i$ in either band of the [original split](README.md#the-question). Choose $j,j'$ independently and uniformly from the other band linked to $i$. In the three-position average assign value zero at $j=j'$. Uniformly in $i$, with absolute implied constants for sufficiently large $X$ depending on $B_0$,
$$
 \begin{aligned}
       \mathbb E_j\Sigma_W(2^i,2^j)&\ll Q,\\
       \mathbb E_{j,j'}\Sigma_W(2^i,2^j,2^{j'})
                    &\ll Q^2(\log B_0)^{3/16}.                     \tag{3}
 \end{aligned}
$$
The same bounds apply after a common translation or a change of sign of all offsets.

At primes of $V$ all positions coincide, by (1), giving exactly $Q$ or $Q^2$. For an odd integer $m$ put $k_m=\operatorname{ord}_m(2^{2b})$, with $k_1=1$. Primes outside $WV$ have $k_\ell>1$. We first show
$$
 \begin{aligned}
 \sum_{\substack{\ell\nmid WV,\ k_\ell\le\sqrt{B_0}\\
                  k_\ell\text{ has an odd prime divisor}}}\frac1\ell&=o(1),\\
 \sum_{\ell\nmid WV,\ k_\ell\le\sqrt{B_0}}\frac1\ell
                     &\le \tfrac3{16}\log\log B_0+O(1),\\
 \sum_{\ell\nmid WV,\ k_\ell\le T}\frac1\ell
                     &\ll 1+\log\log(3T),\qquad T\ge\sqrt{B_0}.
 \end{aligned}                                                       \tag{4}
$$

## 3. Proof of (4)

For $T\ge\sqrt{B_0}$ put $H=(\log(3B_0 T))^{3/2}$. If $k_\ell\le T$ write $\operatorname{ord}_\ell(2)=a d$ with $a=\gcd(\operatorname{ord}_\ell(2),2b)\mid 2b$ and $d=k_\ell\le T$. The contribution from $\ell>\exp H$ is $o(1)$ uniformly. Indeed, for $a\le\exp(H/4)$ the number of candidate primes is $O(T^2\exp(H/2))$, since for each $l=ad$ there are at most $l$ distinct primes dividing $2^l-1$.

For any integer order $l$ the reciprocal sum of its primes is $\ll\log(2l)/l$. There are at most $l$ of them and they are $1\bmod l$. Thus the other contribution is at most
$$
  O\left(\log^2(2T)\sum_{\substack{a\mid 2b\\a>\exp(H/4)}}
                                \frac{\log(2a)}a\right)
 \ll\log^2(2T)(\log B_0)^{O(1)}
                      \exp\left(-\frac{H}{8\log B_0}\right).
$$
For this estimate take $\sigma=1/\log B_0$, bound $\log(2a)\ll \sigma^{-1}a^{\sigma/2}$ and use
$$
 \sum_{a\mid 2b}a^{-1+\sigma}\le
       \prod_{p\le B_0}(1-p^{-1+\sigma})^{-1}\ll(\log B_0)^{O(1)}.
$$
The product bound follows from Mertens since $p^\sigma\le e$ and $\sigma$ is small. The exponential dominates the log powers even for $T$ much larger than $B_0$, since $H/\log B_0\ge\sqrt{\log(3B_0 T)}$.

Mertens up to $\exp H$ now proves the last line of (4). For the first two lines take $T=\sqrt{B_0}$. If an odd prime $p$ divides $k_\ell$, then the first power $p^j>B_0$ divides $\ell-1$ because the exponent of $p$ in $2b$ is exactly $j-1$. For each $p$ the reciprocal sum over all eligible integers $1\bmod p^j$ from 2 to $\exp H$ is at most $(1+H)/B_0$. There are at most $\sqrt{B_0}$ such $p$.

Otherwise $k_\ell>1$ is a power of two. As $v_2(2b)=2$, the order of 2 modulo $\ell$ is divisible by eight. This implies $\ell\equiv1\bmod8$, so two is a quadratic residue and its order divides $(\ell-1)/2$. Hence $\ell\equiv1\bmod16$. Mertens in this progression up to $\exp H$ gives
$$
           \tfrac18\log H+O(1)=\tfrac3{16}\log\log B_0+O(1).
$$
This finishes (4).

## 4. Which positions can collide?

For primes outside $WV$ with $k_\ell\le\sqrt{B_0}$ and an odd divisor of $k_\ell$ greater than one, use the crude upper bound $(1-1/\ell)^{1-s}$ for the local factor at $s$ positions. The total cost is bounded by (4). If $k_\ell$ is a power of two greater than one, then $\ell$ cannot divide $2^i-2^j$ or $2^i-2^{j'}$. Indeed the difference of linked indices is an odd multiple of $b$, with 2-adic valuation one. The only possible collision is between $j,j'$. With that one collision the three-position local factor is at most $(1-1/\ell)^{-1}$. Without a collision its value is at most one. Thus the extra cost for this whole group is at most $O((\log B_0)^{3/16})$ in the triple, and at most one in the pair.

For $k_\ell>\sqrt{B_0}$ each fixed moment of the collision product for any of the three nonzero differences is bounded on average with an absolute constant (depending on the moment). Here are details. For fixed $D>0$,
$$
 \sum_{\substack{m>1\ {\rm squarefree}\\
            \ell\mid m\ \Rightarrow\ k_\ell>\sqrt{B_0},\ \ell\nmid WV}}
                \frac{D^{\omega(m)}}{m k_m}\ll_D 1 .
$$
Every prime in $m$ has $k_\ell\mid k_m$. Without the denominator $k_m$, the sum up to $k_m\le T$ is at most $\exp(D\sum_{\ell\nmid WV,k_\ell\le T}1/\ell)$, a power of $\log(3T)$ by (4). Sum on dyadic ranges above $\sqrt{B_0}$.

To apply this, ignore primes above $Y^3$ at uniform cost $1+o(1)$ and expand products of factors $(1-1/\ell)^{-O(1)}$ at the remaining collision primes. For each odd squarefree modulus $m$, the fraction of choices giving a multiple of $m$ is at most $1/k_m+O_b(1/Y)$, since the free exponent runs in an arithmetic progression of step $2b$. For $j,j'$ first hold one of them fixed. The total error after expansion is $O_b(Y^{-1}(\log Y)^{O(1)})$ by Mertens. Hölder now bounds the product over the three possible differences. Combining the groups proves (3).

The saving used in the application is $(\log B_0)^{3/16}/R\ll(\log B_0)^{-1/16}$. Treating all the small orders as simultaneous collisions of three positions would lose it.
