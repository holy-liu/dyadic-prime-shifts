# Cancellation of the complete local product

Let $N$ be even, $N\le L\le N+1$, and split $1,\ldots,N$ into two halves with signs $+1,-1$. Use $h$, $B(h)$ and the restrictions on the starred sum in [the fourth-moment test](FOURTH.md#1-a-sufficient-estimate). We prove

$$
 \boxed{\displaystyle
 \left|\sum_{i,j,k,l}^{*}\sigma_i\sigma_j\sigma_k\sigma_l\,B(h)\right|
 \ll N^3\,\frac{(1+\log\log N)^8}{\log N}.} \tag{1}
$$

All primes in the singular series are included. The proof uses cancellation for the two equal halves at small moduli, and additive energy estimates after projecting to divisors at larger moduli. The result concerns the local prediction. It does not bound the discrepancy of actual prime pairs from that prediction.

## 1. Signed energy of a single orbit

Write $P_0=N^5$, $\lambda=\log N$ and $u=\log\lambda$. For the rest of the proof $N$ is sufficiently large. Sum over squarefree odd $d$ supported on primes at most $P_0$, with

$$
 g(d)=\prod_{p\mid d}(p-2)^{-1},\quad r_d=\operatorname{ord}_d(2),
 \qquad r_1=1.
$$

We have $\sum_d g(d)\ll\lambda$ and $\sum_d 2^{\omega(d)}g(d)\ll\lambda^2$ by Mertens' product estimate, where $\omega(d)$ counts the distinct prime factors. Define

$$
 \begin{aligned}
 S_d(a)&=\sum_{i=1}^N \sigma_i e(a2^i/d),\\
 E_d&=\frac1d\sum_{a\bmod d}|S_d(a)|^4
     =\sum_{i,j,k,l=1}^N \sigma_i\sigma_j\sigma_k\sigma_l
                               \mathbf1_{d\mid h}.
 \end{aligned}
$$

Write $E_d^+$ for the count with all signs positive. Thus $0\le E_d\le E_d^+$, and $E_d^+\le E_f^+$ for $f\mid d$. We will use that monotonicity **only for unsigned counts**.

Collect the signed occurrences of each element of $\langle2\rangle$ modulo $d$. The two intervals have the same length, so the difference of their counts in any exponent class modulo $r_d$ has absolute value at most one. At most $N$ elements remain. Three elements of an additive quadruple determine the fourth. Thus

$$
 E_d\le N^3,\qquad \frac1d\sum_a|S_d(a)|^2\le N . \tag{2}
$$

There is a useful projection bound. For $p\mid d$ with $s=r_p\le N$ let $H=\langle2\rangle\subset\mathbb F_p^\times$, and let $E(H)$ count additive quadruples in $H$. Then

$$
 E_d\le (2N/s)^3 E(H). \tag{3}
$$

Indeed each of the first three orbit elements reduces to an element of $H$ in at most $\lceil N/s\rceil$ ways, in the sense that each prescribed image has at most this many preimages among the retained elements. Their sum with signs $+,+,-$ must reduce to an element of $H$. Once the first three lifts are chosen there is at most one fourth element modulo $d$.

## 2. Completing sums and projecting to a prime

If $a/d$ reduces to $b/q$, the orbit has period $r_q$. For $q>1$ every complete sum over this period twisted by a character of the exponent cycle is at most $\sqrt q$ in modulus. Such a character defines a character of $\langle2\rangle$. Extend it to the unit group and average all its extensions. By character orthogonality this gives the original character on the subgroup and zero elsewhere. The twisted complete sum is therefore an average of ordinary Gauss sums with primitive additive frequency. For squarefree $q$ each is bounded by $\sqrt q$ by the Chinese remainder theorem and the prime Gauss sum bound, including the trivial character of absolute sum 1 at a prime.

An interval shorter than $r_q$ costs $O(\sqrt q\log(2q))$ by Fourier completion on the exponent cycle. Indeed, after division by $r_q$ the sum of the absolute Fourier coefficients of an interval is $O(1+\sum_{j\le r_q/2}1/j)$ by the geometric sum formula. In $S_d(a)$ the two intervals each contain the same number of complete periods. Those parts cancel. For the unsigned sum $S_d^+$ we retain them, giving

$$
 |S_d(a)|\ll\sqrt q\log(2q),\qquad
 |S_d^+(a)|\ll\sqrt q\big(\log(2q)+N/r_q\big). \tag{4}
$$

At $q=1$ the signed sum is zero. By (2) and (4), all $d\le N^2/\lambda^{10}$ satisfy

$$
 E_d\ll N^3/\lambda^8. \tag{5}
$$

For a set $A$ of $n$ consecutive powers of two modulo a prime $p$ with $n\le r_p$, we also use

$$
 E(A)\ll n^{5/2}\log^2(2p)+n^4/p . \tag{6}
$$

If $n\le p^{2/3}$, then $|AA|\le2n$, and [Roche-Newton, Rudnev and Shkredov, Theorem 6, equation (5)](https://arxiv.org/pdf/1408.0542#page=4) applied with all three sets equal gives $E(A)\ll n^{5/2}+n^2$. Its size condition holds since $n^2|AA|\le2p^2$. If $n>p^{2/3}$, the zero frequency contributes $n^4/p$. The other frequencies contribute $O(np\log^2(2p))$ by completion of the interval and Parseval. This proves (6), including the full subgroup when $n=r_p$.

## 3. Discarding exceptional factors

The mass of a set of moduli means its sum of $g(d)$. Moduli divisible by a fixed squarefree $a$ have mass at most $g(a)\sum_d g(d)$.

* Primes $p>\lambda^{100}$ of order below $\lambda^{20}$ divide $\prod_{j\le\lambda^{20}}(2^j-1)$. There are $O(\lambda^{40})$ such primes by taking logarithms, so the moduli containing any of them have mass $O(\lambda^{-59})$.
* Suppose some $p>\lambda^{100}$ has $\lambda^{20}\le r_p\le N$ and $p/r_p>\lambda^{10}$. By (3) and (6) its moduli satisfy $E_d\ll N^3/\lambda^8$, since $p\le N^5$.
* If $p>N\lambda^{10}$ and $r_p>N$, the $N$ powers are distinct modulo $p$. Now $E_d\le E_p^+\ll N^3/\lambda^8$ by (6).

After these steps every remaining prime factor satisfies

$$
 p\le N\lambda^{10},\qquad p/r_p\le\lambda^{100}. \tag{7}
$$

For the second inequality use the trivial bound on small primes. We can discard two further exceptional families.

* Moduli having more than $10u$ prime factors have mass $O(\lambda^2 2^{-10u})=O(\lambda^{-4})$ by the second product estimate in §1.
* Moduli with two distinct prime factors $p,p'$ for which $\gcd(p-1,p'-1)>\lambda^{10}$ have mass $O(\lambda^{-7})$. Indeed, for $a>\lambda^{10}$ the sum of $g(p)$ over $p\le P_0$, $p\equiv1\bmod a$ is $O(\lambda/a)$ just by summing over integers $1+ja$. Sum the square over $a>\lambda^{10}$ and multiply by $O(\lambda)$.

For every divisor $q$ of any remaining modulus, put $H_0=\exp(u^4)$. Then for sufficiently large $N$,

$$
 \frac{q}{r_q}
 \le \prod_{p\mid q}\frac{p}{r_p}
     \prod_{\substack{p<p'\\p,p'\mid q}}\gcd(r_p,r_{p'})
 \le H_0=N^{o(1)}. \tag{8}
$$

The first inequality follows by comparing the product of the orders with their least common multiple prime by prime. By (7) and the two exclusions the logarithm of the product is $O(u^3)$. This loss is small enough for the next step.

## 4. A divisor of intermediate size

Consider a remaining $d>N^2/\lambda^{10}$. Except on a family of mass $O(u^8/\lambda)$ it has a divisor $f$ with

$$
 N H_0^{12}\le f\le N^2/\lambda^{10}. \tag{9}
$$

To prove this, multiply its prime factors in decreasing order until the lower bound in (9) is reached. No single prime reaches it by (7). If the upper bound is overshot, the last prime and at least one earlier prime both lie in

$$
 \left(\frac{N}{\lambda^{10}H_0^{12}},\ N\lambda^{10}\right].
$$

The sum of $g(p)$ over this interval is $O(u^4/\lambda)$ by splitting into dyadic intervals and using $\pi(t)\ll t/\log t$. The total mass of moduli with two such primes is $O(\lambda(u^4/\lambda)^2)$, as claimed.

For $f$ satisfying (9), $r_f\ge f/H_0>N$ by (8), so the unsigned second moment modulo $f$ is $N$. Among fractions $a/f$ the number with reduced denominator $q\le H_0^4$ is $O(H_0^8)$. Their contribution to $E_f^+$ is at most $O(H_0^8N^4/f)=O(N^3/H_0^4)$. For all other denominators (4), (8), (9) give

$$
 |S_f^+(a)|\ll \sqrt f\log(2f)+N H_0/\sqrt q
 \ll N/\lambda^4+N/H_0 .
$$

Using the second moment for these fractions yields $E_d\le E_f^+\ll N^3/\lambda^8$. Together with (2), (5) and the mass bounds this proves

$$
 \sum_d g(d) E_d\ll N^3 u^8/\lambda . \tag{10}
$$

## 5. Returning to the starred sum

Use the finite product $B_0(h)$ obtained by retaining only primes $2<p\le P_0$ in both products defining $B$. This is defined even at zero. It is a constant at most one times $\sum_d g(d)\mathbf1_{d\mid h}$. By (10) its unrestricted signed sum satisfies the desired bound.

Removing any equality between two positions changes the signed sum modulo any $d$ by $O(N^2)$. For an opposite-side equality the remaining two powers must agree modulo $d$, giving at most $N$ in signed absolute total by the second moment in (2), times the $N$ choices of common index. For a same-side equality, fix the common index. The remaining two orbit elements must sum to a prescribed residue and have signed multiplicities bounded by one, so again their signed sum has absolute value at most $N$. Intersections of two or more distinct equalities involve at most two free indices. Inclusion-exclusion thus costs $O(N^2\lambda)$ after summing $g(d)$.

There is now no tuple with $h=0$. Only $O(N^2)$ tuples with $h\in\mathcal A$ remain by [the four-power count](FOURTH.md#2-extracting-a-fourth-moment). Their contribution is $O(N^2\lambda)$ since $B_0(h)\ll\lambda$.

Finally $0<|h|\le2^{N+1}$ has at most $O(N)$ distinct prime divisors. The remaining product changes $B_0(h)$ by a relative $O(N/P_0)$, using $\sum_{n>P_0}n^{-2}\ll1/P_0$ for the constant factors. The total error over all retained tuples is $O(N^5\lambda/P_0)=O(\lambda)$. This finishes (1).
