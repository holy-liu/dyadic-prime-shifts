# Absolute values at the square-root cutoff

This note proves a norm bound used to replace signed weights by [nonnegative weights on finitely many layers](OCCUPANCY.md). The absolute values in the band average are important. Complementation of divisors will introduce a sign depending on the integer, and the proof must remain valid after that sign change.

## 1. The estimate

Use $X,Y,I,A,B$ as in [the fixed split](README.md#the-question). For a real function $f$ supported on $[0,1/2]$, define

$$
 J_f(n)=\frac Y2\mathbf1_{n\in I,\ n\ {\rm odd}}
     \sum_{d\parallel n}(-1)^{\omega(d)}
                          \int_{\log d/\log n}^1 f(t)\,dt .
$$

Here $\omega(d)$ counts distinct prime factors, and $d\parallel n$ means that $d$ is a product of **whole** prime-power blocks of $n$. Take a trigonometric polynomial $G=\sum_{h\in S} b_h e(h\xi)$ where $e(x)=\exp(2\pi\mathrm i x)$. Both signs of the shifts and zero are allowed. Use the class

$$
        S\subset[-2\sqrt X,2\sqrt X]\cap\mathbb Z,\qquad
        |S|\le 1+Y/\log Y,\qquad \sum_{h\in S}|b_h|^2\le1.
$$

For any sequence $H$ supported in $I$, put $d\omega_H=4|\widehat H|^2d\xi/(XY)$, where the transform uses $e(-n\xi)$. We use two seminorms and their sum

$$
 \begin{aligned}
 \mathcal B(H)&=\max_{A'\in\{A,B\}}\left(\frac2X\sum_m
              \big(\mathbb E_{i\in A'}|H(m-2^i)|\big)^2\right)^{1/2},\\
 \mathcal G(H)&=\sup_G\left(\int |G|^2\,d\omega_H\right)^{1/2},
 \qquad \mathcal L(H)=\mathcal B(H)+\mathcal G(H).
 \end{aligned}
$$

**Proposition.** Suppose $f$ is continuous on $[0,1/2]$, $f(1/2)=0$, and its derivative is piecewise continuous with bounded variation there. Extend $f$ by zero to the right. Write

$$
      M=\sup |f'|+\operatorname{Var}_{[0,1/2]} f' ,
$$

using its one-sided values at breaks. We take $f$ to be the integral of this derivative plus its initial value. Uniformly for $|H(n)|\le |J_f(n)|$,

$$
              \boxed{\limsup_{X\to\infty}\mathcal L(H)\ll M.} \tag{1}
$$

If the support also lies in $[1/2-\eta,1/2]$ with $0<\eta\le1/4$, the right side is $O(M\sqrt{\eta})$. All constants are absolute. It is enough to prove the estimates for $M=1$ by homogeneity. The frequency norm includes the ordinary mass by taking $G=1$.

## 2. A complete-period bound, including pinned prime powers

Use $y\in[X,2X]$ to freeze the logarithmic scale. In the sum defining $J_f$ replace the lower limit by $\log d/\log y$, sum only over odd $d$ and omit the outer indicator. Write the result as $J_f(y;n)$ and use $\mathbb E_*$ for averaging $n$ over complete odd periods. Equivalently the valuations at odd primes are independent with $\Pr(v_p\ge k)=p^{-k}$. All tests depend on finitely many valuations capped at finite heights. One can use the full geometric distributions and then ignore the excess valuation.

For $f$ of bounded variation on $[0,\infty)$ supported on $[0,1/2]$, let $A_f=\|f\|_\infty+\operatorname{Var}f$. If the odd primes dividing a squarefree $Q$ are **excluded from $d$**, then

$$
 \mathbb E_* |J_f^{(Q)}(y;n)|^2
                    \ll Y A_f^2 (Q/\varphi(Q))^2 .\tag{2}
$$

To see this, first take $f=\mathbf1_{[0,v]}$ with $0<v\le1/2$. Then $J_f^{(Q)}$ is $Y/(2\log y)$ times the unitary divisor sum $D_{y^v}$ with the same exclusions. Use the absolute coefficient estimate in [the complete-period calculation](UNITARY_NORMS.md#2-complete-period-calculation). It works for all $1\le T\le\sqrt{2X}$ since the bound on the smoothed Moebius sum is uniform. For $(q,Q)>1$ the coefficient is zero. For $(q,Q)=1$, each new excluded prime in the proof replaces the local factor of $\zeta(1+s)A_q(s)$ by $(1-p^{-1-s})^{-1}$. The absolute coefficient bound is therefore

$$
       \ll \frac Q{\varphi(Q)}\frac{2^{\omega(b(q))}}q
            \left(\frac q{\varphi(q)}\right)^2,\qquad
       b(q)=\prod_{p^2\mid q}p,\quad q/b(q)\le T .
$$

Squaring, multiplying by $\varphi(q)$ and summing gives (2), by the same split into a powerful part and a squarefree part used there. Integrate the step functions against the signed measure $-df(v)$, using a right-continuous version of $f$ and ignoring changes at single points. Its total variation is at most $A_f$. This proves (2).

Now prescribe the exact valuations at all primes dividing $Q$. Expanding over the possible blocks of those primes gives at most $2^{\omega(Q)}$ terms, each as in (2) with $f(t)$ replaced by $f(t+v)$ for some $v\ge0$. Thus the conditional bound on the square costs at most an extra $4^{\omega(Q)}$. Moreover, if one prescribed block is $p^j$ with $j\ge1$, combine the terms with and without that block. The function is now a translate of

$$
             f(t)-f(t+\theta),\qquad \theta=\frac{j\log p}{\log y}.
$$

For continuous $f$ vanishing at the cutoff, write $B_f=\|f'\|_\infty+\operatorname{Var}_{[0,\infty)} f'$, including a possible jump to zero. The new size in (2) is at most $\min(2A_f,\theta B_f)$ by integrating the translates of $f'$.

For any finite set of odd primes $\mathcal P$ let $U(n)=\prod_{p\in\mathcal P,\,p\mid n}(1-1/p)^{-1}$. It follows that

$$
 \begin{aligned}
 \mathbb E_* |J_f(y;n)|^2 U(n)&\ll Y A_f^2,\\
 \mathbb E_* |J_f(y;n)|^2 U(n)\mathbf1_{p\mid n}
                        &\ll Y B_f^2 (\log p/Y)^2/p
                               \qquad(p\ {\rm odd\ prime}).
 \end{aligned} \tag{3}
$$

In fact expand $U$ over squarefree $d$ with coefficients $1/\varphi(d)$. For the first line prescribe valuations on $Q=d$, at cost $1/d$ for positive valuations. The series with terms $4^{\omega(d)}(d/\varphi(d))^2/(d\varphi(d))$ converges. In the second line remove a possible factor at $p$ from $U$ at cost at most two and add $p$ to the prescribed set. Sum the squared translation cost using $\sum_{j\ge1}j^2p^{-j}\ll1/p$. This proves (3) with absolute constants.

## 3. A positive weight for Cauchy–Schwarz

Take $Y^{-3/4}\le\delta\le1/4$ and $z=X^{\delta/100}$. For odd positive $n>1$ define

$$
 W_z(n)=\min\left(1,\frac{\log P^-(n)}{\log z}\right)^{3/2},
$$

where $P^-(n)$ is the least prime factor. Set $W_z(1)=1$. We will use

$$
  W_z(n)^{-1}\le 1+\sum_{\substack{p\le z\\p\mid n}}
                            (\log z/\log p)^{3/2} . \tag{4}
$$

We need a short upper bound for $W_z(n+h)$, uniformly at nonzero even $h$. Ignore the odd primes dividing $h$ and put $R(h)=|h|/\varphi(|h|)$. For $0\le t\le1$ sieve out the remaining odd primes below $w=z^t$. Use intervals
$[w^{2^{-j-1}},w^{2^{-j}})$ for $j=0,1,\ldots$, stopping once no odd primes remain below the current lower endpoint. If $w\le3$, use no primes. On interval $j$ truncate inclusion-exclusion for the divisors of $n+h$ at the even order $2j+2$. This is a nonnegative upper bound on the indicator of no hits, by the binomial identity for alternating partial sums. Multiply these bounds over the intervals to obtain $S_t(n+h)$. Then

$$
 \begin{aligned}
 W_z(n+h)&\le\int_0^1 S_t(n+h)\tfrac32\sqrt t\,dt,\\
 S_t(m)&=\sum_{\substack{e\mid m\\e\le z^8}} b_e(t),\qquad |b_e(t)|\le1 .
 \end{aligned} \tag{5}
$$

The exponent is $\sum_{j\ge0}(2j+2)2^{-j}=8$ and the factors use disjoint primes.

Condition on all odd-prime valuations of $n$ used in the calculation, leaving its unit parts uniform. At an included prime $q$, the probability of $q\mid n+h$ is zero if $q\mid n$ and $1/(q-1)$ otherwise. The events are independent in this conditional distribution. In any one interval the sum of their probabilities is bounded by an absolute constant by Mertens' estimate. Every probability is at most $1/2$, so the true probability of no hits on that interval is bounded below by an absolute positive constant. The truncation excess in expectation is at most $C^{2j+3}/(2j+3)!$ by the next inclusion-exclusion term. The product of the relative losses over all intervals is consequently bounded by an absolute constant.

For $q\nmid n$ the local survival probability is at most $1-1/q$. Reinsert all missing factors, using $R(h)$ for the primes of $h$ and the $U(n)$ of (3) for the primes of $n$, with $\mathcal P$ all odd primes up to $z$. This yields

$$
 \mathbb E_*\big[S_t(n+h)\mid (v_p(n))_p\big]
         \ll \frac{R(h)U(n)}{1+t\log z}.
$$

The integral with density $(3/2)\sqrt t$ is $O(R(h)U(n)/\log z)$. Multiplying this inequality by $|J_f(y;n)|^2$ and the right side of (4), then using (3), bounds the resulting complete mean by

$$
    \ll \frac{R(h)}{\delta}
                  \left(A_f^2+\delta^2 B_f^2\right). \tag{6}
$$

Indeed $\sum_{p\le z}(\log p)^{1/2}/p\ll(\log z)^{1/2}$ by partial summation. This explains the need for cancellation between the two terms of a prescribed prime-power block in (3).

## 4. The integer interval with space below the cutoff

Suppose $f$ is supported on $[0,1/2-\delta]$, with $A_f+B_f\le C_0$ for an absolute constant. For every nonzero even $|h|\le4\sqrt X$,

$$
 \begin{aligned}
 \frac1X\sum_{n}|J_f(n)J_f(n+h)|
     &\ll \frac{R(h)}{\delta}(A_f^2+\delta^2 B_f^2)+O(Y^{-10}),\\
 \frac1X\sum_n |J_f(n)|^2&\ll Y A_f^2+O(Y^{-10}).
 \end{aligned} \tag{7}
$$

All estimates are uniform over the indicated $\delta$. For the first bound it suffices by symmetry and the arithmetic-geometric mean inequality to estimate
$|J_f(n)|^2 W_z(n+h)/W_z(n)$ on the overlap of the supports. Use (4) and (5). The mean with frozen $y$ in place of $n$ in the two cutoffs is bounded by (6) over complete periods. The second bound uses (2) directly.

Here is the rounding argument. Expand $d\parallel n$ by inclusion-exclusion into $a d\mid n$ with $a\mid d$ and coefficient $\mu(a)$. There are $O(X^{1/2-\delta}Y)$ tests for each $J_f$, as $d\le (2X)^{1/2-\delta}$. Every pair of tests in the square, a term of (4), a term of (5) and odd parity specify either no integers or one residue class. For every subinterval the count differs from length times density by $O(1)$. For each $d$ the coefficient depending on $y$ has supremum and total variation $O(Y)$, as the lower endpoint of the integral is monotone. Thus partial summation costs at most a fixed power of $Y$ for each combination. The total normalized error is

$$
                 \ll X^{-2\delta}z^9Y^{O(1)}\ll Y^{-10}.
$$

This bound holds before the averaging in $t$. The main term is the integral in $y$ over the overlap with odd density $1/2$ of exactly the complete expectation just estimated. This proves (7).

To sum over the bands, we use
$\mathbb E_{i,j\in A',\, i\ne j}R(2^i-2^j)\ll1$
for either band. Indeed the odd part expands over $d\mid 2^{|i-j|}-1$ with coefficients $\mu(d)^2/\varphi(d)$, and the probability for each $d$ is $O(1/\operatorname{ord}_d 2)$ with order 1 at $d=1$. For order at most $T$, all these $d$ divide $\prod_{j\le T}(2^j-1)$. The sum of their coefficients is $O(\log(2T))$, since the logarithm of this product is $O(T^2)$ and the reciprocal Euler factors may be split at $(2T)^3$ using Mertens' estimate. Dyadic summation proves the assertion.

For $\mathcal G$ use the elementary bound $\max_{0<|h|\le4\sqrt X}R(h)\ll1+\log Y$, by the same split at $Y^2$. The off-diagonal in $\int |G|^2d\omega_H$ costs at most $4|S|/Y$ times the largest bound on a nonzero shift in (7). Odd shifts vanish. In $\mathcal B^2$ the diagonal has weight $O(1/Y)$. We obtain for both tests and any $|H|\le |J_f|$

$$
          \mathcal L(H)\ll \delta^{-1/2}(A_f+\delta B_f)+Y^{-4}.
                                                               \tag{8}
$$

## 5. Summing the scales

For a piece that reaches the cutoff we still have

$$
                \frac1X\sum_n |J_f(n)|^2\ll Y A_f^2 .\tag{9}
$$

For the complete-period main term this is (2). For the discrepancy repeat [the compatible unitary divisor count](UNITARY_NORMS.md#3-the-zero-difference-on-the-integer-interval) with $T_*=\sqrt{2X}$. Indeed the coefficient of $d\parallel n$ has supremum and total variation
$\ll A_f(\log(T_*/d))_+$. Thus the same proof gives $O(A_f^2(1+\log Y)^5)$ for the discrepancy, which is enough for (9).

Normalize $M=1$. Let $\chi$ be zero on $[0,1]$, linear from 0 to 1 on $[1,2]$ and one thereafter. With $v=1/2-t$, decompose $f$ into the pieces

$$
       f_\delta(t)=f(t)\,[\chi(v/\delta)-\chi(v/(2\delta))],
       \qquad \delta=2^{-j},\quad j\ge2,\quad \delta\ge Y^{-3/4}
$$

on $[0,1/2]$, and a final remainder. Each piece has $\delta\le v\le4\delta$ wherever nonzero. As $f(1/2)=0$, we have $A_{f_\delta}\ll\delta$ and $B_{f_\delta}\ll1$. For the derivative bound use the product rule on each linear interval and include the jumps of the cutoff derivative multiplied by $O(\delta)$. By (8) the cost is $O(\sqrt\delta+Y^{-4})$.

The smallest retained $\delta$ is less than $2Y^{-3/4}$. Telescoping shows that the remainder is supported on $0\le v\le4Y^{-3/4}$ and has $A$-size $O(Y^{-3/4})$. By (9) even its ordinary normalized squared norm is $O(Y^{-1/2})$. The triangle inequality for shifts bounds $\mathcal B$ by $O(Y^{-1/4})$, and $|G|\le\sqrt{|S|}$ gives the same bound on $\mathcal G$. These estimates also hold after multiplying by any function of modulus at most one.

To cover a general $H$ in (1), write $H=\lambda J_f$ with $|\lambda|\le1$ and apply the bounds to each piece with this same multiplier. Sum the geometric series. For support within $\eta$ of the cutoff only scales $\delta\le\eta$ can contribute. This proves (1) and the stronger bound at the endpoint.
