# Opposite directions at the same integer

Use $X,Y,I,A,B$ from [the fixed split](README.md#the-question). Choose $i\in A,j\in B$ independently and uniformly. Put $D=h_{ij}=2^j-2^i$ and $T(r)=Y^2\#\{n,n+r\in I\cap\mathbb P\}/(2X)$. Define
$$
        P_X=\mathbb E T(D),\qquad U_X=\mathbb E T(D_1+D_2)
$$
with independent copies $D_1,D_2$. Here $U_X$ counts pairs of primes. It differs from the error statistic used elsewhere in this repository. We obtain
$$
                  \boxed{\liminf_X(U_X+0.386 P_X)>0.0721.}           \tag{1}
$$
The same bound holds with any fixed minimum spacing among the four exponents of $U_X$, keeping its original denominator. If the split fails on a sequence, the two directions must occur together frequently at the same integer. See [the four origins](FOUR_ORIGINS.md) for a simultaneous incidence result and [the common multiplier](COMMON_MULTIPLIER.md) for tables.

The [polygon inequality](DOUBLING_POLYGON.md) charges the negative contribution to the second moment of the **sum** of the band counts. A small $P_X$ reduces this second moment. The next two sections calculate the diagonal correction and the main terms.

## 1. The comparison sequence

Put $F(n)=(Y/2)\mathbf1_{I\cap\mathbb P}(n)$. Write $c_q$ for the Ramanujan sum and $\mu$ for the Möbius function. For $Q=\lfloor\sqrt X/Y^{B_0}\rfloor$ with $B_0$ a sufficiently large constant use
$$
 Z(n)=\mathbf1_{\{n\in I,\ n\ {\rm odd}\}}
          \sum_{q\le Q,\ q\ {\rm odd}}\mu(q)c_q(n)/\varphi(q),
 \qquad G=F-Z .
$$
Write $C(J,K;r)=(2/X)\sum_n J(n)K(n+r)$. For even $|r|\le 2\sqrt X$ put
$$
                    S_Q(r)=\sum_{q\le Q,\ q\ {\rm odd,\ squarefree}}
                                        c_q(r)/\varphi(q)^2 .
$$
Then uniformly
$$
 \begin{aligned}
 C(Z,Z;r)&=(1+O(X^{-1/2}))S_Q(r)+o(1),\\
 C(F,Z;r),\ C(Z,F;r)&=(1+O(1/Y))S_Q(r)+o(1).                       \tag{2}
 \end{aligned}
$$

For the first line insert $c_q(n)=\sum_{d\mid(q,n)}d\mu(q/d)$ twice. Apply the Chinese remainder theorem with parity fixed. The total rounding error is
$$
 \ll X^{-1}\left(\sum_{q\le Q}
            \frac{\sum_{d\mid q}d}{\varphi(q)}\right)^2
             \ll X^{-1}Q^2Y^{O(1)}=o(1).
$$
For instance $(\sum_{d\mid q}d)/\varphi(q)\le\tau(q)^2$. Evaluate the periodic main term by primitive fractions. Only equal denominators pair, giving the sum displayed times the overlap length divided by $X$.

For the second line expand the same divisor formula once. The absolute coefficient of any modulus $d$ is at most $\sum_{q\le Q,\ d\mid q}d/\varphi(q)\ll Y^{O(1)}$. Use [Bombieri–Vinogradov with a maximum over endpoints and reduced classes](https://terrytao.wordpress.com/2015/01/10/254a-notes-3-the-large-sieve-and-the-bombieri-vinogradov-theorem/) on the overlap interval, choosing $B_0$ to absorb the log powers. Prime counts follow by partial summation and discarding higher prime powers, the latter costing $O(QX^{-1/2}Y^{O(1)})$ after normalization. Non-unit classes contain none of these primes. On uniform units the average of $c_q(n+r)$ is $\mu(q)c_q(r)/\varphi(q)$ at squarefree $q$. The normalized prime mass is $1+O(1/Y)$.

The diagonal $S_Q(0)$ is $Y/4+o(Y)$. Indeed the sum of $\mu^2(q)/\varphi(q)$ over odd $q\le Q$ is $\tfrac12\log Q+O(1)$. Factoring out the series of $1/n$ leaves the factor $1-2^{-1-s}$ and, at odd primes $p$, the factors $(1+p^{-s}/(p-1))(1-p^{-1-s})$. The remaining coefficients are absolutely summable even with a logarithmic weight, and their sum is $1/2$.

Off zero $S_Q(r)=\mathfrak S(r)+o(1)$ with the [pair series](PAIR_DISTRIBUTION.md) and a uniform error. The full product follows from $c_p(r)=p-1$ at divisors and $-1$ elsewhere. The absolute tail is at most
$$
 Q^{-1/4}\sum_{q\ {\rm odd,\ squarefree}}
             \frac{q^{1/4}|c_q(r)|}{\varphi(q)^2}
           \ll_\epsilon Q^{-1/4}|r|^\epsilon .
$$
Away from prime divisors the factors are summable after subtracting one. At divisors they are $1+O(p^{-3/4})$, giving the bound. The error $O(\mathfrak S(r)/Y)$ in (2) also tends to zero by Mertens up to $Y^2$ and a divisor count above it.

## 2. Two averages of local factors

Set $C_2=\prod_{p>2}(1-(p-1)^{-2})$. For odd squarefree $q$ put $t_q=\operatorname{ord}_q 2$, $w_q=\prod_{p\mid q}1/(p-2)$ and $t_1=1$. The average of $\mathfrak S(2^j-2^i)$, whether on different bands or within one band with equal indices removed, tends to
$$
                          \beta=C_2\sum_q w_q/t_q .
$$
For $D_1+D_2$ the mean tends to
$$
 \Gamma=\sum_q\frac1{\varphi(q)^2}
          \sum_{h\bmod q}^{*}
          \left|\frac1{t_q}\sum_{i=1}^{t_q}e(h2^i/q)\right|^4,
          \qquad e(t)=\exp(2\pi i t).
$$
Both sums use these odd squarefree moduli, including the term one. First expand the product on $p\le Y^3$ as a fixed factor times $\sum_{q\mid r}w_q$ over the supported moduli. The omitted primes contribute $1+o(1)$ uniformly on the nonzero shifts used here. For one free exponent with coefficient $1$ or $-1$, divisibility has probability at most $1/t_q+O(1/Y)$ by fixing the others. Removing equal indices can only decrease the numerator. The summed errors are $o(1)$ by Mertens and the series for $\beta$ converges by the order bound below. Thus one can first work with a fixed finite prime set and then increase it. For a single difference the limiting divisibility probability is $1/t_q$. For two differences expand the same finite product instead in Ramanujan sums. Independence and equal limiting orbit means in each band give the fourth powers in $\Gamma$.

The bounds used here are
$$
                        \beta<1.304,\qquad \Gamma>1.0524 .            \tag{3}
$$
For the first, repeat the [finite order sum and dyadic tail argument](FIXED_CORNERS.md#a-numerical-upper-bound-with-a-tail-estimate) with $w_p$ in place of $c_p$, including 3 and 5. The same bound $1.501/p$ above $2^{20}$ applies, as does the geometric tail. For $C_2$ stop below $2^{20}$, rounding up. The [calculation](check_bidirectional.py) compares squares of positive quantities. For the second, keep just the term one and the nineteen moduli listed there. Writing $H_q(s)$ for the histogram of ordered sums of two powers modulo $q$ in a full period, each retained term equals
$$
   \frac{\sum_{s,t}H_q(s)H_q(t)c_q(s-t)}{t_q^4\varphi(q)^2}.
$$
All omitted terms are nonnegative.

## 3. The inequality for primes

Write $d\nu_J=(2/X)|\sum_n J(n)e(n\xi)|^2d\xi$ on the unit circle. With the phase means $a,b$ of the low and high bands, use $z=a\bar b,\ u=\Re z,\ d=(|a|^2+|b|^2)/2$. By orthogonality,
$$
             \int u\,d\nu_F=P_X,\qquad
             \int\Re(z^2)\,d\nu_F=U_X .
$$
For $C(F,F;r)-C(G,G;r)$, expand and apply (2). At a nonzero shift this gives $\mathfrak S(r)+o(1)$ and at zero $Y/4+o(Y)$. Only $d$ includes zero, with coefficient $(1/|A|+1/|B|)/2\sim4\log(2)/Y$. Thus
$$
 \begin{aligned}
     \int(d+u)\,d(\nu_F-\nu_G)&=\log 2+2\beta+o(1),\\
     \int\Re(z^2)\,d(\nu_F-\nu_G)&=\Gamma+o(1).
 \end{aligned}
$$
For the true primes themselves, the diagonal uses $C(F,F;0)=Y/2+o(Y)$. The [two ranges of the upper sieve](PAIR_DISTRIBUTION.md) bound the other terms in $d$, with the mean of their two coefficients strictly below $3.416$. Hence
$$
                \int d\,d\nu_F\le2\log 2+3.416\beta+o(1).
$$
Integrate the polygon inequality against the nonnegative measure $\nu_G$. This gives
$$
 \begin{aligned}
 U_X+0.386P_X
 &\ge\Gamma-0.386(\log 2+1.416\beta)+o(1),\\
 \liminf_X(U_X+0.386P_X)
 &\ge1.0524-0.386(0.69315+1.416\cdot1.304)\\
 &=0.072108996 .
 \end{aligned}
$$
Any fixed spacing exclusion costs $o(1)$ because the fraction of deleted assignments is $O(1/Y)$ and every sum is nonzero. The ordinary two-position upper sieve gives $T(r)\ll\mathfrak S(r)\ll\log Y$ for $0<r\le2\sqrt X$. This proves (1).

The numerical conclusion would imply $\liminf P_X>0$ from $\limsup U_X\le0.0721$. We have no reason to expect that last upper bound from the local factors. The use of (1) here is to force simultaneous structure when $P_X$ is small. The [Lean file](BidirectionalChecks.lean) and [integer calculations](check_bidirectional.py) check finite steps. The distribution estimates, the sieve and the passage to limits are a written argument.
