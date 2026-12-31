# Prime factors of the actual midpoint

For a pair of outputs $n-h,n+h$, can an extra condition $q\mid n$ hide or manufacture a correlation of the two primality indicators? We give a mean-square estimate for **any** subset of the integers on which both outputs have passed a small-prime sieve. The estimate applies to the joint primality event without assuming a lower bound for that event.

The proof uses a Selberg square and a local centering that makes the off-diagonal terms zero in the complete-period calculation. The [applications](ZERO_TRANSLATION.md) concern differences of powers of two. This note uses no spectral hypothesis. It is a working proof and has not been independently reviewed.

## 1. The estimate

Let $Y=\log X$, $I=[X,2X)$, $1\le h\le\sqrt X$, $W$ even squarefree with $W\le Y^{1/8}$, and $a\bmod W$ such that $a-h,a+h$ are units. Put

$$
 C=W/\varphi(W),\qquad
 S_W(2h)=\prod_{\ell\nmid W}\left(1-\frac1{(\ell-1)^2}\right)
        \prod_{\ell\mid 2h,\ \ell\nmid W}\frac{\ell-1}{\ell-2},
 \qquad U=\frac{C^2 S_W(2h)X}{WY^2},
$$

where $\ell$ denotes a prime. Take $E$ to be **any** subset of $n\in I$, $n\equiv a\bmod W$, with both $n-h,n+h$ free of primes below $X^\beta$, for fixed $0<\beta<1/2$. Write $T=|E|/U$. Fix $0<\theta<1/2$.

For primes $q\ge5$, $q\nmid Wh$, and a class $v\ne\pm h\bmod q$, define

$$
 T_q(v)=\frac{q-2}{U}\#\{n\in E:n\equiv v\bmod q\}.
$$

For **every** such $E$ we claim
$$
 \boxed{\displaystyle
 T\ll_\beta 1,\qquad
 \sum_{\substack{5\le q\le X^\theta\\q\ \mathrm{prime},\ q\nmid Wh}}
    \frac{1}{q-2}\max_{v\ne\pm h}|T_q(v)-T|^2
                    \ll_{\beta,\theta} T.}                         \tag{1}
$$

For $q\ge X^\beta$ it is possible that $n-h$ or $n+h$ is divisible by $q$. Section 4 handles this explicitly. The maximum can be taken separately for each prime and each event. In particular $v=0$ gives the prime-column statistic $n=dq$. A bounded total reciprocal weight of exceptional columns is permitted. The result does not assert small relative errors in each fixed interval of exponents.

## 2. A short nonnegative upper weight

Here are details to give the main-term normalization and coefficient size. Fix $\kappa>0$ with $\kappa<\beta$ and $2\kappa+2\theta<1$, and let $D=X^\kappa$. Use squarefree divisors supported on primes outside $W$ and the polynomial $F(n)=(n-h)(n+h)$. Put
$$
 \nu_\ell=\#\{h,-h\bmod\ell\},\qquad g_\ell=\nu_\ell/\ell,\qquad
 H_\ell=g_\ell/(1-g_\ell).
$$
Extend $g,H$ multiplicatively on this support. Write $G=\sum_{d\le D}H(d)$ and use
$$
 \lambda_d=\frac{\mu(d)}{G}\prod_{\ell\mid d}(1-g_\ell)^{-1}
     \sum_{\substack{e\le D/d\\(e,d)=1}}H(e),\qquad
 V(n)=\left(\sum_{d\le D,\ d\mid F(n)}\lambda_d\right)^2 .
$$

The coefficient at one equals one. The coefficients have size at most one by including every product of an allowed $e$ with a divisor of $d$ in $G$. On $E$, $V=1$. On a complete period in the class $a\bmod W$, the CRT gives
$$
    \mathbb E_{\rm per} V=\sum_{d,e}\lambda_d\lambda_e g([d,e])=1/G .
$$
Indeed $g([d,e])=g(d)g(e)\sum_{r\mid(d,e)}1/H(r)$. By finite Möbius inversion $\sum_{r\mid d}\lambda_d g(d)=\mu(r)H(r)/G$, where the sum is over multiples $d\le D$ of fixed $r$. Substitution proves the formula. This is the usual [Selberg upper sieve](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/) in quadratic form.

For a direct lower bound on $G$, take the Euler product $\prod_{\ell\le D^{1/10},\ \ell\nmid W}(1+H_\ell)$. Under these normalized weights the mean logarithm of a product is $\sum g_\ell\log\ell\le (1/5+o(1))\log D$ by Mertens. At least half the mass lies below $D$. Comparing to the ordinary Mertens product squared gives
$$
              1/G\ll_\kappa C^2 S_W(2h)/Y^2 .
$$
The local factor relative to $(1-1/\ell)^2$ is $\ell/(\ell-1)$ at $\ell\mid2h$ outside $W$ and $1-1/(\ell-1)^2$ otherwise. The omitted product tail is $1+o(1)$ uniformly since $h\le\sqrt X$. Each term of the square uses at most $2^{\omega([d,e])}=X^{o(1)}$ classes. Rounding the complete-period calculation on $I$ costs $X^{2\kappa+o(1)}=o(U)$. This proves the first bound in (1), using, for example, $\kappa<\min(\beta,1/4)$ for that bound alone.

## 3. Centered marks and the quadratic estimate

For each eligible prime choose an allowed $v_q$ and define
$$
 b_q(n)=\mathbf1_{n\equiv v_q\bmod q}
            -\frac{\mathbf1_{q\nmid F(n)}}{q-2},\qquad
 w_q=\frac1{q-2}.
$$

Under uniform sampling modulo $q$, the mean of $b_q$ conditional on either value of the flag $\mathbf1_{q\mid F(n)}$ is zero. Its conditional second moment is at most $w_q$. The weight $V$ sees only these flags, even at a prime appearing in one of its own divisors. For a squarefree product $l$ of eligible primes put $b_l=\prod_{q\mid l} b_q$, $w_l=\prod_{q\mid l} w_q$, allowing the empty product. For arbitrary real $c_l$ supported on $l\le X^\theta$,
$$
       \mathbb E_{\rm per} V\Big|\sum_l c_l b_l\Big|^2
                     \le G^{-1}\sum_l c_l^2 w_l .
$$
Condition on all flags in this finite calculation. The residues at the primes are independent under that conditioning. For $l\ne l'$ a prime of their symmetric difference supplies a centered factor. For equal indices use the conditional second moments and $V\ge0$.

We need an interval version without a factor proportional to the full period. For fixed $d,e,l,l'$ in the expansion the sum of absolute weights on one period of the CRT conditions is $X^{o(1)}$. At a prime of $[d,e]$ there are at most two roots, and an overlapping $b_q$ vanishes there. At other primes of $[l,l']$ use $\sum_{x\bmod q}|b_q(x)|\le2$ and $|b_q|\le1$. The class modulo $W$ contributes a single residue. Consequently the rounding error is at most
$$
 X^{2\kappa+o(1)}\left(\sum_l |c_l|\right)^2
       \le X^{2\kappa+2\theta+o(1)}\sum_l c_l^2 w_l ,
$$
by Cauchy–Schwarz and $1/w_l\le l$. This is $o(U)$ times the coefficient norm. Positivity and $V=1$ on $E$ imply
$$
       \sum_{n\in E}\Big|\sum_l c_l b_l(n)\Big|^2
                             \ll_{\beta,\theta} U\sum_l c_l^2 w_l .
$$
By Cauchy–Schwarz against the constant function on $E$ and taking $c_l=w_l^{-1}\sum_{n\in E}b_l(n)$ we get the simultaneous bound
$$
 \boxed{\displaystyle
       \sum_{l\le X^\theta}\frac1{w_l}
          \left|\frac1U\sum_{n\in E} b_l(n)\right|^2
                      \ll_{\beta,\theta} T .}                     \tag{2}
$$
All products here use the same choice of one residue per prime. This also bounds higher centered correlations of the marks. It does not bound an independently maximized residue class for each composite modulus.

## 4. Passing to ordinary residue counts

For the one-prime term put $D_q=U^{-1}\#\{n\in E:q\mid F(n)\}$. Then
$$
 \frac1U\sum_{n\in E}b_q(n)=w_q\big(T_q(v_q)-T+D_q\big).
$$
For $q<X^\beta$ the last term is zero. Each $F(n)$ has $O_\beta(1)$ distinct prime divisors at least $X^\beta$, so $\sum_q D_q\ll_\beta T$ and $\sum_q w_qD_q^2\ll_\beta X^{-\beta}T^2$. This absorbs the correction. Choose the maximizing residue at every prime before using (2). This proves (1).

For example if $E$ is the event that both outputs are prime, then $D_q=0$ throughout the stated range for large $X$. The bound says that large absolute changes in this joint count are sparse in reciprocal prime weight. It gives no lower bound when $E$ is empty.
