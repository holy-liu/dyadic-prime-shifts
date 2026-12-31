# Sieve bounds for a logarithmically weighted semiprime

This note supplies the inequalities in [Section 5 of the even determinant calculation](EVEN_DETERMINANT.md#5-bounds-and-the-remaining-question). It uses the same $T,P,A,B,U,b$, so $U=P+B$, $b=2\log 2$, and $T$ tests a separation of $2h$ with the full singular series. In units of $X/Y$ write $M(f)$ for the limiting mass of a single function. Thus $M(P)=1$, $M(B)=b$.

In this calculation we can use just the squarefree semiprimes $pr$ with $p<r$ and weight $2u$, $u=\log p/Y$. We first take $p\ge X^\eta$ for a fixed small $\eta>0$. Whenever $U$ is used in a limit without this restriction we take $X\to\infty$ followed by $\eta\downarrow0$. The [small-factor argument](EVEN_DETERMINANT.md#3-transferring-the-whole-table) justifies this for correlations with $P$ and $B$. For fixed rough partners the same estimate follows by sieving the large prime and the other output after fixing the small factor. All bounds below apply in either orientation.

## 1. Distribution inputs

We use the [linear sieve, Theorem LS](https://ford126.web.illinois.edu/Sieve_methods_notes_part6.pdf#page=1), the [prime and convolution forms of Bombieri–Vinogradov](https://terrytao.wordpress.com/2015/01/10/254a-notes-3-the-large-sieve-and-the-bombieri-vinogradov-theorem/) and the [Selberg square](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/). As in the [shifted sieve](MARKED_SIEVE.md#2-forward-sieve), the starting sequence in one position is a nonnegative weight $J$ on primes or on products of a fixed number of primes of exponents bounded below by a positive constant. The particular weights below impose order, fixed exponent cuts, and bounded piecewise smooth functions of a single exponent. We may use sums of these sequences.

For divisors $d$ coprime to $2h$ the condition on the other position selects a reduced class for the starting sequence. The local density for a prime $\ell\nmid 2h$ is $1/(\ell-1)$. The discrepancy summed to $\sqrt X/Y^C$ has arbitrary logarithmic saving by choosing $C$ sufficiently large, with main term the full mass divided by $\varphi(d)$. For the products use [the box argument](MARKED_SIEVE.md#3-the-switched-terms), separating a free prime other than the one carrying the coefficient. On box boundaries the sum of the selected residue counts is bounded by the divisor function of the shifted integer. Cauchy–Schwarz and the elementary divisor second moment make this negligible with arbitrarily fine inverse-logarithmic boxes. The same argument handles ordering ties. A shared prime of the starting integer and $2h$ must exceed a fixed power of $X$, so such terms can be discarded even with fixed divisor powers as weights. The starting position and the shifted position are in intervals with endpoints moved by $O(\sqrt X)$ from those of $I$.

In particular switching to a nonnegative product weight $J$ and sieving for a prime partner gives
$$
                      T(J,P)\le4M(J)+o(1).                        \tag{1}
$$
The factor four is the dimension-one upper sieve at level exponent $1/2$ and sieving exponent $1/4$. We do not use (1) for a general composite partner.

## 2. A variable penalty

Use the two parameter choices
$$
 (z,a)=(41/400,27/100)\quad\text{or}\quad (1/10,3/10),
           \qquad l=3/10 .
$$
Take $D$ supported on integers free of primes below $X^z$ and there put
$$
       D(x)=1-\sum_{\substack{p\mid x\\X^z\le p<X^l}}
                       w(\log_Xp),\qquad w(u)=\max(1/2,1-u/a).
$$
Let $J_3$ be the positive part of $D$ on products of three distinct primes. Then, up to negligible exceptions,
$$
                    U\ \ge\ 2a(D-J_3)+(1-2a)P.                    \tag{2}
$$
Indeed on a marked semiprime $2a(1-w(u))\le 2u$. Without a mark the smaller exponent is at least $l\ge a$ if the semiprime is sifted. Two marks have total penalty at least one. With at most one mark, four or more factors require exponent sum at least $z+3l\ge1$. At equality the limiting region has measure zero. More explicitly, the product is below $2X$ so each factor is within a factor of two of its minimum. The four prime counts give $O(X/Y^4)$ such products. Repeated factors on the sifted support cost $O(X^{1-z})$. These errors are negligible in the bounded tests using (2).

Here are the coefficients. Write $s=1/(2z)$ and
$$
       J_0(t)=\int_1^{\max(1,t-2)}\frac{\log v}{1+v}\,dv .
$$
The dimension-one upper function for $1\le t\le 4$ is $2e^\gamma(1+J_0(t))/t$. Integrating the lower delay equation gives, with the density factor included,
$$
 \begin{aligned}
 f&=4\left(\log(s-1)+\int_3^{s-1}\frac{J_0(t)}{t}\,dt\right),\\
 g&=\int_z^l \frac{2w(u)(1+J_0((1/2-u)/z))}{u(1/2-u)}\,du,\\
 T_3&=\int_z^{1/3}
        \frac{k(u)}{u(1-u)}
            \log\frac{1-u-\max(l,u)}{\max(l,u)}\,du,\qquad
 k(u)=\begin{cases}\min(1/2,u/a)&u<l,\\1&u\ge l.\end{cases}
 \end{aligned}                                                       \tag{3}
$$
In particular the extra integral in $f$ cannot be dropped when using the quoted numerical bounds at $s>4$. The leading product is $e^{-\gamma}\mathfrak S(2h)/(zY)$ by Mertens. In $g$ use the upper sieve after fixing a marked prime, with the level divided by that prime. The parameter ranges from $(1/2-l)/z$ to $s-1$. The marked errors have bounded multiplicity since the mark is at least $X^z$. The coefficient $T_3=M(J_3)$ follows by ordering the three primes and integrating the middle exponent from $\max(u,l)$ to $(1-u)/2$. Hence
$$
          T(D,J)\ge(f-g)M(J)-o(1),\quad T(J_3,P)\le4T_3+o(1).       \tag{4}
$$
For the first bound the sieve omits primes dividing $2h$ after removing the exceptional starting integers of Section 1. The nonnegative main sum for the penalty may be completed at excluded marks.

Using the first row in (2) and (4), the [directed bounds](check_even_determinant.py) give $8a(f-g-4T_3)\ge0.697573$. In particular
$$
           T(P,U),T(U,P)\ge0.697/4+0.46A-o(1).                     \tag{5}
$$

## 3. A square that covers most semiprime weights

Define a defect $\Theta$ on the same semiprimes by
$$
              d(u)=(2u-16u^2)_+,\qquad \Theta(pr)=d(u).
$$
Set $\Theta=0$ elsewhere. Its mass is
$$
       m=\int_0^{1/8}\frac{2-16u}{1-u}\,du=2-14\log(8/7).
$$
We claim
$$
                      T(U-\Theta,J)\le4 M(J)+o(1)                  \tag{6}
$$
in the successive limits specified above. Here $U-\Theta$ is nonnegative. To see this, put $Z=X^{1/4}/Y^C$. On squarefree $d$ coprime to $2h$ put
$$
 \rho(d)=\prod_{\ell\mid d}(\ell-2)^{-1},\qquad
 G(t)=\sum_{d\le t}\rho(d),\qquad
 G_p(t)=\sum_{d\le t,\ p\nmid d}\rho(d),
$$
where sums have this support. Use optimal Selberg coefficients with $\lambda_1=1$, $|\lambda_d|\le1$ and in particular
$$
                  \lambda_p=-\frac{p-1}{p-2}\frac{G_p(Z/p)}{G(Z)}
$$
for $p\le Z$, $p\nmid2h$. The full formula and diagonalization are those of [the short square](MIDPOINT_SAMPLING.md#2-a-short-nonnegative-upper-weight) with local density $1/(\ell-1)$. The square $(\sum_{d\mid x,\ d\le Z}\lambda_d)^2$ against $J$ therefore has normalized main term
$$
                  \frac{Y M(J)}{\mathfrak S(2h)G(Z)} .
$$
The discrepancy in Section 1 still permits the divisor multiplicities of the square. Indeed the grouped coefficient at modulus $r$ has absolute value at most $3^{\omega(r)}$ on squarefree moduli. Use Cauchy–Schwarz with one factor the sum of absolute discrepancies and the other their sum weighted by $9^{\omega(r)}$. The trivial progression bound $O_J(X/\varphi(r)+1)$ and the Euler product give $O_J(XY^{O(1)})$ for the latter.

Uniformly for $1\le t\le Z$ we have
$$
                   G(t)=\frac{\log t}{\mathfrak S(2h)}
                                      +O((\log Y)^{O(1)}).
$$
For detail convolve $1/d$ with coefficients whose local series in a formal variable $v$ are $(1+v/(\ell-2))(1-v/\ell)$ away from $2h$ and $1-v/\ell$ at primes dividing $2h$. Their total sum is $1/\mathfrak S(2h)$. Their absolute sum with weight $d^{1/\log Y}$ is bounded by a power of $\log Y$ by splitting the exceptional primes at $Y^2$. Thus both the logarithmic moment and the tail times $\log t$ have the stated bound. Sum the harmonic series after convolution. Excluding a single $p\ge X^\eta$ from $G$ changes it by $O(G(Z)/(p-2))$.

The normalized main term is consequently $4M(J)+o(1)$. On primes the square equals one. On semiprimes with $p\ge X^\eta$ it is at least $\min(1,16u^2)-o_\eta(1)$, by the formula for $\lambda_p$ or by $\lambda_p=0$ when excluded. This majorizes $2u-d(u)$ to within $o_\eta(1)$, including the $O(1/Y)$ width above $u=1/2$. Both endpoints are rough at fixed exponents, so their normalized pair count is bounded for fixed cuts by the two-position sieve. This proves (6) before sending the small cut to zero. Applying (1) to $\Theta$ for the prime partner gives
$$
                T(U,P),T(P,U)\le 4+4m+o(1).                       \tag{7}
$$

## 4. Two semiprime defects

We need a two-dimensional upper sieve only for the small defect. We claim
$$
                         T(\Theta,\Theta)\le17/108+o(1).             \tag{8}
$$
Fix the smaller primes $p,r$ with exponents $u,v$ in $[\eta,1/8]$. If either divides $2h$ then the other position shares a prime with $2h$, negligible at fixed $\eta$. If $p=r$ then $p\mid 2h$. For the remaining pairs the midpoint lies in a single class modulo $pr$. In its progression variable, $(n-h)/p,(n+h)/r$ are integer linear forms of slopes $r,p$ and determinant of absolute value $2h$. The length scale is $L=X/(pr)\ge X^{3/4}$.

The number with both forms prime is at most
$$
                (8+o(1))\mathfrak S(2h)L/(\log L)^2.
$$
For clarity, use the Selberg square with divisor cutoff $Z_2=\sqrt L/Y^{C_2}$, where $C_2$ is sufficiently large. Both remaining primes exceed the cutoff. The root counts $\nu_\ell$ are two away from $2hpr$ and one at primes of $2hpr$. The singular series is $\mathfrak S(2h)(1+O(X^{-\eta}))$. With density $\nu_\ell/\ell$, the diagonalizing sum for the square is
$$
 \sum_{\substack{d\le Z_2\\d\ {\rm squarefree}}}
                \prod_{\ell\mid d}\frac{\nu_\ell}{\ell-\nu_\ell}
       =(1+o(1))\frac{(\log Z_2)^2}{2\mathfrak S(2h)} .
$$
Use the convolution argument of Section 3 with $\tau(d)/d$ in place of $1/d$ and local correction $(1+\nu_\ell v/(\ell-\nu_\ell))(1-v/\ell)^2$. The correction has bounded absolute moments up to powers of $\log Y$ as before, now splitting primes dividing $2hpr$. The elementary harmonic divisor sum has leading term $(\log t)^2/2$ with $O(1+\log t)$ error. Rounding costs at most $\sum_{s\le Z_2^2}6^{\omega(s)}\ll Z_2^2 Y^{O(1)}$, by counting pairs of squarefree divisors with given least common multiple and then their root classes. This proves the constant eight.

After summing the weights by Mertens and enlarging the lower limits to zero, we obtain
$$
 T(\Theta,\Theta)
    \le 8\int_0^{1/8}\int_0^{1/8}
        \frac{(2-16u)(2-16v)}{(1-u-v)^2}\,du\,dv+o(1).
$$
For $0\le t\le1/4$ the convex function $(1-t)^{-2}$ lies below its chord $1+28t/9$. The mass and first moment of $2-16u$ on this interval of integration are $1/8$ and $1/192$. Thus the bound is $8((1/8)^2+(56/9)(1/8)(1/192))=17/108$ as claimed.

## 5. The signed self-correlation

Apply (6) twice, first with $J=U$ then on the opposite side with $J=\Theta$. Together with (8) this gives
$$
 T(U,U)\le 4(1+b)+4m+17/108+o(1)
                 <4b+4.680+o(1).                                  \tag{9}
$$
All uses of (6) with changing cutoffs can first be made on the same fixed cut $X^\eta$, followed by the successive limit. No uniform discrepancy estimate in $\eta$ is required.

For the lower bound use the **second** parameter choice of Section 2, now with starting weight $U-\Theta$. By (4) the forward term gives $(f-g)(1+b-m)$. On the switched term (6) with $J=J_3$ gives cost at most $4T_3$. This is the reason to remove the defect from the starting sequence. Put $j=T(P,\Theta)\ge0$. Using $T(U,\Theta)\ge j$ and (2) gives
$$
 \begin{aligned}
 T(U,U)
 &\ge 0.6\big[(f-g)(1+b-m)-4T_3\big]+0.4(T(P,U)-j)+j-o(1)\\
 &\ge 0.6\big[(f-g)(1+b-m)-4T_3\big]+0.4(0.697/4)-o(1)\\
 &>4b-4.035-o(1).
 \end{aligned}                                                      \tag{10}
$$
We used (5) in the second line. Equations (9) and (10), with the [even change of variables](EVEN_DETERMINANT.md#4-the-constants-in-the-even-layer-formula), prove the claimed interval for $T(K,K)$.

## 6. Reproducible bounds

The [integer script](check_even_determinant.py) uses 40,000 steps for the delay integral and each subinterval of the outer integrations. It imports outward logarithm intervals from [the rectangle calculation](check_rectangles.py). To compute $J_0(3+i/n)$ it bounds the numerator and denominator independently at the cell endpoints. In $f$ the final incomplete cell is omitted in the lower bound. In $g$ the delay is rounded upward at the left endpoint, $w$ is nonincreasing and $u(1/2-u)$ has its minimum at an endpoint. For $T_3$ the code uses the right endpoint for the increasing part of $k$ and the left endpoint for the log and for $u(1-u)$, splitting at $a/2,l$.

| $z$ | $a$ | lower $f$ | upper $g$ | upper $4T_3$ | lower $8a(f-g-4T_3)$ |
|---|---|---|---|---|---|
| $41/400$ | $27/100$ | 5.464358 | 3.706088 | 1.435321 | 0.697573 |
| $1/10$ | $3/10$ | 5.604717 | 3.911562 | 1.417044 | 0.662669 |

The last column uses the unrounded intervals. The second choice in (10) gives a lower bound of $-4.034118$ after subtracting $4b$ from its main expression. The same script checks $16(4+4m)^2<327.211$. The [Lean file](EvenDeterminantChecks.lean) verifies finite algebraic steps. Neither computation verifies the distribution estimates or the remaining determinant inequality.
