# Two signed weights on products of an odd number of primes

The [earlier composite weight](EVEN_SPECTRUM.md) uses integers with an **even** number of distinct prime factors, including semiprimes. Here both endpoints can be restricted to **odd** numbers of factors, at least three, with an upper bound on the largest prime factor. We give the coefficients and their signs first. For the analytic justification see [the restriction estimate for a smooth cutoff](ODD_RESTRICTION.md) and [the cross correlation of the two weights](ODD_CROSS.md).

## 1. Definition

Fix any $1/2<\theta<6/11$, and put $\alpha=1-\theta$. Choose a nonnegative smooth density $\chi$ of integral one supported in a compact subinterval of $(\alpha,\theta)$, symmetric about $1/2$. Write
$$
      \Phi_\chi(x)=\int_x^\infty\chi(u)\,du .
$$
Thus $\Phi_\chi=1$ on $(-\infty,\alpha]$, $\Phi_\chi=0$ on $[\theta,\infty)$ and $\Phi_\chi(x)+\Phi_\chi(1-x)=1$.

Write $I=[X,2X)$, $Y=\log X$, $a=Y\mathbf1_{I\cap\mathbb P}$. At an odd squarefree integer $n\in I$ with prime factors $p_1,\ldots,p_j$, let
$$
   x_i=\frac{\log p_i}{\log n},\quad x_U=\sum_{i\in U}x_i,\qquad
   F_\chi(n)=\sum_{U\subseteq\{1,\ldots,j\}}(-1)^{|U|}\Phi_\chi(x_U).
$$
Use the following weight given entirely on composites, and zero elsewhere:
$$
 \boxed{\displaystyle
   O_\chi(n)=-Y F_\chi(n)
       \quad\left(
       \begin{array}{c}
         n\in I\text{ odd and squarefree},\quad j\ge3\text{ odd},\\
         \max_i x_i<\theta
       \end{array}\right).}                                        \tag{1}
$$
The power bound is relative to $n$, and $\theta$ can be as close to $1/2$ from above as desired, fixed before $X\to\infty$.

On all integers there is the exact identity
$$
        a=O_\chi+H_\chi,\qquad
        H_\chi(n)=Y\mathbf1_{n\in I,\ n\ {\rm odd\ squarefree}}
                  \sum_{d\mid n}\mu(d)\Phi_\chi(\log_n d).           \tag{2}
$$
On a prime the divisor sum is 1. For $j$ even the two signs at $U$ and its complement agree. The two values of $\Phi_\chi$ add to one, so the sum equals half of $(1-1)^j=0$. Next suppose a composite has some $x_i\ge\theta$. Every subset containing $i$ has value zero and all other subsets have value one. Their alternating sum is $(1-1)^{j-1}=0$. This proves (2). It matters here that the denominator in $x_i$ is $\log n$ exactly.

## 2. Signs and sizes

With $J(x)=1-\Phi_\chi(x)$, the coefficients on a product of three distinct odd primes are
$$
             O_\chi(n)/Y=2(1-J(x_1)-J(x_2)-J(x_3)).                 \tag{3}
$$
They lie in $[0,2]$. At least one coordinate is at most $1/3<\alpha$, and on the other two, say $y,z$, we have $J(y)\le J(1-z)=1-J(z)$. The coefficient equals 2 whenever all three coordinates are at most $\alpha$.

The sign can change on products of five factors. If $j=2l+1\ge3$ and the largest $l$ coordinates sum to at most $\alpha$, then
$$
          O_\chi(n)/Y=-\sum_{k=0}^l(-1)^k\binom{2l+1}k
                          =(-1)^{l+1}\binom{2l}l .
$$
Indeed the subsets of size at most $l$ have value one and the others have value zero by complementation. The last identity follows from Pascal's rule. Thus the indicated regions on three, five, seven and nine factors give respectively $2,-6,20,-70$. These are coefficients, not claims about the frequencies of these regions at a shifted prime.

Every term in (1) can be grouped into three nontrivial factors each smaller than $n^\theta$. Repeatedly combine the two smallest logarithmic coordinates until three blocks remain. With $k\ge4$ coordinates of sum one, the two smallest have sum at most $2/k\le1/2<\theta$. If the initial factors exceed $n^\eta$, the three final blocks still do. The [absolute truncation](ODD_TAILS.md) gives a way to impose fixed lower bounds for a prescribed accuracy.

## 3. Choosing the two weights

For two densities define $K(\chi,\psi)=\int\chi(u)\psi(u)\,du$. A single density satisfies
$$
            K(\chi,\chi)\ge\frac1{2\theta-1}>11
$$
by Cauchy–Schwarz. This creates a large diagonal term when using just one composite sequence. There is a simple way of keeping the original diagonal exactly in the limit.

Choose two symmetric smooth probability densities $\chi_1,\chi_0$ with disjoint supports as above, put $J_1=K(\chi_1,\chi_1)$, and set
$$
          \chi_2=\frac2{J_1}\chi_1+
                       \left(1-\frac2{J_1}\right)\chi_0 .
$$
Then $\chi_2$ is another such density and **$K(\chi_1,\chi_2)=2$**. For an explicit choice, take an even smooth probability bump supported on $[-1,1]$, for example the normalized function $\exp(-1/(1-x^2))$ on $|x|<1$ and zero elsewhere. Use its probability rescalings of radius $(\theta-1/2)/8$, one at $1/2$ for $\chi_1$ and an equal mixture of two at $1/2\pm(\theta-1/2)/2$ for $\chi_0$.

The [transfer theorem](ODD_CROSS.md) uses $O_{\chi_1}$ at one end and $O_{\chi_2}$ at the other. Their cross spectrum is signed. In particular a nonnegative spectral inequality cannot simply be applied to that spectrum.
