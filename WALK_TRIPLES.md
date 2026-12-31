# Two primes on opposite sides and all intermediate sites

Here $A,B,I,X,Y$ are as in [the question](README.md#the-question). Write $N=|A||B|$. Take any integer $g\ge2$ fixed, and integer bounds $k_0\le k_1$ with $k_0\to\infty$. Let $2\le z\le X^{1/1000}$ and assume
$$
                             16^{k_1}=o(\log z).                     \tag{1}
$$
For all but $o(X/Y)$ primes $p\in I$, simultaneously at every $k_0\le k\le k_1$, the number of **distinct** prime pairs $q<p<r$ in $I$ of the following form is
$$
                 \boxed{\displaystyle (1+o(1))\frac{4N^{2k}}
                                        {Y^2(k!)^4}.}               \tag{2}
$$
Choose $k$ low and $k$ high exponents on each side, all $4k$ exponents at mutual distances at least $g$. For a subset $U$ of these exponents let
$$
                d(U)=\sum_{j\in U\cap B}2^j-\sum_{i\in U\cap A}2^i.
$$
With $U_-$ the left half and $U_+$ the right half, require
$$
     q=p-d(U_-),\qquad r=p+d(U_+).
$$
Of **all** $2^{4k}$ sites $q+d(U)$ exactly the three specified ones are prime. Every other one has a prime factor at most $z$. We can require all sites to be in $I$.

Thus $h_{ij}+h_{kl}=h_{il}+h_{kj}$ can be used repeatedly. Every matching of the $2k$ low exponents to the $2k$ high exponents gives the same pair $q,r$. In every order of every matching all interior points are composite, with the sole possible exception of $p$, visited precisely when the left subset is completed before taking any right exponent. The count also allows inspection of subsets with unequal numbers of low and high exponents.

For example, choose any fixed $0<\epsilon<1$. We may take $k_1=\lfloor(1-\epsilon)\log_{16}Y\rfloor$ and $z=\exp(Y^{1-\epsilon/2})$. If only the balanced subsets are to be tested, replace (1) by $\binom{4k_1}{2k_1}=o(\log z)$. In the latter version all conclusions about other sites refer to those subsets.

## 1. An upper bound with different sieve limits

For distinct integer shifts $u_1,\ldots,u_j$ with $j=3$ or $4$, $|u_i|\le X/2$, count integers $n\in I$ such that the first three translates are prime and, for $j=4$, the last translate has no prime factor at most $z$. With $H=\prod_{a<b}|u_a-u_b|$ we have the uniform bound
$$
              \ll\frac{X}{Y^3(\log z)^{j-3}}
                  \prod_{\ell\mid H,\ \ell>2\ \mathrm{prime}}(1+C/\ell)
                                                                         \tag{3}
$$
for some absolute constant $C$.

Here are details for uniformity in $z$. At primes $\ell\le w=X^{1/1000}$ forbid the residues $-u_i$ for $i\le3$, including also $-u_4$ if present and $\ell\le z$. Let $\rho_\ell$ be the number forbidden. We can suppose $\rho_\ell<\ell$, since otherwise the count is zero. For squarefree products of these primes put $a_d=\prod_{\ell\mid d}\rho_\ell/\ell$, $g_d=\prod_{\ell\mid d}\rho_\ell/(\ell-\rho_\ell)$. Set $D=X^{1/10}$, $G=\sum_{d\le D}g_d$ over these products, including one. Use the square of the sum of weights $\lambda_d$ over $d\le D$ for which the residue is forbidden at every prime of $d$. Choose the weights by
$$
           \sum_{d\le D,\ t\mid d}\lambda_d a_d=\mu(t)g_t/G
$$
for each supported $t\le D$. Inversion gives $\lambda_1=1$ and $|\lambda_d|\le g_d/a_d\ll Y^{O(1)}$, by bounding the complementary sum by $G$. The square majorizes the desired indicator. By counting residue classes, its main term divided by $X$ is
$$
 \sum_{d,e}\lambda_d\lambda_e a_{[d,e]}
       =\sum_t g_t^{-1}\left(\sum_{t\mid d}\lambda_d a_d\right)^2
       =1/G.
$$
Indeed $1/a_{(d,e)}=\sum_{t\mid(d,e)}1/g_t$. The rounding error is $O(D^2 X^{o(1)})$ since each simultaneous condition uses at most $4^{\omega([d,e])}$ residues.

Without the restriction $d\le D$ the sum of $g_d$ equals $\prod_{\ell\le w}(1-\rho_\ell/\ell)^{-1}$. In the probability measure proportional to these weights the expected $\log d$ is at most $4\sum_{\ell\le w}(\log\ell)/\ell\le0.005Y$ for large $X$. Hence the truncated sum retains at least half by Markov. Comparing the local factors with $(1-1/\ell)^3$ and with one further factor below $z$ if appropriate, Mertens' estimate gives (3). Only primes dividing $H$ can decrease the number of distinct forbidden residues, and the bounded small primes can be absorbed into the constant.

## 2. Averaging and deletions

Draw the $2k$ ordered pairs of exponents independently, using $k$ on each side. Relative to $p$ the three shifts are $-d(U_-),0,d(U_+)$. They are distinct even before imposing any spacing, by the positive sign of every $h_{ij}$. All shifts under consideration have size at most $4k\sqrt X<X/2$. For $p$ at distance more than $4k_1\sqrt X$ from the endpoints all the sites lie in $I$.

For any fixed choice of the additional subset of **slots** other than the three distinguished ones, the fourth shift is $-d(U_-)+d(U)$. Every difference of the formal shifts has some free exponent with coefficient $1$ or $-1$. Restricted to assignments with distinct numerical shifts, the product in (3) has bounded first and second moments over all the independent draws, uniformly in $k$ and the subset. For clarity, bound the product by a sum of powers of factors for at most six differences. For each nonzero difference fix all but one of its free indices. Divisibility by odd squarefree $d$ has probability at most $1/\operatorname{ord}_d 2+O(1/Y)$ before excluding zero. Expand using primes up to $Y^3$ as in [the order sum](VARIANCE_WEIGHTS.md#1-local-averages), which permits any fixed power. Larger prime divisors of a nonzero difference cost $1+O(1/Y^2)$ since the difference is $O(X)$. This argument has no factor exponential in the number of slots.

The probability of a spacing violation is $O_g(k^2/Y)$. By (3) for $j=3$ and Cauchy with the second moment just proved, the expected number of prime triples lost to this restriction, summing over $p$ and averaging over index draws, is $O_g(XY^{-3} k/\sqrt Y)$. On the remaining assignments all subset sites are distinct, since the largest power in the symmetric difference dominates the sum of all smaller ones. Use (3) with $j=4$ and sum over the at most $16^k$ additional tests. Thus the total deletions in these units are bounded by
$$
                   \ll_g\frac{X}{Y^3}
                       \left(\frac{k}{\sqrt Y}+\frac{16^k}{\log z}\right).
$$
For balanced subsets the second numerator can be replaced by $\sum_a\binom{2k}{a}^2=\binom{4k}{2k}$. These latter numbers grow at least geometrically, for instance by adjoining two new low and two new high slots and taking either none or all four. In either version the parenthesis sums to $o(1)$ over all the lengths, since $k_1=O(\log Y)$. Markov and the prime number theorem give a common set of all but $o(X/Y)$ primes at which the deleted probability is $o(Y^{-2})$ at every length.

## 3. Counting at a prime

Before these deletions the two independent walks from the same prime give probability $(4+o(1))/Y^2$ at every length by [Long Walks (1)](LONG_WALKS.md). The boundary restriction costs $o(X/Y)$ starting primes. Multiply by $N^{2k}$. A signed binary expansion with digits $0,\pm1$ and no adjacent nonzero digits is unique. Parity detects the units digit and reduction modulo four determines its sign when nonzero. Subtract and divide by two to continue. Each of $p-q,r-p$ therefore determines both of its exponent sets. There are $(k!)^4$ orderings, all retained together. This proves (2).

The three primes are shared by every matching of the indicated kind. For $k>1$ the distances between them have too many separated digits to be a single cross difference. Consequently these configurations alone give no one-step lower bound.

## 4. A finite illustration

At $X=2^{30}$ take low exponents $\{1,3,5,7\}$ and high exponents $\{9,11,13,15\}$. The three primes
$$
              q=1074399749,\quad p=1074408317,\quad r=1074443099
$$
use $U_-=\{3,7,9,13\}$. Among the 70 balanced sites the other 67 have least prime factor at most $11743$. Of the $4!^2=576$ ordered matchings, $2!^4=16$ pass through $p$. The [exact enumeration](check_long_walks.py) uses trial division. This illustrates the geometry and multiplicity only. The finite factor bound here is larger than the cutoff range in the asymptotic theorem.
