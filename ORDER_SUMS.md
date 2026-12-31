# Local factors for powers in one residue class

The modulus of the integers and the period of the exponents grow together in the estimates for [aligned steps](ALIGNED_STEPS.md). Here is the required order sum, including the dependence on that period. Throughout, $Y=\log X$. Take
$$
 b=\operatorname{lcm}(1,\ldots,J),\quad W=2\operatorname{rad}(2^b-1),
 \quad R=W/\varphi(W).
$$
Thus all primes up to $J$ divide $W$. One can replace $W$ by any fixed multiple for each $J$ with the same radical in the statements about local factors. Take $X$ to infinity **first**, then $J$ to infinity. Write $o_*(1)$ for a quantity tending to zero in absolute value in this order. Constants in an $o_X(1)$ may depend on $J$.

## 1. The order sum

For odd $d>1$ coprime to $W$ put $k_d=\operatorname{ord}_d(2^b)$. For each fixed $C>0$,
$$
        \sum_{\substack{d>1,\ (d,W)=1\\d\ {\rm squarefree}}}
                    \frac{C^{\omega(d)}}{d k_d}=o_{J\to\infty}(1).     \tag{1}
$$
Here $\omega(d)$ is the number of distinct prime divisors. In particular $k_d$ is the order **after restricting the exponent class**.

Write $P(T)=\sum_{p\nmid W,\ k_p\le T}1/p$ over primes and $V=(\log(3JT))^3$. For each such prime write $\operatorname{ord}_p(2)=ae$ with $a=\gcd(\operatorname{ord}_p(2),b)\mid b$ and $e=k_p$. We have $2\le e\le T$. Primes of order $l$ divide $2^l-1$, so they number at most $l$ and are $1\bmod l$. Their reciprocal sum is at most $C_0\log(2l)/l$.

For $p>\exp V$ the portion with $a\le\exp(V/4)$ contributes $O(T^2 e^{-V/2})$ by counting the primes for each order. For larger $a$ the contribution is bounded by
$$
 C_1(\log(2T))^2
       \sum_{\substack{a\mid b\\a>\exp(V/4)}}\frac{\log(2a)}a
 \ll (\log(2T))^2(\log J)^{C_2}\exp\left(-\frac V{8\log J}\right).
$$
Indeed for $\sigma=1/\log J$ we have $\log(2a)\ll\sigma^{-1}a^{\sigma/2}$ and
$\sum_{a\mid b}a^{-1+\sigma}\le\prod_{p\le J}(1-p^{-1+\sigma})^{-1}\ll(\log J)^{C_3}$ by Mertens' estimate. The two bounds tend to zero uniformly for $T\ge2$.

If $2\le T\le\sqrt J$, choose any prime $\ell\mid e$. The power of $\ell$ in $\operatorname{ord}_p(2)$ exceeds the one in $b$. Thus the first power of $\ell$ greater than $J$ divides $p-1$. Summing over integers in these progressions up to $\exp V$ costs $O(TV/J)$. This proves $P(\sqrt J)=o(1)$. For $T\ge\sqrt J$, Mertens up to $\exp V$ gives $P(T)\ll1+\log\log(2T)$ with absolute constants. For $k_d\le T$ each prime factor of $d$ has $k_p\le T$, so the sum without $1/k_d$ is at most $\exp(CP(T))-1$. Take $T=\sqrt J$ first and then sum dyadically above $\sqrt J$ with $1/k_d$ restored. This proves (1).

## 2. Averages of local factors

Take a fixed number $m$ of distinct shifts $h_i$ with $|h_i|\le C_4\sqrt X$. Give each a sieve cutoff $Z_i\le X$, and let
$$
 S(\mathbf h)=\prod_{p\nmid W}
       \frac{1-\#\{h_i\bmod p:p<Z_i\}/p}
            {(1-1/p)^{\#\{i:p<Z_i\}}}.
$$
Uniformly, $S(\mathbf h)\ll_m(\log Y)^m$ for $X$ sufficiently large. For $p\le Y^4$ this follows by keeping just the denominators. At larger primes the local factor is $1+O_m(p^{-2})$ if there is no collision. At most $O_{m,C_4}(Y)$ primes divide one of the nonzero differences, each costing $1+O_m(1/p)$ in this range.

Use a fixed number of independent exponents. Each is uniform on a subset of a class modulo $b$ in one of the two bands in [the question](README.md#the-question), with size at least a fixed positive proportion of the class. Suppose that in each difference $h_i-h_j$ there is an exponent $a$ with coefficient $\pm1$ on $2^a$ and with the remaining terms independent of that exponent. On any subcollection of assignments where the shifts are distinct we have
$$
         \mathbb E\big[\mathbf1_{\rm subcollection}|S(\mathbf h)-1|\big]
                         =o_*(1).                                    \tag{2}
$$
A conditional version holds if the subcollection has probability bounded below. The estimates are uniform for the class choices and subsets under the stated size condition.

For the proof, the baseline factors with no collisions give $1+O_m(1/J)$. For $p\le Y^4$ bound the extra factors by a product over pairs of
$\prod_{p\mid h_i-h_j,\ p\nmid W,\ p\le Y^4}(1+C_5/p)$. The arithmetic-geometric mean inequality reduces the excess over one to the sum of the excesses of fixed powers of these pair products. Expanding, each nontrivial term is at most $C_6^{\omega(d)}/d$ times the indicator that a squarefree $d$ coprime to $W$ divides the difference. After all other exponents are fixed this occurs with probability
$$
                 \ll 1/k_d+O_J(1/Y),
$$
since the solutions in the full class are empty or a single progression of step $bk_d$. The first term is covered by (1). The second costs $O_J((\log Y)^{C_7}/Y)$ by the Euler product up to $Y^4$. For the upper bound we dropped the subcollection condition only after expanding with positive coefficients. This also explains why an exceptional set of assignments of proportion $O_J(1/Y)$ with distinct shifts can be treated using the crude bound.

## 3. Simultaneous sifting

Use $y$ uniform in $[X,2X)$ in any one class modulo $W$ and
$$
 \rho_Z=\prod_{p<Z,\ p\nmid W}(1-1/p),\qquad
 \nu_Z(n)=\rho_Z^{-1}\prod_{p<Z,\ p\nmid W}\mathbf1_{p\nmid n}.
$$
For fixed $m$ and sufficiently large fixed $D$, uniformly for the distinct shifts of §2 and $2\le Z_i\le X^{1/D}$,
$$
 \mathbb E_y\prod_i\nu_{Z_i}(y-h_i)
     = S(\mathbf h)(1+O_m(\Delta_D))+o_X(1),\qquad
 \Delta_D=\exp(-c_mD\log D),\quad c_m>0 .                          \tag{3}
$$
If every $\log Z_i=o(Y)$ take the relative error $o_X(1)$ by letting $D$ be arbitrarily large. At a common cutoff $X^c$ the relative error can be made smaller than every fixed power of $c$ as $c\downarrow0$. The latter assertion remains valid if the available product of sieve moduli has to be below $X^\eta$ for a fixed $\eta>0$. In this case the rate constant can depend on $\eta$.

Here are details on the errors used in (3). Group the primes into
$[X^{2^{-j-1}/D},X^{2^{-j}/D})$, using the actual excluded classes at each prime. Each group has bounded sum of excluded probabilities by Mertens. For $J>2m$ its product of survival probabilities is bounded below by a positive constant depending only on $m$. Use an even truncation order $n_j=2\lfloor\eta D/16\rfloor+2j$ for the upper sum of inclusion-exclusion, one earlier for the lower sum, with $0<\eta<1$. A lower bound on the product of survival indicators is the product of the upper sums less the sum, over groups, of that group's upper-minus-lower gap times the other upper sums. This follows by telescoping. In the model of independent residues the expected gap in each group is at most $C_m^{n_j}/n_j!$. Their relative errors sum to at most $O_{m,\eta}(\exp(-c_{m,\eta}D\log D))$. The moduli have product bounded by $X^{(2n_0+4)/D}<X^\eta$. Rounding the count in each class costs a total $O_{m,W}(X^{\eta-1+o(1)})$ after normalization, since each squarefree modulus $l$ gives at most $m^{\omega(l)}=X^{o(1)}$ classes, the number of groups is $O(\log Y)$ and the $\rho_{Z_i}^{-1}$ cost at most fixed powers of $Y$.

When other prescribed divisors are present, multiply the small sieve modulus by their least common multiple. For a fixed total divisor exponent $\lambda<1$ one takes $\eta<1-\lambda$. The [projection argument](DIVISOR_PROJECTION.md) spells out the absolute coefficient bounds needed before applying this observation.

An immediate consequence of (2) and (3) is boundedness of fixed moments of a one-band translate of a normalized prime or rough-number weight on its output class. Indeed the prime weight $(Y/R)\mathbf1_{\mathbb P}$ on a unit class is bounded by $C D\nu_{X^{1/D}}$ on $[X,2X)$ by Mertens. For a normalized rough weight assume $\rho_Z^{-1}=O_J(Y)$. Expand the $m$th power and group the draws by equality of exponents. With $l$ distinct draws the probability is $O_J(Y^{l-m})$ and the costs of repetitions are $O_{J,D}(Y^{m-l})$. The remaining $l$ distinct positions use (2) and (3). This bound can depend on $J$ for one-band translations. For a complete difference with two independent exponent choices per draw within given classes, repetitions cost $O_J(Y^{-2(m-l)})$ in probability, so their total tends to zero. The distinct configurations satisfy (2) after dropping shared individual exponents of probability $O_J(1/Y)$ by the crude bound. This gives an absolute bound for the limiting moments of complete differences with $D$ and $m$ fixed.
