# A small prime factor at the origin

This is the sieve input to [the common-origin theorem](PRIME_GRIDS.md). It adapts the [shifted sieve](MARKED_SIEVE.md) to an origin with one factor prescribed in a range. The factor belongs to the origin itself. The other position is prime.

## 1. Two choices of the factor range

Write $Y=\log X$, $I=[X,2X)\cap\mathbb Z$, $I_*=[X+2\sqrt X,2X-2\sqrt X)\cap\mathbb Z$. Set
$$
            z=1/8,\qquad b_0=7/24,\qquad \eta=1/1000 .
$$
Take $\mathcal P_0$ to be the primes in either of the intervals
$$
 [\exp(Y^{1/4}),\exp(Y^{1/2})),\qquad
 [X^\delta,X^\eta),\qquad 0<\delta<\eta\ \text{fixed}.
$$
Write $M=\sum_{s\in\mathcal P_0}1/s$. By Mertens the first choice gives $M=\tfrac14\log Y+o(1)$ and the second gives $M=\log(\eta/\delta)+o(1)$. Assume $M\ge1$ eventually. In either case the lower endpoint exceeds every fixed power of $Y$ for sufficiently large $X$.

Let $\mathcal Z$ be the integers $y\in I_*$ of the form
$$
     y=sd,\quad s\in\mathcal P_0,\quad
     d\text{ prime or the product of two distinct primes},\quad
     P^-(d)\ge X^z .
$$
The small factor $s$ is unique. Thus each member has two or three distinct prime factors, with no multiplicities. The prime number theorem gives $|\mathcal Z|\asymp MX/Y$. For the lower bound just take $d$ prime. For the upper bound on products of two primes, sum first over the smaller one with reciprocal weights and use that the larger is at least $X^z$.

For any fixed even squarefree $W$ put $R=W/\varphi(W)$. Suppose $0<|h|\le\sqrt X$ is even and $a,a+h$ are units modulo $W$. Use
$$
 S_W(h)=\prod_{\ell\nmid W}(1-(\ell-1)^{-2})
           \prod_{\ell\mid h,\ \ell\nmid W}\frac{\ell-1}{\ell-2},
 \qquad U=\frac{X R^2 S_W(h)}{W Y^2}.
$$
Products indexed by $\ell$ are over primes. Uniformly in the displacement and the class, for all sufficiently large $X$,
$$
 \boxed{\quad
 \#\{y\in\mathcal Z:y\equiv a\bmod W,\ y+h\text{ prime}\}
                 \ \ge\ 0.17 M U .\quad}                            \tag{1}
$$
The threshold for $X$ may depend on $W,\delta$. The constant in (1) does not.

## 2. Sieve after removing one factor

Use the [linear sieve](https://terrytao.wordpress.com/2015/01/29/254a-supplement-5-the-linear-sieve-and-chens-theorem-optional/) and [Bombieri–Vinogradov, including the convolution version, Theorems 16 and 17](https://terrytao.wordpress.com/2015/01/10/254a-notes-3-the-large-sieve-and-the-bombieri-vinogradov-theorem/). We specify the change in level and the error summation since the count in (1) is for actual integers.

Discard $s\mid Wh$. Their reciprocal sum is $o(Y^{-A})$ for every fixed $A$ since $\omega(Wh)=O_W(Y)$. For each other $s$, start with $y=sd\in I_*$ in the specified class and $y+h$ prime. Its progression for the prime has modulus $Ws$ and a reduced residue. Use the logarithmic integral of the translated interval divided by $\varphi(W)(s-1)$ as the main term. The density of $\ell\mid d$ is $1/(\ell-1)$ for $\ell\nmid Wsh$. Factors of $Wh$ are impossible and we omit $s$ from the sieve. Occurrences of $s^2\mid y$ cost $O(X\sum_{s\in\mathcal P_0}s^{-2})=o(XY^{-A})$ altogether. Even a fixed power of $Y$ in this bound is harmless.

Keep $d$ free of prime factors below $X^z$. Give a survivor weight one minus half the number of its prime factors in $[X^z,X^{b_0})$, ignoring squares. Repeated large factors affect $O(X^{1-z})$ integers since $\sum_{\ell\ge X^z}\ell^{-2}\ll X^{-z}$. Any multiple counting before the small-factor exclusion is at most $O(Y)$.

Set $D_0=0.498$. Apply the lower sieve at level $X^{D_0}$, and an upper sieve at level $X^{D_0}/r$ when a prime $r\in [X^z,X^{b_0})$ is marked. The prime progressions in the errors have moduli $Wsj$ or $Wsrj$, at most $W X^{0.499}$. Each modulus arises at most $O(Y^2)$ times, by choosing its prime divisors $s$ and possibly $r$. Therefore the sum of the absolute errors is $O_{A,W}(X Y^{-A})$ for every fixed $A$. No estimate for a single prescribed growing modulus is required. It suffices to use the linear sieve with an arbitrarily small fixed relative error and then let that error decrease. Its dimension-one product condition is uniform since deletions decrease the inverse products.

The local product up to $X^z$ is
$$
 (1+o(1))e^{-\gamma}R S_W(h)/(zY).
$$
Omitting $s$ costs a relative $1+O(1/s)$, and the prime divisors of $h$ above the cutoff cost $1+O(Y/X^z)$. The lower sieve parameter is $D_0/z\in(2,4)$. The upper one is $(D_0-\log_X r)/z\in(1,3)$. Thus the total weighted sum divided by $MU$ is at least
$$
 f-g-o(1),\qquad
 f=\frac{2}{D_0}\log(D_0/z-1),\quad
 g=\frac{1}{D_0}\log\frac{b_0(D_0-z)}{z(D_0-b_0)} .                 \tag{2}
$$
Indeed $\sum_s1/(s-1)=M+o(1)$, and the half penalty contributes $\int_z^{b_0}du/(u(D_0-u))$. Including all $r$ in its nonnegative main sum only increases the charge.

## 3. Switching on the remaining products

Positive weight requires at most one prime factor of $d$ below $X^{b_0}$. Four or more factors of $d$ are then impossible because $z+3b_0=1$ and $s>2$. For a triple, order its three prime factors by increasing exponents $u,v,w'$ to base $X$. Let $v_0(u)=\max(u,b_0)$, and $w(u)=1/2$ for $u<b_0$, one otherwise. Put
$$
        T=\int_z^{1/3}\frac{w(u)}{u(1-u)}
                    \log\frac{1-u-v_0(u)}{v_0(u)}\,du.
$$
Before imposing the progression and primality of $y+h$, the weighted mass of the unwanted products $y=s p_1p_2p_3$ is at most
$$
                    (125T/124+o(1)) MX/Y .                          \tag{3}
$$
To see this, fix $s$ and put $\xi=\log_X s\le\eta$. The prime number theorem in the last factor and reciprocal prime sums in the first two give the integral with density
$$
   \frac{w(u)\,du\,dv}{uv(1-\xi-u-v)},\qquad
      z\le u,\quad v_0(u)\le v\le (1-\xi-u)/2 .
$$
Its domain is contained in the domain for $\xi=0$ and the density increases by at most $125/124$ since $1-u-v\ge z$. The integral at zero is $T$ by integration in $v$. These estimates are uniform for $0\le\xi\le\eta$. One can first partition $u,v$ into a fixed fine grid, bound cells meeting the straight boundaries by the prime counting upper bound for the last factor and Mertens in the first two, and then refine. All three exponents stay bounded away from zero.

After imposing the class and sieving $y+h$ the upper charge in units of $MU$ is $4(125/124)T+o(1)$. Here are details for the extra factor in (3).

* Partition all four factors into multiplicative intervals of ratio $1+Y^{-12}$, including the range endpoints. Product boundary strips and ties of ordered factors cost $o(X/Y^2)$ as in [the switching calculation](MARKED_SIEVE.md#3-the-switched-terms). Each product has bounded multiplicity and at most a fixed power of $Y$ boxes are needed.
* Use one of the three large prime intervals as the Siegel–Walfisz input to the convolution theorem. The other three variables, including $s$, have product coefficients bounded by a fixed factorial. Both groups have length parameters at least a fixed power of $X$ and their product is $O(X)$. The required Siegel–Walfisz estimate follows by subtraction at the two endpoints, deleting $O(Y)$ primes for an extra coprimality restriction. For moduli above a large log power use the elementary progression bound. The sum of discrepancies over $Wj$, $j\le X^{1/2}/Y^A$, has any fixed log saving after taking $A$ large, also after summing over the boxes.
* For squarefree $j$ coprime to $Wh$, impose $y\equiv-h\bmod j$. In the main terms replace the mass coprime to $Wj$ by the full mass. For each prime factor $p$ the error multiplier is bounded by $\sum_{j\le X^{1/2},p\mid j}1/\varphi(j)\ll Y^2/p$. This is negligible even for the small factor by its lower endpoint. The progression main term is the full mass divided by $\varphi(W)$ and the sieve densities are $1/(\ell-1)$ away from $Wh$.
* Use the upper linear sieve with cutoff $X^{1/4}$ and the preceding level. Its parameter tends to two. The same local normalization as in §2 gives the factor four.

The [outward computation](check_prime_grids.py) gives
$$
                    f-g-4(125/124)T>0.179 .
$$
Every remaining weight is at most one. This proves (1) with slack, for either sign of $h$.
