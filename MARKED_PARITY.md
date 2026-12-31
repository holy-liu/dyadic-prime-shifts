# A parity obstruction with a moving displacement and marked divisors

How much would it help to know very accurate counts of $d\mid n$ when $n-h$ is prime? Here is a limitation, including arbitrary choices of the marked prime factors of $d$. We specialize [Selberg's parity example](https://terrytao.wordpress.com/2015/01/29/254a-supplement-5-the-linear-sieve-and-chens-theorem-optional/) to the local densities of a shifted prime. We allow a growing displacement, sieve the putative prime itself, and take actual subsets in place of fractional weights.

## 1. Two sets that agree on divisibility

Let $Y=\log X$, $I=[X,2X)$ and $W$ be any fixed even squarefree integer. Use any even $0<|h|\le\sqrt X$. Write $\lambda(n)=(-1)^{\Omega(n)}$ with multiplicities, $w=\exp(\sqrt Y)$ and $D=X\exp(-Y^{9/10})$.

For either sign $\sigma\in\{+1,-1\}$ there is a set $E_{h,\sigma}\subset I$ of integers $n$ satisfying

$$
      (n,h)=1,\qquad P^-(n-h)>w,\qquad \lambda(n)=\sigma .
$$

Here $P^-$ is the least prime factor. The sets can be chosen so that for every fixed $A>0$, every $d\le D$ with $(d,Wh)=1$, and every $a\bmod W$ with $a,a-h$ units,

$$
 \boxed{\displaystyle
  \#\{n\in E_{h,\sigma}: n\equiv a\bmod W,\ d\mid n\}
  =\frac{1}{\varphi(Wd)}\int_X^{2X}\frac{dt}{\log(t-h)}
    +O_{A,W}\left(\frac{X}{dY^A}\right).}                       \tag{1}
$$

If $(d,Wh)>1$ the count on those classes is zero. These are the expected reduced-class main terms for $n-h$ prime. This is a construction of two sets, with **no assertion** that the primes satisfy an error bound this strong.

The plus set contains no primes $n$ at all. In the minus set no $n$ is a semiprime. On the product families in [the switched sieve](MARKED_SIEVE.md#3-the-switched-terms), the counts in Section 3 below are compatible even with the switched upper bound of coefficient four. In particular for the plus set every admissible hit in the lower bound can be a semiprime.

The sign cannot be identified using linear combinations of (1) with coefficients bounded by $Y^B\tau(d)^B$ for any fixed $B$. Choose $A$ larger using $\sum_{d\le D}\tau(d)^B/d\ll_B Y^{O_B(1)}$. This covers marking arbitrary prime factors of $d$ with bounded weights, even separately for each $h$. It covers products of divisor tests at **one position** when the combined coefficients obey the same bound and the least common multiples stay below $D$. The construction does not give one set of putative primes whose translates work for every $h$. It also gives no information about general joint tests across displacements.

## 2. Construction and proof of (1)

Write $P(w)=\prod_{\ell\le w}\ell$, $C_w=P(w)/\varphi(P(w))$, with $\ell$ prime. Select $n\in I$ independently with probability

$$
 \pi_\sigma(n)=
 \frac{C_w}{\log(n-h)}(1+\sigma\lambda(n))
 \mathbf1_{(n-h,P(w))=1}\mathbf1_{(n,h)=1}.                    \tag{2}
$$

Mertens' theorem gives $C_w\ll\sqrt Y$, so these are valid probabilities for large $X$. Work first with expectations. Fix an allowed $d,a$ and put $T=X/d\ge\exp(Y^{9/10})$. The last indicator may be dropped with error smaller than $T/Y^A$ for every fixed $A$. Indeed any offending common prime must exceed $w$, and the cost before weighting is $O(Y(T/w+1))$ since $(d,h)=1$.

In the remaining coprimality sieve the primes dividing $Wd$ can be omitted because $a-h$ is a unit and $(d,h)=1$. Expand by inclusion-exclusion over squarefree $e\mid P(w)$, $(e,Wd)=1$, through $J=\lfloor Y^{1/4}\rfloor$ factors. The absolute remainder, also with a bounded signed weight, is bounded by the sum of the $(J+1)$-fold intersections. In the variable $m=n/d$ each intersection lies in one class modulo $We$. Its total cost before the logarithmic weight is at most

$$
     O\left(T\,\frac{(\sum_{\ell\le w}1/\ell)^{J+1}}{(J+1)!}
                      +w^{J+1}\right)\ll_A T/Y^A .              \tag{3}
$$

Here $\log(w^{J+1})=O(Y^{3/4})=o(\log T)$. The same respective bounds control the truncation of the density product and the total rounding errors. They hold on every subinterval.

For the constant part in (2), multiplying the resulting density in $m$ by $C_w$ gives

$$
       \frac{C_w}{W}\prod_{\ell\le w,\ \ell\nmid Wd}(1-1/\ell)
       =\frac{d}{\varphi(Wd)}(1+O(Y/w)).
$$

Integrating the logarithmic weight now gives the main term of (1).

For the signed part use the Bombieri–Vinogradov estimate for Liouville, in the weak range

$$
  \sum_{q\le R^{1/20}}\max_{(b,q)=1}
    \left|\sum_{\substack{m\le R\\m\equiv b\bmod q}}\lambda(m)\right|
                     \ll_A R(\log R)^{-A}.                       \tag{4}
$$

See [Pintz, discussion following (1.3)](https://www.mathnet.ru/links/fd9f5f152e0d52b697c0b84fd8120a61/tm3363.pdf#page=2) for the stronger level and Section 4 for a derivation of the short range used here. After setting $g=(e,h)$, the congruence $dm\equiv h\bmod e$ forces $g\mid m$. Write $m=gr$. The class of $r$ modulo $We/g$ is reduced since $e$ is squarefree and $(e,Wd)=1$. The sign becomes $\lambda(dg)\lambda(r)$. For fixed $g$, each modulus occurs at most once. The moduli are $\le W w^J$ and (4) applies at both endpoints of any subinterval of $[T/g,2T/g]$ for large $X$. Summing over $g\mid |h|$ costs only $\sum_{g\mid |h|}1/g\ll Y$ after extracting the scale $T$. Since $\log(T/g)\gg Y^{9/10}$ for the retained $g$, arbitrary log savings survive. Partial summation against $C_w/\log(n-h)$ proves (1) in expectation.

Finally the number of summands for a given $d,a$ is $O(T)$. Hoeffding's inequality gives probability $\le 2\exp(-cT^{1/3})$ of a deviation exceeding $T^{2/3}$ for some absolute $c>0$. This allows the union over all $d,a,h$ and both signs. This one choice of tolerance works for every fixed log saving.

## 3. Compatibility with the switched upper sieve

Consider any of the unconditioned product families used in the [sieve argument](MARKED_SIEVE.md), with exactly $j$ prime factors, total weight $(J_0+o(1))X/Y$, and exponents bounded below by a fixed positive number. Include the ordered triplets and quadruplets with their penalties, the balanced semiprime strip and the products with one arbitrarily marked factor from the deletion set. For the latter, count ordered marks, allowing at most two occurrences of one integer. Use the same admissible class $a\bmod W$ and the same $U_W(h)$ as in the sieve. The expected weighted count in the set is

$$
                     \big((1+\sigma(-1)^j)J_0+o(1)\big)U_W(h).
                                                                    \tag{5}
$$

Indeed the terms sharing a factor with $h$ cost $O(Y X^{1-\epsilon})$ for a fixed $\epsilon>0$ by counting multiples of the large prime factors of $h$. Replace $1/\log(n-h)$ by $(1+O(1/Y))/Y$ on the nonnegative count. Use the same boxes and convolution theorem as in the switched sieve. Expand the short coprimality test through $J$ factors as above, omitting primes dividing $Wh$. The congruence $n\equiv h\bmod e$ is now reduced. The total absolute error through $J+1$ factors is smaller than any fixed negative power of $Y$ times $X$, since $Ww^{J+1}=X^{o(1)}$. For the main terms the analogue of (3) uses $\sum_{\ell\le w,\ \ell\nmid Wh}1/(\ell-1)=O(\log Y)$ in the factorial bound. The resulting product is

$$
 C_w\prod_{\ell\le w,\ \ell\nmid Wh}\left(1-\frac1{\ell-1}\right)
                     =(1+o(1))\,C S_W(h).
$$

This proves (5). The same selection of sets can realize (5) simultaneously for these families and every allowed deletion set. A deviation of $X/Y^4$ for bounded weights has probability at most $2\exp(-c'X/Y^8)$. There are at most $\exp(O(X^{7/8}))$ choices of the deletion set per row, times polynomially many other parameters. Counts with the endpoint strip of length $\sqrt X$ removed obey the same asymptotic. In particular the unmasked semiprime interval alone has $J_0=\int_z^H du/[u(1-u)]$, and deleting the marked products removes at most $B+o(1)$ in these units. This leaves ample mass for the plus sign. The minus sign has prime inputs $n$ with coefficient two in the same units by applying the argument to the single prime family and using ordinary Bombieri–Vinogradov.

## 4. A short-range justification of (4)

We record details to specify precisely which distribution theorem is needed. For the Möbius function at scale $R$ first use moduli $q\le R^{1/10}$. Write $\mu_0=\mu\mathbf1_{[1,R^{1/4}]}$, $\mu_1=\mu-\mu_0$. The convolution identity

$$
                \mu=2\mu_0-\mathbf1*\mu_0*\mu_0+\mathbf1*\mu_1*\mu_1
$$

follows from $\mathbf1*\mu$ being the identity. Use discrepancy from the average over reduced classes. The first term costs $O(R^{1/4})$ per modulus. In the second term sum the constant variable in its progression for each fixed pair. A nonunit product has zero contribution and a unit product gives discrepancy $O(1)$, so the cost is $O(R^{1/2})$ per modulus.

For the last term put one $\mu_1$ in one variable and $\mathbf1*\mu_1$ in the other, both variables above $R^{1/4}$. Use [the convolution theorem, Theorem 16](https://terrytao.wordpress.com/2015/01/10/254a-notes-3-the-large-sieve-and-the-bombieri-vinogradov-theorem/). The square norms have the required divisor bounds. Split the first variable into multiplicative intervals of ratio $1+(\log R)^{-B}$ with $B$ sufficiently large, truncating the second at $R$ divided by the upper endpoint. The products omitted lie in a boundary strip of length $O(R(\log R)^{-B})$ with total absolute coefficient at each product at most $\tau_3$. The discrepancy cost is bounded by the sum of absolute counts in a maximal class and in the reduced average. For any class, Cauchy–Schwarz bounds the absolute count by the square root of its unweighted strip count times the square root of the sum of $\tau_3^2$ in that class up to $R$. For a reduced class the latter is $\ll (R/q)\log^{O(1)} R$ since $\tau_3^2\le\tau_9$ and one can sum a largest factor last. Indeed the other eight have product $\le R^{8/9}$, so the rounding term is absorbed for $q\le R^{1/10}$. Thus taking $B$ sufficiently large handles the strip even after summing over $q$. The full boxes cost arbitrary log savings by the convolution theorem, absorbing their polylogarithmic number.

The Siegel–Walfisz estimate for the Möbius variable with extra coprimality follows from the usual Möbius estimate in small moduli. To remove the primes of an auxiliary $s\le R^{O(1)}$, convolve $\mu$ with the indicator of integers supported on those primes. At scale $N\gg R^{1/4}$ the terms with auxiliary divisor at most $\sqrt N$ cost only a factor $\prod_{\ell\mid s}(1-1/\ell)^{-1}\ll\log R$ on the log-saving estimate. Terms not coprime to the small progression modulus have empty reduced classes. The reciprocal tail beyond $\sqrt N$ is at most $N^{-1/4}\prod_{\ell\mid s}(1-\ell^{-1/2})^{-1}=N^{-1/4+o(1)}$, using $\sum_{\ell\mid s}\ell^{-1/2}=O(\sqrt{\log R})$ by comparison with the first $O(\log R)$ integers. For larger progression moduli the trivial bound suffices. The same argument with $s=q$ at scale $R$ shows that restoring the reduced average costs arbitrary log savings after summation with weight $1/\varphi(q)$.

Finally $\lambda(n)=\sum_{l^2\mid n}\mu(n/l^2)$. For $l\le(\log R)^B$ the preceding estimate at scale $R/l^2$ covers $q\le R^{1/20}$, discarding nonunit $l$ for each reduced class. For larger $l$ sum $O(R/(ql^2)+1)$ over $l\le\sqrt R$ and the moduli, giving the required saving for $B$ large. This proves (4).

Thus a proof using these separate counts needs an additional property of the actual shifted primes. The [common table argument](FACTOR_RECTANGLES.md) uses their simultaneous occurrence at many positions. It still leaves the compatibility of those occurrences unresolved.
