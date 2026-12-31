# Primes in a column or primes after a shift

We prove two lower bounds averaged over a marked prime $p$. The estimates hold for almost every $p$ in a short fixed-ratio interval, simultaneously for all differences of powers of two in the problem and all the indicated small residue classes. They give [two tables with common rows and displacements](SYNCHRONIZED_TABLES.md). The two lower bounds count different column variables.

## 1. Statement

Let $Y=\log X$, $P=X^{1/50}$, $Q=X/P$, $J=[1.2Q,1.4Q)$, and let $p$ run over primes in $[P,1.001P)$. Use $W$ even and squarefree with $W\le Y^{1/8}$ and $C=W/\varphi(W)$. Let $0<|h|\le\sqrt X$ be even. Fix a unit $b\bmod W$ with $pb-h$ a unit and require $q\in J$, $q\equiv b\bmod W$.

Write $\mathcal B(R)$ for the primes together with products of two distinct primes both at least $R^{1/8}$. For the counts

$$
 \begin{aligned}
 A_p(h,b)&=\#\{q:q\text{ prime},\ pq-h\in\mathcal B(X)\},\\
 B_p(h,b)&=\#\{q:q\in\mathcal B(Q),\ pq-h\text{ prime}\},
 \end{aligned}
$$

the following bounds hold outside $O_D(P/Y^D)$ exceptional primes for each fixed $D>0$.

$$
 \begin{aligned}
 A_p(h,b)&\ge 0.16\,M_h,\qquad B_p(h,b)\ge 0.07\,M_h,\\
 M_h&=\frac{|J|C^2 S_W(h)}{W\log Q\log X}.
 \end{aligned}                                                     \tag{1}
$$

Use the [local product $S_W$](MARKED_SIEVE.md#1-a-bound-at-each-displacement). For fixed $W$ at scale $X$, one exceptional set works for all $b$ and any given family of at most $Y^3$ displacements, by increasing $D$. The modulus is allowed to grow with $X$. We exclude $p\mid h$, costing $O(1)$ primes per displacement.

## 2. Parameters

Use the [half penalty and switched triple count](MARKED_SIEVE.md) at scales $R=X$ and $R=Q$. Put

$$
 z=1/8,\qquad u=7/24,\qquad d=0.489,\qquad
 F(v)=\frac2v\log(v/z-1)-\frac1v\log\frac{u(v-z)}{z(v-u)} .
$$

At sieve level $R^{v+o(1)}$ the lower coefficient for rough survivors with half a unit subtracted per prime factor in $[R^z,R^u)$ is $F(v)+o(1)$ for $v=d,1/2$. This follows from the same linear sieve formulas as in [the forward calculation](MARKED_SIEVE.md#2-forward-sieve), sieving the multiples of each penalty prime $r$ at the reduced level divided by $r$. The local product may omit primes of $Whp$. The extra large prime $p$ costs $1+o(1)$ in that product.

For squarefree products with at least three factors the positive contribution is covered by triples of mass $T<0.3276$ in the notation of [the switched terms](MARKED_SIEVE.md#3-the-switched-terms), at $z,u$ in place of $z,b$ there. The equality $z+3u=1$ allows a thin boundary of quadruples when the upper endpoint exceeds $R$. Its mass before switching is $o(R/\log R)$, by the same ordered prime integral with zero limiting volume. We include this boundary in the switched upper sieve. Five factors with positive weight are impossible. Repeated factors at least $R^z$ cost $O(R^{1-z})$ even counting all integers. This is negligible relative to $M_h$ also at $R=X$ since $P=X^{1/50}$.

The local product and dimension condition in the linear sieve are uniform here. The primes removed for $W$ are all below the sieve thresholds, the tail for $h$ is $O(Y/R^z)$, and the inverse products used for the dimension condition can only decrease. We use [Ford's linear sieve theorem](https://ford126.web.illinois.edu/Sieve_methods_notes_part6.pdf#page=1) and [the prime and convolution Bombieri–Vinogradov theorems](https://terrytao.wordpress.com/2015/01/10/254a-notes-3-the-large-sieve-and-the-bombieri-vinogradov-theorem/).

## 3. The two sieve calculations

**Prime column.** Start with $q$ prime on its progression and sieve $n=pq-h$. For $\ell\nmid Whp$ the divisor density is $1/(\ell-1)$ from $pq\equiv h\bmod\ell$. Primes of $Whp$ cannot divide $n$ because $q>|h|$ and $p\nmid h$. Use level $X^{1/2}/Y^L$ with $L$ a sufficiently large constant. This is a distribution statement averaged over the marker $p$, justified below. The initial main size is $(1+o(1))|J|/(\varphi(W)\log Q)$. The forward lower bound is $(F(1/2)+o(1))M_h$ up to distribution errors.

Switch to $n$ in $[1.1999X,1.4015X)$, which covers $pJ-h$ for all sufficiently large $X$. The length is at most $1.01P|J|$. Count the residual weighted products with $n\equiv pb-h\bmod W$, $n\equiv-h\bmod p$ and upper-sieve $(n+h)/p$ at level $Q^d$, using sieve threshold $Q^{d/2}$. For a squarefree sieve divisor $e$ coprime to $Whp$ this requires $n\equiv-h\bmod pe$. The main density is $1/\varphi(Wpe)$ and the local density after imposing $Wp$ is $1/(\ell-1)$. Since the switched mass is at most $(1.01T+o(1))P|J|/\log X$ and $P/(p-1)\le 1+o(1)$, the upper bound in units of $M_h$ is $1.01(2/d)T+o(1)$, up to distribution errors.

**Prime output.** Start with $n=pq-h$ prime in $pJ-h$ with $n\equiv pb-h\bmod pW$. The initial main size is $(1+o(1))p|J|/(\varphi(pW)\log X)$. Sieve $q$ at level $Q^d$. For the squarefree sieve divisor $e$ prime to $Whp$ the condition is $n\equiv-h\bmod pe$ together with the class modulo $W$. There is one caveat here. The sieve omits $p$ itself, but $p$ could divide $q$. Discard these $q$ at cost $O(Q/p+1)=o(M_h)$, using that each penalized weight is at most one. Factors of $Wh$ are already excluded by the classes and primality. The forward lower bound is $(F(d)+o(1))M_h$ up to distribution errors.

Switch to the weighted triple and boundary products $q$ on $J$. Sieve $pq-h$ at level $X^{1/2}/Y^L$ and threshold $X^{1/4}$ with $p$ averaged. For the same type of $e$, require $pq\equiv h\bmod e$ and $q\equiv b\bmod W$. This gives an upper bound of $(4T+o(1))M_h$ up to distribution errors.

The [integer bounds](check_synchronized.py) give

$$
 F(1/2)-1.01(2/d)T>0.171,\qquad F(d)-4T>0.076 .
$$

All probability and density errors here are relative to $M_h$, with the distribution errors controlled in Section 4. The slack gives (1).

## 4. Distribution errors and the exceptional set

The point of using two levels is that

$$
                      1/50+(49/50)d=0.49922<1/2 .
$$

Below, an arbitrary power of $Y$ can be saved by making $L$ sufficiently large. All moduli have a fixed power of $Y$ available for the class $W$. Indicator conditions on prime factors in a penalty range are handled on the forward side by replacing $e$ by $re$ at no increase in the maximum modulus. Each such product has at most $O(1)$ choices of $r\ge R^{1/8}$.

**Where $p$ enters the modulus.** These are the prime-output forward estimate and the prime-column switched estimate. For the latter use the convolution theorem on the ordered products of scale $X$ with moduli $Wpe$ and $e\le Q^d$. For the former use ordinary Bombieri–Vinogradov on primes of scale $X$ with the same modulus range. A modulus can repeat for only $O(1)$ choices of $p\ge P$ after fixing $W$. In the prime case the interval endpoints vary with $p$. One can round them to a mesh of spacing $X/Y^B$ and sum the theorem over the $O(Y^B)$ endpoints, choosing its saving afterwards. The cost of rounding in a class is $O(X/(WpeY^B)+1)$ and the smooth main term has the analogous bound with $\varphi(Wpe)$ in the denominator. Taking $B$ large handles the summed cost. This proves arbitrary log savings relative to $X$ in the sum of absolute distribution errors over $p$ and the sieve moduli.

**Where $p$ is a convolution variable.** These are the prime-column forward estimate and prime-output switched estimate. Here it is important to sum over $p$ before bounding the errors over $e$. Group $p$ by its unit class $p_0\bmod W$ and allow an arbitrary subset of the markers in that class. Let $\beta$ be the unrestricted prime indicator on $J$, or the weighted triple and boundary products on $J$. Apply the convolution theorem to the product of the chosen markers and $\beta$ with modulus $We$, imposing $pq\equiv p_0 b\bmod W$ and $pq\equiv h\bmod e$. The class modulo $W$ is exactly the required one for $q$. This step saves arbitrary powers of $Y$ **uniformly in the marker subset**. In the prime case keep the logarithmic integral in the main term before summing remainder bounds.

Here are some details to justify that application.

* Both variables have length at least a positive power of $X$, with product $O(X)$. The second variable satisfies Siegel–Walfisz with extra coprimality. For the products this follows by isolating a prime of size at least $Q^{1/8}$ in ordered boxes, applying Siegel–Walfisz to that prime and summing reciprocal products for the other factors. The same boxes apply to the distribution of the products alone at scale $X$. In that application group all but one prime together and use the convolution theorem.
* Use finely spaced multiplicative boxes as in [the switched sieve](MARKED_SIEVE.md#3-the-switched-terms), now of ratio $1+Y^{-B}$ for any required large fixed $B$. In the convolution-variable application $\beta$ can be taken with its exact support, using the boxes just to verify Siegel–Walfisz. For a product distribution estimate on its own, work with interior boxes and discard endpoint strips and near ties directly in the final count. At scale $X$ these strips and ties have total size $O(XY^{1-B})$ before the sieve. Each integer $n$ there can belong to at most $O(1)$ marker classes since $p\mid n+h$ and $p\ge P$. Thus the cost summed over $p$ is still negligible for large $B$. Main terms from the strips have the same log saving after summing local densities. The number of boxes is polylogarithmic. Only the limiting size of each full family, as given by its ordered integral, is needed after sieving.
* Replacing the mass coprime to $We$ or $Wpe$ by full mass costs arbitrary log savings on summing the errors. Indeed each contributing integer has only boundedly many prime factors, each at least a fixed power of $X$. For each such factor $\ell$, the reciprocal-totient sum over moduli divisible by it is $O(Y^2/\ell)$. The bounded multiplicities in the modulus case apply as above. In the convolution case a modulus $e$ divisible by the marker itself gives no points in the reduced class, and its full-mass replacement is covered by this same bound. On the forward side terms with a penalty prime dividing $h$ are empty, so completing the nonnegative main upper sum is permitted.

For the convolution-variable cases one applies the linear sieve to the **whole chosen subset**, using the same levels and local factors, excluding only primes of $Wh$. No marker-dependent removal of sieve primes is required there. The congruences with $p\mid e$ were just accounted for. In the modulus cases one may omit the individual marker prime and sum the errors in absolute value. Thus each of the two lower bounds on any subset $\mathcal P$ in one allowed class has the form

$$
  \sum_{p\in\mathcal P}\text{count}_p
      \ \ge\ (c_0-o(1))|\mathcal P|M_h-O_{A}(X/Y^A),
$$

where $c_0=0.171$ or $0.076$ and $A$ is arbitrarily large. Taking the subset where the claimed bound fails, using $M_h\gg Q/(WY^2)$ and summing over the polylogarithmically many classes proves (1). A bound on the aggregate discrepancy alone would not justify taking absolute values separately at every pair $(p,e)$. The subset argument avoids that stronger requirement.

The conclusion leaves open whether prime columns and prime outputs coexist at the very same entries.

## 5. Moving the marker into the first midpoint window

For the **prime-column** bound alone we can reach $P=X^{1/8}$, the bottom of the first window in [the marked sieve](MARKED_SIEVE.md). Set

$$
 Q=X^{7/8},\quad P\le p<1.000001P,\quad
 J=[1.2Q,1.4Q),\quad z=1/8,\quad u=0.304,\quad d=0.4285.
$$

Keep $W,h,b$ as above. With $M_h$ evaluated at the new scales we have

$$
               A_p(h,b)\ge 0.0008 M_h                            \tag{2}
$$

with the same exceptional set estimate at this $P$. The class condition is still $(b(pb-h),W)=1$. The prime number theorem gives $\gg P/Y$ markers despite the small fixed interval ratio.

Here are the changes in the proof. The forward level is still $X^{1/2}/Y^L$ and both convolution lengths are polynomial. The upper linear sieve parameters on the penalty range go from $3+o(1)$ down to $(1/2-u)/z+o(1)>1$. Now $z+3u>1$ and $4u>1$, so no quadruple has positive weight. Use the switched triple integral $T_1$ with the new $u$. The switched interval $[1.199999X,1.400002X)$ covers all $pJ-h$ for sufficiently large $X$ and has length less than $1.00002P|J|$. The new upper sieve level $Q^d$ still fits the convolution theorem since

$$
                1/8+(7/8)d=0.4999375<1/2 .
$$

For clarity, $p$ can now be a factor of a triple in the size range of the upper sieve. We excluded $p\mid h$, so the required class modulo $p$ is reduced. The replacement of coprime mass by full mass in the distribution argument has the same power saving, and omission of $p$ from the subsequent upper sieve is harmless. Repeated large factors cost $O(X^{7/8})$ on the full interval. At this endpoint that estimate must be used **after summing** over the marker subset. Each affected integer $n=pq-h$ occurs for $O(1)$ markers $p\mid n+h$, so the total is still $O(X^{7/8})=O_A(X/Y^A)$ for every fixed $A$. No negligible bound of this size per marker is needed.

With $F$ evaluated at the new $u$, the [outward integer bounds](check_synchronized.py) give

$$
                   F(1/2)-1.00002(2/d)T_1>0.0009 .
$$

This proves (2) using the subset argument of Section 4. It gives no corresponding assertion for $B_p$ at this larger marker scale.
