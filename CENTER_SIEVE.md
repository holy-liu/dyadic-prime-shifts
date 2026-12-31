# Averaging a divisor sum over a band of powers of two

This is the analytic input for [the marked center calculation](MARKED_CENTER.md). We use [a two-group distribution estimate](DYADIC_COMPLETION.md) and a separate estimate when one variable runs over all integers of a long interval.

## 1. The averaging operator

Take $I,X,Y,A,B$ as in [the question](README.md#the-question). Fix $W$ even, containing every prime up to $Z$, and $R=W/\varphi(W)$. On a class $m\equiv a\bmod W$ in $I$ let $\mathbb E$ be uniform averaging. Use a consecutive segment $\mathcal I$ of exponents from $[1,L]$ of length $\gg Y$, either choice of sign, and any subset of exponent classes of a fixed period giving density $\delta\gg1/\log Z$. Use only classes for which $m\pm2^i$ is a unit modulo $W$, dropping the initial $i<v_2(W)$ if necessary. Write
$$
                  \mathcal A(f)(m)=\frac YR\,\mathbb E_i f(m\pm2^i)
$$
with the average over the allowed exponents. Using equal weights for each allowed residue and then each exponent in it has relative error $O_W(1/Y)$ when the period is fixed with $W$. Every norm here is the probability $L^2$ norm on the center class. We may intersect the sampled integers with $I$ at a cost tending to zero since the boundary has length $O(\sqrt X)$ and all applications have size $O_{c,W}(Y)$.

Put $R_c(n)=\mathbf1_{p_{\min}(n)\ge X^c}$, with $R_c(1)=1$. Take a sufficiently small fixed $c>0$. For nonnegative coefficients $z_d$ supported on $R_c(d)=1$ admitting the two-group decomposition in [the distribution bound (2)](DYADIC_COMPLETION.md#1-statement-and-first-completion), let
$$
     G(n)=R_c(n)\sum_{d\mid n}z_d,\qquad
     M=\frac{e^{-\gamma}}c\sum_d\frac{z_d}{d}
$$
where $\gamma$ is Euler's constant. We allow $z_d\le\exp(O(1/c))$ with a fixed implied constant. Then for any $\epsilon>0$,
$$
                           \|\mathcal A(G)-M\|_2<\epsilon              \tag{1}
$$
for sufficiently small $c$, then large $Z$ and $\delta R$, then all large $X$ with $W$ fixed. The same holds for a fixed finite number of such sequences and for differences by subtraction. The order of choices matters. In particular we make no assertion here for a given small modulus.

## 2. Proof of (1)

Split the segment into finitely many shorter segments of length at most $\delta_0\log_2 X$ and still $\gg Y$, where $\delta_0$ is the small factor exponent allowed in the distribution estimate. The full operator is a weighted mean. Each nonzero difference $k=\pm(2^j-2^i)$ in one piece has the required shape. For the second moment the two divisors may be taken coprime. If they share a prime on the rough support that prime is at least $X^c$ and divides $k$, so at most $O_c(X^{1-c})$ integers contribute for fixed $k$, with bounded multiplicity for fixed $c$.

For both the first and second moment use inclusion-exclusion for primes below $X^c$ outside $W$. At a prime $p$ in the second moment the excluded class count is $\nu_p=1+\mathbf1_{p\nmid k}$, and in the first it is one. Here are details of the truncation used also below. Group the primes in
$[X^{c2^{-j-1}},X^{c2^{-j}})$ for $j\ge0$ down to the last nonempty group. The sums of $1/p$ in each group are bounded. Truncate at even order $2\lfloor\eta/(16c)\rfloor+2j$ for an upper bound, and one order earlier for a lower bound. The product of the upper bounds majorizes the sifted indicator. A lower bound is obtained by subtracting from this product, for each group, the upper-minus-lower difference times the other upper factors and summing these subtractions. This follows by telescoping with nonnegative upper bounds. All moduli including the fixed $W$ are at most $X^\eta$ for sufficiently small $c$ and large $X$. With independent local excluded probabilities at most $4/p$ the relative errors in the main terms are $o(\exp(-C/c))$ as $c\downarrow0$ for every fixed $C>0$. Indeed each group's exact survival probability is bounded below for large $Z$, and the difference at order $n$ costs at most $C_0^n/n!$ for an absolute $C_0$. The orders increase by two.

In the two-group case all small primes are coprime to the divisors. Apply the distribution estimate to each class of each retained modulus, with a nonnegative smooth majorant of the interval whose integral can be taken arbitrarily close to one. The number of classes and coefficient loss per modulus are $X^{o(1)}$, so the errors still save a fixed power. The main term uses
$\sum_{(d,q)=1}z_d z_q/(dq)\le(\sum_d z_d/d)^2$.
For the first moment ordinary rounding costs $O(X^{z+\eta+o(1)})$ before normalization. Mertens' product formula gives the first mean $M$ up to arbitrarily small errors. The relative errors above suffice since $\sum_{d\le X,R_c(d)=1}1/d\ll1/c$ by the Euler product.

For distinct exponents the local ratio to the two first means is at most
$$
   \prod_{\substack{p\mid k\\p\nmid W}}\left(1+\frac1{p-2}\right).
$$
Its average with diagonal pairs omitted is at most $1+o_{Z\to\infty}(1)$ after taking the large $X$ limit. To see this, expand over squarefree $q>1$ with primes outside $W$, with weight $a(q)=\prod_{p\mid q}1/(p-2)$. The fraction of distinct pairs with $q\mid k$ is $O(\delta^{-2}/t_q)$ for $t_q=\operatorname{ord}_q2$, by counting nonzero exponent differences divisible by $t_q$. The sum of $a(q)$ for $t_q\le T$ is $O(\log(2T))$, since the primes divide $\prod_{i\le T}(2^i-1)$, have cardinality $O(T^2)$, and the product of $1+1/(p-2)$ is largest for the smallest primes. At $T=Z^{1/4}$ their reciprocal sum outside $W$ is $O(Z^{-1/2})$. Thus
$$
     \sum_{q>1}\frac{a(q)}{t_q}\ll Z^{-1/2}+Z^{-1/4}\log(2Z)
$$
by dyadic summation, which absorbs $\delta^{-2}$. The equal-exponent term costs $O_c(1/(\delta R))$ using the first moment and $G\ll_c1$. This bounds the second moment by $M^2$ up to arbitrarily small errors, proving (1).

## 3. A long unrestricted integer variable

We also use (1) for
$$
 G(n)=R_c(n)\sum_{ul\mid n}\alpha_u(l),\qquad
 M=\frac{e^{-\gamma}}c\sum_{u,l}\frac{R_c(l)\alpha_u(l)}{ul}.
$$
Take nonnegative coefficients with $R_c(u)=1$, $X^{0.3888}\le l\le X^{1/2}$ and $ul\le X^{0.611}$. For each $u$ they are sums of at most $\exp(O(1/c))$ interval weights in $l$, each bounded by $\exp(O(1/c))$ with optional piecewise smooth dependence on $\log_X l$ and the same bounds on the number of pieces and first derivative. The variable $l$ itself runs over all integers of its interval. Here are the modifications to §2.

**Nonzero frequencies.** Denote the other divisor by $wl'$ and again require $(ul,wl')=1$. For a retained small modulus and class $n\equiv a_0\bmod D$ put
$$
 D_1=(l,D),\quad D_2=(l',D),\quad D_0=D/(D_1D_2).
$$
We need $D_1\mid a_0,\ D_2\mid a_0+k$. No prime of $W$ can occur in $D_1D_2$, as both integers are units there. Thus $D_1,D_2$ use only the squarefree part of the sieve outside $W$. Put $l=D_1d,\ l'=D_2e$, imposing $(de,D_0)=1$ and the coprimality of the two divisors. It remains to impose the class modulo $D_0$. After splitting $u,w,d,e$ into classes modulo $D_0$, the first Poisson phase apart from a factor on $j$ and the classes is
$$
                  e\left(-kj\overline{D_0D_1ud}/(D_2we)\right).
$$
Here $e(x)$ is the additive character when used as a function.

Use smooth partitions of relative width $Y^{-6}$ on the two long variables and freeze the interval weights on each piece. For each $u$ the error in harmonic measure, including endpoint pieces, is $O_c(Y^{-5})$. Summing over the rough $u$ and counting integers even without the sieve gives $L^1$ error $O_{c,W}(Y^{-4})$ in the normalized average. The pointwise bound $O_c(Y)$ gives $o(1)$ in $L^2$. The partitions have polylogarithmic derivative losses and are used individually only for the nonzero frequencies.

On dyadic ranges let $f,g,u_0,w_0$ be the exponents of $l,l',u,w$. Set $p=f+u_0,\ q=g+w_0,\ a=p+q-1$. Rapid decay permits $|j|\le X^{a+O(\eta)}$, with negligible tails by allowing a sufficiently small positive slack. For the nonempty ranges use [Lichtman, Theorem 1.8 and (1.9)](https://arxiv.org/pdf/2309.08522#page=5), with modulus $q_0=D_0$, smooth variables $e,d$ and parameters $r=D_0D_1u,\ s=D_2w,\ n=|j|$ in the theorem. The coprimality condition is exactly $(q_0rd,se)=1$ with these variables. Split the frequency signs. Extract $X^{1-p-q}$ from the smooth factor, which includes the Poisson transform. The remaining normalized derivatives on the dyadic ranges have at most the permitted small power losses. The squared coefficient sum restricted to $n''\mid j$ costs at most $X^{a+u_0+w_0+O(\eta)+o(1)}/n''$. This absorbs the $(n'')^\theta$ factor in the theorem, where $\theta=7/32$. The number of $n''\mid |k|^\infty$ up to any fixed power of $X$ is $X^{o(1)}$ by Rankin's bound, since $\prod_{p\mid k}(1-p^{-\epsilon})^{-1}=X^{o(1)}$ for each fixed $\epsilon>0$.

With $m=\max(p,q)$ and $t=\max(a,u_0+w_0)=u_0+w_0$, the four exponents in the theorem, after removing the squared coefficient norm, are at most
$$
 \begin{aligned}
  q+m+t+\theta/2,\qquad &(1+\theta)/2+a+u_0+w_0,\\
  q+2\theta(f+g+u_0/2)+(1-\theta)t+(1-2\theta)m,\qquad
                         &2f+a+u_0+w_0 .
 \end{aligned}
$$
Each is strictly below $2(p+q)-a-u_0-w_0=1+f+g$. For fixed $f,g$ increase both $p,q$ to $0.611$, then check the four corners $f,g\in\{0.3888,0.5\}$ by affinity. The smallest gap is $0.001825$. Thus sufficiently small choices of $\eta$ and the losses in the theorem leave a power saving after all modulus and class sums.

**Main terms.** It matters here that the long variables were unrestricted. For compatible classes the main density is $1/(ul\,wl'D_0)$. To average the two harmonic sums at fixed coprime $u,w$, use divisor inclusion-exclusion for $(l,w)=(l',u)=1$ and a Möbius sum for $(l,l')=1$, truncated at $X^{0.03}$. The latter tail in absolute harmonic measure and the density tail are $O_c(\sum_{d>X^{0.03}} Y^2/d^2)$. In retained terms specify the classes mod $D$ and use the common modulus of all conditions in each variable. The absolute discrepancy of one interval from its harmonic integral is $O_c(X^{-0.3888+o(1)})$ independently of the modulus, by partial summation. These bounds absorb the small modulus losses and truncation for sufficiently small $\eta$.

At a prime $p<X^c$ outside $W$, put $x=1/p$. Before excluding the bad classes of the two sampled integers, the harmonic factor of the two long variables is $1-x^2$ by coprimality. If one long variable is divisible by $p$, its integer must be zero there. With neither variable divisible the sampled residue is uniform. Consequently the surviving local factor is
$(1-x)^2(1-\nu_p x)$, so the conditional excluded probability is at most $4/p$. At a prime power $p^h\parallel W$ the two long variables must be units and the fixed progression gives $(1-x)^2/p^h$. The single-divisor versions have survival factors $(1-x)^2$ and $(1-x)/p^h$. These calculations combine all $D_1,D_2$ choices before bounding the sieve error. The coprimality factors from primes at least $X^c$ are at most one and independent of the small-prime sieve.

Let $Z_c=\prod_{p<X^c}(1-1/p)$, $Z'_c=\prod_{p<X^c,\ p\nmid W}(1-1/p)$, $B_0=\sum_{u,l}\alpha_u(l)/(ul)$. After division by $X/W$, before the band scaling, the first mean is $B_0 Z_c Z'_c$ and the off-diagonal second mean is at most
$$
                 B_0^2 Z_c^2\prod_{p<X^c,\ p\nmid W}(1-\nu_p/p)
$$
up to the errors of §2. Applying the one-variable small sieve to $l$ gives $\sum_{u,l}R_c(l)\alpha_u(l)/(ul)=B_0 Z_c$ to the same relative precision plus a negligible rounding error. Since $B_0\ll\exp(O(1/c))Y$, the error in §2 suffices. The local ratio and diagonal calculation there now prove (1) for this case.

## 4. The linear sieve in this setting

For a level exponent $z$ in §1 take the ordinary upper Rosser weights of level $X^z$ on $X^c\le p<X^{z/2}$. For descending prime factors with exponents $x_i=\log_X p_i$, the support has
$\sum_{j<i}x_j+3x_i<z$ at odd positions. Consequently $\sum_{j<i}x_j+2x_i\le z$ at **every** position by using the preceding odd position for even $i$. The two capacities $t,z-t$ in [the distribution bound](DYADIC_COMPLETION.md#1-statement-and-first-completion) therefore suffice. Place each factor in the first group if it fits and otherwise in the second. The total remaining capacity before the step is at least twice its size.

Here is how to obtain the required separated coefficients. Fix the number of factors, their group assignments, and the sign. Within each group form products after imposing conditions internal to it. Each remaining linear comparison on logarithms is a comparison of two real quantities, one per group. Rank their possible values together, with ties at the same rank. There are at most $X^{O_c(1)}$ values. On a cyclic group of more than twice this size expand the indicator of the appropriate interval of rank differences in discrete Fourier series. The sum of the absolute coefficients is $O_c(\log X)$ by the geometric sum. This separates strict or weak comparisons, including the order, the decisions made by the placement rule and the sieve support. There are boundedly many comparisons at fixed $c$. The separated coefficients have at most divisor losses, and the actual multiplicities used in the main terms are bounded independently of $X$. For the marked application there are at most fourteen distinguished factors, a fixed number of convolution positions, and a decreasing list of sieve primes. Assigning the at most $1/c+O(1)$ prime factors with multiplicity to these positions or to the list costs $\exp(O(1/c))$ even before the sieve signs are used.

Apply (1) to the two signs separately. For the main terms use the [linear sieve, Theorem LS and the Rosser–Iwaniec weights](https://ford126.web.illinois.edu/Sieve_methods_notes_part6.pdf#page=9), also [Lichtman, (1.1) and §3](https://arxiv.org/pdf/2109.02851#page=1). More explicitly the pure reciprocal sums of the weights are at most $V F(s)$ for the upper weights and at least $V f(s)$ for the lower weights, up to $o(V)$, with $V$ the product of $1-1/p$ on the sieve interval, and $s$ the ratio of the logarithms of the level and upper sieve limit. Use density $1/p$ on this interval and zero off it. The dimension-one product hypothesis holds by Mertens' formula. Equivalently apply the linear sieve with remainder terms to the singleton $\{1\}$ with these formal densities and move the remainder sums across. This gives the pure-weight bounds. In our upper sieve $s=2$, $V\sim2c/z$, $F(2)=e^\gamma$. Its value on integers multiplied by $R_c$ is nonnegative and equals one at primes in the range. At $z=0.616$ we obtain
$$
                  \|(\mathcal A(\mathbf1_{\mathbb P})-3.25)_+\|_2
                              <\epsilon                              \tag{3}
$$
with the same order of choices, since $2/0.616<3.25$.

For the marked application the remaining exponent after placing a divisor of exponent $s_0$ is $r=z-s_0\ge0.027$. Sieve the cofactor on $[X^c,X^v)$ with $v=1/40$ at level $X^r$. For $r<2v$ use the upper limit $X^{r/2}$ for the upper bound and zero for the lower bound. In the other cases the lower Rosser weight has the threefold condition on even positions, and the first prime is at most $X^{r/2}$. Thus the same greedy placement works for both signs. After multiplication by $e^{-\gamma}/c$ the pure-weight bounds are $\mathfrak a(r)=A(r)/r,\ \mathfrak l(r)=L(r)/r$ with
$$
 (A,L)=(2,0)\quad(0<r\le2v),\qquad
 A'(r)=\mathfrak l(r-v),\quad L'(r)=\mathfrak a(r-v)\quad(r>2v).
$$
These are the usual linear sieve equations after rescaling. The error may be taken uniform on the fixed range of $r$ by the dimension-one sieve or by first bracketing levels on a finite mesh and taking its width to zero.

Finally, on a support with $R_c=1$, the squareful integers contribute negligibly for all applications here. Those in $I+[-\sqrt X,\sqrt X]$ divisible by $p^2$ with $p\ge X^c$ number $O(X^{1-c}+\sqrt X)$. At fixed $c$ their bounded multiplicities and the logarithmic scaling give $o(1)$ in the center norm.
