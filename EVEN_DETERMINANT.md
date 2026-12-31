# Complementary products in the logarithmic determinant

We study the **same** $\mathcal L_{X,\epsilon}$ as in [the logarithmic mark](LOG_MARK.md). We obtain an expression with only even numbers of distinct prime factors, a two-sided bound for the signed correlation of the layers from four onward, and a stronger necessary condition for failure. The determinant lower bound needed to prove the fixed split remains open.

## 1. Results and normalization

Use $Y=\log X$, $I=[X,2X)$, $I_*=[X+2\sqrt X,2X-2\sqrt X)$ and the [interior displacements](COMPOSITE_COLUMNS.md#1-a-larger-obstruction-under-failure) $h=2^j-2^i$. Use
$$
 T(f,g)=\frac{1}{U_h}\sum_{n\in I_*}f(n-h)g(n+h),\qquad
 U_h=\mathfrak S(2h)X/Y^2
$$
with the full two-prime singular series of that note. All errors for individual shifts below are uniform in $h$. Set $P=\mathbf1_{\mathbb P}$ and $A=T(P,P)$.

On odd integers $x\in I$ with an **even** number of distinct prime factors put
$$
 E(x)=\sum_{d\parallel x}(-1)^{\omega(d)}(1-2\log_x d)_+ ,
$$
and put $E=0$ elsewhere. Here $d\parallel x$ means $(d,x/d)=1$ and $d\mid x$. Write $E_j=E\mathbf1_{\omega=j}$, and put
$$
 B=E_2,\qquad K=B-E=-\sum_{j\ge4,\ j\ {\rm even}}E_j,
 \qquad U=P+B,\qquad b=2\log 2.
$$
The two factors in $B$ are full prime powers. The weight is twice the logarithm of the smaller block to base $x$. We will use $K$ for this function only, independently of the exponent cut.

We obtain the following estimates for the higher layers.
$$
 \boxed{-4.035+o(1)\ \le\ T(K,K)\ \le\ 4.680+o(1).}                \tag{1}
$$
To express the determinant put
$$
 D_h=T(E,E)\big(4b+T(K,K)\big)
       -\big(2b-T(E,K)\big)\big(2b-T(K,E)\big).
$$
Then
$$
 \boxed{\lim_{\epsilon\downarrow0}\limsup_{X\to\infty}
       \left|\mathcal L_{X,\epsilon}-16\,\mathbb E_h D_h\right|=0.} \tag{2}
$$
Here $\mathbb E_h$ is uniform. In particular both the liminf and limsup questions can be posed with no primality indicators in the sum. The constants $2b$ and $4b$ matter.

For comparison, the bounds proved here give
$$
 \liminf_{\epsilon\downarrow0}\liminf_X\mathcal L_{X,\epsilon}
                  \ge -327.211.                                 \tag{3}
$$
This is far below the requested $-0.207936$. We can also relax the *sufficient condition*. On any sequence $X_i$ with $\mathbb E_h A\to0$,
$$
 \boxed{\limsup_{\epsilon\downarrow0}\limsup_i\mathcal L_{X_i,\epsilon}
                      \le -0.485809.}                            \tag{4}
$$
Thus even a strict lower bound above $-0.485809$ in the double liminf would prove the fixed split. We have no such lower bound. Sections 2–4 prove the reduction. Section 5 uses [two sieve bounds](EVEN_SIEVE.md) to prove (1), (3) and (4). The estimates use earlier working arguments in this repository. They have not been independently reviewed.

## 2. The four-block term as a bilinear sum

For four full prime-power blocks let $a\le c\le d\le e$ denote their logarithms to base $x$, with sum one. A block with $e\ge1/2$ gives zero. In fact if the largest block is at least the product of the others, the terms without it have an affine weight whose alternating sum is zero. Terms with it vanish.

If $e\le1/2$, the empty and singleton subsets give $1-4+2=-1$. Each of the three pair partitions contributes the absolute difference between the logarithms of its two parts. No larger subset contributes. Thus
$$
 \begin{aligned}
 E_4(x)&=-1+|1-2(a+c)|+|1-2(a+d)|+|1-2(a+e)|,\\
 -E_4(x)&=4\min(a,1/2-e).
 \end{aligned}
$$
The first two absolute values have nonnegative arguments. Splitting the third at $a+e=1/2$ proves the formula, including ties. Write $Q=-E_4\ge0$.

For a bilinear expression let $C_t(m;x)$ indicate that $m$ is odd and has exactly two full prime-power blocks whose logarithms to base $x$ lie in $[t,1/2-t]$. On odd $x\in I$ we have
$$
 Q(x)=\frac{2}{3}\int_0^{1/4}
     \sum_{\substack{mn=x\\(m,n)=1}} C_t(m;x)C_t(n;x)\,dt .         \tag{5}
$$
There are six ordered splittings when all four blocks pass the cuts. Otherwise there are none. For arbitrary $x$ outside this support both sides are set to zero. Thus the pure four-block product $T(Q,Q)$ is nonnegative. In contrast the signed weight $K$ also contains $-E_6,-E_8,\ldots$. For six equal log coordinates the alternating sum in $E_6$ is $1-6(2/3)+15(1/3)=2$. This sign persists in a neighborhood. Distinct primes at comparable scales give such coordinates. The four-block sign cannot be extended to all of $K$.

In particular (1) controls the signed sum of the four-by-four term, both interactions with $K-Q$, and the remaining self-correlation. It does not give a small separate bound on the absolute values of all those terms.

## 3. Transferring the whole table

First we strengthen the last entry of the [logarithmic comparison](LOG_MARK.md#1-statement). Denote the two functions there by $R,V$ and its three-factor remainder by $J_3=V_0-V$. For fixed $\epsilon$ put $B_\epsilon=S_\epsilon/4$ with the notation of that note. In each of the four entries, replacing $(R,V)$ by
$$
                       (P,4U),\qquad U=P+B,
$$
costs $O(\epsilon)+o_\epsilon(1)$.

Here are details for the estimates needed beyond the mixed entries.

* Before removing $J_3$, the [comparison before the deletion](LOG_MARK.md#2-the-three-factor-term) gives the table for $(P,4(P+B_\epsilon))$ up to $o_\epsilon(1)$. The [two divisor correlations](LOG_MARK.md#4-divisor-sums-against-the-three-factor-term) with $J_3$ are $o_\epsilon(1)$ in both orientations. Thus it suffices to pair $|J_3|$ with itself, primes, the semiprime strip and $B_\epsilon$.
* A partner rough to $X^{1/20}$ costs $O(\epsilon)+o(1)$ by [the two-form estimate](LOG_MARK.md#3-absolute-estimates-against-products). This includes the semiprime strip. That estimate also works when the **first** triple is rough and the other output is $|J_3|$. For two nonrough triples use the small factors $p,p'$ there. The regular-regular off-diagonal uses two reciprocal sums with weights $1/Y+\mathbf1_{p<X^\epsilon}\log p/Y$, each $O(\epsilon)+o(1)$. On the diagonal use one such sum with the other weight bounded. A boundary triple placed first costs $O((\log Y)^2/\sqrt Y)$.
* For a nonrough semiprime partner the same progression argument applies with $p'<X^{1/20}$ its smaller prime. The remaining factor must be prime, so the same roughness test is available. The new reciprocal sum with weight $2\log p'/Y$ is $O(1)$. The first triple can now be rough. In that case $p'$ differs from both fixed factors of the first triple, and the same proof applies. For $p=p'$ use one sum as above. This gives $O(\epsilon)+o(1)$ again.
* Finally the [absolute pair estimate](ABSOLUTE_PAIRS.md#1-the-result) allows $B_\epsilon$ to be replaced by $B$ at cost $O(\epsilon^\beta)+o_\epsilon(1)$ for some $\beta>0$. To get the stated linear error directly, discard full powers $\ell^j>X^{1/20}$ with $j\ge2$ at power-saving cost by counting multiples. A smaller block $d=\ell^j\le X^{1/20}$ in $B$ leaves a large prime after that deletion. For partners rough to $X^{1/20}$ use the two-form count $O(U_h/d)$ with weight $O(\log d/Y)$. For a second small block $e$ the CRT progression gives $O(U_h/[d,e])$ by the same two-form sieve. Indeed the remaining cofactors have slopes $[d,e]/d,[d,e]/e$, with determinant of absolute value $2h/(d,e)$. Only the at most two primes of $de$ can cost additional bounded factors. The length scale is at least a constant times $X^{9/10}$. Distinct underlying primes give the product of reciprocal sums. A repeated underlying prime other than the prime-prime case contributes $O(Y^{-2})$ since $\sum_\ell\sum_{j,k\ge1}jk(\log\ell)^2/\ell^{\max(j,k)}$ converges **after excluding $j=k=1$**. For $j=k=1$ use the single weighted sum with the other weight bounded. A sum over higher powers alone with weight $\log d/(Yd)$ costs $O(1/Y)$. For missing primes below $X^\epsilon$ it costs $O(\epsilon)+o(1)$. On the remaining squarefree support replacing $\log x$ by $Y$ in the denominator costs a relative $O(1/Y)$. Fixed-cutoff rough counts or the absolute pair estimate absorb this error.

All limiting entries are bounded uniformly by the absolute pair estimate since $B\le |E|$. Its local factor $2h/\varphi(2h)$ is comparable to $\mathfrak S(2h)$. This justifies products of the entry approximations and gives
$$
 \mathcal L_{X,\epsilon}
   =16\,\mathbb E_h\{A\,T(U,U)-T(P,U)T(U,P)\}
                         +O(\epsilon)+o_\epsilon(1).               \tag{6}
$$

## 4. The constants in the even-layer formula

The [critical-window identities](CRITICAL_WINDOW.md#1-statement-and-limitation) give
$$
 T(E,E)=A+o(1),\qquad T(P+E,P)=T(P,P+E)+o(1)=2+o(1).
$$
The weight used there is $YE/2$ and its local product at $2h$ is $\mathfrak S(2h)/2$. Moving between the common support of a shifted pair and $I_*$ costs $O(X^{1/2+o(1)})$ before normalization by the divisor bound.

We also need
$$
           T(P+E,B)=2b+o(1),\qquad T(B,P+E)=2b+o(1).                \tag{7}
$$
Use the [fixed multiplier comparison](PRIME_FIBERS.md#1-prime-fibers) with multiplier a prime $X^\eta\le p<\sqrt X$, weight $2\log p/Y$, and shifts $\pm2h$. The normalized mass of these products in units of $X/Y$ tends to $2\int_\eta^{1/2}du/(1-u)$ by the prime number theorem. The comparison gives twice this mass in $T$. The relative error from the logarithm in $B$ is $O(1/Y)$ in absolute majorants. Let $\eta\downarrow0$, using [absolute truncation](ABSOLUTE_PAIRS.md#1-the-result) in both orientations to discard small primes and repeated factors. For precision, first approximate the two-block weight by its restriction to squarefree integers with least factor at least $X^{a_r}$ as in that result. Then take $\eta=a_r$ and send $r$ to infinity. Products with smaller prime at least $\sqrt X$ cost $o(1)$ against any fixed rough truncation of $E$ or against $P$, by the small reciprocal sum on $[\sqrt X,\sqrt{2X}]$ and the two-form sieve in the larger prime. Remove the truncation again by the same absolute estimate. The integral at zero is $b$.

Since $K=B-E$, expansion now gives
$$
 \begin{aligned}
 T(P,U)&=2b-T(E,K)+o(1),\\
 T(U,P)&=2b-T(K,E)+o(1),\\
 T(U,U)&=4b+T(K,K)+o(1).
 \end{aligned}                                                      \tag{8}
$$
For example $T(E,K)=2b-T(P,B)-A+o(1)$. Equations (6) and (8) prove (2). In this calculation passing directly from the pointwise four-factor formula to a mean with no $4b$ would be incorrect.

The signed sums can also be approximated using finitely many layers of squarefree products of large primes. In $E,K$ restrict to at most $r$ blocks with every prime at least $X^{\exp(-9r/25)}$ and no repeated prime. The limsup of the error in each entry and in $\mathbb E_hD_h$ is $O(e^{-9r/2551})$ by the [uniform absolute pair bound](ABSOLUTE_PAIRS.md#1-the-result). The implied constant does not justify ignoring the layers from six on at a prescribed numerical precision.

## 5. Bounds and the remaining question

The [sieve calculation](EVEN_SIEVE.md) gives, with the same error convention,
$$
 \begin{aligned}
  0.697/4+0.46 A-o(1)&\le T(P,U),\ T(U,P)
                     \le 4+4(2-14\log(8/7))+o(1),\\
  4b-4.035-o(1)&\le T(U,U)\le 4b+4.680+o(1).
 \end{aligned}
$$
The second line and (8) give (1). As $A,T(U,U)\ge0$, the first line gives (3) by (6). If $\mathbb E_h A\to0$, the term with $A$ in (6) tends to zero. The remaining term has upper limit at most $-16(0.697/4)^2=-0.485809$ in the successive limits, proving (4).

More quantitatively, $4b+4.680<11$ gives
$$
 \liminf_X\mathbb E_h A\ \ge
 \frac{0.485809+\liminf_{\epsilon\downarrow0}\liminf_X\mathcal L_{X,\epsilon}}{176}.
$$
Indeed (6) is at most $176\mathbb E_h A-0.485809+O(\epsilon)+o_\epsilon(1)$. The original requested strict bound would therefore imply a normalized prime-pair lower limit above $0.00157$.

A possible next target is to bound the simultaneous excess
$$
 \limsup_X\mathbb E_h\left[
   (2b-T(E,K))(2b-T(K,E))-T(E,E)(4b+T(K,K))\right].
$$
A bound strictly below $0.207936/16$ would give the requested determinant inequality. A bound strictly below $0.485809/16$ already suffices to rule out a failing sequence. The signed self-correlation bound (1) controls its coefficient of $T(E,E)$, but that coefficient is multiplied by a quantity which may itself have vanishing average under failure. This is why the two directional terms still require a joint estimate.
