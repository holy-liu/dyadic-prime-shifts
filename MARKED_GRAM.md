# Adding prime factors to the comparison weight

Here is the diagonal calculation for the [extended comparison](MARKED_MARGINS.md). In addition to one specified prime factor we use a product of two primes. The total logarithmic size of **each** mark is kept below half the bottom of its interval. This prevents a truncation in the inner product.

## 1. The vectors

Write $I=[X,2X)$, $Y=\log X$, $a=Y\mathbf1_{I\cap\mathbb P}$, $s_j=\log_X j$ for positive integers and $\langle f,g\rangle=\sum_n f(n)\overline{g(n)}/(XY)$. Fix disjoint intervals $J=(l,r]$ in $[6/11,55/93)$, finitely many. Write
$$
        L_z(n)=\sum_{d\mid n}\mu(d)\log_+(z/d),\qquad
        U_J=L_{X^r}-L_{X^l}.
$$
Here $\log_+(x)=\max(0,\log x)$. A subscript $J-s$ shifts both endpoints by $-s$, with $L_z=0$ for $z\le1$. A mark $D$ is a squarefree product of one or two primes satisfying
$$
        s_p\ge\epsilon_0>0\ (p\mid D),\qquad s_D\le l/2 .
$$
We also allow the empty product. Define
$$
   F_{D,J}(n)=\sum_{d\mid D}\frac{\mu(d)d}{D}
                 \mathbf1_{d\mid n}\ U_{J-s_D}(n/d).                 \tag{1}
$$
On the right use the term only when $d\mid n$. This divisor expression is periodic before cutting it to $I$. It uses the operators $p^{-1}{\rm Id}-V_p$ with $V_p f(n)=\mathbf1_{p\mid n} f(n/p)$, one for each prime of $D$. Inner products always cut the output to $I$.

For each $J$ take a finite set of disjoint cells in $s_p$ inside $[\epsilon_0,1)$, each a fixed interval. A shape $\nu$ specifies the multiplicities $\nu_i$ of the chosen primes in each cell $i$, with total one or two. We keep only shapes for which the above size condition holds throughout the cells. Write
$$
       F_{\nu,J}=\sum_{D\ {\rm of\ shape}\ \nu} F_{D,J},\qquad
       \lambda_i=\int_{\text{cell }i}\frac{dx}x .
$$
Two primes from the same cell are distinct and unordered. Use $F_{0,J}=U_J$ for the zero shape. The [off-diagonal estimates](MARKED_RESTRICTION.md) require one more condition on which shapes are retained.

## 2. The Gram calculation

We have
$$
 \begin{aligned}
     \langle a,F_{\nu,J}\rangle&\longrightarrow
                         |J|\prod_i \frac{\lambda_i^{\nu_i}}{\nu_i!},\\
     \langle F_{\nu,J},F_{\nu',J'}\rangle&\longrightarrow0\quad(J\ne J'),\\
     \langle F_{\nu,J},F_{\nu',J}\rangle&\longrightarrow
       |J|\prod_i\sum_{j=0}^{\min(\nu_i,\nu'_i)}
          \frac{\lambda_i^{\nu_i+\nu'_i-j}}{j!(\nu_i-j)!(\nu'_i-j)!}.
 \end{aligned}                                                       \tag{2}
$$
The same orthogonality across disjoint intervals applies against an unmarked $L_{X^c}$, $0<c<6/11$, and against $L_{\exp(Y^{1/3})}$. On restriction to any fixed residue class modulo $W$, all limits in (2) are multiplied by $1/\varphi(W)$ on a unit class and by zero otherwise.

Indeed on primes in $I$, (1) has value $Y|J|/D$. For the other products it suffices to prove, before summing over marks, the formula
$$
             \langle F_{D,J},F_{E,J'}\rangle
            =\frac{|J\cap J'|+o(1)}{[D,E]} .                         \tag{3}
$$
The error is uniform in the marks. Take $D=1$ or $E=1$ also for an unmarked interval starting at zero.

Expand the two sums with $d\mid D,e\mid E$. At $n=[d,e]m$ the two arguments are $e'm,d'm$, where $d'=d/(d,e)$ and $e'=e/(d,e)$. With the exceptional multiples of primes of $DE$ omitted from $m$, the first expression becomes
$$
           \sum_{R\mid e'}\mu(R) U_{J-s_D-s_R}(m),
$$
and the second uses $R'\mid d'$ and $J'-s_E-s_{R'}$. These expansions hold by splitting divisors into their coprime parts. The omitted multiples have relative density $O(X^{-\epsilon_0}+X^{-1/3})$ on the cofactor interval since $s_D+s_E\le55/93$. Both the original and expanded products are $X^{o(1)}$ pointwise. We may restore all $m$ after the expansion with negligible relative error.

Use [Graham's formula](WINDOW.md#3-orthogonality-at-zero) on $[X/[d,e],2X/[d,e])$. The contribution with the outside signs $\mu(d)\mu(e)$ removed is
$$
 \frac{(d,e)}{DE}
   \left(\sum_{R\mid e',\,R'\mid d'}\mu(R)\mu(R')
   \big|(J-s_D-s_R)\cap(J'-s_E-s_{R'})
                           \cap[0,1-s_{[d,e]}]\big|+o(1)\right).
$$
The error follows from the $O(U)$ remainder on a cofactor interval of length $U$. The class version follows from [the fixed-class diagonal law](RESIDUE_LAW.md#3-equal-positions). For clarity, that proof for the diagonal works for every fixed cutoff up to the length exponent, using the smooth approximation and Graham's formula, independently of the distinct-position cutoff restriction. The convergence is uniform in the two cutoff parameters in a compact interval by a finite mesh, since changing a normalized cutoff by $\epsilon$ costs $O(\sqrt\epsilon)+o(1)$ in norm by Graham. Cutoffs above the length exponent may be replaced by it at $o(1)$ cost by the same formula or the identity at each $m>1$. The cofactor logarithm is comparable to $Y$, the class is rescaled by a unit, and there are finitely many classes.

Two truncations must be checked. For the upper endpoint suppose $r\le r'$ and use $s_E\le r'/2<1-r$. Then $r-s_D\le1-s_D-s_E\le1-s_{[d,e]}$. The other ordering is identical. For the lower endpoint, on intersecting intervals we need only consider $J=J'$ in our disjoint family. In that case $s_D+s_E\le l$ ensures that no relevant lower endpoint is cut by zero. With disjoint intervals one can retain the intersection with $[0,\infty)$ until the final cancellation.

Terms missing any common prime from $(d,e)$ are $O(X^{-\epsilon_0}/[D,E])$. Write $B=(D,E)$ and in the remaining terms use $d=Bd'$, $e=Be'$. The outside coefficient is $\mu(d')\mu(e')/[D,E]$. For fixed $R$ the sum of $\mu(e')$ over $R\mid e'\mid E/B$ vanishes except for $R=E/B$, and similarly $R'=D/B$. Both surviving signs are squared. We obtain
$$
      \frac1{[D,E]}\left(\big|(J\cap J')\cap[s_{[D,E]},\infty)\big|+o(1)\right).
$$
This is (3), using the lower endpoint check. Omitting the condition on $s_D+s_E$ for equal intervals would in general change this formula.

For a given intersection pattern between the marks in each cell, the sum of $1/[D,E]$ has the corresponding limit in (2) by Mertens' theorem. Within a cell there are $j$ common primes, $\nu_i-j$ only on the left and $\nu'_i-j$ only on the right. Repeated primes in an ordered independent harmonic sum cost $o(1)$ by the lower bound on prime size. All the sums of absolute reciprocal weights are bounded, proving (2).

## 3. An auxiliary probability space

Let $N_i$ be independent Poisson variables of means $\lambda_i$, and write
$$
          B_\nu(N)=\prod_i\binom{N_i}{\nu_i}.
$$
The second moments of these polynomials, and their means, are exactly the two lists of constants in (2) after division by $|J|$. This follows by counting pairs of subsets with each intersection size. These variables describe the finite Gram matrix only. There is no assumption about Poisson statistics of the primes.

For each interval let $P_J$ be the orthogonal projection of the constant one onto the span of the **nonempty retained shapes** in this probability space, and put $m_J=\mathbb E P_J^2=\mathbb E P_J$. Let $T_J$ use the same linear combination of $F_{\nu,J}$ as $P_J$ uses of $B_\nu$. All coefficients are fixed before taking $X$ large. Then
$$
         \langle a,T_J\rangle,\ \|T_J\|^2\ \longrightarrow\ |J|m_J .
$$
The [calculation with one and two primes](MARKED_CELLS.md) gives a certified lower bound for $\sum_J|J|m_J$.
