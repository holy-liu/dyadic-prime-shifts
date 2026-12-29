# A power saving on short progressions and a projection onto large denominators

The [calculation for a fixed modulus](RESIDUE_LAW.md) leaves enough room to let that modulus be a small power of $X$. We use this room to remove the small Ramanujan denominators **exactly** from a logarithmic divisor sum. The resulting weight will be restricted to translates of the actual primes.

## 1. A small extra modulus

Let $I=[X,2X)$, $Y=\log X$. Fix $1/4<c_0<6/11$. There are $\eta,\delta>0$ depending on $c_0$ such that the following holds. Take $D,E\le X^{c_0}$, $0<|h|\le 2X^{6/11}$, an interval $J$ with $J,J+h\subset I$, and a class $r\bmod W$ with $W\le X^\eta$ squarefree. Put $S_D(n)=\sum_{d\mid n,\,d\le D}\mu(d)$. Write $\mathbb E_{\rm per}$ for the mean over a common period in the integer variable $n$. Then
$$
 \begin{aligned}
  &\sum_{\substack{n\in J\\n\equiv r\bmod W}} S_D(n)S_E(n+h)\\
  &\qquad=|J|\,\mathbb E_{\rm per}
   \left[\mathbf1_{n\equiv r\bmod W}S_D(n)S_E(n+h)\right]
                  +O(X^{1-\delta}).                                  \tag{1}
 \end{aligned}
$$
The mean includes the density of the class. The bound is also valid, possibly with different constants, for $c_0<13/24$ and $0<|h|\le 2X^{2/3}$. All results below allow this second range.

Here are details on uniformity in $W$. We follow [the split for exponent $6/11$](SIX_ELEVENTHS.md#2-the-split) using the [two congruences](RESIDUE_LAW.md#2-distinct-positions). Smooth at relative scale $X^{-\epsilon}$ first, with $\epsilon$ small and $\eta<\epsilon$. The boundary cost is $O(X^{1-\epsilon+o(1)})$ even on dropping the congruence in the bound. The smoothed weight has the prescribed integral. Remove parts $d_0,e_0\mid W$ from the two squarefree divisors, keeping only the parts consistent with the class. With $d=gz,e=gq$ the remaining divisors and $(z,q)=1$, all three factors $g,z,q$ are coprime to $W$. Interchange positions if needed. For $n=gzj$ the two congruences are
$$
            j\equiv -(h/g)\bar z\bmod q,\qquad
            j\equiv r\,\overline{gz}\bmod W .
$$
The common density $1/(Wgzq)$ gives the term in (1). The additive character at nonzero frequency $k$ is
$$
          e_q(-k(h/g)\overline{Wz})\,e_W(kr\,\overline{gzq}).
$$

In the exponent notation of the split the prefactor becomes $X/(WgZQ)$, and the top frequency is $W X^{k_0+2\epsilon}$. The part with $(z,|h|)>X^{k_0+4\epsilon}$ still saves $X^{2\epsilon-o(1)}$ by the unsplit trivial bound, since the two changes cancel. On the other part split residues of $k,q$ and the factors of $z$ modulo $W$ before applying the reciprocal estimates. This costs at most $W^{O(1)}$ since the number of variables is bounded. Fixed divisors of $W$ and fixed coprimalities cost at most $X^{o(1)}$ choices. The transform on a dyadic interval still separates for $X^{O(\epsilon)}$ by the derivative argument in [the first completion](DIVISOR_REGION.md#2-the-first-completion).

* In a free variable one completes the progression in its parameter, exactly as for [the fixed modulus](RESIDUE_LAW.md#2-distinct-positions). After inclusion-exclusion of coprimalities the slope is invertible modulo $q$ whenever there is a contribution. The completion uses the same bound with the length of the parameter interval, at most the original length plus one.
* In the product case put $W$ into the long factor $l$, initially imposing its residue restriction on the original $l$. The new coefficient is supported on multiples of $W$. The other factor $m$ keeps the coprimality required for [grouping](GROUPED_FREQUENCIES.md#1-bound). The inputs to the bounds change from $T,K$ to $WT$ and a frequency length at most $W X^{k_0+2\epsilon}$.

For clarity, at $\epsilon=\eta=0$ the exponent region in [the three ranges](SIX_ELEVENTHS.md#3-exponents-for-the-three-ranges) has $s+2w\le 2c_0<12/11$. The conditions $T\ll Q$, $N\gg1$, $HK\ll TMQ$ have strict margins by (3) there, including $t-v\le-1/66$ and $t+2a-v\ge a$. The grouping range has $k_0-a/2\le-2/99$ and the fourth moment range has $k_0+t-v\le-1/11$. All final exponents are strictly below one on the closed regions. These inequalities remain strict with sufficiently small losses. More explicitly the exponents, including the log of the factor for the residue splits divided by $Y$, change by $O(\epsilon+\eta)+o(1)$ for the new lengths. The enlarged region allows $k_0\ge-2\epsilon-\eta+o(1)$ and $\log_X(z,|h|)\le k_0+4\epsilon$ for the retained gcd. Compactness, or passage to a convergent subsequence of exponents as $\epsilon,\eta\downarrow0$, gives a uniform saving on that region as well. Choose $\epsilon$ small first, then $\eta$ sufficiently small compared with $\epsilon$. In the second range use [the two original ranges](DIVISOR_REGION.md#4-the-two-ranges) with $s+2w\le 2c_0<13/12$ and no extra split of $(z,|h|)$. The same slack argument applies. This proves (1).

## 2. Removing low denominators exactly

Put $L_z(n)=\sum_{d\mid n}\mu(d)(\log(z/d))_+$ and let $c_q(n)$ be the Ramanujan sum. For $1/4\le c\le c_0$ define periodic weights
$$
 \begin{aligned}
   U_c&=L_{X^c}-L_{X^{1/4}},&
   b_z(q)&=\sum_{\substack{d\le z\\q\mid d}}\frac{\mu(d)}d\log(z/d),\\
   b(q,c)&=b_{X^c}(q)-b_{X^{1/4}}(q),&
   V_c(n)&=U_c(n)-\sum_{q\le X^{1/8}} b(q,c)c_q(n).
 \end{aligned}                                                       \tag{2}
$$
Indeed $\mathbf1_{d\mid n}=d^{-1}\sum_{q\mid d}c_q(n)$, so $V_c$ has precisely the remaining denominators. Both sets of coefficients are supported on squarefree denominators and $|b_z(q)|\ll Y^2/q$ in the indicated range.

The subtracted term has a small pointwise bound on $I$,
$$
           |U_c(n)-V_c(n)|\ll_A Y^{-A}\tau(n)                         \tag{3}
$$
for every fixed $A$, where $\tau$ counts divisors. To see this, for squarefree $q\le X^{1/8}$ insert
$$
 b_z(q)=\frac{\mu(q)}q
       \sum_{\substack{m\le z/q\\(m,q)=1}}\frac{\mu(m)}m\log\frac z{qm}.
$$
Convolve the ordinary Möbius logarithmic sum with the coefficients $1/l$ on integers $l$ supported on the primes of $q$. Their total mass is $q/\varphi(q)$. Their tail for $l>X^{1/16}$ is $O_A(Y^{-A})$ by inserting $l^{1/12}$, since $\prod_{p\mid q}(1-p^{-11/12})^{-1}\le\exp(O(Y^{1/12}))$. In the rest $z/(ql)\ge X^{1/16}$, so the prime number theorem gives $b_z(q)=\mu(q)/\varphi(q)+O_A(Y^{-A}/q)$, with extra logarithmic savings to cover the Euler product. Subtract the two equal main terms. Finally
$$
     \sum_{q\le X^{1/8}}\frac{|c_q(n)|}q
       \le \sum_{d\mid n}\sum_{m\le X^{1/8}/d}\frac1m\ll Y\tau(n)
$$
by the divisor formula for $c_q$. This proves (3). In particular (3) works in any fixed normalized moment on $I$ by the elementary divisor moment bounds.

## 3. Distinct positions

After decreasing $\eta,\delta$ if necessary, uniformly in $c,c'\in[1/4,c_0]$ and the parameters of (1),
$$
 \boxed{\displaystyle
    \sum_{\substack{n\in J\\ n\equiv r\bmod W}}V_c(n)V_{c'}(n+h)
                            \ll X^{1-\delta}.}                       \tag{4}
$$

First the replacement by interval length times period mean costs $O(X^{1-\delta})$. For $U_c,U_{c'}$ use (1) and partial summation, absorbing powers of $Y$ in the saving. For any term containing a subtracted sum in (2), expand it as a divisor sum using $c_q(n)=\sum_{d\mid(q,n)}d\mu(q/d)$. The sum of the absolute coefficients is at most $X^{1/8+o(1)}$ by the crude coefficient bound. The cost of rounding progressions against the other weight is $O(X^{1/8+c_0+o(1)})$.

For the period mean write each squarefree pair of denominators as $a q,b q'$ with $a,b\mid W$ and $(qq',W)=1$. On the selected class the factors $c_a(r),c_b(r+h)$ are constant, bounded by $a,b$. The rest is independent of the class and has period average $\mathbf1_{q=q'}c_q(h)$ by orthogonality. Thus the absolute mean is bounded by
$$
    \frac{O(Y^4\tau(W)^2)}{W}
           \sum_{q>X^{1/8}/W}\frac{|c_q(h)|}{q^2}
       \ll \frac{Y^4\tau(W)^2\tau(|h|)}{X^{1/8}} .
$$
For the last step the tail above $R\ge1$ is $O(\tau(|h|)/R)$ by summing over $d\mid h$ and $q=dm$. Take $\eta<1/8$. This proves (4). The exclusion of $h=0$ is essential. For that case we use [a separate diagonal estimate](PRIME_DIAGONAL.md).
