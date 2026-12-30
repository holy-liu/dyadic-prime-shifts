# A divisor sum with one specified factor

We use [the least common multiple estimate](LCM_LEVEL.md) for a divisor that has an available product split. Its partner may have arbitrary divisor coefficients of the same maximum length. This allows new [prime comparison weights](MARKED_GRAM.md) above exponent $6/11$ on a portion of the divisors.

## 1. Estimate and ranges

Fix
$$
  \frac12\le r<\frac{55}{93},\qquad b=2r-1,\qquad
  A(b)=\min\left(\frac{1-2b}3,\frac38-b,\frac{17-64b}{29}\right).
$$
The allowed exponent of the specified factor lies in a fixed compact subinterval of
$$
                           b<a<A(b).                                \tag{1}
$$
This interval is nonempty up to the stated open endpoint $b=17/93$.

Use $I=[X,2X)$, $Y=\log X$, a fixed $H_0>0$, $0<|h|\le H_0\sqrt X$ and an interval $J$ with $J,J+h\subset I$. Let $W\le X^\eta$ be a positive integer and fix a class $v_0\bmod W$. Write
$$
  D(n)=\sum_{ml\mid n}\alpha_m\beta_l,\qquad
  E(n)=\sum_{e\mid n}\gamma_e
$$
with all coefficients bounded by $X^{o(1)}$. Require $ml,e\le X^r$ on the summation ranges, $\log_X m$ in (1) as specified and $(m,Wh)=1$. The bound $ml\le X^r$ may itself be imposed as a joint cutoff. Assume the contributing divisors $ml,e$ are squarefree at the primes dividing $W$. Then there are $\eta,\delta>0$ such that
$$
 \boxed{\displaystyle
  \sum_{\substack{n\in J\\n\equiv v_0\bmod W}} D(n)E(n+h)
  = |J|\,\mathbb E_{\rm per}\left[
    \mathbf1_{n\equiv v_0\bmod W}D(n)E(n+h)\right]+O(X^{1-\delta}).}   \tag{2}
$$
The period mean is over the integer variable and includes the class density. The statement is uniform with fixed positive margins in (1) and uniform coefficient bounds. When $m$ is prime the restriction $(m,h)=1$ can be dropped. For this extension only $O(1)$ possible $m$ divide $h$. Each costs $O((X/m+1)X^{o(1)})$ in the actual sum. In the period term use
$$
        \sum_{d\le X^r,\ m\mid d}\sum_{e\le X^r}\frac1{[d,e]}
           \ll Y\sum_{d\le X^r,\ m\mid d}\frac{\tau(d)}d
           \ll X^{o(1)}/m .
$$

The estimate allows any fixed number of additional restrictions of the form $f(m)\le g(l)$ for real functions $f,g$, and superpositions of separated weights with total coefficient cost $X^{o(1)}$. For one restriction sort the two finite lists of function values with a tie convention implementing the inequality. On their integer ranks the condition is an interval indicator of the rank difference on a cyclic group longer than twice the rank range. Its Fourier coefficients have absolute sum $O(\log X)$ by the geometric series formula. Each character separates. The same argument applies if an index represents a tuple having $X^{o(1)}$ occurrences at each product value. A bounded linear ramp in a sum of logarithms can also be separated by multiplying the cutoff by the sum of the two separate logarithms and a constant.

## 2. Completion

Smooth at relative scale $X^{-\epsilon}$, then choose $\eta$ small compared to $\epsilon$. Use [the completion on a class](PROGRESSIONS.md#1-a-small-extra-modulus). The initial smoothing has error $O(X^{1-\epsilon+o(1)})$ by the divisor bound. Remove the parts of the divisors supported on primes of $W$, keeping their compatibility with the class. The specified factor $m$ is unchanged. For the two remaining divisors write
$$
       d=gz,\qquad e'=gq,\qquad g=(d,e')\mid h,\qquad(z,q)=1 .
$$
Only $X^{o(1)}$ choices arise for the removed parts and $g$. As $(m,h)=1$, the factor $g$ comes from the other variable of the product, leaving $z=m l'$ with separated coefficients. No squarefreeness of $z$ or $q$ is required.

On dyadic boxes take $z\asymp X^u,\ q\asymp X^v,\ m\asymp X^a,\ g=X^w$. Set $s=u+v,\ k_0=s+w-1$. The frequency zero gives the displayed period mean. The nonzero frequencies have prefactor of order $X/(WgX^{u+v})$, length at most $WX^{k_0+2\epsilon}$ up to negligible tails, and character
$$
         e_q(-k(h/g)\overline{Wz})\,e_W(kv_0\,\overline{gzq}).
$$
Separate the second factor by fixing residues modulo $W$, at cost $W^{O(1)}$. The smooth transform separates with $X^{O(\epsilon)}$ cost by [the logarithmic Fourier expansion](DIVISOR_REGION.md#2-the-first-completion). Use (1) of [the new reciprocal estimate](LCM_LEVEL.md#1-statement) with the long factor $W l'$, the specified factor $m$, and numerator $|h|/g$. The coefficient of the long factor is supported on multiples of $W$. Both coprimality conditions in that estimate hold on the contributing terms.

## 3. Exponent check

First ignore losses tending to zero with $\epsilon,\eta$. It suffices to check the closed region
$$
      w\ge0,\qquad u+w,v+w\le r,\qquad k_0\ge0 .
$$
We do not require $u\ge v$. Indeed $|u-v|\le b$, $0\le k_0\le b$ and $a>b$. Thus with $T=X^{u-a}$, $M=X^a$, $Q=X^v$, $K\le X^{k_0}$ we have $T\ll Q,\ TM^2/Q\gg1,\ K\ll M$ with power margins. The long factor length is positive in the exponent since $u\ge1-r>A(b)$. The product of the numerator and $K$ is much smaller than $TMQ$ since $|h|\ll\sqrt X$. After restoring the frequencies the costs are nondecreasing in $K$, so we can use the top length $X^{k_0}$. This follows also for the last term from $3/2-\theta>0$, $\theta=7/64$.

After taking square roots and restoring the prefactor the first two exponents are
$$
       s-(a+k_0)/2\le(1+2r-a)/2<1,\qquad
       s-u/2\le 3r/2<1 .
$$
The last is at most
$$
 \begin{aligned}
 F&=\frac34(s+a)-\frac{k_0}4+
       \frac{(1/2-2a)_+}8+\frac7{128}(2u-5a-k_0)_+\\
   &\le\frac34+\frac b2+\frac{3a}4+
       \frac{(1/2-2a)_+}8+\frac7{128}(1-5a)_+ .
 \end{aligned}
$$
In fact the first line is increasing in $u,v$ and decreasing in $w$ after substitution for $k_0$. Use $u=v=r,w=0$. The second line is the maximum of the three affine expressions
$$
        \frac{3+2b+3a}4,\qquad
        \frac{13}{16}+\frac b2+\frac a2,\qquad
        \frac{111+64b+29a}{128}.
$$
All are strictly below one by (1). This proves the power saving. The estimates are continuous with uniform slack on the compact exponent set. Taking small enough $\epsilon$, then small enough $\eta$, absorbs the changes of lengths due to $W$, the residue splits, smoothing, and the small enlargement of the possible exponent region, including blocks with $k_0$ slightly negative.

This proves (2) for the specified products. It does not extend the [unrestricted Möbius cutoff range](SIX_ELEVENTHS.md) to $55/93$.
