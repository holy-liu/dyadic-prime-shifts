# A simultaneous lower bound for prime correlation matrices

We use the [restriction estimate on the primes](PRIME_RESTRICTION.md) to extend the [class projection](BASE_CLASSES.md) to a divisor cutoff arbitrarily close to $6/11$. The matrix is indexed by any collection of sums of a bounded number of signed powers. We control its error in operator norm, including on subsets selected from the data. This is useful even for a matrix much larger than the number of original exponents.

## 1. The matrices

Write $Y=\log X$, $I=[X,2X)$, $w(n)=Y/\log n$ on $I$, and
$$
        \Lambda_X=\frac1X\int_X^{2X}w(x)^2\,dx,\qquad
        \rho=5/11 .
$$
Let $W$ be any fixed even squarefree positive integer and write $C=W/\varphi(W)$, $V=\varphi(W)$. Fix a class $r\bmod W$, possibly a nonunit. Let $H$ be any subset of $\Gamma_v\cap[-D_0\sqrt X,D_0\sqrt X]$ with fixed $v,D_0$, where $\Gamma_v$ denotes [sums of at most $v$ signed powers](SIGNED_MOMENTS.md). One may add arbitrary extra shifts in the same interval of total number $o(Y/(1+\log Y))$. Keep only shifts with $(r+h,W)=1$.

For $h\ne k$ in $H$, use
$$
 \begin{aligned}
   m_r(h,k)&=\frac{WY^2}{XC^2}
         \#\{n\equiv r\bmod W:n+h,n+k\in I\cap\mathbb P\},\\
   B^{(W)}(l)&=\prod_{p\nmid W}(1-(p-1)^{-2})
                      \prod_{\substack{p\mid l\\p\nmid W}}\frac{p-1}{p-2},
                       \qquad l\ne0,\\
   R_r(h,k)&=m_r(h,k)-\Lambda_X B^{(W)}(h-k).
 \end{aligned}
$$
Here $n$ is an unrestricted integer apart from the displayed conditions. Give $R_r$ zero diagonal. Then
$$
            \boxed{\displaystyle \rho\,{\rm Id}+\frac CY R_r
                                  \succeq -o_W(1){\rm Id}.}          \tag{1}
$$
This is a bound for every complex coefficient vector simultaneously. The error also depends on the fixed support parameters and the size bound on the extra set. For $W=2$ and even shifts in the odd class the off-diagonal entries reduce to $2(m(h-k)-\Lambda_X B(h-k))/Y$ for the [original prime count](DELETION.md#1-data-used-by-the-new-test).

More precisely, fix $1/4<c<6/11$ and write
$$
   a=Y\mathbf1_{I\cap\mathbb P},\quad
   Q_c=\mathbf1_I w L_{X^c},\quad g=a-Q_c,\quad
   g_{r,h}(n)=\sqrt V\,\mathbf1_{n\equiv r\bmod W}g(n+h).
$$
Use $L_z(n)=\sum_{d\mid n}\mu(d)(\log(z/d))_+$ and the inner product with squared norm $\sum_n |g(n)|^2/(XY)$. Then in operator norm,
$$
       \big(\langle g_{r,h},g_{r,k}\rangle\big)_{h,k\in H}
          =(1-c){\rm Id}+\frac CY R_r+o_{W,c}(1).                    \tag{2}
$$
This proves (1) on letting $c\uparrow6/11$ **after** taking limits of the least eigenvalue. No assertion at the endpoint for the Gram representation is needed.

## 2. Diagonal and two divisor weights

The prime diagonal tends to 1 by the prime number theorem in fixed progressions. The mixed diagonal tends to $c$ since $L_{X^c}=cY$ at the primes and $w=1+O(1/Y)$. The divisor diagonal also tends to $c$ by [the residue class law](RESIDUE_LAW.md#1-result). Adding back the omitted short cutoff costs $o(1)$ in norm by Graham's estimate. There are only finitely many classes at fixed $W$.

At distinct positions the prime product gives $C m_r(h,k)/Y$ exactly. The product of the two divisor weights gives
$$
        \frac CY\Lambda_X B^{(W)}(h-k)+O_{A,W,c}(Y^{-A})              \tag{3}
$$
for any fixed $A>0$. To verify this expand the two divisor weights. Only divisors coprime to $W$ contribute since the two classes are units. Apply [the power saving in progressions](PROGRESSIONS.md#1-a-small-extra-modulus) and partial summation, also in the interval variable for the two $w$ factors. In the resulting period mean, before the factor for the class, the cutoff sum is
$$
   \sum_{\substack{(de,W)=1\\(d,e)\mid h-k}}
    \frac{\mu(d)\mu(e)}{[d,e]}
       (\log(X^c/d))_+(\log(X^c/e))_+
       =C^2B^{(W)}(h-k)+O_{A,W,c}(Y^{-A}).
$$
This is [the two-variable Euler product](TRUNCATED_LAW.md#2-the-local-factor) with the primes of $W$ omitted. After extracting the two inverse zeta functions, their replacement factors at $p\mid W$ give $(1-1/p)^{-2}$ at zero. The class density is $1/W$. The average of $w(n+h)w(n+k)$ over the intersection, divided by $X$, differs from $\Lambda_X$ by $O_{D_0}(X^{-1/2})$, and $V C^2/W=C$. This proves (3). Each entrywise error here can be summed directly since $|H|\ll_{v,D_0}(1+Y)^{v+1}$. Indeed in a representation with distinct exponents the leading power of a nonzero integer of absolute value $\le D_0\sqrt X$ is at most $2^{v-1}D_0\sqrt X$ by summing the possible lower powers.

## 3. An actual prime at one position

In the term with $a(n+k)$ and $Q_c(n+h)$ set $l=h-k\ne0$, $s=r+k\bmod W$. Its value is
$$
    \frac VX\sum_{\substack{p\in I\cap\mathbb P,\ p\equiv s\bmod W\\p+l\in I}}
                       w(p+l)L_{X^c}(p+l).
$$
Replace $w(p+l)$ by $w(p)$ at cost $X^{-1/2+o(1)}$ per entry, by the mean value theorem and the divisor bound. The part with $L_{X^{1/4}}$ in place of $L_{X^c}$ then gives (3). Indeed at $d\mid p+l$ we require $(d,Wl)=1$, since $s+l$ is a unit and $p>d$. The prime class modulo $Wd$ has density factor $1/(V\varphi(d))$ against $dx/\log x$. Use maximal Bombieri–Vinogradov and partial summation as in [the short prime calculation](MIXED_LAW.md#4-an-arithmetic-form-with-an-actual-prime). The divisor factor equals
$$
   \sum_{\substack{d\le X^{1/4}\\(d,Wl)=1}}
           \frac{\mu(d)}{\varphi(d)}\log(X^{1/4}/d)
         = C B^{(W)}(l)+O_{A,W}(Y^{-A}).
$$
This follows by omitting the fixed primes of $W$ in that calculation, now giving one factor $(1-1/p)^{-1}$ at each. The integral of $w(x)/\log x$ divided by $X$ supplies $\Lambda_X/Y$ up to a negligible endpoint error.

It remains to insert the difference $L_{X^c}-L_{X^{1/4}}$. For a fixed unit $s$ write $E_s(l)$ for the contribution of this difference and put $E_s(0)=0$. By [the weighted estimate (2)](PRIME_RESTRICTION.md#1-two-inequalities) applied to $v_p=w(p)\mathbf1_{p\equiv s\bmod W}$ on the nonzero shifts of $H-H$,
$$
          \sum_{l\in H-H}|E_s(l)|^2\ll_{W,c,v,D_0}\frac{1+\log Y}{Y}.
$$
Indeed the normalization here is $2V/Y$ times the one in that estimate, and $|l|/\varphi(|l|)\ll1+\log Y$. The matrix of all these errors is a sum over $s$ of matrices $(E_s(h-k))$ with columns projected to $r+k\equiv s\bmod W$. The [uniform fourth moment and its extension to extra shifts](SIGNED_MOMENTS.md#3-an-arbitrary-additional-set) give operator norm $o_W(1)$ for each. The reversed mixed term is the transpose. This proves (2).

The improvement from a half-level diagonal to $5/11$ in (1) is relevant to [the retained higher moments](MOMENT_FLOORS.md). In particular it applies to all powers of the cross multiplier of any **fixed** degree. The proof makes no uniform claim as the degree tends to infinity.
