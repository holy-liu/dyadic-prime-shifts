# A restriction estimate on the primes for sparse families of translates

We obtain a quantitative improvement of [the mixed mean square](TRUNCATED_LAW.md#3-a-mean-square-with-an-actual-prime). For arbitrary sets of shifts of size polynomial in $\log X$, the sum of the squares, divided termwise by a local factor, is $O(\log X)$ instead of $O((\log X)^2)$. There is also an operator estimate on sets of small power size. The prime vector may have arbitrary complex coefficients.

## 1. Two inequalities

Let $X$ be an integer tending to infinity, $I=[X,2X)$ and $Y=\log X$. Take $1/4<c_0<6/11$, and let $\mathcal H$ be any set of distinct integers $0<|h|\le X^{6/11}$. Alternatively take $1/4<c_0<13/24$ and $0<|h|\le X^{2/3}$. Write $\mathcal R(h)=|h|/\varphi(|h|)$. **For each shift separately** choose $c_h\in[1/4,c_0]$. With $L_z(n)=\sum_{d\mid n}\mu(d)(\log(z/d))_+$ take
$$
       U_c=L_{X^c}-L_{X^{1/4}},\qquad V_c=
       U_c-\sum_{q\le X^{1/8}} b(q,c)c_q
$$
as in [the projection onto large denominators](PROGRESSIONS.md#2-removing-low-denominators-exactly). In the expressions below the weights are extended by zero outside $I$.

There is a $\delta_0>0$ depending on $c_0$ such that for $|\mathcal H|\le X^{\delta_0}$,
$$
 \boxed{\displaystyle
    \frac1X\sum_{p\in I\cap\mathbb P}
       \left|\sum_{h\in\mathcal H} b_h V_{c_h}(p+h)\right|^2
             \ll_{c_0}\sum_{h\in\mathcal H}\mathcal R(h)|b_h|^2 .}   \tag{1}
$$
For every fixed $B>0$ the same bound holds with $U$ in place of $V$ for $|\mathcal H|\le Y^B$, with a constant allowed to depend also on $B$. Equivalently, for complex coefficients $v_p$ on the primes in $I$, the dual estimate for $U$ is
$$
 \boxed{\displaystyle
   \sum_{h\in\mathcal H}
    \frac1{\mathcal R(h)}
       \left|\frac Y{2X}\sum_{p\in I\cap\mathbb P}
                         v_p U_{c_h}(p+h)\right|^2
     \ll_{c_0,B}Y\left(\frac YX\sum_{p\in I\cap\mathbb P}|v_p|^2\right).} \tag{2}
$$
With $V$ in place of $U$ this holds for $|\mathcal H|\le X^{\delta_0}$, with constant depending on $c_0$. The coefficients $v_p$ may be chosen from the data, but the same vector must be used for all shifts. One can take a supremum over $c_h$ **inside** the sum of squares in (2).

## 2. Proof

Let $\eta,\delta$ be the constants of [the off-diagonal estimate (4)](PROGRESSIONS.md#3-distinct-positions). Fix $\epsilon>0$ so small that $2\epsilon<\min(\eta,\delta/2)$ and $\epsilon<1$. Use a real smooth function $\phi$ supported on $(-\epsilon,\epsilon)$ with $\phi(0)=1$, and put $W_\phi(n)=\sum_{d\mid n}\mu(d)\phi(\log_X d)$. For every prime $p\in I$ one has $W_\phi(p)=1$. Majorize the left side of (1) by
$$
      \frac1X\sum_{n\in I} W_\phi(n)^2
           \left|\sum_{h\in\mathcal H} b_h V_{c_h}(n+h)\right|^2 .
$$
In its expansion each diagonal coefficient is $O_\phi(\mathcal R(h))$ by [the two-position square estimate](PRIME_DIAGONAL.md). For $h\ne k$ the coefficient is $O_\phi(X^{-\delta+2\epsilon})$. Indeed expand $W_\phi(n)^2$ into at most $X^{2\epsilon}$ ordered pairs of divisors. Each requires a progression of squarefree modulus at most $X^{2\epsilon}$, and translating $n$ by $h$ gives the off-diagonal estimate at shift $k-h$ on the intersection of three intervals. We have $|k-h|\le2X^{6/11}$ in the first range and $|k-h|\le2X^{2/3}$ in the second. The sum of the off-diagonal terms in absolute value is at most
$$
      O_\phi\left(X^{-\delta/2}|\mathcal H|\sum_h |b_h|^2\right).
$$
This proves (1) with, for instance, $\delta_0=\delta/4$. The choice of $\phi$ is fixed in terms of the earlier constants.

For $|\mathcal H|\le Y^B$ the norm of the map in (1) for $U-V$ is $O_A(Y^{-A})$ for any fixed $A$, by [the pointwise comparison (3)](PROGRESSIONS.md#2-removing-low-denominators-exactly), Cauchy–Schwarz over $h$, and the second divisor moment. This proves the assertion for $U$. Taking the adjoint of the matrix with entries $U_{c_h}(p+h)/\sqrt{X\mathcal R(h)}$ and multiplying by $Y^2/(4X)$ in the squared estimate gives (2).

## 3. The prime and divisor count, separately at each displacement

For $h\ne0$ write $\mathfrak S(h)=B(h)$ for even $h$ and zero for odd $h$, where $B$ is the [even local product](LOW_ARCS.md#1-separating-two-ranges). Put
$$
  \lambda_X=\frac{Y}{X}\int_X^{2X}\frac{dx}{\log x},\qquad
  A_c(h)=\frac{Y}{2X}\sum_{\substack{p\in I\cap\mathbb P\\ p+h\in I}}
                                                   L_{X^c}(p+h).
$$
Using the actual number of primes instead of the integral in $\lambda_X$ changes the results by a negligible error. Define
$$
     e(h)=\sup_{1/4\le c\le c_0}|A_c(h)-\lambda_X\mathfrak S(h)|.
$$
For $|\mathcal H|\le Y^B$ one has
$$
    \boxed{\displaystyle
             \sum_{h\in\mathcal H}\frac{e(h)^2}{\mathcal R(h)}
                                      \ll_{c_0,B} Y .}              \tag{3}
$$
Take $v_p=1$ in (2). At the lower cutoff,
$$
            A_{1/4}(h)=\lambda_X\mathfrak S(h)+O_A(Y^{-A})
$$
uniformly. In fact the [short-cutoff calculation](MIXED_LAW.md#4-an-arithmetic-form-with-an-actual-prime) works unchanged with $X^{1/4}$ in place of $\exp(Y^{1/3})$, well inside maximal Bombieri–Vinogradov. The same Euler product gives $2\mathfrak S(h)$ with arbitrary logarithmic savings, and extending the integral from $I\cap(I-h)$ to $I$ costs $O(X^{-1/3}\mathcal R(h))$. Retaining $\lambda_X$ matters when many separate errors are squared. The bound (3) follows.

For any fixed $A>0$ and $Y^{-A}\le t\le 1$ it follows that
$$
    \#\{h:0<|h|\le H,\ e(h)>t\sqrt{\mathcal R(h)}\}
                             \ll_{c_0,A} Y/t^2,                     \tag{4}
$$
where $H=X^{6/11}$ or $X^{2/3}$ in the respective ranges. Otherwise take a subset of the exceptional shifts of size at most $Y^{2A+3}$ and apply (3). More precisely if the full count were larger than $\lfloor Y^{2A+3}\rfloor$, applying (3) at that size would contradict the lower bound for $t$. One can then apply (3) to the entire exceptional set. In particular only $O_{c_0,t}(Y)$ shifts in the **whole range** can have a fixed positive normalized error. This argument does not sum the small errors over a power-sized set.

The [application to cross differences](SHIFT_RMS.md) uses squares at individual shifts and allows absolute values before any averaging. These statements have an actual prime at one end and a divisor cutoff at the other. Replacing that cutoff by another prime is an open step.
