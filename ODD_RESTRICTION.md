# A smooth central divisor weight on squarefree integers

We prove the estimates needed for [the odd composite construction](ODD_FACTORS.md). In particular, placing the cutoff at a power of the **integer being tested** and imposing squarefreeness must both be compatible with cancellation at distinct shifts.

## 1. Estimates

Use $I=[X,2X)$, $Y=\log X$, $a=Y\mathbf1_{I\cap\mathbb P}$ and the real weights $H_\chi$ in [identity (2)](ODD_FACTORS.md#1-definition). Write $\langle u,v\rangle=\sum_n u(n)\overline{v(n)}/(XY)$ and $v_h(n)=v(n+h)$. For fixed admissible densities $\chi,\psi$ and $K(\chi,\psi)=\int\chi\psi$ we have
$$
 \boxed{\begin{aligned}
     \langle a,H_\chi\rangle &\to1,\qquad
     \langle H_\chi,H_\psi\rangle\to K(\chi,\psi),\\
     \langle H_\chi,(H_\psi)_h\rangle&\ll_A Y^{-A}
                     \quad(0<|h|\le X^{6/11})
 \end{aligned}}                                                       \tag{1}
$$
for every fixed $A>0$. For any fixed $B>0$, take any set $\mathcal H$ of at most $Y^B$ distinct nonzero shifts $|h|\le X^{6/11}$. With $\mathcal R(h)=|h|/\varphi(|h|)$ and arbitrary complex weights $v_p$,
$$
 \boxed{\displaystyle
   \sum_{h\in\mathcal H}\frac1{\mathcal R(h)}
       \left|\frac{Y}{2X}\sum_{p\in I\cap\mathbb P}
                      v_p H_\chi(p+h)\right|^2
            \ll_{\chi,B}Y\left(\frac YX\sum_{p\in I\cap\mathbb P}|v_p|^2\right).
       }                                                            \tag{2}
$$
All the weights on integers are zero outside $I$. The support of the densities is fixed as in [the construction](ODD_FACTORS.md#1-definition). A constant multiple in the shift range is harmless.

## 2. Representing the moving cutoff

Put $\lambda(n)=\log_X n$ and first omit the odd squarefree condition. Denote this version of $H_\chi$ by $H_\chi^0$. For $\lambda=\lambda(n)$ set $b_\lambda(c)=\lambda^{-2}\Phi_\chi''(c/\lambda)$. On $I$ we have
$$
  H_\chi^0(n)=\int b_{\lambda(n)}(c)L_{X^c}(n)\,dc
            =\int b_{\lambda(n)}(c)U_c(n)\,dc,                       \tag{3}
$$
where $L_z(n)=\sum_{d\mid n}\mu(d)(\log(z/d))_+$ and $U_c=L_{X^c}-L_{X^{1/4}}$. This is twice integrating the second derivative against the linear ramp in $c$, and $\int b_\lambda=0$. For large $X$ all integrals may be restricted to a fixed $[1/4,c_0]$ with $c_0<6/11$ since $\lambda=1+O(1/Y)$. The functions and their first $\lambda$ derivatives are uniformly bounded.

For the diagonal, replacing $b_{\lambda(n)}$ by $b_1$ costs $O_\chi(1/Y)$ in norm by the integral triangle inequality and [Graham's estimate](WINDOW.md#3-orthogonality-at-zero). That estimate gives the limiting unmasked inner product as
$$
      \iint b_1(c)b'_1(d)\min(c,d)\,dc\,dd
        =\int_0^1\chi(t)\psi(t)\,dt ,
$$
where $b'_1$ denotes the coefficient for the second density $\psi$. Indeed $\int_t^1 b_1(c)dc=\chi(t)$. The omitted integers with a small prime factor have arbitrarily small limiting squared mass as the exponent of the small factor cutoff decreases to zero. This follows for the fixed smooth function $\Phi_\chi$ on the divisor coordinate by [the one-position Fourier argument](RESIDUE_LAW.md#3-equal-positions), smoothly cut off outside $[0,2]$ without changing values there. Thus even integers cost $o(1)$ in squared mass. Of the remaining integers with a repeated factor above $X^\eta$, for fixed small $\eta>0$, there are $O(X^{1-\eta}+\sqrt X)$ by summing over square divisors. Their mass is negligible by the divisor bound. This proves the second diagonal formula, and the first follows directly from the value on primes.

## 3. Distinct positions with masks

Let $\mathcal V_\chi(n)=\int b_{\lambda(n)}(c)V_c(n)\,dc$ on $I$, using [the exact projection away from small denominators](PROGRESSIONS.md#2-removing-low-denominators-exactly). By (3) and the pointwise estimate there,
$$
                  |H_\chi^0(n)-\mathcal V_\chi(n)|
                             \ll_{A,\chi} Y^{-A}\tau(n).             \tag{4}
$$
At distinct positions the two $\mathcal V$ weights have a power saving on every class of a sufficiently small modulus,
$$
    \sum_{\substack{n\in J\\n\equiv r\bmod q}}
       \mathcal V_\chi(n)\mathcal V_\psi(n+h)
                                      \ll X^{1-\delta}               \tag{5}
$$
for $q\le X^\eta$, with some $\eta,\delta>0$, whenever $J,J+h\subset I$ and $h$ is as in (1). Use [the progression estimate (4)](PROGRESSIONS.md#3-distinct-positions) inside the two integrals. Partial summation in the interval variable costs a bounded factor since the functions $b_{\lambda(n)}(c)$ and $b'_{\lambda(n+h)}(d)$ have uniformly bounded total variation there.

For this use the modulus can have square factors. In [the proof on a progression](PROGRESSIONS.md#1-a-small-extra-modulus) take $d_0,e_0$ dividing $\operatorname{rad}(q)$ and impose their divisibility on the prescribed classes. All remaining divisors are coprime to $q$. The CRT, completion along an invertible progression, and splitting into residue classes use the full modulus and hold identically. In the complete-period calculation each squarefree Ramanujan denominator has its part on primes of $q$ dividing $\operatorname{rad}(q)$. The other part is coprime to the full modulus. The same tail bound with $q$ as the upper bound for the removed part follows. This proves (5) also in this case.

For a small fixed $\epsilon>0$ use
$$
       D(n)=\mathbf1_{n\ {\rm odd}}
              \sum_{s\le X^\epsilon,\ s^2\mid n}\mu(s).
$$
This equals the odd squarefree indicator except on $O(X^{1-\epsilon}+\sqrt X)$ integers in $I$, at which its absolute value is at most $\tau(n)$. The weights $\mathcal V_\chi,H_\chi^0$ are $X^{o(1)}$ pointwise by (4) and the divisor bound. We may therefore use $D\mathcal V_\chi$ in place of $H_\chi$ with an error saving every power of $Y$ in any fixed moment normalized by $1/X$. Here and below use the elementary bound for fixed integer powers of $\tau$, by domination by a fixed higher divisor function.

Expand two copies of $D$. They require at most $X^{2\epsilon}$ congruence systems, each either empty or a class of modulus at most $2X^{4\epsilon}$. Take $6\epsilon<\eta$ and $4\epsilon<\delta/2$, with strict slack. Then (5) proves the off-diagonal estimate in (1) with ample room.

## 4. Restricting to prime inputs

As in [the proof of the restriction estimate](PRIME_RESTRICTION.md#2-proof), insert the square of a smooth divisor weight $W_\phi$ supported in divisor exponents below $\epsilon$, with $\phi(0)=1$. Take the norm of the map with columns $H_\chi(n+h)$ on primes $n\in I$ in squared normalization $1/X$. On replacing the columns by $(D\mathcal V_\chi)(n+h)$ the cost in operator norm is smaller than every fixed power of $Y^{-1}$ since there are at most $Y^B$ columns.

After the majorization by $W_\phi^2$, a pair of distinct columns now gives at most $X^{4\epsilon}$ systems of congruences of modulus at most $2X^{6\epsilon}$, using the two divisors at $n$ in addition to the two square divisors and parity. Hence (5) gives a power saving on every off-diagonal entry. All replacements on the diagonal retain negligible error by (4), the bound on the exceptional square divisors, the divisor moment estimates and Hölder. There we use the original $H_\chi$, drop its squarefree and parity indicators and apply (3) with [the uniform square estimate (1)](PRIME_DIAGONAL.md). The bounded varying coefficients pass through by the norm triangle inequality and their uniform suprema. The diagonal cost is $O_\chi(\mathcal R(h))$.

This proves the primal estimate with right side $O_{\chi,B}(\sum_h\mathcal R(h)|b_h|^2)$ for column coefficients $b_h$. Duality gives (2). No asymptotic formula is assumed for a prime paired with a single shifted integer of prescribed factorization.
