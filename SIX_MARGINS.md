# Using the entire extra divisor interval in the prime comparison

The [mixed limit law](MIXED_LAW.md) allows a comparison of mass arbitrarily close to $6/11$. Its use here does not require the distribution of primes in all individual progressions to that level. It uses a signed average in the dyadic shifts. In particular the new input is stronger than knowing the overlap of two vectors only at shift zero.

## 1. Two margins for actual primes

Take the [original fixed split](README.md#the-question) and [negative tail and energy](CLIPPING.md#1-notation). Write $N_5^*$ for the tail without the upper cutoff on $-u$. Use $R_{5,X}$ from [the deletion of all differences of powers](WINDOW_TAIL.md#3-removing-the-dyadic-differences), with the same correction function and parameter 4096. No prime-pair counts at any nonzero difference of two of the original powers enter $R_{5,X}$.

For every admissible sequence of nonzero shift sets, we obtain
$$
 \boxed{\begin{aligned}
   \liminf_X\left(P+N_5-0.44 E_X-0.085184 E_X^2\right)
                                            &>0.1472557053,\\
   \limsup_X\left(N_5^*-R_{5,X}\right)&<0.0312452623 .
 \end{aligned}}                                                       \tag{1}
$$
One can replace the polynomial subtracted in the first line by
$$
     L-\sqrt{(L^2-E_X)_+},\qquad L=25/22 .
$$
In particular $\limsup E_X\le L^2$. The lower bound is also valid for $N_5^*$ without the argument about far negative phases.

There are three consequences for the remaining estimates. All the upper estimates in the left column are **open**.

| Sufficient estimate | Consequence |
| --- | --- |
| $\limsup(N_5-0.400274 E_X)\le0.0340367$ | $\liminf P>0.1132190053$ |
| $\limsup(R_{5,X}-0.400274 E_X)\le0.0027914377$ | $\limsup(N_5^*-0.400274 E_X)<0.0340367$ and hence the first consequence |
| $\limsup(R_{5,X}-0.44 E_X-0.085184 E_X^2)\le0.1160104430$ | $\liminf P>0$ |

All three follow by subtraction, using $N_5\le N_5^*$ and $E_X\ge0$. In the last two rows one can use the [energy after deleting all nonzero dyadic differences](RESIDUAL.md#5-deleting-within-band-data-from-the-shift-energy) since it differs from $E_X$ by $o(1)$. The much larger allowance in the last row is for the fixed split alone. It does not give the upper bound in the first row.

## 2. The comparison

Write $a=Y\mathbf1_{I\cap\mathbb P}$ and $\nu_v=|\widehat v|^2d\xi/(XY)$, with $Y=\log X$. Take any fixed $0<c<6/11$ and
$$
  Z=\mathbf1_I(L_{X^c}-L_{\exp(Y^{1/3})}),\qquad
  g=a-Z,\qquad \rho_c=1-c .
$$
Here $L_D$ is the logarithmic divisor weight in [the mixed law](MIXED_LAW.md#1-mixed-limit-law). Put $t=Yu$, $s=Y(|a_{\rm low}|^2+|a_{\rm high}|^2)/2$ for the two normalized phase averages in [Clipping](CLIPPING.md#1-notation), and put $b=2\log 2$. We have $P=\tfrac12\int t\,d\nu_a$ and $N_5^*=\tfrac12\int(-t-5)_+d\nu_a$.

The mixed law (3) implies, for every continuous polynomially bounded $H$,
$$
        \int H(t,s)\,d(\nu_a-\nu_g)\to
                     c\,\mathbb E H(b(V-U),b(V+U)),                  \tag{2}
$$
where $V,U$ are independent exponentials of mean one. In fact these are the squared moduli of the sum and difference of the two Gaussian coordinates divided by $\sqrt2$ before squaring. The coefficients expressing $t,s$ as polynomials in the band sums tend to their indicated values. The translated coefficients of the left side have squared sum $o(1)$ over $S_X$. Also $\nu_g$ has mass tending to $\rho_c$ and $\widehat Z=o(X)$ on the fixed rational arcs. The latter gives
$$
               \liminf \tfrac12\int(t-5)_+d\nu_g\ge\beta_W
                            >1.278488746030                         \tag{3}
$$
by [the rational-arc calculation](RESIDUAL.md#2-half-of-the-gaussian-law) and [the finite period computation](CELL_PERIOD.md) at $W=\prod_{p\le50000}p$.

## 3. Extracting the nonzero coefficients

Write $f=[t]_5$, $y=5+f$, $z_X=\tfrac12\int y\,d\nu_g$ and $n_0=b\exp(-5/b)/4$. The identity $t+(-t-5)_+=f+(t-5)_+$ gives
$$
           \liminf(P+N_5^*-z_X)\ge \beta_W-5\rho_c/2+c n_0 .          \tag{4}
$$
Here the Gaussian mean of $f$ is zero and the Gaussian mean of $(t-5)_+/2$ is $n_0$, by the Laplace law.

Take any trigonometric polynomial $Q=\sum_{h\in S_X} b_h e(h\xi)$ with $\sum|b_h|^2\le1$. By [the Gram estimate (2)](MIXED_LAW.md#1-mixed-limit-law), including the column at zero,
$$
              \int|Q|^2d\nu_g\le\rho_c+o(1),\qquad
              \int Q\,d\nu_g=o(1)
$$
uniformly in $Q$. The coordinates for $f$ over the nonzero shifts can be calculated on $\nu_g$ in place of $\nu_a$ at cost $o(1)$ in array norm, by (2) and its translated version. Center $y$ by its mean for the probability measure $\nu_g/\nu_g(\mathbb T)$. Duality, Cauchy–Schwarz and $y^2\le10y$ give
$$
       4E_X\le \rho_c\int y^2d\nu_g-4z_X^2+o(1)
                 \le20\rho_c z_X-4z_X^2+o(1).                       \tag{5}
$$
For a limit $e$ of the bounded sequence $E_X$ this gives $e\le (5\rho_c/2)^2$. Along the same subsequence (4) and (5) imply
$$
     \liminf(P+N_5^*)\ge
         \beta_W+c n_0-\sqrt{(5\rho_c/2)^2-e}.
$$
Now take $c\uparrow6/11$ in this inequality, **after** the limit in $X$. Neither the left side nor $e$ depends on $c$. Set $\rho=5/11$, so $L=5\rho/2=25/22$. We get $0\le e\le L^2$. If $z=L-\sqrt{L^2-e}$ then $e=5\rho z-z^2$, whence
$$
            z=0.44(e+z^2)\ge 0.44 e+0.085184 e^2.
$$
The [far negative estimate](FAR_PHASE.md) gives $N_5^*-N_5=o(1)$. Thus the first lower bound in (1) follows from
$$
             \beta_W-25/22+(6/11)n_0>0.1472557053.
$$

## 4. Upper comparison on the retained data

Write $A=\exp(-5/b)/2$ and $M=A(5/b+3/2)\cdot4096/4095$. Let $C(t,s)$ be the nonnegative function in [the definition of $R_{5,X}$](WINDOW_TAIL.md#3-removing-the-dyadic-differences). Its mean under the joint law in (2) without the factor $c$ is $bM$. Taking the same deletion identity as there gives
$$
      N_5^*+\tfrac12\int C(t,s)d\nu_a
                    =R_{5,X}+b(A+M)/2+o(1).
$$
The correction is continuous and bounded on $s\ge |t|$. By (2) and positivity of $\nu_g$ the correction integral with its half factor has lower limit at least $cbM/2$. Again take $c\uparrow6/11$ after the upper limit in $X$. This yields
$$
 \limsup(N_5^*-R_{5,X})
       \le n_0\left(1+\frac5{11}(5/b+3/2)\frac{4096}{4095}\right)
       <0.0312452623 .
$$
The [rational script](check_sifted.py) checks the rounding for both margins with upper and lower Taylor sums. [Lean](SiftedChecks.lean) verifies finite steps including the congruences, product comparison, variance inequality and implications. The class estimates, restriction lemma and analytic limits are written proofs.
