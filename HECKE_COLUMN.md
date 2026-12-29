# A fourth-moment estimate for a spectral column

The application is to the sum of [Kloosterman fractions with two varying frequencies](GROUPED_FREQUENCIES.md). The Fourier index on one side of Kuznetsov has a potentially large multiplier $H$. We put this multiplier into a separate fourth moment, keeping the part of the remaining index supported on level primes in the Fourier coefficient. This costs a weight on the coefficient norm. In the application an elementary count pays for that weight.

## 1. Statement

Use trivial character, level $s\asymp S$ and cusp infinity with the identity scaling matrix. A dyadic interval is denoted by $\sim$. Write
$$
      d_s(u)=\prod_{p\mid s}p^{v_p(u)}
$$
for the largest divisor of $u$ supported on primes dividing $s$. This can be larger than $(u,s)$. The notation $\lesssim$ allows a factor $O_\epsilon(X^\epsilon)$ for every fixed $\epsilon>0$, with all arithmetic parameters bounded by fixed powers of $X$.

For a form $f$ use the normalized Fourier coefficients $\rho_f(n)$ and positive spectral measures in [Pascadi, Lemmas G and H](https://arxiv.org/pdf/2404.04239#page=17). Work on any one of the holomorphic, Maass, or continuous spectra, up to height or weight $V\ge1$. Write $\sum^\dagger$ for the corresponding sum or integral with its spectral weights. For the exceptional spectrum let $\theta_f=\sqrt{1/4-\lambda_f}$ where $\lambda_f$ is the Laplace eigenvalue. Put $\theta_f=0$ otherwise and $\theta=7/64$, so $\theta_f\le\theta$. This is the convention with transform cost $Z^{2\theta_f}$ at argument of size $1/Z$.

Suppose $U\ge1/2$, $Z\ge1$, $H$ is a positive integer with $(H,s)=1$, and $a_u$ are arbitrary complex numbers on $u\sim U$. Then
$$
 \boxed{\begin{aligned}
  \sum_f^\dagger Z^{2\theta_f}
          \left|\sum_{u\sim U}a_u\rho_f(Hu)\right|^2
    \ \lesssim\ & V^2
        \left(1+\frac{U^2}S\right)^{1/2}
        \left(1+\frac HS\right)^{1/2}
        \left(1+\frac{ZH}S\right)^{2\theta}
                       \sum_{u\sim U}|a_u|^2 d_s(u)^{1/2}.
 \end{aligned}}                                                       \tag{1}
$$
One may take $V=1$ on the exceptional spectrum. The regular estimates below have polynomially uniform dependence on $V$, allowing an arbitrarily small additional power of $V$ if needed.

## 2. Spectral conventions and input

For holomorphic forms of weight $k$ use $n^{-(k-1)/2}\psi_f(n)$ and spectral weight $(k-1)!/(4\pi)^{k-1}$. For Maass cusp forms use the coefficient of $\sqrt y K_{i\kappa_f}(2\pi n y)$ in the Fourier expansion, with weight $1/\cosh(\pi\kappa_f)$. For Eisenstein series at parameter $1/2+it$ use $n^{it}\varphi_{\mathfrak a\infty}(n;1/2+it)$ and integrate in $t$, with a sum over the incoming cusps $\mathfrak a$. We allow fixed absolute normalization factors. See [Pascadi, §§3.3–3.4](https://arxiv.org/pdf/2404.04239#page=14).

Here are the two spectral estimates used at one level, in the same conventions. For $n\ge1$,
$$
 \sum_f^\dagger W^{2\theta_f}|\rho_f(n)|^2
       \lesssim V^2\left(1+\frac{\sqrt{(n,s)n}}S\right),
 \qquad 1\le W\ll\max\left(1,\frac{S^2}{(n,s)n}\right).              \tag{2}
$$
For a column of length $B\gg1$,
$$
 \sum_f^\dagger\left|\sum_{b\sim B}c_b\rho_f(b)\right|^2
       \lesssim V^2(1+B/S)\sum_b |c_b|^2.                            \tag{3}
$$
These are [Lemmas G and H](https://arxiv.org/pdf/2404.04239#page=17), including (3.28) for the exceptional spectrum. See also [the density estimate, Lemma 2.9](https://arxiv.org/pdf/2611.34917#page=11). We only need the unweighted version of (3).

At primes outside the level we may use orthonormal simultaneous eigenbases for the normalized Hecke operators. Write $L_f(v)$ for their real eigenvalues at $(v,s)=1$. The identities used below are
$$
 \rho_f(dv)=\rho_f(d)L_f(v)\quad((d,v)=1),\qquad
 L_f(v)L_f(w)=\sum_{b\mid(v,w)}L_f(vw/b^2) \quad ((vw,s)=1).          \tag{4}
$$
In the first identity $(v,s)=1$ is also understood. No division by the first Fourier coefficient is required. In particular this applies to oldforms. For clarity, the normalized action at $p\nmid s$ on the coefficient of index $n$ gives $\rho_f(pn)+\mathbf1_{p\mid n}\rho_f(n/p)$. For weight zero this follows by inserting the Fourier expansion into $p^{-1/2}(f(pz)+\sum_{j\bmod p}f((z+j)/p))$. The holomorphic normalization above yields the same recurrence. For the cuspidal spectra these operators are commuting and self-adjoint by the double-coset formula, since the adjugate gives the same double coset at an unramified prime and the character is trivial. The prime recurrence gives (4).

We explain why the continuous part permits the same calculation. Index the cusps by fractions $a/c$, $c\mid s$, with numerator class modulo $(c,s/c)$. In the incoming constant terms of the Eisenstein series the normalized operator at $p\nmid s$ acts at $1/2+it$ by the sum of a permutation with factor $p^{-it}$ and its inverse with factor $p^{it}$. To check this, among the columns $(pa,c)$ and $(a+jc,pc)$ for $0\le j<p$, exactly one has a common factor $p$. On normalizing the columns to be primitive the widths stay unchanged. The primitive images without division have height ratio $1/p$ and numerator class $pa$ at denominator $c$. The divided image has ratio $p$ and class $p^{-1}a$. Indeed a primitive column with lower entry $pc$ reduces to denominator $c$ with its numerator multiplied by $p$ modulo $(c,s/c)$, by the lower row of a matrix in $\Gamma_0(s)$ and the determinant-one condition. The height ratios follow by scaling the first column and using determinant $p$. Thus these permutations commute and the matrices are Hermitian. The action is determined by incoming terms, first for real spectral parameter above 1 by the absolutely convergent Eisenstein series (the difference with zero incoming terms would be square integrable with negative eigenvalue), then by meromorphic continuation. Unitary change of the incoming basis preserves the coefficient square sums. Substitution of the Fourier expansion gives the same prime recurrence, hence (4), at almost every $t$.

## 3. Separating the multiplier

Split $u=dv$ with $d=d_s(u)$. There are $X^{o(1)}$ possible $d$, since for any fixed $\epsilon>0$ their number is
$$
        \ll (2U)^\epsilon\prod_{p\mid s}(1-p^{-\epsilon})^{-1}
                       \ll_\epsilon (2U)^\epsilon X^{o(1)}
$$
since $s$ has $O(\log X/\log\log X)$ distinct prime factors. Here and below an arbitrarily small exponent may be used in this counting argument. Invert the second identity of (4) to obtain
$$
      L_f(Hv)=\sum_{e\mid(H,v)}\mu(e)L_f(H/e)L_f(v/e).
$$
For fixed $d$ and $e\mid H$, put $J=H/e$, $L=U/(de)$ and
$$
    P_f=\sum_{w\sim L,\ (w,s)=1} a_{dew}L_f(w).
$$
Thus a remaining column, up to $\mu(e)$, is $\rho_f(d)L_f(J)P_f$. It suffices to treat one nonempty column since there are only $X^{o(1)}$ such choices. By Cauchy–Schwarz the contribution of this column to the left side of (1) is bounded by the geometric mean of
$$
    \sum_f^\dagger Z^{4\theta_f}|\rho_f(d)L_f(J)^2|^2
        \quad\text{and}\quad
    \sum_f^\dagger|\rho_f(d)P_f^2|^2 .                               \tag{5}
$$

By (4) the first expression involves the coefficients at $n=d(J/b)^2$, $b\mid J$. Then $(n,s)n\le d^2 H^2$ since $(H,s)=1$. Use (2) with $W=\min(Z^2,\max(1,S^2/(dH)^2))$ and pay for the remaining power by $\theta_f\le\theta$. Its square root is at most
$$
              \lesssim V(1+dH/S)^{1/2}
                  \max(1,Z\min(1,dH/S))^{2\theta}.                  \tag{6}
$$
This is
$$
              \lesssim V d^{1/2}(1+H/S)^{1/2}(1+ZH/S)^{2\theta}.
$$
For $dH\le S$ use $2\theta<1/2$. For $dH>S$ and $H<S$ put $x=H/S$. Then $x^{1/2}Z^{2\theta}\le (Zx)^{2\theta}$ since $x<1$. For $H\ge S$ the estimate is immediate. When $Z=1$ one can omit $(1+ZH/S)^{2\theta}$ in (1) altogether, directly from (6).

For the other expression of (5), write $b_w=a_{dew}$ with the same support. By (4),
$$
      \rho_f(d)P_f^2=\sum_{q\ge1}\sum_{l\ge1} b'_q(l)\rho_f(dl),
       \qquad b'_q(l)=\sum_{v w=l} b_{qv} b_{qw}.
$$
The length in $l$ is $O((L/q)^2)$, and
$$
              \sum_l |b'_q(l)|^2\lesssim
                            \left(\sum_v|b_{qv}|^2\right)^2
$$
by Cauchy–Schwarz on the divisor pairs. Apply (3) for each $q$, inserting zeros at the unused indices and splitting into a bounded number of dyadic intervals on the support. By the triangle inequality, the square root of the second expression is
$$
   \lesssim V(1+dL^2/S)^{1/2}\sum_{q,v}|b_{qv}|^2
   \lesssim V(1+U^2/S)^{1/2}\sum_w|a_{dew}|^2.
$$
Here the sum over $q$ costs just a divisor bound on each $w$. Multiplying by (6) in its simplified form, then summing over $e,d$ with the indicated small losses, proves (1).

The estimate will be used on coefficients counting the solutions of $k_1m_2-k_2m_1=u$ at level $s=m_1m_2$. The [weighted count](GROUPED_FREQUENCIES.md#2-the-determinant-count) keeps the full $d_s(u)$ in (1).
