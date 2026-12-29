# Absolute truncation of the odd composite weights

The [odd composite formula](ODD_CROSS.md) is signed. This note bounds truncation errors in absolute value, including at a single nonzero displacement. For the negative tail we use both within-band squares. There is no loss proportional to the maximum size of the cross multiplier.

## 1. Result

Use $Y=\log X$, $I=[X,2X)$ and $O_i=O_{\chi_i}$ from [the two weights](ODD_FACTORS.md). For an integer $r\ge3$ and $0<\eta<1/3$ retain only
$$
           O_i^{r,\eta}=O_i\mathbf1_{\omega(n)\le r,\ P^-(n)>n^\eta}.
$$
Write $A_i=|O_i|$, $D_i=|O_i-O_i^{r,\eta}|$ and fix $M>1$, $0<q<1$. Set
$$
                 \epsilon=M^{-r}+\eta^q,\qquad
                 \mathcal R(h)=|h|/\varphi(|h|)\quad(h\ne0).
$$
For $J=A_i$ use $d(J)=1$ and for $J=D_i$ use $d(J)=\epsilon$. The same conventions apply to $K$ chosen from the two families. Uniformly in $r,\eta$ and $0<|h|\le X^{2/3}$ we have
$$
 \boxed{\begin{aligned}
           \frac1X\sum_n J(n)K(n+h)&\ll d(J)d(K)\mathcal R(h),\\
           \frac1{XY}\sum_n J(n)^2&\ll d(J)^2 .
 \end{aligned}}                                                       \tag{1}
$$
The constants may depend on $M,q$ and the smooth functions. In particular at any one nonzero shift the effect on the composite product count $m_{ij}(h)$ is $O(\epsilon\mathcal R(h))$.

Write $P_{r,\eta}$ for the average of $m_{12}$ over $\mathcal D$ with the retained weights, and $N_{r,\eta},E_{r,\eta}$ for the [tail and energy](ODD_CROSS.md#1-statements) with the same replacement. For each admissible sequence of nonzero shift sets, these conclusions hold **uniformly** in the truncation:
$$
 \boxed{\displaystyle
    |P_{r,\eta}-P|+|N_{r,\eta}-N_5|+|E_{r,\eta}-E_X|
                           \ll \epsilon+o(1).}                       \tag{2}
$$
The same statement holds for the tail without its upper cap. For example with $\eta=e^{-r^2}$ the upper limit of the error in (2) as $X$ grows decays faster than any fixed exponential in $r$. This is an asymptotic statement with constants depending on the exponential rate.

## 2. A multiplicative envelope

Use the angular frequency convention and let $u_p=\log p/Y$,
$$
              h_s(p)=\min(2,|s|u_p).
$$
For fixed $B\ge1$, $0<\sigma\le1$ write
$$
           J_s(n;B,\sigma)=B^{\omega(n)}\prod_{p\mid n} h_s(p)^\sigma .
$$
For each of these functions the prime-power values are equal to the prime value and bounded in terms of $B$. Moreover
$$
     \sum_{p\le2X}J_s(p;B,\sigma)/p
                         \ll_{B,\sigma} 1+\log(1+|s|).               \tag{3}
$$
Indeed up to $Z=X^{1/(1+|s|)}$ use $|s|^\sigma Y^{-\sigma}$ times the sum of $(\log p)^\sigma/p$, bounded by $O_\sigma((\log Z)^\sigma)$ by partial summation. Above $Z$ use Mertens, including when $Z<2$.

The [multiplicative upper bound](PRIME_DIAGONAL.md#1-multiplicative-upper-bound) works for any fixed cap in place of four, with a corresponding constant multiplying the prime sums in its exponent. This follows from the same proof using the cap at a common root. At a single position the same upper theorem with polynomial $n$ gives $O(X/Y)$ times the exponential of the prime sum. Higher powers in the local sum have total bounded effect since their values are bounded and the linear polynomial has a single root. Thus for any two such envelopes with fixed parameters,
$$
 \begin{aligned}
     \sum_{n,n+h\in I} J_s(n)J'_t(n+h)
           &\ll X\mathcal R(h)Y^{-2}(1+|s|+|t|)^C,\\
     \sum_{n\in I} J_s(n)^2
           &\ll XY^{-1}(1+|s|)^C.
 \end{aligned}                                                       \tag{4}
$$
For the square use (3) or $J_s(p)^2\le 2B J_s(p)$. Constants may depend on all fixed parameters. The uniformity of the multiplicative upper theorem in these functions follows from the bound by a fixed constant to the power $\omega(n)$ at each position.

On the squarefree support use Fourier inversion for a compactly supported smooth extension of $\Phi_{\chi_i}$ from $[0,1]$. The divisor product at frequency $s$ has absolute value at most $\prod_{p\mid n}h_s(p)$ since $\log n\ge Y$. The Fourier coefficient in the integral is rapidly decreasing. For $\omega(n)>r$ insert $M^{\omega(n)-r}$ into the bound. For the least-prime restriction use
$$
  \mathbf1_{P^-(n)\le n^\eta}\prod_{p\mid n}h_s(p)
      \le \big(2\eta(1+|s|)\big)^q
                         J_s(n;2,1-q).
$$
In fact extract the $q$-th power of the factor at the smallest prime and bound the remaining $q$-th powers by $2$ each. Consequently $J(n)/Y$ in (1) is bounded by $d(J)$ times integrals of a finite list of envelopes against rapidly decreasing weights. Integrate (4), using the triangle inequality in the single-position square norm. This proves (1).

## 3. The spectral estimates

The mean of $\mathcal R(h)$ on the cross differences is bounded by [the order sum](SHIFT_RMS.md#1-individual-shifts). Thus (1) gives an $O(\epsilon)$ error there. Together with [the comparison of the original counts](ODD_CROSS.md#1-statements), this proves the first part of (2).

Write $u$ for either full or truncated weight or for their signed difference, with $d=1$ for the first two and $d=\epsilon$ for the last. For $d\nu_u=|\widehat u|^2d\xi/(XY)$ we claim
$$
                   \int (1+|t|)\,d\nu_u\ll d^2 .                    \tag{5}
$$
Use the normalized phase averages $a_A,a_B$ of the two bands. We have $|t|\le Y(|a_A|^2+|a_B|^2)/2$. For the band $J=A$ or $B$ expand $Y|a_J|^2$. The diagonal costs $O(Y d^2/|J|)=O(d^2)$ by (1). At distinct positions the contribution in absolute value is bounded by a constant times
$$
        \frac{d^2}{|J|^2}\sum_{\substack{i,j\in J\\i\ne j}}
                                    \mathcal R(2^i-2^j)\ll d^2
$$
by the same order sum with the diagonal omitted. This proves (5). Cauchy–Schwarz with weight $|t|$ on the cross terms, at least one of which involves a difference vector in each term of the change, bounds the effect on either negative tail by $O(\epsilon)$.

Finally, the Gram matrix of the translates of $u$ on $S_X$ has operator norm $O(d^2)$. This holds by (1), the row sum bound, $\mathcal R(h)\ll1+\log Y$, and $|S_X|=o(Y/(1+\log Y))$. For the bounded clipped multiplier the array norm of the change is $O(\epsilon)$ by the Gram bound and the unshifted norm at the other end. Both arrays have bounded norm, so the change of energy is also $O(\epsilon)$. This proves (2) by the [two-composite comparison](ODD_CROSS.md).

In particular
$$
 \begin{aligned}
     \liminf_X P &= \lim_{r\to\infty}\liminf_X P_{r,e^{-r^2}},\\
     \limsup_X (N_5-0.400274 E_X)
         &=\lim_{r\to\infty}\limsup_X
               (N_{r,e^{-r^2}}-0.400274 E_{r,e^{-r^2}}).
 \end{aligned}
$$
The limits on the right remove one truncation at a time. Each inner test uses only finitely many odd factor counts and can be written with three nontrivial grouped factors per position by [the merging argument](ODD_FACTORS.md#2-signs-and-sizes). These identities give no sign for the remaining correlations. [Lean](OddFactorChecks.lean) verifies finite identities and inequalities and [a rational script](check_odd_factors.py) checks the complement, sign, support and overlap calculations.
