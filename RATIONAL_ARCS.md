# The negative tail on rational arcs for the true prime sum

For the original two bands the negative integral on a family of rational arcs can be evaluated up to the total prime spectral mass of that family. The nonzero clipped coefficients from these arcs have vanishing squared norm on every admissible set of shifts. The proof treats the full range of powers of two in the denominators.

## 1. Result and remaining estimate

Use [the original normalized prime sum](CLIPPING.md#1-notation). Write $d\omega=2\,d\mu_F/Y$, $t=Yu$, $b=2\log 2$. For a measurable set $E$ write $N_5(E)$ for the original tail restricted to $E$, retaining **both** cutoffs, and put

$$
 C_E(h)=\tfrac12\int_E e(h\xi)[t]_5\,d\omega,\quad
 \mathcal E(E)=\sum_{h\in S_X}|C_E(h)|^2,\quad
 N_D^*(E)=\tfrac12\int_E(-t-D)_+\,d\omega .
$$

Fix $0<\tau<5/6$. With distance on the circle let

$$
 \mathfrak M=\bigcup_{q\le X^{\tau/2}}\ \bigcup_{a\bmod q}^{*}
 \left\{\xi\in\mathbb T\ \middle|\ \left\|\xi-\frac aq\right\|\le\frac{X^{\tau-1}}{q^2}\right\},
 \qquad \mathfrak m=\mathbb T\setminus\mathfrak M,\qquad
 \theta_X=\omega(\mathfrak M).
$$

The star denotes unit numerators, including $0/1$. These arcs may overlap.

**Theorem.** For true primes and every fixed $D\ge0$,

$$
 \begin{aligned}
 \tfrac{\tau}{2}-o(1)&\le\theta_X\le1+o(1),\\
 N_D^*(\mathfrak M)&=g_D\theta_X+o(1),
 &g_D&=\tfrac b4 e^{-D/b},\\
 N_5(\mathfrak M)&=g_5\theta_X+o(1),\\
 |C_{\mathfrak M}(0)|^2+\mathcal E(\mathfrak M)&=o(1).
 \end{aligned} \tag{1}
$$

The shift assertion holds along every admissible sequence $S_X$ in [Clipping, §1](CLIPPING.md#1-notation). In particular it is uniform in the selected shifts for a fixed size bound $o(Y/\log Y)$. No hypothesis on zeros beyond the density **theorems** cited below is used. The proof allows a real exceptional zero.

For example, $\tau=0.83$ covers denominators up to $X^{0.415}$ with radius $X^{-0.17}/q^2$. The union has Haar measure $O(X^{-0.17}\log X)$ and carries at least $0.415-o(1)$ of the prime spectral mass. This lower bound is not in addition to the [half-Gaussian comparison](RESIDUAL.md#2-half-of-the-gaussian-law), which has overlapping contributions.

Writing $\kappa=0.400274$, (1) implies

$$
 \boxed{N_5-\kappa E_X
 =g_5+\big(N_5(\mathfrak m)-g_5\omega(\mathfrak m)
                -\kappa\mathcal E(\mathfrak m)\big)+o(1).} \tag{2}
$$

Indeed $\mathcal E(\mathbb T)=E_X=O(1)$ by [the residual variance bound](RESIDUAL.md#3-the-shift-energy-at-a-different-cutoff), so the cross term is negligible. As $g_5=0.00940609210489\ldots$, an upper limit of $0.02463060$ for the parentheses suffices for the requested $0.0340367$ bound. For **both** that bound and the fixed split, it suffices to prove

$$
 \limsup_X\Big(N_D^*(\mathfrak m)-g_D\omega(\mathfrak m)
                -\kappa\mathcal E(\mathfrak m)\Big)\le0.0246068,
 \qquad D=4.9965. \tag{3}
$$

In fact $g_D<0.00942988$, and [the lower bound with this cutoff](RESIDUAL.md#1-what-is-proved) is strictly above $0.0340617$. Thus (3) would give $\liminf P>0.000025$. Both complementary estimates remain open.

The same localization applies to [the corrected test $R_X$](RESIDUAL.md#4-an-upper-comparison-off-all-dyadic-differences). Its added correction is bounded and continuous in the scaled coordinates. In that notation

$$
 R_X=\tfrac12\int_{\mathfrak m}(J(t,s)-b(A+M))\,d\omega+o(1). \tag{4}
$$

## 2. Convention for counting arc pieces

Use coordinates $\xi=a/q+z/X$, $|z|\le Z_q=X^\tau/q^2$, and initially give each representation a separate copy. Integration on these copies uses

$$
 \|V\|_{\rm arc}^2=\frac1Y\sum_{q\le X^{\tau/2}}
       \sum_{a\bmod q}^*\int_{-Z_q}^{Z_q}|V(q,a,z)|^2\,dz .
$$

Choose $0\le w\le1$ smooth, supported on $[1,2]$, equal to one off two boundary layers of width $Y^{-20}$ inside the interval. Use monotone transitions and derivative bounds $O_j(Y^{20j})$. Our sum is

$$
 V(\xi)=\frac{Y}{X}\sum_p w(p/X)e(-p\xi).
$$

In the original circle variable its measure is $(X/Y)|V|^2d\xi$. The hard cutoff differs from this smooth sum in squared norm $O(Y^{-19})$ by Parseval, even counting all integers in the boundary layers. Thus for tests bounded by $O(Y)$ we may smooth on the union with its usual multiplicity one, then work on the copies as justified in §5.

Partition the denominators into a bounded number of groups $X^c\le q\le X^{c+\epsilon}$ with disjoint endpoints, beginning at $c=0$. Fix a sufficiently small $\epsilon>0$ in terms of $\tau$. Within a group set

$$
 A_0=c+\epsilon,\quad B_0=\tau-2c,\quad T=X^{B_0+\epsilon}.
$$

In particular $B_0\ge0$, $Z_q\le X^{B_0}$ and $2A_0+B_0+\epsilon<5/6$. The following estimates are for one group. Constants may depend on $\tau$ and the group. The finitely many estimates can be added.

Every prime in the support is coprime to $q$. Expand the additive character on the group of units, indexing the columns by primitive characters $\chi$ of conductors $d=d_\chi$ dividing $q$. With the coefficient convention $e(-an/q)=\sum_\chi c_{q,a,\chi}\chi(n)$ on units, we have

$$
 \begin{aligned}
 V(a/q+z/X)&=\sum_{d_\chi\mid q}c_{q,a,\chi}U_\chi(z),\\
 U_\chi(z)&=\frac{Y}{X}\sum_p w(p/X)\chi(p)e(-pz/X),\\
 c_{q,a,\chi}&=\chi(a)c_{q,1,\chi},\qquad
 |c_{q,1,\chi}|=\frac{\sqrt d}{\varphi(q)}
         \mathbf1_{(v,d)=1}\mu(v)^2,\quad v=q/d .
 \end{aligned} \tag{5}
$$

The last line follows from the primitive Gauss sum and inclusion-exclusion over the extra primes of $q$. In detail, when removing the nonunits at those primes, a divisor $l$ of their squarefree product leaves a sum modulo $q/l$ induced from $d$. Summing over lifts of a residue modulo $d$ kills it unless $q/l=d$. In particular the extra factor $v$ must be squarefree and coprime to $d$.

By orthogonality in $a$, restricting each column to any collection of its denominators with $v\le R$ gives

$$
 \left\|\sum_\chi c_{q,a,\chi}U_\chi(z)\mathbf1_{\text{selected}}\right\|_{\rm arc}^2
 \ll \frac{(1+\log Y)\log(2R)}Y\sum_\chi
                   \|U_\chi\|_{L^2(|z|\le X^{B_0})}^2 . \tag{6}
$$

Indeed the coefficient square summed over $a$ is at most $d/\varphi(dv)$ when nonzero. Use $d/\varphi(d)\ll1+\log Y$ and $\sum_{v\le R}1/\varphi(v)\ll\log(2R)$.

## 3. Which character terms are needed

Put $w_1(y)=w(y)Y/\log(Xy)$ and
$B_s(z)=\int w_1(y)y^{s-1}e(-zy)\,dy$.
For $|z|\le X^{B_0}$ use the smoothed explicit formula

$$
 U_\chi(z)=\mathbf1_{d=1}B_1(z)-
          \sum_{\substack{\rho=\beta+i\gamma\\|\gamma|\le T}}
               X^{\rho-1}B_\rho(z)+O(X^{-1/2}Y^2). \tag{7}
$$

Zeros are nontrivial and counted with multiplicity. We recall the details for the moving cutoff. Replace primes by $\Lambda$ with weight $w_1/X$ at a cost $O(X^{-1/2}Y^2)$ for prime powers. Apply Mellin inversion to the logarithmic derivative on the line 2 and move to $-1/2$. For the classical contour estimates see [Kedlaya on Dirichlet characters and the explicit formula](https://kskedlaya.org/ant/chap-errorbounds2.html) and [the functional equation](https://kskedlaya.org/18.785/funceq2.pdf). At zero the possible residue costs $O(X^{-1})$. On the new line the logarithmic derivative is $O(\log((d+2)(2+|\Im s|)))$ by the functional equation. The squared integral of $B_s(z)$ in $\Im s$ on a fixed vertical line is bounded by Plancherel in $\log y$. Beyond $T$, repeated integration by parts gives bounds $O_j((Y^{20}(1+|z|)/|\Im s|)^j)$ uniformly on the strip. With $T\ge X^\epsilon(1+|z|)/2$ and $j$ sufficiently large these bounds make the omitted zero tail negligible. One may let the horizontal sides tend to infinity on heights at distance $\gg1/\log(d(2+|\Im s|))$ from the nearby zero ordinates, using the usual unit-interval zero count and partial fraction estimate. The remaining vertical integral is $O(X^{-3/2}\sqrt T\,Y)$.

Here are the two zero-density inputs. There is a fixed $\eta>0$ such that, for $1-\eta\le\sigma<1$, the counts up to height $T$ and conductor $X^{A_0}$ satisfy

$$
 \begin{aligned}
 N^*(\sigma)&\ll (1+(1-\sigma)Y)X^{1.27(1-\sigma)},\\
 N_\chi(\sigma)&\ll (1+(1-\sigma)Y)X^{0.65(1-\sigma)} .
 \end{aligned} \tag{8}
$$

The first counts all primitive characters, the second one primitive character. Use [Pintz, Corollary 1 (2.10)](https://arxiv.org/pdf/1804.05552#page=3) and [Corollary 2 (2.14)](https://arxiv.org/pdf/1804.05552#page=4). The limiting coefficients of $1-\sigma$ in the exponent of $X$ are $9A_0/4+3(B_0+\epsilon)/2<1.25$ and $3(A_0+B_0+\epsilon)/4<0.625$. First choose the small parameter in those results, then $\eta$. The extra factor allows for multiplicities by [Pintz, Lemma 1](https://arxiv.org/pdf/1804.05552#page=7).

For $1/2\le\sigma<1$ the classical hybrid estimate with any fixed exponent greater than $12/5$ gives

$$
 N^*(\sigma)\ll X^{(2-\delta)(1-\sigma)}Y^{O(1)} \tag{9}
$$

for some $\delta>0$, since $2A_0+B_0+\epsilon<5/6$. See [Koukoulopoulos, (1.2) and the references immediately following it](https://arxiv.org/pdf/1405.6592#page=2). This is the restriction on $\tau$ in the result.

The part of (7) with $\beta\le1-\eta$, together with the error, costs $O(X^{-c_1})$ for some $c_1>0$ in the sum of squared column norms on the right of (6). For detail, extend the integral for the zero sums to all real $z$. Plancherel bounds each inner product of $B_\rho,B_{\rho'}$ by $O(Y^{40}(1+|\gamma-\gamma'|)^{-2})$ by two integrations by parts in $\log y$. There are $O(Y)$ zeros of each character in a unit interval. Thus the absolute row sums for each character are $Y^{O(1)}$. It suffices to sum $X^{2\beta-2}$ with this loss. For $\beta\ge1/2$ use (9) in strips of width $1/Y$. For $\beta<1/2$ the total count is $O(X^{2A_0}T Y)$, giving a power saving as well. The pointwise error in (7) costs $O(X^{2A_0+B_0-1}Y^4)$.

Group the other zeros into layers $j=\lfloor(1-\beta)Y\rfloor$, putting the pole in layer zero. For each layer the sum of the $L^2(dz)$ norms of the individual terms and the sum of squared norms after grouping by character are bounded respectively by

$$
 O((j+2)e^{0.27j}),\qquad O((j+2)^2 e^{-0.08j}). \tag{10}
$$

Indeed $\|B_\rho\|_2\ll1$. For the second bound multiply the total count in (8) by the maximum count for one character and by $e^{-2j}$. In particular the exponents add up to $1.27+0.65-2=-0.08$. Summing layers for a squared bound means summing the square roots first.

Retain just $j\le100\log Y$. By (6), (9), (10) the discarded sum has squared arc norm $O(Y^{-7})$. For the retained terms the sum of the individual norms is $Y^{O(1)}$.

## 4. Small extra factors and the sign of the two phases

Set $R_*=\exp(Y^{0.01})$. In (5) with the retained terms, the portion with $v=q/d\le R_*$ has both ordinary squared norm $o(1)$ and squared norm with weight $(-t)_+$ equal to $o(1)$. It is important to control the second norm since $|t|$ can be of order $Y$.

For $j>(\log Y)/2$ apply (6) with $R=R_*$ and (10), and simply use $(-t)_+\le Y$. The resulting weighted squared norm is $O(Y^{0.01-0.04}(1+\log Y)^{O(1)})=o(1)$.

For smaller $j$ we prove the following bound for each retained zero or pole and each denominator, including those divisible by high powers of two.

$$
 \frac1q\sum_{a\bmod q}\int_{\mathbb R}
      |B_{\beta+i\gamma}(z)|^2\,(-t(a/q+z/X))_+\,dz
                  \ll\sqrt Y . \tag{11}
$$

Write $q=2^e q_o$ with $q_o$ odd. First separate the indices $i\le I_\gamma=\lfloor\log_2(X/(1+|\gamma|))\rfloor$ in each band from the later indices. For the early ones the factors $e(2^i z/X)$ can be replaced by 1 at a total cost $O(1)$ in the weighted $L^2$ norm of the **unnormalized sum**. To see this, put $f(y)=w_1(y)y^{\beta-1+i\gamma}$, extended by zero. For $0<h\le 1/2$,

$$
 \int|\widehat f(z)|^2|e(hz)-1|^2\,dz
    =\|f(\cdot+h)-f\|_2^2\ll h+|\gamma|^2 h^2.
$$

The real amplitude has bounded variation and bounded supremum independently of $X$. The phase change on the common support is $O(|\gamma|h)$. Sum the square roots for $h=2^i/X$ up to the stated cutoff. For the later indices the unnormalized sum has squared norm $O(Y)$. Indeed

$$
 \left|\int|\widehat f(z)|^2 e(hz)\,dz\right|
 \ll \min(1,1/(|\gamma h|))
$$

by Plancherel and the first derivative estimate on the overlap, since $\log(y+h)-\log y$ has monotone derivative of magnitude comparable to $|h|$ there. For $j>i>I_\gamma$ take $h=(2^j-2^i)/X$ and sum the resulting geometric decay in $j$. If there are later indices then $|\gamma|\gg\sqrt X$.

It remains to average the early rational phases over all $a\bmod q$. The residues $2^i$ for $i<e$ are distinct and disjoint from those for $i\ge e$. For $i\ge e$ they repeat with period $r=\operatorname{ord}_{q_o}(2)$, with $r=1$ for $q_o=1$. Let $M_q(a)$ be their one-period phase mean. In either band, if $m$ early indices lie at or after $e$, subtract $m M_q(a)$ from their sum. The squared norm of the remainder in the average over $a$ is at most $m$: the counts per period class differ from $m/r$ by rounding, and the sum of their squared discrepancies is at most $m$. This also covers $m<r$.

After normalization by the band lengths the two phases therefore differ in this joint $L^2$ norm by $O(Y^{-1/2})$ from $\alpha_1 M_q(a),\alpha_2 M_q(a)$ with $0\le\alpha_i\le1$. The latter have nonnegative real product after conjugation. All four quantities have modulus at most one. Cauchy–Schwarz now proves (11) after multiplying by $Y$.

The sum over unit numerators in (5) is at most the sum over all numerators for the nonnegative integrand in (11). A single term of layer $j$ contributes, in squared norm with weight $1+(-t)_+$ and $v\le R_*$, at most

$$
 \ll e^{-2j}\frac{\sqrt Y}{Y}
       \sum_{v\le R_*}\frac{d^2v}{\varphi(dv)^2}
 \ll e^{-2j}Y^{-0.49}(1+\log Y)^2.
$$

Take square roots, use (8) and sum up to $j=(\log Y)/2$. Squaring gives $O(Y^{-0.49+0.27}(1+\log Y)^{O(1)})=o(1)$. This proves the claim on small extra factors.

## 5. Large extra factors and overlapping arcs

Let $V_+$ denote the sum in (5) with the retained terms and $v>R_*$. This notation refers to a restriction on denominators. We claim that the positive measure given on the copies by $|V_+|^2dz/Y$ has all Fourier coefficients at $0<|h|\le X^{3/4}$ bounded by $O_C(Y^{-C})$ for each fixed $C$. The frequency factor is $e(h(a/q+z/X))$.

Consider two primitive characters with conductors $d_1,d_2$ and put $D_0=[d_1,d_2]$ (least common multiple), $q=D_0 w$. Set $J_0=D_0/\sqrt{d_1d_2}$. By (5), bounding the numerator sum by $q$ gives, for the product of the Gauss coefficients summed over numerators in absolute value, at most

$$
 \frac{q\sqrt{d_1d_2}}{\varphi(q)^2}
 \ll \frac{(1+\log Y)^2}{J_0 w}.
$$

If $J_0>R_*^{1/4}$ the sum of this bound over $w$ saves every power of $Y$. Otherwise both $D_0/d_i\le J_0^2\le R_*^{1/2}$ and hence $w>R_*^{1/2}$. When the coefficient product is nonzero, $w$ is squarefree and coprime to $D_0$ by (5). In the numerator sum with the frequency factor, the character product depends only on the component modulo $D_0$. The sum over the other component is $c_w(h)$ by the Chinese remainder theorem. Thus the bound improves by the factor $|c_w(h)|/w$.

For $\alpha=0.005$, extending the sum by a factor $(w/R_*^{1/2})^\alpha$ gives

$$
 \sum_{w>R_*^{1/2}}\frac{\mu(w)^2|c_w(h)|}{w^2}
 \ll\exp\left(-\tfrac{\alpha}{2}Y^{0.01}
             +O\left(\sum_{p\mid h}p^{-1+\alpha}\right)\right)
 \ll\exp\left(-\tfrac{\alpha}{2}Y^{0.01}+O(Y^{0.005})\right).
$$

The last estimate uses only $O(Y)$ distinct prime factors. All bounds are uniform in $z$ and still hold with the restriction $|z|\le Z_q$. Integrating the column products uses Cauchy–Schwarz in $z$, with a total cost $Y^{O(1)}$ by (10). This proves the claim.

We next check that counting all copies gives the correct integrals on the union. Fix a denominator $q'$ and count the unit numerators $a'$ for which the arc at $a'/q'$ meets some **different** arc of denominator $q\le q'$. On the circle the determinant $aq'-a'q$ modulo $qq'$ has a nonzero representative of absolute value at most $2X^{\tau-1}q'/q$. Each admissible representative is divisible by $(q,q')$ and has $(q,q')$ pairs of preimages if all residue pairs are allowed. Thus there are $O(X^{\tau-1}q'/q)$ pairs. Summing over $q$ bounds the fraction of affected unit numerators at $q'$ by $O(X^{\tau-1}Y(1+\log Y))$. Discard the copies at larger denominators wherever there is overlap, breaking any ties in a fixed order.

For every retained column the absolute coefficient in (5) is constant over unit numerators. By the fraction just obtained, (6) for a single column, and the polynomial bound in (10) on the total of individual norms, the squared norm of $V_+$ on discarded copies saves a fixed power of $X$. Thus its polynomial tests are unchanged up to negligible errors. The ordinary and $(-t)_+$ weighted errors for $V-V_+$ on the full set of copies are already $o(1)$ by §§3–4. No Fourier cancellation on partially retained sets of numerators is being asserted.

## 6. The Gaussian tests and the shifts

Let $\zeta$ be the pushforward to the circle of $|V_+|^2 dz/Y$ on all copies. Its mass is $\theta_X+o(1)$ by the ordinary norm approximation, the overlap estimate and the hard cutoff comparison. This also proves the upper bound on $\theta_X$ by the prime number theorem. For the lower bound, use $V$ on the full copies, whose squared norm differs from $\theta_X$ by $o(1)$. Orthogonality in (5) retains at least the principal character contribution. For each fixed $M\ge1$, all $q\le X^{\tau/2}/\sqrt M$ include $|z|\le M$. Their coefficient squares sum to

$$
 \sum_{q\le X^{\tau/2}/\sqrt M}\frac{\mu(q)^2}{\varphi(q)}
           =\tfrac{\tau}{2}Y+O_M(1)
$$

by convolution with $1/n$. On this bounded interval $U_1(z)\to\int_1^2 e(-zy)\,dy$ by the prime number theorem. Let $X$ and then $M$ tend to infinity and use Plancherel.

For $\Xi=(\sqrt K a,\sqrt{L-K}d)$ the nonzero frequency bound of §5 implies, for continuous tests of polynomial growth as in [the half-Gaussian argument](RESIDUAL.md#2-half-of-the-gaussian-law),

$$
 \int f_X(\Xi)d\zeta=\theta_X\mathbb E_\gamma f+o(1).
$$

Indeed every fixed monomial has frequency support in $[-O(\sqrt X),O(\sqrt X)]$ and polynomial coefficient sum in $Y$. Only its Haar mean survives. The signed-power count gives the Gaussian moments, and one may pass to subsequences where $\theta_X$ converges for the weak convergence argument. The same estimates with higher moments give uniform integrability. In particular the scaled phase $t$ tends in these tests to the Laplace law of scale $b$. Its negative tail has mean $b e^{-D/b}/2$ above cutoff $D$. The much higher cutoff $0.38605Y$ changes the tested integral by $o(1)$ by the bounded second moment for $\zeta$.

Returning to $\omega$ on the union is valid for $(-t-D)_+$, with or without the higher cutoff, by weighted Cauchy–Schwarz. The difference of the two amplitudes has squared norm $o(1)$ with weight $1+(-t)_+$, and the corresponding norm of $V_+$ is bounded by the moment assertion. This proves the two tail assertions and also (4), since the correction in that test is bounded. This step makes no claim about the positive unbounded tail on the arcs.

Finally take $g(\xi)=\sum b_h e(h\xi)$ over $S_X\cup\{0\}$, with $\sum|b_h|^2\le1$. We have

$$
 \int|g|^2d\zeta=O(1),\qquad \int|g|^2d\omega=O(1).
$$

For the first use §5 on the nonzero differences. For the second use the [two-position sieve](DELETION.md#2-elementary-bounds-on-the-removed-data) and $|S_X|(1+\log Y)/Y=o(1)$. We have $\int g[t]_5 d\zeta=o(1)$ uniformly. For a fixed polynomial approximation in $\Xi$, a prescribed nonzero frequency has Haar coefficient $O(Y^{-1/2})$ by [the signed-power argument](CLIPPING.md#3-removing-the-gaussian-contribution-at-many-shifts). The loss $\sum |b_h|\le\sqrt{1+|S_X|}$ is acceptable, and the remaining zero-shift limiting Gaussian mean of the clipped function is zero. Use polynomial approximation in Gaussian $L^2$, the moment bounds and the first Gram bound to pass to the clipped test.

Since the clip is bounded, the two Gram bounds allow return to the original measure on the union. Indeed apply Cauchy–Schwarz to the amplitude difference in ordinary norm and the sum of the absolute amplitudes multiplied by $|g|$. The discarded copies for $V_+$ cost $o(1)$ even with $\|g\|_\infty\ll\sqrt Y$. Taking the supremum over the coefficients proves the last assertion of (1).
