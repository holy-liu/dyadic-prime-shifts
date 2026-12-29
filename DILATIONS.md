# Prime progressions averaged over prescribed shifts

The multiplier of the shifts can be fixed at one. It can even be chosen separately for every modulus to maximize the absolute error. The gain comes from applying the large sieve to the shift coefficients as well as to the primes.

## 1. A bound past the square root

Write $Y=\log X$, $\ell=1+\log Y$ and $I=[X,2X)$. Use a single complex sequence $w=(w_h)$ supported on $0<|h|\le X^{1-\delta}$, with $\|w\|_1\le Y^C$. Here $0<\delta<1$ and $C>0$ are fixed. Always **combine equal shifts** before taking the norms. For $X\le t\le 2X$ set $\Theta(t)=Y\#\{X\le p<t\}$, with $p$ prime, and put

$$
 \Delta_q(t,c)=\sum_h w_h
 \left(Y\sum_{\substack{X\le p<t\\p\equiv ch\bmod q}}1
       -\frac{\mathbf1_{(h,q)=1}}{\varphi(q)}\Theta(t)\right),
 \qquad (c,q)=1 .
$$

**Theorem.** Fix $A>0$. Uniformly for integers $1\le g\le Y^C$ and $1\le D\le\sqrt X\,Y^C$,

$$
 \boxed{
 \sum_{\substack{r\le D\\(r,g)=1}}
     \max_{t,c}|\Delta_{gr}(t,c)|
 \ll_{A,C,\delta}
   \ell\left(D+\sqrt{X/g}\,\ell^2\right)
   \sqrt{XY}\,\|w\|_2+XY^{-A}.} \tag{1}
$$

For a common endpoint $t$ the initial factor $\ell$ can be removed. The estimate allows changes of sign across the shifts. No cancellation in the main term is required.

For the original $K(L-K)$ equally weighted differences $2^j-2^i$ the shifts are distinct, so $\|w\|_2\asymp 1/Y$. Setting $g=1$ in (1) gives

$$
 \sum_{q\le \sqrt X\,Y^{1/2-\epsilon}}
                  \max_{t,c}|\Delta_q(t,c)|=o(X)
 \qquad(0<\epsilon<1/2). \tag{2}
$$

For the [signed test on four different powers](FOURTH.md#1-a-sufficient-estimate), take the actual weights in that test, including the factor $2/(YN^2)$. A nonzero $h$ has bounded multiplicity. Order the four terms by increasing exponent and prescribe their signs. At each step the least remaining exponent is the 2-adic valuation of the remaining sum. No nonempty sum of distinct signed powers can vanish. There are just six sign words and at most four orderings within the two pairs. Thus $\|w\|_1\ll Y$ and $\|w\|_2\ll 1/Y$, so (2) still holds. The weights here are larger by a factor of order $Y$ than those of a simple average over the quadruples.

In particular, at $c=-1$ this gives distribution information for divisors of $p+h$. It does not give a lower bound for how often $p+h$ is prime. [The unitary divisor calculation](UNITARY.md) uses (1) to isolate the remaining composite term.

## 2. Small conductors

For a unit class $a\bmod m$ write

$$
 E_m=\max_{t,a}
 \left|Y\sum_{\substack{X\le p<t\\p\equiv a\bmod m}}1
                      -\Theta(t)/\varphi(m)\right|.
$$

By the [maximal Bombieri–Vinogradov theorem, Theorem B](https://arxiv.org/pdf/1803.01689#page=3), for every $A'>0$ one can choose $B$ so large in terms of $A'$ and $C$ that, with $S_0=\sqrt X/Y^B$,

$$
                 \sum_{m\le Y^C S_0} E_m\ll XY^{-A'}. \tag{3}
$$

Indeed one removes prime powers at cost $O(\sqrt X\,Y^2)$ per modulus, increases $B$ if needed, and uses partial summation for the factor $Y/\log p$ on $I$. Replacing the common predicted total by the actual $\Theta(t)$ costs at most another copy of the maximal error, by averaging over the units. The case of modulus one is harmless.

For large $X$ all $gr<X$. Consequently the classes with $(h,gr)>1$ give zero in both terms. For the remaining shifts first impose $p\equiv ch\bmod g$, then use all characters modulo $r$ for the other congruence. Group them according to primitive conductor $s\mid r$. The principal term is bounded, after the subtraction in $\Delta$, by $\|w\|_1 E_g/\varphi(r)$.

For $1<s\le S_0$ and a fixed eligible $h$, inclusion-exclusion over the conductor bounds the contribution by

$$
                  \frac1{\varphi(r)}\sum_{d\mid s}\varphi(d) E_{gd}.
$$

In fact the sum over primitive characters of conductor $s$ is the sum over $d\mid s$ of the complete character sums modulo $d$ with coefficients $\mu(s/d)$. The expected counts disappear because $\varphi(gd)=\varphi(g)\varphi(d)$ and $\sum_{d\mid s}\mu(s/d)=0$. Unit arguments are essential here.

Using $\varphi(ab)\ge\varphi(a)\varphi(b)$ and $\sum_{j\le Z}1/\varphi(j)\ll\log(2Z)$, first sum over $r/s$ and then over $s/d$. For example, the latter totient bound follows on expanding $j/\varphi(j)=\sum_{v\mid j}\mu(v)^2/\varphi(v)$ and using absolute convergence of $\sum_v 1/(v\varphi(v))$. All these small-conductor errors together are

$$
 \ll Y^2\|w\|_1\sum_{d\le S_0}E_{gd}\ll XY^{-A}
$$

by (3), taking $A'$ sufficiently large. Dropping coprimality restrictions here only enlarges these nonnegative bounds.

## 3. Large conductors

We use the following version of the large sieve for a progression. For $b$ fixed, an interval of $M$ consecutive integers and any coefficients on it,

$$
 \sum_{\substack{S<s\le2S\\(s,g)=1}}\frac{s}{\varphi(s)}
       \sum_{\chi\bmod s}^{*}
       \left|\sum_n a_n\chi(b+gn)\right|^2
           \ll(S^2+M)\sum_n|a_n|^2 . \tag{4}
$$

Here the star is for primitive characters. To verify the change of variable, expand each primitive character by a Gauss sum of absolute value $\sqrt s$ and enlarge to all characters in the resulting sum of squares. Orthogonality leaves the sum over unit numerators $v$ of the squares of the additive sums at $gv/s$. The constant phases $e(bv/s)$ disappear and $gv$ permutes the units. Apply [the additive large sieve, (1.1) in Iwaniec](https://ems.press/content/serial-article-files/39116#page=1). Translating the interval costs only a phase.

Now write $r=sv$, $s>S_0$. For each unit class $b\bmod g$ define

$$
 F_b(\chi;t)=Y\sum_{\substack{X\le p<t\\p\equiv b\bmod g}}\chi(p),
 \qquad
 H_b(\chi;v)=\sum_{\substack{h\equiv b\bmod g\\(h,v)=1}}
                                      w_h\overline{\chi(h)}.
$$

The restriction $(h,v)=1$ accounts for induction to the full modulus. No prime in the sum can divide $v$. In a dyadic interval $S<s\le2S$ the absolute cost for fixed $v$ is bounded by

$$
 \frac{1}{S\varphi(v)}
  \sum_{\substack{S<s\le2S\\(s,g)=1}}\frac{s}{\varphi(s)}
    \sum_{\chi\bmod s}^{*}
       \max_{t,c}\sum_{b\bmod g}^{*}
                   |F_{cb}(\chi;t)|\,|H_b(\chi;v)| . \tag{5}
$$

The star on $b$ denotes the units. We dropped the phase $\overline{\chi(c)}$ and only enlarged the sum over conductors. The multiplier can depend on the modulus, since multiplication by $c$ permutes the classes $b$. Apply Cauchy–Schwarz first over $b$ and then over the weighted characters. For the sum of squares of $H_b$, use (4) with step one on the original interval of shifts and sum over the disjoint classes. This costs

$$
          \ll (S^2+X^{1-\delta})\|w\|_2^2\ll S^2\|w\|_2^2.
$$

For a common $t$ the sum of squares of $F_b$ costs $\ll(S^2+X/g)XY$ by (4) on each progression and the prime number theorem. Thus (5) is at most

$$
           \ll\frac{S+\sqrt{X/g}}{\varphi(v)}
                                     \sqrt{XY}\,\|w\|_2. \tag{6}
$$

To include the maximum over $t$, first round to a grid with $2^J$ equal subintervals, $Y^{A+2C+10}\le 2^J<2Y^{A+2C+10}$. The error in the **original** discrepancy, summed over $r$, is at most

$$
       O\left(Y\|w\|_1(D+XY/2^J)\right)=O(XY^{-A})
$$

by counting integers in a progression. On the grid each prefix is a disjoint union of at most $J+1$ dyadic intervals. Bound $\max_t|F_b(\chi;t)|^2$ there by $J+1$ times the sum of squares over all dyadic subintervals of the grid. At each level the supports are disjoint, so (4) has the same aggregate bound as for one common endpoint. Taking the square root therefore costs only $O(J+1)=O(\ell)$ in (6).

Finally $v\le D/S$ and the dyadic values $S=2^j S_0\le D$ number $O_{A,C}(\ell)$. We have

$$
 \sum_S S\log(2D/S)\ll D,\qquad
 \sum_S \log(2D/S)\ll_{A,C}\ell^2.
$$

This proves (1).

## 4. Prime moduli and the fixed multiplier

For prime moduli a further saving applies to the same, possibly signed, shifts when their support has size at most $Y^C$. In that case

$$
 \boxed{\displaystyle
 \sum_{\substack{q\le D\\q\ {\rm prime}}}\max_{t,c}|\Delta_q(t,c)|
   \ll_{A,C,\delta}
      \ell\left(D+\sqrt X\,\ell\right)
                     \sqrt X\,\|w\|_2+XY^{-A}.} \tag{7}
$$

For a common $t$ the initial factor $\ell$ is again unnecessary. The saving of $\sqrt Y$ comes entirely from the shift side. The other side has length comparable with the square of the modulus near the transition.

Use (3) for $q\le S_0$ with $g=1$. For $S<q\le2S$ above this point, every nonprincipal character is primitive. Take $M=\lceil X^{1-\delta}\rceil$, $Z=\exp(\ell^7)$ and let $P_*$ be the product of primes at most $Z$ dividing **none** of the nonzero shifts in the support. There are $O_C(Y^{C+1})$ distinct prime divisors of the shifts in all. The product of $(1-1/p)^{-1}$ over those up to $Y^{C+3}$ is $O_C(\ell)$ by Mertens' theorem. The remaining divisors contribute a bounded factor. Thus

$$
 \prod_{p\mid P_*}(1-1/p)\ll_C\ell/\log Z,\qquad
                Z<2S/\sqrt M .
$$

Use [Iwaniec, Theorem 2, (1.4)–(1.6)](https://ems.press/content/serial-article-files/39116#page=2) with large-sieve parameters $2S,M,P_*$. The length condition $M\le(2S)^2(\log(2S))^{-8}$ holds, $\log(2S/\sqrt M)\gg_\delta Y$, and the extra factor in (1.6) is bounded. All the coefficients at positive shifts are supported on numbers coprime to $P_*$. Negative shifts may be reflected separately, using $|\chi(-1)|=1$. The Gauss sum argument for (4) now bounds the character sum of squares on the shift side by $O(S^2\|w\|_2^2/Y)$. This gives (7) after summing (6) with $g=v=1$ and the extra saving, with the same grid argument when needed.

The total predicted size for positive weights on just the primes in a dyadic range of moduli can itself be of order $X/Y$. In particular (7) at $D\asymp\sqrt X$ for the original two-power weights does not imply a relative asymptotic in that sparse family.
