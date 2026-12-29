# Cutoffs up to 6/11 at the dyadic shifts

The [first two-cutoff theorem](DIVISOR_REGION.md) allows a shift of absolute value up to $X^{2/3}$ and a sum of cutoff exponents below $13/12$. Here we take shifts up to $X^{6/11}$, still more than needed for all fixed moments of the cross multiplier. In return the sum of the cutoff exponents can be strictly below $12/11$. The proof uses the [grouped frequency bound](GROUPED_FREQUENCIES.md) in the middle range of the split.

## 1. Result

Let $I=[X,2X)$, let $0<|h|\le X^{6/11}$ be an integer and let $J$ be an interval with $J,J+h\subset I$. Let $D\le X^\sigma$, $E\le X^\tau$ with
$$
               0\le\sigma,\tau\le13/22,\qquad \sigma+\tau<12/11 .
$$
Then for some $\delta>0$ depending only on the exponent bounds,
$$
 \boxed{\displaystyle
 \sum_{n\in J}\sum_{\substack{d\mid n\\d\le D}}\mu(d)
              \sum_{\substack{e\mid n+h\\e\le E}}\mu(e)
  = |J|\sum_{\substack{d\le D,\ e\le E\\(d,e)\mid h}}
                     \frac{\mu(d)\mu(e)}{[d,e]}
       +O_{\sigma,\tau}(X^{1-\delta}).}                              \tag{1}
$$
The bound is uniform on compact subsets of the exponent region. Here $|J|$ denotes interval length and $[d,e]$ is the least common multiple. Fixed multiplicative changes to the shift bound are harmless. With equal cutoffs the exponent can be any fixed number strictly below $6/11$. The power saving at the boundary is not asserted.

## 2. The split

Follow [the first Poisson summation](DIVISOR_REGION.md#2-the-first-completion). We recall the parameters to specify the changes. Smooth at relative scale $X^{-\epsilon}$, write $d=gz,e=gq$ with $g=(d,e)\mid h$, and interchange the two positions if needed so that the dyadic lengths $Z=X^u,Q=X^v$ of $z,q$ satisfy $v\le u$. Write $g=X^w$, $s=u+v$, $k_0=s+w-1$. For the nonzero frequencies the overall prefactor is $X/(gZQ)$, with a smooth weight that separates for a loss $X^{O(\epsilon)}$. The dyadic frequency length satisfies $K\ll X^{k_0+2\epsilon}$. The numerator after removing $g$ is $\pm H$, $H=|h|/g$. The frequency zero gives the main term of (1). As before, the closed exponent conditions below allow vanishing or $O(\epsilon)$ losses handled by choosing $\epsilon$ last:
$$
   0\le w,\quad v\le u,\quad u+w\le13/22,\quad
   1\le s+w,\quad s+2w\le\sigma+\tau<12/11 .                         \tag{2}
$$

**Removing factors of the shift.** Write $z=r z'$ with $r=(z,|h|)$ since $z$ is squarefree. Thus $r\mid h$ and $(z',h)=1$. There are $X^{o(1)}$ choices for $r$. The original coefficient factors into $\mu(r)\mu(z')$ with these restrictions, retaining also the original coprimalities and $\mu(q)$. If $r>X^{k_0+4\epsilon}$, sum trivially over the nonzero frequencies. The total for this divisor choice is bounded by
$$
            \ll \frac{X}{gZQ}\cdot\frac Zr Q\, X^{k_0+2\epsilon}
                          \ll X^{1-2\epsilon}
$$
before smooth separation, since the original transform is bounded. For the rest put $b_r=\log_X r\le k_0$ in the exponent calculation. Then $u-b_r\ge1-v-w>0$.

Use [the Möbius splitting identity](DIVISOR_REGION.md#3-splitting-the-larger-modulus) on $z'$ at parameter $(Z/r)^{1/3}$. This order of operations ensures a short factor coprime to $H$. In the free-variable case sum over a product factor $\le (Z/r)^{1/3}$ and a free variable, keeping $r$ fixed and imposing coprimality with $h$ on the latter by inclusion-exclusion. The completion bound there, after summing over frequencies and restoring the prefactor, costs at most
$$
           \lesssim X^{O(\epsilon)}(Z+Q^{3/2}Z^{1/3}).
$$
In fact the free-variable length is only reduced by $r$, and a fixed factor not coprime to $q$ contributes nothing. This saves a power because $3v/2+u/3\le11s/12<1$.

In the other cases split $z'$ as a product with both factors at least a constant times $(Z/r)^{1/3}$. Call the shorter one $m\sim M$ and absorb $r$ into the other, giving $l\sim T$ with $TM\asymp Z$. The coefficient supported on multiples of $r$ is allowed in all our reciprocal estimates. Coprimality of both original factors to $h$ is a separate condition on each. In particular $(m,H)=1$. The product cutoff and other twists separate as in [the original split](DIVISOR_REGION.md#3-splitting-the-larger-modulus) and each coefficient is divisor bounded. Put $a=\log_X M$, $t=\log_X T=u-a$. The required geometry is
$$
 \begin{gathered}
    (1-v-w)/3\le (u-b_r)/3\le a\le u/2,\qquad a\ge5/33,\\
    t-v\le-1/66,\qquad 0<t+2a-v\le2a,\qquad 0\le k_0<1/11 .
 \end{gathered}                                                       \tag{3}
$$
For example $3(t-v)\le3u-2v+w-1=5u-2s+w-1\le-1/22$ by (2), and $v+w\le6/11$. These conditions give $T\ll Q$, $N=TM^2/Q\gg1$ and $HK/(TMQ)\ll X^{-5/11+O(\epsilon)}$.

## 3. Exponents for the three ranges

As in [the previous argument](DIVISOR_REGION.md#4-the-two-ranges), after restoring the power of $K$ the bounds are nondecreasing in $K$, so use the top length $X^{k_0}$ up to $X^{O(\epsilon)}$. This also holds for the new term since $3/2-\theta>0$ in the squared bound with the factor $K^2$ restored. The trivial exponent is $s$. The two elementary terms in the squared spectral estimates have cost, after square roots and the Poisson prefactor,
$$
           s-(a+k_0)/2\le32/33,\qquad s-u/2\le9/11.
$$

**Small factor, $a\le 2/9$.** The [first spectral bound](RECIPROCAL.md#1-the-two-estimates) gives the remaining exponent
$$
        \frac{3(s+a)}4+\frac{(6/11+k_0-3a)_+}8
                           +\frac7{128}(s-5a)_+
              \le \frac34(12/11+2/9)<1 .
$$
The left side is increasing in $a$ with $s,k_0$ fixed. Both positive parts vanish at $a=2/9$.

**Middle range, $2/9\le a\le3/11$.** We have $k_0-a/2\le-2/99$, so $K\ll\sqrt M$. Use [the grouped estimate (1)](GROUPED_FREQUENCIES.md#1-bound). Its last term gives the exponent
$$
 \begin{aligned}
   \frac{3(s+a)}4-\frac{k_0}4+
      \frac{(6/11-2a)_+}8+\frac7{128}(2u-5a-k_0)_+
      &\le\frac s2+\frac5{11}-\frac{29}{128}(3/11-a)<1 .
 \end{aligned}
$$
Indeed $2u\le13/11$, and the two positive parts are bounded by $2(3/11-a)$ and $5(3/11-a)$ respectively. The saving from grouping the frequencies enters through $-k_0/4$.

**Large factor, $a\ge3/11$.** We have $k_0+t-v=2u+w-1-a\le-1/11$, so the [reciprocal fourth moment](RECIPROCAL.md#5-fourth-moment-with-a-growing-shift) applies. The two resulting exponents are
$$
   \frac{1-w+2u+4v-a}4\le\frac{1+3s-3/11}4<1,\qquad
   \frac{1-w+3s-u+a}4\le\frac{1+11s/4}4<1 .
$$
Here $u-a\ge s/4$. This treats every split. The margins hold uniformly away from the missing boundary $\sigma+\tau=12/11$. Choose $\epsilon$ small enough to retain them under all stated losses, including boxes with $k_0$ just below zero. Together with the power savings for smoothing and for the large $r$ part this proves (1).

## 4. Two consequences

For even nonzero $|h|\le X^{6/11}$ the proof of [the moving divisor error theorem](MOVING_DEFECT.md#1-statement) now gives
$$
   \operatorname{supp}\mathcal E\subseteq
                 \{(x,y)\in[1/2,1]^2:x+y\ge12/11\}.
$$
On the portion to be excluded either one coordinate is below $1/2$, or both are strictly below $13/22$ and their sum is below $12/11$. In the second case apply (1) on a slightly larger rectangle. On the new support $(1-x)(1-y)\le25/121$. Thus in [the generalized von Mangoldt estimate (2)](MOVING_DEFECT.md#5-an-application-to-high-orders) the exponential base can be replaced by $25/121$ in this shift range, still with an unspecified polynomial loss in the order. This does not evaluate the order-one correlation.

For the logarithmic divisor weights the proof of [the joint law](TRUNCATED_LAW.md#1-joint-law) gives all its claims for fixed exponents below $6/11$ with the shift restriction $0<|h|\le X^{6/11}$. Use (1) for the off-diagonal part. The Euler product and the diagonal calculation are unchanged. This is sufficient for all the bounded-frequency translates and all fixed polynomial degrees in the [new clipping bound](LONGER_INTERVAL.md).

[Lean](GroupedChecks.lean) checks the finite exponent comparisons and consequences. The [rational script](check_grouped.py) tests the three polytopes, the determinant count, two Hecke identities and the numerical constants. Analytic estimates remain outside the formal checks.
