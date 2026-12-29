# A reciprocal sum with a moving numerator

The application is an [asymptotic formula for two divisor sums](DIVISOR_REGION.md). The extra averaging used here comes from retaining **both** long variables after Cauchy–Schwarz. The product of two copies of the short variable is then a level in a sum of Kloosterman sums. We use [Pascadi, Corollary 4.5, p. 35](https://arxiv.org/pdf/2611.34917#page=35), including its restriction on the weights. The argument builds on the reciprocal-sum method of [Pouly, Lemma 3.2 and Proposition 3.3](https://hexagonmath.org/pdf/2611.01206v1#page=9). We also give the fourth-moment argument needed for the other range of lengths, allowing a nonunit numerator that grows with the main parameter.

## 1. The two estimates

Let $X$ be large. Write $e_q(x)=\exp(2\pi i x/q)$ and use a bar on a residue for a multiplicative inverse. Write $\sim$ for a dyadic interval, allowing bounded changes in its endpoints. In this note $T,M,Q,K\ge1$, $0<|H|$, and all these quantities are at most a fixed power of $X$. The numerator $H$ is an integer. Use coefficients of absolute value at most one. Put
$$
 \mathcal B=\sum_{\substack{l\sim T,\ m\sim M,\ q\sim Q,\ k\sim K\\(lm,q)=1}}
       \alpha_l\beta_m\gamma_q\delta_k\,e_q(Hk\overline{lm}).
$$
The coefficients may include interval restrictions on the individual variables. Write $\lesssim$ for an inequality up to $O_\epsilon(X^\epsilon)$ for every fixed $\epsilon>0$.

**Spectral estimate.** Suppose $T\ll Q$, $N=TM^2/Q\gg1$ and $|H|K\ll TMQ$. Then
$$
 \boxed{\displaystyle
 \frac{|\mathcal B|^2}{(TMQK)^2}\lesssim
    \frac1{KM}+\frac1{TM}
   +\frac{\sqrt N}{T}
       \left(1+\frac{\sqrt{|H|KM}}{M^2}\right)^{1/2}
       \left(1+\frac{T^2}{NM^2}\right)^{7/64}.}                     \tag{1}
$$
Here $7/64$ is the admissible exponent used in [Pascadi, §4.3](https://arxiv.org/pdf/2611.34917#page=37).

**Fourth moment.** If $KT=o(Q)$, we have
$$
 \boxed{\displaystyle
 |\mathcal B|\lesssim Q(KT)^{3/4}\left(Q^{1/4}M^{1/2}+M\right).}     \tag{2}
$$

## 2. Cauchy–Schwarz and common divisors

For (1), remove the $l,q$ coefficients together by Cauchy–Schwarz, majorizing the resulting nonnegative square sum by a sum with fixed smooth weights $U(l/T)V(q/Q)$, compactly supported away from zero. The cost outside is $O(TQ)$. Open the square and take absolute values **after** summation in both $l$ and $q$. For each $m_1,m_2,k_1,k_2$ use
$$
      s=m_1m_2,\qquad b=H(k_1m_2-k_2m_1).
$$
Then
$$
 |\mathcal B|^2\ll TQ
 \sum_{m_1,m_2,k_1,k_2}
   \left|\sum_{l,q\,\mid\,(ls,q)=1}U(l/T)V(q/Q)e_q(b\overline{ls})\right|.  \tag{3}
$$
The equal ratios $b=0$ contribute the first term of (1). Indeed there are $\lesssim KM$ such tuples by fixing $k_1,m_2$ and factoring $k_1m_2$.

For fixed $k_1,k_2$ we have
$$
              \sum_{m_1,m_2} (b,s)^{1/2}\lesssim M^2,                \tag{4}
$$
where parentheses denote the gcd with the actual numerator, including $H$. Write $m_i=d a_i$ with $(a_1,a_2)=1$. Then
$$
 (b,s)\le d^2(|H|k_1,a_1)(|H|k_2,a_2).
$$
For a positive integer $z\le X^{O(1)}$, $\sum_{a\ll M/d}(a,z)^{1/2}\lesssim M/d$ by summing over divisors. This gives (4) after summing $1/d$. In particular it is unnecessary to assume that either level factor is prime to $H$.

## 3. Completion in the modulus

Suppose $b\ne0$. By reciprocity the phase in (3) is
$$
        e_{ls}(-b\bar q)\,e\big(b/(lsq)\big),\qquad
        e(x)=\exp(2\pi i x).
$$
The last factor is smooth at scale $l\asymp T$, $q\asymp Q$, since $|b|/(sTQ)\ll |H|K/(TMQ)\ll1$. Use Poisson summation in $q$ modulo $ls$. With
$$
 S(b_1,b_2;m)=\sum_{x\bmod m}^{*} e_m(b_1\bar x+b_2x)
$$
the inner sum before absolute values is
$$
 \frac Qs\sum_{l\ge1}\frac{U(l/T)}{l}
          \sum_{n\in\mathbb Z} S(-b,n;ls)
                  G_{b,s}\left(\frac{nQ}{ls},\frac lT\right),
 \quad G_{b,s}(\xi,y)=\int V(z)e\left(\frac{b}{sTQyz}-z\xi\right)dz . \tag{5}
$$
All the fixed-order derivatives in $y\asymp1$ and $\xi$ decay rapidly in $\xi$, uniformly. At $n=0$ use the Ramanujan bound $|S(-b,0;ls)|\le (b,ls)\le(b,s)(b,l)$ and $\sum_{l\asymp T}(b,l)\lesssim T$. This costs $\lesssim (Q/M^2)(b,s)$ per tuple. Since $(b,s)\ll M(b,s)^{1/2}$, (4) gives the second term in (1).

Use smooth dyadic pieces $|n|\asymp N'$ with $1\ll N'\ll X^\epsilon N$, incurring an arbitrarily small error by the rapid decay. Negative signs can be absorbed in the second argument after changing both signs to make the first argument positive. On each piece the normalized test as a function of $|n|/N'$ and $l/T$ has uniformly bounded derivatives of every fixed order, including when $N'/N$ is large. This follows by the chain rule and rapid decay. The first piece can be supported off zero.

## 4. Applying the spectral bound

We spell out the weight restriction, since replacing the sum over levels by separate bounds for every level would lose part of the estimate. Fix $k_1,k_2$. Split the pairs with $b\ne0$ according to
$$
     s\asymp S,\quad S\asymp M^2,\qquad |b|\asymp B,\qquad
                    (s,b)\asymp D .
$$
There are $O((\log X)^3)$ pieces. In a nonempty piece let $Z$ be the number of pairs. Then $Z\lesssim M^2/\sqrt D$ by (4).

For each $s$ take the weight $w_s$ to be its multiplicity in this piece. It is at most $\tau(s)\lesssim1$. If the arguments or smooth weights differ at a repeated level, choose the pair giving the largest absolute value of the inner sum on this frequency piece. This is allowed since the spectral estimate permits one argument and one smooth function per level. The sum of all the weights is $Z$.

Use [Pascadi, (4.5)–(4.6)](https://arxiv.org/pdf/2611.34917#page=35) with $r=1$, level $s$, additive frequency zero, Kloosterman argument $|b|$, second length $N'$, modulus variable $l$ of length $T$, and auxiliary spectral parameter $Z$. Take the dyadic $r$-scale comparable to one and containing 1. To verify (4.5), the condition there reduces to $xy\equiv1\bmod js$ with $j\nmid x-1$ and $j\nmid x+1$. These exclusions imply $xy-1\ne0$. Thus only divisors $s$ of a nonzero integer of polynomial size can contribute. In the notation of that corollary its weight maximum is $(2+SN'Z)^{o(1)}$, by the divisor bound on $xy-1$ and on the multiplicities. Hence the range condition follows from $\sum_s w_s=Z$. This use of the zero additive frequency is essential.

The bound from (4.6) for the sum of the absolute values in (5) over this piece, including the factor $Q/s$, is
$$
 \lesssim QZ\sqrt{N'}
 \left(1+\frac{BN'}{S^2T^2}+\frac{\sqrt{DB}}S\right)^{1/2}
 \left(1+\frac{N'}S\right)^{1/2}
 \left(1+\frac{T^2 D}{N' Z}\right)^{7/64}.                           \tag{6}
$$
We enlarged the minima in the second and third factors. In (6) the first fraction is $O(X^\epsilon |H|K/(TMQ))$ and $N'/S\ll X^\epsilon T/Q$. To handle the last factor use $\theta=7/64<1/2$ and monotonicity of $\sqrt z(1+A/z)^\theta$ for $z>0$, $A\ge0$. Replace $N'$ by $N$ up to $X^{O(\epsilon)}$.

Finally set $z=Z/M^2\ll1$. After extracting
$$
     QM^2\sqrt N
       \left(1+\frac{\sqrt{|H|KM}}{M^2}\right)^{1/2}
       \left(1+\frac{T^2}{NM^2}\right)^\theta ,
$$
the remaining cost is $\lesssim z^{1-\theta}D^{1/4+\theta}\lesssim D^{-11/128}$ by the bound on $Z$. Sum the pieces and the $O(K^2)$ ordered pairs of frequencies. With (3) this is (1). All $\epsilon$ losses can be made arbitrarily small for the fixed polynomial ranges.

## 5. Fourth moment with a growing shift

Here we follow [Pouly, (13)](https://hexagonmath.org/pdf/2611.01206v1#page=9) with an averaged gcd factor. For fixed $q$ let
$$
     B_q(x)=\sum_{m\sim M,\ (m,q)=1}\beta_m e_q(x\bar m).
$$
Group $k,l$ by $d=(k,l)$. In each group with $(l,q)=1$, the reduced fractions $(k/d)/(l/d)$ are distinct modulo $q$ for large $X$, since a nonzero determinant has absolute value $O(KT)=o(Q)$. Multiplication by $H$ introduces multiplicity at most $(H,q)$. Hölder on each group and summation of $d^{-3/2}$ give
$$
   |\mathcal B|\ll (KT)^{3/4}
             \sum_{q\sim Q}(H,q)^{1/4}\left(\sum_{x\bmod q}|B_q(x)|^4\right)^{1/4}.
$$
The sum of $(H,q)^{1/3}$ over $q$ is $\lesssim Q$. The summed fourth moments are $\lesssim Q(QM^2+M^4)$ by orthogonality and a count of sums of two reciprocals of units modulo $q$. Equal rational sums have $\lesssim M^2$ quadruples by the factorization $(am-b)(an-b)=b^2$ for $1/m+1/n=a/b$. Every unequal pair of sums forces $q$ to divide a nonzero integer of size $O(M^3)$. A final Hölder inequality proves (2).

The next step [splits the longer divisor](DIVISOR_REGION.md#2-the-first-completion) and selects one of the two estimates by the short factor's length. The [finite checks](RegionChecks.lean) include the level loss and exponent arithmetic. They do not formalize the spectral input.
