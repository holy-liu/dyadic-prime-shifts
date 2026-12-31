# One set of labels for a full grid of differences

We use the [joint estimate for sets of starts](SATURATED_STARTS.md). Unlike the [selection of one occurrence of a row](ROUGH_RECTANGLES.md), this test keeps a common start and samples many exponents. It uses both orientations of each power of two.

## 1. The test and the conclusions

Take $I=[X,2X)$, $Y=\log X$, $A,B,P_X$ as in [the question](README.md#the-question). Use $F,H$ and $\langle\ ,\ \rangle$ as in [the joint estimate](SATURATED_STARTS.md). Give every center $m$ a label $G_\sigma(m)\in\{A,B\}$ for each sign $\sigma=\pm1$. The two functions can differ. At a start $n$ test exponent $i$ by requiring **both**
$$
                 G_+(n+2^i)=G_-(n-2^i)=\text{band of }i.
$$
For even $k$, sample $k/2$ exponents independently from each band, uniformly with replacement. Let $f_k(n)$ be the probability that all tests pass, with $f_k=0$ outside the odd starts in $I$.

With $k=20$, the same labels serve all **100** differences in the ten by ten grid. In particular every rectangle obeys $h_{ij}+h_{rl}=h_{il}+h_{rj}$, where $h_{ij}=2^j-2^i$. More directly, $n$ and $n+h_{ij}$ share both centers $n+2^j$ and $n-2^i$ with opposite requests at each. A given center has one answer per sign across **all** starts and differences.

Write $q(n)$ for the probability of failure of the **positive** sign test alone when sampling one exponent with equal probabilities for the two bands, and put $b=\langle F,q\rangle$. Uniformly in the labels,
$$
 \boxed{\begin{aligned}
             \langle H,f_{20}\rangle &\le 0.307006+0.178b+o(1),\\
             \langle H,f_{64}\rangle &\le 0.304723+0.178b+o(1).
 \end{aligned}}                                                       \tag{1}
$$
If $P_X\to0$ along a sequence, **one pair of label functions** has $b=o(1)$ and $\langle F,f_k\rangle=1+o(1)$ for every fixed even $k$. In particular almost all primes pass almost all such grids. This conclusion is conditional on failure of the original estimate, whereas (1) applies to any labels. Both conclusions allow a fixed minimum separation between all sampled exponents, since the change in the sampling law costs $O_k(1/Y)$ for fixed separation.

Here are necessary conditions using only rough integers. For $v>1$ put
$$
 \begin{aligned}
 Q_v(n)&=(Y/2)H(n)\mathbf1_{\{p_{\min}(n)\ge X^{1/v}\}},\\
 Q_v^*(n)&=Q_v(n)
    \left(\mathbf1_{\{\Omega(n)\ {\rm odd}\}}
             +(O_v/E_v)\mathbf1_{\{\Omega(n)\ {\rm even}\}}\right).
 \end{aligned}
$$
Here $O_v,E_v$ are the limiting means of the odd and even parts of $Q_v$, both positive for the choices below. Thus $Q_v^*$ gives equal total mass in the limit to both parities, and agrees with $F$ at primes. Our index $v$ is the **reciprocal** of the exponent on $X$.

Define a discrepancy by maximizing over the two label functions on the finite set of relevant centers.
$$
          \mathcal J_k(Q,c)=\max_{G_+,G_-}\langle Q-cH,f_k\rangle .
$$
For each row of the table,
$$
              \boxed{\liminf_X\big(\mathcal J_k(Q,c)+K P_X\big)>m.}   \tag{2}
$$

| $k$ | $v$ | $Q$ | $c$ | $K$ | $m$ |
|---:|---:|:---|---:|---:|---:|
| 20 | 5.80 | $Q_v$ | 3.25648 | 14.86 | 0.000241 |
| 20 | 5.80 | $Q_v^*$ | 3.2571 | 14.86 | 0.0000507 |
| 64 | 5.84 | $Q_v$ | 3.279 | 46.63 | 0.000813 |
| 64 | 5.84 | $Q_v^*$ | 3.2795 | 46.63 | 0.0006609 |

The same two functions witness the lower bounds in all four rows simultaneously. Each $c$ exceeds the limiting mean of its weight. The maximum defining the statistic can be specified without a prime-pair count. Our proof chooses the witnessing functions using primes, including the prime at a tested entry when present. We do not claim that this selection hides the entry. A corresponding upper limit at or below $m$ for **one** discrepancy would establish $\liminf P_X>0$. The upper limit remains open.

## 2. The two losses at a common center

For this part use only the positive sign labels. For any nonnegative $J$ define
$$
  A_J(m)=\mathbb E_{i\in A}J(m-2^i),\qquad
  B_J(m)=\mathbb E_{j\in B}J(m-2^j).
$$
Let $R_J(m)$ be the one of these two counts matching $G_+(m)$ and $W_J(m)$ the other. Extend all functions by zero off their support, summing over the whole axis with factor $2/X$. In particular $\langle J,q\rangle=\tfrac12\sum_m(2/X)W_J(m)$.

For $0\le f\le H$ let $\alpha,x,y$ be as in [the joint estimate](SATURATED_STARTS.md#1-joint-estimate). By translating the center,
$$
 x=\langle R_f,W_f\rangle\le2\langle f,q\rangle,\qquad
 y=\tfrac12\big(\langle R_f,W_F\rangle+\langle W_f,R_F\rangle\big)
       \le b+t,\qquad t=\tfrac12\langle W_f,R_F\rangle .
$$
These inequalities use $R_f\le1$. Cauchy and the bound on [the prime second moment](SATURATED_STARTS.md#3-removing-periodic-terms) give
$$
       t^2\le \tfrac12\|W_f\|^2\cdot
             \tfrac12(\|A_F\|^2+\|B_F\|^2)
           \le 5.841\langle f^2,q\rangle .                            \tag{3}
$$
Indeed $W_f^2\le W_{f^2}$ by averaging and the second factor is $\int d\,d\nu_F$. Using the same label for both ends is essential to these charges.

## 3. The area of the selected grids

For $k=20,64$ we use respectively $\epsilon=0.00018,0.000000001$. For every $0\le q\le1$ and $0\le f\le(1-q)^k$,
$$
             f^2+4fq+(k-4)f^2q\le f+\epsilon .                        \tag{4}
$$
For the proof, convexity in $f$ reduces it to checking zero and $f=s^k$, $s=1-q$. The latter requires
$$
       \epsilon-(3-4s)s^k-(k-3-(k-4)s)s^{2k}\ge0\qquad(0\le s\le1).
$$
An [integer certificate](check_saturated.py) checks the Bernstein coefficients on subintervals. With $n=2k+1$ the coefficient of index $i$ on the unit interval is
$$
 \epsilon-\frac{3\binom{k}{i-k}-\binom{k}{i-k-1}
                  +(k-3)\mathbf1_{i=2k}+\mathbf1_{i=n}}{\binom ni}.
$$
This follows by substituting $s=z/(1+z)$ and multiplying by $(1+z)^n$. Bisect when any coefficient is negative. Repeated averaging of adjacent coefficients gives the left and right boundary columns for the two halves, by the binomial identity for subdivision. The script clears common denominators, using 6 final intervals of depth at most 5 for the first case and 3 of depth at most 2 for the second.

Apply (4) with $f=f_k$. Indeed, if $a_1,a_2$ are the two proportions of exponents passing both signs at a start, then
$$
         f_k(n)=(a_1a_2)^{k/2}\le ((a_1+a_2)/2)^k\le(1-q(n))^k
$$
on the odd starts. Summing (4) there and using the bound for $x$ gives
$$
          \|f\|^2+2x+(k-4)\langle f^2,q\rangle\le\alpha+\epsilon+o(1).
$$
Set $C=3.45$. Apply (1) of [the joint estimate](SATURATED_STARTS.md) and bound $2\alpha y$ by $2\alpha(b+t)$. Completing the square using (3) gives
$$
 \begin{aligned}
  2\alpha t-C(k-4)\langle f^2,q\rangle
         &\le \frac{5.841}{C(k-4)}\alpha^2,\\
  d_k\alpha^2&\le \alpha+\epsilon+2\alpha b/C+o(1),\qquad
  d_k=3+\frac1C-\frac{5.841}{C^2(k-4)} .
 \end{aligned}
$$
The positive root at $b=0$ is less than $a_k=0.307006,0.304723$ respectively. Since $d_ka_k>1$ and $2/(Cd_k)<0.178$, replacing $a_k$ by $a_k+0.178b$ bounds the positive root for every $b\ge0$. This proves (1).

## 4. An arithmetic consequence

For each sign choose $G_\sigma(m)=A$ if any $m-\sigma2^i$ with $i\in A$ is prime in $I$, and $B$ otherwise. Write $b_+,b_-$ for the two prime losses, with $b=b_+$. For either sign only high exponents incur loss. Each such incidence at a prime can be charged to at least one pair of primes at the specified difference, in the appropriate order. The number of pairs with indices is $2X|A||B|P_X/Y^2$. Therefore
$$
           b_\sigma\le\frac{|A|}Y P_X,\qquad
           b_++b_-\le 0.722 P_X .
$$
In the second inequality use $|A|\le Y/(4\log2)$. By the union bound, summing the two sign losses over the $k$ sampled exponents,
$$
        \langle F,f_k\rangle\ge1-k(b_++b_-)-o(1).
$$
In particular, for any $Q\ge F$ and fixed $c\ge0$ the chosen functions give
$$
   \langle Q-cH,f_k\rangle
        \ge 1-ca_k-0.722(k+0.178c)P_X-o(1).                           \tag{5}
$$

For the means use [the layer integrals](RECTANGLE_WEIGHTS.md#1-densities-of-the-individual-layers). Only one through five prime factors can occur for sufficiently large $X$ at either value of $v$. With step $1/100000$ and upward rounding of each increment to a multiple of $10^{-14}$, the monotone upper sums give
$$
 \begin{array}{c|cc}
 v&O_v+E_v\ \text{at most}&2O_v\ \text{at most}\\ \hline
 5.80&3.25647763207785&3.2570915570255\\
 5.84&3.27893605748615&3.2794866441626
 \end{array}
$$
Both weights majorize $F$. Substitution into (5) proves (2) with strict room in each row.

The [Lean file](SaturatedChecks.lean) verifies finite algebra and margins. The [script](check_saturated.py) also checks the common-center charges over all label functions on a nine-point cycle. Neither check gives an upper bound for the arithmetic discrepancies.
