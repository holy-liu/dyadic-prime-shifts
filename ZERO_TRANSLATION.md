# The same arithmetic midpoint on both sides

The [mirrored tables](SYNCHRONIZED_TABLES.md) give pairs $n-h,n'+h$ and the difference $n'-n+2h$. We first check why setting $n'=n$ in those tables cannot give the desired lower bound. We then use one ordinary integer $n=dq$ with a prime column $q$ and an unrestricted row $d$ from the outset. We obtain a mean-square comparison for the full joint table, a signed criterion, and [simultaneous hits in the same cells](SAME_CELL_TABLES.md) with one possible extra prime factor.

The comparison does not prove positivity of the prime-prime entry. This is a working argument. See [the sampling estimate](MIDPOINT_SAMPLING.md) for the analytic input specific to this approach.

## 1. Two obstructions to taking the old diagonal

The earlier construction used $n'\equiv-n\bmod W$ with $n$ a unit and $3\mid W$. Equality would imply $3\mid n$. The two tables were also separated in size. Removing those restrictions still leaves a counting problem.

Write $Y=\log X$, $L=\lfloor(\log_2 X)/2\rfloor$, $K=\lfloor L/2\rfloor$, and use the interior displacements
$$
     \mathcal H=\{h=2^j-2^i:1\le i<K,\ K<j<L\}.
$$
They are distinct. For an arithmetic midpoint $n$ the outputs $n-h,n+h$ have difference $2^{j+1}-2^{i+1}$. Their common center in the original problem is $m=n+2^i+2^j$. The arithmetic midpoint and this representation center are different variables.

For any fixed $\beta>0$ the number of incidences with both outputs prime and $n$ free of primes below $X^\beta$ is
$$
 \sum_{h\in\mathcal H}\#\{n\in[X,2X): n-h,n+h\text{ prime},\
                         P^-(n)\ge X^\beta\}\ll_\beta X/Y.         \tag{1}
$$
Use the [three-position upper bound](FACTOR_RECTANGLES.md#2-two-elementary-moment-bounds) at $-h,0,h$, with a fixed sieve exponent smaller than $\min(\beta,1/8)$. The singular factors cost at most a fixed power of $G(h)=h/\varphi(h)$. Their average is bounded by the order calculation there. This gives $O_\beta(X/Y^3)$ per displacement on average. In particular the same-midpoint restriction to products of two primes each at least $X^{1/8}$ loses the required order of magnitude even if we count every available hit.

In fact **any** set of $o(X)$ midpoints costs $o(X)$ hits. Put $R(n)=\sum_{h\in\mathcal H}\mathbf1_{\mathbb P}(n-h)\mathbf1_{\mathbb P}(n+h)$. We have $\sum_{X\le n<2X}R(n)^2\ll X$. The diagonal follows from the two-position bound. Off the diagonal use four positions and Hölder, so it suffices to bound every fixed moment of $G(h-h')$ and $G(h+h')$ over distinct labels, taking absolute values in $G$.

For $0<|d|\le2\sqrt X$ first discard primes above $Y^2$, changing $G(d)^b$ by a bounded factor for fixed $b>0$ since $d$ has $O(Y)$ prime divisors. Discard the factor two at bounded cost. Expand over odd squarefree $s$ supported on the remaining primes, with coefficients at most $D_b^{\omega(s)}/s$ for a constant $D_b$. For fixed $i,j,i'$ the congruence $h\pm h'\equiv0\bmod s$ puts $j'$ in at most one class modulo $\operatorname{ord}_s(2)$. The cost is $O(1/\operatorname{ord}_s(2)+1/Y)$, counting $s=1$ separately. For the first term use the convergent series in [the earlier order bound](FACTOR_RECTANGLES.md#2-two-elementary-moment-bounds). For the second the coefficient sum is at most $\prod_{\ell\le Y^2}(1+D_b/\ell)\ll_b(\log Y)^{O_b(1)}$, giving $o(1)$ after division by $Y$. This proves the moment assertion, and Cauchy–Schwarz proves the claim about $o(X)$ midpoints.

## 2. Four counts at zero translation

Use $I_*=[X+2\sqrt X,2X-2\sqrt X)$ and
$$
             U_h=\mathfrak S(2h)X/Y^2,\qquad
 \mathfrak S(2h)=2\prod_{\ell>2}\left(1-\frac1{(\ell-1)^2}\right)
                    \prod_{\ell\mid h,\ \ell>2}\frac{\ell-1}{\ell-2}
$$
with prime indices $\ell$. This is the normalization of [the sampling estimate](MIDPOINT_SAMPLING.md) with $W=2$, $a=1$. Let $P$ mean prime and $S$ mean a product of two distinct primes, both at least $X^{1/8}$. For $a,b\in\{P,S\}$ put
$$
       T_{ab}(h)=\frac1{U_h}
         \#\{n\in I_*: n-h\text{ has type }a,\ n+h\text{ has type }b\}.
$$

All four counts are uniformly bounded by the two-position sieve. The midpoint target is equivalent to
$$
                       \liminf_X\mathbb E_{h\in\mathcal H}T_{PP}(h)>0.       \tag{2}
$$
Indeed the endpoint changes cost $O(\sqrt X\,Y^2)$, and doubling the labels omits just the first low index and the first high index. Their $O(Y)$ pairs cost $O(X\log Y/Y)$ by the upper sieve and $G(d)\ll\log Y$. The normalization $\mathfrak S$ is bounded below and has bounded mean square by the order estimate. Removing it preserves the positive lower-bound question by Cauchy–Schwarz and boundedness of $T_{PP}$.

For all sufficiently large $X$ and every label the [untrimmed first row](MARKED_SIEVE.md#4-removing-the-balanced-end-and-marked-factors) gives
$$
               T_{PP}+T_{PS}\ge c,\qquad T_{PP}+T_{SP}\ge c,
               \qquad c=0.2139.                                  \tag{3}
$$
Here we use the lower coefficient before the balanced-end and marked-factor deletions. The [integer check](check_rectangles.py) bounds it below by $0.213947$. The shifts are $\pm2h$ and $2h\le2^L\le\sqrt X$. Moving to $I_*$ from the shifted variable discards $O(\sqrt X)$ integers per label, absorbed by the slack. The test does not need the smaller factor to be bounded away from the balanced end.

## 3. Prime columns carrying both outputs

For $q$ prime with $q\nmid h$ in the interval
$$
                     \exp(\sqrt Y)<q\le X^{1/4}
$$
let $T^{(q)}_{ab}(h)$ be the same count with $n=dq$, multiplied by $q-2$ and still divided by $U_h$. Both outputs are tested at the **same** $d$ and $q$. Let $\mathbb E_q$ use probabilities proportional to $1/(q-2)$ over these primes for each $h$. Their sum $H_h$ is $(1/2+o(1))\log Y$ uniformly by Mertens. Primes in the interval dividing $h$ have negligible total reciprocal weight.

By (1) of [the mean-square comparison](MIDPOINT_SAMPLING.md), uniformly for each label and each entry,
$$
             \mathbb E_q|T^{(q)}_{ab}(h)-T_{ab}(h)|^2
                               \ll T_{ab}(h)/H_h.                  \tag{4}
$$
In particular (2) is equivalent to $\liminf_X\mathbb E_h\mathbb E_q T^{(q)}_{PP}(h)>0$. This is a comparison at the original scale, even though $d$ may have many prime factors. It allows a bounded total reciprocal weight of exceptional columns for any fixed absolute tolerance. It does not imply that one can restrict $d$ to primes.

For either sign, uniformly for every $h$, all but a bounded total reciprocal weight of columns have the following property. There are at least $0.21\,U_h/(q-2)$ different rows $d$ with the prescribed output prime and the other output of type $P$ or $S$. This follows from (3) and (4), with the same good prime columns for both signs. The two sets of rows need not intersect. The [table extraction](SAME_CELL_TABLES.md) keeps a true prime column and one true prime output jointly for a growing number of labels.

## 4. An obstruction to persistent separation

Write $A=T_{PP}, B=T_{PS}, D=T_{SP}, F=T_{SS}$ and use the same letters with superscript $(q)$ for a column. Define
$$
                \mathcal D_X=\mathbb E_h\mathbb E_q
                (A^{(q)}F^{(q)}-B^{(q)}D^{(q)}).
$$
The sign measures association on the four retained types. There is no normalization by the total retained mass in this determinant. By (4), boundedness of the four unmarked entries and Cauchy–Schwarz,
$$
        \mathcal D_X=\mathbb E_h(AF-BD)+O((\log Y)^{-1/2}).
$$
Since $BD\ge (c-A)_+^2\ge c^2-2cA$ and $F$ is bounded, failure along any sequence with $\mathbb E_h A\to0$ forces
$$
           \limsup\mathcal D_X\le -c^2=-0.04575321                 \tag{5}
$$
along that sequence. A sufficient condition for the original target is therefore
$$
                         \liminf_X\mathcal D_X>-0.04575321 .
$$
The separation is also typical in the harmonic column measure under failure. For each fixed $0<\epsilon<c$, the proportion of $(h,q)$ with $A^{(q)}>\epsilon$ or $\min(B^{(q)},D^{(q)})<c-\epsilon$ tends to zero along the sequence. Use (3), (4) and Markov's inequality.

For clarity about what is still being counted, fix $h,q$, let $P_\pm(d),S_\pm(d)$ denote the two indicators at $dq\pm h$ with $dq\in I_*$ and put
$$
           Z_\pm(d,e)=P_\pm(d)S_\pm(e)-S_\pm(d)P_\pm(e).
$$
Expanding gives
$$
 A^{(q)}F^{(q)}-B^{(q)}D^{(q)}
   =\frac{(q-2)^2}{2U_h^2}\sum_{d\ne e} Z_-(d,e)Z_+(d,e).
$$
The terms with $d=e$ vanish identically. This is an off-diagonal sum over rows, but the expansion still contains a prime pair on one row in its positive term. The new estimate (4) controls the effect of conditioning on a column. It cannot by itself exclude (5). In particular there is no inference from two large marginal counts to a positive overlap.
