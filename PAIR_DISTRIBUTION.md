# Upper sieve for the two ranges of differences

We detail the input used in [the estimate for opposite directions](TWO_DIRECTIONS.md). The residues in the sieve can grow with the interval. Our analytic input for the long moduli is [Lichtman, Proposition 5.2](https://arxiv.org/pdf/2309.08522#page=20). For the arrangement of the three factors we use the approach of [Pascadi, Proposition 5.2 and Lemma 5.3](https://arxiv.org/pdf/2505.00653#page=24), giving our own finite covering argument for the parameters here.

Write $I=[X,2X)\cap\mathbb Z,\ Y=\log X$, and
$$
 {\mathfrak S}(k)=
    \prod_{p>2}(1-(p-1)^{-2})\prod_{p\mid k,\ p>2}(1+1/(p-2)).
$$
For nonzero even $k$ put $T(k)=Y^2\#\{n,n+k\in I\cap\mathbb P\}/(2X)$. We use
$$
          T(k)\le (2/\chi+o(1)){\mathfrak S}(k)                       \tag{1}
$$
uniformly in the respective rows of the table.

| Maximum absolute shift | $\chi$ | $\alpha$ | $w$ | $u$ |
|---|---:|---:|---:|---:|
| $X^{1/4}$ | 0.588 | 0.2501 | 0.700 | 0.436 |
| $\sqrt X$ | 0.583 | 0.5001 | 0.715 | 0.414 |

The following proof includes the application to a prime variable and the passage from a distribution estimate to (1). We can take $k$ positive by interchanging the two primes. Either sign of the residue in the distribution estimate is allowed.

## 1. The supports fit into three factors

Suppose $t_1\ge t_2\ge\cdots\ge0$ is a finite list, with
$$
               \sum_{i<j}t_i+3t_j\le1\qquad(j\text{ odd}).           \tag{2}
$$
The same inequalities with $2t_j$ hold at **all** indices by monotonicity. For every $a\in[0,w]$ there is a partition into three groups with sums at most
$$
             a,\quad b,\quad 1-a-b,\qquad
             1-w\le b\le u,\quad b\le1-a.                            \tag{3}
$$

With two bins whose total remaining capacity is the initial capacity one minus all previous entries, we may always place the next entry by the inequalities with factor two. If $a\ge1-u$, take $b=1-a$ and use this rule. Otherwise, if $t_1\ge1-w$, set $b=t_1$ and place the first entry there. This works as $t_1\le1/3<u$ and $a<1-u$. Distribute the rest between the other two bins.

It remains to treat $t_1\le1-w,\ a<1-u$. First use capacities $a,u,w-a$. There is an excess $\Delta=w+u-1>1/9$. Once the next entry is at most $\Delta$, at least three times that entry remains in total, so a greedy placement suffices. Entries larger than $\Delta$ all occur in the first six positions since $9t_7\le1$.

Here are details of the [finite covering check](check_bidirectional.py) for these six positions, padding with zeros. It starts at $[0,1-w]^6$ in units of $10^{-4}$. Use the lower endpoints in the prefix sums of (2) and their even-index versions with coefficient two, rounding upper endpoints upwards. Decrease later upper endpoints by monotonicity if necessary. Ignore a suffix whose upper endpoints are at most $\Delta$. For every allocation of the remaining entries, let $e_1,e_2,e_3$ be their sums of upper endpoints. If $e_1\le u$, this placement covers $y=\min(a,w-a)$ in the entire interval $[e_2,w-e_3]$. The union must cover $[0,w/2]$. If it does not, bisect the longest of the active sides and use monotonicity again. The two rows take 365 and 511 boxes, with none unresolved.

Follow the resulting placement in order. Stop when the second bin first reaches $1-w$, or the third plus $a$ first reaches $1-u$. In the first case freeze the second at its used amount $b$. The third still fits in $1-a-b$ since $b\le u$. In the second case freeze the third at its used amount $c$ and set $b=1-a-c$. This lies in $[1-w,u]$ and accommodates the earlier second-bin entries. Finish in the two unfrozen bins. If neither event occurs, take $b=1-w$. This proves (3).

## 2. Applying the convolution estimate

Use two ordinary upper linear sieve weights on disjoint sets of primes not dividing $2k$. The small primes $p<X^c$ have level $X^\eta$, and $X^c\le p<z=X^{\chi/2}$ have level $X^\chi$, where $0<\eta<10^{-8}$ and $0<c<\eta/4$ are fixed. Let $\lambda$ be the convolution of these two weights. On the large-prime part $e=p_1\cdots p_j$ the primes are strictly decreasing and $t_i=\log p_i/(\chi Y)$ satisfy (2), with weight $(-1)^j$. See [the standard linear sieve support in (3.1)](https://arxiv.org/pdf/2109.02851#page=9).

For an interval $I'\subset I$ and any fixed $A$ the estimate we need is
$$
 \sum_q\lambda(q)\sum_{l\in I'}\Lambda(l)
 \left(\mathbf1_{l\equiv -k\bmod q}
       -\frac{\mathbf1_{(l,q)=1}}{\varphi(q)}\right)
                  \ll_{A,c,\eta}XY^{-A}.                              \tag{4}
$$

Take an input with a variable of dyadic size $N=X^n$, where $10^{-7}\le n\le 1/3+2\cdot10^{-7}$, and complementary variable of size $M$ with $NM\asymp X$. The assumptions on coefficients are checked in §3. Choose $a=(n-4\cdot10^{-8})/\chi$ in (3) and allocate the large primes in the modulus by that result. Attach the whole small-prime part to the second group. Write $A_i=\log_X Q_i$ for the three dyadic sizes of the resulting moduli.

Ignoring for the moment the small exponents $4\cdot10^{-8},\eta$ and dyadic endpoint errors, we have $A_1\le n,\ A_2\le B=\chi b,\ A_3\le\chi-n-B$. The three exponents in [Proposition 5.2](https://arxiv.org/pdf/2309.08522#page=20), with $\theta=7/32$, satisfy
$$
 \begin{aligned}
 2n+A_2+2A_3 &\le (1+w)\chi,\\
 \alpha\theta+n+A_1+5A_2+2A_3 &\le\alpha\theta+(2+3u)\chi,\\
 2\theta(n+A_3-A_2)+n+A_1+5A_2+2A_3
           &\le(2+2\theta+(3-4\theta)u)\chi .
 \end{aligned}
$$
The three right sides fall short of $1,2,2$ respectively by more than $0.00015$. This allows for $4\cdot10^{-8}$ extra in $A_3$, $\eta$ extra in $A_2$ and $O_c(1/Y)$ throughout. The first group actually has $A_1\le n-4\cdot10^{-8}+O_c(1/Y)$. Thus we can take the small parameter of that proposition to be $10^{-9}$. The absolute value of the residue is below $X^\alpha$. If the available spectral parameter is smaller than $7/32$, the third condition still holds by interpolation between zero and $7/32$, since the second inequality already bounds the expression at zero.

For the separation into three coefficient sequences, put each large prime into a dyadic interval and select one admissible tuple in each nonempty box for the allocation. There are at most $\chi/c$ entries, so the same assignment of positions throughout a box changes exponents by $O_c(1/Y)$. Also subdivide each group product dyadically. The prime order restrictions and inequalities (2) separate at a cost $Y^{O_c(1)}$. In detail, compare each integer product with the threshold halfway between consecutive integers giving the same cutoff. Take logarithms and round each term to multiples of $X^{-10}$. The margin exceeds the total rounding error, as the products under comparison are $O_c(X^2)$ on a box containing an admissible tuple. On a cyclic group of size $O_c(X^{11})$ large enough to avoid wraparound of these sums, expand the interval condition in characters. Its normalized Fourier coefficients have absolute sum $O_c(Y)$ by the geometric sum bound. Prime ordering works by separating integer differences in the same way. Each term factors across the groups. The small-prime component is uniquely determined in its group. Within every group restrict the large primes to be distinct, leaving bounded multiplicity by unique factorization. Rescale by this constant. The coefficients now satisfy the three one-boundedness and coprimality requirements. Empty products are allowed.

## 3. From convolutions to primes

We give the reduction to make explicit which uniformity in the residue is used. It follows the proof of [Lichtman's Theorem 1.7, §§3 and 5](https://arxiv.org/pdf/2309.08522#page=9).

First impose $P^-(l)>z_0=X^{1/(\log\log X)^3}$. Primes under consideration already satisfy it. Prime powers with exponent at least two cost $O(X^{1/2+o(1)})$, since $l+k$ is nonzero, $\tau(l+k)=X^{o(1)}$, $|\lambda(q)|\le1$ and $\sum_{q\le X}1/\varphi(q)\ll Y^2$. Expand $\Lambda$ by the threefold Heath-Brown identity with the Möbius variables truncated at $(2X)^{1/3}$. This uses at most six variables, at most three of them Möbius variables, and free variables with a logarithm on one. The roughness condition applies separately to every variable.

Work in dyadic boxes further subdivided into intervals of relative width at most $Y^{-J}$ for a large fixed $J$. The product boxes meeting an endpoint of $I'$ cost arbitrarily little on a logarithmic scale by increasing $J$. Indeed, the resulting integers lie in two strips of combined length $O(XY^{-J})$ up to endpoint rounding. Their absolute weights are bounded by a fixed divisor power times $O(Y)(\tau(l+k)+Y^2)$. Use Cauchy and full-interval divisor moments, also for the translated variable. Relative partitions can use real endpoints, including for short ranges.

If one variable has dyadic length $N$ in §2, use it as the first sequence and collect the others in the complementary sequence. Split the latter into boundedly many dyadic intervals. A logarithm can be divided by $O(Y)$. The complementary coefficients are bounded by a fixed divisor power. Truncate at a sufficiently large power of $Y$ and rescale. The discarded tail is controlled by inserting an extra divisor power divided by a large log power and using the same divisor moments. These two rescalings are paid for by the arbitrary log saving in the proposition.

We record the [Siegel–Walfisz requirement (2.2)](https://arxiv.org/pdf/2309.08522#page=9) for the first sequence. For a free variable or a Möbius variable the condition without the rough restriction is as in the cited definition, also on subintervals by subtraction and partial summation. To impose roughness, convolve the constant function with the Möbius function restricted to squarefree $z_0$-smooth integers in the free case, and convolve the Möbius function with the indicator of all $z_0$-smooth integers in the Möbius case. The identities follow at each prime. For the smooth factor $d\le N^{1/2}$ use the unrestricted condition at scale $N/d$, retaining the auxiliary coprimality condition on each factor. The reciprocal sum costs $O(Y)$. For $d>N^{1/2}$ the sum of reciprocals is $O_A(Y^{-A})$ for all fixed $A$, by the Rankin bound
$$
 N^{-1/(2\log z_0)}\prod_{p\le z_0}
                 (1-p^{-1+1/\log z_0})^{-1}.
$$
The product is at most a log power by Mertens. Trivial counting in the complementary factor suffices for this tail. This verifies the hypothesis, so Proposition 5.2 and §2 give (4) for these boxes.

If no variable has such length, there are one or two long free variables. All the other variables together have product at most $O(X^{6\cdot10^{-7}})$. Fix their values. To remove the rough restrictions from the long free variables use the two adjacent Bonferroni cutoffs at $(\log\log X)^2+O(1)$ on primes at most $z_0$. The divisors in these cutoffs are at most $X^{o(1)}$. The omitted product-model mass has arbitrary logarithmic saving by $(\sum_{p\le z_0}1/p)^j/j!$ at either such order $j$. This applies separately to the progression and its comparison count. At a fixed modulus one omits its prime divisors in the product model since both counts require units. For two variables the lower bound follows by replacing each upper factor in turn by its difference from the lower factor and subtracting the two losses from the upper product. Thus the same savings apply. Free logarithms are treated by partial summation.

For one long variable, after taking out a divisor from the cutoff, progression counting has discrepancy $O(\tau(q))$ from the coprime comparison. For two, after removing both divisors, use the rectangle estimate
$$
 \#\{i,j\text{ in the intervals}:ij\equiv h\bmod q\}
       -\frac1{\varphi(q)}\#\{i,j\text{ in the intervals}:(ij,q)=1\}
                         \ll q^{1/2+o(1)}
$$
for $(h,q)=1$. Noncoprime extracted factors contribute zero to both counts. For the estimate cancel full periods in either variable and expand the two remaining intervals on the residue group. Terms with a zero frequency cancel. For the others the [Weil bound for Kloosterman sums](https://arxiv.org/pdf/math/0101096#page=2) gives $\tau(q)\sqrt{q(m,n,q)}$. The comparison uses two Ramanujan sums divided by $\varphi(q)$, bounded by the same order up to $q^{o(1)}$ since $(m,q)(n,q)\le q(m,n,q)$. The normalized interval coefficients are $O(1/|m|)$ in the nonzero symmetric range. Summing the gcd factor costs at most $O(\log^2(2q)\sum_{d\mid q}d^{-3/2})$.

For the product-model comparison just used, counting units separately in the two intervals of original lengths $L_1,L_2$ contributes boundary errors $O(X^{o(1)}(1+L_1+L_2)/q)$ after division by $\varphi(q)$. Each long scale is at most $X^{2/3}$ up to constants in this case. For a single long interval the corresponding error is $O(X^{o(1)})$. The main terms scale by the reciprocal of each removed divisor. This justifies the Bonferroni remainder bounds above after summing, since the full main terms cost only $X$ times a log power. Finally the square-root errors, including the short variables and the cutoffs, cost
$$
           X^{6\cdot10^{-7}+3(\chi+\eta)/2+o(1)}<X^{0.89}.
$$
This proves (4).

## 4. Normalization

Sieve $l+k$ with $l$ prime in $I$. The product of the two upper divisor sums is nonnegative and equals one on the desired pairs. By (4), partial summation and removal of higher prime powers, the upper count is at most
$$
                (\operatorname{Li}(2X)-\operatorname{Li}(X))
                \sum_q\frac{\lambda(q)}{\varphi(q)}+o(X/Y^2).
$$
Indeed $q<X$ so all primes $l$ counted here are coprime to $q$. The prime number theorem with arbitrary log saving suffices in the comparison term.

Use the standard upper linear sieve on the independent product model with densities $g(p)=1/(p-1)$ away from $2k$ and zero at the deleted primes. See [Ford, Theorem LS](https://ford126.web.illinois.edu/Sieve_methods_notes_part6.pdf) and [the linear sieve functions and one-sided product condition](https://arxiv.org/pdf/2109.02851#page=8). Deleting primes only reduces inverse products. The bounds on the two pure sums multiply to give
$$
 \sum_q\frac{\lambda(q)}{\varphi(q)}\le
       \prod_{p<z}(1-g(p))\,(F(2)+o(1))(F(\eta/c)+o(1)).
$$
Here $F(2)=e^\gamma$ and $F(s)\to1$ as $s\to\infty$. By Mertens the product equals $(1+o(1))2e^{-\gamma}{\mathfrak S}(k)/\log z$, uniformly since $k$ has only boundedly many prime divisors above $z$. First take the upper limit for fixed $c,\eta$, then let $c\downarrow0$. This gives (1).
