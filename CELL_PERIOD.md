# Computing the conditional maximum over center classes

We give the finite calculation for [the local second moment](CENTER_CELLS.md#3-a-two-parameter-lower-bound). The full exponent period is very large. We keep the individual center classes for a few primes and evaluate the other primes by a positive series grouped by multiplicative order. This keeps the mean square term even in cells omitted from the calculation of the correction.

## 1. Conditioning

Let $W$ be the product of the primes through $50000$, $b=\log 2$ and
$$
    H_W(t)=\mathbb E_{\rm odd}\max(R_W^2,t R_W)
$$
in the notation of [the application](CENTER_CELLS.md#3-a-two-parameter-lower-bound). For an odd prime $p$ put $d_p=\operatorname{ord}_p(2)$. Use a set $S$ of odd primes dividing $W$ and set
$$
   Q=\prod_{p\in S}p,\quad \Phi=\varphi(Q),\quad
   R=\operatorname{lcm}_{p\in S}d_p,\quad G=Q/\Phi .
$$
At $a\bmod Q$, let $E_a$ be the subset of $i\bmod R$ for which $a-2^i$ is prime to $Q$, using the powers modulo the odd $Q$. For $g\mid R$ let $n_{a,g,j}$ count the indices in $E_a$ congruent to $j\bmod g$. We have
$$
 \begin{aligned}
     r_a&=\mathbb E(R_W\mid a)=G\,|E_a|/R,\\
     s_a&=\mathbb E(R_W^2\mid a)=
             \frac{G^2}{R^2}\sum_{g\mid R} z_g\,g
                                      \sum_{j\bmod g} n_{a,g,j}^2.      \tag{1}
 \end{aligned}
$$
The weights are positive or zero. With $T$ the remaining odd primes in $W$, define
$$
     C_T=\prod_{p\in T}\frac{p(p-2)}{(p-1)^2},\quad
     d(U)=\operatorname{lcm}_{p\in U}d_p,\qquad d(\varnothing)=1,
 \quad
     z_g=C_T\sum_{\substack{U\subseteq T\\(d(U),R)=g}}
               \frac{1}{d(U)}\prod_{p\in U}\frac1{p-2}.
$$

Indeed averaging the local normalized indicator at one exponent over a new center class gives one. For the square, average two independent exponent indices over the full period. At a prime $p\in T$ the local factor after averaging the center is
$$
           \frac{p(p-2)}{(p-1)^2}
                   \left(1+\frac{\mathbf1_{d_p\mid i-i'}}{p-2}\right).
$$
Expand over the subsets $U$. For two specified residues of $i,i'$ modulo $R$, the conditional probability of $d(U)\mid i-i'$ is $g/d(U)$ if those residues agree modulo $g=(d(U),R)$, and zero otherwise. This proves (1).

Hence for any $0\le s_a'\le s_a$,
$$
                  H_W(t)\ \ge\ \frac1Q\sum_{a\bmod Q}
                         \big(s_a'+(t r_a-s_a')_+\big).                \tag{2}
$$
We use (1) with lower bounds $z_g'$ for $z_g$ to define $s_a'$. For the first summand in (2), the unconditional average is exactly
$$
 \frac1Q\sum_a s_a'
    =\frac1R\sum_{g\mid R}z_g' g
           \sum_{\substack{0\le j<R\\g\mid j}}
                \prod_{p\in S}\frac{p(p-2+\mathbf1_{d_p\mid j})}{(p-1)^2}.
                                                                        \tag{3}
$$
To verify this, average the two allowed-position indicators over $a$. Their product times $G^2$ gives the displayed product for the exponent difference $j$. There are $R$ ordered pairs for each such difference. Formula (3) needs no list of masks $E_a$.

## 2. A finite lower sum

The calculation in [check_cells.py](check_cells.py) uses scale $10^{28}$ for real coefficients, rounding down at every division. In the expansion over $T$ it retains $d(U)\le200000$. Start with weight one at index 1. Adding a prime $p$ takes an existing weight $c$ at index $j$ to a contribution $c/(p-2)$ at index $\operatorname{lcm}(j,d_p)$, keeping the old weight as well. A term exceeding the cutoff can never return. For speed, for $k=d_p>64$ we generate the indices giving a new index $kt$ by
$$
     \operatorname{lcm}(k,j)=kt\quad\Longleftrightarrow\quad
       j=g t,\quad g\mid k,\quad (k/g,t)=1
                         \quad\text{for some }g .
$$
Here $g=(j,k)$ is unique. Finally divide by the index $d(U)$, collect by its gcd with $R$, and multiply by the lower approximation to $C_T$. This gives $z_g'$.

For the second summand of (2), the mask $E_a$ can be generated one prime at a time. Among the $p$ choices for $a\bmod p$, exactly $p-d_p$ delete no positions and each of the $d_p$ residue classes of exponents is deleted once by the other choices. Circular rotation of a mask permutes the options at every later prime and preserves all the sums of squares in (1). We may store its largest circular rotation with the total multiplicity. We also omit any mask that cannot reach the final size limit even if every remaining prime deletes $R/d_p$ positions. This discards only nonnegative **corrections** in (2). The whole mean (3) is retained.

Fix a cutoff $t_0$ and a rational $\ell_0\le t_0$. Use the masks retained with $\ell_0 r_a>s_a'$ to form a set of classes $D_0$. For every $t\ge t_0$ the lower bound from (2) is at least
$$
   \frac1Q\sum_a s_a'
       +\frac1Q\sum_{a\in D_0}(\ell_0 r_a-s_a')
       +(t-t_0)\frac1Q\sum_{a\in D_0}r_a.                             \tag{4}
$$
This is a lower bound even if using the exact $s_a$ would change which term wins in some cells. We take the maximum only after a lower bound for the square term has been inserted.

## 3. Values

For $t_0=b/2$ take the ordered list
$$
                3,5,7,13,17,11,31,41,19,73,37,109
$$
with $R=360$, keeping final mask sizes through 37. The rational cutoff uses the lower logarithm approximation in [check_critical.py](check_critical.py), rounded down at the indicated scale. The first two terms and the coefficient of $t-t_0$ in (4) exceed, respectively,
$$
              1.278488746030,\qquad
              0.001194748848,\qquad
              0.015136685862.
$$
The last number times $b/2$ exceeds $0.0052459755$. For $t_0=b$ use the first eight primes of this list, $R=120$ and no size restriction. The first two terms together exceed $1.3027620727$. These are the constants in [the conditional projection result](CENTER_CELLS.md#3-a-two-parameter-lower-bound).

The script checks a smaller example by direct counting on all $23205$ classes for the odd part $3\cdot5\cdot7\cdot13\cdot17$. It compares several choices of $S$ for the second moment and verifies the maximum with all five primes in the mask. This checks the finite algorithm. The asymptotic step on the primes is in the accompanying proof.
