# Three prime corners at a prescribed split

For all sufficiently large integers $X$ there are $\gg X\log X$ **distinct ordered prime triples** at three corners of the rectangles below. The unused corner and both origins can be required to be composite. Under failure of the [fixed split](README.md#the-question) the normalized lower bound for three prime corners rises from one to four.

The two edges share the same prime. The proof makes no independence assumption on primality. It leaves open whether either origin can be made prime often enough.

## 1. Geometry

Write $I=[X,2X)\cap\mathbb Z$, $Y=\log X$, $L=\lfloor(\log_2 X)/2\rfloor$, $K=\lfloor L/2\rfloor$, $A=[1,K]\cap\mathbb Z$, $B=[K+1,L]\cap\mathbb Z$ and $h_{ij}=2^j-2^i$. Use $i,k\in A$ and $j,l\in B$. Require all four indices to be pairwise at distance at least two. From $n$ form
$$
 \begin{aligned}
 p&=n+2^i-2^k,&q&=n+2^j-2^l,&r&=p+q-n,\\
 y&=n-h_{il},&z&=n+h_{kj}.
 \end{aligned}
$$
The two descriptions of the same rectangle are
$$
 \begin{pmatrix}n&q\\p&r\end{pmatrix}
 =
 y+\begin{pmatrix}h_{il}&h_{ij}\\h_{kl}&h_{kj}\end{pmatrix}
 =
 z-\begin{pmatrix}h_{kj}&h_{kl}\\h_{ij}&h_{il}\end{pmatrix},
 \qquad h_{il}+h_{kj}=h_{ij}+h_{kl}.                         \tag{1}
$$
A scalar acts on every entry. The four corners are distinct since $2^i-2^k$ and $2^j-2^l$ have different 2-adic valuations. The origins $y,z$ lie strictly outside the range of the four corners.

The counted primes are $n,p,q\in I$. They determine the indices uniquely. For example the valuation of $p-n$ gives the smaller index, its sign fixes the order and its odd part determines the gap.

## 2. Normalization

Choose $w\ge3$ and keep the primorial $W=\prod_{\ell\le w}\ell$ fixed while $X$ tends to infinity. Products indexed by $\ell$ are over primes. Put
$$
 c=W/2,\quad R=W/\varphi(W),\quad b=\operatorname{ord}_{W/2}(2),
 \quad r_t=c-2^t\bmod W,\quad 1\le t\le b .
$$
These $b$ classes are distinct units. For each band $C$ use its first $M_C=b\lfloor |C|/b\rfloor$ exponents, denoted $C'$, split into $C_t$ by the index modulo $b$. Set
$$
 d_C=M_C/b,\qquad \lambda_C=M_C R/Y .
$$
Every $C_t$ has size $d_C$. For fixed $W$, $d_C\asymp_W Y$ and $\lambda_C\to R/(4\log 2)$. The latter limit grows without bound with $w$.

Let $\mathcal V$ be the primes in $I$ in the union of the $r_t$ and $N=|\mathcal V|$. The prime number theorem in fixed progressions gives $N\sim bX/(\varphi(W)Y)$. Require $n\in\mathcal V$ and, when $n\equiv r_t$, require
$$
             i\in A_t,\quad j\in B_t,\quad k\in A',\quad l\in B'.
$$
Then $n+2^i,n+2^j\equiv c$, $p,z\equiv c-2^k$ and $q,y\equiv c-2^l$ modulo $W$. Both origins are eligible at every prime dividing $W$.

Let $H$ count the triples with the spacing in §1 and these restrictions. Define
$$
 \mathcal B=N d_A d_B\lambda_A\lambda_B,\qquad T_{X,w}=H/\mathcal B .
$$
For fixed $w$ the denominator is $\asymp_w XY$. In all double limits take the inner limit first.

**Theorem.** The following bounds hold, also if $r,y,z$ are required to be composite.
$$
 \begin{aligned}
 \liminf_{w\to\infty}\liminf_{X\to\infty}T_{X,w}&\ge1,\\
 \liminf_{w\to\infty}\liminf_{X\to\infty,\ X\in\mathcal S}T_{X,w}&\ge4
             &&\text{if }P_X\to0\text{ along }\mathcal S .             \tag{2}
 \end{aligned}
$$
Here $P_X$ denotes [the normalized cross-band count](README.md#the-question). One sufficiently large fixed $w$ gives the unconditional assertion at the beginning of this note. Even without class restrictions the number of triples is $O(XY)$ by §5. Thus the order of magnitude in the assertion is sharp.

## 3. Count from a uniformly chosen prime

For $m\equiv c\bmod W$ put
$$
 J_C(m)=\#\{a\in C':m-2^a\in I\cap\mathbb P\},\qquad
 U_C(m)=J_C(m)/\lambda_C .
$$
Use all such centers, including the possible strip above $2X$. Write $S_C$ for the set with $J_C>0$. Start at a uniform $n\in\mathcal V$. For an edge of color $C$ make two choices.

1. Choose $a$ uniformly from $C_t$ for $n\equiv r_t$ and set $m=n+2^a$.
2. Choose $a'$ uniformly from the $J_C(m)$ hits of this center. The next prime is $n'=m-2^{a'}$.

The first choice guarantees at least one hit. Every incident pair $(m,a)$ in the first step has probability $1/(Nd_C)$. Resampling the index uniformly at the same center preserves that law. In particular $n'$ is again uniform on $\mathcal V$. Summing the $J_C(m)$ equal probabilities at each occupied center gives
$$
 \alpha_C:=\mathbb E\,U_C(m)^{-1}
   =\frac{\lambda_C |S_C|}{N d_C}
   =\frac{bR}{YN}|S_C| .                                            \tag{3}
$$
The common prefactor is asymptotic to $W/X$. All centers lie in $[X,2X+\sqrt X)$ and hence $\alpha_C\le1+o_W(1)$.

If $P_X\to0$, then $|S_A\cap S_B|=o_W(X)$ since each shared center contributes at least one cross pair. Thus
$$
             \alpha_A+\alpha_B\le1+o_W(1),\qquad
             \alpha_A\alpha_B\le1/4+o_W(1).                         \tag{4}
$$

Take **two edges from the same prime** $n$, with independent choices conditional on $n$, using colors $A,B$ in that order. The sampled pairs of indices are $(i,k)$ and $(j,l)$. Denote the two values of $U_C$ by $U,V$. Let $G$ be the spacing event and $g=\Pr(G)$. There are at most three forbidden choices of $k$ near $i$, at most six of $j$ near $i,k$ and at most nine of $l$ near $i,k,j$. Hence
$$
 g\ge1-\frac{3\alpha_A}{\lambda_A}-\frac6{d_B}
         -\frac{9\alpha_B}{\lambda_B}.                               \tag{5}
$$
The conditional cost for the last choice is at most $9/J_B$. Its expectation is $9\alpha_B/\lambda_B$, without any independence between the center degrees.

The sampling probability of each outcome contains the factor $1/(J_AJ_B)$. Multiplication by $UV$ cancels it. Consequently
$$
 T_{X,w}=\mathbb E[{\bf1}_G UV],\qquad
             g^3\le T_{X,w}\,\alpha_A\alpha_B .                       \tag{6}
$$
For the inequality apply Hölder to the cube roots of $\mathbf1_G UV,1/U,1/V$. This is where using a shared root matters. Separate lower bounds for two unweighted means would not give a lower bound for their product on the same primes. Now (3)–(6) prove (2) before imposing the three compositeness conditions. The [tree extension](PRIME_TREES.md) uses the same sampling law along every edge of a tree.

## 4. One signed comparison for both orientations

In this section sum over all integers $n\in I$ in one of the $r_t$, using the same index restrictions and spacing as in §2. Require $p,q\in I$. The variable $n$ need not be prime. Let $\pi(v)=\mathbf1_{I\cap\mathbb P}(v)$. Put
$$
 D_{X,w}=\frac1{\mathcal B}\sum
  \left(\pi(n)-\frac{\pi(y)+\pi(z)}2\right)\pi(p)\pi(q).               \tag{7}
$$
For any fixed value of the two arm endpoints, replacing the three indicators in parentheses by the same constant gives zero term by term. The two subtracted counts follow the same pair of primes $p,q$ from the two origins in (1). Each tests two different cross differences simultaneously.

**Implication.** Along any sequence $\mathcal S$ with $P_X\to0$,
$$
 \liminf_{w\to\infty}\liminf_{X\to\infty,\ X\in\mathcal S}D_{X,w}
       \ \ge\ 4 .                                                   \tag{8}
$$
To see this, define $H_\pm(v)=\sum_{a\in A,b'\in B}\pi(v\pm h_{ab'})$. For either sign the subtracted count before normalization is at most
$$
       \sum_{v\in I\cap\mathbb P} H_\pm(v)^2 .
$$
Indeed one product uses $h_{ij},h_{kl}$ and the other uses them in the reverse order. Once these ordered index pairs and the origin are known, the remaining data are determined. Also
$$
 \sum_{v\in I\cap\mathbb P} H_\pm(v)=o(X),\qquad
 \sum_{v\in I\cap\mathbb P} H_\pm(v)^3\ll XY^2 .                       \tag{9}
$$
The first assertion uses failure. The second is proved below. Cauchy gives $o(XY)$ for the second moment, which is $o_W(\mathcal B)$ for each fixed $w$. This proves (8).

In particular a uniform upper limit strictly below four for (7) along arbitrarily large fixed cutoffs would prove the split. The same is true for $T_{X,w}$ alone, which tests **no prime pair with a cross-band displacement**. Indeed the two short edges are within bands and the third difference is a signed sum of four separated powers. The uniqueness argument in the [tree note](PRIME_TREES.md#1-counting-embeddings) excludes a two-power representation of the latter.

## 5. Sieve estimates and the local benchmark

We give the details for the upper bounds to distinguish loss of a prime condition from a change of normalization. Write $G(d)=|d|/\varphi(|d|)$ for $d\ne0$. For $s$ distinct offsets $e_a$ of size $O_s(\sqrt X)$, the [upper-bound sieve argument](FACTOR_RECTANGLES.md#2-two-elementary-moment-bounds) gives
$$
 \#\{v\in I:v+e_a\text{ prime for all }a\}
 \ll_s\frac{X}{Y^s}\prod_{a<a'}G(e_a-e_{a'})^s .                    \tag{10}
$$
We only need $s\le4$ here. For any fixed $s$ the same proof uses a sufficiently small fixed power of $X$ for the sieve cutoff, omitting the primes at most $2s$. In (10) one can also ask only that each integer have no prime factor below that cutoff.

Here is the averaging detail. If a nonzero difference $d$ has one exponent varying freely in a band, with coefficient $1$ or $-1$ on its power, then each fixed moment of $G(d)$ is bounded on average. A restriction on assignments can be inserted as an indicator. For primes bigger than $Y^3$ the cost is $1+o(1)$ since there are $O_s(Y)$ prime divisors. Separate the factor at two and expand the remaining product over odd squarefree $a$ supported on primes at most $Y^3$, with coefficients at most $C^{\omega(a)}/a$. For fixed other indices the probability of $a\mid d$ is at most
$$
       1/\operatorname{ord}_a(2)+O(1/Y)
$$
with order one at $a=1$. The errors sum to $o(1)$ by Mertens. The main series converges by the [order estimate](FACTOR_RECTANGLES.md#2-two-elementary-moment-bounds). For a product of a fixed number of such factors use Hölder. A free index may be different for different factors.

* In the third moment in (9), group by the number $u=1,2,3$ of distinct displacements. There are $O(Y^{2u})$ choices. Use (10) for $u+1$ positions. In the average, distinct displacements are chosen as separate index pairs under an inequality restriction. This costs $O(XY^{u-1})$ for each $u$ and proves (9).
* For unrestricted triples take offsets $0,2^i-2^k,2^j-2^l$. The bound summed over the four indices is $O(Y^4 X/Y^3)=O(XY)$. Adding any one of $r,y,z$ gives four distinct positions. Their nonzero differences still have a free exponent with coefficient $\pm1$. The total cost for each extra prime is $O(X)$, negligible compared to $\mathcal B$ for fixed $w$. In fact all three extra numbers can be required to have a prime factor below $X^\beta$ for any fixed $\beta>0$, by using a smaller sieve cutoff if necessary.

For comparison, consider the independence prediction corrected for congruences for the three positions $n,p,q$. For $\ell\nmid W$ let $\nu_\ell$ be the number of distinct residues of $0,2^i-2^k,2^j-2^l$ modulo $\ell$. Average
$$
       \mathfrak S_W=\prod_{\ell\nmid W}
           (1-\nu_\ell/\ell)(1-1/\ell)^{-3}                           \tag{11}
$$
over $t,i,j,k,l$ uniform in the choices in §2, inserting the spacing indicator and giving excluded tuples value zero. This average tends to one in the order of limits of (2). At noncollision primes the total factor is $1+O(1/w)$. For collisions repeat the expansion above with $(a,W)=1$. For each pair one of $k,l$ is free even after fixing $t,i,j$. The convergent sum over $a>1$ now tends to zero by removal of every fixed prime. The spacing exclusions have probability $o_W(1)$. These facts give both sides of the assertion.

At the primes dividing $W$ the three positions are all units. Thus the comparison uses density $(R/Y)^3$ on the chosen classes. Its total before the local correction is
$$
 \frac{bX}{W}\,d_A d_B M_A M_B(R/Y)^3\sim\mathcal B .
$$
The boundary strips have relative size $O(X^{-1/2})$. This proves that **one** is the local benchmark. It gives no upper estimate of the required strength for three actual primes.

## 6. What the result leaves open

The many triples in (2) can have both origins composite, even with a small prime divisor at each. The estimate $O(X)$ for a fourth prime is on the same scale as the target for the split and supplies no lower bound. The tree argument also permits a persistent concentration on disjoint sets of centers. A new input is needed to rule out the factor of four in (2) or (8).

The geometry is motivated by [the public discussion of the split](https://github.com/CGandGameEngineLearner/goldbach-proofs/discussions/6562), including [Neutron-ICEY's observation on sparse cycles](https://github.com/CGandGameEngineLearner/goldbach-proofs/discussions/6562#discussioncomment-20366916) and [cyanseek's work on binary positions](https://github.com/CGandGameEngineLearner/goldbach-proofs/discussions/6562#discussioncomment-20409753). The [finite Lean checks](CornerChecks.lean) and [exact enumerations](check_corners.py) cover portions of the argument. The asymptotic statements are written proofs.
