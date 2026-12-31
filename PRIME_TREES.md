# Trees of primes with prescribed bands

The [three-corner argument](THREE_CORNERS.md) extends to an arbitrary fixed finite rooted tree. Its edges may be assigned in advance to either of the two exponent bands. In particular the colors along a path can alternate.

## 1. Counting embeddings

Use $I,Y,A,B,W,b,\mathcal V,d_C,\lambda_C$ and the trimmed bands from [the normalization](THREE_CORNERS.md#2-normalization). Fix a tree with $s\ge1$ edges, directed away from its root. Give each edge $e$ a color $C_e\in\{A,B\}$. Let $a$ edges have color $A$ and $d=s-a$ have color $B$.

An embedding assigns a prime $n_v\in\mathcal V$ to each vertex. For each edge $e=(v,v')$, if $n_v\equiv r_t\bmod W$, require
$$
 n_{v'}=n_v+2^{i_e}-2^{k_e},\qquad
               i_e\in (C_e)_t,\quad k_e\in C_e'.
$$
All $2s$ indices must have pairwise distances at least two, even across unrelated edges. The vertices of the tree are labeled.

Every two vertices get distinct primes. Indeed their difference is the sum along the unique path of distinct powers with coefficients $\pm1$, and the largest term dominates. Each edge determines its two indices uniquely. More generally a signed sum with distinct indices at pairwise distance at least two determines its entire signed digit string. If the number is even the lowest digit is zero. If odd the digit is $1$ or $-1$ as determined modulo four, since the next digit is zero. Subtract the digit and divide by two. Induction on the length of the expansions proves uniqueness, including for negative numbers. A difference of two adjacent powers is itself a signed power. Thus no path of length at least two in such an embedding gives a difference of two powers.

Let $H_T$ denote the number of embeddings and put
$$
       T_{X,w}(T)=\frac{H_T}{N\prod_{e} d_{C_e}\lambda_{C_e}} .
$$
With $0^0=1$, we have
$$
 \begin{aligned}
  \liminf_{w\to\infty}\liminf_{X\to\infty}T_{X,w}(T)&\ge1,\\
  \liminf_{w\to\infty}\liminf_{X\to\infty,\ X\in\mathcal S}T_{X,w}(T)
            &\ge\frac{s^s}{a^a d^d}
          &&\text{if }P_X\to0\text{ on }\mathcal S .                 \tag{1}
 \end{aligned}
$$
For equal numbers of the two colors the second lower bound is $2^s$.

## 2. Proof by resampling

Start at a uniformly chosen root in $\mathcal V$. Take the edges in any order with the parent already visited. For each one use independent fresh choices in the [two-step sampling rule](THREE_CORNERS.md#3-count-from-a-uniformly-chosen-prime), conditional on the prime at its parent. Do not reject any samples during this procedure. The stationarity calculation there shows inductively that every parent has uniform marginal distribution, whatever the colors on the path so far.

Let $U_e$ be the normalized degree of the sampled center, $G$ the event of spacing and $g=\Pr(G)$. Every first choice has at most $6s$ forbidden indices and likewise for every second choice. The probability of a bad first choice is at most $6s/d_{C_e}$ and that of a bad second choice is at most $6s\,\alpha_{C_e}/\lambda_{C_e}$ by (3) in the three-corner note. Hence
$$
 g\ge1-6s\sum_e(1/d_{C_e}+\alpha_{C_e}/\lambda_{C_e}) .
$$
In the iterated limit $g\to1$. Cancellation of the sampled degrees and Hölder with $s+1$ factors give
$$
 T_{X,w}(T)=\mathbb E\left[\mathbf1_G\prod_e U_e\right],\qquad
       g^{s+1}\le T_{X,w}(T)\,\alpha_A^a\alpha_B^d.
$$
Always $\alpha_A,\alpha_B\le1+o_W(1)$. Under failure their sum is at most $1+o_W(1)$. For a fixed sum the product of powers on the right is maximized at proportions $a/s,d/s$, with the endpoint interpretation for a missing color. This proves (1).

## 3. Consequences and scale

For one sufficiently large fixed $w$ the lower bound gives $\gg_T X Y^{s-1}$ distinct assignments of primes. The same order is an upper bound even if one removes the residue restrictions while keeping spacing. For each assignment of the indices, the tree determines $s+1$ distinct offsets from the root. Each difference contains an exponent with coefficient $\pm1$ that can be summed freely before imposing spacing. The [sieve and order argument](THREE_CORNERS.md#5-sieve-estimates-and-the-local-benchmark) bounds the total by
$$
             O_T\left(Y^{2s}\,\frac{X}{Y^{s+1}}\right).
$$
Its local-factor computation applies as well. For the latter calculation one can first fix the root class. Along the tree the next parent class is the residue of the previous $k_e$ modulo $b$. To average a path difference, choose a deepest edge of that path. Its $k_e$ is free and none of the other edges of the path descends from it. Edges beyond the path sum out with total probability one in the unrestricted index sampling. Thus the local benchmark is again one.

For a path of length $s$ the endpoints determine the $2s$ signed digits. Assigning these digits to the ordered edges costs at most $(s!)^2$ choices. The result therefore gives $\gg_s XY^{s-1}$ distinct ordered prime **endpoint pairs**, each joined through primes in $I$ with the prescribed pattern of colors.

The exponent count is fixed before taking limits. These paths use differences within the specified band on each edge. Forcing one edge to join opposite bands would require a center admitting both kinds of hit, precisely the part of the original question still at issue.
