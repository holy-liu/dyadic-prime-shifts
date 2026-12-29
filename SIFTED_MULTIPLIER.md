# Restricting a centered band multiplier to integers without small prime factors

This is a way of passing from a law for **two divisor weights** to a law with **one prime**. The input is the pure divisor correlation on fixed residue classes. The key observation is that after removing the constant Fourier coefficient of a polynomial in the two band sums, the output on a divisor weight has little squared mass at integers coprime to a large fixed primorial. We prove this simultaneously for many translates.

## 1. Statement

Use $I=[X,2X)$, $Y=\log X$, the two exponent bands $A,B$ of [the fixed split](README.md#the-question) and the pair
$$
   \Xi_X(\xi)=\left(
    |A|^{-1/2}\sum_{i\in A}e(2^i\xi),
    |B|^{-1/2}\sum_{j\in B}e(2^j\xi)\right),\qquad e(x)=e^{2\pi i x}.
$$
For complex vectors on the integers use $\|v\|^2=\sum_n|v(n)|^2/(XY)$, $\widehat v(\xi)=\sum_n v(n)e(-n\xi)$ and $(\tau_h v)(n)=v(n+h)$. Fix $0<c<6/11$ and let $Z=Z_c$ be [the logarithmic divisor weight](RESIDUE_LAW.md#1-result). Let $p$ be a fixed polynomial in two complex variables and their conjugates. Define $R_X$ to be the Fourier multiplier with symbol
$$
     p(\Xi_X(\xi))-\int_0^1 p(\Xi_X(\alpha))\,d\alpha .
$$
In particular its Fourier coefficient at zero vanishes **exactly**. The result also holds with bounded varying coefficients and fixed degree.

Let $W=\prod_{p'\le z}p'$ be the primorial up to $z$, and let $\Pi_W$ multiply an integer vector by $\mathbf1_{(n,W)=1}$. For any set of shifts $\mathcal S_X\subset[-2\sqrt X,2\sqrt X]$ of size $o(Y)$, including or excluding zero, we have
$$
 \boxed{\displaystyle
  \lim_{z\to\infty}\limsup_{X\to\infty}
      \sup_{\sum_{h\in\mathcal S_X}|b_h|^2\le1}
        \left\|\Pi_W\sum_{h\in\mathcal S_X} b_h\tau_h R_X Z\right\|=0 .} \tag{1}
$$
The supremum is over complex coefficients. No distribution theorem at a growing primorial is used.

## 2. Reduction to a weighted sum of Fourier coefficients

By the triangle inequality it suffices to take one monomial of degree $v\ge1$, since centering kills constants. Write $\sum_k r_k e(k\xi)$ for the centered symbol. The nonzero coefficients are nonnegative counts times a common normalization $O_v(Y^{-v/2})$, and $r_0=0$. They are supported on $|k|\le v\sqrt X$. We have
$$
    \sum_k|r_k|\ll_v Y^{v/2},\quad
    \sum_k|r_k|^2\ll_v1,\quad
    \sum_k|r_k r_{k+d}|\ll_v Y^{-1}\quad(d\ne0).                      \tag{2}
$$
The last two bounds count representations of 0 and of a prescribed nonzero integer by $2v$ signed powers of two, respectively. Use [the count for an even number of letters](DELETION.md#3-counting-signed-powers). No cancellation between coefficients is needed.

Set $q_k=\sum_h b_h r_{k-h}$. Then the vector before projection in (1) is $\sum_k q_k\tau_k Z$. In its projected squared norm all off-diagonal terms total $o_W(1)$ by the [distinct-position estimate](RESIDUE_LAW.md#1-result), since $\sum|q_k|\ll_v Y^{(v+1)/2}$ and all differences have size $O_v(\sqrt X)$. Apply the estimate separately on the finitely many classes of $n$ for the vectors $Z(n+k)$ and $Z(n+l)$, translating the class by $k$.

By (2), $\sum|q_k|^2\ll_v1$, since the off-diagonal terms between $h,h'$ cost $O_v(|\mathcal S_X|/Y)$. Thus the qualitative diagonal error in [the equal-position estimate](RESIDUE_LAW.md#3-equal-positions) is sufficient. It gives
$$
 \begin{aligned}
  \left\|\Pi_W\sum_k q_k\tau_k Z\right\|^2
       &= c\sum_k |q_k|^2 \pi_W(k)+o_W(1),\\
  \pi_W(k)&=\frac{\#\{a\bmod W:(a,W)=(a-k,W)=1\}}{\varphi(W)}
     =\prod_{\substack{p'\mid W\\p'\nmid k}}\left(1-\frac1{p'-1}\right).
 \end{aligned}                                                       \tag{3}
$$
The empty product equals 1, including at $k=0$. Since $0\le\pi_W\le1$, another application of (2) shows
$$
    \sum_k |q_k|^2\pi_W(k)
       \le\sup_{h\in\mathbb Z}\sum_{k\ne0}|r_k|^2\pi_W(k+h)
                                     +O_v(|\mathcal S_X|/Y).          \tag{4}
$$
The distinction between $r_0$ and $q_0$ matters. The translation can create a new constant coefficient. This is why the next bound is uniform in the added integer.

## 3. One free exponent

For each fixed odd prime $p'$ write $o_{p'}=\operatorname{ord}_{p'}2$. We claim
$$
    \sup_{h\in\mathbb Z}\sum_{\substack{k\ne0\\p'\mid k+h}} |r_k|^2
                    \ll_v \frac1{o_{p'}}+\frac1Y .                   \tag{5}
$$
To verify it, expand the square and pair the two $v$-letter tuples having equal nonzero sums $k$. The resulting $2v$ letters sum to zero after reversing the signs on the second tuple. Group exponents at gaps larger than $\lceil\log_2(8v)\rceil$. As in [the paired moment count](CLIPPING.md#3-removing-the-gaussian-contribution-at-many-shifts), every group sums to zero and has bounded span. If any group contains at least three letters there are at most $v-1$ groups and the total normalized contribution is $O_v(1/Y)$.

For the remaining tuples every group is a pair of opposite signs at one exponent. At least one pair joins the two different tuples since $k\ne0$. There are only boundedly many pairings. For each choose one such pair and fix the other $v-1$ exponents. In the first tuple the free exponent $i$ contributes exactly $\pm 2^i$, so the congruence $k+h\equiv0\bmod p'$ permits at most one residue class of $i$ modulo $o_{p'}$. We can ignore spacing restrictions for an upper bound. This gives $O(Y/o_{p'}+1)$ possible exponents. Multiplying by $O_v(Y^{v-1})$ and the normalization $O_v(Y^{-v})$ proves (5).

## 4. Finishing with the small primes

For fixed $z>z_0\ge2$ one has, including at $l=0$,
$$
 \pi_W(l)\le
    \prod_{z_0<p'\le z}\left(1-\frac1{p'-1}\right)
           +\sum_{\substack{z_0<p'\le z\\p'\mid l}}\frac1{p'-1} .     \tag{6}
$$
Indeed drop the factors up to $z_0$, then turn the missing factors in the remaining product from $1-1/(p'-1)$ to 1 one at a time. Apply (6) in (4) and use (5). In the upper limit as $X$ grows the right side of (4) is at most a constant depending only on the degree times
$$
     \prod_{z_0<p'\le z}\left(1-\frac1{p'-1}\right)
               +\sum_{p'>z_0}\frac1{(p'-1)o_{p'}} .
$$
The product tends to zero as $z\to\infty$ for each $z_0$. The series converges since $o_{p'}\ge\log_2(p'+1)$ and $\sum_{p'}1/(p'\log p')<\infty$ by partial summation. Let $z_0\to\infty$ last. This proves (1).

The consequence for actual primes is the [mixed limit law](MIXED_LAW.md). The constant Fourier coefficient that was subtracted in §1 supplies its main term.
