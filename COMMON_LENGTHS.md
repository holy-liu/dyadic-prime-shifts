# One prime for all lengths from five onward

Let $Y=\log X$, $I=[X,2X)$ and $A,B$ be the low and high bands of [the fixed split](README.md#the-question). As in [Aligned steps](ALIGNED_STEPS.md), take
$$
 b=\operatorname{lcm}(1,\ldots,J),\qquad W=2\operatorname{rad}(2^b-1),
          \qquad R=W/\varphi(W).
$$
Choose a uniform class modulo $b$ and in that class draw $i\in A,j\in B$ independently and uniformly, putting $D=2^j-2^i$. For signs $\epsilon_a=\pm1$, put $S_l=\sum_{a=1}^l\epsilon_aD_a$ with independent draws. Every step preserves any unit class $r\bmod W$. Write $\Pr_P$ for a uniform prime $p$ in $I$ in this class.

## 1. A simultaneous lower bound

Fix $0<\delta<1/2$. For all sufficiently large fixed $J$, then all sufficiently large $X$, a set of more than **1.5 percent of these primes** satisfies
$$
 \boxed{\qquad
        \Pr(p+S_k\in I\cap\mathbb P)\ge 0.01\, R/Y
              \quad(5\le k\le X^{1/2-\delta})
       \qquad}                                                        \tag{1}
$$
for **every** choice of signs and lengths in this range. The probability inside the box uses the exponents at the given prime. The set of primes is common to all the tests. This makes the lower cutoff constant in a positive proportion version of [Long walks](LONG_WALKS.md).

For any fixed $K\ge5$, the same set, after removals still leaving more than one percent, can satisfy the following additional conditions simultaneously. Choose a sufficiently large constant $V$ after $J,K$. For every $5\le k\le K$, every ordered sign pattern and **any proper subset** $M$ of the $k-1$ interior positions, there are
$$
                       \gg Y^{2k-1-|M|}                              \tag{2}
$$
different prime endpoints, with all positions in $I$ and each $p+S_l$ at $l\in M$ composite with no prime factor below $X^{1/V}$. One may require exponents on each path to be separated by at least any fixed $h\ge3$. For these finitely many tests one can even select $\gg Y$ paths per test, all at this same $p$, with exponent gaps at least $h$ **across the entire selection**.

The proof does not require the single-difference count to be small. The result does not put a prime at the first step of a successful path.

## 2. A joint inequality on 51 tests

Use $G,t,\nu,s,C,\mathcal K$ from [Sampling several walk averages](PRIME_WALK_NORM.md). Take the words $z^j\bar z^{k-j}$ with $5\le k\le10$, $0\le j\le k$, in lexicographic order on $(k,j)$. These give all endpoint laws at these lengths since convolution commutes. The number $j$ counts negative steps with the Fourier convention there. Off a boundary strip of length $O(\sqrt X)$ the vector of normalized prime probabilities in (1), with $R/Y$ divided out, is $\mathbf1+G$.

Let $e$ range over the 51 unit coordinate columns **and the zero column**. There are real columns $p_0,c$ and a positive definite real symmetric matrix $N$ satisfying
$$
 \begin{aligned}
   3(e-p_0)^\top N^{-1}(e-p_0)-s(e-p_0)^\top c&<0.387,\\
   \frac{Cs}{12}(t(z)-c)^*N(t(z)-c)-s p_0^\top\Re t(z)&<0.548
                      \qquad(z\in\mathcal K).
 \end{aligned}                                                       \tag{3}
$$
The entries are rational in [the data file](walk_form.txt). The integer verification is given below.

For a real column $g$, expand the nonnegative quadratic form at $g-sc+6N^{-1}(e-p_0)$ to get
$$
 -e^\top g\le -p_0^\top g-s(e-p_0)^\top c
            +3(e-p_0)^\top N^{-1}(e-p_0)
            +\tfrac1{12}(g-sc)^\top N(g-sc).
$$
This is pointwise, so the maximizing $e$ can depend on the prime. Take $g=G$, apply the first line of (3), average at the primes, and use [the moment inequalities (2)–(3)](PRIME_WALK_NORM.md#1-two-matrices-from-the-same-measure). On any limiting subsequence the result is at most
$$
        0.387+\frac1s\int
           \left(\tfrac{Cs}{12}(t-c)^*N(t-c)-s p_0^\top\Re t\right)d\nu
                        \le0.935 .
$$
We used the same measure for the first moment and for every entry in the second moment. It follows that
$$
         \limsup_J\limsup_X \mathbb E_P\max(0,\max_i(-G_i))\le0.935 .
                                                                        \tag{4}
$$
In particular the minimum of the 51 normalized probabilities, capped at one, has limiting lower mean at least $0.065$. Removing a boundary strip costs $o_X(1)$ here, since $G_i\ge-1$ everywhere. As the capped minimum is between zero and one, the limiting lower proportion where it reaches $0.01$ is at least $0.055$.

## 3. The tail and the marked positions

First take $11\le k\le D$ with $D$ fixed. For each $j$ use the second moment bound from (2) of the sampling note, dropping the negative square in the **uncentered** estimate since $C>s$. This gives
$$
      \limsup_J\limsup_X\mathbb E_P G_{k,j}^2\le Cs\,r_0^k,
              \qquad r_0=0.638^2 .
$$
By Chebyshev and the union bound the upper proportion lost for these lengths is at most
$$
  \frac{Cs}{0.99^2}\sum_{k=11}^\infty(k+1)r_0^k
         =\frac{Cs}{0.99^2}\frac{r_0^{11}(12-11r_0)}{(1-r_0)^2}
                       <0.039 .
$$
Those lengths beyond $D$ lose a proportion tending to zero as $D\to\infty$ by [the uniform tail (11)](PRIME_WALK_NORM.md#3-lengths-tending-to-infinity), with any fixed threshold smaller than $0.99$. Delete boundary strips of width $2X^{1-\delta}$. Their proportion among primes tends to zero at each fixed $J$. Since $0.055-0.039>0.015$, this proves (1).

For the finite collection in (2), insert the marks and spacing as in [the absolute first moment estimate (2)](ISOLATED_MARKS.md#1-results). For all the tests together the loss in prime proportion for a decrease of $0.005$ in any of the normalized counts can be made arbitrarily small, by taking $J$ large, then $V$ large and then $X$ large. Each successful tuple contributes $O_{J,V}(Y^{1+|M|-2k})$ at this starting prime. Nonadjacent signed binary expansions have bounded multiplicity at fixed length. This proves (2).

For joint selection use [the shared exponent bound (5)](ISOLATED_MARKS.md#4-from-the-smoothed-count-to-different-prime-pairs). In each test put $d_k=2k-1-|M|$. By increasing a constant and removing a further arbitrarily small proportion of primes, at every remaining start the number of ordered pairs sharing an exponent in that test is $O(Y^{2d_k-1})$. The conflict graph argument in the same reference gives $\gg Y$ paths with disjoint, separated exponents within each test. Choose these lists first. A previously chosen path rules out at most $2K(2h-1)$ paths in any one list. Since the number of lists is fixed, choosing a sufficiently small positive multiple of $Y$ paths from each in turn gives the joint selection.

## 4. Checking the form

Run [the Python check](check_walk_norm.py) with assertions enabled. The first two rows of the data file are $p_0,c$, followed by the lower triangle of $N$. Divide every integer by $10^8$. The check uses fraction-free elimination, verifies positivity of all successive leading minors and verifies the inverse by multiplication. It tests the first line of (3) exactly at all 52 choices.

For the second line subtract the left side from $0.548$. After multiplying by a positive integer this is a polynomial in $u,w=v^2$, with terms $u^i w^j$ only for $i+2j\le20$. The expansion uses the coefficients of $(u+iv)^j(u-iv)^{k-j}$ and the real part of each conjugate product. Split the $u$ interval at
$$
       -0.3672,\quad -0.1855,\quad 0.2353,\quad
          0.3410,\quad 0.5452,\quad 0.638 .
$$
On the five successive intervals bound $w$ by the respective quadratics
$$
 (0.6034+0.95u)^2,\quad (0.442+0.08u)^2,\quad
 (0.5126-0.22u)^2,\quad (0.6149-0.52u)^2,\quad 0.638^2-u^2 .
$$
These are bounds throughout the relevant intervals. The intervals need not meet at exact intersections. Parametrize $u$ affinely by a unit variable and multiply its quadratic by an independent unit variable to obtain $w$. In the two variables the degrees are at most $20,10$ respectively.

The coefficients in the Bernstein basis on the unit square are checked positive, with one bisection in the last rectangle. In degree $n$ the $i$th coefficient for the power $x^k$ is $\binom ik/\binom nk$. The script multiplies by $n!$ and uses integer de Casteljau subdivision at $1/2$, again clearing common denominators. The basis functions are nonnegative and sum to one. This proves (3) on the full set (1). The floating-point search that suggested the form is unnecessary for verifying the inequalities.

The finite [Lean checks](WalkNormChecks.lean) include the projection algebra, the mean and variance subtraction, a quadratic estimate, the tail constants and the selection margin. The spectral arguments and the polynomial certificate are separate.
