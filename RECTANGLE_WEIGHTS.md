# Equal parity weights and a signed divisor calculation

Use the [four rectangles](ROUGH_RECTANGLES.md) with $\gamma=605/884$ and fixed admissible parameters. The claims below concern any unbounded sequence on which the original single-difference count satisfies $P_X\to0$. We show how the same selection of entries treats the odd and even numbers of prime factors. We also evaluate the unconditional mean of a signed divisor weight. These results are necessary conditions for failure.

## 1. Densities of the individual layers

Let $B_k(v)$ be the limiting mean of $Y/R$ times the indicator of $n$ with $p_{\min}(n)\ge X^{1/v}$ and $\Omega(n)=k$, in a fixed unit class modulo $W$ in $I$. We count prime factors with multiplicity. The means are unchanged by any translation of the interval by $O(\sqrt X)$. We use
$$
 B_1(v)=1\quad (v\ge1),\qquad
 B_k(v)=\int_{k-1}^{v-1}\frac{B_{k-1}(w)}w\,dw\quad(k\ge2)
$$
with value zero below the support $v\ge k$. At $v=1$ the convention for $B_1$ uses the interval $[X,2X)$.

In fact the mean is the integral of $1/(k!\prod x_i)$ on $\sum x_i=1$ with $x_i\ge1/v$, in the first $k-1$ coordinates. Count the final prime in its required unit class and apply the prime number theorem in fixed progressions and partial summation to the other prime factors. The proof of [the repair integral](MARKED_CENTER.md#5-the-negative-part) gives the details, including endpoints. Repeated primes on this rough set cost $o(1)$ by summing $O(X/p^2+1)$ for $X^{1/v}\le p\le\sqrt{2X}$. Multiplying the integrand by $\sum x_i$ and using symmetry eliminates one denominator. Grouping the remaining coordinates by their sum $s$ gives $B_{k-1}(vs)\,ds/s$. This yields the recurrence.

For the numerical bounds we use steps of length $1/N$ with $N=500000$. An upper bound for the integral on $[j/N,(j+1)/N]$ uses $B_{k-1}((j+1)/N)/j$ by monotonicity. Round contributions upward in units of $10^{-15}$. With $C(v)=\sum B_k(v)$, $O=\sum_{k\text{ odd}}B_k(5)$ and $E=C(5)-O$, the [integer check](check_rough_rectangles.py) gives
$$
             C(5)<2.807275,\quad C(26/5)<2.919575,\quad O<1.406093 .
$$
The last interval of exponents permits five prime factors, and that layer is included.

## 2. A restriction on opposite deviations

Write $Q_{\rm o},Q_{\rm e}$ for the odd and even $\Omega$ parts of $Q_{1/5}$. Both $O,E$ are positive. The weight
$$
               Q_\circ=Q_{\rm o}/O+Q_{\rm e}/E
$$
has normalized mean two and takes value $1/O$ on primes. Thus (6) of [the selection argument](ROUGH_RECTANGLES.md#4-consequences) gives
$$
       \boxed{\liminf_X \mathcal C_X(Q_\circ,2)
                       \ge 2/O-2\gamma>0.05360.}                      \tag{1}
$$
More precisely the same lower bound applies to the sum
$$
 \left(\frac{S_X(Q_{\rm o})}{O}-M_X\right)
       +\left(\frac{S_X(Q_{\rm e})}{E}-M_X\right).
$$
In particular, even if the two errors have opposite signs, they cannot cancel to within $0.05360$ on these rectangles. Equivalently, an explanation that assigns opposite deviations of the same size to the two normalized layers on every tested rectangle cannot account for failure. There is no assumption or conclusion about the signs of the individual errors. Establishing cancellation of the required accuracy for the actual integers is open.

## 3. The population mean of the marked divisor weight

Take $D$ from [the marked calculation](MARKED_CENTER.md#1-two-costs), with cutoff $v_0=1/40$, and put $N_D=(-D)_+$, $D_+=D+N_D$. These weights have fixed bounded magnitude and vanish off the squarefree rough set. The largest marked divisor has exponent at most $9/16$. Write $\mu$ and $\nu$ for the limiting means of $(Y/R)D$ and $(Y/R)N_D$ in a fixed unit class. We get
$$
       2.2799774086061<\mu<2.2799774086069,\qquad \nu<0.21123 .        \tag{2}
$$
The estimate for $\nu$ is [the previously computed repair bound](MARKED_CENTER.md#5-the-negative-part). The first estimate evaluates a different quantity from the upper rate $2.3614$ in that note. It concerns a full unit class. It gives no such estimate on an adaptively selected set of columns.

To compute $\mu$, retain the convolution densities $m_e,h_{e,p}$ in [the default integral](MARKED_CENTER.md#3-evaluating-the-default-integral). Write $K(s)=\sum_k B_k(s/v_0)/s$ for $s\ge v_0$, zero below. Then
$$
 \begin{aligned}
 s K(s)&=1+\int_{v_0}^{s-v_0} K(t)\,dt,\\
 \mu &= K(1)+\sum_{e=1}^{14}(-1)^e\int_{ev_0}^{S_e}
 \left[G_e(s)m_e(s)+\sum_{(p,h,c)}
      c\min(1,(S_e-s)/h)h_{e,p}(s)\right] K(1-s)\,ds .
 \end{aligned}                                                       \tag{3}
$$
In the recurrence the integral is zero for $v_0\le s\le2v_0$. For the second formula integrate the signed sum over all subsets of the prime factors on each simplex from §1. Distinguishing a subset of size $e$ and grouping by its total exponent $s$ gives the displayed marked densities. The remaining factor has total exponent $1-s$, and summing its simplex densities gives $K(1-s)$. A subset containing every factor cannot occur since $S_e\le9/16$. The empty subset gives $K(1)$.

The program uses the same integer polynomial operations as the default integral, with mesh $1/10000$ and degree six. It computes $K$ by the first line of (3), keeping a uniform remainder on every cell. For the product on a cell use the integral of $u^i(1-u)^j$, equal to $i!j!/(i+j+1)!$. If the two polynomial parts are $a,b$ with errors $e_a,e_b$, the product error is at most $e_a(\sum|b_j|+e_b)+e_b\sum|a_i|$. It then adds the absolute errors on **both** sides of the signed sum.

## 4. Two consequences on the same rectangles

The positive part $D_+$ is one on primes. By (2) its mean is less than $2.491207409$. Therefore
$$
           \boxed{\liminf_X\mathcal C_X(D_+,2.491207409)>0.29504.}    \tag{4}
$$
For the signed weight we use the actual selection rule. At a given row center $x$ the possible entries are $x-2^j$ in **one** column band. The two choices of row origin give exactly the same list. Dropping the column test and summing both column bands instead gives
$$
                    S_X(N_D)\le 2\nu+o_X(1).
$$
Indeed $x-2^j$ is always in a unit class by (1) of the preceding note and $N_D\ge0$. The argument holds for either choice of marks in the separate tests as well. Since $D_+\ge\mathbf1_{\mathbb P}$ in the interval under consideration,
$$
 \boxed{\begin{aligned}
    \liminf_X \mathcal C_X(D,2.279977409)
            &\ge 2-2\nu-2.279977409\gamma>0.01714 .
 \end{aligned}}                                                       \tag{5}
$$
Only the cost of the two column bands occurs here, even though there are four blocks. On the same selected rectangles either
$$
 S_X(D)-2.3614M_X>0.020
 \quad\text{or}\quad
 S_X(N_D)>0.36388
$$
for every sufficiently large $X$ on the sequence. This follows from $S_X(D)+S_X(N_D)\ge2-o_X(1)$ and the area bound. The second alternative requires more than $86\%$ of the upper budget $2\cdot0.21123$.

With a full common set of row and column indices ($d=1$), (5) increases to $0.05755$. With separate marked indices in [§5](ROUGH_RECTANGLES.md#5-hiding-the-tested-entries), use the expectation over the marks and subtract $6\tau+18d/(R\tau)$ from the lower estimates for prime mass, with coefficient $1/O$ in (1). In particular each strict margin can be retained by taking sufficiently small fixed $\tau$ followed by sufficiently large $R/d$.

The [Lean algebra](RoughRectangleChecks.lean) covers the selection inequalities and numerical implications. The distribution of integers with prescribed prime factors and the limiting estimates are written arguments. No upper estimate on the rectangle discrepancies in (1), (4) or (5) is claimed.
