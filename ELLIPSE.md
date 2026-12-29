# A stronger lower bound at the original clipping level

The extra divisor interval from $1/2$ to $13/24$ overlaps the primes at shift zero. At the chosen nonzero shifts its translates supply additional directions in a projection inequality. This leads to a bound for a whole family of energies at the original cutoff 5. The main improvement comes from using the extra vector at zero even if the shift set is empty.

## 1. Results and remaining upper bound

Use the [fixed split and count $P$](README.md#the-question), the [negative tail $N_5$ and shift energy $E_X$](CLIPPING.md#1-notation), and any of the [mixed energies $\mathcal F_X$](MIXED_ENERGY.md#1-prime-and-divisor-data) with a fixed finite partition. In particular
$$
 \mathcal F_X\ \ge\ E_X+\frac{144}{11}
                     \sum_{h\in S_X}|B(h)-C(h)/12|^2\ \ge E_X.
$$
Here $B$ uses a prime at one end and a difference of two logarithmic divisor weights at the other. For actual primes we obtain
$$
 \boxed{\begin{aligned}
      \liminf_X(P+N_5) &> 0.06360909,\\
      \liminf_X(P+N_5-0.400274\,\mathcal F_X)&>0.06355284,\\
      \liminf_X(P+N_5-0.401912\,\mathcal F_X-0.064922\,\mathcal F_X^2)
                   &>0.062489 .
 \end{aligned}}                                                     \tag{1}
$$
These bounds also hold with $E_X$ throughout. The corresponding previous [quadratic lower bound](FAR_PHASE.md) was $0.0391634$ with $E_X$. The proof of (1) uses the [new two-divisor estimate](DIVISOR_REGION.md), which relies on a spectral bound of Pascadi. There is no hypothesis on the distribution of actual prime pairs in (1).

In particular the **open** upper estimate
$$
             \limsup_X(N_5-0.400274 E_X)\le 0.0340367
$$
would give $\liminf_X P>0.02951614$. For a positive lower limit of $P$ alone it now suffices to have an upper limit at most $0.06355284$ for $N_5-0.400274\mathcal F_X$. Alternatively, with $R_{5,X}$ the [sum deleting every difference of two powers](WINDOW_TAIL.md#3-removing-the-dyadic-differences),
$$
          \limsup_X(R_{5,X}-0.400274 E_X)\le0.03023794              \tag{2}
$$
would suffice for $\liminf_X P>0$, since $\limsup(N_5-R_{5,X})<0.0333149$. This raises the sufficient threshold for the analogous linear test on $R_{5,X}$, but does not prove (2).

## 2. The ellipse

Use $g,U,\rho=1/2,d=1/24$, $d\nu_v=|\widehat v|^2d\xi/(XY)$, $t=Yu$ and $f(t)=[t]_5$ from [the projection bound](MIXED_ENERGY.md#2-the-projection-bound). Write $b=2\log 2$ and let $T_0$ have the Laplace law of scale $b$. For either sign set
$$
 D(t)=5\pm f(t),\qquad
 x_X=\int D(t)\,d\nu_g,\qquad 0\le D(t)\le10 .
$$
For any fixed $H>10$ put
$$
      J_H=\mathbb E\frac1{H-D(T_0)},\qquad
      r_H=\rho-\frac d{H J_H}.
$$
The two signs give the same $J_H$ by symmetry. Since $H J_H\ge1$, $r_H\ge\rho-d>0$.

**Proposition.** At every joint limit $x,e$ of $x_X,\mathcal F_X$,
$$
 \boxed{\displaystyle
       8e\le Hx-x^2/r_H,\qquad
       (x-Hr_H/2)^2+8r_H e\le(Hr_H/2)^2 .}                         \tag{3}
$$
Equivalently the second inequality uses the corresponding unshifted clipped mean $x=5\rho\pm 2\lim C(0)$. Both statistics are bounded by the mass bound and the projection inequality.

Indeed for any real $v,s$ the [projection bound (2)](MIXED_ENERGY.md#2-the-projection-bound) gives
$$
       8\mathcal F_X\le\|(D(T)-v)g+sU\|^2+o(1).
$$
For complex $G,V$ the following is a pointwise inequality:
$$
   |(D-v)G+sV|^2\le
   (H-2v)D|G|^2+v^2|G|^2-2vs\Re(G\overline V)
                           +s^2\frac H{H-D}|V|^2 .
$$
The difference of the right and left sides is $D|(H-D)G-sV|^2/(H-D)$. Integrate with $G=\widehat g$, $V=\widehat U$, dividing by $XY$. Since $\|g\|^2\to\rho$, $\langle g,U\rangle\to d$, and $\nu_U$ has [the limiting law (5)](MIXED_ENERGY.md#6-passing-to-the-endpoint), this gives
$$
           8e\le (H-2v)x+v^2\rho-2vsd+s^2d H J_H .
$$
Use $s=v/(H J_H)$, then $v=x/r_H$, to obtain (3). No shifted prime distribution estimate past the square root enters the square completion.

## 3. Returning to the negative tail

In this section take $D=5-f$ and put $N_5^*=\tfrac12\int(-t-5)_+d\nu_a$, with $a=Y\mathbf1_{I\cap\mathbb P}$. The [far-frequency estimate](FAR_PHASE.md) gives $N_5^*-N_5=o(1)$. Without this step the same proof gives (1) for the full tail $N_5^*$.

Use $t+(-t-5)_+=f(t)+(t-5)_+$. The [half-level Gaussian comparison and rational arcs](RESIDUAL.md#2-half-of-the-gaussian-law) hold with $M$ of [the projection bound](MIXED_ENERGY.md#2-the-projection-bound) and $g=a-M$ in the present normalization. The required estimates for the all-denominator version are given in [Window](WINDOW.md#3-orthogonality-at-zero) and [Window shifts](WINDOW_SHIFTS.md#1-period-means). In detail, the difference $\nu_a-\nu_g$ on the two test functions $f(t),(t-5)_+$ gives the limits $0,\tfrac12\mathbb E(T_0-5)_+$, respectively. On the fixed rational arcs $\widehat M=o(X)$, so
$$
      \liminf_X\tfrac12\int(t-5)_+d\nu_g\ge\beta_W
                       >1.278488746030
$$
by the [period calculation](CELL_PERIOD.md). This also explains the relation to $C(0)$ in §2. As $\mathbb E(T_0-5)_+=b\exp(-5/b)/2$, at each joint limit in (3) we have along the extracted subsequence
$$
 \begin{aligned}
     \liminf(P+N_5)
        &\ge \beta_W+\frac{b\exp(-5/b)}8+\frac{5\rho-x}2\\
        &> B_0+\frac52-\frac x2,\qquad B_0=0.033191792 .             \tag{4}
 \end{aligned}
$$
The strict margin here is independent of the subsequence. This direction of the inequality is important. A lower bound on $P+N_5$ alone does not separate the two quantities.

## 4. Numerical implications

Take
$$
       H=10.089,\qquad J_H<0.395564804,\qquad
       r_H<r=0.48955946 .
$$
The integral bound and the rounding in (4) are certified below. Enlarging $r_H$ to $r$ in the first inequality of (3) is valid, so $0\le x\le Hr$. First,
$$
            B_0+\frac52-\frac{Hr}{2}>0.06360909 .
$$
For any $k>0$,
$$
   \frac x2+ke\le\frac x2+\frac k8(Hx-x^2/r)
                     \le\frac r{2k}(1+kH/4)^2 .
$$
At $k=0.400274$ this gives the second line in (1) by (4). For the third line put $y=x/(rH)$, $L=rH^2/8$, so $0\le y\le1$, $e\le L y(1-y)$. With $k_1=0.401912$ and $k_2=0.064922$ the needed elementary inequality is
$$
  B_0+\tfrac52-\tfrac{rH}2 y-k_1 L y(1-y)-k_2 L^2 y^2(1-y)^2
                                  >0.062489 .                       \tag{5}
$$
It holds uniformly on the unit interval. The compactness of the two statistics in §2 and the uniform margins prove (1).

## 5. Reproducible upper and lower rounding

[The rational script](check_ellipse.py) bounds $\log 2$ by the series for $2\operatorname{arctanh}(1/3)$ with a geometric remainder. For $\exp(-x)$ with $x\ge0$ it uses Taylor sums with the remainder sign. Write $Q=H-10$ and
$$
         F(z)=(Q+5+z)^{-1}+(Q+5-z)^{-1}.
$$
Then
$$
      J_H=\frac12 F(5)e^{-5/b}
                 +\frac1{2b}\int_0^5 F(z)e^{-z/b}\,dz .
$$
Both factors in the integral are positive and convex. Interpolate each **separately** from above on 16384 equal intervals, rounding node values upward. The product of these affine upper bounds integrates exactly. On an interval of length $l$ with endpoint values $a_0,a_1$ and $b_0,b_1$, respectively, the integral of the product is
$$
        \frac l6((2a_0+a_1)b_0+(a_0+2a_1)b_1).
$$
For (5) subdivide into 512 equal intervals. Express the quartic on each rescaled unit interval in the degree-four Bernstein basis. The basis consists of nonnegative functions summing to one. The smallest of all the coefficients exceeds $0.06248941$.

[Lean](EllipseChecks.lean) verifies finite identities and inequalities including the square completion, the ellipse, the linear bound and the numerical implications. The interval calculation is rational Python. The analytic estimates and the limits are written arguments.
