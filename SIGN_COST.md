# A positive lower bound on the negative mass of a composite weight

Consider an attempt to use a nonnegative proxy for primes on composites by subtracting a short, approximately centered divisor sum. We give an obstruction allowing **arbitrary real coefficients** under a variation and size bound. The divisor cutoff here is $X^{6/11}$. The argument does not require the even factor counts to disappear.

## 1. Bound

Use $I=[X,2X)$, $Y=\log X$, $t_n=\log(n/X)$ and $\mathcal S$ the odd squarefree integers in $I$. Take
$$
     H(n)=\sum_{d\mid n}\lambda_X(d,t_n),\qquad O(n)=\mathbf1_{\mathbb P}(n)-H(n)
                         \qquad(n\in\mathcal S).
$$
Extend both weights by zero off $\mathcal S$. Assume the [coefficient bounds](DIVISOR_RIGIDITY.md#1-statement) with $\lambda_X(1,t)=1$ and $\lambda_X(d,t)=0$ for $d>X^{6/11}$. Write
$$
    M=\frac YX\sum_{\mathcal S} H(n),\qquad
    Q=\frac YX\sum_{\mathcal S}(-O(n))_+,\qquad
    Q_e=\frac YX\sum_{\substack{n\in\mathcal S\\\omega(n)\ {\rm even}}} H(n)_+ .
$$
Here $\omega(n)$ counts the distinct prime factors. The weight $O$ vanishes on primes, so $Q$ counts just the positive part of $H$ on composites. Define
$$
 \mathfrak m_5=\frac6{120}\int_{\substack{x_i>0,\ \sum_{i=1}^5x_i=1\\
                             x_i+x_j<5/11\ (i\ne j)}}
        \frac{dx_1\,dx_2\,dx_3\,dx_4}{x_1x_2x_3x_4x_5}.
$$
Then
$$
 \boxed{\displaystyle
    Q\ \ge\ \mathfrak m_5+\frac{823}{2000}Q_e+\frac{11}{60}M-o(1),
    \qquad
    0.00626596849<\mathfrak m_5<0.00626596890 .}                       \tag{1}
$$

In particular $\liminf Q\ge\mathfrak m_5$ if $\liminf M\ge0$. For $M=o(1)$ the normalized total absolute mass of $O$ is at least $1+2\mathfrak m_5-o(1)$ by the prime number theorem. Conversely, a nonnegative $O$ would require $M\le-60\mathfrak m_5/11+o(1)$.

This applies to the [smooth odd construction](ODD_FACTORS.md) in units $O=O_\chi/Y$. In fact $M=o(1)$ there. To see this, average $H_\chi$ over $\lceil Y^2\rceil$ consecutive translates. The [one- and two-position estimates](ODD_RESTRICTION.md#1-estimates) bound the squared norm of that average by $O(1/Y^2)$ in normalization $1/(XY)$. Its support has length $O(X)$ and its sum equals that of $H_\chi$, giving $M=O(Y^{-1/2})$ by Cauchy–Schwarz.

The bound concerns the sign at **one** integer. It supplies no lower bound for the signed correlation of two composite weights at a prescribed difference. For context on using regions of factor sizes in sieve theory see [Ford and Maynard, *On the theory of prime-producing sieves*](https://www.ford126.web.illinois.edu/wwwpapers/prime-producing-sieves.pdf). The proof here is given directly for (1).

## 2. A merging identity

Write $\alpha=5/11$ and start with five positive variables $x_i$ subject to $x_i+x_j<\alpha$ for every distinct pair. Write $\Omega$ for this open domain, without a total-sum condition for now. On the slice with sum $s\in[1,1+\log 2/Y)$ we have
$$
      \frac1{11}\le x_i\le\frac3{11},\qquad
               x_i+x_j\ge\frac7{22}.
$$
The first lower bound comes from pairing the remaining four entries. For the upper bound sum the four pair inequalities involving $i$. For the pair lower bound use the three pair inequalities on the remaining three entries. In particular singleton and doubleton sizes do not overlap. Every triple has sum strictly above $6/11$.

For a partition $\pi$ of five with $k$ blocks, denote its block sums by $y_1,\ldots,y_k$. Define $v_\pi(y)$ by integration over those block sums held fixed:
$$
      v_\pi(y)=\int \frac{\mathbf1_\Omega(x)}{120\prod_i x_i}
                         \prod_{i\ {\rm free}}dx_i .
$$
Eliminate one coordinate of each block by subtraction. One may impose $1/11\le x_i\le3/11$ throughout this definition, since only the slices above will be used. With these bounds imposed, $v_\pi$ is bounded with uniformly bounded variation in any one argument on bounded ranges. Indeed, for fixed free variables and other arguments, the constraints are linear inequalities cutting out an interval, and the reciprocal factors and their derivatives are bounded there. Integrate the variation over a fixed bounded box of free variables. The Jacobian for adjoining the block sums to those free coordinates has absolute value one.

Sum over **ordered**, pairwise distinct odd primes $p_j$ and put $y_j=\log p_j/Y$, $n=\prod_j p_j$. Set
$$
     I_\pi=\frac YX\sum_{n\in I\ {\rm as\ above}}
                 H(n)\ v_\pi(y)\prod_j y_j .
$$
Subscripts below list block sizes. We claim
$$
  \boxed{\displaystyle
   6 I_5= I_{11111}-\frac{10}3 I_{1112}+5 I_{14}+\frac{10}3 I_{23}
                                      +o(1),\qquad
             6 I_5\longrightarrow\mathfrak m_5 .}                    \tag{2}
$$

Expand $H$. A selected divisor can use blocks of total size at most two. There is at least one unselected prime. For a fixed selection replace the measures on **only the unselected primes** by Lebesgue measure on their logarithmic coordinates using the [prime number theorem calculation](DIVISOR_RIGIDITY.md#2-leaving-one-prime-free). More explicitly, all prime measures are $d\sigma_X(y_j)$ and the multiplier besides $v_\pi$ and the coefficient is
$$
          Y e^{Y(s-1)}\mathbf1_{1\le s<1+\log2/Y},
                       \qquad s=\sum_j y_j .
$$
In any unselected variable the product has variation bounded by a fixed power of $Y$. All variables are in a fixed compact range away from zero. Repeated primes may be dropped or restored at negligible cost by the maximum atom bound. Successive replacement therefore has error $O_A(Y^{-A})$ for every fixed $A$.

After this replacement, integrating $v_\pi$ over all unselected block sums with the multiplier and coefficient just restores integration in all original unselected coordinates. Both the multiplier and the coefficient depend on the unselected coordinates only through their **total**. Thus a term depends only on the sizes of the selected blocks, even if the selected primes carry arbitrary coefficients. Symmetry makes the common four contributions indexed by $\varnothing,1,2,11$ independent of the remaining grouping. Their multiplicities are
$$
\begin{array}{c|rrrr}
       &\varnothing&1&2&11\\ \hline
 11111 & 1&5&0&10\\
 1112  & 1&3&1&3\\
 14    & 1&1&0&0\\
 23    & 1&0&1&0\\
 5     & 1&0&0&0
\end{array}
$$
These rows give the first assertion of (2). For the last row take $t=Y(s-1)$ and use $\int_0^{\log2}e^t dt=1$. The section integral tends to the value at $s=1$ by bounded convergence, since the boundaries are a finite union of hyperplane sections of measure zero on that slice. This proves (2).

## 3. Charging the even layers

For a block of size $j$ and sum $y$, the integrand after including its factor $y$ contains
$$
            \frac{y}{\prod_{i=1}^j x_i}
                  =\sum_{a=1}^j \frac1{\prod_{i\ne a} x_i}.
$$
In each term eliminate $x_a$ and enlarge the other intervals to $[1/11,3/11]$. The integral is bounded by $j(\log3)^{j-1}$ after summing these terms. Consequently
$$
       v_\pi(y)\prod_j y_j\le \frac1{120}
                  \prod_{\text{blocks }B}|B|(\log3)^{|B|-1}.
$$
For $11111$ the orderings give exactly weight one on the allowed region. For $1112$ at most $3!$ orderings occur by the singleton and doubleton bounds. The two-prime cases $14$ and $23$ are disjoint with at most one ordering each. Their smaller coordinates are respectively at most $3/11$ and at least $7/22$, with the larger coordinate in $23$ above $6/11$.

Write $Q_5$ for the part of $Q$ on five factors, $Q_2$ on two, and $R_4$ for the normalized negative mass of $H$ on four factors. Since $\log3<11/10$, (2) gives
$$
 \begin{aligned}
      \mathfrak m_5
        &\le Q_5+\frac{\log3}{3}R_4+\frac{(\log3)^3}{6}Q_2+o(1)\\
        &\le Q_5+\frac{11}{30}R_4+\frac{1331}{6000}Q_2+o(1).
 \end{aligned}                                                        \tag{3}
$$

Finally
$$
             \frac YX\sum_{\mathcal S}\mu(n)H(n)=o(1).                \tag{4}
$$
Indeed on expanding it is enough to use, for odd squarefree $d\le X^{6/11}$ and $X/d\le z\le2X/d$,
$$
            \sum_{m\le z,\ (m,2d)=1}\mu(m)\ll_A zY^{-A}.
$$
Convolve $\mu$ with the indicator of integers $e$ all of whose prime divisors divide $2d$. For $e\le\sqrt z$ use the classical Möbius form of the prime number theorem with arbitrary logarithmic saving and the bound $\sum_{e\le\sqrt z}1/e\ll Y$. Above $\sqrt z$ the reciprocal tail on this support is at most
$$
 z^{-1/8}\prod_{p\mid2d}(1-p^{-3/4})^{-1}
           \le z^{-1/8}\exp(O(Y^{1/4})),
$$
by bounding the $O(Y)$ distinct primes below by successive integers in increasing order. Partial summation in $m$ allows the coefficient variation. Summing $\tau(d)^B/d$ costs just a fixed power of $Y$ by the Euler product, giving (4).

The even part of the signed mass is therefore $M/2+o(1)$, so $R_4\le Q_e-M/2+o(1)$. Substitute in (3), with $Q_5\le Q-Q_e$ and $Q_2\le Q_e$, to obtain (1).

## 4. Checking the integral

Sort the five $x_i$ in decreasing order on the unit slice. With $x_6=0$ use $u_j=j(x_j-x_{j+1})$, so $\sum u_j=1$. The Jacobian on the slice is $1/120$ because the full triangular determinant for $x\mapsto u$ is $120$ and the total is preserved. It cancels the number of sorted regions. The largest pair condition becomes
$$
       \frac35(u_1+u_2)+\frac4{15}u_3+\frac1{10}u_4<\frac5{11}-\frac25.
$$
All four axis intercepts are below one. This is a simplex of volume $9/234256$ in $u_1,\ldots,u_4$. Let $D=1-\prod_i(5x_i)$. Then $0\le D<1/4$ by AM–GM and checking the five vertices for the minimum product, using concavity of the logarithm. The [rational check](check_sign_cost.py) integrates $\sum_{k=0}^6 D^k$ for the reciprocal of $1-D$ and bounds the omitted terms by $D^6/3$. It uses the simplex average $4!\prod e_i!/(4+\sum e_i)!$ for a monomial in barycentric coordinates with exponents $e_i$. This gives the interval in (1) without floating point quadrature. [Lean](SignCostChecks.lean) checks finite parts of the calculation.
