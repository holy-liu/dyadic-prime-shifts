# A two-factor calculation in the finite Gram matrix

This note gives a lower bound for the projection in [the marked Gram calculation](MARKED_GRAM.md#3-an-auxiliary-probability-space). The computation contains no empirical prime counts. It uses just a grid in logarithmic sizes, integer arithmetic and a quadratic lower bound.

## 1. Shapes and the exact projection

Take positive cell means $\lambda_i$ as in [Section 1](MARKED_GRAM.md#1-the-vectors) of that calculation. Split the indices into high and low cells. Use the following shapes:

* Each high singleton.
* Pairs of high cells allowed by a symmetric relation $HH$.
* High-low pairs allowed by a relation $HL$.
* Pairs of low cells allowed by a symmetric relation $LL$.

A diagonal in $HH$ or $LL$ means two distinct primes in the same cell. Write $m_J$ for the squared norm of the projection of the constant one onto these shapes. For low $i$ put
$$
         c_i=1+\sum_{j\ {\rm high},\ (j,i)\in HL}\lambda_j.
$$
Then $m_J=1-1/Z$ where
$$
 \boxed{\begin{aligned}
 Z={}&1+\sum_{i\ {\rm high}}\lambda_i+
       \frac12\sum_{(i,j)\in HH}\lambda_i\lambda_j\\
    &+\min_g\left[
       \sum_{i\ {\rm low}}\lambda_i c_i g_i^2+
       \frac12\sum_{(i,j)\in LL}\lambda_i\lambda_j(1-g_i-g_j)^2
           \right].
 \end{aligned}}                                                       \tag{1}
$$
The pair sums are **ordered**. Every coefficient in the original expression with $c_i$ expanded is nonnegative for each fixed $g$, so $Z$ is nondecreasing in every mean.

To prove (1), adjoin the constant and every low singleton to the span. Among vectors $R$ in this enlarged space orthogonal to all retained shapes and with $\mathbb E R=1$, the minimum squared norm is $1/(1-m_J)$. Indeed the residual of the orthogonal projection has squared norm and mean both equal to $1-m_J$, and Cauchy–Schwarz gives optimality after normalization. The residual is nonzero since all the retained polynomials vanish when all counts vanish, an event of positive probability.

Use independent Poisson variables $N_i$ with means $\lambda_i$ in this finite computation. The enlarged space has an orthogonal basis consisting of 1, $X_i=N_i-\lambda_i$, $X_iX_j$ for retained distinct pairs, and
$$
    D_i=\binom{N_i}{2}-\lambda_i N_i+\lambda_i^2/2
$$
for retained diagonal pairs. The respective squared norms after the constant are $\lambda_i,\lambda_i\lambda_j,\lambda_i^2/2$, by the factorial moments. Write $\mathbb E(RN_i)=\lambda_i(1-g_i)$ on low cells and set $g_i=1$ on high cells. Then
$$
 \begin{aligned}
    \mathbb E(R X_i)&=-\lambda_i g_i,\\
    \mathbb E(R X_iX_j)&=\lambda_i\lambda_j(g_i+g_j-1)
                    \qquad(i\ne j\text{ retained}),\\
    \mathbb E(R D_i)&=(\lambda_i^2/2)(2g_i-1)
                    \qquad(i,i\text{ retained}).
 \end{aligned}
$$
Conversely these coordinates and the mean prescribe such an $R$ for every real low vector $g$. Squaring the coordinates and dividing by the basis norms gives (1).

## 2. A certificate without an eigenvalue computation

For **any** symmetric real array $h_{ij}$ on $LL$, put
$$
           b_i=\sum_{j\mid(i,j)\in LL}\lambda_j h_{ij},
           \qquad q_i=\sum_{j\mid(i,j)\in LL}\lambda_j h_{ij}^2 .
$$
The minimum in (1) is at least
$$
             \boxed{\displaystyle
          \sum_{i\ {\rm low}}\lambda_i\left(b_i-\frac{q_i}2-
                                                    \frac{b_i^2}{c_i}\right).}   \tag{2}
$$
Use $y^2\ge2yh-h^2$ at $y=1-g_i-g_j$, then $c_i g_i^2-2b_i g_i\ge-b_i^2/c_i$. This avoids assumptions on the convergence of an iterative method.

The [integer check](check_marked.py) chooses $h_{ij}=1-u_i-u_j$ from eight steps of a simultaneous iteration. At scale one the update before rounding is
$$
   u_i\gets\frac12\left(u_i+
        \frac{\sum_{j\mid(i,j)\in LL}\lambda_j(1-u_j)}
                     {c_i+\sum_{j\mid(i,j)\in LL}\lambda_j}\right),
     \qquad u^{(0)}=0 .
$$
Only the resulting test array matters. No accuracy or convergence guarantee for this iteration is used.

## 3. Cells and numerical bound

Use $n=6600$, $m=1536$ and scale $D=10^8$ in the check. For $6/11<r=j/n<55/93$, take $J=((j-1)/n,j/n]$. Here $6n/11$ is an integer. Set $b=2r-1$ and
$$
     v=\left\lfloor\frac{m A(b)}b\right\rfloor,\qquad
     C=\left\lfloor\frac{m(j-1)}{2nb}\right\rfloor .
$$
Skip $v\le m$. With $x=s_p/b$ use cells $((i-1)/m,i/m]$ for $2\le i\le v$. The low cells have $i\le m$. The high cells have $i>m$. Take
$$
 \begin{aligned}
    HH,\ HL &: \quad i+j'\le C ,\\
    LL &: \quad m+2\le i+j'\le v
 \end{aligned}
$$
with $i,j'$ of the indicated types. All high singles are used. The test $v\le C$ guarantees the size bound also for low-low pairs and high singles. For the strict inequalities of [the restriction estimate](MARKED_RESTRICTION.md) shrink the two ends of every cell slightly inward. The following means are strict lower bounds for the unshrunk ones:
$$
      \lambda_i^*=\frac1D\left\lfloor\frac{2D}{2i-1}\right\rfloor
             <\int_{(i-1)/m}^{i/m}\frac{dx}x ,
$$
by strict convexity of $1/x$. Thus all the bounds persist for some fixed shrinkage by finiteness. In particular the minimum prime exponent remains fixed and positive.

Use (1) with $\lambda_i^*$ before applying (2), by the monotonicity in Section 1. All iterates are multiples of $1/D$. In the row sum in the script the integer variables for $c_i,b_i,q_i$ represent $D c_i,D^2 b_i,D^3 q_i$. The row cost before division by $2D^3$ represents a lower bound for
$$
              2D^4 \lambda_i^*(b_i-q_i/2-b_i^2/c_i)
$$
by floor division, including negative contributions. The integer $z$ is at most $DZ$ and is positive. Thus $\lfloor D(z-D)/z\rfloor/D$ is a lower bound for $m_J$. The low neighbors of each $i$ form an interval of indices. Prefix sums permit the entire check with linear storage in $m$.

With each score multiplied by 11 to allow the indexing convention in the script, the numerator is $144291273797$. Hence
$$
 \boxed{\displaystyle
   \frac6{11}+\sum_J |J|m_J
        \ge\frac6{11}+\frac{144291273797}{11\cdot6600\cdot10^8}
        >0.565329 .}                                                  \tag{3}
$$
Only the unmarked initial interval has to be approached from below. The strict margin lets us choose a **fixed** $c_0<6/11$ with $c_0+\sum_J |J|m_J>0.565329$. The upper limit for the interval endpoints in this construction is not a claim of the same size for the comparison mass.
