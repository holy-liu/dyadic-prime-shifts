# A directed inequality for seven equally spaced points

Let $p=(p_A,p_B)$ be a pair of functions taking values in $[0,1]$ on a set of vertices. For an ordered pair of vertices define
$$
 F(x,y)=\max_{t=A,B}\min(p_t(x),1-p_t(y)).
$$
The same choice of $t$ must serve at both ends. The order matters. In [the application](ROUGH_RECTANGLES.md), $p_t$ is the proportion of columns with one of the two labels among columns of type $t$.

## 1. The bound

Take random vertices $v_0,\ldots,v_6$. Suppose the ordered pairs $(v_i,v_j)$ for
$$
             0\le i<j\le6,\qquad j-i\in\{1,2,4\}
$$
have the same distribution. It suffices that the pairs of profiles $(p(v_i),p(v_j))$ have the same distribution. Then
$$
                  \boxed{\mathbb E F(v_0,v_1)\le 605/884.}            \tag{1}
$$
An $o(1)$ difference in total variation costs $o(1)$ in (1), uniformly in the profiles. Equal spacing with step $D$, a translation invariant starting point and a distribution of $D$ invariant under doubling give an example. We use an asymptotic version with boundary errors.

There is an additional result for a specified label in §3. The distinction between the maximum in (1) and the specified label is essential.

## 2. An integer certificate

For $0<u<1/2$ replace a number $a$ in the unit interval by
$$
       d_u(a)=\mathbf1_{a\ge u}+\mathbf1_{a\ge1-u}.
$$
Its integral over $u$ is $a$. Except for threshold ties of measure zero, $d_u(1-a)=2-d_u(a)$. The map preserves minima and maxima. Write $x=d_u(p_A)+3d_u(p_B)$ and use $x_A=x\bmod 3,\ x_B=\lfloor x/3\rfloor$ for the two digits. With $y$ a second state, put $f(x,y)=\max_t\min(x_t,2-y_t)$.

There are fourteen matrices $T_{ij}$, one for each of the pairs in §1. The exact entries are in [SevenPointChecks.lean](SevenPointChecks.lean). Each hexadecimal constant contains the entries in row order starting at the right, four digits per entry. All entries include an offset of 4096. Their two properties are
$$
 \begin{aligned}
    \sum_{ij} T_{ij}(x,y)&=57344+77792 f(x,y),\\
    \sum_{ij} T_{ij}(x_i,x_j)&\le163824
                    \qquad(x_0,\ldots,x_6\in\{0,\ldots,8\}).
 \end{aligned}                                                       \tag{2}
$$
To find these matrices we used a linear program, adding constraints for words that violated the proposed bound. The verification uses only the integers. The Lean kernel verifies both assertions. For the second, fix entries at positions $1,2,4,5$. No two of the other three positions are joined, so one can maximize over each of them independently. This leaves $9^4$ choices of the four fixed entries. The [Python check](check_rough_rectangles.py) reads the same constants and also checks the sums directly.

Taking expectations in the second line, replace each edge by $(0,1)$ in its own matrix. The first line bounds the mean score by $(163824-57344)/77792$. Integration over an interval of length $1/2$ gives (1). All table entries are bounded, which proves the assertion about errors.

For a finite population of $m$ samples and profiles with common denominator $N>0$, the Lean theorem `seven_point` works directly with integer numerators. If each of the fourteen cost sums on $(0,1)$ exceeds the corresponding sum on its own edge by at most $e$ at each threshold, then
$$
 155584\sum_{\text{samples}} N F(v_0,v_1)
                       \le(106480m+14e)N .
$$
Here the $N$ thresholds use $\mathbf1_{k<v}+\mathbf1_{N\le k+v}$ for numerator $v$ and $0\le k<N$. This convention handles ties exactly. The proof includes the passage from the integer tables to the finite average.

## 3. When the labels are shared

Now take three vertices with the same distribution on each of the three ordered edges. Let $T\in\{A,B\}$ be a label attached to the first edge, with
$$
 \Pr(T=A\mid v_0)=p_A(v_0),\qquad \Pr(T=A\mid v_1)=p_B(v_1).
$$
Then
$$
          \boxed{\mathbb E\min(p_T(v_0),1-p_T(v_1))\le2/3.}         \tag{3}
$$
Errors tending to zero in the two conditional identities in mean absolute value and in the three edge laws in total variation are harmless.

Here is the second certificate. Put $s(A)=1,\ s(B)=-1$ and $\sigma(5)=1,\ \sigma(1)=-1$, zero elsewhere. There is a potential $\phi$ and there are three matrices $J_1,J_2,J_3$, given in the same Lean file with the offset subtracted. For all states and either label the kernel checks
$$
 \begin{aligned}
 12\min(x_t,2-y_t)+3s(t)(\sigma(x)+\sigma(y))
  &\le16+\phi(x)-\phi(y)+\sum_{j=1}^3 J_j(x,y),\\
 J_1(x,y)+J_2(y,z)+J_3(x,z)&\le0 .
 \end{aligned}                                                       \tag{4}
$$
On averaging the first edge, the potential cancels and the three matrix terms have nonpositive sum by the triangle inequality in (4). The expectation of the correction on the left is nonnegative. Indeed $v_0,v_1$ have the same marginal, so apart from the factor 3 it is the mean of $2\sigma(x)(p_A+p_B-1)$ at a single vertex. State 5 has digits $(2,1)$, forcing $p_A+p_B\ge1$. State 1 has digits $(1,0)$, forcing $p_A+p_B\le1$. Integrate over $u$ to obtain (3).

## 4. Why the label condition matters

Use the cycle of size 15 with the following states in order, starting at zero.

```
772761172762171
```

Take half the two digits as the two coordinates of $p$. Let $v_j=m+jD$ with $m$ uniform modulo 15 and $D$ uniform in $\{1,2,4,8\}$ independently. All fourteen ordered edges have the same distribution. The sum of the 60 scores $f$ is 82. Thus the unrestricted mean of $F$ is $41/60>2/3$. This gives a lower bound on the best universal constant in (1), within $0.00106$ of the upper bound. It makes no assertion about primes.
