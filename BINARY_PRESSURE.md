# Two binary word estimates

This file explains the integer program [check_far_phase.py](check_far_phase.py) used in [the negative-frequency estimate](FAR_PHASE.md). We need both a count on the whole word and another count on two sets of positions. This calculation concerns the doubling map only.

## 1. A finite family of entropy bounds

For $\lambda=(a+ib)/10^6$, $b\ge0$, let $V_\lambda(y)=\Re(\bar\lambda e(y))$ and

$$
 \mathcal L_\lambda h(x)=\sum_{2y=x\bmod1}\exp(V_\lambda(y))h(y).
$$

Each row $(a,b,P)$ gives a strictly positive continuous function $h$ with $\mathcal L_\lambda h\le \exp(p_\lambda)h$, $p_\lambda=P/10^8$. Include the conjugate by reflecting the circle and the zero direction with $p_0=\log 2$. Write $\lambda\cdot z=\Re(\bar\lambda z)$ and

$$
 \mathcal H(z)=\min_\lambda \frac{p_\lambda-\lambda\cdot z}{\log 2}.
$$

Use the union of the two direction arrays in the script. The first has 3185 directions before reflection. The second adds 1314 entries near the two real axes. Repeated inequalities have no effect.

A word of length $k$ for the initial digits of $y$ gives the first $k$ terms of the orbit starting at $y$ up to bounded error in their sum, by a geometric series. Alternatively use the exact $2^k$ preimages of a fixed final point. By positivity, $\mathcal L_\lambda^k1\ll_\lambda\exp(kp_\lambda)$. Thus words with mean $z$ in a box of diameter $\epsilon$ centered at $z_0$ number at most

$$
 O_\lambda(1)\exp(k(p_\lambda-\lambda\cdot z_0+|\lambda|\epsilon)).
$$

A single nonempty word gives $\mathcal H(z)\ge-O(1/k)$. The same proof with a one-sided constraint shows that words satisfying $\lambda\cdot z\ge p_\lambda-c\log 2$ number at most $O_\lambda(2^{ck})$. These estimates allow arbitrary digits after the recorded block.

**Checking the pressure.** Put $N=512$, $S=10^8$, $T=10^6$. Use linear interpolation for $\log h$ between the values $f_j/S$ at $j/N$, periodically. Floating point is used to suggest integers $a,b,f_j$ only. The following are upper bounds with integer rounding.

1. At a grid vertex the two preimages are vertices or half-steps of the grid. The routine `trig` bounds $S\cos(\pi j/N)$ from below. It brackets $\pi$ using Machin's identity and alternating arctangent sums. Round the cosine terms outwards on the scale $10^{15}$ through degree 32, subtract an upper bound on the degree-34 term and allow two further units for the argument error. Reflection, quarter turns and negation after a half turn give both bounds for sine and cosine. Use the bound appropriate for each sign to obtain upper integers $u,v$ for $S(V_\lambda+\log h)$ on the two branches.
2. The scaled logarithm of the sum of the branch weights is at most $\max(u,v)+S\log(1+\exp(-|u-v|/S))$. The second term is decreasing and convex in the distance. Reduce the distance to at most $16-1/S$ and interpolate upper values at multiples of $1/256$. Bound $\exp(-1/256)$ by the reciprocal of the first seven positive terms for $\exp(1/256)$. Use upward multiplication to get $z\ge\exp(-j/256)$ and $y\ge z/(2+z)$, $y<1/2$. Then $\log(1+z)\le 2\sum_{i=0}^{13} y^{2i+1}/(2i+1)+4y^{29}$.
3. On one mesh interval the two functions $\log h(y)$ are affine in $x$. The potential along a branch has second derivative of absolute value at most $\pi^2|\lambda|$. Hence adding $10|\lambda|/(8N^2)$ to both linear interpolants gives an upper bound. The logarithm of a sum of exponentials is increasing in each argument and jointly convex. The maximum of its vertex bounds minus $f_j/S$, plus the interpolation error, suffices for $p_\lambda$ on the whole circle.
4. In the fixed-width steps $|a|,b\le16T$, trigonometric values have size at most $S+1$, $|f_j|<300S$ and the rounded potentials have size below $25S$. The largest products in the potential sum, interpolated logarithm and curvature term are bounded respectively by $32T(S+1)$, $S^2/256$ and $240ST$. Outside the arrays the script uses arbitrary-precision integers and fractions.

## 2. Two whole bands

For $|z|,|w|\le1$ and both entropy bounds nonnegative the first check gives

$$
 -\Re(z\overline w)\ge0.35435
 \quad\Longrightarrow\quad
 \mathcal H(z)+\mathcal H(w)<0.8. \tag{1}
$$

Write $x,y$ for the real parts and $r,t$ for the absolute imaginary parts, so $-\Re(z\overline w)\le rt-xy$. If the sum were at least $0.8$, choose $l\in[0,1]$ with $\mathcal H(z)\ge0.8l$ and $\mathcal H(w)\ge0.8(1-l)$. The check covers $x,y,l$ by boxes. By symmetry take $x\ge y$. The two real coordinates are always on the same dyadic mesh, so the upper triangular half is covered including ties.

Use scale $W=2^{19}$ for $x,y,l$ and $10^5W$ for the bounds on $r,t$. Real directions restrict the possible interval of $l$. A direction $(a,b,P)$ with $b>0$ gives

$$
 100b\,r\le P-100a x-0.8S(\log 2)l.
$$

Use the smaller value of $ax$ at the two endpoints, the lower endpoint of $l$ and $\lfloor0.8(69314717)\rfloor$ in place of $0.8S\log 2$. Do the same for $t$ using $1-l$. A floating computation chooses a direction, then the bound is recomputed with integers and rounded upwards. A negative bound rules out the box. Otherwise use the minimum of the four corner products for $xy$ and the two upper bounds for $rt$. The check prunes a nonempty box only with a **strict** bound below $0.35435$. It splits unresolved boxes along the entropy coordinate or both real coordinates and fails if the minimum mesh would not suffice.

## 3. The weights of the two records

Use $s,j,D_1,D_2,b_i,w_i,z_i$ from [the record argument](FAR_PHASE.md#2-two-records-of-binary-digits). In each band conjugate all the $z_i$ together if needed so the band means are $z=(x,y)$ and $w=(v,r)$ with $y,r\ge0$. This preserves the entropies. The original negative dot product is at most $-xv+yr$.

For a direction $\lambda$ of the first array and $a=0,1/2,1$, compute an upper bound $b_a(\lambda)$ satisfying

$$
 a\mathcal H(Z)\log 2+\lambda\cdot Z
 \le p_\lambda+b_a(\lambda)\log 2
 \quad(|Z|\le1,\ \mathcal H(Z)\ge0).
$$

To do so choose nonnegative $v_j$ of sum at least $a$ and directions $\lambda_j$ of the first array, allowing zero. An upper bound for the right-hand correction before division by $\log 2$ is

$$
 \sum_j v_j p_{\lambda_j}-p_\lambda+
 \left\|\lambda-\sum_j v_j\lambda_j\right\|_1 .
$$

This follows by adding the pressure inequalities. The residual norm uses the two coordinates separately. The routine `lifted2` uses rational candidates from one or two radii at the same nominal angle, checking the actual rounded vectors. The zero direction uses the upper bound $0.69314719$ for its pressure. Bound $\log 2$ in the division using the endpoint appropriate to the sign, rounding up at scale $10^8$.

Assume [the record bound (5)](FAR_PHASE.md#2-two-records-of-binary-digits). For any pair $\lambda,\gamma$ of selected directions, summing the bounds over the two bands yields

$$
 \lambda\cdot z+\gamma\cdot w\le p_\lambda+p_\gamma+
 (\log 2)\left(
   \sum_{i\text{ low}} b_i b_{w_i}(\lambda)+
   \sum_{i\text{ high}} b_i b_{w_i}(\gamma)-4s\right).
$$

Each band's lengths at weights $0,1/2,1$ are piecewise affine functions of $s,j$. In the region $0.1332\le s\le0.2$, $0\le j\le s$, the only additional boundaries needed are

$$
 s+j=0.25,\qquad s-2j=0.25-0.3,\qquad 3j=0.3 .
$$

Indeed $s-j$ is always in the first band, $s+0.3$ is in the second, $s+0.3-2j\ge s-j$ and the latter interval starts before $s+j$ exactly when $3j\ge0.3$. Compute the maximum at all eleven vertices and enlarge it to at least zero. Denote the result for row $i$ of the direction pairs by $B_i$.

## 4. Covering all angles

Use $h_i=(-\gamma_{ix},\gamma_{iy})$ for the pairs $(\lambda_i,\gamma_i)$. The directions $h_i$ run in the upper half-plane from the positive to the negative real axis with all consecutive determinants positive. Hence $z\ne0$ can be written as $z=\rho h_i+\sigma h_l$ with $l=i+1$ and $\rho,\sigma\ge0$, $\rho+\sigma>0$. The case $z=0$ has zero dot product. Set $P_i=\lambda_i\cdot h_i$ and $D_{il}=\lambda_i\cdot h_l+\lambda_l\cdot h_i$. The two support inequalities give

$$
 -xv+yr\le\rho B_i+\sigma B_l-P_i\rho^2-P_l\sigma^2-D_{il}\rho\sigma.
$$

For $T_*=0.354$ the script verifies $a_i=4T_*P_i-B_i^2>0$ and $d=2T_*D_{il}-B_iB_l\ge0$ or $d^2<a_i a_l$ in the negative case. Subtract the right side from $T_*$ and multiply by $4T_*$. The result

$$
 (2T_*-\rho B_i-\sigma B_l)^2+a_i\rho^2+2d\rho\sigma+a_l\sigma^2
$$

is strictly positive. This gives $-xv+yr<0.354$ as required. The angle inequalities hold throughout each cone, including its two bounding rays.
