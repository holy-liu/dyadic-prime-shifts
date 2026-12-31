# Joint bounds for the two directions of the even determinant

We give a bound on the product of the two directional counts in the [even determinant](EVEN_DETERMINANT.md). The bound retains their difference, two quadratic error terms, and nonnegative contributions from the four-block layer and both signs of the six-block layer. We also give a lower sieve that charges an extra penalty only in the presence of a single mark.

The numerical conclusions for the [logarithmic determinant](LOG_MARK.md) are
$$
  \liminf_{\epsilon\downarrow0}\liminf_X\mathcal L_{X,\epsilon}
       \ \ge\ -199.709,                                             \tag{1}
$$
and, on any sequence $X_i$ on which the fixed split fails,
$$
  \limsup_{\epsilon\downarrow0}\limsup_i\mathcal L_{X_i,\epsilon}
       \ \le\ -0.52041796 .                                          \tag{2}
$$
Consequently a strict double liminf above $-0.52041796$ would suffice. The earlier target was $-0.485809$. The gap between (1) and (2) is large. The fixed split remains open here.

These are paper arguments building on earlier drafts. The [finite Lean identities](JointChannelChecks.lean) and [rational checks](check_joint_channels.py) cover parts of the proof. They do not verify the asymptotic sieve arguments.

## 1. The table

Use $Y=\log X$, $I=[X,2X)$, $I_*=[X+2\sqrt X,2X-2\sqrt X)$ and the [interior displacements and full singular series](COMPOSITE_COLUMNS.md#1-a-larger-obstruction-under-failure). Write
$$
 T(f,g)=\frac{Y^2}{\mathfrak S(2h)X}\sum_{n\in I_*} f(n-h)g(n+h),
 \qquad T_+(f)=T(P,f),\qquad T_-(f)=T(f,P),
$$
with $P$ the prime indicator. Use $E,B=E_2,K=B-E$ and $b=2\log 2$ as in [the even change of variables](EVEN_DETERMINANT.md#1-results-and-normalization). In particular the layers of $E$ count distinct prime-power blocks, and $B$ has weight twice the base-$x$ logarithm of the smaller block at $x$. Set
$$
 A=T(P,P),\qquad x_\pm=T_\pm(B),\qquad F=T(B,B).
$$
All four entries are nonnegative and uniformly bounded. By [equations (6)–(8)](EVEN_DETERMINANT.md#4-the-constants-in-the-even-layer-formula),
$$
 \begin{aligned}
 x_+&=2b-A-T(E,K)+o(1),& x_-&=2b-A-T(K,E)+o(1),\\
 A+x_\pm&=2+T_\pm(K)+o(1),\\
 \mathcal L_{X,\epsilon}&=16\,\mathbb E_h(AF-x_+x_-)
                                +O(\epsilon)+o_\epsilon(1).          \tag{3}
 \end{aligned}
$$
In the second line we used $T_\pm(E)=2-A+o(1)$. All single-displacement estimates in this note have uniform errors for the indicated $h$. The average is uniform over the interior displacements.

## 2. Complementary pairs and the sign of the sixth layer

For six full blocks with increasing log coordinates $a\le d\le c_1\le c_2\le c_3\le c_4$ summing to one, put
$$
 W(t)=\max(0,\min(a,t,a+d-t)),\qquad L(s)=W(1/2-s).
$$
The pointwise formula is
$$
 \boxed{\displaystyle E_6=4\left(
      \sum_{j=2}^4 L(c_1+c_j)-\sum_{j=1}^4 L(c_j)\right).}           \tag{4}
$$
Indeed group the subsets of the two smallest blocks first. Their alternating second difference of the positive part is
$$
      t_+-(t-a)_+-(t-d)_++(t-a-d)_+=W(t).
$$
The original ramp contributes a factor two. Complementation among the last four blocks sends $t$ to $a+d-t$ and leaves $W$ unchanged. The empty and full subsets contribute zero since $a+d\le1/3$. The six pairs reduce to three pairs counted twice. The four singletons and their complements have negative sign, giving (4).

Thus pair dominance gives $K=-E_6<0$ on this layer, and singleton dominance gives $K>0$. On four blocks $K=-E_4=4\min(u_{\min},(1/2-u_{\max})_+)\ge0$ by the [four-block formula](EVEN_DETERMINANT.md#2-the-four-block-term-as-a-bilinear-sum). These statements apply on the odd support of $E$.

## 3. Two inequalities with retained terms

Let $\mathcal C$ consist of odd squarefree integers in $I$ with four or six prime factors, all at least $X^z$, where $z=203/2000$. On this set let $k$ count the prime factors below $X^{3/10}$. Define
$$
 \Gamma=\mathbf1_{\mathcal C}(k/2-1)_+,\quad
 H=\mathbf1_{\mathcal C}\Psi^2,\quad H_1=\mathbf1_{\mathcal C}\Psi\Psi_0 .
$$
Here $\Psi,\Psi_0$ are the two [explicit divisor responses](MARKED_SQUARE.md#2-responses-to-the-prime-factors). The selected set is fixed before looking at the shift. On six factors in $\mathcal C$ we have $k\ge5$ since $4z+2(3/10)>1$. In particular $\Gamma\ge1.5$ throughout both six-factor sign regions.

Use the constants
$$
 \alpha=0.564,\quad c=0.18035,\quad r=0.819,\quad C=3.53296.
$$
The [single-mark calculation](MARKED_SQUARE.md#1-switching-off-the-extra-penalty) and the [two-profile square](MARKED_SQUARE.md#4-a-second-profile) give
$$
 \boxed{\begin{aligned}
 x_\pm+\alpha A&\ge c+\alpha T_\pm(\Gamma)-o(1),\\
 x_\pm+r^2 A+T_\pm(H)+Z_\pm^2/4&\le C+o(1).
 \end{aligned}}                                                     \tag{5}
$$
For the second line set $Z_\pm=4r-rA-T_\pm(J_1)-T_\pm(H_1)$, where $J_1$ is the product of the two responses on distinct odd semiprimes. Both the response on semiprimes and the upper estimate on $x_\pm$ include arbitrarily small first factors in the limit.

### A common restriction on the part left over

On $\mathcal C$ put $D=\min(|K|,\alpha\Gamma,H)$ and set $D=0$ elsewhere. Let $D^+$ and $D^-$ be its restrictions to $K>0$ and $K<0$, respectively. Write
$$
       K_*=K-D^++D^-,\qquad p_\pm=T_\pm(D^+),\quad n_\pm=T_\pm(D^-).
$$
The same portion of each layer has now been reserved in both inequalities. Substitution of (3) into (5) yields
$$
 \boxed{\begin{aligned}
 c-2+(1-\alpha)A+2n_\pm-o(1)
    &\le T_\pm(K_*)\\
    &\le C-2+(1-r^2)A-2p_\pm-Z_\pm^2/4+o(1).
 \end{aligned}}                                                     \tag{6}
$$
The twos result from retaining the sign of $K$ in (3) and absolute contributions in (5). In the lower inequality the positive portion cancels, while the negative portion enters twice. In the upper inequality the roles reverse.

For example, at the following limiting log coordinates the entries can be evaluated by rational arithmetic.

| Coordinates | $E$ | $\Psi^2$ rounded down to six decimals | $D$ rounded down to six decimals |
|---|---:|---:|---:|
| Four copies of $1/4$ | $-1$ | 0.670761 | 0.564000 |
| Six copies of $1/6$ | $2$ | 0.398586 | 0.398586 |
| Five copies of $1/8$ and one of $3/8$ | $-1/2$ | 0.600933 | 0.500000 |

These are profiles in the simplex, explained by (4) and the square formula. The strict positive lower bounds on $D$ persist on small relative neighborhoods. This does not give a positive lower bound for a prime partner on those neighborhoods.

## 4. The joint estimate

Put $Z_s=(Z_++Z_-)/2$, $Z_a=(Z_+-Z_-)/2$ and define
$$
 \begin{aligned}
 G_h &=r^2 A+\frac{T_+(H)+T_-(H)}{2}
                  +\frac{Z_s^2+Z_a^2}{4},\\
 \Delta_h&=\frac{T(E,K)-T(K,E)}{2}.
 \end{aligned}
$$
The simultaneous bound is
$$
 \boxed{\displaystyle
 (2b-A-T(E,K))(2b-A-T(K,E))+\Delta_h^2
                \le (C-G_h)^2+o(1).}                             \tag{7}
$$
The left side equals $((x_++x_-)/2)^2+o(1)$ by (3). The average of the two upper bounds in (5) is $C-G_h+o(1)$, using $Z_s^2+Z_a^2=(Z_+^2+Z_-^2)/2$. The average count is nonnegative, so squaring is legitimate up to a uniform vanishing error. This is an algebraic combination of two one-sided estimates. It uses the same profiles in both directions and does not assume probabilistic independence.

Since $0\le G_h\le C+o(1)$, a convenient weaker version is
$$
  AF-x_+x_-\ \ge\ -C^2+ AF+\Delta_h^2+C G_h-o(1).                 \tag{8}
$$
In particular if the upper limit of the average product approaches the rounded ceiling $C^2$ to within $\delta$, the total allowance for the mean square mismatch and $C G_h$ along such a sequence is at most $\delta+o(1)$. Both the common and opposite deviations of the cross term are charged. Dropping all gains gives (1) since $16C^2<199.709$.

Conversely, write $g_\pm=T_\pm(\Gamma)$. Along a sequence with $\mathbb E_h A\to0$, multiplying the lower bounds in (5) after adding $\alpha A$ gives
$$
 \limsup_{\epsilon\downarrow0}\limsup_i
 \left(\mathcal L_{X_i,\epsilon}
        +16\mathbb E_h[c\alpha(g_++g_-)+\alpha^2g_+g_-]\right)
                         \le -16c^2=-0.52041796 .                \tag{9}
$$
Indeed the added terms in the product are $O(A)$ by boundedness. The term $AF$ also has vanishing mean. This proves (2) by the [fixed-split equivalence](ZERO_TRANSLATION.md#2-four-counts-at-zero-translation).

### What is missing

The estimate controls simultaneous near-maximal counts. The fixed split would require excluding separation even at much smaller counts. For example (7) would give the desired strict threshold if
$$
 \limsup_X \mathbb E_h\big[(C-G_h)^2-\Delta_h^2-AF\big]
                         < 0.485809/16 .
$$
Neither (6) nor (7) proves this. The [symmetric parity model](JOINT_PARITY.md) satisfies the normalized inequalities, including the two signs of the sixth layer, and violates the proposed threshold. Additional information about the actual shifted integers is needed.
