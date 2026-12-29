# A joint inequality for shifts and even layers

The clipped coefficients of the true prime sum have to share a variance bound with a second set of statistics. These measure the deviations of different composite layers from proportionality to the same vector. The second set includes the zero shift. This strengthens a **lower** estimate involving the negative tail. An upper estimate for that tail is still needed.

## 1. The inequality

Use the [original two bands, cutoff and shifts](CLIPPING.md#1-notation), the [mixed vector](RANK_PROJECTION.md#1-mixed-coefficients) $\mathbf C(J,K)$ on $S_X\cup\{0\}$ and $\mathbf C(J)=\mathbf C(J,J)$. Take $F$ to be the prime weight, $V$ the signed even weight and $G=F-Z$ with $Z$ the [Ramanujan sum in the residual argument](RESIDUAL.md#2-half-of-the-gaussian-law). Put $\nu=\omega_G/\|\omega_G\|$. Thus

$$
       E_X=\sum_{h\in S_X}|C(F,F;h)|^2,\qquad
       t=Y\Re(a\overline d).
$$

Here $Y=\log X$ and $a,d$ are the two band phases. Fix a finite partition of the even layers into single ranks $2,4,\ldots,r$ and one remaining group. The last group is the tail beyond $r$. Write $V_j$ for the weight of a group, with limiting square mass $b_j$ from [the exact calculation](RANK_MASS.md#1-statements), using $\tau_r$ for the last group. All $b_j$ are positive, $\sum_j b_j=1$ and $\sum_j V_j=V$. Define

$$
 \mathbf M_j=\mathbf C(F,V_j),\qquad
 \mathcal Q_r=\sum_j \frac{\|\mathbf M_j+b_j\mathbf C(F)\|_2^2}{b_j}.
$$

**Theorem.** For any fixed even $r\ge2$, uniformly in admissible choices of $S_X$,

$$
         \boxed{\displaystyle
        16E_X+8\mathcal Q_r\le
                 \operatorname{Var}_\nu([t]_5)+o(1).}              \tag{1}
$$

Merging any groups can only decrease the extra term by weighted Cauchy–Schwarz. For just the two groups $W_r=\sum_{2\le k\le r,\ k\ {\rm even}}V_{[k]}$ and $V-W_r$, let $c=1-\tau_r$. The extra term before multiplication by 8 then equals

$$
                   \frac{\|\mathbf C(F,W_r)+c\mathbf C(F)\|_2^2}
                              {c(1-c)}+o(1).                       \tag{2}
$$

Neither (1) nor (2) requires the nonzero shifts to be chosen independently of the data.

Replacing (7) of [the change-of-cutoff proof](RESIDUAL.md#3-the-shift-energy-at-a-different-cutoff) by (1), with every scalar step unchanged, gives for $D=4.9965$ and $\kappa=0.400274$

$$
 \boxed{\displaystyle
 \liminf_X\left(P+N_D^*-\kappa E_X-\frac{\kappa}{2}\mathcal Q_r\right)
                         >0.0340617.}                              \tag{3}
$$

Thus an upper limit of $0.0340367$ on $N_D^*-\kappa E_X-(\kappa/2)\mathcal Q_r$ would suffice for the fixed split. Because of the extra subtraction, it would **not** on its own give the requested bound for $N_5-\kappa E_X$. We do not have either upper estimate.

## 2. Proof by disjoint supports and centering

For an integer weight $J$ let $j=2\widehat J/\sqrt{XY}$ denote its normalized Fourier transform when needed, so $d\omega_{J,K}=j\overline k\,d\xi$. All the normalized transforms of $F$ and the $V_j$, with all their selected character translates, have a Gram matrix equal up to $o(1)$ in operator norm to the following diagonal matrix. The entries are 1 for $F$ and $b_j$ for $V_j$. Indeed equal shifts use disjointness of the integer supports and the ordinary masses. All other entries have size $O((1+\log Y)/Y)$ by [the absolute pair estimates](ABSOLUTE_PAIRS.md#1-the-result), applied at the differences of the selected shifts. Multiplying by the number of entries in a row gives $o(1)$ for the off-diagonal sum, with the partition fixed.

We use in Euclidean norm

$$
 \begin{aligned}
 \mathbf C(G,F)&=\mathbf C(F)+o(1),&
 \mathbf C(G,V_j)&=\mathbf M_j+o(1),\\
 \mathbf C(G)&=\mathbf C(F)+o(1),&
 \sum_j\mathbf M_j&=-\mathbf C(F)+o(1).
 \end{aligned}                                                       \tag{4}
$$

The terms with $Z$ and a prime or $Z$ twice vanish by [the Gaussian comparison](RESIDUAL.md#3-the-shift-energy-at-a-different-cutoff), including the unshifted coefficient by zero limiting mean. For single layers use [mixed orthogonality](RANK_PROJECTION.md). The tail follows by subtraction since the normalized transform of $V-(2Z-F)$ has norm $o(1)$. This last error remains negligible in a clipped mixed vector by the Gram bound on the intact factor and the clip bound 5. The sum identity follows by the same approximation to $V$.

Let $\mu=\mathbb E_\nu [t]_5$. By (4) and $\|\omega_G\|=1/2+o(1)$, $\mu=4C(F,F;0)+o(1)$. Write $\mathbf c=\mathbf C(F)$ and $\mathbf z$ for its projection to the zero coordinate. Apply Bessel's inequality with the above Gram matrix to the normalized transform of $G$ multiplied by $([t]_5-\mu)/2$. Use the characters with the sign giving $e(h\xi)$ in the inner products. Since $G$ differs from $(F-V)/2$ by $o(1)$ in normalized norm, the centered vectors against $F$ and $V_j$ are

$$
                   \mathbf c-\mathbf z+o(1),\qquad
                   \mathbf M_j+b_j\mathbf z+o(1)
$$

respectively. The same Gram bound allows the error in the unweighted inner products. All vectors are bounded in norm by Bessel's inequality. Therefore

$$
 \|\mathbf c-\mathbf z\|^2+
    \sum_j b_j^{-1}\|\mathbf M_j+b_j\mathbf z\|^2
      \le \tfrac18\operatorname{Var}_\nu([t]_5)+o(1).
$$

Expand the second sum using $\sum_j(\mathbf M_j+b_j\mathbf c)=o(1)$ from (4). The left side becomes $2E_X+\mathcal Q_r+o(1)$, proving (1). The same sum identity gives (2).

## 3. Explicit Euclidean errors

For $\tau=\tau_r$ the following are unconditional upper limits for the whole vector, including zero.

$$
 \boxed{\begin{aligned}
   \limsup_X\|\mathbf C(F)+\mathbf C(F,W_r)\|_2
                  &\le\frac5{2\sqrt2}\sqrt{\tau-\tau^2/2},\\
   \limsup_X\|\mathbf C(F)-\mathbf C(W_r)\|_2
                  &\le\frac52\sqrt{2\tau-2\tau^2+\tau^4/4}.
 \end{aligned}}                                                      \tag{5}
$$

| Last retained rank | Mixed error at most | Self-correlation error at most |
| ---: | ---: | ---: |
| 2 | 0.793634 | 1.483365 |
| 4 | 0.517739 | 1.010893 |
| 6 | 0.343919 | 0.681039 |
| 8 | 0.229281 | 0.456595 |
| 10 | 0.152930 | 0.305283 |
| 12 | 0.101993 | 0.203815 |
| 16 | 0.045346 | 0.090677 |
| 20 | 0.020156 | 0.040310 |

These entries are rounded up using [the rational bounds](check_rank.py). Both errors are $O((2/3)^{r/2})$. This rate is for the cutoff by rank alone. The negative tail has an unbounded multiplier as $X$ grows and requires a separate argument. The numbers in this table cannot be used as error bounds for it.

For the proof, subtract the $Z$ component of each group. Put $W'=W_r-cZ$ and $R'=V-W_r-\tau Z$ with $c=1-\tau$. Each occurrence of $Z$ drops out of the clipped vectors by §2. In particular $V'=V-Z=W'+R'$ has $\mathbf C(V')=\mathbf C(F)+o(1)$. The limiting Gram entries on the normalized transforms are

$$
 \begin{aligned}
 \|V'\|_*^2&=1/2,&
 \|W'\|_*^2&=c-c^2/2,&
 \|R'\|_*^2&=\tau-\tau^2/2,&
 \langle V',W'\rangle_*&=c/2 .
 \end{aligned}
$$

Here the star refers to the limiting inner product. The entries follow by $Z=(F+V)/2+o(1)$ in that norm and disjointness.

For any two fixed linear combinations $H,K$ of the group weights, $F$ and $Z$, one has

$$
            \limsup_X\|\mathbf C(H,K)\|_2
                          \le (5/2)\|H\|_* \|K\|_* .                \tag{6}
$$

Indeed the Gram bound for translates at a single combination follows directly for the group weights and $F$. For $Z$ in the combination one may use the same Gram argument by writing $2Z=F+V+E$, where $\|\omega_E\|\ll Y^{-1/2}$ by [the ordinary norm estimate](UNITARY_NORMS.md#1-statement). In a mixed term with one $E$, put the coefficient polynomial on the other factor. In the term with two errors use $\sqrt{1+|S_X|}\|\omega_E\|=o(1)$. This proves (6) by duality and the clip bound. It avoids multiplying the error norm itself by the square root of the number of shifts.

Now $\mathbf C(F)+\mathbf C(F,W_r)=-\mathbf C(G,R')+o(1)$ by (4) and mixed orthogonality, so (6) gives the first bound in (5). For the second, in the limiting real inner product space consider the symmetric operator

$$
                    V'\otimes V'- W'\otimes W'.
$$

Its two eigenvalues have opposite signs, with product
$-\|V'\|_*^2\|W'\|_*^2+|\langle V',W'\rangle_*|^2$. Thus the sum of their absolute values is
$\sqrt{(\|V'\|_*^2+\|W'\|_*^2)^2-4|\langle V',W'\rangle_*|^2}$.
Use the spectral decomposition with fixed limiting coefficients and apply (6) to each normalized eigenvector. The limiting space can be realized formally with orthogonal basis $F$ and the group weights, replacing $Z$ by $(F+V)/2$ as justified in (6). Substitution of the displayed entries gives the second bound in (5).
