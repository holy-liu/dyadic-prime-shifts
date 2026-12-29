# Where the deleted data reappear

We compute the two within-band blocks of the error in [full block deletion](FULL_BLOCK.md) and exhibit a fourth-degree statistic which still sees the deleted data. The calculation explains both exclusions in that result.

Put $b=2\log 2$, $c=5/b$, $z=e^{-c}$ and
$$
 \gamma=1-(1+c/2)z,\quad a_0=b\gamma,\quad a_1=-bz\,c(c+1)/2.
$$
For each exponent $i$ let $R_i$ be the mean of $m(2^i-2^j)$ over the opposite band. On each band the mean of $R_i$ is $P$.

## 1. The two within-band blocks

At zero [the single projection](DELETION.md#5-the-zero-coefficient) gives $\Delta(0)=\gamma P+o(1)$. For either band $I_0=A,B$ we have
$$
 \boxed{\displaystyle
 \sum_{\substack{i,k\in I_0\\ i\ne k}}
 \left|\Delta(2^i-2^k)-
          \frac{a_0(R_i+R_k)+a_1P}{Y}\right|^2=o(1).}               \tag{1}
$$

In particular replacing all the row averages by $P$ would require a further argument. No row uniformity is assumed.

Here are details for $I_0=A$. In the calculation first use a fixed odd polynomial $p$ instead of the clip. Let $T=b(V-U)$ with $V,U$ independent exponential variables of mean one, and set $\gamma_p=\mathbb E[Tp(T)]/(2b^2)$. We claim that the two coefficients in (1) are then
$$
   a_{0,p}=b\gamma_p,\qquad
   2a_{0,p}+a_{1,p}=\frac1{2b}\mathbb E[(|T|/b-1)T p(T)].        \tag{2}
$$

For a monomial of odd degree $q$, fix $i,k$ separated by more than a sufficiently large constant depending only on $q$. By [the group count](FULL_BLOCK.md#2-two-forced-powers), only $q$ opposite-sign pairs and two forced entries can contribute to order $1/Y$. In the one-entry case the target would be a single power. The two forced entries are unique by the valuation. The remaining terms cost $O_q((1+\log Y)/Y^2)$ at each such coefficient. At the $O_q(Y)$ close targets use $O_q((1+\log Y)/Y)$, sufficient in squared norm.

Mark the two letters which come from $\Psi$. At most one can be forced, since one is in each band. When the forced letter in $\Psi$ is at $i$, the other letter of $\Psi$ can be any $j\in B$. What is left is the coefficient of $p(t)$ at a cross difference with endpoints $j,k$. The leading value is $\gamma_pY/(2KJ)$. Indeed the [three projections](ALL_DIFFERENCES.md#2-three-projections) give the projection onto $t$ with this multiplier $\gamma_p$ in the limit, and the leading pair count is constant over separated endpoints. Omitting the placements in a fixed neighborhood of $i$ or $k$ for the free letter, and forbidding free pairs close to the forced positions, loses one summation variable. Equivalently the separated coefficient is $\gamma_pY/(2KJ)+o_p(1/Y)$ uniformly, with the preceding close-position losses in the final sum. After multiplication by $m(2^i-2^j)/Y$ and summation, the leading term is $\gamma_p R_i/(2K)$. The same argument gives $\gamma_p R_k/(2K)$. The $o_p(1/Y)$ errors multiplied by row averages are harmless in the squared sum since the averages have bounded second moment by [the order estimate](DELETION.md#2-elementary-bounds-on-the-removed-data).

When neither marked letter is forced they occupy two distinct free pairs. Summing their positions gives $KJ P$ for a fixed orientation. Restrictions to separated placements, including separation from the remaining pairs, again cost at most $O_q(Y^{q-1})$ tuples before weights. Thus this part is the corresponding value for the constant array one, multiplied by $P$, up to the same errors. All leading placement counts for that array are polynomials in $K,J$ up to a loss of one free choice, so their normalized limits exist.

To evaluate the constant array, it suffices to test against $|Z_1|^2-1$, where $Z_1=\sqrt K\,a$, $Z_2=\sqrt J\,d$. This test is the sum of the within-band characters divided by $K$ and has bounded Haar second norm. For the constant array $\Psi=2KJt/Y^2$, and in the Gaussian limit $\mathbb E(|Z_1|^2-1\mid T)=(|T|/b-1)/2$. This follows by taking $V=|(Z_1+Z_2)/\sqrt2|^2$, $U=|(Z_1-Z_2)/\sqrt2|^2$ in the limit. Given the difference, the smaller of the two exponentials has mean $1/2$, and the phase cross term has mean zero. Consequently
$$
 \frac{2a_{0,p}+a_{1,p}}{2b}
    =\frac1{4b^2}\mathbb E[(|T|/b-1)T p(T)] .
$$
This proves (2). Both expressions are symmetric between the bands. Passing to $f(t)=[t]_5$ by the fourth-norm approximation of [full block deletion](FULL_BLOCK.md#3-passing-to-the-actual-weights) is valid also on the right of (1), by the row second-moment bound. With $r=|T|/b$ of density $e^{-r}$ on the positive axis,
$$
 \mathbb E[r\min(r,c)]=2-z(c+2),\qquad
 \mathbb E[(r-1)r\min(r,c)]=4-z(c^2+3c+4).
$$
This gives the stated $a_0,a_1$.

## 2. Four distinct powers

Let $\mathcal H_X$ consist of the frequencies
$$
 \pm(2^i+2^k-2^j-2^l),\qquad i,k\in A,\quad j,l\in B,
$$
with all six pairwise index distances at least four. These are outside $\mathcal D\cup\mathcal W\cup\{0\}$. Indeed a nonzero expansion with coefficients $\pm1$ and nonadjacent positions is unique by taking its least position and reading the sign modulo four after division. A difference with adjacent endpoints reduces to one power.

Let $H_4=\Re(Z_1^2\overline{Z_2}^2)$. Keeping only the terms with those separated indices changes $H_4$ by $o(1)$ in Haar second norm. There are $O(Y^3)$ omitted ordered tuples, each with coefficient $O(Y^{-2})$, and every frequency has bounded multiplicity even before removing close positions. For this multiplicity claim, consider possible zero groups. Opposite signs occur only in different bands, and two terms in the low band could add to a high power only if both indices equal $K$ and the high index is $K+1$. In this one case, choosing the zero group has bounded cost and the last power is fixed by the target. There is no full cancellation since the two high terms exceed the two low ones. The remaining possibility of no zero group gives bounded multiplicity by [the descending count](DELETION.md#3-counting-signed-powers).

The limiting squared norm of $H_4$ is $2$, by the independent complex Gaussians. Since $f\Psi$ has bounded second norm, the separated terms alone give the same limit in
$$
 \int H_4 f(t)\Psi\,d\xi
   =P\frac{\mathbb E[H_4 T f(T)]}{2b^2}+o(1).                     \tag{3}
$$
Here $H_4$ inside the expectation uses the Gaussian variables. Equation (3) is [the projection onto the cross block](ALL_DIFFERENCES.md#2-three-projections) for the test $H_4 f(t)$, which is invariant under simultaneous conjugation and simultaneous negation.

Condition on $r=|T|/b$. The real part of $Z_1\overline{Z_2}$ is $(V-U)/2$ and the mean square of its imaginary part given $V,U$ is $VU/2$. Given $r$, the mean of $VU$ is $(1+r)/2$. Thus the conditional mean of $H_4$ is $(r^2-r-1)/4$. The coefficient of $P$ in (3) equals
$$
  c_4=\frac18\int_0^\infty r\min(r,c)(r^2-r-1)e^{-r}\,dr
      =2-\frac z8(c^3+5c^2+13c+16)>1.40682 .
$$
Cauchy–Schwarz on the separated frequencies gives
$$
 \sum_{h\in\mathcal H_X}|\Delta(h)|^2
       \ge (c_4^2/2)P^2-o(1)\ge 0.98957P^2-o(1).
$$

[Exact rational bounds and finite checks](check_block.py) verify the constants and test the counting rules. The limit arguments are outside [the finite Lean file](BlockChecks.lean).
