# Analytic inputs and references

This file records the assumptions needed to apply the finite and Hilbert-space arguments to primes. It also gives the constructions behind the parameters. The reductions are conditional on these estimates. The public checks cover the stated finite computations. They do not verify the full analytic input list.

## Independent sampling

We use the notation and measures from [Clipping](CLIPPING.md#1-notation). The comparison with $Z$ is made on a subsequence. All constants in the final inequalities are independent of that choice.

### I1. Comparison weight and Fourier estimates

Assume that from every sequence $X\to\infty$ we can extract a subsequence and find real weights $Z$ supported on $I$ with the following properties.

[The full profile in Window](WINDOW.md) supplies these comparison estimates with a larger mass. It uses a different selection of products from the initial construction recorded below. For the fixed moments in [the full-tail inequality](WINDOW_TAIL.md) one can use the central profile instead.

* $\omega_F(\mathbb T)=1+o(1)$, by the prime number theorem.
* For $(J,J')=(F,Z),(Z,F),(Z,Z)$, the masses of $\omega_{J,J'}$ tend to the same $\theta\ge0.500343$. For each fixed $A>0$, their Fourier coefficients at $0<|h|\le X^{3/4}$ are $O_A(Y^{-A})$ uniformly.
* For $0<|h|\le4\sqrt X$ the coefficients of $\omega_F$ are $O((1+\log Y)/Y)$.

The last estimate is a two-position upper sieve estimate. To obtain the single power of $1+\log Y$, put a Selberg square on the second position while summing over primes at the first. Take squarefree $d\le X^{1/5}$ coprime to $2h$ and use the local factors

$$
 b_p(n)=\frac{1-(p-1)\mathbf1_{p\mid n+h}}{p-2},\quad
 b_d=\prod_{p\mid d}b_p,\qquad
 G_0=\sum_d\prod_{p\mid d}(p-2)^{-1}.
$$

On a prime pair the sum of $b_d$ is $G_0$. Its mean square in the independent unit-class model is $G_0$ since each factor has mean zero and variance $1/(p-2)$. The lower bound $G_0\ge(\varphi(2|h|)/(2|h|))\log(X^{1/5})$ follows by grouping the harmonic series according to the radical and dropping the part supported on primes dividing $2h$. The square uses moduli at most $X^{2/5}$ and coefficients bounded by $Y^{O(1)}\tau(l)^{O(1)}$ at modulus $l$, where $\tau$ counts divisors. Use the [maximal form of Bombieri–Vinogradov, Theorem B](https://arxiv.org/pdf/1803.01689#page=3). Cauchy–Schwarz absorbs the divisor weights by combining arbitrary logarithmic savings with the trivial error $O(XY^2/l)$ and the logarithmic moments of $\tau(l)$ with weight $1/l$. Finally $|h|/\varphi(|h|)\ll1+\log\log(3|h|)$.

**Origin of the comparison constant.** Let $\mu_{\rm M}$ denote the Möbius function and $c_q$ the Ramanujan sum. The starting weight on $I$ is

$$
 M_0(n)=\sum_{\exp(\sqrt Y)<q\le\sqrt X\exp(-\sqrt Y)}
                 \frac{\mu_{\rm M}(q)c_q(n)}{\varphi(q)} .
$$

The basic comparison with $M_0/2$ gives the half-mass model. The numerical improvement in I1 uses a second weight. Write

$$
 L_z(n)=\sum_{d\mid n}\mu_{\rm M}(d)(\log(z/d))_+,\quad
 V(n)=\sum_D\frac{\mu_{\rm M}(D)c_D(n)}{\varphi(D)}
             (L_{X^{r_D}}(n)-L_{X^{l_D}}(n)).
$$

For clarity, the product selection in this construction is as follows.

1. Take $N=40000,\ \tau_0=0.016,\ \kappa=0.5976,\ \gamma_0=0.532$. Group each prime according to the cell $((j-1)/N,j/N]$ containing $\log_X p$.
2. Choose decreasing indices $j_1>\cdots>j_k>\tau_0 N$ with $\sum_{a<i}j_a+3j_i\le\kappa N$ for every $i$. Require at least one cell wholly inside $[0.065,0.137]$. Mark the largest such index.
3. Form $D$ by choosing one prime from each cell. With $S=\sum_i j_i$, put $l_D=\max(0,1/2-(S-k)/N)$ and $r_D=\min(\tau_0,(\kappa-S/N)/3,\gamma_0-S/N)$. Use only $l_D<r_D$.

Take the inner product on $I$ with measure $1/(XY)$ and write $f=2F$. The proposed estimates are $\langle f,V\rangle\to m_0>0.0003787$, $\langle M_0,V\rangle\to0$ and, after extraction, $\langle V,V\rangle\to b_0\le m_0+0.00003865$. If the two initial inner products $\langle f,M_0\rangle,\langle M_0,M_0\rangle$ both tend to $1/2$, this gives

$$
 Z=\tfrac12(M_0+(m_0/b_0)V),\qquad
 \theta=\tfrac12+m_0^2/b_0>0.500343.
$$

The last scalar implication is in [check_clipping.py](check_clipping.py). The route to the estimates uses the truncated divisor-sum mean square (see [An on Graham's estimate](https://arxiv.org/abs/2206.10104)), the shifted prime estimate in [Lichtman, Theorem 1.7](https://arxiv.org/pdf/2309.08522#page=4), and completion of a reciprocal exponential sum using the marked prime. Verifying the diagonal estimates and uniform shifted error bounds for this specific $V$ remains a separate analytic task. I1 makes their role explicit.

### I2. The periodic contribution

Let $W_0$ be the product of the primes up to $50000$ and set
$Z_s(n)=\mathbf1_I(n)\mathbf1_{(n,W_0)=1}W_0/(2\varphi(W_0))$.
Write $G=F-Z$, $J=G-Z_s$ and $d\mu_{J,J'}=(2/X)\widehat J\,\overline{\widehat{J'}}d\xi$.
The properties used in §5 of the clipping argument are

$$
\begin{aligned}
 &\int u\,d\mu_{Z_s}\to\beta,\qquad
   \int u\,d\mu_{J,Z_s}=o(1),\\
 &\int (-u)_+\,d\mu_{Z_s}=o(1),\qquad
   \int (-u)_+\,d\mu_J=O(1).
\end{aligned}
$$

The fixed-modulus prime number theorem and cancellation of the comparison weight in fixed residue classes are relevant to the cross term. At a fixed rational point both bands have the same limiting periodic mean. The last bound requires control of the two individual band means in mean square.

For odd $p\mid W_0$ let $t_p$ be the order of $2$ modulo $p$, and $q$ the least common multiple of these orders. Counting coherent unit classes and averaging over the exponent difference gives

$$
 \beta=\mathbb E_{a\bmod q}
   \prod_{\substack{p\mid W_0\\p>2}}
      \left[\frac{p(p-2)}{(p-1)^2}\left(1+\frac{\mathbf1_{t_p\mid a}}{p-2}\right)\right]
       >1.2784733159593 .
$$

In the expansion the mean of a product of divisibility indicators is the reciprocal of the least common multiple of the selected orders. Discard terms with least common multiple above $25000$ and round down on a grid of mesh $10^{-23}$. All terms are nonnegative. The [period calculation](check_clipping.py) does this without constructing the whole period.

### I3. Independent upper cutoff

The required estimate is $\mu_F\{-u\ge0.38605\}=o(1)$. [Far Phase](FAR_PHASE.md) proves this estimate with the cutoff $0.35435$ and decay $O(Y^{-3/2})$, independently of D. A separate sharper target from the window analysis is $0.29670$ in place of $0.38605$. The sharper argument uses input D below. The main inequality does not need that sharpening.

The idea is to split the two bands into separate binary windows. For a block of $k$ consecutive exponents starting at $i$, take $H=2^k$ and $A_0=2^i$. A window of length $1/H$ in $A_0\xi$ has $A_0$ inverse images. After rational approximation with denominator $q\le\sqrt H$, expand the additive phases in characters modulo $A_0q$. The rows split into two orthonormal sets by the two halves of their indices. Two applications of Bessel's inequality let the error estimate count all lifts together. The proposed normalized bound after main-term subtraction is $X^{o(1)}H^{-1/2}$ per window when $A_0H\le2\sqrt X$. A pressure estimate and a separate bound for the rational main terms are needed to turn this into the stated cutoff. No independent verification of those steps is included here.

## Synchronized sampling

The notation for S1–S4 below is given in [Layers, §1](LAYERS.md#1-sampling). These inputs apply only to the scheme with matching classes.

* **S1. Fixed levels.** For every fixed $\eta>0$ take the iterated upper limit of the mass on $-u_b\ge\eta$ to be at most $4.123$. Assume that the mass above $0.322522+\epsilon$ tends to zero for every $\epsilon>0$. For the intermediate levels the required bound is the transfer estimate in [Layers, §2](LAYERS.md#2-the-layer-hypotheses). The proposed route uses D and Han's estimates. For the short-set argument use also $\sup_{|v|\le2\sqrt X,\ W\mid v} C_r(v)\le5$ for sufficiently large fixed period parameter and then sufficiently large $X$.
* **S2. Moving levels.** For the centered measure assume $\int m\,d\mu=O_B(1)$ and the small-level estimates stated in [Layers, §2](LAYERS.md#2-the-layer-hypotheses). These estimates bridge the gap between fixed levels and levels shrinking with $X$. In particular, evaluating a fixed-level bound directly at $\Delta_X$ would not be justified.
* **S3. Small nonzero translations.** Assume $\mu(\mathbb T)=O_B(Y)$ and $|\widehat\mu(h)|\ll_B 1+\log Y$ for $0<|h|\le4\sqrt X$. These follow by expansion about the fixed-class indicator and the upper sieve used in I1, with a fixed modulus factor allowed.
* **S4. Comparison for the signed central estimate.** Only [Clipping, §6](CLIPPING.md#6-a-signed-version-for-synchronized-sampling) uses this input. In a fixed unit class take the uncentered weight $P_r$ and the comparison weight $H_r\sum_{q}\mu_{\rm M}(q)c_q(n)/\varphi(q)$ using the range of $M_0$ above and $(q,W)=1$. Assume the comparison and off-zero estimates of I1 with normalization $(R/Y)(W/X)$ in the Fourier measures and $\theta=1/2$. This is the fixed-modulus Ramanujan comparison obtained by expanding the divisor sums and using Bombieri–Vinogradov. The extended product weight $V$ is unnecessary here.

### External inputs and scope

**D.** For each positive modulus and every Dirichlet character, the corresponding $L$-function has no zeros in $\Re s>1/2$, with the principal pole at $1$ excluded. This note treats D as an external input. [Andrew Sutherland's verification page](https://math.mit.edu/~drew/shortgrh/) describes the statements and checks of a separate [Lean project](https://github.com/lsernau/grh-lean/tree/72fead10). That project is not imported into this release.

**Numerical source.** Aolin Han, [Two primes and three powers of two](https://hexagonmath.org/pdf/2612.06076v1), especially Lemma 5, §§5–7 and Appendix C. The [source repository at revision 7030948](https://github.com/AolinHAN/Linnik-Goldbach-K3/tree/70309482945fc9009e916425d70f4536e67680e5) supplies the simplex values. The two-band exponents, synchronization and layer transfer used here require additional arguments. Han's theorem alone does not supply S1 or the fixed-split conclusion.

These references identify methods and numerical inputs. The authors of those papers have no stated role in checking this note.
