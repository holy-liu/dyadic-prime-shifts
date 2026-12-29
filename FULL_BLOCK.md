# Deleting the target data on the entire cross block

Start with the prime-pair counts and set **every prescribed cross difference** to zero. Apply the clip as usual. Even the coefficients at those same cross differences change by $o(1)$ in the Euclidean norm of the entire block. There are about $(\log X)^2$ of them. This permits an [upper estimate for the negative tail](BLOCK_UPPER.md) using just the retained data.

We prove a larger range of deletion, identify [what returns on the two other blocks](BLOCK_RESPONSE.md), and show the significance of the fourth power of $\log X$ in the result. All estimates concern the actual primes.

## 1. The two tables

Use [the notation for the original split](CLIPPING.md#1-notation). In particular $Y=\log X$, $A=[1,K]$, $B=[K+1,L]$, $J=L-K$, $t=Y\Re(a\overline d)$ and $f(t)=[t]_5$. Write $e(x)=\exp(2\pi i x)$ and $m(h)=\int e(h\xi)\,d\mu_F$. The symmetric sets of cross and within-band differences are

$$
 \mathcal D=\{\pm(2^j-2^i)\mid i\in A,\ j\in B\},\qquad
 \mathcal W=\{2^i-2^k\mid i\ne k,\ i,k\text{ in the same band}\}.
$$

They are disjoint by the 2-adic valuation. Define

$$
 \Psi=\frac1Y\sum_{h\in\mathcal D}m(h)e(h\xi),\qquad
 d\lambda=d\mu_F/Y-\Psi\,d\xi,\qquad
 C(h)=\frac1Y\int e(h\xi) f(t)\,d\mu_F,\qquad
 C^\circ(h)=\int e(h\xi) f(t)\,d\lambda .
$$

Thus $C^\circ$ can be computed by retaining only $m(k)$ with $k\notin\mathcal D$ in the finite Fourier series for $d\mu_F/Y$. The diagonal is retained. Put $\Delta(h)=C(h)-C^\circ(h)$.

**Theorem.** For any family $\mathcal H_X$ with $|\mathcal H_X|=o(Y^4)$,

$$
 \boxed{\displaystyle
    \sum_{\substack{h\in\mathcal H_X\\ h\ne0,\ h\notin\mathcal W}}
               |\Delta(h)|^2=o(1).}                                  \tag{1}
$$

There is no size restriction on $|h|$ itself. In particular the whole of $\mathcal D$ can be included. The result also holds for every fixed continuous odd function of $t$ of polynomial growth in place of $f$. The proof is a refinement of [the earlier deletion estimate](DELETION.md#4-all-nonzero-clipped-translations).

For the original clip there are sets $\mathcal H_X$ of size $O(Y^4)$ outside $\mathcal D\cup\mathcal W\cup\{0\}$ for which

$$
 \boxed{\displaystyle
             \sum_{h\in\mathcal H_X}|\Delta(h)|^2
                       \ge 0.98957 P^2-o(1).}                        \tag{2}
$$

Here $P$ is the mean of $m$ on $\mathcal D$. See [the fourth-degree test](BLOCK_RESPONSE.md#2-four-distinct-powers). This is a lower bound in terms of $P$. We have no unconditional positive lower limit for $P$. In fact, when $P\to0$ the error for the bounded clip tends to zero even on the entire integer line, by interpolation of the first and fourth moments of $m$ on $\mathcal D$ and Parseval.

## 2. Two forced powers

For fixed odd $k\ge1$ consider $\Psi t^k$. First replace $m(h)$ by any even array $m_*(h)$ on $\mathcal D$ bounded in absolute value by a fixed $M$. Each summand in this expansion has size $O_{k,M}(Y^{-k-1})$. Its exponent is the sum of $2k+2$ signed powers with $k+1$ of each sign and $k+1$ in each band.

Use [the separation into groups](DELETION.md#3-counting-signed-powers) with $2k+2$ terms. In a representation of a fixed nonzero $h$, every nonzero group has only a bounded number of possible placements, working down from the largest. Every zero group uses at least two entries and has $O_k(Y)$ placements. If there are at most $k-1$ zero groups this gives $O_k(Y^{k-1})$ tuples. With $k$ such groups there are at most **two** terms left. There are two possible patterns.

* With two terms left their signs are opposite. They give a nonzero dyadic difference. An equal pair uses two indices from the same band, and $k+1$ is even. Therefore the two remaining terms are in the same band. This case only contributes on $\mathcal W$.
* With one term left the frequency is a signed power of two. A nonzero signed power with exponent $i<L$ is a difference of consecutive powers in range. The only ones outside $\mathcal W$ are $\pm 2^K$ and $\pm 2^L$. For this fixed number of exceptions use the general bound $O_k(Y^k)$.

Thus outside $\mathcal W\cup\{0\}$ all but at most four coefficients are $O_{k,M}(Y^{-2})$, and these four are $O_{k,M}(Y^{-1})$. The single-term case is one reason that the binary carries must be checked explicitly.

## 3. Passing to the actual weights

For a fixed odd polynomial the preceding estimates imply (1) for bounded arrays. For the true array use $m_*=\min(m,M)$ on $\mathcal D$. The [fourth-moment estimate](DELETION.md#2-elementary-bounds-on-the-removed-data) and its proof give a bounded Haar fourth norm for each of $\Psi,\Psi_*$, uniformly in $M$. By Parseval,

$$
      \|\Psi-\Psi_*\|_2^2\le
      \frac1{M^2Y^2}\sum_{h\in\mathcal D}m(h)^4\ll M^{-2}.
$$

For bounded $f$ this gives an error $O_f(1/M)$ in the Euclidean norm of the coefficients after multiplication. For polynomial growth first clip $f$ at height $D$ and use Hölder with the fourth norm of $\Psi$ and the fourth norm of the discarded part of $f(t)$. The latter tends to zero in the iterated limit by the [Haar moment calculation](DELETION.md#3-counting-signed-powers).

Finally approximate the bounded odd test by a fixed odd polynomial under the limiting Laplace law in $L^4$. The same approximation holds in the limit under Haar by moment convergence. Multiplication by $\Psi_*$ costs at most its bounded fourth norm in this step. Bessel's inequality works on all the selected frequencies at once. Taking $X$ large first, then sending the approximation errors to zero, proves (1). In particular the pointwise loss $1+\log Y$ in the prime-pair sieve does not cost any logarithmic factor in the cardinality threshold.

The [finite enumeration](check_block.py) includes the case of a three-term zero group. The [Lean file](BlockChecks.lean) checks finite implications. The asymptotic counting and approximation are written arguments.
