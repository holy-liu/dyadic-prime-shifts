# Removing the far negative frequencies for the actual primes

With independent exponents and the notation below, we obtain

$$
 \boxed{\mu_F\{-u\ge0.35435\}\ll (\log X)^{-3/2}.} \tag{1}
$$

This gives [input I3](INPUTS.md#i3-independent-upper-cutoff) at $0.38605$ with room to spare. It also transfers the [whole-tail inequality](WINDOW_TAIL.md) to the shorter tail. In particular

$$
 \boxed{\liminf_X(P+N_5-0.401912E_X-0.064922E_X^2)>0.0391634.} \tag{2}
$$

All estimates here use classical distribution results for zeros of Dirichlet $L$-functions. We make no assumption that those zeros have real part $1/2$. The **upper** bound on $N_5-0.400274 E_X$ remains open. So does the conclusion about the fixed split.

## 1. Measures and the three estimates

Let $X$ be a positive integer tending to infinity, $Y=\log X$, $I=[X,2X)\cap\mathbb Z$, $F=(Y/2)\mathbf1_{I\cap\mathbb P}$ and $d\mu_F=(2/X)|\widehat F(\xi)|^2d\xi$, with $e(x)=\exp(2\pi i x)$ and $\widehat F(\xi)=\sum_n F(n)e(n\xi)$. For $L=\lfloor(\log_2 X)/2\rfloor$ and $K=\lfloor L/2\rfloor$, let $a,d$ denote the averages of $e(2^i\xi)$ over $[1,K]$ and $[K+1,L]$, respectively. Set

$$
 u=\Re(a\overline d),\qquad \mathcal E=\{\xi:-u\ge0.35435\},\qquad H=\sqrt X .
$$

We use three supporting arguments.

* [Binary pressure](BINARY_PRESSURE.md) bounds how many words can give these averages. It also bounds how many medium denominators can have an arc meeting the exceptional set, as detailed below.
* [Short intervals in the prime spectrum](SHORT_SPECTRUM.md) gives, for any fixed $C>0$,

$$
 \mu_F\{\|\xi-\alpha\|\le C/H\}
 \ll X^{o(1)}\big(X^{-1/5}+D(\alpha)^{-1}\big),\qquad
 D(\alpha)=\min_{q\ge1}\{q+H\|q\alpha\|\}. \tag{3}
$$

* [Rational arcs and the odd part of a denominator](RATIONAL_TAIL.md) bounds the mass of $\mathcal E$ on

$$
 \mathcal U=\bigcup_{q\le X^{0.1332}}\{\xi\mid \|q\xi\|\le5X^{-0.3}\}
$$

by $O(Y^{-3/2})$. In particular powers of two in a conductor do not have to be bounded in advance.

The norms in (3) and the definition of $\mathcal U$ are distances to the nearest integer.

## 2. Two records of binary digits

Write $\mathcal H$ for the continuous, concave upper bound for word entropy from [the pressure calculation](BINARY_PRESSURE.md). The limit $z$ of the mean on a growing consecutive block has $\mathcal H(z)\ge0$. In a small box of means shrinking to $z$, the number of words on a block of length $k$ is at most $2^{k(\mathcal H(z)+o(1))}$. For limit points $z,w$ of the two bands on $\mathcal E$ the [box check](BINARY_PRESSURE.md#2-two-whole-bands) gives $\mathcal H(z)+\mathcal H(w)<0.8$. By compactness there is fixed slack. The first $L$ digits of $2\xi$ therefore cover $\mathcal E$ by $O(X^{1/5-\delta})$ grid intervals of length comparable to $1/H$, for some fixed $\delta>0$. This uses at most a polynomial in $Y$ choices of boxes of side $1/Y$ and the two inverse images under doubling.

We claim that for each dyadic denominator interval $Q\le q<2Q$,

$$
 \#\{h/q\bmod1:(h,q)=1,\ X^{0.1332}\le q\le X^{1/5},\
 \exists \xi\in\mathcal E,\ \|\xi-h/q\|\le5X^{-0.3}/q\}
 \ll Q X^{-\delta'} \tag{4}
$$

for a uniform $\delta'>0$. Otherwise, along a subsequence retain $X^{s-o(1)}$ or more fractions, where $\log_X Q\to s\in[0.1332,0.2]$. Choose a witness $\xi$ for each. Restrict to a common valuation $v=v_2(q)$ at logarithmic cost. Let $\log_X(q/2^v)\to j$ uniformly along a further subsequence. Then $0\le j\le s$ and $\log_X(2^v)\to s-j$.

Record the digits of each $\xi$ on each of the following two sets of positions, with lengths measured in units of $\log_2 X$.

$$
 D_1=[0,s+j],\qquad
 D_2=[0,s-j]\ \cup\ [s+0.3-2j,s+0.3].
$$

Every record has at least $X^{s-o(1)}$ possible words. Indeed the reduced fractions in the first record have spacing $\gg 2^v/Q^2=X^{-s-j+o(1)}$. The error in the frequency is $O(X^{-s-0.3+o(1)})$. For the second record, shift to the start of the last interval by multiplying the frequency by a power of two. This shift uses at least $v$ bits, since $0.3-j\ge0.1$. The shifted fractions have odd denominators of size $X^{j+o(1)}$ and distinct images have spacing $\gg X^{-2j+o(1)}$. The shifted errors are $O(X^{-2j+o(1)})$. Fractions with the same shifted image differ by a multiple of $2^{-v}$, so the first $v$ bits distinguish them up to bounded multiplicity. These spacing statements give at most $X^{o(1)}$ fractions per record, also when a segment has limiting length zero. Rounding all endpoints and the one-bit offset between $\xi$ and $2\xi$ costs $o(\log X)$ bits.

Split at the endpoints of both records and of both bands. Fix all segment means to boxes of side $1/Y$ by retaining a most frequent combination, and pass to limits $z_i$. Write $b_i$ for segment length divided by $1/4$ and $w_i$ for the average of the two record indicators on it. Each record separately bounds the number of fractions in the retained family. Averaging the logarithms of these bounds gives

$$
 4s\le \sum_i b_i w_i\mathcal H(z_i). \tag{5}
$$

Zero-length segments can be dropped. The [rational record calculation](BINARY_PRESSURE.md#3-the-weights-of-the-two-records) implies from (5) that the two band averages $z,w$ satisfy $-\Re(z\overline w)<0.354$. This contradicts membership in $\mathcal E$ and proves (4).

## 3. Summing the intervals

In every occupied binary grid cell outside $\mathcal U$ take one representative $\alpha\in\mathcal E\setminus\mathcal U$, omitting cells with no such point. By the first count and (3), the $X^{-1/5}$ costs have power saving, and so do all remaining costs for $D(\alpha)\ge X^{1/5}$.

Otherwise take a minimizing $q$ and the nearest integer $h$ to $q\alpha$. The fraction is reduced since otherwise reduction decreases the cost. It has $X^{0.1332}<q<X^{1/5}$ and $\|\alpha-h/q\|<X^{-0.3}/q$. Moreover

$$
 D(\alpha)^{-1}=\frac{1}{q(1+H\|\alpha-h/q\|)}.
$$

A distance range $[l/H,(l+1)/H)$ from the same fraction meets boundedly many grid cells. Thus the cost per fraction is $O((1+\log X)/q)$ before the factor $X^{o(1)}$. Now (4) saves a fixed power after summing over all dyadic denominator intervals. Adding the estimate on $\mathcal U$ proves (1).

Finally $P=\int u\,d\mu_F$ and $N_5$ retains the part $5/Y<-u<0.38605$ of the full integrand $(-u-5/Y)_+$. The discarded part is bounded by $\mathbf1_{\mathcal E}$ since $|u|\le1$. This proves (2). One can use **any fixed upper endpoint at least $0.35435$** here, and retain the nonlinear version of the bound in [Window Tail, §2](WINDOW_TAIL.md#2-keeping-the-square-in-the-variance-bound). The estimate gives no such freedom at the lower endpoint $5/Y$.

The supporting [integer checks](check_far_phase.py) and [Lean checks](FarPhaseChecks.lean) verify the stated finite parts. The analytic estimates, limit arguments and the complete fixed-split problem are outside the Lean file.
