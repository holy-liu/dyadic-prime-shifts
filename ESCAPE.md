# Zero and nonzero shifts use different integers

Take [the oriented notation](SHIFT_CLASSES.md#2-testing-an-integer-vector). For fixed $0<\epsilon<1$ let $\Pi_\epsilon$ be the coordinate projection on
$$
          \mathcal R_\epsilon=\{n\in I:P^-(n)\ge X^\epsilon\},
$$
where $P^-$ is the least prime factor. Let $J_\epsilon=\mathbf1_I-\Pi_\epsilon$, with $\mathbf1_I$ denoting projection on $I$. The inputs to the test below are Fourier multipliers of primes or of the residual $g$. The projections **act on the integer output** of the multiplier.

## 1. Separation

For every fixed $\epsilon$ the original nonzero clipped energy satisfies
$$
 \boxed{\displaystyle
 E_X=\sum_{h\in S_X}\left|\tfrac12
       \langle J_\epsilon f(T)a,a(\cdot+h)\rangle\right|^2+o(1).}       \tag{1}
$$
At $h=0$ the analogous expression with $J_\epsilon$ is identically zero. With the residual one can retain the class of the prime and a larger coefficient in the norm bound. Define
$$
    E_{W,X}=\sum_{h\in S_X}\mathbb E_r|C_r^\circ(h)|^2,\qquad
    B_{W,X}=\mathbb E_r |C_r^\circ(0)+\gamma p_r|^2 .
$$
Then $E_{W,X}\ge E_X+o(1)$ by averaging, and
$$
 \boxed{\begin{aligned}
        8 E_{W,X} &\le \|J_\epsilon f(T)g\|^2+o_{W,\epsilon}(1),\\
 \limsup_{\epsilon\downarrow0}\limsup_X
        (8 B_{W,X}-\|\Pi_\epsilon f(T)g\|^2)&\le0 .
 \end{aligned}}                                                       \tag{2}
$$
In fact the first line localizes all the nonzero entries in [the oriented formula (2)](SHIFT_CLASSES.md#2-testing-an-integer-vector), in array norm. This holds for any fixed linear combination of $Tg$ and $f(T)g$ if $\|Tg\|=O(1)$. The [unlocalized tail test](RESCALED.md) needs no boundedness hypothesis on $\|Tg\|$.

## 2. The elementary support estimate

For fixed $\epsilon,\delta>0$ and $0<|h|\le2\sqrt X$,
$$
 \#\{n\in\mathcal R_\epsilon:n+h\in\mathcal R_\delta\}
              \ll_{\epsilon,\delta}\frac X{Y^2}
                       \frac{|h|}{\varphi(|h|)} .                    \tag{3}
$$
This is the [two-position upper sieve](SHIFTED_SUPPORT.md#2-a-positive-sieve-with-two-kinds-of-residue-classes). Sieve $n(n+h)$ up to $X^{\min(\epsilon,\delta,1/1000)}$. At each odd prime the number of forbidden classes is two, or one when the prime divides $h$. The quotient of the two local survival factors is $(p-1)/(p-2)$, whose product over odd primes dividing $h$ is bounded by an absolute multiple of $|h|/\varphi(|h|)$. One may omit the prime 2 for this upper bound. In particular (3) is $O_{\epsilon,\delta}(X\ell/Y^2)$.

For $a(\cdot+h)$ the sum over $h\in S_X$ of the squared norms on $\mathcal R_\epsilon$ is $O_\epsilon(|S_X|\ell/Y)=o(1)$. The portions off $I$ have total squared norm $O(|S_X|Y/\sqrt X)=o(1)$ by the length of the boundary intervals. Apply Cauchy–Schwarz against $f(T)a$, of norm $O(1)$. The full vector is bounded by the Gram estimate for translates of $a$, so taking the difference of squares proves (1). This proof alone does not yield the coefficient 8 for the residual in (2).

## 3. Approximation of an entire family of translates

Write $V$ for the [signed weight on even numbers of distinct prime factors](ABSOLUTE_PAIRS.md#1-the-result), in its original normalization. For $0<\delta<1$ let $U_\delta$ be its restriction to squarefree $n$ in $\mathcal R_\delta$. We have
$$
       \lim_{\delta\downarrow0}\limsup_X
                   \|g-(a/2-U_\delta)\|=0 .                          \tag{4}
$$
Indeed $Z$ of [the oriented test](SHIFT_CLASSES.md#2-testing-an-integer-vector) differs by $o(1)$ in norm from $a/2+V$. To see this, first drop $w$ at cost $O_W(1/Y)$. The finite factor $c\mathbf1_{(n,W)=1}$ is exactly $\sum_{d\mid W}\mu(d)c_d(n)/\varphi(d)$. The expanded Ramanujan sum contains all squarefree denominators through $Q$ and possibly some in $(Q,WQ]$. The extra strip has squared norm $O_W(1/Y)$ by the diagonal sum and rounding. The same comparison with $W=2$, omitting also the bottom range through $\exp(\sqrt Y)$ at squared cost $O(Y^{-1/2})$, gives twice [the half-mass weight](RESIDUAL.md#2-half-of-the-gaussian-law). Now use [the ordinary norm comparison](UNITARY_NORMS.md#1-statement) and the negligible higher powers as in [the layer comparison](RANK_PROJECTION.md#1-mixed-coefficients). Finally the least-prime cutoff in [the absolute estimates](ABSOLUTE_PAIRS.md#1-the-result) gives a squared loss $O(\delta^{1/5})$ in the inner limit, and repeated factors above the cutoff affect $O(X^{1-\delta}+\sqrt X)$ integers with weights $O_\delta(Y)$.

For $u=g-(a/2-U_\delta)$ write $u_{r,h}$ with the same translation and class convention as $g_{r,h}$. We need the stronger conclusion
$$
 \lim_{\delta\downarrow0}\limsup_X\
 \sup_{\sum_{r,h}|\alpha_{r,h}|^2\le1}
 \left\|\sum_{r\bmod W}^{*}\sum_{h\in\mathcal S}\alpha_{r,h}\sqrt v\,u_{r,h}\right\|
       =0 .                                                         \tag{5}
$$
The star restricts $r$ to the units. We use (4) on the diagonal, with $W$ fixed. For different shifts each Gram entry is $O_{\delta,W}(\ell/Y)$, as we now verify. This suffices by the row bound and avoids a growing loss on the diagonal.

* Two terms from $a,U_\delta$ use (3) and the pointwise bound $O_\delta(Y)$. Terms from $Z$ against $Z$ or $a$ use the period and progression estimates of [the oriented calculation](SHIFT_CLASSES.md#3-correlations-at-one-displacement).
* For $Z$ against $U_\delta$ fix the two compatible classes. Write $s$ for the nonzero difference. The [progression estimate on a fixed even layer](RANK_PROJECTION.md#2-a-fixed-number-of-large-prime-factors) applies to each of the finitely many layers $k\le1/\delta$. The same proof allows moduli $Wd$ for $d\le Q$ since the fixed factor preserves the saving from $Q/\sqrt X=\exp(-\sqrt Y)$. In expanding $Z$ the absolute coefficient at a given $d$ is bounded by a power of $Y$. The weight $w$ on the overlap is handled by partial summation.
* As in [the mixed calculation](RANK_PROJECTION.md#3-nonzero-coefficients-of-the-mixed-measure), a nonunit at a prime of $d$ forces a prime factor $\ge X^\delta$ of $s$ at the rough position. These terms and the errors in replacing the coprime total by the unrestricted total have power savings. The fixed class is a unit at $W$ and $(d,W)=1$. The remaining main multiplier, apart from fixed normalization, is $\sum_{q\le Q,(q,W)=1}\mu(q)^2c_q(s)/\varphi(q)^2$. Its absolute value is $O_W(\ell)$ by the local product and [the tail bound](LOW_ARCS.md#1-separating-two-ranges). The normalized total of $|U_\delta|$ with weight $1/X$ is $O_\delta(1)$ by the one-position sieve or by counting products of a bounded number of large primes. This gives the claimed $O_{\delta,W}(\ell/Y)$.

This proves (5).

## 4. Projecting the tests

For fixed $\delta$ use the vectors of $a/2-U_\delta$ at **nonzero** shifts. The sum of their squared norms on $\mathcal R_\epsilon$ and off $I$ tends to zero by (3) and the boundary estimate of §2. This also bounds the squared operator norm of that restricted family up to the fixed class factor. By (5) the operator norm tends to zero for the original $g_{r,h}$ there as well, taking $\delta\downarrow0$ last. Duality proves that for every sequence of vectors $H$ of bounded norm,
$$
 \sum_{h\in S_X}\mathbb E_r
       |L_h(H)_r-L_h(J_\epsilon H)_r|^2=o_{W,\epsilon}(1).
$$
At zero (4) gives $\lim_{\epsilon\downarrow0}\limsup_X\|(1-\Pi_\epsilon)g\|=0$, by taking $\epsilon\le\delta$ for each fixed approximation. The same is true on each fixed class. Apply these facts to $H=f(T)g$ and use the Gram bound (2) in [the oriented test](SHIFT_CLASSES.md#2-testing-an-integer-vector) on the two projections separately. This proves (2) here.

The result separates two sources of energy. It gives no small upper bound yet for the norm of the output on either source. In particular the fact that the input $g$ is concentrated on $\mathcal R_\epsilon$ in the iterated limit does not imply that $f(T)g$ is concentrated there.
