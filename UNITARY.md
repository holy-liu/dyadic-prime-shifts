# A reduction to integers with an even number of distinct prime factors

We give a second arithmetic interpretation of the signed four-power test. One argument of the correlation is still a true prime. At the other argument all prime powers of the same prime are treated as a single block. This makes the cancellation exact on integers with at least three and an odd number of distinct prime factors, including those divisible by a square.

## 1. The identity for primes and the remaining test

Use $I=[X,2X)$, $Y=\log X$, and the normalized prime-pair count $m(h)$ and local product $B(h)$ of [the fourth-moment test](FOURTH.md#1-a-sufficient-estimate). Let $\omega(n)$ here count **distinct** prime factors. Write $d\parallel n$ for $d\mid n$ and $(d,n/d)=1$. Define, for $n>1$,

$$
 \begin{aligned}
 U(n)&=\frac{2}{\log n}\sum_{d\parallel n}
                 (-1)^{\omega(d)}\left(\log\frac{\sqrt n}{d}\right)_+,\\
 M_{\rm ev}(h)&=\frac{Y^2}{2X}
       \sum_{\substack{p\in I,\ p+h\in I\\\omega(p+h)\ {\rm even}}}U(p+h),
 \qquad
 \alpha_X=\frac{Y^2}{X}\sum_{p\in I}\frac1{\log p}.
 \end{aligned} \tag{1}
$$

The letter $p$ in a sum denotes a prime. The prime number theorem gives $\alpha_X\to1$. The summand of $M_{\rm ev}$ need not be nonnegative.

**Theorem.** Fix $0<\delta<1$ and $C>0$. For any complex weights supported on nonzero even $|h|\le X^{1-\delta}$ with $\|w\|_1\le Y^C$, we have, for any fixed $A>0$,

$$
 \boxed{\displaystyle
 \left|\sum_h w_h\big(m(h)+M_{\rm ev}(h)-2\alpha_X B(h)\big)\right|
 \ll_{A,C,\delta}\sqrt Y\,(1+\log Y)^5\|w\|_2+Y^{-A}.} \tag{2}
$$

In particular take the weights $w_h$ obtained by grouping the coefficients $2\sigma_i\sigma_j\sigma_k\sigma_l/(YN^2)$ of the starred sum in [the fourth-moment test](FOURTH.md#1-a-sufficient-estimate) by displacement. Then $\|w\|_2\ll1/Y$ by the [bounded multiplicity argument](DILATIONS.md#1-a-bound-past-the-square-root), and $\sum_h w_h B(h)=o(1)$ by [cancellation of the complete local product](LOCAL_PRODUCT.md). Consequently

$$
           T_X^\circ=-\sum_h w_h M_{\rm ev}(h)+o(1). \tag{3}
$$

If the normalized cross count $P$ tends to zero along any sequence, [the fourth-moment lower bound](FOURTH.md#3-an-arithmetic-lower-bound) forces

$$
      \limsup\sum_h w_h M_{\rm ev}(h)<-0.42618185
$$

along that sequence. A lower limit of $-0.426$ or greater for this composite sum over all $X$ would suffice to prove the fixed split. **That one-sided bound remains open.**

For the original uniform average over $h=2^j-2^i$ with $i$ in the first band and $j$ in the second, the same theorem gives

$$
             P+\mathbb E_{i,j}M_{\rm ev}(2^j-2^i)
                 =2\alpha_X\mathbb E_{i,j}B(2^j-2^i)+o(1).
$$

This relation involves exactly the given shifts with no additional translation.

## 2. Pairing complementary unitary divisors

Write $n=b_1\cdots b_k$, where the $b_i$ are the full prime powers for the distinct primes dividing $n$. Put $x_i=\log b_i/\log n$. For $S\subseteq\{1,\ldots,k\}$ let $z_S=1-2\sum_{i\in S}x_i$. Then

$$
                   U(n)=\sum_S (-1)^{|S|}(z_S)_+ .
$$

Complementation takes $z_S$ to $-z_S$. For odd $k$ it also reverses the sign. Thus $2U(n)=\sum_S(-1)^{|S|}z_S$. When $k\ge2$ the latter sum vanishes by separate cancellation of the constant term and of each coordinate. At $k=1$ one has $U(n)=1$. At $k=2$ one gets $2\min(x_1,x_2)$.

The contribution of higher prime powers to (2) costs $O(Y^{C+3}/\sqrt X)$ since there are $O(\sqrt X\,Y)$ in $I$ and at most one $p$ for each power and shift. Hence we may evaluate the full $U(p+h)$ average to recover $m(h)+M_{\rm ev}(h)$.

## 3. A decomposition by powerful moduli

Write $f(d)=(-1)^{\omega(d)}$. Inside the full average replace

$$
 \frac{Y}{\log(p+h)}\left(\log\frac{\sqrt{p+h}}d\right)_+
 \quad\text{by}\quad
 W_d(p)=\frac{Y}{\log p}\left(\log\frac{\sqrt p}d\right)_+ .
$$

Each change costs $O(X^{-\delta})$ by the Lipschitz bound on this range. We can also drop the condition $p+h\in I$ after this replacement. The boundary has $O(X^{1-\delta}+1)$ possible primes per shift, and both errors cost $O(X^{-\delta+o(1)})$ after normalization and summation, using the elementary divisor bound $\tau(n)=n^{o(1)}$. Thus the full average is, up to such an error,

$$
 \frac{Y}{X}\sum_{d\le\sqrt{2X}} f(d)
       \sum_{a\mid d}\mu(a)\sum_h w_h
           \sum_{\substack{p\in I\\p\equiv-h\bmod ad}} W_d(p). \tag{4}
$$

This is inclusion-exclusion for $(d,(p+h)/d)=1$ when $d\mid p+h$.

For each nonzero term, factor $ad=gr$ with $g$ consisting of **all** the prime powers in $ad$ at primes dividing $a$. Then $a=\operatorname{rad}(g)$, each prime dividing $g$ occurs at least twice, and $(r,g)=1$. We call such a $g$ powerful and include $g=1$. Conversely every such $g,r$ specifies a unique pair

$$
                 a=\operatorname{rad}(g),\qquad d=gr/a .
$$

In particular $g\ge a^2$ and $r\le D_g=\sqrt{2X/g}$. The actual restriction on $d$ can only shorten this range. This saving on the length of $r$ matches the progression length in [the large-sieve estimate](DILATIONS.md#1-a-bound-past-the-square-root).

We will replace the inner progression counts in (4) by their average on the units, keeping the factor $\mathbf1_{(h,gr)=1}$. The following bounds justify the replacement even when $g$ is large. Every powerful number has a unique expression $u^2v^3$ with $v$ squarefree, by inspecting the exponents. Hence there are $O(\sqrt T)$ up to $T$, since $\sum_v v^{-3/2}$ converges. In particular

$$
 \sum_{\substack{g\le T\\g\ {\rm powerful}}}g^{-1/2}\ll\log(2T),\qquad
 \sum_{\substack{g>T\\g\ {\rm powerful}}}g^{-1}\ll T^{-1/2}. \tag{5}
$$

Take $G=Y^{2(A+C+10)}$. In both the actual and the predicted sums, the total cost from $g>G$ is $O(Y^{-A})$. Indeed $|W_d|\ll Y$, $gr=ad\le 2X$, and there are at most $X/(gr)+1$ integers in a progression. For the prediction use $1/\varphi(gr)\ll Y/(gr)$. By (5) the sum of $1/(gr)$ over this range is $O(Y/\sqrt G)$ and the total number of pairs is $O(\sqrt X\,Y)$. These estimates absorb the normalizing factor, the weights and both endpoint errors.

For $g\le G$, use partial summation. For each $d$ the function $W_d$ is nonnegative and nondecreasing, so the cost for the corresponding $g,r$ in (4) is bounded by

$$
         \frac{2}{X}W_d(2X)\max_t|\Delta_{gr}(t,-1)|.
$$

Here $\Delta$ uses exactly the same weights $w_h$ as (2). For $gr\le \sqrt X/Y^{B_0}$ use the [maximal Bombieri–Vinogradov estimate](DILATIONS.md#2-small-conductors) with enough logarithmic saving to absorb $G$, $\|w\|_1$ and $W_d(2X)\ll Y$, choosing $B_0$ accordingly. For larger $gr$, we have

$$
 d=gr/a>\sqrt X/(Y^{B_0}\sqrt G),\qquad W_d(2X)\ll_{A,C}1+\log Y.
$$

Apply (1) of [Prime progressions](DILATIONS.md) with $D=D_g$, increasing its constants $C$ and $A$ as needed to allow $g\le G$ and to absorb the sum of its final error terms. By (5) the resulting bound for the discrepancy in (4) is

$$
 \ll \sqrt Y\,(1+\log Y)^4\|w\|_2
                \sum_{\substack{g\le G\\g\ {\rm powerful}}}g^{-1/2}
               +Y^{-A}.
$$

This gives the error in (2). In particular the inclusion-exclusion over repeated prime factors has cost only powers of $\log Y$ in its leading term.

## 4. The complete main term

When $a\mid d$, the unit condition $(h,ad)=1$ is equivalent to $(h,d)=1$. Moreover

$$
 \sum_{a\mid d}\frac{\mu(a)}{\varphi(ad)}
     =\frac1{\varphi(d)}\prod_{p\mid d}(1-1/p)=\frac1d.
$$

The prediction for (4) therefore becomes

$$
 \frac{Y^2}{X}\sum_{p\in I}\frac1{\log p}\sum_h w_h
       \sum_{\substack{d\le\sqrt p\\(d,h)=1}}
                    \frac{f(d)}d\log\frac{\sqrt p}d. \tag{6}
$$

For any fixed $A'>0$, uniformly for $T\in[\sqrt X,\sqrt{2X}]$ and the specified nonzero even shifts,

$$
       \sum_{\substack{d\le T\\(d,h)=1}}\frac{f(d)}d\log(T/d)
                      =2B(h)+O_{A'}(Y^{-A'}). \tag{7}
$$

Here are details of the uniformity. Write $f(d)\mathbf1_{(d,h)=1}=(\mu*c_h)(d)$ with Dirichlet convolution. The series for $c_h$ has product

$$
 C_h(s)=\prod_{p\mid h}(1-p^{-s})^{-1}
        \prod_{p\nmid h}\left(1-\frac1{(p^s-1)^2}\right).
$$

Indeed the factor for $f$ at an allowed prime is $1-1/(p^s-1)$. Thus $C_h(1)=2B(h)$, including the factor at 2. With absolute coefficients the second product converges at $\Re s=3/4$ by the geometric series for each factor. The first has absolute sum at 1 bounded by $O(1+\log Y)$ by Mertens' theorem, splitting at $Y^2$. At $3/4$ it costs $\exp(O(Y^{1/4}))$ by counting $O(Y)$ prime divisors. Accordingly the part with $v>\sqrt T$ in $\sum |c_h(v)|/v$ saves a fixed power of $X$ by inserting $(v/\sqrt T)^{1/4}$.

Finally

$$
      \sum_{j\le Z}\frac{\mu(j)}j\log(Z/j)
                         =1+O_M((\log Z)^{-M}),\qquad Z\ge2,
$$

for every fixed $M$. This follows by partial summation from the classical bound $\sum_{j\le z}\mu(j)\ll_B z/(\log z)^B$ for every $B$, for instance [the classical estimate on the first page of Green and Tao](https://arxiv.org/pdf/0807.1736#page=1). The two constants $\sum\mu(j)/j=0$ and $-\sum\mu(j)\log j/j=1$ follow by taking the value and derivative of $1/\zeta(s)$ at $s=1$ from the right, justified by the same partial summation bound. Use this formula with $Z=T/v$ for $v\le\sqrt T$, and the trivial $O((1+\log T)^2)$ bound above that range. This proves (7). Taking $A'>A+C+2$ in (6) proves (2).
