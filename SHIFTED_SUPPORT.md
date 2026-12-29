# A support estimate on shifted primes

Write $I=[X,2X)$, $Y=\log X$, $\ell=1+\log Y$. Use $\omega(v)$ for the number of distinct prime factors and $d\parallel n$ for $d\mid n$ with $(d,n/d)=1$. Put

$$
 \lambda=\frac1{\log 2},\qquad z=\frac{\lambda}{2},\qquad
 \Delta=1-\lambda+\lambda\log\lambda
       =1-\frac{1+\log\log 2}{\log 2}=0.086071\ldots .
$$

## 1. A moving shift

For each fixed $B>0$ and every integer $0<|h|\le X$ we have

$$
 \boxed{\displaystyle
 \frac YX\#\left\{p\in I\cap\mathbb P\mid p+h\in I,\quad
  \exists d\parallel p+h,\quad
       \sqrt X/Y^B<d\le\sqrt X Y^B\right\}
      \ll_B Y^{-\Delta}\ell^{O_B(1)}.} \tag{1}
$$

This is an upper bound for the support of the [signed critical sum](CRITICAL_WINDOW.md). The exponent is the familiar multiplication table exponent. For background on ordinary divisors of shifted primes, see [Ford's fixed-shift upper bound in Koukoulopoulos, Theorems 1.1 and 1.3](https://arxiv.org/pdf/0905.0163#page=3). We give the argument with a moving shift and unitary divisors since those are the hypotheses needed here. The secondary logarithmic factors are left unspecified.

## 2. A positive sieve with two kinds of residue classes

We use the following elementary upper bound. On an interval of length $L\ge X^{1/3}$, at each retained prime $3\le r<X^{1/1000}$ specify at most two distinct classes, with penalties $w_{r,b}\in[0,1]$ and sum $\nu_r\le2$. Then

$$
 \sum_v\prod_r\left(1-\sum_b w_{r,b}\mathbf1_{v\equiv b\bmod r}\right)
                    \ll L\prod_r(1-\nu_r/r). \tag{2}
$$

For each $r$ independently keep each class as forbidden with probability $w_{r,b}$. The sum on the left is the expected number of survivors. Apply the [dyadic Bonferroni bound](ROUGH_MOMENTS.md#2-counting-with-prescribed-divisors) to each outcome with upper prime cutoff $Z=X^{1/1000}$. In the $j$th interval $[Z^{2^{-j-1}}, Z^{2^{-j}})$ truncate at order $2j+2$. The product of upper bounds is nonnegative, uses moduli at most $Z^8$ and has complete mean within a bounded factor of the product of survival probabilities. Indeed each interval has bounded reciprocal prime sum and survival probability bounded below, and its additive loss is at most $C^{2j+3}/(2j+3)!$. The total rounding cost $O(Z^8 X^{o(1)})$ is absorbed since the product is $\gg Y^{-2}$. Averaging the survival products proves (2).

In applying (2) we may omit primes dividing a nonzero $N$ of magnitude at most $X^3$ at a cost $\ell^{O(1)}$, by Mertens' estimate up to $Y^2$ and the bound $O(Y)$ on the number of larger prime divisors. In particular if $d\le X^{1/4}$,

$$
 \#\{p\in I\cap\mathbb P\mid p+h\in I,\ d\mid p+h\}
                         \ll \frac{X}{dY}\ell^{O(1)}. \tag{3}
$$

Take $v=(p+h)/d$ with $dv\in I$ and exclude the single class $dv\equiv h\bmod r$ at $r\nmid d$. A prime in $I$ cannot equal any of these small $r$.

## 3. The larger factor counts

We claim

$$
       \frac YX\sum_{\substack{p\in I\cap\mathbb P\\p+h\in I}}
            \lambda^{\omega(p+h)}
                  \ll Y^{\lambda-1}\ell^{O(1)}. \tag{4}
$$

Here are details to track the exponent even for the largest factor counts. Use the [short lists of prime divisors](ROUGH_MOMENTS.md#3-short-lists-of-prime-divisors) with $U=(\log Y)^2$, $\eta=1/32$ and $x=\lambda^{1/\eta}$. Split the prime divisors of $n=p+h$ below and at or above $X^{1/U}$. In either range with $v$ distinct prime divisors, the smallest $\lfloor\eta v\rfloor$ have product at most $(2X)^\eta$ by averaging logarithms. Thus on the large-prime range we can bound $\lambda^v$ by $x$ times the sum of $x^{\omega(d)}$ over squarefree divisors from the range up to $(2X)^\eta$.

In the small-prime range use the expansion with weights $(\lambda-1)^{\omega(d)}$ up to $X^\eta$ if $v\le\eta U$. Otherwise use the preceding smallest-prime argument with weights $(2x)^{\omega(d)}$ and prefactor $x2^{1-\eta^2U}$ since $\lfloor\eta v\rfloor\ge\eta^2U-1$. Adding both majorants works throughout. The combined divisor has size at most $(2X)^{2\eta}\le X^{1/4}$. Apply (3) and discard the size restrictions on the positive reciprocal divisor sums.

By Mertens' estimate the large primes cost $\exp(O(1+\log U))=\ell^{O(1)}$. The first small-prime sum costs at most $O(Y^{\lambda-1})$ and the exceptional term at most $\exp(-\eta^2U\log 2+O(\log Y))$. This proves (4). Consequently $\omega(n)>\lambda\log Y$ costs at most $Y^{\lambda-1-\lambda\log\lambda}\ell^{O(1)}$ in (1), even without asking for a divisor in the window.

## 4. The smaller factor counts

For $\omega(n)\le\lambda\log Y$, use $0<z<1$ and the upper weight $Y^{-\lambda\log z}z^{\omega(n)}$. Charge to all the unitary divisors $d$ in the window. With $n=dv$ the weight splits because $(d,v)=1$. After the split we can drop that restriction for an upper bound. For each $d$ we have

$$
       \sum_{\substack{dv\in I\\dv-h\in I\cap\mathbb P}}
                        z^{\omega(v)}
          \ll \frac Xd Y^{-(2-z)}\ell^{O(1)}. \tag{5}
$$

Indeed at primes $r\nmid 2dh$ use penalty 1 on $dv\equiv h\bmod r$ and penalty $1-z$ on $v\equiv0\bmod r$. These classes are distinct. We can ignore the factors of $z$ from the other primes for an upper bound. Apply (2) and Mertens' estimate. Similarly using just the penalty $1-z$ at zero gives on dyadic intervals in the window

$$
                 \sum_{D<d\le2D} z^{\omega(d)}/d\ll Y^{z-1}.
$$

There are $O_B(\ell)$ such intervals, all at permissible lengths for (2). Multiplying by $Y/X$, the prefactor and (5) gives a bound of $Y^{2z-2-\lambda\log z}\ell^{O_B(1)}$ for the small counts. Since $2z=\lambda$ and $\lambda\log 2=1$, both exponents are $-\Delta$. This proves (1).
