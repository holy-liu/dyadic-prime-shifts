# Two prime outputs with prescribed residues and opposite exponent gaps

Use $I,X,Y,A,B,P_X$ from [the fixed split](README.md#the-question), and $h_{ij}=2^j-2^i$ for $i\in A,\ j\in B$. Fix $N\ge1$ and a reduced residue $r\bmod N$. Write $o$ for the order of $2$ modulo the odd part of $N$, with $o=1$ if that part is one. Choose a modulus $D$ and a residue $a\bmod D$ with $o\mid D$ and $o\mid a$.

## 1. A local alternative

For every sufficiently large $X$, at least one of the following holds, with positive constants depending only on the fixed data.

1. There are $\gg X$ distinct prime pairs $p<q$ in $I$, both congruent to $r\bmod N$, with $q-p=h_{ij}$ and $j-i\equiv0\bmod D$.
2. There are $\gg XY^2$ distinct prime pairs $p<q$ in $I$ with
$$
 \begin{aligned}
  q-p &=h_{ij}+h_{kl}=h_{il}+h_{kj},\\
  j-i&\equiv a\bmod D,\qquad l-k\equiv-a\bmod D,\\
  y&=p+h_{ij}=q-h_{kl},\qquad y'=p+h_{kl}=q-h_{ij},\\
  p&\equiv q\equiv y\equiv y'\equiv r\bmod N .
 \end{aligned}                                                       \tag{1}
$$
The four exponents in the second alternative can have any fixed minimum spacing. One can also require that $\gg X$ different $y$ each occur with $\gg Y^2$ pairs in the count.

Consequently **on any sequence with $P_X\to0$ the second alternative holds for every fixed choice of the data**. One can take $N$ to be the product of any fixed initial segment of primes. Then neither of the indicated origins is divisible by any prime in that segment. There is no uniformity as this segment grows with $X$. We do not get a prime origin, or equal positive and negative shifts. Our proof in fact uses divisibility by auxiliary primes outside the chosen segment.

The [earlier two-direction bound](TWO_DIRECTIONS.md) does not impose these progressions. The new estimate keeps the two directions at the same origin throughout the argument. It uses a [periodic spectrum bound](PERIODIC_SPECTRUM.md), a [second moment estimate for prime centers](MARKED_CENTER.md) and one weighted Cauchy inequality.

For example, with $X=2^{20}$, $N=30$, $r=1$, $D=12$ and $a=4$, take $(i,k,j,l)=(4,2,8,10)$. Then $h_{ij}=240$, $h_{kl}=1020$ and $h_{il}+h_{kj}=1008+252$. The four integers $(p,y,y',q)=(1049791,1050031,1050811,1051051)$ happen all to be prime, as [trial division confirms](check_periodic_spectrum.py). This additional property of one example is outside the asymptotic result.

## 2. Congruences for the two roles of a prime

If $a=0\bmod D$ replace $(a,D)$ by $(D,2D)$. Either conclusion for the new data suffices. Use $0<a<D$ from now on and set $g=(a,D)$. Fix large $Z$ and let $W_0$ be the least common multiple of $N$ and the primes up to $Z$. Enlarge $Z$ to contain all prime factors of $DN$. Choose $b_0$ to be the least common multiple of $D$ and the order of 2 modulo the odd part of $W_0$.

Adjoin finitely many primes $p>Z$ for which $D\mid\operatorname{ord}_p2$ to obtain $W$. These primes have positive relative density in the primes by [Wiertelak's theorem as stated by Moree](https://arxiv.org/pdf/math/0407421#page=1). Hence we can make $R=W/\varphi(W)$ arbitrarily large after fixing $Z$. Let $b$ be the least common multiple of $b_0$ and the order modulo the odd part of $W$. Drop exponents below $v_2(W)$, and write $h_s$ for $2^i\bmod W$ at any remaining exponent $i\equiv s\bmod b$.

Take $C\bmod W$ congruent to $r$ modulo $N$, with a unit lift at every prime of $N$. At other odd primes of $W_0$ take $C=1$ if the order divides $g$ and $C=0$ otherwise. Require $C$ odd, and $C=0$ modulo all the added primes. Use
$$
 E_{st}=\mathbf1_{\{t-s\equiv a\bmod D,\ \gcd(t-s,b_0)=g\}},
 \qquad \delta=\mathbb E_t E_{st}=\mathbb E_s E_{st}.
$$
Here and below the outer averages on residue indices are uniform modulo $b$. The density is at least $\varphi(b_0/g)/((b_0/g)D)\gg_D1/\log Z$. Indeed after division by $g$ the specified residue is a unit modulo $D/g$, so unit classes lift equally often. The prime factors of $b_0$ are at most $Z$.

For each allowed entry, $C+h_s-h_t$ is a unit modulo $W$ and equals $r$ modulo $N$. At primes of $N$ the two powers coincide, including at the prescribed prime powers. At other odd primes of $W_0$ the two powers coincide exactly when the order divides $g$. At the added primes the powers cannot coincide since $t-s\not\equiv0\bmod D$. This explains why the density does not deteriorate with the extra primes.

## 3. Four center counts

In each band choose a residue uniformly, then an exponent uniformly in that residue. This changes individual weights by a factor $1+O_W(1/Y)$ on the retained exponents. Write $[i]$ for the residue of an exponent. For a center $m$ define
$$
 \begin{aligned}
 A_s^+(m)&=\mathbf1_{m\equiv C+h_s\bmod W}
       \frac Y{R\delta}\mathbb E_{j\in B}
            E_{s,[j]}\mathbf1_{I\cap\mathbb P}(m-2^j),\\
 A_s^-(m)&=\mathbf1_{m\equiv C-h_s\bmod W}
       \frac Y{R\delta}\mathbb E_{j\in B}
            E_{[j],s}\mathbf1_{I\cap\mathbb P}(m+2^j).
 \end{aligned}
$$
Let $B_s^\pm$ be the low-band versions. The minus centers use the **transpose**, since the very same prime class now serves in the other role. Write $\langle f\rangle=(W/X)\sum_m f(m)$, and use a prime on a center count to denote subtraction of $\mathbf1_I$ on its class. By the prime number theorem in fixed progressions all four uncentered means are $1+o_W(1)$. By [the center estimate](MARKED_CENTER.md), choose $Z$, then the added primes, large enough that
$$
 \limsup_X \mathbb E_{s,\pm}\left\langle
          ((A_s^{\pm\prime})^2+(B_s^{\pm\prime})^2)/2
                         \right\rangle \le 2.048.                   \tag{2}
$$
Indeed the uncentered second moments have upper limit below $3.0479$ up to arbitrarily small errors. The argument only uses the unit property, the lower bound for $\delta$, and a sufficiently large $\delta R$.

Use two nonnegative statistics
$$
 V=\mathbb E_{s,\pm}\langle A_s^\pm B_s^\pm\rangle,\qquad
 S=\left\langle
     (\mathbb E_{i\in A} A_{[i]}^+(y+2^i))
     (\mathbb E_{l\in B} B_{[l]}^+(y+2^l))
    \right\rangle .
$$
In $S$ the variable of summation is $y$. In $V$ the difference is a single cross difference and the two exponents are equal modulo $D$. In $S$ the primes are $p=y+2^i-2^j$ and $q=y+2^l-2^k$, and $E_{[i],[j]}=E_{[l],[k]}=1$. These are precisely the restrictions needed for (1). Replacing both center counts by their primed versions in either statistic subtracts $1+o_W(1)$, by the means and the negligible $O(\sqrt X)$ boundary strips. Every count is $O_W(Y)$.

## 4. Joint control of both directions

Use the positive Fourier transform, the mean inner product and the phase vectors from [the spectrum estimate](PERIODIC_SPECTRUM.md). To avoid confusion with the fixed residue $a$, write the high and low vectors as $v,w$. Put $m_0=(\|v\|^2+\|w\|^2)/2$ and $u=\Re(w^*v)$. At each frequency define
$$
 \begin{aligned}
 P_{st}(n)&=E_{st}\mathbf1_{\{n\in I,\ n\equiv C+h_s-h_t\bmod W\}}
                      ((Y/R)\mathbf1_\mathbb P(n)-1),\\
 (Mf)_s&=\delta^{-1}\mathbb E_t\widehat P_{st}f_t,\qquad
 M=H_1+i H_2,\quad H_1=(M+M^*)/2,\quad H_2=(M-M^*)/(2i).
 \end{aligned}
$$
Up to boundary errors vanishing in normalized $L^2$, the four primed columns for $A^+,B^+,A^-,B^-$ have Fourier transforms
$$
                  Mv,\quad Mw,\quad\overline{M^*v},\quad\overline{M^*w}.
$$
This follows by translation in each entry. The conjugation is componentwise. For each Hermitian part $H$ let
$$
 d_H=\tfrac12(\|Hv\|^2+\|Hw\|^2),\qquad
 c_H=\Re((Hw)^*Hv),\qquad z_H=w^*Hv .
$$
Write $\int'$ for $(W/X)\int_0^1$, and sum over the two Hermitian parts. Orthogonality and (2) give
$$
 \begin{aligned}
  \limsup_X\int'\sum_H d_H&\le2.048,\\
  V&=1+\int'\sum_H c_H+o_W(1),\\
  S&=1+\int'\sum_H\Re(z_H^2)+o_W(1).
 \end{aligned}                                                       \tag{3}
$$
For the last line the transformed product is $(w^*Mv)\overline{(v^*Mw)}=(z_{H_1}+i z_{H_2})(z_{H_1}-i z_{H_2})$. Averaging the two signs in the first two lines is what removes cross terms between $H_1,H_2$.

Let $\tau=125/256$, $\gamma=0.638$, and put
$$
       L_0=\gamma(1+\tau^2),\qquad M_0=2\gamma\tau=319/512 .
$$
Outside $\mathcal E_b$ we claim
$$
                 (\Im z_H)^2\le L_0d_H+M_0 c_H .                     \tag{4}
$$
Put $e=(v+w)/2,\ f=(v-w)/2$. The left side is $4(\Im(f^*He))^2$, and the right side is
$$
              \gamma\big((1+\tau)^2\|He\|^2+(1-\tau)^2\|Hf\|^2\big).
$$
By Hermitian symmetry we can use either column to bound the imaginary part. In particular
$$
 |\Im z_H|\le(1+\tau)\|He\|\|f\|+(1-\tau)\|Hf\|\|e\|.
$$
If $m_0\le\gamma$, square by Cauchy using $\|f\|^2+\|e\|^2=m_0$. If $m_0-u\le0.7$, simply use $4\|f\|^2=2(m_0-u)\le1.4<\gamma(1+\tau)^2$. This proves (4).

On $\mathcal E_b$ the integral of $\sum_H d_H$ is $o_W(1)$ by [the residue-class form of (1)](PERIODIC_SPECTRUM.md#4-combining-the-ranges), since the number of entries of $M$ is fixed and all components of $v,w$ are bounded by one. This controls $|c_H|$ and $|z_H|^2$ there as well, by Cauchy. Thus (3)–(4) yield the joint estimate
$$
 \boxed{\displaystyle
  \liminf_X\left(S+\frac{319}{512}V
           -\int'\sum_H(\Re z_H)^2\right)
       \ge 1+M_0-2.048 L_0 = \frac{78391}{16000000}>0.00489 .}      \tag{5}
$$
The nonnegative term that can be kept on the right is the variance of the mean of the two counts at $y$, up to $o_W(1)$. Indeed the transform of their centered half-sum is $\Re z_{H_1}+i\Re z_{H_2}$.

## 5. Recovering prime pairs

For each large $X$, (5) bounds at least one of $V,S$ below by a fixed positive constant. In $V$, removing the bounded weights and orientation choices costs only a constant depending on $W$. Each indexed pair carries weight $O_W(1/X)$ and the difference determines the two exponents. This gives the first alternative. In $S$ each indexed pair has weight $O_W(1/(XY^2))$. The fraction of index quadruples violating a fixed spacing is $O_W(1/Y)$, and the two-prime upper sieve bounds their contribution by $O_W((\log Y)/Y)$ since the total difference is nonzero. For the remaining pairs the difference determines the unordered pairs of high and low indices. Indeed the four signed powers have no adjacent nonzero digits. Such an expansion is unique, since the parity forces the presence of a units digit and in the odd case reduction modulo four forces its sign. Divide by two and repeat. Thus the multiplicity is bounded. For the assertion on many origins, use the [second moment and pruning argument](FOUR_ORIGINS.md) on the retained family. It uses an upper bound for the whole family of configurations, so it applies after the congruence restrictions. This proves the alternative.

The preceding proof gives a finite-modulus implication with constants depending on all the fixed choices. Even infinitely many separate choices of $N$ give no lower bound for the density of prime origins. The [spectrum and scalar checks](check_periodic_spectrum.py) and [Lean checks](PeriodicCenterChecks.lean) cover finite steps. The analytic number theory and the limit argument are written proofs.
