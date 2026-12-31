# Rough starts that avoid themselves and the primes

Let $I=[X,2X)\cap\mathbb Z$, $Y=\log X$, $L_1=\log Y$, $L_2=\log L_1$. Fix a sufficiently large constant $K_1$ and put
$$
 Z=X^{L_2/(K_1 L_1)},\quad
 \mathcal R=\{n\in I:p_{\min}(n)\ge Z\},\qquad \mathcal P=I\cap\mathbb P .
$$
In this introduction use independent uniform $i\in A$, $j\in B$ from [the two bands](README.md#the-question) and set
$$
      N(E,G)=\mathbb E_{i,j}\#\{n\in E:n+2^j-2^i\in G\}.
$$
For any $E\subseteq\mathcal R$ of size at least $0.29|\mathcal R|$, and all sufficiently large $X$, there is a constant $c>0$ independent of $E,X$ such that
$$
 \boxed{\quad N(E,E)\ge c\frac X{(\log Z)^2}
       \qquad\text{or}\qquad
       N(E,\mathcal P)+N(\mathcal P,E)\ge c\frac X{Y\log Z} .\quad}    \tag{1}
$$
In particular the set can depend on every prime in the interval. The analogous [estimate for starts among all odd integers](SATURATED_STARTS.md) has another normalization. Here the allowed set of starts already has density tending to zero. The relative density of the primes in $\mathcal R$ also tends to zero.

## 1. The joint inequality

Use the [aligned sampling rule](ALIGNED_STEPS.md) and prescribed unit class modulo $W$ for the proof. Let $T$ average the two directions of this step with equal probabilities. In the notation of [Sieve transfer](SIEVE_TRANSFER.md) let $0\le f\le H\lambda_{u_1}$ and
$$
        \delta=\langle f,H\rangle,\qquad
        M=\langle f,Tf\rangle,\qquad C=\langle f,TF\rangle .
$$
We claim
$$
              (\delta-C)^2
            \le 2.219\big(\delta-3\delta^2+2M\big)+o_\circ(1).        \tag{2}
$$
The limits needed here are $X$, then $K_1$, then $J$, since the other constants drop out. The class and $f$ may be chosen at each stage.

Put $f_0=f-\delta H$, $F_0=F-H$, $U=TF_0$. Write $z=u+iv$ for the complex multiplier of a positive aligned step, so $T$ has real multiplier $u$. Uniformly $u\ge-1/2-o_X(1)$ for fixed $J$. Indeed with $c=\cos(2\pi D\xi)$ the mean of $2c^2-1$ differs from that of $c$ by $O_J(1/Y)$ by incrementing both exponents. Use the nonnegative mean of $2(c+1/2)^2$.

For $0<\kappa<2$ sufficiently close to two,
$$
        \limsup_\circ \int\frac{u^2}{1+\kappa u}\,d\mu_{F_0}\le2.219 .       \tag{3}
$$
To prove this, set $a=0.3672$. The mass on $u<-a$ tends to zero by [Coupled phases](COUPLED_PHASES.md), including the subtraction of $H$. For fixed $\kappa$ the denominator stays bounded away from zero. On $[-a,1]$ the ratio is at most $a^2/(1-\kappa a)$, since the difference after cross multiplication is $(a+u)(a-u+\kappa au)$ and $a-1+\kappa a\ge0$. First remove the region $|z|\le\eta$ using the second estimate of [Divisor projection](DIVISOR_PROJECTION.md#1-the-estimates). On the rest use its mass bound $4.37$, and send $\eta\downarrow0$. This gives (3) since $4.37a^2/(1-2a)<2.219$.

We also have $\int |u|\,d\mu_{f_0}=O(1)$ in the same limits. Indeed $|u|$ is at most the average of the squared moduli of the one-band class means over both bands. The squared norm of a one-band average of $f$ in each class is at most $1+o_\circ(1)$ by [Order sums, §§2–3](ORDER_SUMS.md#2-averages-of-local-factors). Here a repeated exponent costs at most $O_J(Y/u_1)$, hence gives $o_X(1)$ after multiplication by $O_J(1/Y)$. All off-diagonal pairs use the order estimate and the sieve with a growing inverse exponent. Subtracting $\delta H$ preserves boundedness. In particular $\|Tf_0\|_2$ is bounded, and $\|U\|_2$ is bounded by (3) or the squared-multiplier bound. We have $\delta\le1+o_X(1)$ by the one-point sieve.

## 2. Testing a completed square

Let $g$ be any fixed real linear combination of $T^i f_0,T^i F_0$ with $i\ge1$. The pointwise inequality
$$
  2(f-\delta H\lambda_{u_1})g-H\lambda_{u_1}g^2
                  \le (1-2\delta)f+\delta^2H\lambda_{u_1}
$$
has gap $f(g+\delta-1)^2+(H\lambda_{u_1}-f)(g+\delta)^2$. Apply [(1) of Sieve transfer](SIEVE_TRANSFER.md#1-two-statements) to both the linear and quadratic terms after integration. Moving the support ends of $g$ costs $o_X(1)$ for each fixed combination. We obtain
$$
                    2\langle f_0,g\rangle-\|g\|_2^2
                                 \le\delta-\delta^2+o_\circ(1).        \tag{4}
$$
The inequality uses no uniform bound on $\|f\|_2$.

Fix $\kappa$ as in (3), $d\in\mathbb R$, and write $s=\sqrt{1+\kappa u}$. The test
$$
              \widehat g=(1-s)\widehat f_0+(d/s)\widehat U
$$
is accessible in (4) by polynomial approximation. On a fixed compact interval slightly larger than $[-1/2,1]$ where $s>0$, approximate the continuous coefficients in $1-s=-\kappa u/(1+s)$ and $1/s=1-\kappa u/(s(1+s))$. The errors in squared-norm testing tend to zero by the bounds on $Tf_0,U$. For the inner product with $f_0$ the errors are controlled by $\int |u|\,d\mu_{f_0}$ and $\|Tf_0\|_2\|U\|_2$. Thus take the iterated limits at fixed polynomials before improving the approximation. Real even multipliers give real tests.

Expanding the square, the left side of (4) becomes
$$
 -\kappa\langle f_0,Tf_0\rangle+2d\langle f_0,U\rangle
                    -d^2\int\frac{u^2}{1+\kappa u}\,d\mu_{F_0}.
$$
The first two inner products are $M-\delta^2+o_X(1)$ and $C-\delta+o_X(1)$ by the endpoint estimates and prime number theorem. All three scalars $\delta,M,C$ are bounded in the limits. For $M$ use $\int |u|\,d\mu_{f_0}$ and for $C$ use (4) with $g=\pm U$. On any limiting triple apply (3) and send $\kappa\uparrow2$. The result
$$
       -2(M-\delta^2)+2d(C-\delta)-2.219d^2\le\delta-\delta^2
$$
holds for every fixed $d$. Optimizing at $d=(C-\delta)/2.219$ proves (2).

## 3. Returning to the full interval

Use $f=\mathbf1_E H/\rho_Z$. In each unit class the rough count is $(1+o_X(1))(X/W)\rho_Z$ by [the segmented sieve](ORDER_SUMS.md#3-simultaneous-sifting). All rough numbers are in the unit classes for sufficiently large $X$. A densest class therefore has $\delta\ge|E|/|\mathcal R|-o_X(1)$. For $M,C\to0$ the limiting bound from (2) is
$$
                \delta\le 2.219/(1+3\cdot 2.219)<0.29 .
$$
There is strict room at $0.29$, since $0.29^2-2.219(0.29-3\cdot0.29^2)=0.0004437$. Hence for a sufficiently small fixed error in (2), $\delta\ge0.29-o_X(1)$ forces $M$ or $C$ above a fixed positive constant. Choose $J$ and then $K_1$ large enough for that error. Every aligned exponent pair has probability at most $2b$ times that of the original law for sufficiently large $X$. Undoing the two weights gives (1), since $\rho_Z\sim R e^{-\gamma}/\log Z$ with fixed $W$.

## 4. A necessary condition for separation

Give each $m\in I$ the label of whichever band has more prime representations $m=p+2^i$, with arbitrary tie breaking. Suppose along a sequence the [fixed split](README.md#the-question) has normalized count tending to zero. For any $\epsilon_X\downarrow0$ let $E$ consist of the rough starts $n$ for which in **each** band all but at most an $\epsilon_X$ fraction of exponents place $n+2^i$ inside $I$ with the label of the band. Then for the stated sufficiently large fixed $K_1$,
$$
                        \limsup_X |E|/|\mathcal R|<0.29.              \tag{5}
$$
Indeed the total number of mislabeled prime hits is at most $\sum_{m\in I}J_A(m)J_B(m)=o(X)$, and boundary losses are negligible. Fix the chosen $J$ and one exponent class. At the corresponding center class the one-band averages of $F$ and $f$ have bounded fourth moments by [Order sums](ORDER_SUMS.md). Their parts landing on wrong labels have first norm $o_X(1)$, by the total prime error for $F$ and by the definition of $E$ for $f$. They therefore have second norm $o_X(1)$ by interpolation. In each cross product at a common center at least one band has a wrong label. Cauchy now gives $M,C=o_X(1)$, after averaging over the fixed number of classes. The strict margin in §3 also works at a density slightly below $0.29$, proving (5). This argument gives the same bound with further tests on $n-2^i$.

Almost all the primes can still pass such tests without violating (5), because their proportion among the rough numbers is of order $1/u_1$. The estimate does not rule out the proposed separation of the true primes.
