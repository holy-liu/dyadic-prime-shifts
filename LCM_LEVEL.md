# Grouping frequencies at the least common multiple

The [grouped reciprocal estimate](GROUPED_FREQUENCIES.md#1-bound) has a length condition $K\ll\sqrt M$. We extend it to **$K\ll M$**, with no change in its right hand side. This lets us choose a smaller factor in the [marked divisor estimate](MARKED_SHIFT.md). The reduction of the spectral level and that of the determinant must be made together.

## 1. Statement

Use the [same conventions](RECIPROCAL.md#1-the-two-estimates), with all parameters and indices polynomially bounded in $X$, $H$ a positive integer, $\theta=7/64$ and $\lesssim$ allowing $O_\epsilon(X^\epsilon)$ losses. Let the coefficients have absolute value at most one, with $\beta_m=0$ unless $(m,H)=1$. Put
$$
 \mathcal B=\sum_{\substack{l\sim T,\ m\sim M,\ q\sim Q,\ k\sim K\\(lm,q)=1}}
       \alpha_l\beta_m\gamma_q\delta_k\,e_q(Hk\overline{lm}),
           \qquad N=\frac{TM^2}{Q}.
$$
For $T\ll Q,\ N\gg1,\ HK\ll TMQ,\ K\ll M$, we have
$$
 \boxed{\displaystyle
 \frac{|\mathcal B|^2}{(TMQK)^2}\lesssim
    \frac1{KM}+\frac1{TM}
   +\frac{\sqrt N}{T\sqrt K}
       \left(1+\frac H{M^2}\right)^{1/4}
       \left(1+\frac{T^2}{K M^3}\right)^\theta .}                     \tag{1}
$$

## 2. The smaller level

Use Cauchy–Schwarz on $(l,q)$ with smooth majorants and open the square as in [the completion proof](RECIPROCAL.md#2-cauchyschwarz-and-common-divisors). For each pair of $m$ variables set
$$
  g=(m_1,m_2),\quad m_i=g b_i,\quad
  s=g b_1 b_2=[m_1,m_2],\quad u=k_1 b_2-k_2 b_1.
$$
The phase in the square is $e_q(Hu\overline{ls})$. Both $s$ and $m_1m_2$ have exactly the same prime divisors, so the coprimality condition on $q$ is unchanged. In particular $(s,H)=1$. The term $u=0$ still costs $\lesssim1/(KM)$ after normalization, by counting equal ratios.

For $u\ne0$ complete the sum over $q$ modulo $ls$. The zero frequency in this completion gives the same estimate as before. Indeed
$$
       \frac{(Hu,s)}s=\frac{(Hgu,m_1m_2)}{m_1m_2}.
$$
Using the zero-frequency argument of [Section 3](RECIPROCAL.md#3-completion-in-the-modulus) with this equality gives $\lesssim1/(TM)$.

On $g\sim G$ write
$$
       S=\frac{M^2}{G},\qquad U_*=\frac{KM}{G},\qquad N_*=\frac{N}{G}.
$$
The levels are $\asymp S$, the nonzero determinants have size $\ll U_*$, and the nonzero Poisson variable has size $\ll X^\epsilon N_*$ by rapid decay. In particular if this last bound is below one there is no significant nonzero term. The smoothness requirement $HU_*/(STQ)\ll1$ is unchanged. Each level occurs only $X^{o(1)}$ times by factoring $s=g b_1 b_2$.

## 3. Counting determinants with prime powers

Write $d_s(u)=\prod_{p\mid s}p^{v_p(u)}$ for $u\ne0$. For each pair let $A(u)$ be the number of $(k_1,k_2)$ giving $u$. For $|u|\sim U$ the bound we need is
$$
  \sum_{\substack{m_1,m_2\sim M\\g\sim G}}
     \sum_{|u|\sim U} A(u)^2 d_s(u)^{1/2}
       \lesssim (1+KG/M)\, KM U.                                   \tag{2}
$$
For one copy of $A$ use the spacing $A(u)\ll1+KG/M$ since $(b_1,b_2)=1$. Fix $g$ in the remaining sum. For $d\mid d_s(u)$ put $r_g(d)=\prod_{p\mid d,\ p\nmid g}p$. Each of these primes divides $b_1 b_2$ and $k_1 b_2-k_2 b_1$. Therefore $r_g(d)$ divides both products $k_1b_2$ and $k_2b_1$. For fixed $u,d$ choose the first product and factor both, at cost $\lesssim KM/(G r_g(d))$. There are $O(U/d)$ nonzero $u$ divisible by $d$ in this range. Majorize $\sqrt{d_s(u)}$ by summing $\sqrt d$ over these choices, which include $d=d_s(u)$. The sum $\sum_{d\ge1}1/(\sqrt d\,r_g(d))$ is $X^{o(1)}$ by the [Euler product estimate](GROUPED_FREQUENCIES.md#2-the-determinant-count). Summing over $g$ proves (2).

## 4. Two spectral sums

With $|n|\sim N'\ll X^\epsilon N_*$ and $|u|\sim U\ll U_*$, the [same completion and separation](GROUPED_FREQUENCIES.md#3-completion-and-separation) give a pair-dependent sequence $|a_u|\le A(\pm u)$ and a common sequence $e(\beta n/N')$ up to fixed smooth cutoffs, with the same transform bounds. The two cusps are infinity at level $s$. The parameter of the Kloosterman test is $ST/\sqrt{HUN'}\gg X^{-O(\epsilon)}$ since $HK\ll TMQ$. Use
$$
       Z_1=\max(1,T^2/(HU)),\qquad Z_2=\max(1,S^2/N')
$$
to cover the exceptional transform as in [the two large sieves](GROUPED_FREQUENCIES.md#4-the-two-large-sieves). We recall the two costs, with the same positive spectral measures and $\theta_f$ as in [the Hecke column bound](HECKE_COLUMN.md#1-statement). For a height or weight bound $V\ge1$, taking $V=1$ on the exceptional spectrum, they are
$$
 \begin{aligned}
   \sum_{\rm pairs}\sum_f^\dagger Z_2^{2\theta_f}
    \left|\sum_{n\sim N'} e(\beta n/N')\rho_f(n)\right|^2
       &\lesssim V^2(S+N')N',\\
   \sum_{\rm pairs}\sum_f^\dagger Z_1^{2\theta_f}
           \left|\sum_{u\sim U} a_u\rho_f(Hu)\right|^2
       &\lesssim V^2 (1+KG/M)\, KM U\\
       &\quad {}\cdot(1+U^2/S)^{1/2}(1+H/S)^{1/2}
                      (1+T^2/(US))^{2\theta}.
 \end{aligned}                                                       \tag{3}
$$
For the first sum the small level multiplicity suffices, and $N'\ll X^\epsilon S$ since $T\ll Q$. The second uses (2) in the column bound and its unweighted version when $Z_1=1$. Here and in the first bound the signs of the indices can be separated. This uses the same large sieve inputs and normalization as the earlier argument, in particular [Pascadi, Theorem J and Lemma H](https://arxiv.org/pdf/2404.04239#page=19).

Multiply the square roots. After the summable transform decay, use $N'\ll X^\epsilon N/G$ and $U\ll KM/G$ by monotonicity. The first square root costs $\lesssim M\sqrt N/G$. In the second, use
$$
 (1+KG/M) KM U_*\ll K^2 M^2,\quad
 1+U_*^2/S\ll K^2,\quad
 1+H/S\le G(1+H/M^2),\quad
 1+T^2/(U_*S)\le G^2(1+T^2/(KM^3)).
$$
The first inequality uses precisely $K\ll M$. The product is at most
$$
 \lesssim G^{-3/4+2\theta}\,M^2 K^{3/2}\sqrt N
                (1+H/M^2)^{1/4}(1+T^2/(KM^3))^\theta .
$$
There is a saving in $G$ since $-3/4+2\theta=-17/32$. The remaining factors are $Q$ from Poisson and $O(TQ)$ from the original Cauchy–Schwarz step. Sum the blocks and divide by $(TMQK)^2$ to obtain (1).
