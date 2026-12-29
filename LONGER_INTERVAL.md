# The clipped bound with the interval ending at 6/11

The [grouped-frequency estimate](GROUPED_FREQUENCIES.md) increases the part of the logarithmic divisor family available in the [ellipse argument](ELLIPSE.md). We record the result separately since the proof uses the additional spectral estimate and a shorter range of shifts. That range still includes the full dyadic block.

## 1. Bounds

Take the [original fixed split](README.md#the-question) and [clipped test](CLIPPING.md#1-notation). With any admissible nonzero shift sets,
$$
 \boxed{\begin{aligned}
   \liminf_X(P+N_5)&>0.06848812,\\
   \liminf_X(P+N_5-0.400274 E_X)&>0.06842290,\\
   \liminf_X(P+N_5-0.401912 E_X-0.064922 E_X^2)&>0.06728555.
 \end{aligned}}                                                       \tag{1}
$$
The same estimates hold with $E_X$ replaced by the larger statistic below. The [upper bound on the far negative phases](FAR_PHASE.md) permits $N_5$ here. With the entire negative tail $N_5^*$ one does not need that step.

Use the [notation of the mixed projections](MIXED_ENERGY.md#1-prime-and-divisor-data) with a fixed partition
$$
           1/2=c_0<c_1<\cdots<c_j=6/11 .
$$
Thus $d_i=c_i-c_{i-1}$, $d=\sum_i d_i=1/22$, $a=Y\mathbf1_{I\cap\mathbb P}$ and
$$
 \begin{aligned}
 U_i(n)&=\mathbf1_I(n)\big(L_{X^{c_i}}(n)-L_{X^{c_{i-1}}}(n)\big),
 &B_i(h)&=\tfrac12\langle f(T)a,(U_i)_h\rangle,\qquad B=\sum_i B_i .
 \end{aligned}
$$
Here $T$ has multiplier $t=Yu$, $f(t)=[t]_5$, the inner product divides by $XY$, and the subscript $h$ denotes translation of the integer vector. The stronger version of (1) uses
$$
 \boxed{\begin{aligned}
 \mathcal F_X&=\frac12\sum_{h\in S_X}
         \left(\sum_i\frac{|B_i(h)|^2}{d_i}
                +\frac{|C(h)-B(h)|^2}{1/2-d}\right)\\
       &\ge E_X+\frac{121}{10}
                 \sum_{h\in S_X}|B(h)-C(h)/11|^2 .
 \end{aligned}}                                                       \tag{2}
$$
The last inequality is an identity for one interval. It follows for all partitions by weighted Cauchy–Schwarz.

In particular, if the still **open** estimate $\limsup_X(N_5-0.400274 E_X)\le0.0340367$ holds, then $\liminf_X P>0.03438620$. For positivity of the fixed split alone it suffices to have
$$
           \limsup_X(N_5-0.400274\mathcal F_X)\le0.06842290.
$$
Another sufficient estimate using the [deleted sum](WINDOW_TAIL.md#3-removing-the-dyadic-differences) is
$$
           \limsup_X(R_{5,X}-0.400274 E_X)\le 0.03510800 ,
$$
since the upper limit of $N_5-R_{5,X}$ is strictly below $0.0333149$. None of these upper estimates has been proved here.

## 2. Proof

Replace the [first joint law](TRUNCATED_LAW.md#1-joint-law) in the [mixed projection argument](MIXED_ENERGY.md#3-gram-matrices-strictly-below-the-endpoint) by the [extended law](SIX_ELEVENTHS.md#4-two-consequences). For every fixed intermediate endpoint strictly below $6/11$, the Gram matrix calculation uses shifts of size $O(\sqrt X)$. For a fixed polynomial of degree $j'$ the shifted frequencies are at most $(j'+4)\sqrt X$, also below $X^{6/11}$ for large $X$. All smoothing stays below $6/11$ by first fixing the intermediate endpoint. Finally approach $6/11$ by the [norm continuity argument](MIXED_ENERGY.md#6-passing-to-the-endpoint). This step uses bounded tests and the norms of the prime translates. It does not require uniform power savings as the gap closes.

We therefore have [the ellipse inequality](ELLIPSE.md#2-the-ellipse) with $d=1/22$. Explicitly put $D=5-f$, use the same residual $g$ and let $x,e$ be any joint limits of $\int D(t)d\nu_g,\mathcal F_X$. Write $T_0$ for a Laplace variable of scale $2\log 2$ and choose
$$
      H=10.0965,\qquad J_H=\mathbb E\frac1{H-D(T_0)}<0.382476497,
      \qquad \frac12-\frac1{22 H J_H}<r=0.48822932 .
$$
Then
$$
         8e\le Hx-x^2/r,\qquad
         \liminf(P+N_5)>0.033191792+5/2-x/2
$$
along that subsequence, with a uniform strict margin for the latter inequality by [the same rational arcs](ELLIPSE.md#3-returning-to-the-negative-tail).

The [rational verification](check_grouped.py) uses the same [integral and Bernstein bounds](ELLIPSE.md#5-reproducible-upper-and-lower-rounding) at the new $H,r$. It first uses $x\le Hr$, then $x/2+ke\le r(1+kH/4)^2/(2k)$ at $k=0.400274$. Finally it substitutes $x=rHy$ and $e\le rH^2 y(1-y)/8$ on $0\le y\le1$ for the quadratic test. The certified lower bounds in order are $0.0684881273$, $0.0684229025$, $0.0672855568$. This gives (1) with (2). [Finite Lean checks](GroupedChecks.lean) include the single-interval identity, the radius and linear margins. The analytic parts of the argument are written proofs.
