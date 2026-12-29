# Diagonal correction for the extra divisor sum

We prove the norm bound in [Window](WINDOW.md). There are two possible errors beyond the periodic diagonal. They come from the length of a cofactor interval and the integer 1. They have opposite sign for each fixed configuration.

## 1. The exact two corrections

Use $P,R$ for two products in the sum $T$, $D\mid P$, $E\mid R$, $L=[D,E]$ and $n=Lb$. Since all prime factors of $L$ exceed $X^\tau$, both $A_P$ and $A_R$ may be evaluated at $b$. Apply [the polarized mean square](WINDOW.md#3-orthogonality-at-zero) four times to $b>1$, then restore $b=1$ separately. The term in $\langle T,T\rangle$ is

$$
 \frac{\mu(D)\mu(E)(D,E)}{\varphi(P)\varphi(R)}
 \left(
 |J_P\cap J_R\cap[0,(1-s_L)_+]|
 +Yt_Pt_R\frac LX\mathbf1_{L\in I}+O(1/Y)
 \right). \tag{1}
$$

This includes $L>X$. The errors in the sum are $O(1/Y)$. In fact the sum of the absolute prefactors is bounded by an Euler product with factors $1+O(1/p)$ over $X^\tau<p\le X^{0.243}$. At a prime in both products, the joint choice in both divisors contributes $p/(p-1)^2$ and any other choice contributes $1/(p-1)^2$.

First leave the intersection uncut and omit the term with $L\in I$. Summing over $D,E$ then gives the complete-period mean of $B_P B_R$, equal to $\mathbf1_{P=R}/\varphi(P)$ by orthogonality. The resulting main term tends to $m$.

For the two corrections, a common prime of $P,R$ missing from either $D$ or $E$ costs $O(Y\sum_{p>X^\tau}(p-1)^{-2})=o(1)$ in total by the preceding product bound. All other configurations are uniquely

$$
 P=C D' H,\qquad R=C E' K',\qquad
 D=C D',\quad E=C E',\quad L=C D'E',
$$

where $C,D',E',H,K'$ are pairwise coprime and $C=(P,R)$. The prefactor in (1) becomes

$$
 \frac{\mu(D')\mu(E')}{\varphi(C)\varphi(D')\varphi(E')\varphi(H)\varphi(K')}
 \frac{C}{\varphi(C)}.
$$

The last factor is $1+O(X^{-\tau})$ uniformly, and can be replaced by 1 at cost $o(1)$. We bound only positive contributions.

* If $D',E'$ have opposite parity of the number of factors, retain the length of the set of $t\in J_P\cap J_R$ for which $s_L+t>1$.
* If they have equal parity, retain $Yt_Pt_R(L/X)\mathbf1_{L\in I}$.

Set $\gamma=0.536$. In the first case use $s_P+t,s_R+t\le\gamma$ and in the second $s_P,s_R<\gamma$. Both imply

$$
 1-\gamma\le s_{D'},s_{E'}<\gamma,\qquad
 s_C+s_H+s_{K'}<2\gamma-1.
$$

The ordered cells of $D'$ or $E'$ still obey the prefix test with **upper capacity** $0.604$ since deleting cells can only decrease earlier sums. Use this weaker restriction and $x_1\le0.243$ for each. We can now drop coprimality between the five products for an upper bound.

## 2. Two scales for the least prime

For $B=D'$ or $E'$ of parity $\epsilon$ define a density bound $g_\epsilon(a)$ at each integer $(1-\gamma)N\le a<\gamma N$. Use $T_0=\tau N$, $K_0=0.604N$. Enumerate possible prefixes omitting the least prime, including the empty prefix. For a prefix of length $k$ with cell sum $S$ give it weight $\prod_i1/(j_i-1)$, and put

$$
 j=\max(T_0+1,a-S).
$$

Retain the prefix only when all its cells exceed $j$, $j\le0.243N$, $S+2j\le K_0$ and $k+1\equiv\epsilon\bmod2$. When $j=T_0+1$ impose $S-a+j\le3+\lfloor K_0/T_0\rfloor$ too. Multiply each retained weight by $N/(j-1)$ and sum to get $g_\epsilon(a)$.

Indeed, if $a\le Ns_B<a+2$ the actual last cell is at least $j$. Also $S-k+T_0<a+2$, giving the extra bound when $j=T_0+1$. There are two applications.

1. For a fixed interval $J\subset[a/N,(a+1)/N)$ the sum of $1/\varphi(B)$ over $s_B\in J$ is at most $|J|g_\epsilon(a)+o(1)$. Fix the prefix primes. The last prime lies in a translated logarithmic interval of length $|J|$ with lower exponent at least $(j-1)/N$. Mertens' formula gives the bound uniformly in the translation. Use $\log(j_i/(j_i-1))\le1/(j_i-1)$ for each prefix cell.
2. For $a\le N\log_X V<a+1$, uniformly in $V$,

$$
 Y\sum_{V\le B<2V}\frac{B/V}{\varphi(B)}\le g_\epsilon(a)+o(1). \tag{2}
$$

For a fixed prefix product $b$, the final prime lies in $[V/b,2V/b)$ above $X^{(j-1)/N}$. If this is possible then $V/b>X^{(j-1)/N}/2$. By the prime number theorem the number of choices is at most $(1+o(1))(V/b)N/((j-1)Y)$. Use $p/(p-1)=1+o(1)$ to get a contribution of at most $(1+o(1))N/((j-1)\varphi(b))$. The condition $Ns_B<a+2$ holds eventually. The factor $B/V$ here takes account of the singleton exactly.

## 3. Coarse sums

Set $M=4000$, $r=M(2\gamma-1)=288$, $w=M\tau=136$. For $B$ as above let $i=\lfloor M(s_B-1+\gamma)\rfloor$ and take $f_{\epsilon i}$ to be the maximum of $g_\epsilon(a)$ over the five fine cells making up this coarse cell. Its total weight is at most $f_{\epsilon i}/M+o(1)$.

For $C$ use the sum $u$ of the integers $\lfloor M s_p\rfloor$ over its prime factors. Thus $u\le Ms_C\le u+\lfloor u/w\rfloor$. Use the same grouping for $H,K'$. An upper bound for the limiting weight in group $u$ is

$$
 c_u=[z^u]\exp\left(\sum_{b=w}^{r-1}z^b/b\right),\qquad 0\le u<r.
$$

This follows by ordering the primes, allowing repetitions for an upper bound, dividing by the factorial and using the Mertens bound $1/b$ per cell.

With $u$ the group of $C$ and $i$ that of $D'$, put

$$
 B_a(u,i)=\sum_{h=0}^{r-1} c_h
 \mathbf1_{\{r/2-u-i-h-1-\lfloor u/w\rfloor-\lfloor h/w\rfloor
                 \le a< r-u-i-h\}},\quad
 A(u,i)=\sum_{a=0}^{w-1}B_a(u,i).
$$

For $a\le Mt<a+1$ and $t\in J_P$, the condition on group $h$ of $H$ follows from $1/2<s_P+t\le\gamma$ up to endpoints of measure zero. Thus $B_a$ bounds the possible weight for $H$ and $A/M$ bounds the weighted sum of $t_P$. Apply the same formulas to $E',K'$.

For clipping, $s_L+t>1$ forces the group $j$ of $E'$ to be at least $r-u-i-\lfloor u/w\rfloor-a-2$. Exchanging the two parities and using symmetry gives an upper bound for the limiting positive contribution

$$
 \frac{2}{M^3}
 \sum_{u,a,i} c_u f_{0i} B_a(u,i)
 \sum_{j\ge r-u-i-\lfloor u/w\rfloor-a-2} f_{1j}B_a(u,j)
 <0.000152943. \tag{3}
$$

For the singleton put $V=X/(CD')$ and apply (2) **once** to the whole range for $E'$. We have $1-\gamma\le s_V<\gamma$ and $E'/V=L/X$. We may assume $V$ and $E'$ are in the same coarse cell. Otherwise $s_{D'}$ lies within $(\log 2)/Y$ of a translated boundary. Such $D'$ have total weight $o(1)$ uniformly in $C$ by Mertens' formula after fixing their prefixes. The other factors are bounded, including (2) at the boundaries. Therefore $r-u-i-1-\lfloor u/w\rfloor\le j\le r-u-i$, and the upper bound is

$$
 \frac{1}{M^3}\sum_{u,\epsilon,i} c_u f_{\epsilon i} A(u,i)
 \max_{r-u-i-1-\lfloor u/w\rfloor\le j\le r-u-i}
 \{f_{\epsilon j} A(u,j)\}
 <0.000141023.\tag{4}
$$

All indices $u,i,j,h$ are in $[0,r)$, $0\le a<w$, and the empty maximum is zero. The maximum in (4) is used because for fixed $C,D'$ the cell of $V$ is fixed. Equations (1), (3) and (4) prove the stated norm bound.

## 4. Integer calculation

[The script](check_window.py) scans cells in decreasing order. The main term uses states for the prefix sum, number of factors and presence of a cell qualifying for the longer cutoff. For a given capacity row the scan starts at its upper endpoint. The empty prefix is dropped immediately after the final opportunity to put the largest cell in that row. Each inclusion uses $2/(2j-1)\le\log(j/(j-1))$ by convexity of the reciprocal. The product weight is rounded down at each addition. The final positive length uses the two endpoints of [the window](WINDOW.md#2-the-two-sums) exactly.

For density use states of given parity and sum with upper factors $1/(j-1)$. Read them before each possible last cell is added. For $j>T_0+1$ read $S=a-j$ only, and at $j=T_0+1$ read the extra finite range in §2. All density operations round upwards. The transfers use a scale $10^{15}$, and $f,c$ are rounded upwards at scale $10^9$ before (3) and (4). The latter sums use arbitrary-precision integers.

For the fixed-width arrays, the total state weight grows by a factor at most $j/(j-1)$ at each step plus fewer than $2N$ units of upward rounding. The product of all growth factors is less than 8. Thus $8(10^{15}+2N^2)$ bounds the scaled state mass. The script checks the intermediate operations and all the contributions to any density entry against the signed 64-bit limit. Independent subset enumeration checks the two transfers on smaller grids.
