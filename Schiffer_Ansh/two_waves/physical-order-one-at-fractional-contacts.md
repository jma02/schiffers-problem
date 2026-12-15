# A fractional contact of denominator at least four requires physical order one

Consider the planar sound-soft problem with two distinct prescribed plane waves, including opposite directions. We continue the common zero curve of the four real fields to $(0,b)$ where 0 is on the physical wall, $b$ is free, and $V_w(0,b)\ne0$. Use [the mixed-order proof](excluding-mixed-fractional-orders.md), Section 1, for the full assumptions and notation. The graph displacement has leading term $\lambda z^\beta$ where $\beta=P/Q$ in lowest terms. The integer $h_i$ is the order of a nonzero complex row combination at the physical wall, $m_i$ its order in the free variable at the remote zero. Write $h=\min h_i$, $r=\beta-h$, so $r>1$. In particular $h=1$ means that some physical normal derivative at the contact is nonzero.

**Theorem.** If $Q\ge4$, then $h=1$. If $Q\ge5$, every row with $m_i>1$ satisfies
$$
                  h_i=\beta m_i,\qquad c_i\lambda^{m_i}=-a_i,     \tag{1}
$$
where $a_i,c_i$ are the leading coefficients from (2) of the mixed-order proof. For $Q=4$, besides the possibility (1) for all these rows, the only case left by this argument has $h_i-\beta m_i=2$ on all of them.

For example, if both prescribed total fields have zero normal derivative at the physical contact, a simple free zero admits only integer powers or fractions with denominator 2 or 3 as its leading power. This test applies to an exact comparison and makes no assumption on the number and placement of other components. As before it requires that a common zero curve reaches the indicated type of contact.

## 1. The three orders divisible by the denominator

By [the three-row theorem](three-rows-at-a-fractional-contact.md), besides 1 the three distinct attainable remote orders are divisible by $Q$. We use label 1 for a row of remote order 1, and in all other rows put
$$
      m=m_i>1,\qquad \mu=\beta m\in\mathbb Z,\qquad H=h_i,\qquad
                     e_i=H-\mu,\qquad d_i=r+e_i>0 .
$$
These quantities refer to the current row. We compare different rows using the same boundary coordinate and graph. On the edge use $z=Z(x)=x X(x)$, a conformal chart with derivative 1, and
$$
        T=\frac{t(z)}{\lambda z^\beta},\qquad
        G_i=\frac{g_i(Z(x))}{a_i x^{h_i}},\qquad
        g_i(z)=V_i(z,0),\quad A_i(z)=V_i(z,b).
$$
We write $T$ either in $x$ or in $z$ on the edge, specifying the variable when taking coefficients. Use $p=k^2/4$, and $D=c_1\lambda/(h a_1)\ne0$.

We use the following formulas from Section 2 of the mixed-order proof.
$$
\begin{aligned}
 A_i(z)&= B_i(z)+g_i(z)+\sum_{n\ge1}
                             \frac{(-pb)^n}{n!}I_0^n g_i(z),\\
 0&=A_i(z)+f_i(t)+\sum_{n\ge1}\frac{(-p)^n}{n!}
             \left(t^n I_0^n A_i(z)+z^n (I_v^n f_i)(t)\right).
\end{aligned}                                                       \tag{2}
$$
Here $B_i$ is analytic at zero, $I_0$ integrates from zero in the first coordinate, $f_i(v)=V_i(0,b+v)$, and $I_v$ integrates from zero in $v$. For a row with $m_i>1$ put $C_i=c_i\lambda^m$. We have
$$
           A_i(z)=-C_i z^\mu(1+o(1)),\qquad
           A_i(z)=P_i(z)-H a_i D z^{H+r}+o(|z|^{H+r}),           \tag{3}
$$
with an ordinary polynomial $P_i$, by (8), (10) there. The expansions are on both sides, with powers taken from the upper fluid. The second equation of (2) gives
$$
               -A_i(z)/(C_i z^\mu)=T^m+O(|z|^\beta).             \tag{4}
$$

If **any** $e_i<h$, then **all** $e_i$ coincide with it. Indeed for that row $d_i<\beta$. By (3)–(4) and taking the root near 1, the first noninteger term of $T$ in $z$ is $K z^{d_i}$ with
$$
                         K=\frac{H a_i D}{m C_i}\ne0 .           \tag{5}
$$
A different value of $e_i$ on any other row would give a different first noninteger power or only integer powers through the smaller one. Hence $K$ too is the same for every such row.

If all $e_i\ge h$, at least one must have $e_i\le h+1$. Otherwise $-A_i/(C_i z^\mu)$ has only integer powers through $\beta+1$ by (3). Write $f_i(v)=c_i v^m(1+\gamma_i v+O(v^2))$. In (2) the first primitives give
$$
 \begin{aligned}
  -A_i/(C_i z^\mu)=T^m\bigg(1+\lambda\gamma_i z^\beta T
       +p\lambda\Big(\frac1{\mu+1}-\frac1{m+1}\Big)z^{\beta+1}
       +o(|z|^{\beta+1})\bigg).
 \end{aligned}                                                       \tag{6}
$$
The signs follow from $I_0 A_i\sim-C_i z^{\mu+1}/(\mu+1)$ and $I_v f_i\sim c_i v^{m+1}/(m+1)$. The estimate uses $2\beta>\beta+1$. Take the logarithm near 1, divide by $m$ and subtract for two distinct orders. The common $\log T$ cancels. The power $\beta$ requires the same $\gamma_i/m$, so the terms with $z^\beta T$ cancel as functions. The power $\beta+1$ then requires equality of
$$
        \frac1m\Big(\frac1{\beta m+1}-\frac1{m+1}\Big)
                        =\frac{1-\beta}{(\beta m+1)(m+1)}
$$
for the two orders, which is impossible. Thus with $e=\min_{m_i>1}e_i$ we always have $e\le h+1$.

## 2. Comparing powers with the same fractional part

Here are the expansion rules used below. In the parameter $x$ the powers in the ordinary calculation are $n+jr$ with $n,j$ nonnegative integers. At a cutoff below $Qr$ these representations are unique. In (2) a primitive of $g_i$ contributes a positive integer shift after division by $x^{h_i}$. In $G_i$ every noninteger power comes with an integer shift at least two. These facts, including the validity of the expansions on the edge, were proved by integration and the real boundary argument in Section 2 of the mixed-order proof. In particular, given expansions of $X,G_i$ through order $s$, the primitives and $G_i$ can be computed through $s+1$ as long as no noninteger powers in those products add up to an integer. For complex rows apply the boundary step to their real and imaginary parts as there.

We give details of the additional expansions when $e\ge0$. We need $X,G_i$ through orders $Nr$ for $N<Q$, with $N\le4$. In the case $e=0$ we also use the cutoff $2r+1<3r$. The expansion through $r$ is already known, with $[x^r]X=D$. Equation (4) gives $T$ through $r$ with the same power set, since $d_i\ge r$. Improve in steps of at most one as follows.

* In row 1, (2) divided by $a_1 x^h$ determines $X$ once $G_1$ and the primitives have been improved. The derivative in $X$ of the term $B_1(xX)/(a_1 x^h)$ tends to $-h$. Terms involving $T$ in the second equation come with at least $x^r$ and need only earlier orders. The primitive terms use the already known expansion of $A_1/x^h$ at the earlier orders from the first equation.
* For any row with $m_i>1$, divide (2) by $x^\mu$. The analytic function $B_i(z)$ vanishes through degree $\mu-1$ by (3) and $H\ge\mu$. The first equation thus determines $A_i/x^\mu$ to the new order. The leading term of $f_i(t)/x^\mu$ is $C_i X^\mu T^m$, with nonzero derivative in $T$ at the initial values. All other terms in the second equation carry at least one extra power, so this determines $T$ to the new order.

These inversions are ordinary local analytic inversions with the previously computed terms as parameters. The integration rule uses integration by parts against the chart without differentiating any remainder. This proves the stated expansion range.

We can use $z$ as parameter in these finite expansions as well. Solve $z=x X(x)$ by successive substitution through the finite cutoff, starting with $x/z\to1$. More explicitly a polynomial in the allowed powers and its analytic compositions near constants change by $o(1)$ times the change in $x/z$ when evaluated at $x=z(x/z)$, since every nonconstant term gains a positive power of $z$. This gives the inverse expansion with the same error convention. In either parameter the terms with exponent $jr$ and zero integer shift multiply among themselves, unaffected by terms with a positive integer shift. Throughout we use this observation only in the indicated finite ranges. Write $y=D z^r$, and let $Y,U$ denote the series of these terms for $x/z,T$ respectively as functions of $y$. The row of order 1 gives
$$
                      Y^h=1-h y U.                              \tag{7}
$$
Indeed $B_1(z)$ starts with $-a_1 z^h$, $G_1$ contributes only 1, and the leading remote term is $h a_1 D z^{h+r}T$. All other terms have a positive shift. Equations between series are always through the degrees needed, modulo higher powers.

**Negative $e$.** Here all $e_i=e$ and $d=r+e$ satisfies $0<d<r$. We use a shorter calculation, accounting for the new power $d$. By (5), $T$ in $z$ is an ordinary polynomial with constant 1 plus $Kz^d+o(|z|^d)$. As in Section 3 of the mixed-order proof, expand $X,G_i$ through $r+d$, using row 1 and this expansion of $T$. In addition to integers and $r$ plus integers only the terminal power $r+d$ occurs. Its residue modulo 1 is $2r$, distinct from both earlier residues. The same is true upon conversion to $z$. In (7) the corresponding statement for $x/z$ is
$$
      [z^r]\,(x/z)=-D,\qquad [z^{r+d}]\,(x/z)=-D K .
$$
This follows directly by comparing the two coefficients in row 1, since $2r>r+d$. In the first equation of (2), after division by $-C_i z^\mu$, the coefficient at $2d=e+r+d$ is therefore $H a_i D K/C_i=m K^2$. The analytic $B_i$ cannot contribute and the primitives have a positive shift. The earlier noninteger powers in this quotient are $d$ plus integers.

The second equation in (2) consequently determines $T$ through $2d$ in $z$, with exponents the integers, $d$ plus integers and $2d$. Indeed additional terms beyond $T^m$ in (4) start at $\beta=d+h-e$ or $\beta+1$, so through $2d$ they use only the ordinary part of $T$ and of $A_i/z^\mu$ and carry residue $d$. Use the root at 1 as in (5). Thus at $2d$ we have
$$
             m K^2=m[z^{2d}]T+\binom m2 K^2 .
$$
Dividing by $m$ for two distinct orders contradicts $K\ne0$.

**Positive $e$.** Here $1\le e\le h+1$. First $U=1$ to the degrees required in (7). To see this use the second equation of (2) normalized by $z^\mu$. The first equation shows that $A_i/z^\mu$ has only the constant $-C_i$ at zero integer shift, since $H-\mu=e_i>0$. The remote terms beyond $T^m$ have positive shift too. Consequently $U^m=1$. By (7) we have $Y=(1-h y)^{1/h}$.

Take $N=3$, except that when $h=1,e=2$ and $Q\ge5$ take $N=4$. We compare terms at $e+kr$ through $k=N$. Although these exponents can exceed $Nr$, the physical quantities $X,G_i$ are needed only through $Nr$. In fact in the first equation of (2) divided by $z^\mu$, the $g_i$ term is
$$
                a_i z^{e_i}(x/z)^H G_i .
$$
The primitive terms have further integer shifts. Thus for $1\le k\le N$ the coefficient of $z^{e+kr}$ in $A_i/z^\mu$ is
$$
       \mathbf1_{e_i=e}\,a_i D^k
                     \frac{(-1)^k}{k!}\prod_{j=0}^{k-1}(H-jh).    \tag{8}
$$
Indeed all nonordinary terms have the form $z^{n+jr}$ with $n\ge e_i$, $1\le j\le N$. These residues are distinct. The analytic $B_i$ supplies only ordinary powers.

We detail the corresponding support calculation on the remote side. Put $s=\min(e,h)$. In the $z$ expansion of $T$ through $e+Nr$, each nonordinary term has shift at least $s$ for one copy and at least $e$ for two or more copies. Indeed (8) and its preceding support estimate have this property. Use (2) divided by $z^\mu$ to solve for $T$ near 1. The extra factors from $f_i$ are powers of $z^\beta T$ and the primitive terms carry at least an additional $z^{\beta+1}$ before the remaining factors. A normalized primitive of $A_i$ here uses the expansion already obtained, by integrating on the short edge arc in $z$. Products preserve the asserted bounds because $2s\ge e$. One can iterate the equation for $T^m$, taking its root at 1, beginning with $T=1+o(1)$. Each reuse of $T$ on the right gains at least $\beta$ powers. Through $e+Nr$ no term with more than $N$ copies of $r$ enters, since its shift is at least $e$. This also proves uniqueness of the power representations used here.

For $k\ge2$ with $k s>e$, at shift exactly $e$ the only term from the remote side besides $A_i/z^\mu$ is
$$
                              m C_i [z^{e+kr}]T .                 \tag{9}
$$
Indeed any product involving a factor with two or more copies of $r$ already spends shift $e$ on that factor, and only unshifted constants may accompany it. A product using only single copies costs at least $k s$. Extra factors from $f_i$ and the mixed terms satisfy these same bounds, with positive shifts on all their nonconstant factors.

For $N=3$ use $k=2,3$ when $2s>e$, and just $k=3$ when $h=1,e=2,Q=4$. For $N=4$ use $k=3,4$. Formula (8) is nonzero for these $k$ on any row with $e_i=e$, because $H=\beta m+e>Qh$ there. Thus (9) forces $e_i=e$ on every row. Whenever we have two indices, taking the ratio of the two successive coefficients in (8) gives $-D(H-kh)/(k+1)$ for the smaller index $k$, whereas the same ratio in (9) is independent of the row. Distinct $m$ give distinct $H$, a contradiction. This leaves only $h=1,e=2,Q=4$ in the positive case.

## 3. When $H=\mu$ on every row above order one

This is $e=0$ by the observation after (5). Put $\alpha_i=-C_i/a_i$. The ordinary leading coefficient of $B_i(z)$ in (2) is $(\alpha_i-1)a_i$ at $z^H$. Comparing zero integer shifts as in (7) gives
$$
                   Y^H=1+\alpha_i(U^m-1).
$$
Write $Y=1-y-L_2 y^2+\cdots$ and $U=1+A y+B y^2+\cdots$. Then $-H=\alpha_i m A$, so $A\ne0$ and $\alpha_i=-\beta/A$ is common. At the next coefficient
$$
           -\beta L_2+\frac{\beta(\beta m-1)}2
                         =\alpha_i\left(B+\frac{m-1}{2}A^2\right).
$$
Subtract for two orders to obtain $\beta^2=\alpha_i A^2$. Thus $A=-\beta$, $\alpha_i=1$, proving (1). Now $U=Y^\beta$ through the retained degrees. In the $x$ variable, writing $u=D x^r$, the terms of zero integer shift in $X$ and $T X^\beta$ are therefore
$$
                  X_0(u)=(1+h u)^{1/h},\qquad 1,                 \tag{10}
$$
respectively. In fact $y=D z^r=u X^r$, $Y=1/X$ at zero shift, and substitution into (7) gives $X_0^h=1+h u$.

Suppose $h\ge2$. Use the expansions in $x$ through $2r+1$. For $k=1,2$ denote the coefficient at $x u^k$ in $T X^\beta$ by $v_k$, meaning the coefficient at $x^{1+kr}$ divided by $D^k$. Let $b_i$ be the coefficient at $z^{H+1}$ in $B_i(z)/a_i$. Recall $B_i$ has no term of degree $H$ now. From (2), divided by $a_i x^H$, we obtain
$$
         m v_k=b_i [u^k]X_0^{H+1}
                -p b\,\frac{1+kr}{H+1+kr}[u^k]X_0 .              \tag{11}
$$
Here $b$ is the free second coordinate. To check (11), the noninteger terms of $G_i$ have shift at least two. The only primitive that can contribute has the form
$$
               -p b\,x^{-H}\int_0^x y_0^H G_i(y_0)\,d Z(y_0).
$$
Use the constant 1 from $G_i$ and $Z(y_0)=y_0 X_0(D y_0^r)$ at zero shift. Integration of each term gives the displayed factor. Higher terms of $f_i$ cost shift at least $h\ge2$ and every remote primitive costs at least $h+1$. The leading remote term is $-(T X^\beta)^m$, giving $-m v_k$ at this shift because the zero-shift series in (10) is 1.

The first two coefficients of $X_0$ are $1,(1-h)/2$ after the constant. Those of $X_0^{H+1}$ are $H+1,(H+1)(H+1-h)/2$. Eliminating $b_i$ in (11) and using $H=\beta m$ gives
$$
  2 v_2-(H+1-h)v_1=-p b\,\beta
       \left(\frac{h-1}{H+1+2r}-\frac{h+r}{H+1+r}\right).         \tag{12}
$$
The factor $p b\beta$ is nonzero since 0 is a wall point and $b$ is free. The expression in parentheses has strictly negative second derivative on $H>0$ since $r>1$ and $h+r>h-1>0$. It cannot agree with an affine function at three different values of $H$. This remains true for a complex affine function by taking its real part after division by the nonzero factor. The three distinct multiples of $Q$ provide exactly this contradiction. Hence $h=1$, as claimed.

**What worked and what remains.** Comparing the fractional coefficients forces strong relations between the physical and remote orders. In the case $H=\mu$, the next integer shift records transport across the nonzero distance to $b$. It gives the strictly concave expression (12). The case $h=1$ is different because the next Taylor coefficient of $f_i$ then also contributes at shift one. These necessary conditions at a simple remote zero still allow continuations and do not settle general uniqueness.

The [checks](check_physical_order_one.py) verify the coefficients, the partial fractions and the shift ranges used in the proof.
