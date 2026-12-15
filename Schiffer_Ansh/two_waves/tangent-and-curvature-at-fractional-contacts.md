# Tangency, zero curvature and an exact derivative at a fractional contact

Let two distinct incident plane waves be prescribed in the plane at $k>0$, with either opposite or nonopposite directions. Consider the real and imaginary parts of the two total fields of a bounded sound-soft obstacle with $C^2$ boundary and connected exterior. Write $V$ for their column continued in $z=x_1+i x_2$ and $w=x_1-i x_2$. We have $V_{zw}=-pV$, $p=k^2/4$.

Suppose a continued common zero curve reaches a physical wall in the first coordinate and a free point in the second. Translate and rotate to put the physical contact at 0, the tangent along the real line and the fluid above it locally. Write $b$ for the free second coordinate, so $\bar b$ is a point of the physical exterior. Assume $V_w(0,b)\ne0$ on the arriving determination. Use the setting of [the mixed-order proof](excluding-mixed-fractional-orders.md), Section 1. In particular a second-coordinate path goes from the physical value at 0 to the selected lift at $b$.

**Theorem.** Suppose the common zero graph $w=b+t(z)$ has leading term
$$
              t(z)=\lambda z^\beta+o(|z|^\beta),\qquad
              \beta=P/Q,\quad (P,Q)=1,\quad Q\ge5,\quad\lambda\ne0.
$$
Then the following conditions hold.

1. The point $\bar b$ is on the tangent line at the contact, so $b$ is real in these coordinates.
2. The curvature of the physical wall vanishes at 0.
3. The full derivative column obeys the exact identity
$$
        V_w(0,b)=\frac{V_w(0,0)}{1+k^2 b^2/8}.                     \tag{1}
$$
The right side uses the physical determination. In addition, on the chosen path,
$$
       \int_0^b\left(w-\frac b2\right)V(0,w)\,dw=0.               \tag{2}
$$

Thus at a point of nonzero curvature, or with the free point off the tangent, any fractional leading power at a simple remote zero has denominator at most four. There is no constraint here on the number or position of other components. A rival obstacle giving the same two full far fields supplies common zeros on the analytic arcs of its boundary exposed in the original fluid. The theorem tests their continuations when they reach contacts of the stated kind.

## 1. The expansions needed at the contact

We recall the inputs from [the physical-order theorem](physical-order-one-at-fractional-contacts.md). Write $h_i,m_i$ for the physical and remote orders of a nonzero constant row combination $V_i$, defined with $a_i,c_i$ by
$$
       g_i(z)=V_i(z,0)=a_i z^{h_i}+o(|z|^{h_i}),\qquad
       f_i(v)=V_i(0,b+v)=c_i v^{m_i}+O(v^{m_i+1}).
$$
The minimum physical order is 1 and $r=\beta-1>1$. There is a real row of remote and physical order 1, denoted by subscript 1. Take three further rows with the three distinct remaining remote orders $m$, all multiples of $Q$. For each of them,
$$
                 H=h_i=\beta m,\qquad c_i\lambda^m=-a_i.         \tag{3}
$$
These rows can also be taken real. In fact for any complex combination, its physical order is the smaller order of its real and imaginary parts, ignoring identically zero parts. The leading coefficients for real rows are purely imaginary, so there is no cancellation. Take a part with the same physical order and use (3) and the correspondence of orders in [the fractional power test](fractional-contact-and-the-shape-of-the-wall.md). The four real rows chosen in this way are independent by their distinct orders.

Set $D=c_1\lambda/a_1$, $\ell=\lambda/D$, and $e=pb$. Use the physical conformal chart $z=Z(x)=x X(x)$ on the real parameter $x$, with $Z'(0)=1$. As in the earlier proofs powers use the upper fluid argument. Put
$$
        u=D x^r,\qquad S=\frac{t(Z(x))}{\lambda x^\beta},\qquad
        G_i=\frac{g_i(Z(x))}{a_i x^{h_i}},
        \qquad t(Z(x))=\ell x u S.
$$
With $I_0$ integration from 0 in the first variable, $I$ integration along the chosen second-coordinate path and $I_v$ integration from $v=0$, use
$$
\begin{aligned}
 B_i(z)&=\left[\exp(-p z I)V_i(0,\cdot)\right]\!(b),\\
 A_i(z)&=V_i(z,b)=B_i(z)+g_i(z)+\sum_{n\ge1}
                             \frac{(-e)^n}{n!} I_0^n g_i(z),\\
 0&=A_i(z)+f_i(t)+\sum_{n\ge1}\frac{(-p)^n}{n!}
                  \left(t^n I_0^n A_i(z)+z^n(I_v^n f_i)(t)\right).
\end{aligned}                                                       \tag{4}
$$
These identities follow by integrating the mixed equation as in (5)–(7) of the mixed-order proof. In particular $B_i$ is analytic in $z$. Its coefficient at $z^H$ and all earlier coefficients vanish for the three rows in (3). For row 1 we have $B_1(z)/a_1=-z+d z^2+O(z^3)$.

We use coefficients of $x^j u^l$, meaning powers $x^{j+lr}$ with $D^l$ included in the monomial. All coefficient comparisons below have $0\le j\le2$, $0\le l\le4$. These particular powers have unique representations among nonnegative $j,l$, since $4<Q$ and $Qr>2$. The terms with $j=0$ in $X,S,G_i$ are respectively
$$
                           1+u,\qquad 1,\qquad 1                 \tag{5}
$$
through degree four by (10) of the physical-order proof.

We justify the expansion range $4r+2$ because it can exceed $Qr$ when $Q=5$. Through $4r$ the argument in Section 2 of the physical-order proof applies directly. It uses (4) and the real boundary relation
$$
      \Re\left(g_i(z)+\sum_{n\ge1}
                  \frac{(-p\bar z)^n}{n!} I_0^n g_i(z)\right)=0   \tag{6}
$$
for each real row. To go through $4r+2$, the sum in (6) requires only terms through $4r$ in $X,G_i$, since it gains two integer powers. To ensure an error of strictly higher order, first extend through $4r+\epsilon<Qr$ with $0<\epsilon<1$. Then the mixed sum divided by the ordinary power $x^{h_i}$ is known through $4r+2$ with an error $O(|x|^{4r+2+\epsilon'})$ for some $\epsilon'>0$, by the integration-by-parts rule of the mixed-order proof. Every contributing term of the mixed sum uses at most four copies of $r$. Hence an integer power in that sum has the same ordinary signed power on the two sides, and the real boundary argument in Section 2 there recovers $G_i$ through $4r+2$. No logarithmic boundary term is needed. Now improve $X,S$ by (4) in steps of at most one as in the physical-order proof. These are analytic scalar inversions and integrations of known powers. If powers coincide in unused orders, their coefficients are added. Such a coincidence requires an exponent at least $Qr$ and cannot enter any of the indicated coefficients because their representations are unique. This proves the stated range. In (5) one can use the same zero-shift computation at all four degrees, since the analytic inversions before $Qr$ work at every such cutoff.

For later use, after division by $a_i x^{h_i}$ the coefficient of $x$ in $g_i$, namely the coefficient of $x$ in $G_i$, is real by (6). The coefficient of $x^2$ in $G_i$ is real as well, since the only possible contribution at this order from the mixed terms of (6) is $-p/(h_i+1)$ after normalization, which is real, and $a_i$ is purely imaginary.

## 2. The coefficients at $x$ and $x^2$

In the remaining computations compare only the indicated terms with $j\le2$ and $l\le4$, leaving higher integer shifts implicit. For a row in (3) write
$$
 \begin{aligned}
    B_i(z)/a_i&=b_{i,1}z^{H+1}+b_{i,2}z^{H+2}+O(z^{H+3}),\\
    G_i&=1+x g+x^2(q+L u+M u^2),\\
    X&=1+u+x X_1(u)+\cdots,\qquad S=1+x S_1(u)+x^2 S_2(u)+\cdots .
 \end{aligned}
$$
Here $g,q,L,M$ depend on the row. The absence of other terms in $G_i$ at these shifts follows from (5)–(6). Indeed the sum in (6) begins at shift two, where it contains one factor $\bar Z$ and one primitive with respect to $Z$, each of degree at most one in the fractional power at its leading shift. Put
$$
                  a=\frac1{H+1},\qquad c=\frac{\beta}{H+\beta}.
$$
After division by $a_i x^H$ the contribution of that sum at shift two is
$$
                      -p x^2(1+\bar u)(a+c u).
$$
Since $a_i$ is purely imaginary, the imaginary part of the normalized expression in (6) must vanish. Comparing the two sides of the diameter gives
$$
                         L=p(c-a),\qquad M=0.                    \tag{7}
$$
Indeed the $u\bar u$ term is real and $\Im(a\bar u+c u)=(c-a)\Im u$. A multiple of $u$ or $u^2$ that is real on both sides must vanish since $r,2r$ are nonintegers.

Write $f_i(v)=c_i v^m(1+\gamma_i v+O(v^2))$ and $F_i=\ell\gamma_i$. From (4) divided by $a_i x^H$ the coefficients at $x$ times a polynomial in $u$ give
$$
     0=g+b_{i,1}(1+u)^{H+1}-e(a+c u)-m S_1(u)-F_i u             \tag{8}
$$
through degree four. At degrees two and three the right sides imply that $b_{i,1}\binom{H+1}{k}/m$ is independent of the row for $k=2,3$. If one were nonzero, the ratio $(H-1)/3$ would have to be independent of $H$. Thus all $b_{i,1}=0$. Write $S_1(u)=v+w u$. Equation (8) yields
$$
                     g=e a+m v,\qquad F_i=-e c-m w .             \tag{9}
$$
All $g$ are real. The numbers $a/m$ are distinct, so $e$ and $v$ are real. As $p>0$, this proves $b\in\mathbb R$.

Use row 1 in (4) at the same shift. Write $g_1^*$ for the real coefficient of $x$ in $G_1$ and $f_1(v')=c_1 v'(1+\gamma_1 v'+O((v')^2))$. We obtain
$$
 X_1(u)=g_1^*+d(1+u)^2-e\left(\frac12+\frac{\beta u}{1+\beta}\right)
                         +u S_1(u)+\ell\gamma_1 u^2 .
$$
Thus $X_1=A+B u+C u^2$ through the needed degrees, with
$$
              A=g_1^*+d-e/2,\qquad B=2d-e\beta/(1+\beta)+v .     \tag{10}
$$

At shift two and degrees three and four in the rows of (3), the only contributions in (4) are
$$
                   b_{i,2}\binom{H+2}{k}-m[u^k]S_2,\quad k=3,4 .
$$
Indeed $G_i$ has degree at most two at this shift by (7). The first primitive uses $X_1$ and $g$, and the second uses two leading factors from $X$, giving degree at most two. The nonlinear terms from $f_i(t)$ involve $S_1^2,u S_1,u^2$ and the remote primitive terms start with $x^2 u$ times a polynomial of degree at most one in $u$. Taking the ratio as in (8) now gives $b_{i,2}=0$ for every row.

Write $S_2=v_2+w_2u+\cdots$. The constant coefficient at shift two gives
$$
      q-e\frac{g+2A}{H+2}+\frac{e^2}{2(H+1)(H+2)}
                    -m v_2-\binom m2 v^2=0.                     \tag{11}
$$
The first primitive uses $dZ=(1+2A x+\cdots)\,dx$ at ordinary integer powers, interpreted by integration by parts. The second primitive gives the displayed $e^2$ term. The omitted remote terms contain $u$. Since $q,g,e,v$ are real, the imaginary part gives
$$
                 \frac{2e}{m(H+2)}\Im A+\Im v_2=0 .
$$
We have $e\ne0$ since $b$ is free and $0$ is a wall point. Two different rows give $\Im A=\Im v_2=0$. The wall is $Z(x)=x+A x^2+o(|x|^2)$ because $r>1$. Thus its curvature vanishes at 0. Equation (10) gives real $d,B$ as well.

## 3. The coefficient at $x^2 u$

Use (4) in each of the three rows of (3). The coefficient of $x^2u$ after normalization gives
$$
\begin{aligned}
 m w_2={}&p(c-a)-e\frac{\beta g+(\beta+1)B}{H+\beta+1}
     +\frac{e^2\beta}{2(H+\beta+1)}\left(a+\frac c\beta\right)\\
 &\quad +p\ell(c-a)-m(m-1)vw-(m+1)v F_i .                      \tag{12}
\end{aligned}
$$
For clarity we detail the terms. The first term is (7). The part of $I_0 g_i$ needed at one extra integer power and one copy of $u$ uses $\beta g$ from $g_i$ times the leading fractional derivative of $Z$, and $(\beta+1)B$ from the next term of $Z$. Integration divides by $H+\beta+1$. For $I_0^2g_i$ integrate $a_i x^{H+1}(a+c u)$ against the leading $dZ$, giving $(\beta a+c)/(H+\beta+1)$ after taking the indicated coefficient. The two remote terms $-p t I_0 A_i$ and $-p z(I_v f_i)(t)$ contribute $-p\ell a$ and $p\ell/(m+1)=p\ell c$ respectively, using $A_i(z)\sim a_i z^H$. The last two nonlinear terms in (12) come from $-S^m$ and $-F_i x u S^{m+1}$. Again all differentiations of individual powers in these primitive calculations can be done by parts.

Insert (9) and $H=\beta m$ in (12). Set $J=H(H+\beta+1)$. Partial fractions give
$$
 \frac{w_2-2vw}{\beta}=
 \frac{(\beta-1)\big(p(1+\ell)+e^2/2\big)}{J+\beta}
     +\frac{e\big((\beta+1)(v-B)-e(\beta-1)/2\big)}{J}.          \tag{13}
$$
In particular $J+\beta=(H+1)(H+\beta)$. There are three distinct positive values of $J$ and all other quantities in (13) are independent of the row. Multiply by $J(J+\beta)$. The resulting polynomial of degree at most two vanishes at those three values, hence is identically zero. Both numerators on the right vanish. Thus
$$
                    \ell=-1-pb^2/2,\qquad d=e/4,                 \tag{14}
$$
where the second equality follows from (10).

In row 1 the physical $w$ derivative is $-a_1$ and the remote one is $c_1=a_1/\ell$. All three higher rows have zero derivatives in both places. This proves (1) by the real row basis. Finally the coefficients of $z,z^2$ in $B_i$ are
$$
               -p\int_0^b V_i(0,w)\,dw,\qquad
                \frac{p^2}2\int_0^b(b-w)V_i(0,w)\,dw .
$$
They both vanish in the three higher rows. In row 1 they are $-a_1,a_1 p b/4$ by (14). These relations give (2).

**What worked and what remains.** At the first two integer shifts the free Taylor coefficients in the analytic part $B_i$ are eliminated using different powers of the same fractional displacement. Reality then fixes the tangent and curvature. Three different orders force the rational identity (13), which fixes the derivative ratio. This still allows a point with zero curvature and meeting all the displayed conditions. It does not exclude integer powers, lower denominators or multiple remote zeros, and an arbitrary continued rival curve need not reach this kind of contact.

The [symbolic checks](check_tangent_and_curvature.py) verify the primitive coefficients, (12)–(14) and the ranges of powers used in this proof.
