# At a simple remote zero the leading denominator is at most five

Consider a bounded planar sound-soft obstacle with $C^2$ boundary and connected exterior. Fix $k>0$ and two distinct plane wave directions, possibly opposite. As in [the tangent and curvature proof](tangent-and-curvature-at-fractional-contacts.md), let $V$ be the column of the four real fields continued in the independent coordinates $z=x_1+i x_2$ and $w=x_1-i x_2$. Suppose their continued common zero curve reaches $(0,b)$, with 0 on the physical wall, the tangent real and the fluid above it locally, and $b$ free in the conjugate exterior. Use the arriving determination at $(0,b)$ and assume $V_w(0,b)\ne0$.

**Theorem.** The common zero graph $w=b+t(z)$ has a leading displacement
$$
                  t(z)=\lambda z^{P/Q}+o(|z|^{P/Q}),
           \qquad \lambda\ne0,\quad (P,Q)=1,\quad 1\le Q\le5 .
$$
Thus no fraction of denominator six or larger is possible. This includes wall points of zero curvature and free points on the tangent line. No condition on the remote derivative other than simplicity is imposed.

The [fractional contact argument](fractional-contact-and-the-shape-of-the-wall.md) proves the existence of a rational leading power. We will show that for $Q\ge6$ the next terms after the tangent and curvature calculation force a strictly convex function to agree with an affine function at three distinct points. This is a local necessary test. When two obstacles match both waves, Rellich uniqueness and the boundary conditions give common zeros on exposed analytic arcs of a rival wall in the fluid. The theorem applies to any continuations reaching the specified kind of contact.

## 1. Normalization and orders of the expansions

Suppose $Q\ge6$. We use the notation and results of the tangent and curvature proof, in particular (3)–(14) there. Put
$$
     \beta=P/Q,\quad r=\beta-1>1,\quad p=k^2/4,\quad e=pb.
$$
The free point $b$ is real and nonzero. There is one real row of physical and remote order 1, and three further real rows with pairwise distinct remote orders $m$ divisible by $Q$ and physical orders $H=\beta m$. In a higher row $i$ the axis data are
$$
     g_i(z)=V_i(z,0)\sim a_i z^H,\qquad
     f_i(t)=V_i(0,b+t)\sim c_i t^m,\qquad
                      c_i\lambda^m=-a_i ,
$$
where $a_i$ is purely imaginary. For the first row set $D=c_1\lambda/a_1$, $\ell=\lambda/D$. Use a real parameter $x$ on the diameter of the conformal chart $Z$, and let
$$
     u=D x^r,\qquad z=Z(x)=x X,\qquad
     t(Z(x))=\ell x u S,\qquad
     G_i=g_i(Z(x))/(a_i x^H)
$$
in a higher row, with exponent 1 for the first row. The powers on the left of zero use the upper fluid argument. We compare coefficients of $x^j u^l$, referring to exponent $j+lr$ and including $D^l$ in the monomial. The shift is the integer $j$.

We use shifts through 3 and powers of $u$ through 5. All these exponents have unique representations as $j+lr$ with $j,l$ nonnegative integers, because $Q>5$ and $Qr>3$. To justify the expansions, first take the cutoff $5r+1+\epsilon<Qr$ for some $0<\epsilon<1$. Section 2 of [the physical-order proof](physical-order-one-at-fractional-contacts.md) applies up to this cutoff. It uses the two analytic inversions and integration of known powers, and the real boundary condition
$$
    \Re\left(g_i(z)+\sum_{n\ge1}\frac{(-p\bar z)^n}{n!}
                                 I_0^n g_i(z)\right)=0,           \tag{1}
$$
where $I_0$ integrates from zero in the first variable. The mixed sum gains two integer powers. Thus to determine $G_i$ through $5r+3$ this sum needs only the preceding cutoff. No term in the sum through the desired order contains six or more copies of $r$. The two-sided real boundary argument in Section 2 of [the mixed-order proof](excluding-mixed-fractional-orders.md) therefore gives the expansion through $5r+3$, just as for $4r+2$ in the tangent and curvature proof. In particular the integer terms in the mixed sum still have ordinary signed integer powers on the two sides. The scalar inversions extend $X,S$ to the same cutoff. Any coincidences at unused exponents are combined by addition, and cannot contribute to the coefficients being compared by uniqueness of their representations. Products with conjugated boundary values are taken separately on the two sides in (1).

We recall the axis equations, with $I_v$ the primitive from $v=0$ in the remote displacement variable.
$$
 \begin{aligned}
  A_i(z)&=V_i(z,b)=B_i(z)+g_i(z)+
                   \sum_{n\ge1}\frac{(-e)^n}{n!} I_0^n g_i(z),\\
  0&=A_i(z)+f_i(t)+\sum_{n\ge1}\frac{(-p)^n}{n!}
            \left(t^n I_0^n A_i(z)+z^n (I_v^n f_i)(t)\right).
 \end{aligned}                                                      \tag{2}
$$
Here $B_i$ is analytic, $B_i(z)=O(z^{H+3})$ in the higher rows and $B_1(z)/a_1=-z+e z^2/4+O(z^3)$. We also know
$$
                    \ell=-1-e^2/(2p).                            \tag{3}
$$

**Choosing the parameter.** In the earlier proof the coefficients of $x,x^2$ without $u$ in $S$ were $v,v_2$, both real. Precompose $Z$ with a real polynomial $x\mapsto x(1+\alpha x+\delta x^2)$, preserving the upper side locally. The new $S$ is the old one at this parameter times $(1+\alpha x+\delta x^2)^\beta$. We can set both coefficients to zero, first choosing $\alpha$ and then $\delta$ since the coefficient of each new parameter is $\beta$. No term involving $u$ reaches either of these coefficients. The normalization $Z'(0)=1$ and $D,\ell$ are unchanged. Apply the earlier identities to this chart. Through the indicated degrees in $u$ write
$$
 \begin{aligned}
  X&=1+u+x(A+B u+C u^2)+x^2 X_2(u)+\cdots,\\
  S&=1+x w u+x^2 w_{22}u^2+x^3 S_3(u)+\cdots,\\
  G_i&=1+x g+x^2(q+L_1 u)+x^3 G_{i,3}(u)+\cdots .
 \end{aligned}                                                      \tag{4}
$$
Indeed (13) of the tangent and curvature proof gives $[x^2u]S=2vw=0$. At the orders of (4), extending the previous coefficient bounds from degree four to five uses the same equations. At each earlier shift once the coefficients of $B_i$ at $H+1,H+2$ vanish, the right sides for $S$ have degrees at most one and two respectively. The first row then determines $X$ at shift one. We have
$$
 \begin{gathered}
      A\in\mathbb R,\qquad B=-\frac{e(\beta-1)}{2(\beta+1)},\\
      a=\frac1{H+1},\qquad c=\frac{\beta}{H+\beta},\qquad
      g=e a,\qquad L_1=p(c-a),\\
      q=\frac{e(g+2A)}{H+2}-\frac{e^2 a}{2(H+2)} .
 \end{gathered}                                                      \tag{5}
$$
These follow from (7), (9)–(11) and (14) there. The higher-row constants $a,c$ depend on $H$, while $X,S$ are common.

## 2. Comparing the third shift

First $X_2$ has degree at most three through the retained range. To see this, use row 1 of (2) divided by $a_1 x$. At shift two its $B_1$ term contains $-X_2$, while the remaining terms from $B_1$ have degree at most three by (4). The physical mixed term in (1) has degree at most two at this shift, so the first row analogue of $G_i$ has this bound as well. The first two primitives in (2) have degree at most two. The terms of $f_1(t)$ through this shift use $u S$, $x u^2 S^2$ and $x^2u^3 S^3$, all of degree at most three at the required shift. The remote primitives start at shift two. Here $A_1/(a_1 x)$ starts with $-u$, so the additional integration and multiplication by $t$ give degree at most three. The term with $z I_v f_1$ has the same bound. This proves the claim.

In a higher row the coefficient $G_{i,3}$ also has degree at most three through the retained range. The sum in (1) at this shift contains only the first primitive. Its leading factors in $Z$ have degree one and one of them can acquire an extra shift, increasing its degree to two. The contribution of $xg$ has degree zero before the integrations. As in (7) of the tangent and curvature proof, a noninteger term is fixed by the two real boundary values. This proves the degree bound.

We claim that in fact
$$
                         B_i(z)=O(z^{H+4}).                       \tag{6}
$$
Write $b_{i,3}=[z^{H+3}]B_i/a_i$. In the higher row of (2) divided by $a_i x^H$ at shift three, the coefficients of $u^4,u^5$ give
$$
                  m[u^l]S_3=b_{i,3}\binom{H+3}{l},\qquad l=4,5.  \tag{7}
$$
For the first equation of (2), each integration raises the shift by one, with an additional shift $j$ if it uses the term of $X$ at shift $j$, whose degree is at most $1+j$ for $j\le2$. Thus through shift three the primitive contributions have degree at most three. In the second equation the leading term of $f_i(t)$ gives $-S^m$ after normalization. Apart from $-m S_3$, the other terms from $f_i$ have degree at most three, since each extra factor $t$ adds $x u$ times a constant times $S$. The remote primitives start at shift two. The leading term of $A_i/(a_i x^H)$ is 1 and its first shift has degree at most one, so $t I_0 A_i$ contributes degree at most three at shift three. The same bound for $z I_v f_i$ follows by using $z=xX$ and the integrated powers of $t$. Higher remote primitives start at shift four. This proves (7). If either common coefficient were nonzero, their ratio would force $(H-1)/5$ to be independent of $H$. Thus both vanish, proving (6).

It remains to compare the coefficient of $x^3u$. Define $B_2=[u]X_2(u)$ and the following coefficients from the first three primitives.
$$
\begin{aligned}
 a_1'&=(g+2A)/(H+2),&
 c_1'&=\frac{\beta g+(\beta+1)B}{H+\beta+1},\\
 a_{20}&=a/(H+2),&
 c_{20}&=\frac{c+\beta a}{H+\beta+1},\\
 c_2'&=\frac{L_1+\beta q+(\beta+1)B g+(\beta+2)B_2}{H+\beta+2},&
 c_{21}&=\frac{c_1'+\beta a_1'+2A c+(\beta+1)B a}{H+\beta+2},\\
 c_{30}&=\frac{c_{20}+\beta a_{20}}{H+\beta+2}.&&
\end{aligned}                                                       \tag{8}
$$
Here primes distinguish the coefficients from the axis data, and do not denote differentiation. Explicitly, omitting powers $u^2$ and higher,
$$
\begin{aligned}
 \frac{I_0 g_i}{a_i x^{H+1}}&=a+c u+x(a_1'+c_1'u)+x^2(\cdots+c_2'u)+\cdots,\\
 \frac{I_0^2 g_i}{a_i x^{H+2}}&=a_{20}+c_{20}u+x(\cdots+c_{21}u)+\cdots,\\
 \frac{I_0^3 g_i}{a_i x^{H+3}}&=\cdots+c_{30}u+\cdots.
\end{aligned}
$$
To obtain these, integrate with respect to $Z$. A term $x^j u^l$ in $X$ contributes the factor $1+j+lr$ times its coefficient in the differential of $x X$. For instance $x^2u$ gives $\beta+2$. The integration of each resulting power gives the denominators in (8). The calculation uses integration by parts against each known power, so it does not require differentiating an asymptotic error.

Equation (1) gives
$$
                  [u]G_{i,3}=p(c_1'+A c-a_1'-B a).              \tag{9}
$$
Indeed after normalization the boundary test takes imaginary parts since $a_i$ is purely imaginary. In $\bar Z I_0 g_i$ the terms linear in $u,\bar u$ at this shift have real coefficients $c_1'+A c$ and $a_1'+B a$. The imaginary part of $\bar u$ is the negative of that of $u$. The two sides determine the coefficient uniquely since $r$ is nonintegral.

Write $w_{31}=[u]S_3$. By (2), (6) and (8)–(9),
$$
 \begin{aligned}
 m w_{31}={}&p(c_1'+A c-a_1'-B a)-e c_2'
           +\frac{e^2}2 c_{21}-\frac{e^3}6 c_{30}
                         +p\ell\left(c A-\frac{2A}{H+2}\right).   \tag{10}
 \end{aligned}
$$
For the last term, the ordinary first shift in $A_i/(a_i x^H)$ is $g-ea=0$. Thus in $-p t I_0 A_i$ the required correction is from $2A x$ in the differential of $Z$. In $-p z I_v f_i$ it is from $A x$ in $X$, giving $p\ell c A$ since $1/(m+1)=c$. All other terms of $f_i$ besides $-m w_{31}$ at this shift have zero linear coefficient in $u$ because the first two shifts of $S$ have zero constant term.

## 3. Strict convexity

Substitute (3), (5), (8) into (10), multiply by $H+\beta+2$, and set
$$
                     J=H(H+\beta+2).
$$
The result is
$$
\begin{aligned}
 \frac{w_{31}}\beta J
  ={}&-\frac{e^2(\beta-2)}2 A-e(\beta+2)B_2
                -\frac{p e\beta(\beta-1)}{2(\beta+1)}\\
     &+e\beta\left(\frac{e^2}{12}+\frac p2\right)
               \left(\frac{\beta+1}{J+\beta+1}
                            +\frac{2(\beta-2)}{J+2\beta}\right).
\end{aligned}                                                       \tag{11}
$$
For verification the two denominators are $(H+1)(H+\beta+1)$ and $(H+2)(H+\beta)$. The sum in parentheses over their common denominator has numerator $(\beta-1)(3J+4\beta+4)$. Before the constant involving $p$ is separated, the part proportional to $p e\beta(\beta-1)/2$ is
$$
           -\frac{J^2-2J-2(\beta+1)(\beta+2)}
                  {(\beta+1)(J+\beta+1)(J+2\beta)}.
$$
These identities and the terms involving $A,B_2$ can also be checked by the [coefficient calculation](check_denominator_five.py).

The prefactor $e\beta(e^2/12+p/2)$ is real and nonzero since $e$ is real and nonzero and $p>0$. Move the three constant terms to the left and divide by this prefactor. The function
$$
                 J\longmapsto\frac{\beta+1}{J+\beta+1}
                                    +\frac{2(\beta-2)}{J+2\beta}
$$
would agree with an affine function at three distinct positive values of $J$, one for each higher row. The affine function can be replaced by its real part. But both coefficients are positive since $\beta>2$, so the displayed function has strictly positive second derivative. This proves the contradiction and the theorem.

**What worked and what remains.** The real change of boundary parameter cancels two ordinary Taylor coefficients. The fourth and fifth powers of the fractional displacement then remove an undetermined analytic coefficient in each higher row. At the first power, the remaining constants enter only an affine function, which is incompatible with (11). At denominator five, the fifth power coincides with an ordinary power and the argument for (7) no longer applies. This leaves fractions with denominator at most five, integer leading powers and nonsimple contacts. The theorem does not force every rival to have such a contact.
