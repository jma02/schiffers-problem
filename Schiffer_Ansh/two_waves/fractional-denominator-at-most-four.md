# The leading denominator is at most four

Fix two distinct incident plane waves in the plane, possibly opposite, at $k>0$. Let $V$ be the continued column of the four real fields for a bounded sound-soft obstacle with $C^2$ boundary and connected exterior. Use the independent coordinates $z=x_1+i x_2$, $w=x_1-i x_2$. As in [the denominator-five bound](fractional-denominator-at-most-five.md), suppose a common zero curve reaches $(0,b)$ with 0 a physical wall point, tangent real and fluid locally above, and $b$ free in the conjugate exterior. Assume $V_w(0,b)\ne0$ on the arriving determination.

**Theorem.** The leading power $\beta=P/Q$ of the displacement of the graph $w=b+t(z)$ has reduced denominator at most four.

The preceding bound leaves $Q=5$ because the fifth power of the fractional displacement coincides with an ordinary integer power. We retain one undetermined coefficient and compare the next two equations on all three higher rows. An exact polynomial sign check finishes the proof. The [certificate](check_denominator_four.py) uses only integer arithmetic for the sign check. The result is conditional on the indicated contact, with no restriction on the rest of the obstacle.

## 1. What is still available at denominator five

Suppose $Q=5$. We use the notation of Sections 1–2 of the preceding proof. In particular
$$
        r=\beta-1>1,\qquad p=k^2/4>0,\qquad
        b\in\mathbb R\setminus\{0\},\qquad e=pb,\qquad
                         \ell=-1-\frac{e^2}{2p}.
$$
There is a first real row of physical and remote order 1. Three other real rows have distinct remote orders $m$ divisible by 5 and physical orders $H=\beta m$, by [the physical-order theorem](physical-order-one-at-fractional-contacts.md). In a higher row $i$, the leading coefficients obey $c_i\lambda^m=-a_i$, where $a_i$ is purely imaginary and $\lambda z^\beta$ is the leading displacement. In row 1 use $D=c_1\lambda/a_1\ne0$. The physical conformal parameter and normalized variables are
$$
 u=D x^r,\qquad z=Z(x)=x X,\qquad t(Z(x))=\ell x u S,\qquad
             G_i=\frac{V_i(Z(x),0)}{a_i x^H}.
$$
Use exponent 1 for the first row. We again use the normalization that removes the ordinary $x,x^2$ terms of $S$.

We compare coefficients of $x^j u^l$ with $0\le j\le3$ and $0\le l\le4$. All have unique representations since $5r>3$. The expansion argument in Section 1 of the preceding proof applies through $4r+3$ by first using $4r+1+\epsilon<5r$, possible since $r>1$, then the two-power gain in its equation (1). In particular there is no fifth copy of $r$ in the mixed terms of that boundary equation through the needed orders. Only the comparison at $l=5$ in (7) of the preceding proof is unavailable.

Recall the axis equations with $I_0$ the primitive in $z$ and $I_v$ the primitive in the displacement variable, both based at zero.
$$
\begin{aligned}
 g_i(z)&=V_i(z,0),\qquad f_i(v)=V_i(0,b+v),\\
 A_i(z)&=V_i(z,b)=B_i(z)+g_i(z)
                      +\sum_{n\ge1}\frac{(-e)^n}{n!}I_0^n g_i(z),\\
 0&= A_i(z)+f_i(t)+\sum_{n\ge1}\frac{(-p)^n}{n!}
             \left(t^n I_0^n A_i(z)+z^n(I_v^n f_i)(t)\right).
\end{aligned}                                                       \tag{1}
$$
Here $B_i$ is analytic in $z$. The [tangent and curvature proof](tangent-and-curvature-at-fractional-contacts.md) gives
$$
 \begin{aligned}
 B_1(z)/a_1&=-z+d z^2+d_3 z^3+\cdots,\qquad d=e/4,\\
 B_i(z)/a_i&=b_{i,3} z^{H+3}+\cdots,\qquad
 f_i(t)=c_i t^m(1+\gamma_i t+\cdots)
 \end{aligned}
$$
with the last line for a higher row. Keeping the indicated coefficients in $u$, write
$$
 \begin{aligned}
 X&=1+u+x(A+B u+C u^2)+x^2 X_2(u)+\cdots,\\
 S&=1+x w_1 u+x^2 w_{22}u^2+x^3 S_3(u)+\cdots,\\
 G_i&=1+x g+x^2(q+L_1u)+x^3 G_{i,3}(u)+\cdots .
 \end{aligned}
$$
Here $w_1$ denotes the scalar called $w$ in the preceding proof. For a higher row let
$$
\begin{gathered}
 B_2=[u]X_2,\qquad C_2=[u^2]X_2,\qquad w_{3l}=[u^l]S_3,\\
 A\in\mathbb R,\qquad B=-e(\beta-1)/(2(\beta+1)),\\
 a=1/(H+1),\qquad c=\beta/(H+\beta)=1/(m+1),\qquad
 g=e a,\qquad L_1=p(c-a),\qquad F=\ell\gamma_i=-e c-m w_1 .
\end{gathered}                                                       \tag{2}
$$
The degree argument preceding (7) of the denominator-five bound gives
$$
                       b_{i,3}=\frac{m w_{34}}{\binom{H+3}{4}} .   \tag{3}
$$
In detail, in a higher row at shift three, $G_{i,3}$ and the primitive terms have degree at most three in $u$ because $X_2$ has degree at most three. The same holds for the terms of $f_i$ except $-m S_3$ after normalization. Thus only $b_{i,3}(1+u)^{H+3}-m S_3$ contributes to degree four. The proof below allows $w_{34}$ to be arbitrary.

## 2. The two equations with a common unknown coefficient

Write
$$
 \begin{aligned}
     J&=H(H+\beta+2),&Y&=H(H+2\beta+1),\\
     R_1&=\frac{\beta+1}{J+\beta+1}
                      +\frac{2(\beta-2)}{J+2\beta},&
     R_2&=\frac{2\beta-1}{Y+2\beta}
                      -\frac{\beta+1}{2(Y+\beta(\beta+1))},\\
     U_1&=\frac{H+\beta+2}{(H+1)(H+2)},&
     U_2&=\frac{H+2\beta+1}{H+1}.
 \end{aligned}
$$
We claim the comparisons at $x^3 u$ and $x^3 u^2$ respectively yield
$$
 \begin{aligned}
 \frac{w_{31}}{\beta}J
    &= T_1+e\beta\left(\frac{e^2}{12}+\frac p2\right)R_1
                                +\frac{24w_{34}}{\beta}U_1,\\
 \frac{w_{32}}{\beta}Y
    &= T_2+(2\beta-1)(p+e^2/2)(C-w_1)\frac{Y}{Y+2\beta}
                +e\beta(p+e^2/3)R_2+\frac{12w_{34}}{\beta}U_2 ,
 \end{aligned}                                                       \tag{4}
$$
where the quantities independent of $H$ are
$$
 \begin{aligned}
 T_1&=-\frac{e^2(\beta-2)}2 A-e(\beta+2)B_2
                 -\frac{pe\beta(\beta-1)}{2(\beta+1)},\\
 T_2&=-\frac{e^2(2\beta-1)}2 C-e(2\beta+1)C_2
                 -\frac{e(p/2+e^2/4)(\beta-1)}{\beta+1}.
 \end{aligned}                                                       \tag{5}
$$
The first line of (4) is (11) of the preceding proof with the term $b_{i,3}(H+3)(H+\beta+2)$ restored. By (3) this is $24w_{34}U_1/\beta$.

For the second line define the following primitive coefficients.
$$
 \begin{aligned}
 c_1'&=\frac{\beta g+(\beta+1)B}{H+\beta+1},&
 c_{12}&=\frac{2\beta C}{H+2\beta},&
 c_{20}&=\frac{c+\beta a}{H+\beta+1},\\
 c_{22}&=\frac{(2\beta+1)C_2+2\beta Cg+\beta L_1}{H+2\beta+1},\\
 c_{212}&=\frac{c_{12}+\beta c_1'+(\beta+1)B c+2\beta C a}{H+2\beta+1},\\
 c_{302}&=\frac{\beta c_{20}+\beta c/(H+2\beta)}{H+2\beta+1}.
 \end{aligned}                                                       \tag{6}
$$
These follow by integrating with respect to $Z$ as in (8) of the preceding proof. In $I_0 g_i/(a_i x^{H+1})$, the coefficients at $x u,x u^2$ are $c_1',c_{12}$. In $I_0^2 g_i/(a_i x^{H+2})$ the coefficient at $u$ is $c_{20}$. The last three entries in (6) are the coefficients at $x^3 u^2$ in the first, second and third primitives after division by $a_i x^H$.

In the boundary equation (1) of the preceding proof the linear primitive is the only one contributing at shift three. The coefficient at $u^2$ in $G_{i,3}$ is
$$
                          p(c_{12}-Ca).
$$
Indeed at that degree in $\bar Z I_0 g_i/(a_i x^H)$ the terms at shift three are $c_{12}u^2+a\bar C\bar u^2$ and a real multiple of $u\bar u$, since $A,B,c_1',c$ are real. Taking the imaginary part after factoring out the purely imaginary $a_i$ gives the assertion, using $2r$ nonintegral.

The coefficient of $x^3u^2$ in the last equation of (1) divided by $a_i x^H$ now gives
$$
\begin{aligned}
 m w_{32}={}&p(c_{12}-C a)-e c_{22}
                   +\tfrac12 e^2 c_{212}-\tfrac16 e^3 c_{302}
                   + b_{i,3}\binom{H+3}{2}\\
     &+p\ell\left(cB+w_1+\frac{F}{m+2}-w_1 a
                         -\frac{(\beta+1)B-e c}{H+\beta+1}\right). \tag{7}
\end{aligned}
$$
For the last line, $A_i/(a_i x^H)$ begins with $1-e c x u$ through shift one. In $-p t I_0 A_i$ this gives the last two terms in parentheses, and $-p z (I_v f_i)(t)$ gives the first three. In $f_i(t)$ the only contribution at $x^3u^2$ after normalization is $-m w_{32}$, since the first two shifts of $S$ are proportional to $u$ and $u^2$ respectively. Substitute (2), (3), (6) in (7) and multiply by $H+2\beta+1$ to get the second line of (4). The two denominator products needed here are $Y+2\beta=(H+1)(H+2\beta)$ and $Y+\beta(\beta+1)=(H+\beta)(H+\beta+1)$.

We next use the first row. Comparing $x^2 u,x^2 u^2$ in (1) divided by $a_1 x$ gives
$$
\begin{aligned}
 B_2={}&2d(A+B)+3d_3+p\left(\frac{\beta}{\beta+1}-\frac12\right)
        -e\frac{\beta(A+e/4)+(\beta+1)B}{\beta+2}
        +\frac{e^2\beta}{2(\beta+2)}
                         \left(\frac12+\frac1{\beta+1}\right),\\
 C_2={}&2d(B+C)+3d_3-\frac{2e\beta C}{2\beta+1}
         +\frac{e^2\beta^2}{2(\beta+1)(2\beta+1)}
         +p\ell\left(\frac1{\beta+1}-\frac12\right).
\end{aligned}                                                       \tag{8}
$$
In fact the first row has $[x]G_1=A+e/4$ by (10), (14) of the tangent and curvature proof. The physical boundary equation gives the term with $p$ in the first line, and zero at $x^2u^2$ in $G_1$. The primitive coefficients follow from $H=1$ in the first two integrations. The remote primitives at this shift use $A_1/(a_1 x)=-u$ at shift zero and the leading term $u$ of $f_1(t)/(a_1 x)$. Hence they give only the term with $p\ell$ at the two degrees in question. Substituting (8) in (5) cancels $A,C$ and gives
$$
      (\beta+2)T_2-(2\beta+1)T_1
                    =\frac{e(\beta-1)}2 \big(2p(\beta-1)-e^2\big). \tag{9}
$$
In particular the free coefficient $d_3$ cancels. The symbolic part of the certificate checks (4) and (9).

## 3. A polynomial sign check for all three orders at once

Put $s=e^2/p>0$. Multiply (4) by $12/(ep)$ and bring the left sides to the right. Denote the two rescaled constants by $a_*=12T_1/(ep)$ and $b_*=12T_2/(ep)$, and put $L=-288w_{34}/(\beta e p)$. For some constants $\xi,\eta,\omega$ these equations now read
$$
\begin{aligned}
 0&=a_*-\xi J-L U_1+\beta(6+s)R_1,\\
 0&=b_*-\eta Y+\omega Y/(Y+2\beta)-\tfrac12 L U_2
                                   +4\beta(3+s)R_2.
\end{aligned}                                                       \tag{10}
$$
Both hold at all three distinct $H$. By (9) we must have
$$
              (\beta+2)b_*-(2\beta+1)a_*
                          =6(\beta-1)(2\beta-2-s).                \tag{11}
$$

Here is a reproducible certificate that the left side of (11) is strictly greater than the right side. For each $H$ form the following quantities, regarding each as a column evaluated at the three $H$ in increasing order.
$$
\begin{aligned}
 D_1&=(J+\beta+1)(J+2\beta),&
 D_2&=(Y+2\beta)(Y+\beta(\beta+1)),\\
 M_1&=(H+\beta)(H+\beta+1)(H+\beta+2),&
 M_2&=(H+2\beta+1)(H+2\beta)(Y+\beta(\beta+1)),\\
 N_1&=(\beta-1)(3J+4\beta+4),&
 N_2&=2(2\beta-1)(Y+\beta(\beta+1))-(\beta+1)(Y+2\beta),\\
 Z_*&=Y(Y+\beta(\beta+1)).
\end{aligned}
$$
Thus $D_i U_i=M_i$, $D_1R_1=N_1$, $2D_2R_2=N_2$. All products of columns below are entrywise. Write $[a,b,c]$ for the determinant with those columns and set
$$
\begin{aligned}
 \Delta_1&=[D_1,-JD_1,-M_1],&
 \Delta_2&=[D_2,-YD_2,Z_*],\\
 E_1&=[-N_1,-JD_1,-M_1],&
 E_2&=[-N_2,-YD_2,Z_*],\\
 E_L&=[D_1,-JD_1,-N_1],&
 E_M&=[M_2,-YD_2,Z_*].
\end{aligned}
$$
With $P_*=\beta(6+s)$ and $T_*=4\beta(3+s)$, clearing denominators in (10) and applying Cramer's rule gives
$$
 a_*=\frac{P_* E_1}{\Delta_1},\qquad
 L=\frac{P_* E_L}{\Delta_1},\qquad
 b_*=\frac{T_* E_2+L E_M}{2\Delta_2}.
$$
Thus (11) would force the polynomial
$$
\begin{aligned}
 \mathcal P(s)={}&(\beta+2)(T_* E_2\Delta_1+P_* E_L E_M)
                 -2(2\beta+1)P_* E_1\Delta_2\\
                &-12(\beta-1)(2\beta-2-s)\Delta_1\Delta_2
\end{aligned}                                                       \tag{12}
$$
to vanish.

Use four nonnegative variables $t,x_1,x_2,x_3$ for this polynomial calculation only. Substitute
$$
 \beta=2+t,\quad H_1=5\beta+x_1,\quad
 H_2=H_1+5\beta+x_2,\quad H_3=H_2+5\beta+x_3.
$$
These ranges contain the required orders since the three distinct $m$ are positive multiples of five. In the ordinary monomial basis the [integer calculation](check_denominator_four.py) gives

| Polynomial | Total degree | Nonzero coefficients | Smallest nonzero coefficient |
|---|---:|---:|---:|
| $\Delta_1$ | 13 | 2064 | 1 |
| $\Delta_2$ | 13 | 1988 | 2 |
| $\mathcal P(0)$ | 29 | 31142 | 36 |
| $[s^1]\mathcal P$ | 29 | 31142 | 6 |

All four constant coefficients are positive as well. The script builds the three rows by the displayed formulas, expands the six determinants with integer coefficients and tests each coefficient of the four polynomials. No grid of values of the orders is used to infer the signs. Thus the two determinants are nonzero, justifying the divisions, and (12) is positive for every $s>0$ since it is affine in $s$. This contradiction excludes $Q=5$ and proves the theorem.

**What worked and what remains.** We used the equation at the fourth fractional power to express all three unknown higher-row coefficients in terms of the same scalar. The two lower powers then give two systems linked by one equation from the first row. Their incompatibility removes denominator five even though its fifth power is integral. At denominator four the fourth power itself is integral, and the physical-order theorem also permits a different relation between $H$ and $m$. Denominators two through four, integer leading powers, multiple remote zeros, and continuations that avoid this type of contact are still outside the exclusion.
