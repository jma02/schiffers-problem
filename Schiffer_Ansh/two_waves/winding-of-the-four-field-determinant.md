# A winding count from four real fields

Work in the plane at fixed $k>0$ with two distinct prescribed incident directions and sound-soft boundary conditions. Use the column
$$
              f=(\Re U_1,\Im U_1,\Re U_2,\Im U_2)^t
$$
of the two total fields. A change of real basis is allowed. These four entries are linearly independent on every nonempty fluid open set for any nonempty admissible obstacle, even at opposite incidence. Indeed a real relation continues to infinity. Its incident part must vanish identically by averaging the squared finite exponential sum over expanding disks. The remaining outgoing combination has zero real part, hence is both incoming and outgoing and vanishes. Any nonzero surviving incident combination would be a sum of two opposite planes vanishing on the whole boundary, impossible since its zero set is contained in parallel lines.

Consider any connected bounded open region $C$ of fluid on whose entire boundary $f=0$. This occurs for a region of disagreement between two distinct obstacles matching both patterns. In particular, if $A\cup K$ and $A\cup W$ match with $K\subset\operatorname{int}W$ and $A$ separated from $W$, use the total fields of $A\cup K$ in $\operatorname{int}W\setminus K$. The problem allows $K$ to be empty when $A$ is nonempty. For the boundary formula suppose $C$ has $h$ holes and its boundary consists of disjoint regular real analytic Jordan curves with $f$ analytic across them. This last hypothesis is automatic on any such curve in the open fluid.

Define
$$
 \begin{aligned}
   Q&=\det(f,f_x,f_y,f_{xx}-i f_{xy}),\\
   r&=\operatorname{rank}_{\mathbb R}(f,f_x,f_y).
 \end{aligned}                                                      \tag{1}
$$
The condition $r\le2$ means that at least two independent real linear combinations of the measured fields have both value and gradient zero at the point. On the boundary let $q=\partial_n f$ with $n$ pointing into $C$ and use arclength derivatives. Suppose
$$
                  \operatorname{rank}(q,q',q'')=3
                        \quad\text{everywhere on }\partial C.       \tag{2}
$$
Let $V$ be the total number of zeros, counted with order, of the real determinant
$$
                          \det(q,q',q'',q''')                       \tag{3}
$$
on all boundary curves. In (2)–(3) one may use any analytic regular parameter and multiply $q$ by any nonvanishing real analytic scalar. The ranks and orders are unchanged by the triangular derivative transformations.

**Theorem 1.** Under (2), $V$ is finite and $Q$ has no zeros in a sufficiently small *open interior* collar. The winding of $Q$ around zero on the boundary of the region left after removing that collar, oriented with the region on the left, is
$$
                           -2(1-h)-V/2 .                           \tag{4}
$$
On the open set $r=3$ every zero of $Q$ is isolated with positive index. Thus if $2(1-h)+V/2>0$, somewhere in $C$ we have $r\le2$. In particular this is necessary in **every simply connected** such chamber, and in every such annulus with any zero of (3).

More precisely, suppose every point of $C$ with $r\le2$ satisfies one of the following two conditions in positively oriented orthonormal coordinates at the point.

* $f\ne0$, $f_y$ is a multiple of $f$ and $\det(f,f_x,f_{xx},f_{xy})\ne0$.
* $f=0$ and $\det(f_x,f_y,f_{xx},f_{xy})\ne0$.

Let $n_1,n_2$ count these points respectively and let $p$ be the sum of the positive indices at the zeros with $r=3$. Then the counts are finite and
$$
                  n_1+2n_2=p+2(1-h)+V/2 .                        \tag{5}
$$
The extra assumptions in this paragraph are **not needed** for the existence assertion. They specify two local models for assigning negative indices.

**Theorem 2.** For two nonparallel directions there is also an exterior count. In the fluid outside $m$ disjoint closed Jordan solids, assume the analytic boundary hypotheses above, (2), and $f=0$ on all the rims. Suppose the fields there are the two planes plus outgoing waves. The total winding on the boundary of the fluid after removing interior collars and cutting off at a large circle is
$$
                              2m-V/2 .                             \tag{6}
$$
Under the two local models in Theorem 1 the count is $n_1+2n_2=p-2m+V/2$ in this exterior. The winding test on any compact smooth region of fluid with $Q\ne0$ on its boundary works even if the obstacle has only $C^2$ walls. Negative winding forces a point with $r\le2$ inside that region.

## 1. Interior signs

All functions in (1) are real analytic in the fluid. The determinant is not identically zero. To see this, first $r=3$ somewhere. On a disk with $f_1\ne0$, after a choice of coordinates in field space, put $b_j=f_j/f_1$. Each satisfies $\operatorname{div}(f_1^2\nabla b_j)=0$. If everywhere $r\le2$, the map of ratios has rank at most one. Choose a nonconstant ratio with nonzero gradient on a smaller disk. Every other ratio is locally a function of it, and substitution in the equation makes that function affine. This contradicts independence. If $Q$ vanished on a rank-three patch, all second derivatives of $f$ would be in the span of $f,f_x,f_y$ there, using $f_{yy}=-f_{xx}-k^2f$. The span would be a fixed three-plane by differentiating the three columns along paths, another contradiction.

Write $H=f_{xx}$, $G=f_{xy}$, $A=\det(f,f_x,f_y,H)$ and $B=\det(f,f_x,f_y,G)$, so $Q=A-iB$. On a rank-three neighborhood complete the first three columns by a constant vector to a frame. Differentiation gives
$$
  A_x+B_y=2\det(f,f_x,G,H),\qquad
  A_y-B_x=2\det(f,G,f_y,H).
$$
Each right side is a real analytic linear combination of $A,B$ by expansion in the frame. Hence $\partial_{\bar z}Q$ is a linear combination of $Q,\bar Q$ with locally bounded coefficients, where $z=x+iy$. At any zero the first nonzero homogeneous term of $Q$ is holomorphic, by comparing degrees. It is a multiple of a positive power of $z$ in centered coordinates, giving the positive index.

For the first local model put $D=\det(f,f_x,H,G)$ at the point. Differentiating the determinant at that point gives $Q=-D\bar z+O(|z|^2)$. For the second, subtract $x f_x+y f_y$ from the first column at nearby points, using centered coordinates. Its quadratic part is $-((x^2-y^2)H+2xyG)/2$ with values of the derivatives at the center. Thus
$$
             Q=\tfrac i2\det(f_x,f_y,H,G)\bar z^2+O(|z|^3).
$$
The indices are $-1$ and $-2$, respectively. Under a positive orthonormal change of coordinates $Q$ only acquires a constant of modulus one, as also follows from (7) below.

## 2. At a wall, including zeros of (3) of any order

Use a conformal chart $z=\phi(s+it)$ taking $t>0$ to the fluid side and $t=0$ along the positively oriented wall. Such a chart is the holomorphic extension of a regular analytic parametrization, with the correct orientation. Denote the pullback of $f$ by $F$. The trace-free second derivative in (1) gives
$$
 Q_F=\det(F,F_s,F_t,(F_{ss}-F_{tt})/2-i F_{st})
                =|\phi'|^2(\phi')^2 Q(\phi).                      \tag{7}
$$
Indeed the last column is twice the second derivative in $s+it$, and the term from $\phi''$ is in the span of the first derivatives. By the equation $F_{ss}+F_{tt}=-P F$ with $P=k^2|\phi'|^2$, the last column may equally be $F_{ss}-iF_{st}$.

Write $F=t g$ and $q_0(s)=g(s,0)$. Here $q_0$ is $q$ times a nonvanishing factor. Then
$$
    g_{ss}+g_{tt}+(2/t)g_t+P g=0,\qquad
    g_t(s,0)=0,\qquad
    g_{tt}(s,0)=-(q_0''+P(s,0)q_0)/3 .                            \tag{8}
$$
Set $H=g_{ss}$, $G=g_{st}$ in this section and write
$$
    A=\det(g,g_s,g_t,H),\qquad B=\det(g,g_s,g_t,G).
$$
Elementary column operations give $Q_F=t^4(A-iB)$. The function $A$ is $O(t^3)$, since $g_t/t$ at zero is given by (8) and the term of order $t$ in $g_t/t$ is proportional to $q_0$ by the next coefficient of (8). Also $G=O(t)$. Thus
$$
     U=A/t^2,\qquad R=B/t^2
$$
are real analytic, with
$$
    U(s,0)=0,\qquad R(s,0)=\tfrac19\det(q_0,q_0',q_0'',q_0'''),
                 \qquad i Q_F=t^6(R+iU).                         \tag{9}
$$
The determinant in (9) cannot vanish identically on an arc. The four real analytic functions forming $q_0$ are linearly independent there by zero Cauchy data and continuation for any proposed relation. Independent analytic functions have a nonzero Wronskian as a function, as is seen by choosing a basis with distinct Taylor orders and taking the leading Vandermonde determinant. This proves finiteness of $V$ on the compact rims.

We derive the first order equations governing the zeros of (9). Direct differentiation of $A,B$ and (8) gives
$$
 \begin{aligned}
   A_s+B_t&=2\det(g,g_s,G,H)-4 B/t,\\
   A_t-B_s&=2\det(g,G,g_t,H)-2 A/t .
 \end{aligned}                                                     \tag{10}
$$
The terms with derivatives of $P$ disappear because they repeat a column. Under (2) the vectors $g,g_s,g_t/t$ extend to a rank-three frame at $t=0$ by (8). Complete them locally by a fixed fourth column. If expressed instead in the frame $g,g_s,g_t$ and that fourth column for $t>0$, the $g_t$ coefficient of $H$ is $-3/t+O(1)$ and that of $G$ is $O(1)$. The bounded remainders are analytic through zero. The $g_s$ coefficients are analytic as well. Expanding (10) in the frame and dividing by $t^2$ therefore gives
$$
     U_s+R_t=a_1 U+b_1 R,\qquad
     U_t-R_s=-4U/t+a_2 U+b_2 R                                   \tag{11}
$$
with real analytic coefficients. In the first equation the $6B/t$ from the determinant cancels the $-4B/t$ and the $2B/t$ from differentiating $t^2$.

Center the coordinates at a zero of order $l$ of (3). Let $(R_j,U_j)$ be the first nonzero homogeneous pair in the Taylor expansions of $(R,U)$, of degree $j$. The leading equations are
$$
    (U_j)_s=-(R_j)_t,\qquad (U_j)_t+4U_j/t=(R_j)_s .
$$
Here $U_j(s,0)=0$. It follows that
$$
         (R_j)_{ss}+(R_j)_{tt}+(4/t)(R_j)_t=0 .                    \tag{12}
$$
The polynomial $R_j$ is even in $t$ and determined by its $s^j$ coefficient. Indeed the coefficient of $s^{j-1}t$ is zero, and consecutive coefficients two steps apart satisfy
$$
         c_{r+2}=-\frac{(j-r)(j-r-1)}{(r+2)(r+5)}c_r
          \quad\text{for }R_j=\sum_r c_r s^{j-r}t^r .
$$
If $R_j=0$ the two equations force $U_j=0$ too. Thus $j=l$ by (9).

On the upper unit semicircle put $b(\theta)=R_l(\cos\theta,\sin\theta)$. Homogeneity and the leading equations give
$$
     b''+4\cot\theta\, b'+l(l+4)b=0,\qquad
              U_l(\cos\theta,\sin\theta)=-b'(\theta)/(l+4).        \tag{13}
$$
For detail, $b$ is a polynomial of degree $l$ in $\cos\theta$. The equation in $v=\cos\theta$ is $(1-v^2)b_{vv}-5v b_v+l(l+4)b=0$, so a nonzero polynomial solution cannot have smaller degree. Applying the construction (12) at each degree $0,\ldots,l-1$ gives a basis of the lower degree polynomials. By multiplying (13) by $\sin^4\theta$ and integrating by parts, $b$ is orthogonal to that basis with weight $\sin^4\theta$. It must have $l$ distinct simple roots in $(0,\pi)$, since otherwise the product of the factors in $\cos\theta$ at its sign changes would contradict orthogonality.

The complex function $b-i b'/(l+4)$ never vanishes and its argument increases by $l\pi$ from $0$ to $\pi$ in total. Indeed after a sign choice $b(0)>0$, it crosses the imaginary axis alternating above and below zero, starting above, and the intervening arcs lie in alternating open half-planes. It ends on the real axis. In particular the leading pair is nonzero on the closed upper unit semicircle. The analytic remainder is uniformly smaller on sufficiently small semicircles, so (9) has no further zeros there or between them. A detour inside the region from the negative to the positive real axis goes from $\theta=\pi$ to $0$ and contributes $-l\pi$ in the limit.

## 3. Adding the contributions

The local estimates and compactness give the open zero-free collar. In the limit along the wall away from the zeros of (3), (7) and (9) give a constant phase up to sign, multiplied by the inverse square of the unit tangent. At the finitely many zeros use the semicircle detours just computed. Formally one first takes curves tending to the boundary away from fixed small detours, using continuous convergence of the normalized determinants there. Then shrink the detours. All contours in a sufficiently thin collar with the same orientation and homotopy have the same winding. The total turning of the tangent on $\partial C$ is $2\pi(1-h)$. The inverse square therefore contributes $-2(1-h)$ turns, and the detours give $-V/2$. This proves (4).

The sum of local indices equals the boundary winding when all zeros are isolated, by deleting small disks around them. In the absence of points with $r\le2$ all indices are positive and the zeros are finite by compactness and the collar. The same finiteness holds under the two local models. Section 1 proves the asserted implication and (5).

For (6) each rim contributes $+2$ turns from its clockwise tangent. At infinity use the complex basis given by the two waves and their conjugates. Through order two, the scattered terms tend uniformly to zero by the exterior Green representation. The determinant for the incident terms is a nonzero constant. Indeed after extracting their exponentials, of product one, the four rows are proportional by column scalings to
$$
          (1,d_x,d_y,d_x(d_x-i d_y)),\qquad
                 d\in\{d_1,-d_1,d_2,-d_2\}.
$$
The differences of the opposite rows are independent by nonparallelism. The sums are independent because $2d_x(d_x-i d_y)=1+(d_x-i d_y)^2$ distinguishes the two unoriented axes. Thus the large outer circle contributes zero turns. The compact-region assertion is just Section 1 and addition of indices. $\square$

**What worked.** Four independent real fields give a complex determinant whose zeros have positive index wherever the first three columns have rank three. Its argument on a zero wall is governed by the tangent and the ordinary Wronskian of the four normal derivatives. The singular coefficient $4/t$ in (11) fixes the sign of each detour.

**What did not suffice.** A negative winding forces a loss of rank but does not by itself rule it out. Formula (4) allows a regular annulus with $V=0$ and no interior zeros of $Q$. At a point where (2) fails the frame argument in (11) need not apply. Opposite incidences give no nonzero constant at infinity by this calculation. The [checks](check_four_field_winding.py) verify the derivative identities, interior signs and representative boundary counts.
