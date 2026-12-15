# Continuation at a specified wall point for two prescribed waves

Let $D$ be a bounded nonempty planar sound-soft obstacle with $C^2$ boundary and connected exterior $E$. Prescribe $k>0$ and two distinct incident directions, possibly opposite. In independent coordinates $z=x_1+i x_2$, $w=x_1-i x_2$, use the column $V$ of real and imaginary parts of the two total fields, complexified together. Thus $V_{zw}=-pV$ with $p=k^2/4$. Write $E^*=\{\bar z:z\in E\}$.

Consider a continued common zero curve in $E\times E^*$ approaching $(a,b)$, where $a\in\partial E$ and $b\in E^*$. One source of such curves is the complexification of an analytic arc of a proposed rival wall, lying in $E$ and exposed to the unbounded common exterior. If the two full patterns agree, Rellich uniqueness and the boundary condition give the required identities. We work on the arriving determination. Locally it suffices to have joint curve germs accumulating at $(a,b)$ on that determination.

The [earlier crossing theorem](../scratchpad2/unramified-wall-endpoint.md) gives continuation at nearby points of the wall. Here we give tests at the **original point**. One covers a simple remote zero even when the usual first derivative system is singular. Another allows an arbitrary multiple remote zero. All tests are for a fixed comparison, with no sequence of incident directions.

## 1. Quantities at the point and results

Use a path in the second variable from the physical value $\bar a$ to the selected lift of $b$, just inside the fluid except at its start. The freedom to wind in this variable realizes any required changes of determination, as in [Section 1 of the wall theorem](../scratchpad2/finite-wall-free-characteristic.md). Use $f(y)=V(a,y)$ along this path and $I$ for integration from $\bar a$ along it. Form the function of two trial variables
$$
 U_0(x,y)=\sum_{j\ge0}\frac{(-p)^j(x-a)^j}{j!}\,(I^j f)(y).
                                                                    \tag{1}
$$
It is holomorphic on a full bidisk about $(a,b)$, even though $a$ is on the wall. Indeed the integrals use only the fixed first coordinate, the path has bounded length and its endpoint is free. Define
$$
 \begin{aligned}
 C&=(U_0)_x(a,b)=-p\int_{\bar a}^b f(y)\,dy,\qquad
 R=(U_0)_y(a,b)=V_w(a,b),\\
 M(\xi,\eta)&=\Re(C\xi+R\eta),\qquad
 L=\ker M,\qquad \pi=\text{orthogonal projection onto }(\operatorname{im} M)^\perp .
 \end{aligned}                                                     \tag{2}
$$
The map $M$ acts from $\mathbb C^2$ regarded as $\mathbb R^4$ into $\mathbb R^4$. Its image contains the real and imaginary parts of both columns. In particular $C=V_z(a,b)-V_z(a,\bar a)$, with the physical determination in the second term. All wall evaluations use one-sided limits.

**Theorem 1 (simple remote zero).** Suppose $R\ne0$. The curve is a graph $w=T(z)$ on a small fluid patch, $C^1$ up to the edge. Let $v$ be a real unit tangent to $(z,T(z))$ along the wall at $a$. Then $v\in L$, so $\operatorname{rank} M\le3$. On $L$ form the symmetric bilinear map
$$
 Q((\xi,\eta),(\xi',\eta'))=
       \pi\Re\big((U_0)_{xx}(a,b)\xi\xi'+(U_0)_{yy}(a,b)\eta\eta'\big).
                                                                    \tag{3}
$$
We have $Q(v,v)=0$. In either of the following cases the physical wall is real analytic at $a$ and $T$ extends holomorphically through $a$.

* $M$ has rank three.
* $M$ has rank two and $Q(v,u)\ne0$ for some $u\in L$.

In particular at rank two, two linearly independent scalar quadratic forms from (3) suffice. Indeed if $Q(v,\cdot)=0$ on the real plane $L$, both forms are multiples of the square of a single linear form. The tangent can be computed from $T'(a)$ using any nonzero entry of $R$ in $V_z(a,b)+R T'(a)=0$.

**Theorem 2 (multiple remote zero).** Suppose $R=0$ and $M$ has rank two. Write
$$
        f(b+t)=H t^m+O(t^{m+1}),\qquad m\ge2,\qquad H\ne0.       \tag{4}
$$
The order is finite by the incident growth ray with the first coordinate fixed, as in [Section 1 of the wall theorem](../scratchpad2/finite-wall-free-characteristic.md). Then every Taylor coefficient of degrees $m$ through $2m-1$ of $f(b+t)$ is a **complex multiple of $H$**. If
$$
                          \pi H\ne0                              \tag{5}
$$
with $\pi$ applied to real and imaginary parts separately, the arriving curve extends across the pair by a holomorphic graph $z=F(w)$ with $F(w)-a$ of order exactly $m$ at $b$. The conclusion holds on each arriving branch, with its own graph. The physical wall on either side of $a$ has a convergent parametrization of the form $\sum_{j\ge m}c_j s^j+a$ with $c_m\ne0$, $s\ge0$. This parametrization allows a vanishing parametrization derivative at zero. We do not infer regular real analyticity of the physical wall there.

The coefficient assertion alone holds already for one wave, or for two, if $V_z(a,b)\ne0$ in place of the rank assumption.

## 2. Evolution along the actual wall

For $z$ on the wall near $a$ define $U(x,y)$ by (1) with $a$ replaced by $z$, the base of the integral now $\bar z$, and the starting function now $V(z,y)$. Use the physical lift on the short wall segment to the old base and the original path beyond it. Integrals along the wall can be taken by limits from within the fluid. The one-sided $C^1$ regularity of $V$ and continuity of $V_{zw}$ up to the two edges follow from the logarithmic layer argument cited above. In particular the paths and their nearby versions have uniformly bounded lengths. We use $U$ in the supremum norm on one fixed closed bidisk about $(a,b)$, reducing the bidisk so all evaluations below stay in its interior.

Along a differentiable real wall parametrization put $q=V_z(z,\bar z)$ on the physical lift. The following identities are exact:
$$
 U_{xy}=-pU,\qquad U(z,y)=V(z,y),\qquad
 \dot U(x,y)=q\dot z\,J(x-z,y-\bar z),\quad
 J(s,t)=\sum_{j\ge0}\frac{(-pst)^j}{(j!)^2}.                      \tag{6}
$$
For the last identity, the derivative of the starting function is
$\dot z(q-p I V(z,\cdot))$ by the mixed equation, with $I$ now based at $\bar z$. Differentiating the lower limits in the iterates gives zero because all iterates, including the starting function, vanish there. The term with $-p I$ cancels the derivative of $(x-z)^j$ in the series, and $I^j1=(y-\bar z)^j/j!$. The length bounds justify termwise differentiation. This also proves differentiability in the indicated norm.

Whenever $w$ varies with $z$ on the wall and $V(z,w)=0$, write $C_*=U_x(z,w)$, $R_*=U_y(z,w)$ and $M_*(\xi,\eta)=\Re(C_*\xi+R_*\eta)$. Then
$$
 \begin{aligned}
          M_*(\dot z,\dot w)&=0,\\
          \dot U(x,y)&=-(C_*\dot z+R_*\dot w)J(x-z,y-\bar z).
 \end{aligned}                                                     \tag{7}
$$
Indeed $J(0,w-\bar z)=1$ in the differentiated zero identity, and $q\dot z$ is purely imaginary since the physical column is real and zero along the wall. In particular, with the full state $S=(z,w,U)$ and coordinate pair $X=(z,w)$ the second equation gives
$$
           \dot S=B(S)\dot X,\qquad
 B(S)(\xi,\eta)=\big(\xi,\eta,-(C_*\xi+R_*\eta)J(x-z,y-\bar z)\big).
                                                                    \tag{8}
$$
Here $B$ and $M_*$ are real analytic functions of the state in a neighborhood of $S_0=(a,b,U_0)$. Evaluation and its derivatives are analytic by Cauchy estimates in the interior of the bidisk. Complexification of these real maps can equivalently be done by adjoining independent conjugate variables and the conjugate function on the reflected bidisk.

Differentiating the evaluated columns along (8) where $U(z,w)=0$ gives
$$
 \dot C_*= U_{xx}(z,w)\dot z+p(w-\bar z)(C_*\dot z+R_*\dot w),
 \qquad
 \dot R_*= U_{yy}(z,w)\dot w .                                    \tag{9}
$$
Here $U_{xy}(z,w)=0$ and $J_t(0,w-\bar z)=0$. Consequently the differential of the matrix as a function of the full state satisfies
$$
           \pi\, D M_*(S_0)[B(S_0)v]u=Q(v,u) .                    \tag{10}
$$
The extra term from (9) has real part in the image of $M$ after any complex scalar multiplication. The formulas (6)–(10) use real quadratures even for an opposite pair of waves.

## 3. Simple remote zero

A scalar row with nonzero $w$ derivative has a unique simple root near $b$ for all nearby fluid $z$, continuous with its first derivatives up to the edge. This follows, for example, by isolating the root on a small circle and using the integral of $wV_{j,w}/V_j$ divided by $2\pi i$. Joint germs give the remaining identities throughout the connected graph by analyticity. Thus (7) holds on the wall with $w=T(z)$. Parametrize by $t=v^t(X-X_0)$, with $X_0=(a,b)$ and transpose in real coordinates. Then $X'(0)=v$ and $Mv=0$. Also
$$
   \pi\frac{M_*(S(t))-M}{t}X'(t)=0 .
$$
Taking the limit and using (10) proves $Q(v,v)=0$ without a second derivative of the wall lift.

At rank three solve three independent rows of (7) and $v^t X'=1$ for $X'$. Together with (8) this is an ordinary analytic differential equation for $S$ with nonsingular coefficients at the initial point. Its solution is real analytic by local Picard iteration in a complex disk and uniqueness on the real interval.

At rank two choose a unit $u\in L$ perpendicular to $v$ and a real functional $\ell$ killing the image of $M$ such that $\ell Q(v,u)\ne0$. Write $B_0=B(S_0)$ and
$$
                   S=S_0+t(B_0 v+Y),\qquad Y(0)=0 .
$$
The actual $Y$ is continuous at zero. Use the following four linear equations for $X'$.

* Two rows of $M_*(S)X'=0$ independent at zero.
* $v^tX'=1$.
* $\ell(M_*(S)-M) X'/t=0$.

After substitution for $S$ the last row extends analytically in $(t,Y)$, since its numerator has a factor $t$. At $(0,0)$ it takes $u$ to $\ell Q(v,u)$ and $v$ to zero. Thus the solution $X'=G(t,Y)$ is analytic near $(0,0)$ with $G(0,0)=v$. Differentiating the four equations there in a direction $W$ of the state space gives
$$
 D_YG(0,0)W=-u\,\frac{\ell D M_*(S_0)[W]v}{\ell Q(v,u)} .
$$
Let $T_0 W$ be $B_0 u$ times the displayed fraction without its minus sign. Then $T_0^2=T_0$ by (10) and the symmetry of $Q$. Equation (8) becomes
$$
       tY'=-(1+T_0)Y+N(t,Y),\qquad
       N(0,0)=0,\qquad D_Y N(0,0)=0,                              \tag{11}
$$
where $1$ denotes the identity operator and $N$ is analytic. In particular both linear rates have the sign that excludes a bounded arbitrary constant of integration.

For clarity, splitting by this projection and integrating the two scalar factors in (11) gives
$$
                Y(t)=\int_0^1(1-T_0+sT_0)N(st,Y(st))\,ds .
$$
Every solution continuous at zero with $Y(0)=0$ satisfies the formula, on either side of zero. On a small ball of continuous functions on a small interval the right hand side is a contraction, since $D_Y N(0,0)=0$, and it maps the ball into itself by $N(0,0)=0$. The same construction on a complex disk gives a holomorphic solution of the complexified equations. Uniqueness identifies the real solution with its restriction, proving analyticity. We will also use this argument for $tY'=-mY+N(t,Y)$ with $m\ge1$, where the integral weight is $s^{m-1}$.

In both cases $z(t)$ is regular since the lift is a graph over a regular wall. Its complexified inverse expresses $w(t)$ as a holomorphic function of $z$ through $a$. It agrees with $T$ along an open boundary interval, hence on the fluid side by one-sided uniqueness. This proves Theorem 1.

## 4. Multiple remote zero

Let $D_1=V_z(a,b)$ on the arriving determination. If $\tau$ is a unit physical tangent at $a$, then
$$
                  \Re(D_1\tau)=\Re(C\tau)\ne0 .                  \tag{12}
$$
Indeed the difference is $q\tau$ on the physical lift, purely imaginary. Since $R=0$ and $M$ has rank two, $\xi\mapsto\Re(C\xi)$ is injective. Thus $D_1\ne0$.

For $z$ up to the wall and $t$ small, the mixed equation gives
$$
 \begin{aligned}
 V(z,b+t)={}&D_1(z-a)+f(b+t)\\
 &+O\big(|z-a|^{1+\alpha}
          +|z-a|\,|t|(|z-a|+|t|^m)\big),\qquad 0<\alpha<1.       \tag{13}
 \end{aligned}
$$
Here the $C^{1,\alpha}$ estimate for $V(z,b)$ follows from the layer estimate in [the simple-zero argument](finite-partners-at-a-simple-remote-zero.md), Section 1. Any exponent below one is available by first choosing a slightly larger exponent below one for the physical conormal on the $C^2$ wall. For the mixed error, integrate $-pV$ over a path of length $O(|z-a|)$ from $a$ to $z$ in the closed patch and the straight segment from $b$ to $b+t$. On their product, $V=O(|z-a|+|t|^m)$ by a bounded first derivative and (4).

Along arriving zeros (13) implies $|t|^m\asymp |z-a|$ by absorption, and then $D_1$ and $H$ are proportional by taking a subsequential limit after division by $z-a$. Apply any complex linear functional killing $H$ to (13). Every surviving Taylor coefficient of $f$ of degree $j<2m$ would contradict the estimate, taking the first such coefficient and choosing $\alpha$ with $m(1+\alpha)>j$. This proves the coefficient assertion. After (12) the argument used only $D_1\ne0$, the multiple root and the joint zero sequence, so it applies with one wave as well.

We detail the branches available on the physical edge. Choose a real coordinate row with nonzero coefficient in $H$, hence also in $D_1$. The row has exactly $m$ roots near $b$ for every sufficiently close fluid $z$ including the edge, by the argument principle on a fixed isolating circle. Write $D_1=-cH$, $c\ne0$. By (13), the roots are
$$
                      t\sim \zeta(c(z-a))^{1/m},\qquad \zeta^m=1.  \tag{14}
$$
To see the separation, take a single branch of the power in the small one-sided punctured patch. After division by $z-a$ the scaled scalar equation converges to a polynomial with $m$ simple roots, uniformly on bounded sets of the scaled variable. Each root therefore has one nearby root, also simple, which labels the branches continuously. In the fluid the labels give holomorphic graphs, $C^1$ up to each edge segment away from $a$. Any label carrying a joint germ satisfies all zero identities throughout the graph. These are the branches considered below.

Parametrize one side of the physical wall by $z=a+\tau r+O(r^2)$, $r\ge0$, with derivative $\tau+O(r)$, where the sign of $\tau$ is chosen for that side. On the selected branch, $w-b=\lambda r^{1/m}+o(r^{1/m})$ with $\lambda^m=c\tau$. Its derivative in $r$ is asymptotic to $(\lambda/m)r^{1/m-1}$. Indeed differentiate the scalar row. Its $z$ derivative tends to the corresponding entry of $D_1$, and its $w$ derivative is the corresponding entry of $mH(w-b)^{m-1}+o(|w-b|^{m-1})$ by integration of the mixed equation in $z$. Put $v=\lambda/|\lambda|$ and use the new real parameter $s=\Re(\bar v(w-b))$. It is strictly increasing for small $r>0$. We obtain
$$
       w-b=sv+o(s),\quad w'=v+o(1),\qquad
       z-a=s^m Z_0+o(s^m),\quad z'=m s^{m-1}Z_0+o(s^{m-1}),       \tag{15}
$$
where primes now mean $s$ derivatives and $Z_0=\tau/|\lambda|^m\ne0$.

Suppose (5) holds. Write
$$
     z=a+s^m Z,\quad U=U_0+s^m W,\quad w=b+s v(1+i h)
$$
with $h$ real. These new variables are continuous at zero with $Z(0)=Z_0$, $h(0)=0$, and $W(0)=W_0$ for some $W_0$ by (6), (15) and continuity of $q$. In these variables $C_*$ is analytic and so is
$$
                  R_*/s^{m-1}=\mathcal H(s,Z,W,h).
$$
Indeed the $s^m$ variation in $U,z$ contributes only $O(s^m)$ to $R_*$ before division, and (4) gives
$$
             \mathcal H(0,Z,W,h)=mH v^{m-1}(1+i h)^{m-1}.       \tag{16}
$$
Put $D=z'/s^{m-1}$ and $w'=v(1+iG)$ with $G$ real. The first equation of (7) gives
$$
               \Re\big(C_*D+\mathcal H v(1+iG)\big)=0.           \tag{17}
$$
In the limit $D=mZ_0$, $G=0$. Projecting the limit shows $\pi\Re(Hv^m)=0$. Since $\pi H\ne0$, we have $\pi\Re(iHv^m)\ne0$. Thus two independent rows on $D$ at zero together with one real functional killing the image of $M$ and nonzero on $\Re(iHv^m)$ solve (17) for $D,G$ analytically. We only need these three equations, which the actual solution satisfies.

At $s=0$ these functions are independent of $Z,W$. Their derivatives in $h$ at the initial values are $D_h=0$, $G_h=-(m-1)$. In fact these values cancel the derivative of the full complex expression in (17) by (16), and the three selected real equations have an invertible matrix. From (7) the equations for the scaled unknowns are
$$
 \begin{aligned}
        sZ'&=D-m Z,\\
        sW'&=-\big(C_*D+\mathcal H v(1+iG)\big)J(x-z,y-\bar z)-mW,\\
        s h'&=G-h .
 \end{aligned}                                                     \tag{18}
$$
The right hand side vanishes at the initial values by (15) and (6)–(7), integrating $U'$ to obtain $W_0$. Its derivative in $(Z,W,h)$ there is exactly $-m$ times the identity. For the middle equation this uses cancellation **before** taking real parts, and the fact that the arguments of $J$ at $s=0$ are independent of these unknowns. After subtracting initial values the last version of (11) proves analyticity in $s$ through zero.

Finally $w'(0)=v\ne0$. Complexify and invert $w(s)$ to express $z=F(w)$ across $b$. By (15) its order relative to $a$ is $m$. The identity $F(w(z))=z$ on the one-sided boundary segment propagates to the fluid by one-sided uniqueness and then along the connected selected graph. The construction works from each side of the wall. This proves Theorem 2.

**Limit of the argument.** These tests restrict a curve from a single proposed rival, including a rival for two fixed opposite waves. At a simple zero the proof leaves lower rank and the rank-two case $Q(v,\cdot)=0$. At a multiple zero the continuation argument needs rank two and (5). Even analytic continuation at a particular contact is a local conclusion. It does not by itself exclude a matching obstacle.

The [symbolic checks](check_specified_wall_continuation.py) verify the kernel recursions and the two linearizations used in the proof.
