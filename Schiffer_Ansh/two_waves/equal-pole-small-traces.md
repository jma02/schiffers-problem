# Small traces across a curve with two simple poles

This improves the growth conclusion needed in continuing a rational exterior map that has a simple pole at zero as well as at infinity. We use the [equal-order Laplace calculation](../scratchpad2/equal-track-laplace-test.md). Continuation of a transform off zero alone does not give the growth bound needed here. The point is to control that transform as it approaches zero.

**Proposition.** Let $\lambda>0$, $c\ne0$ and let $\delta$ be holomorphic near zero. Suppose $U_{ZY}=-\lambda U$ and
$$
                 U(cY+\delta(1/Y),Y)=0                                   \tag{1}
$$
for all sufficiently large $Y$ on the relevant lifts. Assume $U$ is entire in $Z$, holomorphic for $Y$ on the logarithmic cover of an exterior disk, and that at some fixed $Y$ its horizontal trace satisfies
$$
                         |U(Z,Y)|\le M e^{C\sqrt{1+|Z|}} .                  \tag{2}
$$
Here the constant $M$ can depend on the determination. Then on each fixed compact $Z$ disk and bounded interval of lifted angles of $Y$,
$$
                       |U(Z,Y)|\le C_1 M e^{C_1\sqrt{|Y|}} .                \tag{3}
$$
The constant can be fixed for fixed access, starting point, disk, angular interval and constants in (1)–(2). In particular an initial factor $\exp(C\ell)$ for a compact access of length $\ell$ can be retained as a multiplicative factor if the final access is fixed.

**Application.** For a rational exterior parametrization $f(w)$ with simple poles at infinity and zero, other poles at arbitrary distinct nonzero points of the open unit disk with arbitrary orders, take $X=A(t)=f(1/t)-f(1)$, $Y=B(u)=\overline{f(\bar u)-f(1)}$. At $u=\infty$ the vertical characteristic trace on **every** determination is its incident exponential plus a trace of size (3). The analogous conclusion holds at $t=0$ horizontally. Indeed the [decomposition of a returning trace, equation (1)](../scratchpad2/rational-centered-continuation.md) gives the direct incident trace plus a small trace, a small entire error and a solution of the present form. The diagonal is $X=cY+\delta(1/Y)$ at infinity by the two simple poles, and the last solution is entire in $X$. For the assertion at $t=0$ exchange coordinates. The compact generator bounds in [Section 1 here](rational-exterior-degree-two.md) involve only compact paths. Thus the constants in the application for an arbitrary prefix of length $\ell$ followed by a fixed terminal ray cost at most $C e^{C\ell}$, including turns made at cutoff circles. The result also controls the change between determinations at the corresponding reflected end after subtracting the direct reflected trace.

## 1. An integral identity for the inverse change of variables

Use $[g]$ for the coefficient of $y^{-1}$ at infinity in a Laurent expansion, equivalently $\oint g(y)\,dy/(2\pi i)$ on a large counterclockwise circle. Let $\phi(y)=y+O(1/y)$ be holomorphic at infinity in this sense, with local inverse $\psi$. Let $b(y,v)=1+O(1/y)$ be holomorphic there, for $v$ along a finite path. For any starting point $s_*$ on the path define
$$
\begin{aligned}
 K_{\phi,b}(s,v)&=[e^{v\phi(y)-sy}b(y,v)],\\
 (\mathcal T_{\phi,b}F)(s)&=F(s)-\int_{s_*}^s K_{\phi,b}(s,v)F(v)\,dv .
\end{aligned}
$$
Paths to intermediate arguments are the corresponding initial segments. We have the exact identity
$$
       \mathcal T_{\psi,1}\mathcal T_{\phi,b}
                    =\mathcal T_{\mathrm{id},\,b(\psi(\cdot),v)} .          \tag{4}
$$

To check this, use variable $y$ on a large circle for the outer kernel and $x$ on a smaller large circle for the inner one, so $|\psi(y)|>|x|$. In the product of the two integral operators the kernel is the double coefficient integral of
$$
       e^{v\phi(x)-sy}b(x,v)
          \frac{e^{s(\psi(y)-x)}-e^{v(\psi(y)-x)}}{\psi(y)-x}.
$$
This follows by integrating the intermediate variable from $v$ to $s$. In the first term the $y$ coefficient of $e^{s(\psi(y)-y)}/(\psi(y)-x)$ is one. Its contribution is $K_{\phi,b}(s,v)$. In the second term enlarge the $x$ circle past $\psi(y)$. The enlarged integral of $e^{v(\phi(x)-x)}b(x,v)/(\psi(y)-x)$ gives $-1$ by expansion at infinity. The integral on the smaller circle equals this plus $e^{v(y-\psi(y))}b(\psi(y),v)$ by the residue. With the minus sign this gives $K_{\psi,1}(s,v)-K_{\mathrm{id},\,b(\psi(\cdot),v)}(s,v)$. Expanding the left side now gives (4).

## 2. Bounding the transform near zero

By linearity take $M=1$. On fixed compact accesses one can move the initial horizontal edge in (2) with a change of constants, using
$$
         (U_Z)_Y=-\lambda\int_{cY+\delta(1/Y)}^Z U_Z(w,Y)\,dw .
$$
The ordered integrations along the moving center and a final segment in $Z$ cost $(C(1+|Z|))^j/(j!)^2$ at step $j$, and the initial derivative satisfies the square root bound by Cauchy. On a ray to $Y$ the lengths are both $O(1+|Y|)$ for a compact final $Z$ disk. This gives an initial bound $\exp(C(1+|Y|))$ on each bounded sector. These are the [ordered primitive estimates](rational-exterior-degree-two.md) with the two indicated lengths.

It suffices first to work in the positive real $Y$ direction. Choose $Y_0$ sufficiently large, $Z_0=cY_0+\delta(0)$, and write
$$
 G(z,y)=U(Z_0+z,Y_0+y),\quad u(z)=G(z,0),\quad
 h(y)=G(0,y),\quad H(\zeta)=\int_0^\infty e^{-\zeta y}h(y)\,dy .
$$
By the [equal-order calculation, (3)–(6)](../scratchpad2/equal-track-laplace-test.md), with $a=-\lambda c$,
$$
      s=\zeta+a/\zeta,\qquad D=\zeta-a/\zeta,\qquad
      D\int_0^\infty e^{-sy}G(cy+w,y)\,dy
           =e^{-\lambda w/\zeta}\zeta H(\zeta)+Q(\zeta,w),                  \tag{5}
$$
initially for large positive $\zeta$, where
$$
 Q(\zeta,w)=\int_0^w e^{-\lambda(w-t)/\zeta}u'(t)\,dt+
                     \int_0^\infty e^{-\zeta t}c\,u'(w+ct)\,dt .
$$
The transform $H$ continues holomorphically along every path avoiding zero. Recall that this uses continuation in $\zeta$ with $ds/D=d\zeta/\zeta$, so no branch points of the inverse of $s$ interfere along the access. Uniform bounds for $H$ on fixed compact lifted paths follow from the normally convergent integral equation (5)–(6) of that calculation with its bounded initial data. In $Q$ rotate the second integral to the ray of angle $-\arg\zeta$, which is permitted by the entire square root estimate on $u'$. On bounded $w$ disks, for $0<|\zeta|\le1$ this gives
$$
                         |Q(\zeta,w)|\le C e^{C/|\zeta|},                  \tag{6}
$$
by bounding $C\sqrt{|t|}-|\zeta||t|$ by $C'/|\zeta|-|\zeta||t|/2$.

We claim for the continuation on a bounded interval of arguments that
$$
                        |H(\zeta)|\le C e^{C/|\zeta|}
                            \qquad(0<|\zeta|\le1).                         \tag{7}
$$
Use the inverse $\zeta=\zeta(s)=a/s+O(s^{-3})$ for $|s|$ sufficiently large. Access this branch by a compact path avoiding $\zeta=0$. On its final part use a radial path in $s$ from $s_*$ on a sufficiently large fixed circle, with argument in a bounded lifted interval. All prior accesses may be taken in compact lifted sets, uniformly by using a fixed access then bounded turns on the starting circle.

Let $F(s)=\zeta(s)H(\zeta(s))/D(\zeta(s))$, and define
$$
   B(y)=\delta(1/(Y_0+y))-\delta(0),\qquad
   \phi(y)=y+B(y)/c,\qquad b(y,v)=e^{-\zeta(v) B(y)/c}.
$$
On the radial path the transformed diagonal identity is
$$
             \mathcal T_{\phi,b} F(s)=E(s),\qquad
                             |E(s)|\le C e^{C |s|}.                         \tag{8}
$$
We spell out the passage to (8). Expand the shifted diagonal in (5) at $w=\delta(\tau)-\delta(0)$ in powers of $\tau$. Set $\tau=1/(Y_0+y)$ in the untransformed identity, which gives zero by (1). For the term of degree $j\ge1$ the factor $(Y_0+y)^{-j}$ produces, after transformation, the initial polynomial times $e^{Y_0(s-s_0)}$ and the integral against
$$
             -e^{Y_0(s-v)}\frac{(v-s)^{j-1}}{(j-1)!}\,dv ,
$$
as in (5) of the equal-order proof. Here $s_0$ denotes its original starting point on the large-$\zeta$ branch. The sum of the initial terms has growth at most $C e^{C|s|}$ since the bounds there are a geometric series in $1/(\rho Y_0)<1$ times exponentials of $C|s-s_0|$, with $\rho$ a fixed coefficient radius. The part of the integrals on the compact access costs at most $C e^{C |s|}$ by the same factorials and $dv/D=d\zeta/\zeta$. This includes any points where $D=0$ on the initial path.

For the final radial part, summing the coefficients multiplying $F(v)$ gives, including the minus sign outside the kernel,
$$
 -[e^{(v-s)y} e^{-\lambda B(y)/\zeta(v)}]=-K_{\phi,b}(s,v).
$$
Indeed $[e^{(v-s)y}(Y_0+y)^{-j}]=e^{Y_0(s-v)}(v-s)^{j-1}/(j-1)!$, the degree zero term in this coefficient integral vanishes, and $-\lambda/\zeta(v)=(v-\zeta(v))/c$. The unintegrated degree zero term gives $F(s)$ and a known term $Q(\zeta(s),0)/D$. All integrated $Q$ terms have the identical coefficient integral with $Q(\zeta(v),B(y))/D$ in place of the exponential. On a fixed sufficiently large circle in $y$ they cost at most $C e^{C(|s|+|v|)}$ by (6). Since $|v|\le|s|$ here, the remaining terms give the asserted estimate for $E$. This proves (8).

Now apply (4). The right side $\mathcal T_{\psi,1} E$ remains bounded by $C e^{C |s|}$ by using a fixed large coefficient circle, since this is only one integration. In the new kernel
$$
                 [e^{(v-s)y}b(\psi(y),v)]
$$
the factor $b(\psi(y),v)$ is uniformly bounded on that circle since $\zeta(v)=O(1/v)$. Therefore the kernel costs at most $C e^{C|s-v|}$, uniformly with no factor growing in $|v|$. Weight by $e^{-C'|s|}$, using $|s-v|=|s|-|v|$ along the radial path, then apply Gronwall to obtain $|F(s)|\le C e^{C|s|}$. As $D/\zeta=O(|s|^2)$ on this branch, (7) follows.

## 3. Inverting the transform

In the right half-plane and for sufficiently large $|\zeta|$ we have
$$
                       H(\zeta)-h(0)/\zeta=O(|\zeta|^{-2}).
$$
Indeed rotate the integration ray for $y$ to angle $-\arg\zeta$ within the closed right half-plane. On these rays $Y_0+y$ remains in the exterior disk and $h$ and its derivatives grow at most exponentially, by the initial bound and Cauchy on a slightly larger sector. The rotated Laplace integrals give the continuation by successive overlapping angular sectors at sufficiently large radius. Integration by parts twice gives the estimate uniformly.

Invert $H-h(0)/\zeta$ at positive $y$, first on a fixed line of absolute convergence, by Fourier inversion applied to $e^{-\sigma y}(h(y)-h(0))$ extended by zero to negative $y$. Move the line to $\Re\zeta=y^{-1/2}$ for $y$ large. The horizontal connecting integrals vanish by the last estimate. On the bounded portion (7) costs $C e^{C\sqrt y}$, and the tails are integrable with a uniform bound. The inversion exponential has modulus $e^{\sqrt y}$. This gives the square root bound on the positive ray at $Z_0$. Moving to any fixed compact $Z$ disk uses the rectangular characteristic formula with one length bounded and preserves that bound.

For an arbitrary direction rotate $Y=e^{i\theta}\widetilde Y$, $Z=e^{-i\theta}\widetilde Z$. The equation is unchanged, $c$ becomes $ce^{2i\theta}$, and the analytic correction is rotated as well. The coefficient radii, cutoff and compact estimates can be chosen uniformly on any bounded interval of lifted angles, by the ordered bounds at the beginning of Section 2 and compactness of the corresponding parameter and access ranges. This proves (3).

**What worked.** The inverse of $y\mapsto y+B(y)/c$ acts on the integral equation before applying Gronwall. The growing factor involving $v B(y)$ cancels exactly. The remaining kernel depends in its exponential bound on the length already traveled from $v$ to $s$.

**Where this stops.** This controls a solution with a small entire horizontal edge and comparable simple poles. The native incident exponential on a reflected edge is a separate term. A higher-order pole at zero produces unequal growth on the diagonal and needs a different calculation.

[Checks](check_reversal_kernel.py) test the sign of the composition, the shifted coefficient formula and the numerical cancellation for a nonlinear change and a nonconstant factor.
