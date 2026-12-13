# An inner natural boundary for the gap map, with no growth restriction

Let $\overline K\subset W$ be nested bounded planar Jordan domains. Allow common auxiliary obstacles $A$ at positive distance outside $\overline W$, including $A=\varnothing$. Assume $A\cup K$ and $A\cup W$ have $C^2$ boundaries and connected exteriors. Suppose $F$ maps $a<|t|<1$ conformally onto $W\setminus\overline K$, with $|t|=a$ corresponding to $\partial K$, and is holomorphic, regular and injective on a neighborhood of the closed annulus.

**Theorem.** Suppose $F$ extends holomorphically to

$$
                   \rho<|t|<R,\qquad 0<\rho<a<1,\qquad R>1/\rho .
\tag{1}
$$

If the complete sound-soft far fields agree for one prescribed incident plane wave, $F$ continues holomorphically across an open arc of $|t|=\rho$. Thus a natural boundary on that circle distinguishes the two obstacles for every positive wavenumber and every incident direction. In particular this applies to either of two waves chosen in advance. There is no bound on $F$ at $\rho$ and it can fold outside the initial neighborhood.

This removes the bounded-cone hypothesis from the [earlier inner-circle theorem](inner-natural-boundary-of-the-gap.md). Together with the [outer-circle result](outer-natural-boundary-of-the-gap.md), it treats a natural boundary at the nearer of two unequal logarithmic distances from the outer rim, when the annulus of extension contains the closed physical annulus in its interior. The case of equal distances has a [separate result with an inner bound](simultaneous-boundaries-of-the-gap.md).

We argue by contradiction. The main issues are that a projected integration path may cross itself, and that there may be no growth bound even on a small interval of angles. We first exclude a finite variation approach by comparing the two endpoints even when every polynomial moment cancels. An area estimate then produces inverse paths at **every sufficiently large scale**. Finally we subtract two integrals at one scale. All folds in the middle disappear in this subtraction.

## 1. The two moving zeros

Use the logarithmic coordinates and continuation in [Section 1 of the earlier inner-circle proof](inner-natural-boundary-of-the-gap.md), reversing the sign of its second variable. Write

$$
 L=-\log a,\quad B=-\log\rho,\quad p=k^2/4,\quad H(z)=F(e^z),
 \qquad Y(w)=\overline{H(-\bar w)} .
$$

Here $B>L$. The total field for $A\cup K$ vanishes on both walls, by exterior uniqueness and the common data. In independent coordinates $X=x_1+ix_2$ and $Y=x_1-ix_2$ the field satisfies $U_{XY}=-pU$. The pullback $V(z,w)=U(H(z),Y(w))$ continues to the product $|\Re z|,|\Re w|<B$ and

$$
 \begin{aligned}
 V_{zw}&=-p H'(z)Y'(w)V,\\
 V(z_1(w),w)&=V(z_2(w),w)=0,\qquad
 z_1(w)=w,\quad z_2(w)=w-2L
 \end{aligned}
\tag{2}
$$

where the arguments lie in these strips. These continuations use just the two wall identities and integration of the mixed equation on successive reflected strips. The use of (1) in the earlier proof, up through its Section 1, is independent of any growth assumption.

At an open interval of the line $\Re w=B$, the first-variable trace extends across the edge by a physical path. Indeed, in $1<|t|<1/\rho$ take the component of the inverse image of the exterior of $A\cup W$ next to the unit circle. Its image is nonempty, open and bounded by (1), so has a relative boundary point in this connected unbounded exterior. A preimage sequence must reach the outer edge, since the unit rim goes to $\partial W$ and an interior limit would lie in the component. A small disk at the limiting parameter maps inside the exterior, with its inner portion belonging to the component. Following a path in the component gives the asserted trace by the physical Green formula. The two-coordinate integral formula then extends $V$ in $z$ there for all $w$ in its strip.

Shrink to a short open interval $I$ on this line on which $H(z_1(w))\ne H(z_2(w))$ and both derivatives $H'(z_i(w))$ are nonzero. Equality on an interval would imply $F(t)=F(a^2t)$ on an annulus, forcing every nonconstant Laurent coefficient to vanish. Use a fixed closed rectangle in the extended $z$ domain containing both points and the segment between them in its interior for $w$ in a neighborhood of a shorter interval. All norms below are supremum norms on this rectangle unless specified otherwise. The space of continuous functions holomorphic inside it is complete.

On an inside patch in $w$ put $D(w,z)=V_z(z,w)$. Then

$$
 V(z,w)=\int_{z_1(w)}^z D(w,s)\,ds,\qquad
 D_w=-pY'J_wD,\qquad
 J_wh(z)=H'(z)\int_{z_1(w)}^z h(s)\,ds .
\tag{3}
$$

These operators are uniformly bounded and holomorphic in $w$ up to and across the edge. We assume from now on that $Y$ cannot continue through any point of $I$.

## 2. No approach with finite variation of the second coordinate

Suppose a path inside the patch tends to $w_*\in I$ with finite variation of $Y$. We only need locally piecewise smooth paths. Let $Y_*$ be its limit. By (3), $D$ has a norm limit $d$ on this path. Indeed the evolution and its inverse are bounded by exponentials of a constant times the variation, and are Cauchy on the tail. Also $d\ne0$ since zero data in (3) would give the zero field. Write $s_i=z_i(w_*)$, $Q_i=H(s_i)$ and $J_*=J_{w_*}$.

First consider the entire function

$$
              \Psi(y)=\int_{s_1}^{s_2}(e^{-pyJ_*}d)(z)\,dz .
\tag{4}
$$

If it is not identically zero, the argument of [Section 3 of the inner-circle proof](inner-natural-boundary-of-the-gap.md) gives continuation. More explicitly, set $G=e^{p(Y-Y_*)J_w}D$. Then

$$
 G'=\left.(\partial_w e^{pyJ_w})e^{-pyJ_w}G\right|_{y=Y-Y_*},\qquad
 \int_{z_1(w)}^{z_2(w)}(e^{-p(Y-Y_*)J_w}G)(z)\,dz=0.
$$

The partial derivative holds $y$ fixed. Along the path $G\to d$. Choose a circle about zero on which (4) is nonvanishing. Starting sufficiently late on the path, the derivative bound for $G$ while $Y-Y_*$ stays inside that circle prevents $G$ leaving a small neighborhood of $d$ on short straight segments. The integral equation therefore forbids exit from the circle. This bounds $Y$ in a small inside half-disk. The argument only needs convergence along the original path. The bounded derivative gives continuous boundary values of $G$, and each connected cluster set of $Y$ lies among finitely many roots, giving continuous values of $Y$ too. At a point of least root multiplicity on the edge, differentiate the integral in the independent variable $y$ one fewer time than this multiplicity. The resulting equation still vanishes on the edge, hence inside by reflection. It solves for $Y$ holomorphically in $w,G$ by the implicit function theorem. The regular differential equation for $G$ continues the solution through that point, a contradiction.

**The case of total cancellation.** Assume $\Psi\equiv0$. Write $x=w-w_*$, $y=Y-Y_*$ and

$$
 D^0(y)=e^{-pyJ_*}d,\qquad V^0(y,z)=\int_{s_1}^z D^0(y,r)\,dr .
$$

Both fixed endpoint values of $V^0$ vanish identically. Also

$$
 \int_{s_1}^{s_2}H'(z)V^0(y,z)\,dz=0
\tag{5}
$$

by differentiating (4). At each $s_i$ the function $V^0(0,z)$ has finite positive order $n_i$ and leading coefficient $b_i\ne0$. Since $\partial_yD^0=-pH' V^0$, all the lower Taylor coefficients at $s_i$ stay zero and the leading one is constant. This follows successively in order of degree, starting with the fixed zero. Thus, uniformly for $|y|\le1$,

$$
 V^0(y,s_i+x)=b_i x^{n_i}+O(|x|^{n_i+1}).
\tag{6}
$$

Put $E=D-D^0(y)$ and $c=V(s_1,w)$. Equation (3) gives exactly

$$
 c=-V^0(y,s_1+x)-\int_{s_1}^{s_1+x}E(z)\,dz,\qquad
 E'=-py'(J_*E+H'c).
\tag{7}
$$

On a terminal subpath let $r$ be the maximum of $|x|$ and $\epsilon$ the remaining variation of $y$. Since $E\to0$, integration from the limit in (7) gives

$$
                  \sup\|E\|\le C\epsilon(r^{n_1}+\sup\|E\|).
$$

Choose a point attaining the maximum on each such tail. At these points, as $r\to0$, $\|E\|=o(r^{n_1})$. The second zero says

$$
 0=c+V^0(y,s_2+x)+\int_{s_1}^{s_2+x} E(z)\,dz .
$$

Using (6)–(7) at the maximum points shows $n_1=n_2=n$ and $b_1=b_2=b$. Indeed different orders would leave the smaller power uncancelled, and equal orders require equal coefficients.

We now obtain a regular continuation **on a circle of radius $r$**, without claiming regularity at its center. For independent $x,y,E$ define $D=D^0(y)+E$ and $V(z)=c+\int_{s_1}^z D$ with $c$ as in (7). Set

$$
 M=\int_{s_1+x}^{s_2+x}H'(z)V(z)\,dz,\qquad
 N_0=D(s_2+x)-D(s_1+x).
$$

On the actual solution, differentiation of the second zero using (3) gives $p y'M=N_0$. By (5)–(7), uniformly for small $x$, $|y|\le1$,

$$
 \begin{aligned}
 M&=-(Q_2-Q_1)b x^n+O(|x|^{n+1}+\|E\|),\\
 N_0&=O(|x|^n+\|E\|).
 \end{aligned}
\tag{8}
$$

Indeed the integrals of $H' V^0$ on the short end pieces cost $O(|x|^{n+1})$. The constant $c$ contributes $c(Q_2-Q_1+O(|x|))$. The order $n-1$ terms of the two derivatives cancel in $N_0$.

Choose a small fixed $\eta>0$. On $r/2<|x|<2r$, $|y|<1$, $\|E\|<\eta r^n$, (8) gives $|M|\ge c_0 r^n$ with $c_0>0$. Solve the holomorphic system

$$
                  y'=N_0/(p M),\qquad E'=-py'(J_*E+H'c).
\tag{9}
$$

Its derivatives are bounded respectively by $C$ and $Cr^n$ there. From a maximum point above, follow the circle $|x|=r$ within the original half-plane to its first intersection with the edge. This costs at most $\pi r$. The initial values are $o(1),o(r^n)$, so the bounds preclude exit from the state neighborhood. At a putative stop the bounds give a norm limit still in the neighborhood, and local Picard iteration continues the solution. By uniqueness it agrees with the original germs up to the edge, and continues across the reached edge point, again a contradiction. This proves the claim about finite variation.

## 3. Short inverse paths at every large scale

Fix $w_*\in I$ and a small inside rectangle $P$ abutting the edge, centered there in the tangential direction. Take a shorter interval of heights $\theta$ and horizontal segments from $w=c_*+i\theta$ to $B+i\theta$, starting away from the three interior sides of $P$. For $T>0$ let $S_T$ consist of the points along these segments up to variation $T$ of $Y$ from their start. Write $dA$ for plane area. We claim

$$
                 T^{-2}\int_{S_T}|Y'(w)|^2\,dA(w)\ \longrightarrow\ \infty .
\tag{10}
$$

On each segment the variation is infinite by Section 2. For any small fixed $h>0$ the variation up to $B-h$ is bounded uniformly, say by $C_h$, by compactness. The part inside the last width $h$ up to the cutoff has variation at least $T-C_h$ for large $T$. By Cauchy–Schwarz its integral of $|Y'|^2$ is at least $(T-C_h)^2/h$. Integrate in height and then let $h$ decrease. Each fixed $S_T$ stays away from the edge by compactness of the closed height interval and monotonicity of the variation in the horizontal coordinate.

Take finitely many fixed piecewise linear paths $\gamma$ starting at zero, of lengths at most $C_1$. For any large scale $M_0$ lift

$$
                         Y(w)+ M_0\gamma
\tag{11}
$$

from a variable start $w\in S_T$, stopping at the first exit from $P$ if necessary. The translations meeting any critical value can be discarded. Indeed the critical values form a countable set and each forbidden translation lies on a translated segment, of planar area zero. The same is true of the starts by local inversion away from critical points. Continue each lift maximally inside $P$. We allow partial lifts in the estimate below so we do not have to assume they all finish.

Here is the estimate including partial lifts. Parametrize $M_0\gamma$ by arclength $l$ and let $v_l(w)$ be the lifted point. For fixed $l$ the map $w\mapsto v_l(w)$ on starts surviving to that time is holomorphic and injective, by reversing the translated path. Its derivative is $Y'(w)/Y'(v_l(w))$. The speed in $l$ is $1/|Y'(v_l(w))|$. Thus if $\ell(w)$ is the lifted length up to completion or a stop, Cauchy–Schwarz and change of area give

$$
 \begin{aligned}
 \int_{S_T}\ell(w)^2 |Y'(w)|^2\,dA(w)
 &\le C_1 M_0\int_0^{C_1 M_0}
       \int_{\text{surviving starts}}
       \left|\frac{Y'(w)}{Y'(v_l(w))}\right|^2 dA(w)\,dl\\
 &\le C_1^2 M_0^2\,\operatorname{area}(P).
 \end{aligned}
\tag{12}
$$

The survival sets before stopping are open by continuation along compact paths. One can first integrate over partial lifts and pass to the limit. This proves in particular that infinite-length stops have zero weight. A finite-length premature stop at the edge would contradict Section 2, since (11) has finite variation for this individual lift.

Fix any large constant $C_2$ and use $T=M_0/C_2$. By (10)–(12), summed over the finite list, for every sufficiently large $M_0$ a common start has all lifted lengths as small as desired. Such lifts cannot exit via the three interior sides. First shrinking $P$ about $w_*$ and increasing $C_2$, and then taking $M_0$ sufficiently large at each stage, gives the following properties:

* The approach along the horizontal segment to the common start has bounded parameter length and variation $o(M_0)$ in $Y$.
* The lifts start there, stay within $o(1)$ of $w_*$ and have length $o(1)$ in $w$. Their images are exactly (11).
* The scale $M_0$ can be the same for any fixed finite set of edge points. At each stage take it larger than all the required thresholds. No distributional assumption on the size of $Y$ is needed.

## 4. Exponential integrals on a possibly folded path

Fix the vertical coordinate at $Y(w_b)$ with $w_b$ on the imaginary axis, and put $f(z)=V_z(z,w_b)$. Choose $w_b$ so the physical derivative $U_X(X,Y(w_b))$ changes by a nonzero entire function on going once around all components of $A\cup K$. This follows from the [Green formula calculation](two-zeros-at-an-essential-end.md), Section 1. To recall it, use the physical boundary sources of the scattered field. The logarithmic term of the outgoing kernel with squared distance $Q=(X-\xi)(Y-\bar\xi)$ is $-J_0(k\sqrt Q)\log Q/(4\pi)$. Increasing the horizontal logarithm by $2\pi i$ for every source adds the boundary integral with kernel $-iJ_0(k\sqrt Q)/2$. The incident term has no change. On the physical plane the added function is a nonzero constant times the plane wave integral with the scattered far field as density. The density is nonzero by exterior uniqueness and the nonvanishing incident wave on the wall. Fourier injectivity and the mixed equation show that the added function and its $X$ derivative are both nonzero as entire functions of the two variables. The vertical coordinate on the outer wall takes a continuum of physical exterior values, so we may choose the stated slice. The same change holds on any sheet reached by a physical path because the change itself is entire.

At a fixed edge point $w_*$ use $s_i,Q_i$ as above and put

$$
 D_*=Q_2-Q_1,\quad X_0(z)=\frac{H(z)-Q_1}{D_*},\quad
 y(w)=\frac{D_*}{|D_*|}\frac{Y(w)-Y(w_b)}{M_0},\qquad
 N=\sqrt{p|D_*|M_0}.
$$

Thus $X_0(s_1)=0$, $X_0(s_2)=1$. Define

$$
      I_*(\lambda)=\int_{s_1}^{s_2} e^{-\lambda X_0(z)}f(z)\,dz.
$$

The segment here is in the parameter rectangle. Its projection need not be simple. We describe the reduction to [Sections 3–4 of the four-path calculation](two-levels-at-any-circular-natural-boundary.md), including the changes needed for this geometry.

For each closed quadrant in $\zeta$ choose the sign $\sigma=1$ on the right and $-1$ on the left, and a unit vector $\xi$ inside the quadrant at small angle $\alpha>0$ from the imaginary axis. In the $y$ coordinate take the two straight steps

$$
                y_{\rm start}\ \longrightarrow\
                y_{\rm start}-s\sigma\ \longrightarrow\
                y_{\rm start}-s\sigma-T_1\xi .
\tag{13}
$$

Here $s,T_1$ are fixed at each stage. These are the four paths of (11), after undoing the indicated rotation and scaling. They have one common start and identical first steps on each side. Prepend a common path from $w_b$ to this start by going first into a compact part of the strip and then along the horizontal approach of Section 3. The total variation of $y$ on the prepended path is $o(1)$. Its compact initial part can be chosen uniformly, by fixing the left end of the horizontal segments in a fixed larger patch and including any extra part up to the smaller rectangle in the variation bound. Equivalently apply (10) with segments starting at the fixed left end and count only their portions inside the smaller rectangle, since the omitted variation is bounded at each stage.

Integration of

$$
 \partial_w(e^{-N\zeta X_0+Ny/\zeta}V_z)
       =(Ny'/\zeta)\partial_z(e^{-N\zeta X_0+Ny/\zeta}V)
$$

along the segment and the full parameter path gives

$$
\begin{aligned}
 I_*(N\zeta)&=A_0(\zeta)-e^{-N\zeta} A_1(\zeta)+E_*(\zeta),\\
 (A_0,A_1)&=\frac N\zeta\int_{\rm path}
                      e^{Ny/\zeta}(V(s_1,w),V(s_2,w))\,dy,\\
 E_*&=e^{Ny_{\rm end}/\zeta}\int_{s_1}^{s_2}
                 e^{-N\zeta X_0(z)} V_z(z,w_{\rm end})\,dz .
\end{aligned}
\tag{14}
$$

For each path these are holomorphic functions for $\zeta\ne0$.

Here the estimate uses distance in $z$. With either moving zero $z_i(w)$ the norm of $V_z$ weighted by $e^{-h|z-z_i(w)|}$ increases by at most

$$
             \exp\big(h\,\operatorname{length}(z_i)
                          +C N^2\operatorname{var}(y)/h\big).
\tag{15}
$$

Indeed the operator $X_0'(z)\int_{z_i}^z$ has weighted norm at most $C/h$ by straight segments in the rectangle and boundedness of $X_0'$. Moving the center costs the first term by the triangle inequality. Applying the integral equation on subintervals gives (15). This does not divide by $X_0'$ anywhere. On the initial compact part ordinary boundedness suffices, even before both zeros are available. On the horizontal part take $h=N\sqrt{\operatorname{var}(y)+1/N}$, giving $e^{o(N)}$ bounds throughout the rectangle. On the lifts take $h=N/\sqrt{\delta}$, where $\delta\downarrow0$ bounds the lengths and distances of the moving endpoints from $s_i$. This bounds $V(s_i,w)$ by $e^{o(N)}$ using the corresponding zero, for fixed path parameters. Taking $h=N\sqrt{1+s+T_1}$ instead bounds $V_z$ on the whole rectangle by $\exp((C\sqrt{1+s+T_1}+o(1))N)$.

For clarity, the estimates needed from (14) are, given $H_0>1$, on each compact radial portion of $0<|\zeta|\le1$,

$$
 \begin{aligned}
 |A_0|+|A_1|&\le e^{o(N)},\qquad |E_*|\le e^{-H_0 N}
                        &&\text{in each closed quadrant},\\
 |\Delta A_0|+|\Delta A_1|&\le e^{-H_0 N}
                        &&\text{on each shared axis}.
 \end{aligned}
\tag{16}
$$

Here $\Delta$ compares adjacent path formulas. We recall the argument to make the dependence on the scales explicit. For a fixed $0<\epsilon<1/2$ use the band $\epsilon/2\le|\zeta|\le L_1$ with $L_1$ large. On each quadrant $\Re(y/\zeta)\le o(1)$ along its path and is at most $-T_1\sin(\alpha)/L_1+o(1)$ at the end. Take $s=4H_0$ and then $T_1$ sufficiently large after $L_1,\alpha$ are fixed. The terminal decay beats $L_1\sup|X_0|+C\sqrt{1+s+T_1}$ by any prescribed constant. On the real axes the paths on that side agree up to the bend and afterwards have $\Re(y/\zeta)\le-s/|\zeta|+o(1)$.

For the upper imaginary axis compare both upper formulas in $2\alpha\le\arg\zeta\le\pi-2\alpha$. Both pairs of coefficients are bounded by $\exp((2s/\epsilon+o(1))N)$, since after the first step the real part decreases at rate at least $\sin(\alpha)/|\zeta|$. Increase $T_1$ to make the two errors smaller than $e^{-(3H_0+3L_1)N}$ there. By (14),

$$
 N^{-1}\log|e^{N\zeta/2}\Delta A_0|
            \le 2s/\epsilon-|\Re\zeta|/2+o(1).
$$

Use the harmonic comparison in [Section 3 of the four-path calculation, following (12)](two-levels-at-any-circular-natural-boundary.md). In brief, $v=(e^{-2i\alpha}\zeta)^\beta$ with $\beta=\pi/(\pi-4\alpha)$ maps the sector to the upper half-annulus of radii $b_0=(\epsilon/2)^\beta,b_1=L_1^\beta$. Take $\alpha$ small enough that $\beta L_1^{\beta-1}\le2$, so $|\Re v|\le 2|\Re\zeta|$. The harmonic function

$$
 \Re v\left(1-\frac{2\arg v}{\pi}\right)+
 \frac2\pi\Im v\left(\log\frac{b_1}{|v|}
            -\frac{b_0^2}{|v|^2}\log\frac{b_1}{b_0}\right)
$$

is bounded above by $|\Re v|$ on the boundary and tends uniformly to positive infinity on $v=i r^\beta$, $\epsilon\le r\le1$, as $L_1$ increases. Subtract one quarter of this function from $2s/\epsilon+o(1)$ and apply the maximum principle. This gives the desired decay for $\Delta A_0$, hence also $\Delta A_1$ by (14). Reflection gives the lower axis. Finally take $\epsilon\downarrow0$ in stages, making all $o(1)$ losses smaller than the reciprocal stage number on the chosen bands. The short paths are requested only after these fixed choices at each stage. This gives (16) at two chosen edge points simultaneously with a common $M_0$.

## 5. Subtraction at the same scale and a physical loop

For a complex physical variable $Z$ write

$$
 C_*(Z)=\int_{s_1}^{s_2}\frac{f(z)}{H(z)-Z}\,dz,\qquad
                         q=\frac{Z-Q_1}{D_*}.
$$

Initially use $Z$ far from the projected segment with $\Re(X_0-q)>1$ along it. The following approximations can be transported along any **fixed finite family** of paths avoiding $Q_1,Q_2$. Choose $H_0$ in (16) larger than $10+2\sup|q|$ on covering disks. On each sufficiently small disk choose angles $\theta_j=\pi-\arg(q-j)$ at its center, $j=0,1$, continuing the arguments from the initial disk. Keep them fixed in the disk with $\Re((q-j)e^{i\theta_j})<-\eta<0$. Use

$$
 \begin{aligned}
 D_* C_{*,N}(Z)={}&\int_0^N e^{\lambda q} I_*(\lambda)\,d\lambda\\
 &+N\int_1^{e^{i\theta_0}} e^{N\zeta q} A_0(\zeta)\,d\zeta
 -N\int_1^{e^{i\theta_1}} e^{N\zeta(q-1)} A_1(\zeta)\,d\zeta .
 \end{aligned}
\tag{17}
$$

Integrate on the unit circle through the indicated angles with the formula of each quadrant. The initial angles may be taken zero if the initial real parts are sufficiently negative. On the initial disk (17) then approximates $C_*$ exponentially accurately by direct integration. On successive disks the formulas differ exponentially little on overlaps, since the short arcs added have strictly negative real exponents. Refine the disks to ensure this.

Moreover (17) is bounded by $e^{o(N)}$ on each disk. For any fixed $0<h<1$ the integral up to $hN$ costs at most $C N e^{C'hN}$. Insert (14) from $hN$ to $N$ and deform each coefficient's radial portion and arc to an arc at radius $h$ followed by the terminal radial segment. The integrals along quadrant interfaces cost exponentially little by (16), as does the error term. The terminal radial pieces decay and the small arcs cost $e^{C''hN+o(N)}$. Now let $h$ decrease after taking the upper limit of $N^{-1}$ times the log bound. This is the [Cauchy integral argument in Section 4](two-levels-at-any-circular-natural-boundary.md). In particular the approximations return unchanged on a loop of winding zero about both endpoints.

**The step for folds.** Take two distinct sufficiently close edge points $w_*,w_{\dagger}$ in $I$. Their two pairs of endpoints lie in four distinct positions, and the two short arcs traced by $H(z_i(w))$ between the selected points are simple and disjoint. The arc with $i=1$ lies in the accessible physical exterior. The directions of $D_*$ and $D_{\dagger}$ are as close as desired, so there is a common initial disk with the required negative real parts for both. Subtract the two formulas (17) in physical $Z$ coordinates, each divided by its own endpoint difference as indicated. The two values of $N$ are fixed positive multiples of $\sqrt{M_0}$. Thus both exponential accuracy and subexponential growth hold with the **same** large parameter $\sqrt{M_0}$.

On the initial disk the difference being approximated is

$$
 C_{\dagger}(Z)-C_*(Z)=
 \int_{z_2(w_*)}^{z_2(w_{\dagger})}\frac{f(z)}{H(z)-Z}\,dz
 -
 \int_{z_1(w_*)}^{z_1(w_{\dagger})}\frac{f(z)}{H(z)-Z}\,dz .
\tag{18}
$$

This is just deformation inside the fixed rectangle for $Z$ far away. In particular the whole common middle part, however often it folds, has disappeared. The right side is now holomorphic off the two short projected arcs. No separate continuation of the original two integrals is asserted.

From the common initial disk approach an interior point of the first-wall arc $H(z_1(w))$ from the two sides by paths avoiding both arcs. This is possible for disjoint short simple arcs. The two germs of (18) extend locally across the arc by small contour deformations, with difference

$$
                  \pm 2\pi i\,\frac{f(z)}{H'(z)}
                 =\pm 2\pi i\,U_X(Z,Y(w_b)),\qquad Z=H(z),
\tag{19}
$$

by the residue theorem and the physical access in Section 1. Choose the two approaches identical until near this arc. To reach the other side, detour closely around just the endpoint $Q_1=H(w_*)$. Close the detour through the small disk of the two germs. The resulting loop winds once about $Q_1$ and zero times about the other three endpoints.

The difference of the two transported approximations to (18) now approximates (19). **Only the angle for $Q_1$ survives in this difference.** Indeed in (17) the first integral does not depend on the path at all. On the common disk choose the same terminal angles for the three endpoints of zero relative winding. Their arc integrals cancel exactly. This cancellation persists on every subsequent common path, since each of those angles changes in both copies by the same amount. For $Q_1$ the two terminal angles differ by a full turn.

Continue (19) along a physical loop winding once about all material components and zero times about $Q_1$. This can be done from the disk in the physical exterior of $A\cup K$ by taking a large enclosing loop and subtracting a small loop about $Q_1$ with connecting paths traversed both ways. Avoid the four endpoints throughout. The small loop is in the physical exterior by the choice of $I$. Winding numbers about the other three endpoints do not matter. In particular a second endpoint could lie inside an obstacle. At the end the difference of approximations returns **exactly** to its original expression since both surviving angles return.

For completeness the accuracy propagation used here only concerns functions that actually continue. First propagate the approximation to (18) along the two approaches, then that to (19) along the physical loop. At each step a holomorphic error bounded by $e^{o(\sqrt{M_0})}$ on a disk and by $e^{-c\sqrt{M_0}}$ on an open subdisk has an exponentially small bound on compact subsets, with possibly decreased $c>0$. This follows by the maximum principle for the log modulus on the disk minus a smaller closed subdisk, using the harmonic function equal to one on the inner circle and zero on the outer circle. The exponentially small changes on overlaps preserve this conclusion through finitely many steps. Fix all disks and paths before choosing $H_0$ and the scales.

Taking the limit, (19) must return unchanged. This contradicts the nonzero entire change of the physical derivative in Section 4. Hence $Y$ continues through a point of the edge. Reflection and exponentiation give the required continuation of $F$. $\square$

## A map with no bounded radial approach

For example take $a=1/2$, $\rho=1/4$, $n_j=2^{2^j}$ and

$$
 F(t)=t+\epsilon\sum_{j\ge1}e^{\sqrt{n_j}}(\rho/t)^{n_j}.
$$

On $|t|\ge0.49$ the sum without $\epsilon$ has bounded divided differences by factoring differences of reciprocal powers and summing $n_j e^{\sqrt{n_j}}(\rho/0.49)^{n_j}/0.49$. Thus sufficiently small $\epsilon>0$ gives the required regularity and injectivity near the closed physical annulus. On $|t|=\rho\exp(1/(2\sqrt{n_j}))$ the $j$th term before multiplication by $\epsilon$ has modulus $e^{\sqrt{n_j}/2}$. The earlier terms together cost at most $j e^{n_j^{1/4}}$. For later terms $n_\ell\ge n_j^2$, and for large $j$ their moduli are at most $\exp(-n_\ell/(4\sqrt{n_j}))$, with sum tending to zero. Hence the minimum modulus tends to infinity on these circles. This precludes continuation through any point of $|t|=\rho$ and even a single bounded radius of approach. The theorem applies.

The [local checks](check_inner_boundary.py) verify the derivatives in (12), the signs and scaling of (14), and subtraction (18) on a path crossing a critical point. The [sector checks](check_four_paths.py) cover the signs in (13) and the harmonic comparison used in (16).

**What worked.** The fixed endpoint evolution (4) handles the case in which every moment vanishes. Translating inverse paths over an area of starts in (12) gives simultaneous estimates for two integrals. Subtracting those integrals before taking a jump avoids any simplicity requirement on the long path.

**What remains.** The argument uses the strict inequality $R>1/\rho$ to have a regular horizontal rectangle and a physical arc of access. It forces continuation somewhere on the inner circle. It does not rule out isolated obstructions on that circle, simultaneous singularities of the two reflected coordinates, or arbitrary nested pairs.
