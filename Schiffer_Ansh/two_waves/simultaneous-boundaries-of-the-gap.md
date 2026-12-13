# When the reflected parameters reach the two boundaries at the same time

Let $\overline K\subset W$ be nested planar Jordan domains, with $A$ empty or any common auxiliary components at positive distance outside $\overline W$. Assume $A\cup K$ and $A\cup W$ are $C^2$ sound-soft obstacles with connected exteriors. Let $F$ map $a<|t|<1$ conformally onto $W\setminus\overline K$ with $|t|=a$ going to $\partial K$, holomorphically and univalently on a neighborhood of the closed annulus.

**Theorem.** Suppose $F$ extends holomorphically to

$$
                       \rho<|t|<1/\rho,\qquad 0<\rho<a,
$$

and is bounded near the **inner** circle $|t|=\rho$. There is no growth bound at $1/\rho$ and no assumption of injectivity outside the initial neighborhood. If the complete complex far fields agree at one prescribed direction and frequency, then there is an open interval $I$ such that $F$ continues holomorphically through **both** arcs

$$
                 \rho e^{i\theta},\qquad \rho^{-1}e^{i\theta},
                              \qquad\theta\in I.
 \tag{1}
$$

In particular a natural boundary on either circle excludes matching even for one plane wave. This treats the equality case between the [outer-circle test](outer-natural-boundary-of-the-gap.md) and the [inner-circle test](inner-natural-boundary-of-the-gap.md). Neither reflected coordinate is assumed regular at the edge. The inner wall supplies a third, regular coordinate.

For example fix $a=1/2$, $\rho=1/4$ and take

$$
 F(t)=t+\epsilon\sum_{j\ge1}
       \left[2^{-j}(\rho/t)^{2^j}+(\rho t)^{2^j}\right].
$$

The series converges on the indicated annulus, is bounded at the inner end, and is unbounded at the outer end. Both circles are natural boundaries. At dyadic fractions of a turn the inner series has unbounded radial derivative on approach to the inner circle, and the outer series has unbounded values on approach to the outer circle. The other series extends at each such point. On $0.49\le|t|\le1.01$ the sum has bounded divided differences by factoring the differences of powers, also for the reciprocal terms. This gives the required regularity and injectivity for sufficiently small nonzero $\epsilon$.

## 1. The known zero and the two unknown coordinates

Suppose equality holds. The total field $U$ of $A\cup K$ vanishes on both walls. We use as a vector the complexifications of its real and imaginary parts in $X=x_1+ix_2$, $Y=x_1-ix_2$. They are independent over $\mathbb C$ as germs. Indeed a real linear dependence would give a nontrivial real part of a constant multiple of the incident plane wave tending to zero at infinity, impossible on lines in the direction of incidence. A complex relation on the real slice splits into real ones. This independence persists by analytic continuation.

Write

$$
 p=k^2/4,\quad L=-\log a,\quad B=-\log\rho,\quad H(z)=F(e^z),
 \quad Y(w)=\overline{H(-\bar w)},\quad X(w)=H(w),\quad
 b(w)=w-2L,\quad Z(w)=H(b(w)).
$$

Here $B>L$. Both $X(w)$ and $Y(w)$ can be singular at $\Re w=B$, whereas $b(w)$ stays in the strip $|\Re z|<B$ and $Z(w)$ is regular there. We use $X,Y$ also as independent coordinates when no argument is given.

As in [Section 1 of the inner-circle test](inner-natural-boundary-of-the-gap.md), the field

$$
                      V(z,w)=U(H(z),Y(w))
$$

is available on the product $|\Re z|,|\Re w|<B$, based at $(0,0)$. The sign of the second logarithmic variable has been reversed here. The strip propagation uses only the open strips, so it does not require any extension through their edges. The identities are

$$
 V_{zw}=-pH'(z)Y'(w)V,\qquad V(w,w)=0,\qquad V(b(w),w)=0
 \tag{2}
$$

wherever the indicated arguments are in the strips. We can also continue horizontally in the physical exterior $E$ of $A\cup K$, from $X_b=H(0)$, using the physical horizontal trace at fixed $Y(0)$ and the two-coordinate formula [(6) in the trace proof](rational-maps-of-the-gap.md). Write $\mathcal U(X,w)$ for that continuation. Horizontal paths are retained in the notation by specifying a lift whenever it matters.

We record a useful estimate on the vertical base trace $g(w)=V(0,w)$. On each bounded interval of $\Im w$, up to the open edge $\Re w=B$, it has locally the form

$$
                 g(w)=\Gamma(w,Y(w))
 \tag{3}
$$

where $\Gamma$ is holomorphic for $\Re w<B$ on the patch, entire in its second argument, and $\Gamma,\partial_w\Gamma,\partial_y\Gamma$ are uniformly bounded for bounded $y$ up to the edge. The partial derivative holds $y$ fixed. This is stronger than a bound for $g$ alone when $Y'$ may be large.

Take a fixed closed rectangle inside the horizontal strip containing $0$ and the positions $b(w)$ in its interior on a small edge patch. On continuous functions holomorphic inside the rectangle use

$$
 J_w h(z)=H'(z)\int_{b(w)}^z h(s)\,ds,\qquad
 D(w,z)=V_z(z,w),\qquad G(w)=e^{pY(w)J_w}D(w).
$$

By (2), $D_w=-pY'J_wD$ and

$$
          G'=\mathcal A(w,Y(w))G,\qquad
          \mathcal A(w,y)=(\partial_w e^{pyJ_w})e^{-pyJ_w}.
 \tag{4}
$$

The operators $J_w,\partial_w J_w$ are bounded uniformly since the moving base stays interior. By the hypothesis on $Y$, the coefficient in (4) is bounded. In a small convex patch $G,G'$ are bounded by integration from an interior point, and $G$ has a continuous limit at the edge. Now take $\Gamma(w,y)=\int_{b(w)}^0(e^{-pyJ_w}G(w))(s)\,ds$. This proves (3). Subtracting either incident wave from the corresponding scalar trace preserves the bounds.

## 2. Finding approaches with a finite exterior value

Write $E'$ for the exterior of $A\cup W$. Let $\Omega$ be the component next to $|t|=1$ of
$\{1<|t|<1/\rho:F(t)\in E'\}$. It contains an outer collar of the unit circle. Use the [covering-disk setup of the outer-circle proof, Section 2](outer-natural-boundary-of-the-gap.md). On a holomorphic universal covering $t:\mathbb D\to\Omega$ set

$$
 w=\log t,\qquad X=X(w),\qquad
 u_j=\log((X-c_j)/r_j),\qquad P=1+\sum_j\log|1+u_j|,
$$

using one closed disk of positive radius $r_j$ centered at $c_j$ in the interior of each material component of $A\cup K$. Choose the lifts from the collar. Here $0<\Re w<B$ and $\Re u_j>0$. On this disk the physical horizontal determination satisfies

$$
                        \mathcal U(X(w),w)=0
 \tag{5}
$$

by continuation from the collar. The vertical base trace is the one in (3).

For the prescribed direction $d=(d_1,d_2)$ set $\eta=ik(d_1-id_2)/2$. We claim

$$
          |\Re(\eta X)|\le
              C\big(1+\sqrt{1+|X|}+\log(2+|w|)+P\big).
 \tag{6}
$$

We give the estimate since a direct bound on variation of $Y$ is unavailable. First keep $\Im w$ in one fixed turn. Use the combinations of the two real components giving the physical total field and its conjugate. Their incident terms are $\exp(\pm(\eta X+\eta'Y))$ with $\eta'=ik(d_1+id_2)/2$.

For large $X$ first choose a direct horizontal path in $E$ from $X_b$, using a fixed corridor to the far exterior, an arc of bounded angle and a radial segment. This costs length $O(1+|X|)$ and stays a positive distance from the walls. For each sign the nonincident horizontal trace at $Y(0)$ and its first derivative there are bounded on the path by $C\exp(C\sqrt{1+|X|})$, by the compact layer and logarithmic Bessel estimate in [Section 2 of the outer-circle proof](outer-natural-boundary-of-the-gap.md).

In the two-coordinate formula the kernel is $J(\xi)=\sum_{m\ge0}(-p\xi)^m/(m!)^2$. At bounded second coordinates, its values and its fixed finite derivatives at arguments of size $O(1+|X|)$ are bounded by $C\exp(C\sqrt{1+|X|})$. The initial term and horizontal integral have this same bound with enlarged constants. The vertical integral for the nonincident field is

$$
     \int_0^w J((X-X_b)(Y(w)-Y(v)))\,d g_{\rm sc}(v),
 \tag{7}
$$

where $g_{\rm sc}$ is the corresponding trace with the incident term subtracted. On a compact initial portion the estimate follows directly. Approach the terminal point on a short straight segment in a patch of (3). Write $g_{\rm sc}(v)=\Gamma_{\rm sc}(v,Y(v))$. Keeping $X,w$ fixed, set

$$
 R(v,y)=\int_0^y J((X-X_b)(Y(w)-q))\,
                          \partial_q\Gamma_{\rm sc}(v,q)\,dq .
$$

Then the part of (7) containing $Y'$ is an endpoint difference of $R(v,Y(v))$ minus the integral of $\partial_v R(v,Y(v))\,dv$. All these terms, and the part with $\partial_v\Gamma_{\rm sc}$, have the asserted bound. The mixed derivative used here is bounded by Cauchy's estimate in the entire $q$ variable on a slightly larger disk. Finitely many patches cover a bounded turn. This proves the direct estimate without any control of $\int|Y'|$.

For other determinations the changes from horizontal turns are entire functions of both physical coordinates times the winding differences, as in the cited outer-circle proof. A vertical turn also adds one such function: on the initial annular collar the vertical loop winds around the component $K$, and the logarithmic term of its layer kernel changes by a fixed multiple of the regular Bessel series. This identity persists throughout the strip and on the physical horizontal cover by analytic continuation. Those entire functions are bounded by $C\exp(C\sqrt{1+|X|})$ at bounded $Y$. The number of vertical turns is $O(1+|w|)$, and the horizontal winding differences cost at most $C(1+\sum_j |u_j|)$. At (5) both signs of the incident exponential are thus bounded by the nonincident estimate with these additional factors. Taking logarithms proves (6), which is automatic for bounded $X$.

We detail the consequence of (6). With normalized circular $L^2$ norms on the disk, $w$ and $P$ have uniformly bounded norms because $\Re w$ and $\Im\log(1+u_j)$ are bounded. Indeed the nonconstant real and imaginary parts of a holomorphic function have the same circular mean square after subtracting the central value. Applying this also to $\eta X$, (6) gives

$$
                   \|X\|_2\le C(1+\sqrt{1+\|X\|_2})
$$

uniformly on the concentric circles. In particular $X$ has bounded circular $L^2$ norms. The same is true of $Y(w)$ by boundedness and of the positive harmonic function $G_{E'}(X)$ given by the exterior Green function with pole at infinity. That function is continuous and zero on the walls and grows like $\log|X|+O(1)$ at infinity.

All four functions $w,X,Y(w),G_{E'}(X)$ thus have finite limits in nontangential cones at almost every point of the covering circle. To recall the argument, harmonic functions with these bounds are Poisson extensions of $L^2$ boundary functions by Parseval and the harmonic Fourier expansion. At Lebesgue points the Poisson integrals converge also within fixed cones, by the bound $C(1-r)/((1-r)^2+\theta^2)$ in angular distance $\theta$ from the boundary point and dyadic summation. The boundary mean of the Green function is its strictly positive central value. Consequently on a set of positive length we have finite limits $w_*,X_*,Y_*$ with $X_*\in E'$ and

$$
                         \Re w_*=B .
 \tag{8}
$$

Indeed $t_*=e^{w_*}$ cannot be an interior point of $\Omega$, since a terminal radius would stay on one sheet of an evenly covered disk and have an interior limit. If $1<|t_*|<1/\rho$, continuity and $X_*\in E'$ would put it in $\Omega$. The unit circle maps to $\partial W$, leaving (8).

## 3. A differential system for the two unknown coordinates

Near the approaches just obtained we use the inner zero in (2) and the outer zero (5). The argument below adapts the [two moving zero calculation](../scratchpad2/two-free-tracks-force-continuation.md). The independent variable is now $w$ and **one zero has a known parametrization**. This allows us to solve for both $X'$ and $Y'$ without assuming an integrable bound on either.

Fix a short edge neighborhood in $w$ and a regular physical disk compactly in $E'$ for $X$. Choose one horizontal continuation from $X_b$ to this disk. We use the path in two parts, from $b(w)$ to $0$ in the fixed horizontal rectangle of Section 1, then from $X_b$ to $X$ on a fixed chain of physical disks ending in the chosen one. Write $d\xi=H'(z)\,dz$ in the rectangle and $d\xi=dx$ on the physical chain. The primitive from the first endpoint to an intermediate point means integration in this order, including the appropriate part of the chain. Self-intersections of the projected path do not identify different germs.

To make the function space explicit, use the product of the spaces of continuous vector functions holomorphic inside the closed rectangle and the finitely many closed disks in the chain. Use interior joints and keep the final $X$ in a smaller disk. Let $D$ be the vector of horizontal derivatives in the local variables, $V_z$ on the rectangle and $\mathcal U_x$ on the physical disks. Denote by $V$ the corresponding vector of field values on this path. It is the primitive of $D$ from $b(w)$ in the local variables, since the initial field is zero. Define $J_w D$ by multiplying this primitive by $H'$ on the rectangle and by one on the physical disks. This is a bounded holomorphic family of operators even at the edge. It is defined on the whole product space by always integrating via the fixed joints. For the actual field the pieces agree in the required coordinates by continuation.

We again have $D_w=-pY'J_wD$ and (4) for $G=e^{pYJ_w}D$. In particular $G$ has a continuous limit at the edge on this fixed chain even without any initial limit for $X,Y$. All the quantities below calculated from $D=e^{-pYJ_w}G$ and its primitives or interior derivatives are holomorphic functions of the independent arguments $(w,G,X,Y)$, up to the indicated divisions.

Use the two column vectors
$$
             A_0=V_z(b(w),w),\qquad A_1=\mathcal U_x(X(w),w)
$$
at the two zeros. In this section subscripts $0,1$ distinguish endpoints. Put
$$
         M=\int_{b(w)}^{X(w)} V\,d\xi,\qquad
         N=\int_{b(w)}^{X(w)}(X(w)-\xi)V\,d\xi .
$$

At a fixed intermediate point the partial derivative of the field with respect to $w$ is $-A_0-pY'\int_{b(w)}^{\rm point} V\,d\xi$, by (2) and $b'=1$. Differentiating the final zero and then the first moment gives

$$
 \begin{aligned}
                 A_1 X'-A_0 &=pY'M,\\
                         M' &=-(X-Z)A_0-pY'N .
 \end{aligned}
 \tag{9}
$$

The moment has no endpoint terms since both values are zero. The double integral in its derivative gives $N$ by integration by parts on the lifted path. The primes here are local $w$ derivatives where (5) holds on an open set. This is valid on the covering disk since $w$ is a local parameter there.

We use two elementary nondegeneracies. No nonzero constant combination of the components of $A_i$ can vanish identically on an open part of its track. Otherwise that combination of the fields and its horizontal derivative vanish along the track. Both coordinate derivatives of the track are nonzero away from isolated points, since $X,Z,Y$ are nonconstant. On that regular part the zero data determine all transverse Taylor coefficients by the mixed equation, so the combination is zero identically, contradicting independence. Also $X-Z$ cannot vanish identically, since $F(t)=F(a^2t)$ on an open set would force all nonconstant Laurent coefficients to vanish.

Here are the equations for the derivatives.

* If $\det(A_0,A_1)$ is not identically zero, $\det(A_1,M)$ is not identically zero by the first line of (9). That line solves for $X',Y'$.
* Otherwise the ratios of the first to the second vector entry are equal at the two endpoints. Denote by $e_i$ the same ratio of horizontal derivatives **before** endpoint evaluation. The ratios on the tracks are nonconstant by the nondegeneracy just proved. Their partial derivatives with respect to $w$ at fixed horizontal coordinate vanish at the zeros by (2) and its physical version. Thus
  $$
             (\partial_x e_1)(X,w)\,X'
                          =(\partial_z e_0)(b(w),w).
  $$
  Neither derivative is identically zero, and this gives $X'$. If $M$ is not identically zero, a nonzero component in the first line of (9) now gives $Y'$. If $M$ is identically zero, the second line gives $Y'$ instead. Indeed its vector $(X-Z)A_0$ is not identically zero, so some component of $N$ is not identically zero.

All assertions about identities can be taken on the connected covering disk. The quantities in (9) continue there: the inner integrals in the logarithmic strip are single-valued, and the physical integrals follow the horizontal path from $X_b$ on the cover of $E$, where primitives are well-defined. Changing the chain within its homotopy class makes no change to them. Choose the applicable case once. After clearing the ratio denominators there is a finite product $\Delta$ of holomorphic denominators, not identically zero on the disk, whose nonvanishing makes the two derivative formulas holomorphic. For example, in the ratio case include the two second entries and the numerator of $\partial_x e_1$ in this product. Thus (4) and (9) give a regular holomorphic differential equation in the state $(G,X,Y)$ wherever $\Delta\ne0$.

## 4. Avoiding zero denominators at the edge

At each of the good covering-circle points from Section 2, restrict to a fixed nontangential cone sufficiently near its vertex. Its $X$ values stay in one small disk in $E'$ and its $w$ values in one edge patch. The cone is connected, so the horizontal lift stays on one sheet over that disk. Use a fixed chain to this sheet as in Section 3. Consequently $G$ has the stated limit, and $D$ also has a norm limit since $Y$ does. This proves the existence of a finite nontangential limit of $\Delta$ at these points, including when some factor tends to zero.

A nonzero holomorphic function on a disk cannot have nontangential limit zero throughout a set of positive length. Here are details to avoid imposing a global size assumption on $\Delta$. In local logarithmic coordinates $\zeta=\exp(-s+ix)$ of the covering disk, if the limits were zero on such a set, restrict to a compact subset $E_0$ of positive length where convergence is uniform on $|x-x_0|<s$, $x_0\in E_0$. For each integer $j$ the sets where the modulus in that cone is at most $1/j$ for all $s<1/m$ increase with $m$ to the whole set of zero limits. Choose $m$ for each $j$ losing a summable sequence of lengths totaling less than half the original length, then take a compact subset. Measurability follows by testing on a countable dense set of points inside the cones.

On $0<s<h$, $\operatorname{dist}(x,E_0)<s$ with $h$ sufficiently small the modulus is thus at most one. Let $P_{E_0}$ be the upper half-plane Poisson integral of the indicator of $E_0$. On the sides it is at most $1/2$ by the missing interval of radius $s$. For each $N>0$ apply the maximum principle to
$$
              \log|\Delta|+N(P_{E_0}-1/2-s/h)
$$
on this region with a lower horizontal cutoff. The expression is nonpositive on the sides and top, and on all sufficiently low cutoffs by uniform convergence to zero. Remove the cutoff. At a density point of $E_0$ the Poisson integral tends to one, so on some open set the factor multiplying $N$ is strictly positive. Letting $N$ increase forces $\Delta$ identically zero, a contradiction.

There is therefore an approach from Section 2 on which the state and $w$ have limits and $\Delta$ has a nonzero limit. On its terminal portion the system of Section 3 is a holomorphic differential equation with a regular limiting state. This gives an actual continuation through $w_*$. To see why the length of the projected $w$ path is irrelevant, use the local solution operator $\mathcal S(w_2,w_1,h)$ for the state at $w_2$ from data $h$ at $w_1$. It exists for arguments near the limiting ones by Picard iteration on a small disk with a uniform Lipschitz bound in the state. Along the terminal path the state transported back to $w_*$ by this operator is locally constant by uniqueness, hence constant. By continuity that constant is the limiting state. Solving from it at $w_*$ agrees with the given solution as germs near every late point. This uses no integration along the whole terminal path.

In particular $X(w)=H(w)$ and $Y(w)=\overline{H(-\bar w)}$ both extend across $w_*$. The inside half-disk there is connected, so equality on a reached open set gives equality throughout that half-disk. Exponentiating in the first formula and conjugating in the second gives exactly the paired arcs (1).

**Independent check of (9).** The [moment calculation](check_simultaneous_boundaries.py) uses $p=1$ and the exact solutions $e^{b(X-Y)}\sin(\kappa(X+Y))$ with $b^2+\kappa^2=1$. Take $Y=w+w^2$, $Z=-Y$, and the other endpoint at $X=Z+l$. For $l=2\pi$ use $(\kappa,b)=(1/2,\sqrt3/2),(1,0)$. For $l=4\pi$ use $(5/4,3i/4),(1,0)$. In this physical parametrization the first endpoint term $A_0$ is $Z'$ times the horizontal derivative there. The first pair has independent endpoint vectors. In the second they are proportional and $M=0$, so the second line of (9) is needed. The largest residual at $w=0.31$ in either check was below $4\cdot10^{-49}$ at 50 decimal digits. These are local tests of the identities, without a radiation condition.

**What worked.** The inner rim makes one endpoint regular. Removing $Y'$ from the evolution gives limits on a fixed chain even when the other two coordinates are singular. The real and imaginary parts of one physical wave then suffice for the differential system, including when the two endpoint derivative vectors are proportional.

**Where this stops.** The proof requires boundedness at the inner edge. It gives continuation through a pair of arcs, not through every point of the circles. Isolated obstructions, branching and maps with no such bounded extension can still occur outside the conclusion. The unrestricted two-wave problem requires additional arguments.
