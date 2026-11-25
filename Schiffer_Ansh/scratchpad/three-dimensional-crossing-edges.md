# Phase and geodesic torsion along a three-dimensional soft crossing edge

Fix a sound-soft obstacle with a smooth local wall, wavenumber $k>0$, and one prescribed traveling plane wave with physical total field $U$. Suppose a competing $C^2$ obstacle has the same full far field, and consider an exposed transverse portion of their intersection. Its entire local common exterior sector is required to belong to the unbounded common exterior. There the physical fields agree. The true field consequently vanishes on both the true wall and the part of the rival wall entering its exterior. In particular its physical normal trace $Q=\partial_\nu U$ vanishes on their common edge.

Take a smooth edge arc $\Gamma(s)$, parametrized by arclength. On the known wall use signed transverse arclength $t$ along the normal-plane section through $\Gamma(s)$, with its forward tangent a unit wall conormal to the edge. Suppose on this arc

$$Q(s,t)=t^{n-1}\left(C(s)+B(s)t+O(t^2)\right),\qquad C(s)\ne0,\quad n\ge2.$$

The hypothesis is a constant finite transverse order along the arc. The same displayed coefficients result from using the wall geodesic in the conormal direction: it agrees through second order with the arclength normal-plane section by the normal curvature formula. No symmetry, analyticity of the true wall, or constancy of the phase of $C$ is assumed.

## 1. The conormal phase and the angle

At every point of such an edge, the exposed transverse angle $\alpha\in(0,\pi)$ satisfies

$$n\alpha\in\pi\mathbb Z,\qquad \Im(B/C)=0.$$

In particular a nonzero conormal derivative of the phase of the renormalized trace $Q/t^{n-1}$ excludes every crossing angle. A simple transverse zero of $Q$ has $n=2$, so only a right angle can survive.

Use a parallel orthonormal normal frame along the edge, also called a Bishop frame. Its real vectors $e_1,e_2$ satisfy $e_j'=-\kappa_j T$, where $T=\Gamma'$ and $\kappa_j=\Gamma''\cdot e_j$. For $u=(x,y)$ the physical chart is $\Gamma(s)+x e_1(s)+y e_2(s)$. Set $h=1-\kappa\cdot u$ and work near $u=0$. The exact Euclidean metric is $dx^2+dy^2+h^2ds^2$, so

$$\Delta=\Delta_u-\frac{\kappa\cdot\nabla_u}{h}
                +h^{-2}\partial_s^2+\frac{\kappa'\cdot u}{h^3}\partial_s.$$

Write $P_j(s,u)$ for the homogeneous degree-$j$ transverse Taylor polynomial of the physical field, using its derivatives up to the smooth true wall. The equations obtained by comparing transverse Taylor coefficients are valid one-sided and hence as polynomial identities. For $j<n$ inductively $P_j=0$ along this whole arc. Indeed with all preceding terms zero along the arc, $\Delta_uP_j=0$. Its value on the true tangent ray is zero by the physical Dirichlet condition. Its normal derivative there is zero by the assumed trace order when $j<n$. This forces $P_j=0$. At $j=n$ the same reasoning with the first nonzero normal derivative gives

$$P_n=c(s)r^n\sin(n(\theta-\theta_0(s))),\qquad c(s)=C(s)/n,$$

in consistently oriented normal-plane coordinates. Reversing the normal orientation only changes the fixed sign convention. Here $\theta_0(s)$ is the angle of the true wall conormal relative to the parallel frame. A wall normal at distance $r$ has axial component $O(r)$, and the leading axial derivative of $U$ is $O(r^n)$, so this component does not affect the trace at orders $n-1,n$.

The rival trace forces the second tangent ray $\theta=\theta_0+\alpha$ to be a zero of $P_n$. Now fix $s_0$, rotate the frame by a constant so $\theta_0(s_0)=0$, and use the real field $v=\Im(U/c(s_0))$. Its order-$n$ transverse polynomial vanishes *on the complete normal plane at $s_0$*, even if its derivative along the edge does not vanish. At relative degree one the Laplacian gives

$$\Delta_uP_{n+1}=\kappa\cdot\nabla_u P_n.$$

The projected right side is zero at $s_0$. Thus the projected degree-$n+1$ polynomial is harmonic and must vanish on both tangent rays, since all lower projected polynomials in that plane vanish. The reduced angular denominator divides $n$ and is at least two, hence does not divide $n+1$. The projected polynomial is zero. This proves that both $P_n$ and $P_{n+1}$ have the common complex phase $c(s)$ at every edge point. In the trace expansion the leading two contributions from the true normal geometry have real coefficients, and the axial component contributes only at order $n+1$ or higher, yielding $\Im(B/C)=0$ as claimed.

**What worked.** Projection occurs on each fixed normal plane. Derivatives along the spatial edge enter the transverse recurrence only two relative degrees later, so they cannot defeat this first-phase test. **Where it stops.** A varying phase *along* an edge is compatible with a rational transverse crossing.

## 2. The edge twist and the surviving angle

Define the geodesic torsion with the chosen orientation by $\tau_g=\theta_0'(s)$, the angular velocity of the wall conormal relative to a parallel normal frame. Its vanishing means the edge tangent is a principal direction of the wall, including umbilic points. Write $\phi'(s)=\Im(c'/c)$ for the edgewise derivative of the leading phase. At a right-angle crossing a necessary condition is

$$\boxed{\tau_g(s)\phi'(s)=0.}$$

More generally a computable real coefficient $b_2(s)$ from the known field and wall satisfies

$$ b_2\cos\alpha+\frac{n}{2(n+1)}\tau_g\phi'\sin\alpha=0.$$

If the two coefficients do not both vanish this gives at most one oriented angle in $(0,\pi)$, which must also lie in the list $j\pi/n$. No jet of the competing wall is used.

At the fixed point take $v=\Im(U/c(s_0))$ as before. In the degree-$n$ right side of the transverse Poisson equation for its degree-$n+2$ polynomial, all terms from the curvature drift, the Helmholtz potential, and lower transverse polynomials vanish after projection, since they have the common phase at $s_0$. The one term that can retain phase is $-\partial_s^2P_n$. At the fixed point its projected angular factor is

$$-\Im(c''/c)\sin(n\theta)+2n\,\phi'\tau_g\cos(n\theta).$$

This follows by differentiating the full leading polynomial with its moving angle before evaluating at $s_0$. The factors $h^{-2}-1$ and $\kappa'\cdot u$ in the coordinate Laplacian have one extra power of $r$. Since $\Delta_u[r^{n+2}\sin(n\theta)]=4(n+1)r^n\sin(n\theta)$ and likewise for cosine, the projected angular polynomial of degree $n+2$ is

$$a_2\cos((n+2)\theta)+b_2\sin((n+2)\theta)
-\frac{\Im(c''/c)}{4(n+1)}\sin(n\theta)+\mu\cos(n\theta),\qquad
\mu=\frac{n}{2(n+1)}\tau_g\phi'.$$

This defines $b_2$ using the transverse Taylor jet of the true field. It can equivalently be recovered from the true wall and the Cauchy trace by repeated differentiation of Helmholtz in boundary normal coordinates. The projected field has all preceding transverse degrees zero at $s_0$. Thus only the two tangent directions matter to this degree; curvature of the unknown ray cannot change its endpoint values. The true ray gives $a_2=-\mu$. On the other ray $n\alpha\in\pi\mathbb Z$, so division by $\cos(n\alpha)$ gives $b_2\sin(2\alpha)+\mu(1-\cos(2\alpha))=0$. Dividing by $2\sin\alpha$ proves the relation.

**What worked.** The variation of the cross-section plane's preferred wall direction couples exactly to the axial phase derivative. At a right angle this term cannot be absorbed by any homogeneous transverse Taylor coefficient. **Where it stops.** When $\tau_g\phi'=b_2=0$, the second relation supplies no new direction information.

### A geometric transport condition at a right angle

There is a stronger condition using **only the geometry of the pair**. The walls and the exposed edge are now assumed smooth, and the common exterior angle is a right angle along an interval. In each normal plane choose complex coordinates with the true forward ray tangent horizontal and the other tangent vertical. There is a unique complex quadratic coefficient $b(s)$ such that in the coordinates

$$u=e^{i\theta_0(s)}(w+b(s)w^2)$$

the inverse images of the two normal-section wall arcs have polar angles, for $r=|w|$,

$$\vartheta_0(r)=d_0(s)r^2+O(r^3),\qquad
  \vartheta_1(r)=\pi/2+d_1(s)r^2+O(r^3).$$

Here the physical $u$ on the left is written in the Bishop frame. The coefficient is unique since its changes to the two angular linear terms of the physical images are $\Im b$ and $\Im(i b)=\Re b$. Thus $d_0,d_1$ are computable from the first three transverse wall jets. An added cubic coordinate term changes these angular quadratic coefficients by opposite numbers, so their sum $\delta=d_0+d_1$ has no such freedom.

For any transverse leading amplitude $c(s)$ of degree $n$ as in section 1, the geometry and the Helmholtz equation force

$$\boxed{2\tau_g c'+\tau_g'c=-2(n+1)\delta\,c.}$$

This formula also holds at zeros of $c$ if $n$ is chosen as the first degree whose coefficient is nonzero **somewhere** on the interval and all lower transverse degrees vanish there identically. Such an $n$ exists. Otherwise, at any interior $s_0$, all edge derivatives of all transverse Taylor coefficients vanish too. Every derivative of the physical field at that true wall point would then vanish, contradicting boundary strong unique continuation for a nonzero real projection. Its two wall tangents imply $n$ is even. The degree-$n$ coefficient in the oriented moving frame is smooth even at its zeros.

To prove the transport law first put $\widetilde U=h^{1/2}U$ in the Bishop coordinates. Conjugating the transverse normal Laplacian $\Delta_u-\kappa\cdot\nabla_u/h$ gives $\Delta_u+|\kappa|^2/(4h^2)$ on $\widetilde U$, since $h=1-\kappa\cdot u$ is affine in $u$. The coefficient of the second axial derivative is still $h^{-2}$, while the additional coefficients on the axial first derivative and zeroth term contributed by this conjugation of the axial operator are $O(r)$, because $h_s,h_{ss}=O(r)$. The weight preserves the two zero traces and the order-$n$ amplitude. Now change the transverse coordinate at each $s$ by the displayed holomorphic polynomial. The transformed normal Laplacian is the flat Laplacian multiplied by the usual conformal scale. At $w=0$ the scale is one. Axial differentiation at fixed $u$ in this chart has the form

$$D_s=\partial_s-\tau_g\partial_\vartheta+O(r^2)\nabla_w.$$

Indeed the linear part of the moving coordinate is rotation by $\theta_0(s)$, and its quadratic term first contributes $O(r^2)$ to the coordinate velocity. These remainders and their fixed axial derivatives affect only transverse degrees strictly above $n$ when applied in the axial operator. In particular the relative-degree-one term of the gauged, transformed field is harmonic: all other terms of the equation start at transverse degree $n$. Both wall rays are straight through angular order one, so the degree-$n+1$ harmonic polynomial has zero trace on both axes and vanishes.

At degree $n+2$ the part of the forcing in the $\cos(n\vartheta)$ mode is $n(2\tau_g c'+\tau_g'c)$, from minus $(\partial_s-\tau_g\partial_\vartheta)^2[c(s)\sin(n\vartheta)]$. The scalar potential at the origin and the other axial terms force only a sine at this degree. Dividing by $4(n+1)$ gives the cosine coefficient of a particular solution. In the two boundary equations, divide by $\cos(n\vartheta)$ at angles $0,\pi/2$; these numbers are nonzero since $n$ is even. The particular cosine then contributes the same value twice. The degree-$n+2$ free harmonic cosine contributes opposite values, and the angular displacements of the leading term contribute $ncd_0,ncd_1$. Adding the equations proves the displayed transport law.

It gives the following tests with no information about either normal trace:

- If $\tau_g\equiv0$ on an open edge interval, then $\delta\equiv0$ there. If $\delta\ne0$ anywhere, apply the first-nonzero-degree argument on a smaller interval where it is nonzero. Thus a violation on a principal-curvature right-angle edge distinguishes the candidates at every frequency.
- On a closed exposed right-angle component with $\tau_g$ nowhere zero, one must have $\oint \delta/\tau_g\,ds=0$. Choose the least transverse degree nonzero anywhere on the closed curve. Its first-order linear equation forces its amplitude to be nowhere zero. Integrating $(\log(|c|\sqrt{|\tau_g|}))'=-(n+1)\delta/\tau_g$ around the curve proves the condition. The conormal and wall normal defining the moving frame are globally periodic even when the auxiliary Bishop frame has holonomy. This makes $|c|,\tau_g,\delta$ single-valued.
- If $\delta\equiv0$ on an interval with $\tau_g\ne0$ and $\tau_g$ tends to zero at a finite smooth endpoint, equality is impossible. The same lowest-degree equation would make $|c|\sqrt{|\tau_g|}$ a nonzero constant throughout that interval. Smoothness at the endpoint bounds the transverse Taylor coefficients and contradicts this. This excludes the onset or cessation of edge twist even when the individual transverse wall sections match straight lines through cubic order.

For an explicit family of local germs take a straight edge with coordinate $s$ and choose the two normal-section tangent rays at angles $\theta_0(s)$ and $\theta_0(s)+\pi/2$, with $\theta_0(s)=0$ for $s\le0$ and $\theta_0(s)=\exp(-1/s^2)$ for $s>0$. The ray families extended through signed radius are regular smooth surfaces. Arbitrary smooth normal displacements $O(r^4)$ leave $\delta=0$ but may change every higher jet independently on the two walls. Their twist is positive for all small $s>0$ and tends to zero at the origin, giving the third exclusion. These germs are nonanalytic across the transition. The proof uses only the local germs and exposure, so the rest of the bounded obstacles can be freely nonsymmetric.

There are also examples with nonanalyticity confined to the edge itself. Take the analytic angle $\theta_0(s)=s^3$ and displace each ruled sheet in its normal-plane cross section by $\exp(-1/t^2)g_j(s)$ in the normal direction to its own ray, where $t$ is signed transverse distance and the value at $t=0$ is zero. Choose nonvanishing analytic $g_j$ locally, independently on the two sheets. Both walls are real analytic at every point off the edge, smooth and nonanalytic on the edge, and still intersect transversely at right angles. Their sections have the straight tangent jets to every finite order. Here $\delta=0$ but $\tau_g=3s^2$ tends to zero at the endpoint of any sufficiently small positive twisting interval starting at $s=0$. The transport law excludes the pair. In this example testing whether an open off-edge exposed wall patch is nonanalytic would miss the obstruction.

To realize these germs with bounded solid obstacles, begin with two transversely orthogonally intersecting balls. Near any crossing their signed wall defining functions, together with an edge coordinate, give a smooth coordinate chart straightening the two walls. The target germs admit the same charts. Identify their tangent frames so the change from the original local pair to the new one is a smooth map $H$ with $H(0)=0$, $DH(0)=I$. On a small ball of radius $\varepsilon$ glue it to the identity by $x\mapsto x+\eta(x/\varepsilon)(H(x)-x)$ using a bump equal to one on a smaller ball. The derivative perturbation is $O(\varepsilon)$, giving a global diffeomorphism. Its image pair has both connected physical exteriors and the original exposed joint exterior, and realizes the prescribed germs near zero. Additional separate wall deformations away from this region can remove global symmetries.

One can check the transport coefficients independently on an exact Helmholtz solution. Take $n=2$, $A=\cos(\sigma_1s)$, $B=\varepsilon\sin(\sigma_2s)$ with $0<\sigma_1<\sigma_2<k$, and $\lambda_j^2=k^2-\sigma_j^2$. Put $H_j(r)=2^n n!\lambda_j^{-n}J_n(\lambda_jr)$. The real solution $A H_1(r)\sin(n\theta)+B H_2(r)\cos(n\theta)$ has two orthogonal local nodal sheets about the straight edge wherever $c=\sqrt{A^2+B^2}>0$. Their principal ray has angle $\theta_0=-\arg(A+iB)/n$ and hence $\tau_g=-(AB'-BA')/(n c^2)$. Since $H_j/r^n=1-\lambda_j^2r^2/[4(n+1)]+O(r^4)$, the actual nodal angles both have the same quadratic angular correction, giving $\delta=(\lambda_2^2-\lambda_1^2)AB/[2n(n+1)c^2]$. Substituting on the left gives $(\tau_g c^2)'/c=(\sigma_2^2-\sigma_1^2)AB/(n c)$, precisely the predicted right-hand side. This exact check involves variable twist and a nonzero geometric correction.

**What worked.** The real part of the same angular resonance transports the size of the leading amplitude. Periodicity and boundedness can then remove the unknown field completely. **Where it stops.** Constant twist with $\delta=0$ passes the transport equation, and the helicoid model below realizes that possibility locally.

### A geometry-only test for every rational angle on straight edges

Let the edge be straight, with fixed transverse tangent rays of angles $0,\alpha=p\pi/q$ in one parallel plane frame, where $q\ge2$ and the fraction is reduced. Suppose both transverse wall sections have polar angles

$$\vartheta_\gamma(s,r)=\gamma+d_\gamma(s)r^q+O(r^{q+1}),\qquad\gamma=0,\alpha.$$

All lower angular coefficients vanish along the interval; the higher coefficients and the rest of the walls are free to vary with $s$. Equal data require $d_\alpha=(-1)^p d_0$ throughout the interval.

To prove this, take the first transverse degree $n$ nonzero somewhere on an interval where the proposed identity fails. Its polynomial is $c(s)r^n\sin(n\theta)$ and $q\mid n$. Here $\Delta=\Delta_u+\partial_s^2$ exactly. Inductively at relative degree $1\le j<q$, the lower forcing has only angular factor $\sin(n\theta)$, including after differentiation in $s$. Its radial particular solution has the same factor, hence vanishes on both rays; the degree-$n+j$ harmonic correction, whose sine cannot vanish on both tangents, is zero. At $j=q$ the same particular solution vanishes on both rays, but the free harmonic cosine takes relative values $1,(-1)^p$ after division by $\cos(n\gamma)$. The moving wall contributes $n c d_\gamma$. Their compatibility is exactly $c(d_\alpha-(-1)^p d_0)=0$, contradicting the choice of interval. This is a test of the pair itself rather than of the incident field's trace.

The flatness assumption matters when attempting to copy the planar curvature requirements. Take any biholomorphic transverse germ $z_\perp=F(w)=w+bw^2$, with $b$ real and nonzero, and extrude the images of the two straight rays along the axial coordinate $s$. The local three-dimensional field

$$U(z_\perp,s)=e^{iks}\Im\!\left[(F^{-1}(z_\perp))^q\right]$$

solves Helmholtz because its transverse factor is harmonic. Both cylinder walls have zero Dirichlet data and the real and imaginary field components are independent as functions of all three variables. Their signed transverse curvatures are $0$ and $2b\sin\alpha$, even at $\alpha=\pi/3$. The planar equality of curvature magnitudes at sixty degrees therefore cannot be imposed generally on a three-dimensional crossing.

For denominators $q=3$ there is an explicit replacement allowing arbitrary wall curvature while the spatial edge and its tangent faces remain straight and fixed. Use at each $s$ the unique transverse chart $z_\perp=w+b(s)w^2+f(s)w^3$ that makes both angular deviations start at cubic order $d_\gamma r^3$. It exists by solving the two real angular equations at each relative degree $j=1,2$, since $\sin(j\alpha)\ne0$. Set

$$E(s)=\Im(b(s)e^{i\alpha})-(-1)^p\Im b(s),\qquad
  L(s)=d_\alpha(s)-(-1)^p d_0(s).$$

The leading amplitude on any constant lowest-degree interval must obey

$$E c''-2(n+1)E'c'+[k^2E-(n+1)E''-4(n+1)(n+2)L]c=0.$$

In particular, if the signed transverse curvatures obey $E\equiv0$ on an interval, then $L$ must vanish throughout it. Both curvatures can be nonzero, and the wall jets may vary arbitrarily in the axial direction subject to that signed relation. This gives a second geometry-only exclusion at sixty and 120 degrees.

For the calculation, axial differentiation at fixed $z_\perp$ is $\partial_s+\dot w\cdot\nabla_w$ with $\dot w=-b'(s)w^2+O(r^3)$. The transformed equation has the factor $|1+2bw+O(r^2)|^2$ multiplying $\partial_s^2+k^2$ in the physical variables. The relative-degree-one transverse term vanishes by nonresonance, and the relative-degree-two term is a multiple of $r^{n+2}\sin(n\theta)$. At relative degree three the forcing therefore consists of

$$
-4(c''+k^2c)\Re(be^{i\theta})\sin(n\theta)
+n\left[c\,\Im(b'' e^{i(n+1)\theta})+2c'\,\Im(b'e^{i(n+1)\theta})\right].
$$

For the first term the particular-solution denominators on the two angular modes $n+1,n-1$ are $4(n+2),8(n+1)$; the other terms have just the former denominator. Evaluating at each ray, dividing by $\cos(n\gamma)$, and removing the free degree-$n+3$ harmonic cosine between them gives

$$
Lc=\frac{E(c''+k^2c)}{4(n+1)(n+2)}
 -\frac{E'' c+2E'c'}{4(n+2)} ,
$$

equivalent to the stated transport equation. The axial harmonic-beam model above has constant $E$, zero $L$ when the exact chart is used, and $c''+k^2c=0$, so it also checks the curvature-dependent term.

**What worked.** A straight edge with fixed tangent faces retains an all-angle resonance test even when the higher wall jets vary along its length. **Where it stops.** A freely propagating axial phase can absorb the entire Helmholtz potential and support much more varied transverse curved arcs.

## 3. Nonnested shapes and exact rational-angle models

For instance, suppose the known smooth connected wall's complex normal-trace zero set consists of finitely many disjoint smooth simple closed curves with simple conormal zeros, and isolated additional points. On each zero curve assume there is a point where either $\Im(B/C)\ne0$ or $\tau_g\Im(C'/C)\ne0$. Then every equal-data $C^2$ rival with connected wall is nested with the true obstacle. Giving their common volume identifies the true obstacle in that class. Indeed a distinct nonnested pair has a nonempty compact one-dimensional exposed transverse switching set by [the common-core and contact argument](fiber-extrema.md). Every component lies in the given zero set and, by its local embedded dimension and compactness, must equal a whole one of the specified smooth loops. The two local obstructions exclude every such loop. It is equally sufficient to test only those unions of components that separate the true wall's regular points. No analyticity of the walls or geometric symmetry is needed.

The following exact three-dimensional Helmholtz fields show why rational angles or twist alone cannot give a universal local exclusion.

- For $\alpha=p\pi/q$, $\lambda^2=k^2-\sigma^2>0$, the field $e^{i\sigma z}[J_q(\lambda r)\sin(q\theta)+iJ_{2q}(\lambda r)\sin(2q\theta)]$ vanishes on both corresponding planes. Its leading phase rotates along the straight edge at rate $\sigma$.
- Take $0<|\tau|<k/(2q)$ and $\lambda_j=\sqrt{k^2-j^2\tau^2}$. Then $J_q(\lambda_qr)\sin(q(\theta-\tau z))+iJ_{2q}(\lambda_{2q}r)\sin(2q(\theta-\tau z))$ vanishes on the two smooth helicoids $\theta-\tau z=0,\alpha$ (extended through the axis with signed radius). The measured wall twist is $\tau$ and its leading phase is constant. Each summand solves Helmholtz by the radial Bessel equation and its axial factor. Both examples extend analytically across the axis because the azimuthal order equals the Bessel order, and their real components are independent.

These are local boundary-compatibility examples. They have no bounded scattering obstacle and do not satisfy the prescribed plane-wave-plus-outgoing condition at infinity.

**What worked.** Closed critical loops, which may disconnect a wall, can still be excluded as switching edges using either a transverse phase or a torsion-phase interaction. **Where it stops.** Nested rivals of unknown volume and loops passing both local criteria need other arguments.
