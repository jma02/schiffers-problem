# Detecting a sound-hard wall from two gradients in three dimensions

Fix a nonempty admissible obstacle in \(\mathbb R^3\), any \(k>0\), and one incident direction \(d\). Put \(u=a+ib=e^{ikx\cdot d}+w\), \(X=\nabla a,\ Y=\nabla b\), and define on the physical exterior the real-analytic function
\[
 H=\det(X,Y,[X,Y]),\qquad [X,Y]=(X\cdot\nabla)Y-(Y\cdot\nabla)X .
\]

**Dichotomy.** \(H\) vanishes identically if and only if the generating obstacle is invariant under all rotations about some line parallel to \(d\). The line need not pass through the coordinate origin. For every physical datum there is a nonzero real-analytic scalar computed from the derivatives of the total field that vanishes on every exposed rival hard wall. Away from the rotation-symmetric case use \(H\). In the symmetric case use a nontrivial Cartesian component of \(X\wedge Y\).

**Consequences.** Every fixed real-analytic sound-hard obstacle in three dimensions is isolated among all admissible \(C^2\) competitors of its one-wave datum in the uniform signed-distance topology. It can have any number of boundary components. Among obstacles with **connected real-analytic boundary**, a single datum has only finitely many candidates that protrude past any fixed member of that class. In particular, within that class a prescribed volume gives finite ambiguity at every frequency. None of these statements ensures that a distant and strictly nested rival is impossible.

## Experiment 1. What does the bracket see at infinity?

On a regular surface across which \(u\) extends, a Neumann condition makes both \(X\) and \(Y\) tangent. Their flows preserve the surface, and so does their Lie bracket infinitesimally. Equivalently, on a \(C^2\) defining function \(f\), \(Xf=Yf=0\) on the surface implies \(X(Yf)-Y(Xf)=0\) there. Thus \(H\) vanishes on it. In particular this works on exposed parts of any rival wall in the given obstacle's exterior.

Suppose \(H\equiv0\). Choose \(d=e_z\), and use cylindrical coordinates \((\rho,\varphi,z)\), spherical radius \(r\), polar angle \(\theta\), \(s=\sin\theta,\ c=\cos\theta\). Write \(\tau=k(r-z)\). Let \(F(\theta,\varphi)\) be the measured far field with the convention \(w=e^{ikr}F/r+O(r^{-2})\). On a cap with \(0<\theta<\pi\) and \(F\ne0\), and on phase intervals with \(\operatorname{Im}(e^{i\tau}F)\) bounded away from zero, the projected gradients in the \((z,\rho)\) variables are independent at sufficiently large \(r\). Their two-dimensional span in physical space has a unique real annihilating form
\[
\beta=d\varphi+A\,dz+B\,d\rho .
\]
Use \([p,q]=\operatorname{Im}(\bar p q)\) for complex scalars in the calculations below. Put \(V_z=e^{-ikz}u_z,\ V_\rho=e^{-ikz}u_\rho,\ T=e^{-ikz}u_\varphi/\rho^2\). Since \(\beta(\nabla u)=0\),
\[
B=-[V_z,T]/[V_z,V_\rho],\qquad A=-[T,V_\rho]/[V_z,V_\rho].
\]
At a fixed angular point the incident and differentiated far-field expansions give
\[
 V_z=ik+O(r^{-1}),\quad V_\rho=ik s e^{i\tau}F/r+O(r^{-2}),\quad
 T=e^{i\tau}F_\varphi/(r^3s^2)+O(r^{-4}).
\]
In particular the leading denominator is \(k^2s\,\operatorname{Im}(e^{i\tau}F)/r\). The coefficients in the two quotients satisfy
\[
\begin{split}
 B&=r^{-2}B_2+r^{-3}B_3+O(r^{-4}),\quad
 B_2=\frac{\operatorname{Re}(e^{i\tau}F_\varphi)}
 {k s^3\,\operatorname{Im}(e^{i\tau}F)},\\
 A&=r^{-3}A_3+O(r^{-4}),\quad
 A_3=-\frac{\operatorname{Re}(\bar F_\varphi F)}
 {k s^2\,\operatorname{Im}(e^{i\tau}F)} .
\end{split}
\]
For fixed angles the coefficients, including \(B_3\), are rational functions of \(e^{i\tau},e^{-i\tau}\). These expansions may be differentiated: the outgoing representation on one enclosing sphere gives expansions of \(w\) by Taylor expansion of the free Green kernel and its source derivatives at \(1/r=0\) after removal of \(e^{ikr}/r\), uniformly with any fixed number of derivatives on compact angular charts. In particular at the required orders differentiating a factored remainder only costs the bounded fast phase derivative. The same holds for the quotients on the specified phase intervals.

Where these coordinates apply, \(H=0\) says precisely that \(\beta([X,Y])=0\), or that \(\ker\beta\) is closed under brackets. Taking the bracket of \(\partial_z-A\partial_\varphi\) and \(\partial_\rho-B\partial_\varphi\) gives
\[
\partial_z B-\partial_\rho A-A\partial_\varphi B+B\partial_\varphi A=0 .
\]
Here \(\partial_z r=c,\ \partial_z\theta=-s/r,\ \partial_z\tau=k(c-1)\) at fixed \(\rho,\varphi\). On successive radii tending to infinity along a fixed ray every admissible fast phase is attained. The coefficient of \(r^{-2}\) in the displayed identity therefore gives \(\partial_\tau B_2=0\). On writing \(F_\varphi/F=p+iq\), the numerator-to-denominator ratio in \(B_2\) is \(p\cot(\tau+\arg F)-q\). Thus \(p=\partial_\varphi\log|F|=0\). This already proves that any measurable azimuthal variation of intensity certifies a nontrivial \(H\).

The same calculation gives \(A_3=0,\ B_2=-\partial_\varphi\arg F/(ks^3)\). At order \(r^{-3}\) the identity becomes
\[
 -2cB_2-s\partial_\theta B_2+k(c-1)\partial_\tau B_3=0.
\]
As a rational trigonometric function, \(B_3\) has a meromorphic \(2\pi\)-periodic continuation in \(\tau\). Its derivative cannot be a nonzero constant on an interval: meromorphic continuation would make the derivative constant everywhere, and periodicity forces that constant to be zero. Hence \(\partial_\theta(s^2B_2)=0\).

The optical theorem gives \(F(d)\ne0\), since its imaginary part in this normalization is \(k(4\pi)^{-1}\int|F|^2\), and a nonempty hard obstacle has nonzero far field by testing the unscattered plane wave at a support maximum in direction \(d\). On a small forward cap choose a smooth argument \(f=\arg F\). We have shown that \((\partial_\varphi f)/\sin\theta\) is independent of \(\theta\) in the punctured cap. In local Cartesian sphere coordinates \((\omega_1,\omega_2)=(s\cos\varphi,s\sin\varphi)\) at the pole, let \(a_1,a_2\) be the two derivatives of \(f\) there. The limit at the pole of that quotient is \(-a_1\sin\varphi+a_2\cos\varphi\). The function
\[
 F(\omega)\exp[-i(a_1\omega_1+a_2\omega_2)]
\]
therefore has zero azimuthal derivative throughout the forward cap, using both the phase and modulus equations. Its analyticity on the sphere gives that invariance globally. This is the normalized far field for a transverse shift of origin by \(-(a_1,a_2,0)/k\). The [one-column symmetry theorem](zonal-data.md) now forces the actual obstacle, and every equal-data obstacle, to be a body of revolution about the resulting incident axis.

Conversely an axially symmetric obstacle about such an axis has an axially symmetric total field by uniqueness. Away from the axis both gradients and their brackets lie in each meridian plane, so \(H=0\) everywhere by continuity.

**What worked.** The first two orders of the Frobenius identity successively determine the azimuthal modulus and phase. The pole calculation is needed because a translation changes the observed phase and can move the symmetry axis off the original coordinate origin.

**Where it stops.** The essential use of two meridional coordinates and one angular coordinate is three-dimensional. The pure incident wave and abstract analytic kernels are insufficient here. The optical theorem and outgoing expansion apply to the physical total field.

## Experiment 2. Count possible walls in an analytic collar

In the axially symmetric branch, \(X\wedge Y\) cannot vanish identically in the exterior. Along a ray \(\omega\ne\pm d\) with \(F(\omega)\ne0\), its leading term is \(k^2 r^{-1}\operatorname{Im}(e^{ik(r-z)}F(\omega))d\wedge\omega\), nonzero along a sequence after multiplication by \(r\). Fix any Cartesian component nonzero somewhere. A competing axially symmetric wall away from the axis has meridional normal. Both meridional gradients are tangent to its meridian curve, and so their wedge vanishes there. Continuity gives the same at the axis. This produces an available nonzero analytic scalar \(h\) in both branches: \(h=H\) in the first case, the selected wedge component in the second.

Suppose the reference total field admits a single-valued real-analytic continuation through a collar of its entire boundary; this holds for a compact real-analytic Neumann wall by analytic elliptic boundary regularity and uniqueness of overlapping extensions. Choose a smaller closed collar inside that continuation region. For sufficiently small uniform signed-distance perturbations, every competitor's wall lies in this collar and its exterior is in the combined analytic domain consisting of the reference exterior and its continued collar. Rellich and unique continuation on the competitor's connected exterior identify its physical field with this continuation. The scalar \(h\) now vanishes on the competitor's *entire* boundary.

For a direct finite count, cover the compact collar with finitely many closed boxes in the continuation region whose interiors cover the collar. A locally finite real-analytic stratification of \(\{h=0\}\), compatible with the boxes and their boundaries, has just finitely many strata meeting this compact cover. Every stratum has dimension at most two since \(h\) is nontrivial throughout the connected continuation. Use the boxes to refine if needed. The two-dimensional strata are open in the zero set near each of their points, by the frontier condition. For any compact \(C^2\) candidate surface contained in the zero set, its intersection with each two-dimensional stratum is closed relative to the stratum, and also open by the equal-dimensional manifold charts. It is the union of the closures of the strata it contains: the finite union of lower-dimensional strata cannot contain an open part of a smooth surface, and compactness makes the surface closed. Thus finitely many surfaces can occur. Each whole boundary determines its bounded obstacle with connected exterior. A smaller signed-distance neighborhood excludes every other element of this finite list. This proves isolation of the fixed reference against all admissible rivals, including nearby obstacles with different topology. [Bierstone and Milman, *Semianalytic and subanalytic sets*](https://www.numdam.org/item/PMIHES_1988__67__5_0/)

In particular the fiber restricted to real-analytic obstacles is countable, including arbitrary numbers of components. Indeed all rivals have a common data-dependent enclosing ball by the oblique support argument in [the confinement experiment](reciprocity-and-confinement.md). Their signed distances on a slightly larger closed ball give a metric subspace of its separable continuous function space. Each reference is isolated in this relative topology by the collar argument. A discrete subset of a second-countable space is countable.

For a reference in the connected real-analytic-boundary class there are only finitely many *protruding* rivals in that class. On the compact truncated exterior of the reference, including its boundary, the same finite stratification applies because of the available collar. Every protruding rival has an exposed open boundary patch in the reference exterior, by the path-from-infinity argument in [the exposed-patches note](exposed-patches.md). That patch contains a relatively open piece of a two-dimensional stratum of \(\{h=0\}\). Unlike the collar proof, the rest of the rival need not lie in the continuation region. Its boundary is now assumed connected, closed and analytic. If such a boundary contains an open piece of a connected analytic stratum, it contains the entire stratum: its intersection with the stratum is a locally analytic zero set, and analytic continuation of its local defining equations propagates through limit points. Two such boundaries containing the same stratum therefore agree along an open patch and coincide globally by the same identity argument on the connected closed analytic hypersurfaces. There are only finitely many stratum labels. In any antichain of such candidates under inclusion all other members protrude past any one fixed member. Equal-volume distinct members form an antichain since proper inclusion of regular open sets gives a strictly positive volume difference.

**What worked.** Even strata where the two gradients are dependent or vanish cause no additional assumption on a rival. The analytic zero set has finitely many two-dimensional pieces in a compact continuation region, and lower-dimensional strata do not independently specify a smooth wall.

**Where it stops.** Analyticity of the reference supplies a compact collar for the counting argument; the far-field dichotomy itself requires only the original \(C^2\) assumptions. An infinite descending chain of nested analytic candidates could escape all fixed collars. Countability alone supplies no lower bound for the distance between distant candidates or for the volume of a Neumann disagreement.

## Experiment 3. Check the translation and bracket corrections

As an exact local field test use \(k=1\), \(d=e_z\), an incident wave \(e^{iz}\), and one outgoing monopole \(e^{i|x-p|}/|x-p|\) at \(p=(a,0,0)\). Its far field has phase \(-a\sin\theta\cos\varphi\). Every meridian plane about the shifted axis is preserved by the two gradient flows. The angle of \(x_\perp-p_\perp\) is a first integral there. Normalize its differential to have \(d\varphi\) coefficient one. The coefficients are exactly \(A=0\), \(B=-a\sin\varphi/(\rho^2-a\rho\cos\varphi)\), whose leading term is \(r^{-2}[-a\sin\varphi/\sin^2\theta]\) as predicted. Thus one cannot discard an angular far-field phase before testing for a translated rotation axis.

For comparison add a second monopole of strength \(0.7i\) at \(-p\) with \(a=0.7\). Their sum has non-axisymmetric intensity about \(e_z\) and nonzero \(H\) at the three test points. The largest absolute bracket determinant for the single translated source was \(2.85\cdot10^{-17}\); the values for both sources were approximately \(-0.01314,-0.07046,-0.03841\). The [reproducible test](hard_lie_check.py) differentiates the two explicit fields analytically and evaluates the resulting formulas.

**What worked.** An exact translated angle checks both the power of \(r\) and the azimuthal sign. **Where it stops.** These monopoles check the local differential calculation. They do not supply a hard obstacle satisfying a boundary condition.
