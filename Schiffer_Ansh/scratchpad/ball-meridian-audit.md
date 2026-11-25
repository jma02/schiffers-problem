# From a complex zero meridian to all sound-soft competitors of the ball

Scale to \(k=1\), center a sound-soft three-dimensional ball at zero, and write \(r=|x|,\ s=x\cdot d,\ t=1/r,\ b=s/r\), where \(d\) is the one prescribed incident direction. The conclusion of the [complex trace proof](sphere-trace-audit.md) that every common-zero component has constant \(t\) implies uniqueness of this ball against **every** bounded admissible \(C^2\) sound-soft competitor at **every positive frequency**. No extra hypothesis on the competitor's geometry, location or components is needed.

## Experiment 1. Treat every point of a competing soft boundary

The explicit outgoing sphere field \(U\) extends real analytically to \(\mathbb R^3\setminus\{0\}\). If \(K\) gives its far field, Rellich's lemma identifies the two fields on a common far exterior. The rival exterior \(E_K\) is open and connected, and deleting the single point zero still leaves it path connected in dimension three (detour locally around the point). Unique continuation therefore identifies its physical field with \(U\) on the whole punctured exterior. Continuity gives \(U=0\) on every rival wall point away from the center.

Off the incident axis, the meridian projection \(x\mapsto(t,b)\) has rank two and one-dimensional kernel, the azimuthal rotation direction. On the two-dimensional tangent plane of any rival boundary its restriction has rank at least one. Rank two at even one point would give an open meridian set of zeros, contradicting real analytic continuation to the far exterior, where the total field is nonzero somewhere. Thus its rank on the wall is exactly one. By the constant rank theorem the local image of every sufficiently small wall patch is a nontrivial \(C^2\) real arc in \((t,b)\), with \(t>0,\ -1<b<1\). This reduction does not require a separate axial-symmetry result for \(K\).

The scaled meridian field is \(e^{ib/t}+te^{i/t}A(t,b)\), with \(A\) entire. Its conjugate reflection \(U^\#\) is holomorphic for \(t\ne0\). Both vanish on the arc. It therefore lies in the analytic set \(H=1-t^2AA^\#=0\), with \(H(0,b)=1\). The reduced zero set of \(H\) in \(\mathbb C^2\) is a complex curve with locally discrete singular points and intersections of distinct components. A positive-length subarc lies in the smooth locus of one irreducible component. On its normalization the one-variable identity theorem implies both holomorphic fields vanish along the whole component, which cannot meet \(t=0\). An entire vertical fiber \(b=b_0\) would contradict \(H(0,b_0)=1\); independently, on the real physical arc \(b=b_0\) the varying positive radius and real analyticity would force \(U(r,b_0)=0\) at all positive radii, contrary to the unit incident modulus and \(O(1/r)\) scattered decay. This disposes of constant-direction meridians without any regular projection assumption at their endpoints.

For a component with constant \(t\), the real radius \(R>0\) is fixed and \(b\) varies on a nontrivial interval. Analyticity in direction makes the Dirichlet trace zero on the whole sphere of radius \(R\). If \(R\ne a\), with true scaled radius \(a\), each spherical coefficient solves the radial equation with zero values at both \(a,R\). The radial energy identity forces all coefficients of degrees \(l\) with \(l(l+1)>\max(a,R)^2\) to vanish identically there. Each has a nonzero regular incident part and an outgoing Hankel part, whose Wronskian is nonzero. This is impossible. Thus \(R=a\). [Separated field and large-degree argument](soft-ball-algebraic-meridian.md)

If a rival wall had any off-axis point with \(r\ne a\), the entire argument could be run on an open patch where \(r\ne a\). It would produce the impossible fixed-radius subarc just considered, by the complex trace theorem. Hence all off-axis wall points lie on \(S_a\). Those points are dense in the wall, since an open hypersurface patch cannot lie in a line. Thus \(\partial K\subset S_a\), also excluding a center point on the wall. Each compact nonempty boundary component contained in the sphere is relatively open in it by equal-dimensional embedding, and closed by compactness. Therefore \(\partial K=S_a\). Boundedness and regular one-sided local boundary charts give \(K=B_a\). The empty obstacle cannot give the sphere datum, since the incident wave alone is nowhere zero.

**What worked.** Rank of the meridian projection and regularity of analytic curves reduce every off-axis part of every competitor to a common complex zero branch. A wall cannot be supported on the axis, and exact spherical modes identify the only constant-radius branch. **Scope.** The geometric argument also works in higher dimensions with angular kernel of dimension \(n-2\) and a sphere of dimension \(n-1\); the complex trace theorem must be applicable to the corresponding outgoing representation.

## Experiment 2. Eliminate the incident exponential on a competing hard meridian

For the spherical Neumann field, take \(A\) now from its outgoing Neumann partial waves and \(E=e^{i(s-r)}\). In the following \(U_r,U_s\) denote derivatives in \((r,s)\) at the other variable fixed. Put
\[
c=(i-t)A-t^2 A_t-bt A_b,\qquad d=A_b,
\qquad U_r=e^{ir}t c,\qquad U_s=e^{ir}(iE+t^2d).
\]
By [the zonal-column symmetry criterion](zonal-data.md), any rival is axisymmetric. On any off-axis meridian arc the Neumann conditions for \(U\) and its conjugate imply \(J=U_rU_s^\#-U_s U_r^\#=0\), where the reflection is in the two complex variables and agrees with conjugation on the real arc. Consequently
\[
P(t,b,E)=-ic-ic^\#E^2+t^2(cd^\#-dc^\#)E=EJ/t=0.
\]
The corresponding analytic scalar vanishes on the entire real arc, and \(\nabla U\) is tangent to it in the meridional plane. Thus \(\nabla U\cdot\nabla P=0\) along it, where \(P\) is evaluated at the actual exponential. The formal derivative operators on polynomials in an independent variable \(E\) are
\[
\mathscr D_r=-t^2\partial_t-bt\partial_b-iE\partial_E,\qquad
\mathscr D_s=t\partial_b+iE\partial_E .
\]
The second polynomial is therefore
\[
Q=(tc+b(iE+t^2d))\mathscr D_rP+(btc+iE+t^2d)\mathscr D_sP.
\]
The entire resultant \(H_N(t,b)=\operatorname{Res}_E(P,Q)\) vanishes along the projected physical meridian. It is a nonzero entire function: with \(F(b)=A(0,b)\), at \(t=0\) one has
\[
P(0,b,E)=F(b)-F^\#(b)E^2,\qquad Q(0,b,E)=(b-1)E^2P_E(0,b,E).
\]
For \(b\ne1\) with \(F(b)F^\#(b)\ne0\), these have their full degrees two and three and no common finite or infinite root. Such \(b\) exist since \(F\) is nontrivial. The resultant is therefore nonzero there. Its growth bound is \(\log^+|H_N|\le C(1+|t|)(1+|b|)\) by the spherical Hankel polynomial bounds on \(A\), the same bounds on fixed-order derivatives by Cauchy estimates, and the fixed-size Sylvester determinant.

On an irreducible component through a physical arc, the evaluated \(P,Q\) vanish identically off \(t=0\) by continuation, after choosing a nonsingular subarc. If \(c\) vanishes identically on the physical arc, \(U_r=0\) there. Unless \(U_s\) also vanishes identically, the gradient is parallel to the incident axis, making the invariant off-axis meridian a segment parallel to that axis. This is a cylinder, excluded by the [hard algebraic meridian result](hard-sphere-algebraic.md). If both vanish on an arc the total trace is constant with zero Neumann trace, and a nontrivial real phase projection has zero Cauchy data, contrary to the traveling wave. Thus \(P\) is not identically the zero polynomial along any prospective nonalgebraic branch.

In fact the physical component cannot acquire a finite-\(b\) point at \(t=0\). If it did, locally parameterize a normalized branch at that point. The quadratic polynomial \(P\) implies the actual holomorphic exponential \(E\) is meromorphic there after finite ramification (or directly by polynomial root bounds using the leading nonvanishing coefficient with a finite-order zero). Therefore \((b-1)/t\) cannot have a pole, since its exponential would have an essential singularity. Thus \(b\to1\) and \(s-r=(b-1)/t\) stays bounded. The full normal condition and its reflected version also propagate along the component away from ramification, using the meridional tangent derivative to express the conormal as in the hard algebraic proof. Near this local Puiseux place they first force \(s-r\to0\), then \(F(1)=\overline{F(1)}\), contradicted by the strict forward optical theorem. This last argument only uses the local Puiseux place and the two continued normal conditions, both available here. [Forward-place calculation](hard-sphere-algebraic.md)

**What worked.** Two vanishing quantities on a hard meridian yield a nontrivial entire resultant in \((t,b)\), and the forward optical phase prevents the physical component reaching \(t=0\) at any finite direction. **Where the moment argument stops.** The two extreme coefficients of \(P\) are \(c\) and \(c^\#\). Polynomial upper bounds on \(\log^+|c|,\log^+|c^\#|\) do not bound their reciprocals at a root. Thus the sound-soft estimate on \(|\Im((b-1)/t)|=|\log|E||\) does not yet follow for hard components.
