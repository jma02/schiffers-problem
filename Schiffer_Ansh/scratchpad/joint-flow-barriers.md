# Joint phase-current and amplitude-gradient barriers for a single planar plane wave

Put \(U=e^{ikd\cdot x}+U^s\), \(U^s=r^{-1/2}e^{ikr}(F(\omega)+O(r^{-1}))\), \(\omega=x/r\). Work in the actual connected exterior of a compact obstacle, for either homogeneous boundary condition. Take the two real vector fields \(J=\Im(\bar U\nabla U)\), \(A=\Re(\bar U\nabla U)=\tfrac12\nabla|U|^2\). The sign of \(\Im F(d)\) below refers to exactly this far-field normalization.

## 1. An accessibility criterion allowing any number and sign of simple vortices

Write \(U=a+ib\), \(W=\det(\nabla a,\nabla b)\), and define the closed exterior set
\[
 B=\{U=0\}\ \cup\ \{W=0,\ J\cdot\nabla W=0,\ A\cdot\nabla W=0\}.
\]
If every component of the open set \(E_D\setminus B\) meets the far exterior outside the common support enclosure for equal-data obstacles, every equal-data rival is contained in \(\bar D\). It suffices that every component be unbounded. The rival may be disconnected, and this one-sided test also applies with different candidate wall types.

Indeed every actual exposed boundary point of the unbounded common exterior inside \(E_D\) lies on a locally exposed rival wall arc. A small graph neighborhood on the rival's exterior side is connected and belongs to the common exterior. For a soft rival \(U=0\) on that arc. For a hard rival both real gradients are tangent, so \(W=0\) there and both its tangential derivatives by \(J,A\) vanish. The exposed boundary in \(E_D\) is therefore contained in \(B\). A path from infinity avoiding \(B\) cannot cross it. The set \(B\) has no open subset since \(W\) is nontrivial, as shown below, and \(U\) is nontrivial. Thus sufficiency follows by density of the union of the components. A common support enclosure is available at the single prescribed datum for either wall by the [oblique support-ray test](reciprocity-and-confinement.md).

At a nonzero point with \(W\ne0\) the two vector fields span the plane, since \(\det(J,A)=-|U|^2W\). At a rank-one point where \(J\cdot\nabla W\ne0\), the bracket \([J,A]\) is transverse to \(J\): when \(A=\alpha J\), \(J[\det(J,A)]=\det(J,[J,A])\). The corresponding assertion holds with \(A\) in place of \(J\). Hence ordinary first-order interference folds are passable under the two flows and their reversals even at points where the raw gradients fail to span. At a simple vortex \(W\ne0\), and the punctured neighborhood is one open orbit, while the vortex itself is a common equilibrium. It does not obstruct the connectivity test. In particular, if \(B\) is locally discrete the inclusion follows, independently of how many vortices of each sign occur. With identical sound-soft conditions, a nonanalytic germ on a connected true boundary also excludes a strictly nested rival, by [planar contact and nodal regularity](planar-hausdorff-nonzero.md); the analogous hard Jordan implication uses [the hard-wall germ theorem](hard-nested-vortex-pairs.md).

**What worked.** The criterion removes harmless rank failures using actual transverse derivatives, and permits arbitrary positive and negative simple vortices. Starting from all sufficiently remote free points allows a reflection line to divide the exterior into distinct unbounded components.

**Where it stops.** A common squared factor of \(W\) can make both derivative tests vanish on an arc that is passable by higher brackets. The stated test is sufficient and may keep such arcs.

## 2. All ordinary far-field interference fringes in an oblique sector are passable

On any closed angular subarc where \(F\ne0\) and \(\omega\ne\pm d\), large \(r\) gives uniformly
\[
                    |W|+|J\cdot\nabla W|\ge c r^{-1/2}.
\]
In fact, up to the fixed orientation sign, the leading terms are
\[
 W=k^2 r^{-1/2}(d\wedge\omega)\Im(e^{ik(r-d\cdot x)} F(\omega))+O(r^{-1}),
\]
\[
 J\cdot\nabla W=k^4 r^{-1/2}(d\wedge\omega)(d\cdot\omega-1)
                  \Re(e^{ik(r-d\cdot x)} F(\omega))+O(r^{-1}).
\]
These follow by differentiating the outgoing expansion through order two and using \(J=kd+O(r^{-1/2})\). Uniformity holds on the full fixed arc by the usual exterior Green representation. Analytic nonzero \(F\) has at most finitely many angular zeros. In particular \(W\) is nontrivial for a nonempty physical obstacle: vanishing \(F\) leaves the incident plane wave itself satisfying the wall condition, impossible for Dirichlet and at a support extremum for Neumann.

**What worked.** The derivative along the physical current is in oscillatory quadrature with the determinant, so their possible large-radius zeros in an oblique sector cannot coincide.

**Where it stops.** The coefficient degenerates along the incident axis. Axial ends require a different argument.

## 3. A backward-unbounded invariant end must be an exact straight reflection line

Fix coordinates \((x,y)\) along \((d,n)\), with \(n\) a perpendicular unit vector. A regular proper end invariant under \(J,A\) at sufficiently large distance is a graph \(y(x)\) with either \(x\to+\infty\) or \(x\to-\infty\), since \(J_x=k+O(r^{-1/2})\) is positive. Indeed its unit tangent is parallel to \(J\), so the oriented \(x\)-coordinate increases at boundedly positive arclength speed. Also \(|U|\) is bounded below. Joint tangency gives the complex Neumann equation
\[
                y'(x)=\frac{U_y}{U_x}(x,y(x))\in\mathbb R ,
\]
where \(|U_x|\ge k/2\). The outgoing differentiated expansion gives \(|U_y|\le C(1+|y|)r^{-3/2}\), because its leading radial factor is \(ik(y/r)U^s\). Integration of the differential inequality with \(r\ge|x|\) shows \(y(x)\) is bounded, tends to a finite \(b\), and \(y-b=O(|x|^{-1/2})\). In bounded transverse strips \(\partial_y(U_y/U_x)=O(|x|^{-3/2})\) uniformly, by the twice-differentiated expansion.

On the backward line \(x=-s\to-\infty\), the transverse numerator on the proposed asymptote has a full symbol of the form
\[
 e^{-iks}U_y(-s,b)\sim \sum_{m\ge0} A_m s^{-3/2-m}.
\]
This follows by expanding \(r=\sqrt{s^2+b^2}\) and the angle in the outgoing Hankel symbol; the incident transverse derivative is zero. Assume a first nonzero coefficient \(A_m\). Then \(U_y/U_x(-s,b)=(A_m/(ik))e^{2iks}s^{-3/2-m}+O(s^{-2-m})\). The ODE and transverse Lipschitz bound improve the line offset to \(y(-s)-b=O(s^{-1/2-m})\). For instance integrate backward from infinity, using the bounded integrating factor of the equation \(\delta'=g(x,b)+O(|x|^{-3/2}\delta)\), \(g=U_y/U_x\). Therefore evaluating \(g\) on the curve changes it by only \(O(s^{-2-m})\). Its imaginary part cannot vanish identically since the nonzero leading coefficient rotates with \(e^{2iks}\). This contradiction shows \(U_y(-s,b)=O(s^{-M})\) for every \(M\).

Recenter coordinates on \((0,b)\) and antisymmetrize the outgoing field by reflection in \(y=b\). Its far field is the odd part of \(\widetilde F(\omega)=e^{ikbn\cdot\omega}F(\omega)\). For an outgoing solution the polar asymptotic coefficients have the form \(r^{-1/2}e^{ikr}r^{-l}P_l(\partial_\vartheta^2)F_{\rm odd}\), where \(P_l\) has degree \(l\) and nonzero leading coefficient. Indeed writing \(v=r^{-1/2}e^{ikr}h\) in Helmholtz gives \(h_{rr}+2ik h_r+r^{-2}(h_{\vartheta\vartheta}+h/4)=0\); matching powers gives \(2ik(l+1)h_{l+1}=(\partial_\vartheta^2+l(l+1)+1/4)h_l\). Differentiated finite asymptotic expansions of all orders follow from the ordinary Hankel asymptotics of the compact source layer on a surrounding circle. On the backward axis the transverse derivative is \(-r^{-1}\partial_\vartheta\). Consequently superalgebraic transverse decay forces all odd angular derivatives of the odd far amplitude to vanish at \(\vartheta=\pi\), successively by the triangular coefficients. Its even derivatives already vanish there by odd symmetry. Real analyticity in angle then gives \(F_{\rm odd}=0\) identically. Rellich yields exact reflection symmetry of the outgoing field wherever the exterior reflected germs agree from infinity, in particular in the whole far region. Thus \(g(x,b)=0\) there. The differential inequality \(|\delta'|\le C|x|^{-3/2}|\delta|\), together with \(\delta\to0\) and integrability of its coefficient, forces \(\delta=0\) on the far end.

In particular a backward end requires
\[
 F(\sigma\omega)=e^{2ikb n\cdot\omega}F(\omega),\qquad
 \sigma\omega=\omega-2(n\cdot\omega)n.
\]
There is at most one possible offset for nonzero \(F\), by comparing this identity for two offsets on an open arc. A necessary fast check is \(\partial_n |F|^2(-d)=0\); even without using higher jets, \(ik b F(-d)+\partial_n F(-d)=0\) is forced. Thus asymmetric back amplitude excludes every such end.

**What worked.** A single incoming plane wave produces the rapidly rotating factor \(e^{2iks}\) at the backward axis. Its imaginary part tests every successive outgoing transverse coefficient regardless of the phase of \(F(-d)\).

**Where it stops.** This forces symmetry of the measured exterior field. Inferring the same symmetry of an arbitrary obstacle from that datum alone would require solving the corresponding equal-data comparison.

## 4. Forward rigidity under a scalar condition on the measured forward column

Suppose \(\Im F(d)\ne0\). Then a forward-unbounded regular joint invariant end is also the exact straight reflection line described in experiment 3. In particular a pattern without that reflection symmetry admits no unbounded joint invariant end in either direction.

With \(x\to+\infty\), \(t=x^{-1/2}\), and bounded \(y\), the numerator \(N=e^{-ikx}U_y/(ik)\) has a series in \(t^3,t^5,\ldots\). Its first coefficient is \(yF(d)+\partial_n F(d)/(ik)\). The denominator \(D=e^{-ikx}U_x/(ik)=1+F(d)t+O(t^3)\). These assertions follow from the same polar expansion and \(r-x=y^2/(2x)+O(x^{-3})\), uniformly with transverse derivatives. Hence \(\partial_yg=F(d)t^3+O(t^4)\) for \(g=N/D\). If \(N(x,b)\) has a first nonzero coefficient \(A t^{2m+3}\), then on the line
\[
          g(x,b)=A t^{2m+3}-F(d)A t^{2m+4}+O(t^{2m+5}).
\]
As in experiment 3 the ODE first gives \(y-b=O(t^{2m+1})\), hence \(y'=A t^{2m+3}+O(t^{2m+4})\). Reality forces \(A\in\mathbb R\). Integrating to the limiting offset gives \(y-b=-2A t^{2m+1}/(2m+1)+O(t^{2m+2})\). Evaluating \(g\) on the end, its next coefficient is consequently \(-F(d)A[1+2/(2m+1)]\). Its imaginary part cannot vanish under the hypothesis, so no first nonzero coefficient exists. Superalgebraic transverse decay along the forward axis yields exact reflection and a straight end by the same odd-jet and ODE argument.

**What worked.** The square-root outgoing decay creates a half-order term in the quotient that the incident transverse numerator does not possess. This replaces backward rapid oscillation at the forward axis.

**Where it stops.** When \(\Im F(d)=0\) this specific compatibility loses rank. No universal sign for this imaginary part in the stated physical normalization was used.

## 5. An exact compact barrier with the prescribed incident wave and arbitrarily small source support

Fix any circle of radius \(a>0\). Its actual sound-hard disk field for the prescribed traveling wave is, for \(d=(1,0)\),
\[
 U=e^{ikr\cos\vartheta}-\sum_{m\in\mathbb Z}i^m
      \frac{J_m'(ka)}{H_m^{(1)\prime}(ka)}H_m^{(1)}(kr)e^{im\vartheta} .
\]
This outgoing scattered series and its derivatives converge normally on every compact real annulus \(r>0\). Indeed the large positive order Bessel expansions bound a term by a polynomial in \(m\) times \((C_a/r)^m/m!\) on such an annulus, and negative orders reduce to positive ones. Its field is analytic through the circle, has the single specified incident wave, and satisfies \(\partial_rU=0\) there. Both \(J\) and \(A\) preserve this entire closed circle. Moreover for any \(0<\eta<a\), multiply only the scattered part by a smooth radial cutoff equal to zero at \(r\le\eta/2\) and one at \(r\ge\eta\). Applying \(\Delta+k^2\) gives a smooth compact source supported strictly inside the specified barrier, in \(\eta/2\le r\le\eta\), with precisely the same incident wave, exterior far column, and hard barrier at \(a\). The analogous exact soft circle uses \(J_m/H_m^{(1)}\), and both vectors vanish along its wall. The explicit sound-hard example works with nonvanishing wall trace for all sufficiently small \(ka\), by uniform convergence of its boundary Fourier series to 1 in that limit.

This construction also identifies a genuine failure of a *single* far seed in an actual physical obstacle exterior: for either disk its incidence axis is an exact reflection line, so both vectors are tangent to each of the two exterior axial rays. By local ODE uniqueness no orbit starting strictly above the axis can move to the lower half-plane. The full far region supplies seeds on both sides in experiment 1.

One can remove even the unbounded axial barriers while retaining a compact one. For the hard disk write \(x=ka\). In its forward pattern the factor multiplying \(-\sqrt{2/(\pi k)}e^{-i\pi/4}\) is \(\sum_{m\in\mathbb Z}J_m'(x)/H_m^{(1)\prime}(x)=-i\pi x^2/4+o(x^2)\): the orders zero and one contribute \(i\pi x^2/4\) and \(-i\pi x^2/4\), respectively, with order one counted twice. Thus \(\Im F(d)\ne0\) for a fixed sufficiently small positive \(ka\), and this persists by smooth shape continuity for sufficiently near circular ellipses. Choose a noncircular ellipse with neither principal axis parallel to \(d\). Its column cannot have the reflection property from experiment 3: its reflection in such a parallel line would have the identical pattern by covariance, contradicting the [hard ellipse uniqueness theorem](hard-ellipse-all-k.md), since the oblique ellipse has no such line of symmetry. Experiments 3–4 now rule out every unbounded joint barrier end, while the true ellipse is itself a compact joint barrier in its analytic continuation. The scattered field of the ellipse continues on the slit plane exterior to its focal segment via its exterior elliptic coordinates, as in the same theorem. By making the eccentricity sufficiently small the focal segment lies inside any prescribed \(B_{\eta/2}\) centered at the ellipse center with \(\eta<a\). An inner cutoff then gives a compact source inside \(B_\eta\) producing this asymmetric field, with its compact invariant curve and no unbounded invariant end. The field keeps the physical incident plane wave throughout.

**What worked.** Compact first-order barriers coexist with the exact one-wave incoming character and outgoing radiation even when all sources can be confined arbitrarily far inside the barrier relative to its radius. The unbounded-end argument cannot reach such circles by continuation along their own real integral curves.

**Where it stops.** The compact source obtained by the cutoff need not be the physical density of a smaller obstacle of the same boundary type. The construction establishes the failure of a flow-only or source-support-only contradiction, and makes no equal-obstacle-data claim.

## 6. Two-ended barriers require a reflected far field without any forward-phase hypothesis

The physical stream \(\Psi\) defined by \(\Psi_y=J_x,\ \Psi_x=-J_y\) is globally single valued in the actual exterior, including for several physical components: \(\operatorname{div}J=0\) and the flux of \(J\) across each soft or hard wall separately vanishes. It is constant along a joint invariant curve. For every sufficiently large \(|x|\) the whole vertical line \((x,y)\) is in the far field with \(J_x>k/2\), uniformly in \(y\). Consequently \(\Psi(x,\cdot)\) is strictly increasing and takes each real value exactly once. Two distinct regular graph ends on the same stream level cannot both go forward, or both go backward. Thus any connected common invariant set carrying two distinct proper regular far ends has one end in each direction. Experiment 3 gives the exact translated reflection symmetry without assuming anything on \(\Im F(d)\).

In particular an entirely real-analytic proper embedded joint barrier line in the obstacle exterior is the straight reflection line itself: its backward tail is straight, and the real-analytic identity theorem propagates the line equation on the connected curve. If the curve is known only as a connected invariant network, the conclusion about its backward tail and the full far column still holds, while passage through an interior simultaneous critical point need not select a unique branch merely from flow uniqueness. A connected observed barrier disjoint from all physical walls with two ends both tending to forward infinity is excluded even if \(\Im F(d)=0\).

**What worked.** Positivity of the far longitudinal current and zero flux on each physical component prohibit two graph ends on one side at a single stream value. This recovers an unconditional classification of two-ended analytic lines.

**Where it stops.** A compact level contour and an arc ending on the true obstacle never have to reach such a monotone far transverse line.
