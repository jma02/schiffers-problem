# Planar single-wave experiments

The frequency is arbitrary and positive. The incoming field is one complex plane wave. Let \(G\) denote the unbounded component of the common exterior. For equal far fields, Rellich's lemma and unique continuation give \(u_1=u_2\) on \(G\).

## 1. Can two smooth boundaries touch and then separate?

**Result.** Suppose two bounded planar \(C^2\) Jordan domains lie in the same closed half-plane and both boundaries contain the same point on its bounding line. For either fixed boundary condition, equality of the single-wave far fields implies equality of the domains. The supporting point and line are additional geometric information. The conclusion also holds when the domains are nested and their boundaries touch. There is no wavelength or size restriction.

**A one-sided expansion.** Choose coordinates at a boundary point so that the tangent is the \(x\)-axis, the exterior is locally above the boundary graph, and the point is the origin. For a real phase component \(v=\operatorname{Re}(a u)\), \(a\ne0\), arranged to vanish at the origin, there is an integer \(n\ge1\) and a real \(c\ne0\) such that, up to the boundary on the exterior side,

\[
 v(z)=P_n(z)+o(|z|^n),\qquad
 \nabla v(z)=\nabla P_n(z)+o(|z|^{n-1}),\qquad z=x+iy.
\]

Here \(P_n=c\operatorname{Re}(z^n)\) for Neumann and \(P_n=c\operatorname{Im}(z^n)\) for Dirichlet. In the Neumann case choose \(a\) to make \(\operatorname{Re}(a u(0))=0\). In the Dirichlet case any \(a\ne0\) will do. No such phase component can vanish identically in an exterior open set. Otherwise unique continuation makes it zero in the connected exterior, whereas along a sequence of faraway points \(x=t d\), the real part of \(a e^{ikt}\) equals \(|a|\) and the scattered field tends to zero.

To prove the expansion, flatten the boundary by a conformal map \(F\) from a half-disk. One can close a small piece of the exterior to a smooth Jordan domain before applying boundary regularity of the Riemann map. The chart and inverse are \(C^{1,\alpha}\) up to the open boundary segment for \(0<\alpha<1\), with nonzero derivative. The equation for \(v\circ F\) has coefficient \(k^2|F'|^2\) in place of \(k^2\). Even reflection for Neumann and odd reflection for Dirichlet, with even reflection of the coefficient, give a full-disk weak solution with bounded potential. The leading harmonic polynomial and gradient estimates follow from Theorem 2.1(a,b) of Helffer, Hoffmann-Ostenhof and Terracini at a critical zero. At a regular zero, first-order differentiability and continuity of the gradient suffice. Reflection parity determines the cosine or sine, and the derivative of \(F\) at the origin is a similarity carrying the real axis into the tangent. This gives the expansion in physical coordinates. The source proves the interior expansion and explains conformal boundary flattening in its proof of Theorem 2.3. [Published paper, pp. 106–108](https://www.numdam.org/item/10.1016/j.anihpc.2007.07.004.pdf)

**A local contact lemma.** Suppose both boundary graphs \(y=f_1(x), f_2(x)\) satisfy \(f_i(0)=f'_i(0)=0\), both interiors are below the graphs, and the small region above both graphs belongs to \(G\). Then the graphs agree in a neighborhood of zero.

Consider a putative positive gap \(f_2(b)>f_1(b)\) with \(b>0\) arbitrarily small. Use the field \(v\) of obstacle 1. It satisfies the boundary condition on the lower wall by definition and on the upper wall because that wall is exposed to \(G\). On the strip between the graphs \(y=o(x)\) as \(x\downarrow0\), uniformly over the strip. In the hard case take \(c>0\) by changing the field's sign. The expansion gives \(v>0\) and \(v_x>0\) throughout the strip for all sufficiently small positive \(x\).

Let \(a\ge0\) be the left endpoint of the component of \(\{x>0:f_2(x)>f_1(x)\}\) containing \(b\). Integrate the Helmholtz equation on the strip from \(a\) to \(b\). The normal derivatives on both walls vanish, so

\[
 \int_{f_1(b)}^{f_2(b)} v_x(b,y)\,dy
   =-k^2\int_a^b\int_{f_1(x)}^{f_2(x)}v(x,y)\,dy\,dx.
\]

One obtains this identity first on \((a+\epsilon,b)\). The left face shrinks to zero length as \(\epsilon\downarrow0\) and the gradient is bounded. The left side of the displayed identity is positive and the right side is negative. In the soft case \(v_y\) has a strict sign throughout the vertical segment at \(b\), while \(v\) vanishes at both endpoints, also impossible. Interchange the candidates for a negative gap and reverse the \(x\) direction to handle the other side of the origin. This permits infinitely many changes of which graph is uppermost.

**Propagation.** Let \(S\subset\partial D_1\) be the points where both boundaries have the same local arc and interior side and the small common exterior beside that arc lies in \(G\). A shared supporting point gives a nonempty \(S\) by the lemma, since the free half-plane connects the local upper region to infinity. An internal tangency of nested obstacles gives the same start because the outside of the larger obstacle is connected. The set \(S\) is open in \(\partial D_1\). At any limit point of \(S\), the point belongs to both compact boundaries, and the tangents and interior sides agree by continuity. In a small graph box, the region above both graphs is connected and meets \(G\) through the coincident arcs. The lemma therefore puts the limit point in \(S\). Connectedness gives \(S=\partial D_1\). This makes \(\partial D_1\) both open and closed in \(\partial D_2\) as well. The Jordan domains coincide.

**What worked.** Rotating the phase to produce a zero at contact restores a nonzero leading harmonic term even at a critical point. The signs of the field and its forward derivative rule out a narrowing Neumann strip. Local equality then extends along the whole connected boundary.

**Where this stops.** Equal data do not provide a shared support point by this argument. Strictly nested disjoint boundaries and transverse crossings require different arguments. For a disconnected obstacle the propagation step identifies the connected boundary component reached from the contact.

## 2. Can the same argument handle transverse intersections?

Let \(p\in\partial D_1\cap\partial D_2\) be an exposed transverse crossing in the plane. The local common exterior sector is assumed to lie in \(G\). Choose the arc of the second curve lying in the exterior of the first and bordering that sector. Write \(\theta\in(0,\pi)\) for the angle of its tangent ray with the positive first tangent, taking the first exterior as the upper side. The expansion in Experiment 1 is valid in the exterior of obstacle 1 with its origin at \(p\).

* For a hard obstacle the normal derivative of the phase component vanishes on the second arc. Divide this derivative by \(r^{n-1}\) and take the limit on the arc. The angular derivative of \(c\cos(n\theta)\) is zero, so \(\sin(n\theta)=0\).
* For a soft obstacle divide the zero trace on the second arc by \(r^n\). This also gives \(\sin(n\theta)=0\).

**What worked.** An exposed transverse crossing at an irrational multiple of \(\pi\) suffices to distinguish two \(C^2\) candidates from one wave, for either condition. If \(\theta/\pi=p_0/q_0\) in lowest terms, the vanishing order of the chosen component is divisible by \(q_0\). The proof uses one-sided expansions and permits curved interfaces.

**Where this stops.** Rational angles do occur for local solutions. For example, \(J_n(kr)\cos(n\theta)\) has zero angular derivative along rays separated by \(\pi/n\). Even two real-linearly independent components are locally compatible. The function \(J_0(kr)+iJ_n(kr)\cos(n\theta)\) has Neumann data zero on both rays. These local fields lack the required plane-wave scattering behavior at infinity.

## 3. Can conservation of the phase current rule out a second hard wall?

Let \(E\) be a connected, bounded Lipschitz region of disagreement lying in the exterior of one candidate. Assume its total field \(u\) has homogeneous Neumann data on \(\partial E\) in the weak sense, is \(C^1\) up to the boundary, is nonzero throughout \(\overline E\), and has zero phase winding around each hole. A shell between strictly nested smooth Jordan obstacles with equal data meets the geometric and trace hypotheses. Nonvanishing and winding must still be checked. For simply connected \(E\) the winding requirement is automatic.

There is a single-valued phase \(\phi\) with \(u=\rho e^{i\phi}\), \(\rho>0\). The current \(J=\operatorname{Im}(\overline u\nabla u)=\rho^2\nabla\phi\) is divergence-free and has zero normal trace. In this Lipschitz setting with nonzero trace up to the boundary the phase lifts locally up to the boundary and belongs to \(H^1(E)\). Integration against \(\phi\) gives \(\int_E\rho^2|\nabla\phi|^2=0\). The phase is constant, which contradicts the exterior plane-wave asymptotic by unique continuation as in Experiment 1.

**What worked.** A simply connected regular disagreement region forces a zero of the complex field in its closure. A smooth nested shell must contain such a zero in its closure or carry nonzero phase winding.

**Where this stops.** Angular modes \(u=R(r)e^{in\theta}\), \(n\ne0\), can be nonvanishing throughout an annular Neumann eigendomain. Take the first radial Neumann mode with angular index \(n\) on any positive-radius annulus. Sturm–Liouville theory gives a strictly positive radial eigenfunction including its endpoints. Its phase winds \(n\) times. This directly tests the global-lift assumption. The annular eigenfunction lacks the required exterior plane wave.

## 4. What does the tangential current say for infinitesimal perturbations?

This calculation concerns normal shape derivatives for a smooth planar sound-hard obstacle. Write \(s\) for arclength, \(U=u|_{\partial D}\) and \(h\) for a real normal displacement. If its far-field derivative is zero, Rellich and the Neumann shape derivative formula imply

\[
 (h U')'+k^2h U=0.
\]

The formula for planar Neumann data is also given in Section 4.4.3 of Hohage's thesis. [Hohage, equation (4.74) and following](https://num.math.uni-goettingen.de/hohage/diss.pdf)

Multiplication by \(\overline U\) and taking the imaginary part yields \((hW)'=0\), where \(W=\operatorname{Im}(\overline U U')\). The zero set of \(W\) has empty interior on every boundary component. Indeed, on an interval where \(W=0\), some smaller interval has nonvanishing \(U\), else \(u\) has zero Cauchy data there. Its phase is constant on that smaller interval. A suitable real phase component then has both zero trace and zero normal derivative, so extending this component as zero across the interval and applying unique continuation gives a contradiction.

**What worked.** On each component where \(W\) has at least one zero, every invisible normal displacement vanishes. At most one real degree of freedom in the linearized kernel survives on each other component, since there \(h=C/W\). A connected obstacle symmetric about a line parallel to the incident direction has points of zero tangential derivative at its intersections with that line where the tangent is perpendicular to it. For a smooth reflection-invariant Jordan domain such points exist, for instance at an endpoint of the intersection of its interior with the symmetry axis. Thus the derivative is injective at a disk, and more generally at these symmetric obstacles.

**Where this stops.** Even an injective shape derivative in this infinite-dimensional inverse problem does not supply global injectivity. A zero-free \(W\) passes this necessary test, and a putative displacement \(C/W\) would also have to satisfy the real part of the displayed shape equation.

## 5. Is the phase rotation at tangential contact essential?

Set \(k=1\) and use the exact real Helmholtz solution \(w(x,y)=\cos x+2\cos y\). Its zero-normal-derivative curves include \(y=0\) and, for every \(C>0\), the analytic graph

\[
 y_C(x)=2\arctan\!\big(C\tan^2(x/2)\big).
\]

Indeed \(y'_C\sin x=2\sin y_C\), precisely the condition \((-y_C',1)\cdot\nabla w=0\). The graphs have second-order contact with \(y=0\) at zero and enclose a local gap. On that gap for small \(x>0\), \(w>0\) and \(w_x<0\). Consequently the outgoing vertical-face flux has the sign demanded by the Helmholtz volume integral. The contact contradiction in Experiment 1 cannot be recovered from this single real field.

**What worked.** The exact identity exhibits smooth Neumann walls with a tangential split for a standing wave. The standard-library script [hard_tangent_test.py](hard_tangent_test.py) also checked 100 locations on each of three graphs. The largest absolute residual of the unnormalized normal derivative was \(4.17\times10^{-17}\) or smaller.

**Where this stops.** This standing wave has fixed phase. Each nontrivial real projection is nonzero at the contact. A single incident complex plane wave plus a radiating exterior field has the phase freedom used in Experiment 1, so the local example does not extend to that scattering configuration.

## 6. A local nonlinear Neumann result in any dimension

**Result.** Fix a hard obstacle \(D_0\) with compact \(C^3\) boundary \(\Gamma\) and connected exterior in \(\mathbb R^N\), \(N\ge2\). Suppose its single-wave total field \(u_0\) is nonzero on \(\Gamma\) and \(u_0/|u_0|\) has a continuous real phase there, meaning \(u_0/|u_0|=e^{i\phi_0}\) for a continuous real-valued \(\phi_0\). In a sufficiently small \(C^2\) neighborhood of zero in normal graph coordinates over \(\Gamma\), the one-wave far-field map is injective. In two dimensions the phase condition is zero winding on each boundary component. It follows from nonvanishing alone on simply connected boundary components in higher dimensions.

**Persistence in a collar.** By shrinking the width, \(u_0\) is bounded away from zero and admits a phase on a closed outer collar of \(\Gamma\). For small \(C^2\) normal graph displacements \(h\), the corresponding fields, pulled back by the graph diffeomorphisms, converge uniformly to \(u_0\) on a slightly thinner collar as \(h\to0\). Thus for all such \(h\), \(u_h\) has a single-valued phase on its outer collar of uniform positive width. Indeed, the quotient of the pulled-back field by \(u_0\) lies in a disk about 1 of radius less than 1 and has its principal logarithm.

Here is one justification of the continuity used above. Extend each normal graph displacement to a diffeomorphism that is the identity away from a fixed tube and tends to the identity in \(C^1\). Truncate the scattering problem on a fixed sphere with the exact outgoing Dirichlet-to-Neumann condition. On pullback the principal coefficient matrices tend uniformly to the identity and the volume weights to 1. The fixed outer boundary term and incident-wave forcing are independent of \(h\). The variational operators consequently converge in norm from \(H^1\) to its dual, and bounded invertibility at zero gives convergence of the pulled-back solutions in \(H^1\). Uniform convergence on the collar follows from equicontinuity and this \(H^1\) convergence. For equicontinuity, flatten the fixed boundary in finitely many charts and reflect each real component evenly across the flat boundary. The reflected real elliptic equations have uniformly bounded zeroth-order coefficients, bounded principal coefficients and common ellipticity bounds. The conormal Neumann condition gives the weak reflection, reversing the signs of the mixed tangential-normal entries. The local boundedness and interior Hölder estimates for such equations give uniform Hölder bounds from the uniform local \(L^2\) bounds. Interior charts away from \(\Gamma\) use the same estimates directly. The variational argument for acoustic domain dependence appears in Hohage, Theorems 1.15 and 1.17. [Hohage's thesis](https://num.math.uni-goettingen.de/hohage/diss.pdf)

**Excluding two graphs.** Use fixed tubular coordinates \((p,t)\), with \(t\) increasing outward. Consider two small normal heights \(h_1,h_2\) with equal data, and put \(H=\max(h_1,h_2)\). The exterior of their union is the exterior of the Lipschitz normal graph \(H\) and is connected. Indeed, for a small height the usual cutoff displacement in the \(t\) coordinate is a homeomorphism, so the graph exterior is homeomorphic to the connected exterior of \(D_0\). The fields agree above \(H\). Fix a constant outer face \(t=c\) so that both thin collars from \(h_j\) to \(c\) lie in the respective neighborhoods of nonvanishing and single-valued phase.

Set \(J_1=\operatorname{Im}(\overline u_1\nabla u_1)\) and \(Z_1=\phi_1J_1\). Then \(\operatorname{div} Z_1=|u_1|^2|\nabla\phi_1|^2\). Apply the divergence theorem on each of the collars \(h_1<t<c\) and \(H<t<c\). The flux across the lower face is zero in each case. On the mask where \(H=h_1\) this follows from the true condition for \(u_1\). Where \(H=h_2>h_1\) it follows from equality immediately above \(H\) and the true condition for \(u_2\). The normals agree almost everywhere on the set of coincident heights since the gradients of two differentiable functions agree almost everywhere on their equality set. Both collars are Lipschitz even if the boundaries have an infinite number of contacts. The divergence theorem applies by weak Green's formula, or by approximation from the interior since the field and its gradient extend continuously to the boundary and \(\operatorname{div} Z_1\) is bounded.

Subtract the identities. Their outer-face fluxes cancel, giving

\[
 \int_{\{h_1<t<H\}} |u_1|^2|\nabla\phi_1|^2\,dx=0 .
\]

Any point with \(h_2>h_1\) would produce an open set of constant phase, impossible by the plane-wave asymptotic and unique continuation. Therefore \(h_2\le h_1\). Exchanging labels proves equality.

**What worked.** The comparison gives nonlinear local uniqueness when the boundary phase condition holds. Taking the difference of integrals on two full Lipschitz collars handles arbitrarily complicated intersections of nearby candidates.

**Where this stops.** Uniform nonvanishing and a phase lift on an outer collar need independent justification for each reference obstacle. The graph neighborhood and its width are local, and the argument does not establish those conditions throughout the region swept out by a distant competitor.

**Further test.** Even without a phase lift, subtracting the two collar Green identities with a smooth test function gives zero integral of \(\nabla u_1\cdot\nabla\psi-k^2u_1\psi\) over the positive gap. If unequal graph pairs with equal data approach a smooth planar reference and their pulled-back fields converge in \(C^1\), the normalized gap areas have a subsequence whose projections on the reference curve converge to a probability measure \(\mu\). Taking tests constant in the normal coordinate yields the necessary distributional equation \((U'\mu)'+k^2U\mu=0\). This connects nonlinear comparison to the tangential equation from Experiment 4 and leaves open whether concentration at a simultaneous zero of \(U\) and \(U'\) can occur.
