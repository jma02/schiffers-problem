# Ordering smooth one-wave candidates by their principal radii of curvature

In the plane fix any strictly convex analytic template \(T\) of positive curvature. Let \(D\) be a positively curved convex \(C^2\) body having both a nonanalytic boundary point and the following property. There is a single positive number \(r\) such that \(D\) is a Minkowski summand of \(rT\) and each open analytic component of its wall is part of a translate of \(rT\). A Minkowski summand means that \(D+L=rT\) for some compact convex \(L\). The analytic arcs can have varying curvature, as for an elliptical template. The location and number of arcs and the scale \(r\) are unknown.

**One traveling wave, at every positive frequency and direction, selects this unchanged \(D\) from the full list of matching nonanalytic positively curved convex candidates: it is the unique member minimizing**
\[
       r_T(K)=\max_{n\in S^1}\frac{\rho_K(n)}{\rho_T(n)} .
\]
Here \(\rho_K(n)\) is the radius of curvature at the point of outward normal \(n\). A rival in this comparison can have completely different analytic arcs. In particular, the one-wave map is injective on the entire class of references just described. If \(D\) has no analytic patch the same conclusion holds without the translate condition. In dimensions \(N\ge3\) the result holds for positively curved smooth convex bodies using the largest ratio of their normal radius forms. The proof below also allows principal radii of the template to vary with the direction. [Earlier convex-hull test from nonanalytic points](../Schiffer_Ansh/scratchpad/analytic-frequency-wall-lifting.md) · [Full one-wave finite list](finite-soft-fiber.md)

## The comparison in support coordinates

For a positively curved convex body \(J\), let \(h_J(n)=\max_{x\in J} n\cdot x\). Its radius form on the tangent space to the sphere is \(A_J=\nabla_S^2 h_J+h_J I\). Its eigenvalues are the principal radii of curvature. For \(N\ge2\) use
\[
 r_T(J)=\max_{|n|=1,\ 0\ne v\perp n}
             \frac{\langle A_J(n)v,v\rangle}{\langle A_T(n)v,v\rangle}.
\]
This is the least \(s\) for which \(J\) is a summand of \(sT\). In fact the degree-one homogeneous extension of \(s h_T-h_J\) has positive semidefinite Hessian off zero precisely when the radius forms are ordered. It is then convex also on lines through zero by approximation by lines missing zero, and is the support function of a compact convex set. Support functions add under Minkowski addition. This handles non-strict inequality at the minimum. If \(D\) has any analytic arc or patch, its radius form equals \(rA_T\) on that patch, so the scale in the hypothesis equals \(r_T(D)\).

Let \(S_D\) be the outward normals of all nonanalytic boundary points of \(D\). If a convex \(K\) has the same far field, the support point of \(D\) at every \(n\in S_D\) belongs to \(K\). Indeed the common exterior of two convex bodies is connected. At a missed wall point the native field of \(K\) would be analytic on a whole ball and its Dirichlet trace would vanish on the wall of \(D\) there. A nontrivial real quadrature gives a nonzero real-analytic Helmholtz germ. In two dimensions its leading harmonic has simple angular zeros, so a \(C^1\) wall with a tangent there lies along the unique analytic nodal branch of that tangent. In higher dimensions use the smooth-graph theorem of Malgrange for a \(C^\infty\) hypersurface germ contained in a nonzero analytic zero set. This gives
\[
                           h_D(n)\le h_K(n)\quad (n\in S_D).
\]
The same argument exchanges the two bodies. [Mark visibility and smooth-graph theorem](isolated-marks-and-singleton-one-wave-lists.md)

Suppose \(r_T(K)\le r_T(D)=r\). Set \(H_D=rh_T-h_D\) and \(H_K=rh_T-h_K\); both extend to sublinear support functions on \(\mathbb R^N\). Their ordering on \(S_D\) is \(H_K\le H_D\). On a connected component \(P\) of the remaining normal directions, the translate assumption gives \(H_D(n)=c\cdot n\). If the assumption is imposed locally instead, the translation is constant on the connected patch: the supporting point and normal on a strictly convex template determine the translation at each point, and translations on overlapping patches coincide.

The convex body with support \(H_D\) has interior. If it belonged to a proper affine subspace and had more than one point, support would be nondifferentiable at a direction perpendicular to that subspace. A singleton would instead make \(D\) a translate of the analytic \(rT\). At each \(n\in P\) this body has supporting point \(c\), by differentiating the support function there. Its normal cone at \(c\) lies uniformly in an open hemisphere: if it contains a ball of radius \(b>0\) about \(x_0\), then \((c-x_0)\cdot n\ge b\) on the closed set of its unit supporting normals at \(c\). The same hemisphere contains \(\overline P\). Follow any great circle through \(n\in P\) to the first exit in both directions. The two exit directions \(n_-,n_+\) are in \(S_D\), enclose an arc of length less than \(\pi\), and \(n=\lambda_- n_-+\lambda_+ n_+\) with positive coefficients. Consequently
\[
 H_K(n)\le\lambda_-H_K(n_-)+\lambda_+H_K(n_+)
       \le\lambda_-c\cdot n_-+\lambda_+c\cdot n_+=H_D(n).
\]
Thus \(D\subset K\). If \(S_D\) is already the whole sphere this containment follows immediately. Since \(K\) has at least one nonanalytic point, its visibility forces some point of \(\partial K\) to belong to \(D\). The nested smooth walls touch with the same outward normal there. The sound-soft same-side contact theorem gives equality near contact, and its propagation along their connected boundaries gives \(K=D\). It follows that every distinct matching nonanalytic candidate of the specified regularity and positive curvature has strictly larger \(r_T\). [Same-side contact and component propagation](../Schiffer_Ansh/scratchpad/contact-audit.md)

The same argument permits a totally ordered family of different analytic templates, with order given by Minkowski summand inclusion up to translation. If each candidate is a summand of its own template and its analytic patches are translates of that template, use the larger of the two templates in the proof; the candidate assigned to the smaller one is also its summand. Thus a single prescribed wave identifies the whole class even if the common radius profile is unknown within such a family. For example \(T_s=T_0+sT_1\) is an ordered family for \(s>0\), with no homothety required. For an elliptical fixed template in the plane one may include every actual ellipse as well, by the independent ellipse uniqueness theorem. [One wave for an ellipse against arbitrary rivals](../Schiffer_Ansh/scratchpad/soft-ellipse-all-k.md)

## Explicit smooth walls with analytic patches occupying almost every normal direction

Take \(T\) to be any analytic positively curved convex body in any dimension, and fix an axis. Construct a compact convex body \(L\) of revolution by prescribing its planar meridian curvature radius \(g(\theta)\), where \(\theta\) is normal angle from the axis. Choose \(g\ge0\), even and \(\pi\)-periodic, strictly positive in an arbitrarily narrow belt about \(\theta=\pi/2\pmod\pi\), zero off its closure, smooth everywhere and nowhere real analytic on any interval in the belt. For example multiply a smooth cutoff positive and analytic throughout the belt, flat at its endpoints, by \(2+\delta f(\theta)\), with \(\delta>0\) small and
\[
                 f(\theta)=\sum_{j\ge1}e^{-\sqrt{2^j}}\cos(2^j\theta).
\]
All derivative series converge. At a dyadic multiple of \(2\pi\) all sufficiently late cosine factors equal one. Its derivative of order \(2m\) at that point has absolute value at least \(e^{-C m}(c m^2)^{2m}-C_0^{2m}\) for large \(m\), by taking one tail frequency between \(m^2\) and \(2m^2\). The tail has common sign. This violates the analytic derivative bound, and dyadic points are dense.

Solve \(h''+h=g\) with the even, \(\pi\)-periodic solution (the first harmonics are absent). Its homogeneous extension is convex by the Hessian criterion, giving the support of a centrally symmetric planar convex body with interior. This body is symmetric about the chosen axis. Revolving its filled meridian in higher dimensions gives \(L\), with support \(h(\theta)\). In each polar cap the support equals a constant times \(\cos\theta\) by the zero right-hand side, evenness at the pole and smoothness. Hence it is smooth on the entire sphere, linear on the two caps, and its meridian restriction is nowhere analytic on an open interval of the belt because \(h+h''=g\) there.

For any \(r>0\) and all sufficiently small \(\epsilon>0\), \(h_D=rh_T-\epsilon h_L\) has positive definite radius form and defines a smooth convex body. Its two caps are translates of genuine patches of \(rT\), and all other open wall patches meeting the belt contain nonanalytic points. Here analyticity of a positively curved wall is equivalent to analyticity of its support in normal coordinates, by the analytic inverse function theorem for the Gauss map. Thus these are nonanalytic smooth bodies meeting the theorem, with variable-curvature analytic pieces when the template has such pieces. The analytic caps can occupy arbitrarily close to the full spherical measure of the normal directions. Dilations and translations of the candidates preserve the class. The measuring wave, the unknown scale and the competitors' eigenspectra play no role in the construction.

For unrestricted rivals a strictly enclosing analytic body can still evade the mark test. The proof supplies the stated ordering and the class uniqueness; it does not exclude such an analytic enclosure.
