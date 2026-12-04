# A single-column test for nontrivial rotation or reflection characters

Let a fixed nonempty bounded \(C^2\) sound-soft obstacle \(W\subset\mathbb R^n\), \(n\ge2\), have connected exterior. Its material may have any number of components. Use one prescribed plane wave with direction \(d\) and the full complex far field \(F\). Normalize surface and group Haar measures to mass one in the norms and averages below.

For an affine isometry \(g x=Qx+a\), the outgoing field \(w(gx)\) has pattern
\[
 (T_gF)(\omega)=e^{ik a\cdot Q\omega}F(Q\omega).
\]
A pure character means \(T_gF=\chi(g)F\) for the isometries in a group, with \(|\chi(g)|=1\). The tests concern the measured outgoing field, even if the obstacle has no geometric symmetry.

## Experiment 1. Eliminate all candidate groups and centers with one cubic integral

Choose unit \(u,v\) with \(u\cdot v=-1/2\), so \(t=u+v\) is another unit vector. Define
\[
 B(F)=\int_{O(n)} F(Au)F(Av)\overline{F(At)}\,dA .
\]
Translation phases cancel pointwise since \(Au+Av=At\). Orthogonal changes of argument preserve Haar measure. Thus \(B(T_gF)=B(F)\) for every affine isometry. Also \(B(\lambda F)=\lambda B(F)\) for every \(|\lambda|=1\). Consequently \(B(F)\ne0\) excludes **every** exact nontrivial character under **any** affine isometry, even if its axis and location are unknown. In the plane the formula is just the circle average of \(F(\theta-\pi/3)F(\theta+\pi/3)\overline{F(\theta)}\). These three samples are receiver directions for the same fixed incidence.

The test gives a directly computable lower bound on distance in \(L^3(S^{n-1})\) to the union of all the nontrivial character spaces. Put \(M=\|F\|_3\). If \(B(G)=0\) and \(r=\|F-G\|_3\), expand the difference of the two triple products. Hölder's inequality on the group, whose three separate marginals on the sphere are uniform, gives
\[
 |B(F)|\le r(M^2+M\|G\|_3+\|G\|_3^2)\le (M+r)^3-M^3.
\]
Thus \(r\ge (M^3+|B(F)|)^{1/3}-M\). Any nonzero constant \(F\) passes the test.

**Frequency consequence.** With \(W,d\) fixed, the positive frequencies admitting *any* nontrivial spatial character of this one column lie in a locally finite set. Indeed \(B(F_k)\) is complex-valued real analytic on \(k>0\). For real \(k>0\) the exterior problem is uniquely solvable; a local analytic pullback by dilation to unit frequency or the analytic boundary integral formulation gives real analytic dependence. Green representation on a free enclosing sphere gives the same dependence in the uniform angular norm, so integration and conjugation preserve real analyticity. At low frequency there is a nonzero scalar \(s(k)\) such that \(F_k/s(k)\to1\) uniformly on the sphere. In dimensions \(n\ge3\), after dividing out the outgoing point-source factor, the leading far field is minus the Newtonian capacity. One verification uses the fixed-sphere static convergence of the exterior total field to the harmonic escape potential, with \(C^1\) convergence on a free sphere. In its Green formula the plane-wave receiver test tends uniformly to one and its derivative to zero, leaving the nonzero equilibrium flux. In dimension two use the logarithmic-capacity expansion with comparison obstacle empty. Thus \(B(F_k)/(|s(k)|^2s(k))\to1\). The real-analytic scalar cannot have a nonisolated zero on the positive axis. The symmetry group can vary with frequency in this conclusion. [Analytic dependence](../scratchpad/soft-affine-template-frequency-rigidity.md) · [Newtonian static convergence](../scratchpad/one-angle-ordered-capacity-all-dimensions.md) · [Logarithmic expansion](../scratchpad/planar-ordered-point-capacity-gap.md)

**What worked.** The momentum identity on a triple of receiver directions removes unknown translation phases before angular averaging. A single nonzero scalar excludes all candidate symmetries simultaneously, and low-frequency isotropy prevents its zeros from accumulating at any positive frequency.

**Where it stops.** A zero of the cubic integral can also result from cancellation without any symmetry. Isolation of exceptional frequencies does not exclude one preassigned zero.

## Experiment 2. Exact geometric and topological obstructions for disconnected solids

* For a finite group, translate coordinates to a shared fixed point (the average of an orbit) and remove the induced linear phase from \(F\). If \(Qd=d\), then \(F(d)\ne0\) forces \(\chi(g)=1\). The forward optical theorem gives this nonzero value, since the total scattering cross section is positive for a nonempty soft solid. The same argument applies to one finite-order isometry fixing the incidence vector.
* If the actual obstacle is invariant under a finite-order isometry \(g\), it cannot have a nontrivial scattered character for \(g\), regardless of its number of components. Indeed the physical exterior is invariant and connected, so Rellich and continuation propagate \(w(gx)=\chi(g)w(x)\) everywhere in it. On the whole boundary this forces \(e^{ikd\cdot(gx-x)}=\chi(g)\). If \(Q^\top d\ne d\), a nonzero real linear coordinate must be constant modulo \(2\pi\) on each connected boundary component, hence constant there. A compact smooth hypersurface without boundary cannot lie in an affine hyperplane of the same dimension: it would be both relatively open and compact there. If \(Q^\top d=d\), then \(d\cdot a=0\) using a fixed point of \(g\), and \(\chi(g)=1\).
* A zero-free \(F\) on \(S^{n-1}\) for \(n\ge3\) cannot have a nontrivial character of any finite-order isometry. After centering, lift its phase continuously on the simply connected sphere. The phase increment under \(Q\) is constant modulo \(2\pi\) and hence constant as a real number. Adding the increments around a full finite orbit gives zero, forcing \(\chi(g)=1\). Therefore \(\min_\omega|F(\omega)|\) is a lower bound on the uniform distance to continuous nontrivial finite-character patterns. On \(S^1\), the same reasoning holds for zero-free patterns of winding zero. More generally a zero-free pattern with winding \(m\) transforming under rotation by \(2\pi/q\) must have character \(e^{2\pi i m/q}\), by lifting around the circle. Multiplication by a translation phase has winding zero.

**What worked.** These arguments allow disconnected material at an arbitrary fixed frequency. Geometric invariance strengthens the stabilizer test to group elements moving the incident direction. **Where it stops.** An asymmetric disconnected obstacle can miss a mirror and occupy both sides. The [connected-obstacle reflection argument](flat-source-audit.md) does not automatically exclude an outgoing character there.

## Experiment 3. Physical disconnected arrays can approach nontrivial characters

In dimension three fix \(k\) and distinct centers \(c_j\). Take the disjoint union of balls of equal radius \(\epsilon>0\) at those centers. As \(\epsilon\downarrow0\) its one-wave soft far field satisfies, uniformly in \(\omega\),
\[
 F_\epsilon(\omega)=-\epsilon\sum_j e^{ikd\cdot c_j}e^{-ik\omega\cdot c_j}+O(\epsilon^2).
\]
For a direct check write the scattered field as \(\epsilon\sum_j\int_{S^2} \Phi_k(x-c_j-\epsilon s)h_j(s)\,dS\), \(\Phi_k(z)=e^{ik|z|}/(4\pi|z|)\). On each rescaled unit sphere the diagonal boundary operator tends in \(H^{-1/2}\to H^{1/2}\) norm to the unit-sphere Laplace single layer, with error \(O(\epsilon)\). Its kernel difference is a constant \(O(\epsilon)\) plus \(O(\epsilon^2|t-s|)\) with first derivatives in either variable bounded by \(C\epsilon^2\); the norm follows by interpolation of the \(L^2\to H^1\) bound and the dual one. The off-diagonal blocks are smooth and \(O(\epsilon)\). The static diagonal has spherical-harmonic eigenvalues \(1/(2l+1)\), so is invertible in these trace norms and takes the constant one to one. Bounded perturbation yields \(h_j=-e^{ikd\cdot c_j}+O(\epsilon)\) in \(H^{-1/2}\). Pairing against the smooth receiver phase gives the stated expansion with its common normalization.

For an odd mirror, take two centers \(\pm(\pi/(2k))d\) and the mirror perpendicular to \(d\) through the origin. The two incident phases are opposite and the leading angular sum is odd. For a genuinely complex rotation character, take three centers on an equilateral triangle in the \(xy\)-plane at angles \(0,2\pi/3,4\pi/3\), radius \(4\pi/(3\sqrt3 k)\), and \(d=e_y\). Their incident phases are \(1,e^{2\pi i/3},e^{4\pi i/3}\). The leading sum for the rotation by \(2\pi/3\) consequently transforms by \(e^{2\pi i/3}\). Both leading sums are nonzero, as their forward value is minus the number of centers after dividing by \(\epsilon\).

For each array, the distance to the indicated character subspace is \(O(\epsilon^2)\) in the uniform norm, while its column norm is comparable to \(\epsilon\). Yet no member has the exact nontrivial character, by geometric invariance in experiment 2.

**What worked.** A single traveling incident wave places the required phases at individual tiny balls. The example rules out a positive shape-independent *relative* separation from nontrivial character patterns at fixed \(k\), even for smooth, geometrically symmetric disconnected arrays.

**Where it stops.** Exact pure-character behavior belongs to the leading point-source sum. Finite balls carry higher-order modes, and their nonzero corrections matter for the exact inverse question.
