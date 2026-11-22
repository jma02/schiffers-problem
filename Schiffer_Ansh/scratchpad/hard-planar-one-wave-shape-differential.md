# One traveling wave detects every first-order deformation of a connected planar hard wall

Fix \(k>0\) and a prescribed unit vector \(d\in\mathbb R^2\). Let \(D\) be a nonempty bounded sound-hard solid with embedded \(C^2\) boundary and connected exterior. Write \(U=e^{ikd\cdot x}+U^s\) and \(F\) for its full complex far field in the convention \(U^s=r^{-1/2}e^{ikr}F(\theta)+O(r^{-3/2})\).

**Theorem.** If the wall is connected, the derivative of the one-wave far-field map has zero kernel on real normal velocities. In particular this holds at every frequency, without a size, curvature-sign, nonvanishing pressure, or real-analytic wall hypothesis. The statement concerns differentiable boundary motions, e.g. \(C^2\) ambient fields with \(C^1\) normal component. Tangential reparametrization does not change the shape.

If there are \(N\) purely hard wall components, the real kernel has dimension at most \(N-1\). Any invisible speed is nonzero with a fixed sign on each component on which it acts. Consequently the derivative detects every nonzero motion preserving the area of each component. It also detects *every* nonredundant infinitesimal affine motion of an arbitrary planar obstacle carrying any assignment of soft and hard component labels. In the last assertion each label is carried with its component.

## 1. A strictly positive one-wave flux

Take a unit vector \(e\perp d\). The field \(W=\partial_e U\) is outgoing: the incident term vanishes identically. Its far amplitude is \(ik(\theta\cdot e)F(\theta)\). Green's identity in the exterior with \(\nu\) pointing from material into fluid gives
\[
            \Im\int_{\partial D}\bar W\,\partial_\nu W\,ds
                = k^3\int_{S^1}(\theta\cdot e)^2|F(\theta)|^2\,d\theta>0.       \tag{1}
\]
A nonempty smooth hard solid cannot have \(F=0\), because then the incident plane alone would have zero conormal at a supporting point with normal \(d\). The far amplitude is analytic in the outgoing angle, so the right side is strictly positive.

Let \(s\) be arclength, \(\tau\) the oriented unit tangent, \(f=U|_{\partial D}\), \(a=e\cdot\nu,\ b=e\cdot\tau\), and prime mean arclength derivative. The hard wall gives
\[
 W=bf',\qquad \partial_\nu W=-(af')'-k^2 af.
\]
The first equality is the zero normal trace. The second follows by differentiating the trace in the tangent direction, using the Helmholtz equation for the normal-normal derivative, and including the derivative of the moving frame. It also follows in weak form from the translation boundary formula. Integration by parts on each closed component turns (1) into
\[
   \sum_{\Gamma}\int_{\Gamma}ab\,j_H\,ds
          = k^3\int_{S^1}(\theta\cdot e)^2|F(\theta)|^2\,d\theta,\qquad
   j_H=k^2\Im(\bar f f')-\Im(\overline{f'}f'').                              \tag{2}
\]
The curvature term multiplying \(|f'|^2\) is real. At \(C^2\) wall regularity (1) is a weak conormal pairing. Where \(f\) is \(C^2\) along the wall, (2) is the ordinary integral. The contradiction below only requires that classical interpretation on the hypothesized active components, where the kernel equation supplies it.

## 2. What invisibility requires on every active component

Under normal speed \(h\), the shape derivative field is outgoing and its hard-wall Neumann datum is \((hf')'+k^2hf\) with the obstacle outward convention. A zero far-field derivative therefore implies
\[
                           (hf')'+k^2hf=0 .                                  \tag{3}
\]
This is the established Neumann shape derivative, also obtained by differentiating the moved normal and the boundary condition. [Kress and Päivärinta, *On the Far Field in Obstacle Scattering*](https://doi.org/10.1137/S0036139997332257)

Taking the imaginary part against \(\bar f\) gives \((h\Im(\bar f f'))'=0\) distributionally. Its constant cannot be zero on a component with \(h\not\equiv0\). Indeed on an arc where \(h\ne0\), choose a smaller arc where \(f\ne0\); the contrary would give zero Cauchy data for the entire field. There \(\Im(\bar f f')=0\) makes the argument of \(f\) constant. A real quadrature would have both zero trace and zero conormal on this arc. Boundary and exterior unique continuation would then make that real quadrature identically zero, contrary to a traveling incident plane plus a decaying scattered field. The constant is thus nonzero, forcing \(h\) nowhere zero and of one sign on the entire connected component.

Equation (3) now upgrades \(hf'\) to \(C^1\) there; \(h\) is \(C^1\) and bounded away from zero, so \(f'\) is \(C^1\) there. The initial trace regularity \(f,f'\) continuous follows from local \(W^{2,p}\) regularity on a \(C^{1,1}\) boundary. Multiply (3) by \(\overline{f'}\) and take imaginary parts: \(h j_H=0\). Thus \(j_H\) vanishes on every active component. If all hard components were active, (2) would have zero left side, contradicting (1). For one hard component this already proves the theorem.

For \(N\) components a kernel vector is determined by the constants \(c_i=h\Im(\bar f f')\) of its active components, with \(c_i=0\) elsewhere. The resulting linear subspace of \(\mathbb R^N\) has no vector with every entry nonzero, so it lies in a coordinate hyperplane (or apply the dimension bound directly). In fact an entire component with nonzero term in (1) is fixed by every kernel vector. A nonzero invisible speed has nonzero integral on every component where it acts.

## 3. Consequences for finite changes and full planar shape libraries

For \(V(x)=Ax+b\), the normal volume flux on every filled component \(D_i\) is \(\int_{\partial D_i}V\cdot\nu=(\operatorname{tr}A)|D_i|\). If a soft wall is present, zero derivative already forces \(V\cdot\nu=0\) there by the soft conormal argument, so the trace of \(A\) is zero. In the purely hard case nonzero trace would act on every component, excluded above. Once the trace is zero, each hard component has mean-zero speed, hence is inactive. Only geometric stabilizer generators remain. This proves full affine differential injectivity for every planar labeled template.

At **any specified frequency and direction** the hard result gives a local Lipschitz inverse in every regular finite-dimensional manifold of connected planar hard shapes, using finitely many real angular measurements. Choose as many independent real linear observations as necessary to give an invertible finite-dimensional derivative; evaluations of real/imaginary far values suffice by independence of the analytic angular functions. Compact regular parameter families modulo actual redundancies have finite exact fibers. An infinite-dimensional Lipschitz inverse does not follow from this reasoning.

For arbitrary planar templates with unknown component labels, **distinct matching similarities of a fixed template have locally finite exceptional frequencies**. Allow every translation, orientation, reflection and scale independently. Apply the finite-dimensional analytic inverse argument to each of the finitely many labelings. On compact positive bands the known far exterior bounds every candidate: take several support normals positively spanning the plane with nonzero projection on \(d\), so at far support neither soft nor hard data can hold. A collapsing similarity has zero far field uniformly over its body-frame directions by the fixed-template small-scattering limit, incompatible with the nonzero true column. Small fixed labeled true shapes have the phase-lift containment property against all rivals. It forces a matching template to shrink too, where its own direction-uniform containment gives the reverse inclusion. Labels on coincident walls agree by Cauchy uniqueness. This supplies the low-frequency uniqueness seed required by the inverse argument. For arbitrary affine maps of purely hard or mixed templates, loss of rank to a screen requires a separate compactness argument. [Analytic inverse argument](soft-affine-template-frequency-rigidity.md) · [Low-frequency mixed estimates, §5](hard-frequency-invariant-walls.md)

## 4. Check against separated fields and local countercontrols

On a radius-\(a\) hard disk at \(d=(1,0)\), we computed \(f,f',f''\) from the modal coefficients \(\epsilon_n i^n 2i/[\pi ka(H_n^{(1)})'(ka)]\), where \(\epsilon_0=1,\epsilon_n=2\) for \(n\ge1\). The integral in (2) and the far intensity integral in (1) were computed independently, using separate boundary and far coefficients. At \(k=1\), both gave \(0.0002446561129\) for \(a=0.1\), \(2.375188632\) for \(a=2\), \(4.184725541\) at the first nonzero root of \(J_1\) to the displayed precision, and \(10.50782239\) for \(a=10\). [Plane-wave disk check](hard-planar-transverse-flux-check.py)

A local Helmholtz field of pure azimuthal degree \(m\ne0\) can instead have trace \(f=e^{im s/a}\) and zero normal derivative on the circle, choosing a real radial Bessel combination with derivative zero at \(a\). At \(ka=|m|\) its \(j_H\) vanishes identically and (3) holds for a constant nonzero speed. Such a field misses the measured strictly positive flux of a genuine single traveling plane plus outgoing radiation. This verifies why the boundary ODE alone cannot prove injectivity.

**What worked.** The derivative of the incident field in a transverse direction vanishes exactly. Its scattering part still radiates, producing a strictly positive number from the single column. An invisible hard-wall motion would force that number to vanish when it acts on the entire wall. This gives a fixed-frequency hard result even on nonanalytic and nonconvex walls.

**What remains.** Two separated connected hard solids could have the same exact data while each differential is injective. For several hard components, a general unconstrained motion supported on a strict subset is not ruled out by the total flux. The frequency result for full similarities leaves any isolated matching frequency undecided.

## 5. Recover the first-order displacement and identify the exact kernel on each component

Here assume the wall and motion are smooth enough for classical arclength derivatives. Suppose the domain is known and \(g=(hf')'+k^2hf\) is the boundary load of its measured far-field variation. For exact data it is determined by continuation of that outgoing variation to the known wall. This part reconstructs a *linearized motion*; measuring only the original column gives the injectivity theorem above.

Put \(J=\Im(\bar f f')\). For any real \(h\) the two scalar observations are
\[
           (hJ)'=\Im(\bar f g),\qquad h j_H=-\Im(\overline{f'}g).
\]
The zero set of \(J\) has empty relative interior by the same boundary Cauchy argument. On a single connected hard wall choose an arbitrary basepoint \(s_0\), set \(A(s)=\int_{s_0}^{s}\Im(\bar f g)\,ds\), and write \(hJ=C+A\). The integral around a full circuit must vanish. If \(J(s_0)=0\), then \(C=0\). There is also a global formula requiring no root search. Use \(a=e\cdot\nu,\ b=e\cdot\tau\) as before and \(P=k^3\int(\theta\cdot e)^2|F|^2>0\). From (2) and the two scalar observations,
\[
 C=-P^{-1}\int_\Gamma ab\{A j_H+J\,\Im(\overline{f'}g)\}\,ds .
\]
Recover \(h=(A+C)/J\) on the dense nonzero set and by continuity everywhere. The corresponding integral triangle inequality bounds \(\|hJ\|_\infty\le C_D\|g\|_{L^2}\) with a constant calculated from this wall and its original column. For a Lipschitz bound \(L\) on \(h\), let \(b(r)=\min_s\max_{\mathrm{dist}_\Gamma(s,t)\le r}|J(t)|>0\) for \(r>0\). Then \(\|h\|_\infty\le Lr+C_D\|g\|_{L^2}/b(r)\). On a real analytic wall with maximum vanishing order \(m\) among the finitely many zeros of \(J\), \(b(r)\ge c r^m\) at small \(r\). If \(J\) is nowhere zero use \(m=0\). These estimates are in the boundary-load norm; continuation from noisy far-angle data can be severely unstable.

For several hard walls, on each component with a zero of \(J\) the first identity already kills every kernel speed. Where \(J\) is nowhere zero the only possible kernel speed is a constant multiple of \(1/J\). It actually works precisely when \(j_H\) vanishes identically there: the two real linear forms \(w\mapsto\Im(\bar f w),\Im(\overline{f'}w)\) are independent when \(J\ne0\), and both annihilate \(g\). Thus in the smooth class the kernel is exactly the sum of these one-dimensional spaces, one per qualifying component. The positive right side of (2) excludes at least one such component in a purely hard obstacle. The same componentwise kernel characterization applies to hard parts of a mixed obstacle; any soft parts must have zero speed.

An immediate geometric consequence covers arbitrary planar motions preserving relative areas of the solid components to first order, including total size changes. If a soft wall is present, its first-order area change is zero for an invisible motion. In the all-hard case (2) supplies an inactive wall with the same property. A common relative rate therefore has to be zero, and each hard speed with zero area change vanishes. This extends finite-dimensional analytic inverse arguments to families that preserve all component area ratios while their individual shapes can deform.

### Quantitative test for a uniformly moving wall

For any smooth real normal speed with \(\min_\Gamma|h|\ge m>0\), the second scalar identity and (2) give
\[
 P=-\sum_\Gamma\int_\Gamma ab\,\Im(\overline{f'}g)/h,\qquad
 \|g\|_{L^2(\partial D)}\ \ge\ \frac{2mP}{\|f'\|_{L^2(\partial D)}} .
\]
Here \(|ab|\le1/2\). This holds for multiple wholly hard components even when different components move with opposite signs. The load estimate uses the original far intensity and the measured or continued wall trace. It applies to the entire expansion profile with no derivative of \(h\) in the lower bound.

We tested the explicit inverse independently on seven actual sound-hard disks. The imposed speed was \(0.3+\cos(3\theta)-0.6\sin(7\theta)\), so it changes sign. The boundary load came from the disk partial waves, its primitive from Fourier integration, and \(P\) from the separate outgoing modal coefficients. Three basepoints included a symmetry zero of \(J\) and ordinary points. On the grid where \(|J|\) exceeded one percent of its maximum, the largest height error was \(2.1\,10^{-12}\) across all seven radii \(0.1\le ka\le10\). The test omits nearly zero denominators when assessing height, as the conditional stability estimate requires. [Independent inverse experiment](hard-planar-linearized-inverse-check.py)

**What worked.** The radiation integral fixes the missing integration constant even when the basepoint has nonzero phase current. **What remains.** This experiment uses exact boundary loads and angular far coefficients. It does not quantify errors in the separate continuation of a noisy one-column variation to the wall.
