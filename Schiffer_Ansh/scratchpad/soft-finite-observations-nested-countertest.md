# Strictly nested smooth obstacles with identical finite angular observations and extinction

Use three-dimensional sound-soft scattering, \(u=I+w\) and \(w=e^{ikr}F(\hat x)/r+O(r^{-2})\). Fix \(k>0\), a traveling incident direction \(d\), a nonempty smooth bounded connected obstacle \(D\) with connected exterior, and finitely many distinct directions \(\omega_j\ne d\). For **every sufficiently small prescribed excess volume** \(v>0\), there is a smooth bounded connected solid \(K\) with connected exterior and
\[
 \overline D\subset K,\qquad |K|=|D|+v,\qquad
 F_K(\omega_j;d)=F_D(\omega_j;d)\quad\hbox{for all }j,\qquad
 \Im F_K(d;d)=\Im F_D(d;d).                                           \tag{1}
\]
The optical theorem therefore gives exactly the same *whole integrated scattering cross-section*. The latter is a scalar involving all real observation angles. The construction does not claim equality of the full angular functions or of the real forward value. All choices are deterministic.

## Experiment 1. Use small additions to test angular observables at the original frequency

Set \(U(z;e)=u_D(z;e)\), and define a vector \(V(z)\in\mathbb R^{2m+1}\) by taking both real parts and imaginary parts of \(U(z;d)U(z;-\omega_j)\), and the single coordinate
\[
                      h(z)=\Im\!\left[U(z;d)U(z;-d)\right].
\]
Only the incident direction \(d\) is measured in (1). The other incidence solutions in this formula are mathematical auxiliary fields for constructing a physical example.

For distinct points \(z_i\) in the fluid add disjoint balls of radii \(\epsilon t_i\), with \(t_i\) in a fixed compact positive interval. If \(\mathcal M\) collects the readings in (1), then, uniformly in these parameters,
\[
 \frac{\mathcal M(D\cup\bigcup_i B_{\epsilon t_i}(z_i))-\mathcal M(D)}{\epsilon}
               =-\sum_i t_i V(z_i)+O(\epsilon).                       \tag{2}
\]
For details, use the outgoing Green function \(G_D(x,y)\) of the reference exterior, zero on the old wall and with fundamental singularity \(1/(4\pi|x-y|)\). Correct the total field by a sum of layers with this kernel on the tiny spheres. On each reference unit sphere write the density times area after rescaling as \(r_i\rho_i(\eta)\,dS_\eta\), \(r_i=\epsilon t_i\). The self-trace operator for the Coulomb singularity is now exactly the unit spherical Laplace single layer \(S_0\), whose spherical harmonic eigenvalues are \(1/(2\ell+1)\). It is invertible from \(H^{-1/2}\) to \(H^{1/2}\) and \(S_0 1=1\). The remaining self-kernel and the other separated blocks cost \(O(\epsilon)\) in these trace norms. For the diagonal this follows by Taylor expansion of \((e^{ikr_i|\xi-\eta|}-1)/(4\pi|\xi-\eta|)\) on the unit sphere, with leading constant \(O(r_i)\) and an \(O(r_i^2)|\xi-\eta|\) weakly regular remainder, plus the smooth regular part of \(G_D\) times \(r_i\). The off-diagonal kernels are smooth times \(r_\ell\). Thus a Neumann series gives \(\rho_i=-U(z_i;d)+O(\epsilon)\); integrals of each scaled density equal \(-4\pi r_i U(z_i;d)+O(\epsilon^2)\).

The far pattern of \(G_D(\cdot,z)\) in direction \(\omega\) is \(U(z;-\omega)/(4\pi)\). This mixed reciprocity follows by exterior Green's identity for this Green function and the plane-wave total; their wall terms vanish, the source gives \(U(z;-\omega)\), the two outgoing terms have zero bilinear flux, and the incident flux extracts \(4\pi G_D^\infty(\omega,z)\). Taylor expansion over the small spheres yields (2), with continuous dependence on positive radii. [Mixed reciprocity for obstacle scattering](https://oulurepo.oulu.fi/bitstream/handle/10024/37375/isbn951-42-6872-5.pdf?isAllowed=y&sequence=1)

**What worked.** Positive satellite radii yield controlled complex changes of the selected observations. **Limit.** A forward real change from a satellite far from \(D\) has leading sign fixed by \(U(z;d)U(z;-d)\to1\).

## Experiment 2. Obtain positive spanning and satisfy the equations exactly

In the exterior of every sufficiently large ball, zero belongs to the **interior** of the convex hull of the vectors \(V(z)\). To see this, a putative supporting nonzero real functional has leading expression
\[
    T(z)=\Re\sum_j c_j e^{iq_j\cdot z},\qquad q_j=k(d-\omega_j).
\]
The \(q_j\) are distinct and \(q_j\cdot d>0\), so there are no opposite pairs. If some \(c_j\ne0\), the average of \(T\) over growing centered cubes tends to zero while the average of \(T^2\) tends to \(\tfrac12\sum|c_j|^2>0\), by integrating individual characters. The actual functional differs by \(o(1)\) as \(|z|\to\infty\). Nonnegativity outside a fixed ball would imply \(T\ge-o(1)\). Boundedness and zero limiting mean would then force its squared mean to tend to zero, a contradiction.

It remains to consider \(h\) alone. The scattering of nonempty \(D\) is nonzero for a traveling wave, since otherwise its unit-modulus incident field would have zero wall trace. Pick \(n_0\in S^2\) with \(0<|n_0\cdot d|<1\) and \(A=F_D(n_0;d)\ne0\), by analyticity of the pattern. With \(B=F_D(n_0;-d)\), far expansion gives
\[
  r h(r n_0)=\Im\!\left[Ae^{ikr(1-n_0\cdot d)}+
                          Be^{ikr(1+n_0\cdot d)}\right]+O(r^{-1}).
\]
The two frequencies are positive and distinct. The same mean and squared-mean computation on growing intervals shows that the leading term attains both signs uniformly away from zero at arbitrarily large radii. Thus neither sign of \(h\) supports the family. In finite dimensions, separation now proves the claimed interior. Equivalently, choose finitely many points realizing both signs for every unit functional by compactness of the unit sphere of functionals. Perturb any repeated locations slightly if necessary, keeping the strict property.

Let \(A_0\) be the matrix with these finitely many \(V(z_i)\) as columns. Its rank is \(2m+1\), and it has a null vector \(t^0\) with all entries positive. For instance zero is interior to the convex hull, so for each column a small negative multiple of it is a convex combination of the columns. Add the resulting nonnegative null vectors. Put \(b(t)=(4\pi/3)\sum_i t_i^3\). The map \(t\mapsto(-A_0t,b(t))\) has surjective derivative at \(t^0\): the kernel direction \(t^0\) itself strictly increases \(b\). Restrict this map to a \((2m+2)\)-dimensional affine slice through \(t^0\) on which its derivative is an isomorphism. A sufficiently small closed parameter ball within the positive orthant has nonzero local Brouwer degree at \((0,b(t^0))\) and a positive gap on its boundary.

Set \(\epsilon=(v/b(t^0))^{1/3}\). For the disconnected additions the true vector of changes, normalized by \(\epsilon\) for the field and by \(\epsilon^3\) for volume, converges uniformly on this fixed parameter ball to \((-A_0t,b(t))\). The latter volume coordinate here is exact even before the limit. Homotopy invariance of degree gives an exact root for all small \(\epsilon\), including the independently prescribed volume increase.

**What worked.** The extinction coordinate tends to zero in the far spatial search while retaining both signs at its own next order. This allows it to be matched independently and simultaneously with all prescribed off-forward complex readings. **Limit.** An infinite dense list cannot be substituted in the finite-dimensional positive-spanning and degree argument.

## Experiment 3. Make the larger obstacle strictly contain the old one and remain connected

First fix \(\epsilon>0\) small enough for the preceding degree. Give \(D\) a sufficiently small outward parallel offset. Its physical column, for each point of the compact satellite parameter ball, converges uniformly to the old one as the offset decreases, by ordinary smooth-domain continuity and compactness of parameters with positive radii. The new volume perturbation also tends uniformly to zero at this fixed \(\epsilon\).

Join the offset solid to every satellite by finitely many mutually disjoint smooth embedded arcs except for permitted attachments to the offset solid, using a tree of connections in its exterior. In dimension three these arcs can be taken separated from unintended balls, with final radial segments into the chosen ball centers. Choose them disjoint from the other centers' fixed neighborhoods and attach at distinct smooth wall patches. For small tube radius, take smooth cylindrical neighborhoods, and round their junctions *outward* in shrinking neighborhoods of the attachments. This gives smooth bounded connected solids with connected exteriors. For example use one embedded disjoint tube attaching each satellite directly to the offset main body, smoothly blended into both components. An attachment between two different connected components does not create a complementary cavity. The construction varies continuously and smoothly with the ball radii on the fixed compact parameter set: choose fixed straight radial end segments, a common tube diameter below the minimum ball radius, and smooth their radius-dependent circular junctions in local graphs. The added volume beyond the disconnected configuration tends uniformly to zero as the tube radius decreases.

For completeness, the outgoing direct solutions converge to those of the disconnected configuration as these tube radii vanish. Each smooth compact curve in three dimensions has zero local \(H^1\) capacity by logarithmic cutoffs in two transverse dimensions. On a fixed measuring ball the zero-extended Dirichlet spaces converge in the two Mosco directions. Weak limits vanish in the interiors of the limiting solid and balls, hence have zero traces there by smoothness. To recover a compact smooth test avoiding those solids, multiply by one minus a small-energy cutoff near the connecting curves and smooth if needed. Fixed tests have positive distance from the limiting original components; junction rounding retreats into those components and the curve neighborhoods. This proof also works on any sequence of varying radius parameters converging within the compact ball. With the outgoing sphere Dirichlet-to-Neumann condition, normalize a hypothetical unbounded sequence in \(H^1\). Each normalized weak limit solves the outgoing homogeneous limiting problem by the recovering tests and has to vanish by uniqueness in the connected exterior. Strong \(L^2\) compactness and Cauchy convergence on a free outer collar force the gradients to vanish by the real energy identity, a contradiction. The bounded physical solutions therefore converge on all free exterior compacts by uniqueness and interior estimates, including their far fields by the outer Green representation. This argument by subsequences gives uniform convergence over the compact parameters for fixed \(\epsilon\) and offset. Smooth-continuity for positive widths gives continuous parameter maps for degree. [Dependence on smooth obstacle parameters](https://arxiv.org/abs/2110.05393)

Choose the offset and tube width so small that all normalized measurement and volume changes remain within half the degree boundary gap on the parameter ball. Its resulting exact root proves (1) with strict geometric inclusion and with the prescribed larger volume. No bound on the diameter of \(K\) uniform over observation lists is asserted.

**What worked.** Polar connecting curves and a smaller outward offset preserve the finite-dimensional root under connected smoothing. This produces genuine strictly nested soft obstacles for actual one-wave observations and integrated cross-section. **Limit.** The physical conormal on the two walls need not match for unmeasured directions. The full-data nested problem asks for precisely that stronger compatibility.
