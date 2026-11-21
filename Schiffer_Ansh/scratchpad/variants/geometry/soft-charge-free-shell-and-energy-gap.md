# Hidden intensity and closed phase defects behind a measured soft wall

Fix one incident plane wave in three dimensions, one positive frequency and the complex far-field column \(F\), normalized by outgoing asymptotics \(e^{ikr}F/r\). The first experiment gives a lower bound from these data alone. The countermodels then distinguish information at a wall from phase periods in the room behind it.

## 1. A positive intensity price for omitting each maximal wall component

Let \(A\) be the intrinsic exterior reached along nonzero paths of the total field from infinity, \(R=\operatorname{int}\bar A\), and \(H=\mathbb R^3\setminus R\). Suppose \(H\) has an ordinary compact \(C^2\) wall. Then \(D_H=\operatorname{int}H\) is itself a physical generator and contains all other generator closures up to its boundary. Its exterior total \(U_H\) is known from the one column. Any distinct generator \(D\) omits an entire connected wall component \(\Gamma\) of \(H\), meaning \(\Gamma\cap\bar D=\varnothing\). Indeed contact from inside would propagate the whole component by the soft contact theorem. If all components were shared, exterior connectedness fills the same solid. [Largest weak solid](../../soft-reachable-boundary-and-vortices.md) and [soft contact theorem](../../cusp.md).

For each \(\Gamma\) choose one point where \(q=\partial_\nu U_H\ne0\), with the normal pointing out of \(H\); such points exist in each open wall patch by Cauchy uniqueness and the incident wave at infinity. Test the measured exterior germ for analytic extension through a neighborhood of the point. If extension fails, **every candidate must retain that entire component** since the field of any omitting candidate would extend across it from the exterior.

For any component passing the extension test, choose a smaller patch \(P_\Gamma\), a phase \(|\gamma|=1\) and \(q_0>0\) with \(\Re(\gamma q)\ge q_0\) on the patch. Choose \(\delta_\Gamma>0\) from the continuation neighborhood such that its derivative along the original outward normals on that entire inward collar has real part after phase rotation at least \(q_0/2\). Shrink the patch and thickness so that the normal coordinate Jacobian is at least \(1/2\). Use disjoint collars for distinct components. With \(s\) denoting positive inward distance, the continued field \(U\) satisfies \(|U(p-s\nu)|\ge q_0s/2\) there.

For every generator omitting \(\Gamma\) this whole open collar is in its exterior and is governed by the measured continuation. The compact wall is disjoint from that solid, so the ray starts freely with the right field, and a first encounter further inside the collar would require a zero of this strictly nonzero continuation. It follows that

\[
 \int_{D_H\setminus\bar D}|U_D|^2\,dx
 \ \ge\sum_{\Gamma\ {\rm omitted}} e_\Gamma,\qquad
 e_\Gamma=\frac{|P_\Gamma|q_0^2\delta_\Gamma^3}{24}>0 .
\]

Taking the actual integrals of the continued intensity over the certified collars improves the constants. There are finitely many \(\Gamma\). All ingredients on the right are determined by the one column, without access to the rival, a common enclosing ball or a second frequency. If no component passes the continuation test, the candidate is unique. Otherwise the minimum price over the passing components is a uniform positive lower bound for every strictly smaller candidate, including candidates omitting multiple components.

There is a directly normalized consequence for a hypothetical additional frequency measurement. Write \(Z=\partial_k F_D-\partial_k F_{D_H}\) at the same original frequency. The nested Green identity gives

\[
 4\pi Z(d)-2ik\int_{\mathbb S^2}Z\bar F
      =2k\int_{D_H\setminus\bar D}|U_D|^2,\qquad
 \|Z\|_\infty\ge
 \frac{2k\sum_{\Gamma\ {\rm omitted}}e_\Gamma}
      {4\pi+2k\|F\|_{L^1(\mathbb S^2)}} .
\]

The gap is obtained from \(F\); measuring the derivative to use it for identification is extra information. [Time-delay identity](../../stress.md).

**What worked.** Except at the initial true zero, an inward collar is protected by nonvanishing. Its intensity gives an absolute, data-normalized lower bound for all generators omitting that component. **Limit.** The bound is one-sided. An upper bound on unobserved room intensity does not follow from this argument.

### The same test on a possibly singular maximal wall

Even without assuming that \(H\) is admissible, call a connected component of the ordinary one-sided \(C^2\) locus of \(\partial R\) a face. Every physical candidate either contains a whole face in its wall or misses the whole face. Indeed the candidate lies in \(H\); at a point of face contact its graph lies below the face graph with a common tangent. The cusp contact proof is local: the candidate's physical field exists in any putative gap and vanishes on the candidate wall and on the face, the latter by agreement from \(R\). The moving-center Dirichlet argument in the cited contact theorem thus forbids such gaps at contact. The intersection with the face is relatively closed and, by local agreement, relatively open. On any two-sided continued patch of an omitted face with nonzero conormal the same collar bound \(e_P\) applies. For any selected finitely many disjoint collar windows their prices add when the corresponding faces are omitted. A face containing even one germ through which the measured exterior field fails to extend analytically can never be omitted.

These face tests witness *every* physical generator with an open hidden region, even if the maximal wall has junctions. If \(E_D\ne R\), regular openness of \(R\) and openness of \(E_D\) give a point of \(E_D\setminus\bar R\) with \(U_D\ne0\). Join it to infinity by a compact path from a far seed in \(E_D\). Perturb the path to cross the regular hypersurfaces of \(\{\Re U_D=0\}\) transversely, avoiding its real-analytic singular strata of codimension at least two. It can also avoid the lower-dimensional strata on which \(\Re U_D\) and \(\Im U_D\) vanish simultaneously without a common hypersurface germ. The finite-path construction uses a compact subset of the true exterior and a locally finite analytic stratification. [Detailed path argument](../../connected-field.md). At the first crossing leading from the unbounded nonzero chamber into a different chamber, the regular real zero hypersurface must be a common analytic zero sheet: a smaller-dimensional common zero locus there would leave a path between its two sides. On this sheet the total has nonzero conormal for some projection. Locally one side is \(A\), and the other is a distinct nonzero chamber. Hence this sheet is on an ordinary face of \(\partial R\), missed by \(D\), with measured analytic continuation through it. In particular, if every regular face of \(\partial R\) has a nonremovable germ, *every* physical generator has \(E_D=R\) and there is just one. This test requires no advance regularity assumption on the rest of \(\partial R\).

## 2. Boundary charge can vanish while all the vortices close inside a room

Work first with a concentric spherical shell \(a<r<1\). Its second radial Dirichlet eigenfunction is \(v(r)=\sin(k(r-a))/r,\ k=2\pi/(1-a)\). Choose \(a\) so that this equals the first degree-three radial eigenfrequency. Indeed the scaled eigenvalue \((1-a)^2\lambda_{3,1}\) is the first Dirichlet eigenvalue on \(0<t<1\) for

\[
 -\frac{d^2}{dt^2}+\frac{12}{(t+a/(1-a))^2}.
\]

It decreases strictly and with negative derivative for \(0<a<1\), from the first squared degree-three ball zero to \(\pi^2\); the endpoint limits follow by the min-max principle and approximation by compactly supported functions. The degree-three first zero exceeds \(2\pi\): \(j_3(2\pi)>0\) by its sine/cosine formula, and the *second* zero is strictly greater than \(2\pi\) by comparison with degree zero. Hence the crossing with \(4\pi^2\) exists and is transverse. No other degree or radial rank has this eigenvalue, since degree is strictly increasing at each radial rank and all second nonradial eigenvalues are above the second radial one.

For the positive annular degree-three radial factor \(w(r)\), the complex Dirichlet eigenfunction

\[
 V=v(r)+i\,w(r)P_3(\cos\theta)
\]

has nonvanishing conormal with single-valued phase on **both** walls. Its real conormal is constant and nonzero on each. All common interior zeros lie where \(r=(1+a)/2\) and \(P_3(\cos\theta)=0\), giving three disjoint circles carrying nonzero integer meridional winding. The simple radial and angular zeros make each crossing in its meridian disk transverse. No vortex intersects either wall, and both independent real phases satisfy the same Dirichlet eigenvalue equation.

**What worked.** A radial excited mode supplies a whole interior nodal sphere but a zero-free real conormal on both walls. A degenerate angular mode produces closed interior vortices without changing that property. **Limit.** The exactly concentric example has zero vector translation pressures, whereas a physical plane-wave column has strictly nonzero real momentum transfer. The next experiment repairs this discrepancy.

## 3. Also match the physical outer sphere's two translation-pressure vectors

In the following shell model the outer boundary stays the unit sphere. An axisymmetric smooth deformation of the inner boundary, still strictly inside it, preserves an eigenfield whose conormal has a global phase and never vanishes on either wall. Its two complex/Hermitian translational stresses **agree exactly with the actual one-wave far-field stresses of this same outer sphere at the same frequency**. The model tests necessary conditions. It makes no assertion that the shell eigenfunction satisfies all the Cauchy data of that sphere.

Let \(L=\int\nu|q|^2\,dS,\ B=\int\nu q^2\,dS\), with \(q=\partial_\nu U\) and solid outward normals on each of the two walls. The vectors on the inner and outer walls agree for a Dirichlet shell eigenfield by translation invariance of the stress tensor. On the physical soft ball and axial incidence \(d=e_z\), both are axial and \(L_z<0\). [Exact far-field pressure formulas](../../nested-contact-and-pressure.md).

**Splitting the incidental mode.** Starting from experiment 2, first give the inner wall the radial graph \(r=a+\delta P_2(\cos\theta)\), then translate this whole inner solid by \(\tau e_z\). All walls are smooth analytic, and for sufficiently small parameters the inner solid is strictly convex, rotational and symmetric about its translated equatorial plane. At \(\tau=0\) retain the axisymmetric even radial branch \(v\) and the lowest azimuthal cosine-3 branch \(w\). They are simple in their respective symmetry sectors at \(\delta=0\). Smooth variation of \(a\) along the equality of these two branches is possible for small \(\delta\) by the strict scaled crossing derivative in experiment 2. At \(\delta\ne0\) sufficiently small this eigenvalue is also simple in the full axisymmetric sector of \(v\). The only other axisymmetric eigenfunction in the original cluster has spherical degree three and azimuthal index zero and is odd in \(z\). At the sphere the eigenvalue derivative for a \(P_2\) displacement of the inner wall is a common positive radial factor times \(\int P_2 |Y_{3m}|^2\) for a normalized degree-three mode. This angular average is \((12-3m^2)/45\), by the elementary three-term recurrence for multiplication by \(\cos\theta\). In particular the \(m=0\) and \(m=3\) angular branches split to first order; changing the mean radius affects both angular branches equally to first order. The radial branch was tuned to the \(m=3\) one. The neighboring odd \(m=0\) branch therefore stays at distance comparable to \(|\delta|\). Other azimuthal sectors never couple to \(v\).

Now fix a small nonzero \(\delta\). The branches \(v,w\) continue analytically in \(a,\tau\) within their respective azimuthal sectors; this follows by smooth analytic pullback to a fixed annulus and the isolated finite-rank spectral projection. Retune \(a=a(\delta,\tau)\) by their still transverse crossing. Reflection sends \(\tau\) to \(-\tau\), so this adjusted radius is even in \(\tau\). The \(v\) mode retains conormal of strict, constant real sign on each whole wall by successive \(C^1\) continuity first in \(\delta\), then in \(\tau\).

**Sign for the radial branch.** For a purely translated concentric inner sphere, at fixed mean \(a\), compute the axis derivative of \(L_v\) at zero displacement. The translating normal derivative of the radial eigenfunction has the form \([h'(a)+v''(a)]\cos\theta\) on that inner sphere. Here the regular shape derivative \(h(r)\cos\theta\) solves the degree-one radial equation with \(h(a)=-v'(a)\), \(h(1)=0\); the eigenvalue has zero first derivative by parity. Then \(\tilde h=h+v'\) solves that same radial equation with \(\tilde h(a)=0,\ \tilde h(1)=v'(1)\). Define

\[
 Q_1(r)= j_1(ka)y_1(kr)-y_1(ka)j_1(kr).
\]

It satisfies \(Q'_1(a)=1/(ka^2)>0\). For the \(n\)-th radial state, \(k(1-a)=n\pi\), the explicit spherical functions yield \(Q_1(1)=(-1)^{n+1}n\pi/((ka)^2 k^2)\), while \(v'(1)=(-1)^n k\). Thus \(\tilde h'(a)=Q'_1(a)v'(1)/Q_1(1)<0\). As \(v'(a)=k/a>0\),

\[
 \left.\frac{d}{d\tau}L_{v,z}\right|_0
 =2a^2v'(a)\tilde h'(a)\int_{\mathbb S^2}\cos^2\theta\,d\omega<0 .
\]

Normalization of the eigenfunction cannot change the sign. At the crossing any first-order addition of the coincident degree-three mode contributes zero to this displayed integral by angular orthogonality.

Here is the check that this sign persists after the small quadrupolar splitting. For an \(L^2\)-normalized simple eigenstate the pressure on the translated inner solid is the eigenvalue derivative with respect to \(\tau\), by the Hadamard formula (the domain normal on the inner boundary is the negative solid normal). In the axisymmetric sector the two-mode cluster at the concentric point is separated from the rest. Trivialize its analytic projection on a fixed two-dimensional real space by isometries from the polar decomposition of the product of the moving and base orthogonal projections. With a reflection-equivariant domain pullback, this trivialization respects \(z\)-reflection at \(\tau=0\). The even and odd basis vectors then diagonalize the reduced matrix at \(\tau=0\), throughout the \((a,\delta)\) family. At the base point the off-diagonal \(\tau\)-derivative vanishes, since the first variation between the equal modes there is proportional to \(\int_{\mathbb S^2}\cos\theta\,P_3(\cos\theta)=0\). The diagonal first derivatives vanish by reflection. Smoothness thus bounds that off-diagonal derivative by \(O(|\delta|)\) on the tuned \(a=a(\delta,0)\). In the second derivative of the simple radial-like eigenvalue its pole term is \(2|M'_{12}|^2/(M_{11}-M_{22})=O(|\delta|)\) by the established gap. Its remaining term \(M''_{11}\) is continuous. At the base, the regular eigenvector variation outside the cluster solves the degree-one equation just computed. First-order additions from the cluster give zero in the derivative of the pressure by parity or orthogonality, so \(M''_{11}\) there equals the strictly negative displayed value after normalization. Equivalently the second derivative of the Rayleigh form on an arbitrary smoothly transported cluster vector starting at \(v\) has this same value: all internal first-order terms cancel because the cluster is initially scalar and its first derivative matrix is zero. This proves strict negativity of the \(\tau\)-Hessian along the blind split for all sufficiently small fixed nonzero \(\delta\). Returning to the retuned \(a(\delta,\tau)\) does not affect the first pressure derivative since \(a_\tau(\delta,0)=0\). Thus \(L_{v,z}<0\) for small positive \(\tau\).

**Sign for the azimuthal mode.** Write \(w=\rho^3\cos(3\phi)\,W(\rho,z)\). By lifting to dimension nine, \(W\) is the positive first Dirichlet eigenfunction on the corresponding eccentric annulus, with radial transverse dimension eight. Reflect the lifted cap \(z>\tau\) through \(z=\tau\). The inner wall is symmetric about this plane, while the outer sphere gives strictly more space to the reflected cap. The reflected value of \(W\) minus \(W\) on the right cap has zero boundary values on the inner wall and equatorial plane, nonnegative elsewhere and positive on an outer patch. The cap's first Dirichlet eigenvalue strictly exceeds the full domain's; the maximum principle and Hopf lemma give a strictly greater normal derivative magnitude at the paired left inner point. The inner solid has \(\nu_z>0\) for \(z>\tau\), away from its equator, by the positive curvature retained under the small perturbation. Pair the two halves of the three-dimensional integral with their common factor \(\rho^6\cos^2(3\phi)\). This yields \(L_{w,z}<0\). [Same reflection proof for degree one](../../nested-contact-and-pressure.md).

For the real, axisymmetric \(v\) and the cosine-3 mode \(w\), their cross pressure \(\int\nu\,q_vq_w=0\) since the normal's azimuthal frequencies are at most one. The individual pressures are both axial. Thus for

\[
 U=e^{i\theta}(\alpha v+i\beta w),\qquad \alpha,\beta>0,
\]

one has \(L=\alpha^2L_v+\beta^2L_w\) and \(B=e^{2i\theta}(\alpha^2L_v-\beta^2L_w)\). Every pair of axial vectors with \(L_z<0\) and \(0<|B_z|<|L_z|\) is attainable by solving for the two squared amplitudes and the phase. The conormal still has a nowhere-zero real projection on each wall.

**Check for the same physical outer obstacle.** At the concentric crossing set \(z=ka,\ y=k=z+2\pi\). Inserting the sine/cosine representations of \(j_3,y_3\) into the shell determinant gives

\[
 (15-6z^2)(y^3-15y)-(15-6y^2)(z^3-15z)=0.
\]

The certified root near \(z=0.7048047053\) has \(k=6.9879900124\) to the shown precision. It is the crossing above, since all degree-three second eigenvalues strictly exceed the second degree-zero eigenvalue. For the physical sound-soft unit sphere the one incident plane wave has, with \(c_\ell=j_\ell(k)/h_\ell^{(1)}(k)\),

\[
 \frac{|B_z|}{|L_z|}
 =\frac{\left|\sum_\ell(2\ell+1)(-1)^\ell c_\ell\right|}
        {\sum_\ell(\ell+1)|c_\ell-c_{\ell+1}|^2}.
\]

Directed integer intervals certify that the backward sum has real part \(3.44159926\ldots\), imaginary part \(0.80161521\ldots\), and the denominator is \(14.19455417\ldots\), with strict \(0<|B_z|<|L_z|\). The script obtains \(2\pi\) from Machin's identity, brackets the determinant root by bisection, then uses spherical recurrences with both pressure tails bounded geometrically after degree 22. For \(\ell\ge22\), \(|j_\ell(k)|\le k^\ell/(2\ell+1)!!\), and the two initial negative Neumann functions have growing magnitudes. Their recurrence and \(k<7\) give \(|y_{\ell+1}|>5|y_\ell|\); the resulting coefficient bound \(A_{22}<10^{-15}\) decreases by a factor exceeding 30 per degree. By continuity the strict inequalities persist under the small shape changes and eigenfrequency retuning. Scaling can fix the prescribed physical frequency. The shell construction therefore matches the genuine outer sphere's \(L,B\) while all boundary conormal periods vanish. [Integer certificate](../../charge-free-shell-pressure-check.js).

**What worked.** A small even deformation isolates the radial branch before an axial displacement, which yields measurable nonzero momentum. Two azimuthal sectors give independent control of both pressure vectors without creating boundary conormal zeros. **Limit.** Matching vector stresses and removing all wall phase charges does not match the entire measured Cauchy function on the outer sphere; it does not produce two physical scattering obstacles with the same full column.

## 4. An arbitrarily small inner wall area can still carry triple room multiplicity

To test area-only arguments, fix a ball \(B\) so large that the lowest Dirichlet eigenvalue of the odd-in-\(x\), even-in-\(y,z\) sector is below \(k^2\). Tile space by a cubic grid of mesh \(h\) centered symmetrically about the origin. In each closed cube strictly contained in \(B\), put a concentric closed ball of common radius \(t\le h^2\). This finite arrangement is invariant under all coordinate reflections and permutations. Its total inner wall area is \(O(h^{-3}t^2)=O(h)\), uniformly over these radii. The room \(B\) minus the tiny closed balls has smooth boundary and is connected.

At \(t=h^2\), its lowest Dirichlet eigenvalue tends to infinity. In a retained cube with central ball of radius \(t\), radial integration from the hole gives, for functions vanishing there,

\[
 \int_{\rm cube}|u|^2\le C\frac{h^3}{t}\int_{\rm cube}|\nabla u|^2 .
\]

Indeed Cauchy–Schwarz in \(\int_t^s |\partial_\rho u|\,d\rho\) introduces \(\int_t^s\rho^{-2}d\rho\le1/t\), and integration along the cube ray up to \(O(h)\) gives the stated factor. The parts of omitted cubes inside \(B\) lie within \(O(h)\) of \(\partial B\), where ordinary radial integration in the ball collar using the outer zero trace gives an \(O(h^2)\) Poincaré factor. Summing yields \(\int_B|u|^2\le C h\int_B|\nabla u|^2\).

For each fixed grid the lowest eigenvalue in the odd-even-even sector varies continuously with \(t>0\) by smooth domain pullback, and tends to the unperforated eigenvalue at zero since finitely many points have zero \(H^1\) capacity. Symmetrizing recovery functions preserves that sector. Thus a radius \(t_h\in(0,h^2)\) tunes this eigenvalue to \(k^2\). Permuting the coordinate axes gives three orthogonal real eigenfunctions at the same frequency, while the total area of the smooth inner walls tends to zero in the fixed outer ball.

**What worked.** Surface area can vanish while the capacity per unit volume of a regular perforation forces arbitrarily high room eigenvalues. Exact tuning preserves at least triple multiplicity. **Limit.** The example rules out a positive inner area estimate from fixed frequency, room geometry and the existence of two or three modes alone. It does not prescribe the complete one-wave Cauchy traces of a physical generator.
