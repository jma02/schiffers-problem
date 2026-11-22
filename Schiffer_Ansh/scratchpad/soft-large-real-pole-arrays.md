# Large three-dimensional arrays determined against all soft rivals by one plane wave

## 1. Statement and audit of the single-component result

Fix an incident direction \(d\) in three dimensions and use the sound-soft boundary condition. A fixed sufficiently small positive \(k\) admits the following finite arrays. Begin with the smooth analytic single-component obstacle from soft-physical-real-pole-domains.md. Its true traveling wave has a real quadrature that extends inside the wall with finitely many prescribed positive monopoles. The exterior and the interior quadrature agree in both Dirichlet and normal traces. On its actual wall the common solid-outward conormal is positive.

Use \(N\) translates of this construction as starting candidates, with centers \(p_j\) satisfying
\[
 kd\cdot p_j\in 2\pi\mathbb Z,\qquad
 \sigma=\max_i\sum_{j\ne i}|p_i-p_j|^{-1}<\epsilon(k).
 \tag{1}
\]
There are small real-analytic corrections to the individual walls, with the local monopole positions and strengths unchanged in the translated coordinates, such that the resulting obstacle is identified against **every bounded \(C^2\) sound-soft rival with connected exterior** by this single plane wave. The small number \(\epsilon(k)>0\) and the single-module scale used to choose \(k\) are independent of \(N\).

For a sequence of such arrays the electrical capacitary radius \(k\,\operatorname{cap}(D)/(4\pi)\) and the minimum electrical width \(k\inf_{|e|=1}(\sup_{x\in D}e\cdot x-\inf_{x\in D}e\cdot x)\) both tend to infinity. Thus the construction does not require containment of the array in a narrow slab in any orientation. The size of each individual module in wavelengths remains small. Uniform dilation transfers the result to any prescribed positive physical frequency with the same dimensionless quantities.

I checked the single-module conormal formula and the signs in the measured reconstruction. With normal out of the solid, the pulled-back residual is \(R=\partial_\nu\Re U-\partial_\nu W\), where \((\Delta+k^2)W=4\pi\sum a_\ell\delta_{z_\ell}\) inside with zero Dirichlet trace. At the electrostatic matching solution \(v_0\), take \(q_0=\partial_\nu v_0>0\). Both Eulerian field derivatives have zero-frequency Dirichlet datum \(-q_0h\). The derivatives of normal evaluation and of the unit normal cancel in their difference, as both initial fields are the same harmonic function near the wall. The residual derivative is
\[
 (\Lambda_{\rm ext}^0-\Lambda_{\rm int}^0)(-q_0h)
   = S_0^{-1}(q_0h).
\]
Here \(S_0\) is the Newton single-layer boundary trace. The sign agrees with \(\partial_\nu^+S_0-\partial_\nu^-S_0=-I\). In dimension three the Newton trace is invertible, and the positive smooth \(q_0\) makes the displayed derivative invertible.

One can run the shape IFT in real little Hölder spaces \(h^{1,\alpha}\to h^{0,\alpha}\), defined as the closures of smooth functions in the corresponding Hölder norms on the original smooth surface. The analytic exterior Dirichlet-to-Neumann map is explicitly proved on the larger spaces for \(C^{1,\alpha}\) embeddings. The regular interior pole correction uses the same small-frequency layer trace and its interior normal derivative. They preserve the little spaces by approximating the embeddings, data and densities by smooth ones and using continuity in the large norms. The Newton trace inverse preserves the little spaces at the smooth reference surface by elliptic regularity for smooth data and boundedness in the large norms. Compute the displayed derivative initially for smooth normal speeds and extend by their density in the little space. This gives a direct choice of spaces that avoids any appeal to density of smooth functions in the large Hölder norms. A weakly glued solution solves a constant-coefficient homogeneous elliptic equation on a collar; it is analytic there. Positive conormal and the analytic implicit function theorem then give a real-analytic wall, which is an admissible physical obstacle. [Dalla Riva, Luzzini and Musolino, Corollary 4.4](https://arxiv.org/abs/2110.05393)

The measured reconstruction in the companion note uses \(w=e^{ikr}F(\hat x)/r+O(r^{-2})\), \(S=(F+\overline{F(-\cdot)})/2\), and \(T=(F-\overline{F(-\cdot)})/(2i)\). Since \(w=-\Phi_k*(\partial_\nu U\,dS)\), the outgoing layer of the real density has far field \(S\), and that of the imaginary density has far field \(T\), with the same negative layer sign in both. The plane-wave integral for \(\Im\Phi_k\) gives exactly
\[
 V=\cos(kd\cdot x)-\sum_\ell a_\ell\frac{\cos(k|x-z_\ell|)}{|x-z_\ell|}
       -\frac{k}{4\pi}\int_{S^2}e^{ik\omega\cdot x}T(\omega)\,d\omega
\]
when \(S=-\sum_\ell a_\ell e^{-ik\omega\cdot z_\ell}\). Green's identity in each matched interior proves that exact identity for \(S\). Atomic sites and strengths are unique, since their outgoing difference would vanish off the finite source set by Rellich and continuation, forcing each singular coefficient to vanish. These formulas remain valid with all the translated sites of the entire array.

## 2. Solve the array boundary equations uniformly in the number of components

Represent each trial component in its own translated graph chart from the same reference module. The phase alignment in (1) makes the incident field in all local coordinates exactly \(e^{ik d\cdot y}\). In each trial component solve the prescribed zero-Dirichlet interior problem with only its own translated pole list. The operators for these interior problems are block diagonal. All the trial modules lie in translates of a fixed ball \(B_b\), contain translates of a common \(B_a\) for some \(a>0\), and satisfy \(k^2<\lambda_1\) uniformly. Use the maximum of the component Hölder norms on each product space.

For completeness consider the physical exterior by a boundary single layer. For one module the diagonal trace \(S_k\) and its small-graph perturbations are invertible from \(h^{0,\alpha}\) densities to \(h^{1,\alpha}\) traces: choose \(k\) initially in the perturbation neighborhood of the invertible static maps. On the union, invert the diagonal operator plus the cross traces. With trial walls parametrized by \(p_i+X_i(x)\), \(X_i\) uniformly bounded in \(C^{1,\alpha}\), the kernel from \(j\) to \(i\) is
\[
 \frac{e^{ik|p_i+X_i(x)-p_j-X_j(y)|}}{4\pi|p_i+X_i(x)-p_j-X_j(y)|}\,J_j(y).
\]
When the graph chart and \(k\) stay in a fixed small neighborhood, the kernel and each fixed number of its spatial derivatives before pullback are \(O(C(k)/|p_i-p_j|)\). The Jacobians \(J_j\), normal vectors, and their graph variations are bounded in \(h^{0,\alpha}\). Differentiating the trace in a tangential observation coordinate uses at most a first derivative of \(X_i\). Taking its Hölder seminorm uses the uniform \(C^{1,\alpha}\) bound and one extra smooth kernel derivative. Likewise the cross normal derivative takes values in \(h^{0,\alpha}\). Differentiating once or twice in the shapes inserts the variations of \(X_i,X_j,J_j,\nu_i\); all the same operator and multilinear bounds hold with a constant times the product of their input maximum norms. Summing by rows gives \(C(k)\sigma\) for the cross trace and conormal maps and their first two shape derivatives, independently of \(N\). No differentiation of the long translation distances with respect to \(k\) occurs here.

The diagonal trace inverse has \(N\)-independent norm in this product norm. A Neumann series and inverse differentiation give the same \(O(C(k)\sigma)\) difference between the coupled and block diagonal boundary-density solution operators, including their first shape derivatives. The forcing \(-e^{ik d\cdot y}\) and its derivatives also have uniform componentwise bounds. The exterior flux, including the direct incident derivative, is consequently an \(O(C(k)\sigma)\) perturbation of the uncoupled flux in \(C^1\) as a map on the product chart. The map of conormal residuals for the coupled problem has this same relation to the corresponding independent single-module maps. For the isolated module the residual derivative remains invertible at its exact small-\(k\) root by continuity from \(k=0\); the \(N\)-fold diagonal derivative and its inverse have \(N\)-independent norms. On a smaller common chart its change from this derivative is uniformly small.

One concrete IFT implementation freezes the diagonal derivative \(A\) at that root and iterates \(f\mapsto f-A^{-1}R_{\rm coupled}(f)\). For sufficiently small \(\sigma\) the derivative norm is at most \(1/2\) on a fixed ball about the tuple of isolated roots. The center residual is \(O(C(k)\sigma)\), so the ball maps to itself and the contraction gives a unique nearby zero with maximum component displacement \(O(C(k)\sigma)\). The genuine outgoing solution is the field of the coupled exterior layer. Its conormal has bounded \(h^{0,\alpha}\) norm on each component, its real part is positive, and
\[
 \int_{\partial D_j}|\partial_\nu U|\,dS\le A
 \tag{2}
\]
with \(A\) uniform in \(N\). For sufficiently small \(k\), \(A\) can first be fixed uniformly for the isolated module by static continuity, and then enlarged by a fixed factor for the array perturbation. The real global quadrature glues through each wall to its respective interior solution, with the prescribed fixed poles. Its nonzero gradient makes every resulting wall analytic.

## 3. Exclude every additional compact real zero component

Choose coordinates with \(z=d\cdot x\). Use the *actual* exterior identity
\[
 U(x)=e^{ikz}-\sum_j\int_{\partial D_j}\Phi_k(x-y)\,\partial_\nu U(y)\,dS_y .
 \tag{3}
\]
It controls the array without a bound proportional to \(N\) on any one far-field norm. For any \(x\) take a nearest center \(p_i\). The triangle inequality gives \(|x-p_j|\ge|p_i-p_j|/2\) for \(j\ne i\). Taking \(\sigma\) small enough that separations exceed \(4b\), the distance to any non-nearest wall is at least \(|p_i-p_j|/4\). The sum of its inverse-distance bounds is \(O(\sigma)\) and the sum of inverse squares is \(O(\sigma^2)\).

First fix \(R>2b\) sufficiently large that the nearest-wall term on \(x\notin\bigcup_jB_R(p_j)\) is at most \(1/16\), by (2)–(3). Fix the isolated-module \(k>0\) sufficiently small that \(kR<\pi/12\) and the single-wall slope bound below holds. Finally choose \(\epsilon(k)\) small in (1) so that the non-nearest sum is at most \(1/16\), the \(R\)-balls are disjoint, and all earlier perturbative requirements hold. In the free region outside these balls,
\[
 |\Re U-\cos(kz)|<1/4 .
\]
Thus every such zero lies in one of the slabs \(|kz-(\pi/2+m\pi)|\le\pi/6\). At every point of each slab, its axial distance from every center is at least \(\pi/(3k)\), by (1). These slabs therefore miss all module balls, and the nearest *wall* is at distance at least \(\pi/(3k)-b\). Differentiating (3) in \(d\) and using \(|\nabla\Phi_k(x)|\le (k/|x|+|x|^{-2})/(4\pi)\) gives in the slabs
\[
 |\partial_d(\Re U-\cos(kz))|\le C A\big[k^2+k\sigma+\sigma^2\big].
\]
The nearest-wall term costs only \(C A k^2\). Choose \(k\) as above so \(C A k^2<k/8\) and then take \(\epsilon(k)\) small enough for the other two terms to total less than \(k/8\). Thus the axial derivative has the sign of \(-\sin(kz)\) throughout each slab. On its two bounding faces the real field has opposite signs since the incident part has modulus \(1/2\) there. Every line parallel to \(d\) has exactly one zero within that slab. These zeros form one connected, regular, unbounded graph over \(d^\perp\).

In \(B_R(p_i)\), the local exterior field and its conormal on the moving wall converge to the isolated single-module ones as \(\sigma\to0\), uniformly in \(i,N\). For points a fixed distance from the wall this follows directly from the uniform density and cross-kernel estimates. Up to the wall, use continuity of the one-module layer field on the moving exterior side and the smooth cross contributions, or boundary Schauder estimates after identifying the exterior collars. For mere \(C^{1,\alpha}\) chart convergence one may lose a smaller Hölder exponent when flattening; uniform \(C^1\) convergence suffices. The isolated real quadrature is positive in the exterior portion of each such fixed ball and has strictly positive wall conormal, as follows from the static limit and the choice \(kR<\pi/12\) after possibly reducing \(k\). A uniform collar with strictly increasing normal real field and the positive minimum on the remaining compact exterior part show that the only zero in the closed local exterior is its known wall. The interior real Dirichlet solution is negative off its positive poles: test its positive part using \(k^2<\lambda_1(D_i)\) and use the strong minimum principle for its negative. This also excludes regular zeros inside the solid.

Consequently the complete nodal set of the single real quadrature glued throughout \(\mathbb R^3\) away from its point poles consists of the \(N\) analytic module walls and the unbounded slab graphs only. Every rival with the same measured column agrees with this real field in its connected exterior minus the finite pole set. Rellich gives initial agreement in the unbounded common exterior, and removing finitely many points in dimension three preserves path connectivity. No pole can be on a rival wall or in its exterior, by the physical field's boundedness on an exterior cone. Its compact boundary components are entire regular nodal components, since an embedded hypersurface of the same dimension is relatively open there as well as closed. Every true module contains a pole, and the only candidate compact walls are the disjoint unnested module walls. The bounded rival thus contains precisely these modules. Equivalently the measured real-field formula from Section 1 recovers all compact nodal components, yielding the actual obstacle.

## 4. Capacity and minimum width

Place \(B_a(p_i)\) in each corrected module as in Section 2. With Newton kernel \(1/(4\pi|x-y|)\), the equilibrium charge on such a ball has mass \(4\pi a\), potential one inside and \(a/|x-p_i|\) outside. The sum of these \(N\) measures has potential at most \(1+2a\sigma\) everywhere: the nearest contribution is at most one and the preceding triangle estimate bounds every other contribution. Dividing the sum by this upper bound gives an admissible measure for the capacity dual variational principle. Hence
\[
 \frac{\operatorname{cap}(D)}{4\pi}\ge \frac{aN}{1+2a\sigma}. \tag{4}
\]
For a concrete array choose an orthonormal triple \(e_1,e_2,d\). Take \(L\) a positive multiple of \(2\pi/k\), greater than both \(4aN\) and \(2N/\epsilon(k)\). Among the centers include \(0,L e_1,L e_2,Ld\), and place the remaining centers at distinct further sites of the cubic \(L\)-lattice in this basis. The minimal pair distance is at least \(L\), so \(\sigma\le (N-1)/L\). Formula (4) gives \(\operatorname{cap}(D)/(4\pi)\ge(2/3)aN\). For any unit \(e\), at least one of the three coordinates of \(e\) in this basis has magnitude at least \(1/\sqrt3\). The projection of the four indicated centers contains both zero and \(L\) times that coordinate, so the width in direction \(e\) is at least \(L/\sqrt3\). Both dimensionless measures tend to infinity for this same \(k\).

A cubic sequence also attains these growth rates while keeping the enclosing radius of order \(N\). Let \(N=m^3\) and take all \(m^3\) integer lattice sites in \(\{0,\ldots,m-1\}^3\), times \(L\) in the same oriented basis. A fixed site has at most \((2q+1)^3-(2q-1)^3=24q^2+2\) neighbors at maximum-coordinate distance \(q\), each with Euclidean separation at least \(Lq\). Consequently
\[
 \sigma\le \frac{12m(m-1)+2\sum_{q=1}^{m-1}1/q}{L}
 \le \frac{14m^2}{L}.
\]
Choose \(L\) the least positive multiple of \(2\pi/k\) above \(A_0m^2\), with \(14/A_0<\epsilon(k)\). Then the center cube has side \((m-1)L\) of order \(m^3=N\), minimum width at least that side, and circumradius \(\sqrt3(m-1)L/2\). The corrected modules add at most \(b\) to this enclosing radius. Formula (4) bounds the capacity radius below by a constant times \(N\), so it too is comparable to the enclosing radius. The diameter growth order is sharp for arrays satisfying a uniform prescribed inverse-distance row sum, since \(\sigma\ge (N-1)/\operatorname{diam}\{p_i\}\).

Exact phase alignment is a convenient sufficient condition. A small uniform phase error \(\operatorname{dist}(kd\cdot p_j,2\pi\mathbb Z)<\eta_0\) also works. It adds \(O(\eta_0)\) to the residual forcing of each isolated module in the product maximum norm, with no change in the independent pole strengths. The root and strict local sign margins persist by the same contraction, after reducing \(\eta_0\). The separation of each enlarged nodal slab from every center is then at least \((\pi/3-\eta_0)/k\). In particular any finite fixed configuration of distinct centers \(y_1,\ldots,y_N\) works after choosing an arbitrarily large common dilation, up to an initial translation putting the first site at the origin. Indeed there are integers \(l_\nu\to\infty\) with all \(l_\nu k d\cdot(y_j-y_1)/(2\pi)\) tending to integers simultaneously. Partition the unit \((N-1)\)-torus into boxes of side \(1/Q\) and compare the first \(Q^{N-1}+1\) integer multiples of the phase vector. Their differences give an approximation of accuracy \(1/Q\); if the resulting positive integers stay bounded on a subsequence, some fixed integer gives exact alignment and its multiples suffice. The inverse-distance sum of the dilated sites tends to zero. This eliminates a geometric restriction on the *shape* of a finite center configuration, while the component corrections still depend on the chosen size and incident plane.

One may choose the single module with trivial Euclidean symmetry. Then the entire arrays too have trivial symmetry, even when the center set itself is symmetrical. Center each component at its own volume centroid. Uniform smallness of the graph corrections places all these centered shapes in one small Hausdorff neighborhood of the same centered asymmetric template. By compactness of the orthogonal group, a sufficiently small neighborhood has the following property: any orthogonal map carrying any one shape in it to any other has operator-norm distance strictly less than one from the identity. Otherwise a limiting nonidentity symmetry of the template would result. A global array symmetry permutes the components, so its orthogonal part and every power of that part must satisfy this same bound. Every nonidentity orthogonal matrix has a power at norm distance at least one from the identity. Therefore the orthogonal part is the identity, and a bounded set has no nontrivial translation symmetry.

**What worked.** Spatially separated modules make the scattered boundary equations a small perturbation in a maximum norm, independently of how large the global obstacle becomes. The same inverse-distance sums control the fields outside the modules and the capacity lower bound. Aligning the incident phases puts every potential unbounded zero sheet a fixed multiple of a wavelength from all modules.

**Where it stops.** The proof constructs sound-soft arrays designed for the prescribed traveling wave, with locally small components. Close clusters, a connected obstacle of unbounded minimum electrical width, and rivals with a different boundary condition need other arguments.
## 5. Mixed boundary labels on sparse graph arrays

Here is an independent audit and quantitative specialization of the localization argument of smooth_limit and the component mass argument of the coordinating thread. Both the actual true obstacle and its physical column are those of Sections 1–3. The competitors may now have any finite number of smooth components with an unknown Dirichlet or homogeneous Neumann condition on each. Retain phase alignment (1) and suppose the centers \(p_i=(y_i,g(y_i))\), with \(d\) vertical, lie on a smooth graph of Lipschitz constant at most \(S\). Constants below may depend on this fixed \(S\) and one basic module, uniformly over the number of components. Take \(k>0\) sufficiently small and then \(\sigma\) sufficiently small depending on \(k,S\).

At distance \(\eta\) from the nearest center, outside all module walls, (2)–(3) give
\[
 |w|\le C A\big[(\eta-b)^{-1}+\sigma\big],\qquad
 |\nabla w|\le C A\big[k/(\eta-b)+(\eta-b)^{-2}+k\sigma+\sigma^2\big],
 \quad \eta>b .
\]
For any prescribed \(\mu>0\), if \(\eta>B_\mu/\sqrt{k}\), choose \(B_\mu\) sufficiently large, then small \(k,\sigma\), so that \(|w|<1/2\) and \(|\nabla w|<\mu k/2\). At a common-exterior-accessible smooth rival wall with \(|\nu\cdot d|\ge\mu\), the former bound excludes a soft wall and the latter excludes a hard wall via \(|\partial_\nu I|=k|\nu\cdot d|\).

For a bounded rival \(L\), maximize \(z-g(y)\) on its closure. Its positive support wall normal has vertical component at least \(1/\sqrt{1+S^2}\); the upwards vertical ray beyond the support avoids the entire rival. If the height excess exceeds \(T=C_S/\sqrt{k}\), the distance from the graph of centers is at least \(T/\sqrt{1+S^2}\). Furthermore the entire ray is free of the true obstacle: at this \(y\), a true module intersecting the vertical line must have its center horizontally within \(b\) of \(y\), and its maximum height is at most \(g(y)+(S+1)b\). Thus full complex equality holds on the support from the unbounded common exterior. The derivative and value bounds give a contradiction. The lower support, using a downward ray, gives the same bound. Hence \(|z-g(y)|\le T\) for the entire rival.

For any \(x_*=(y_*,z_*)\in\bar L\), maximize
\[
 z-g(y)-\sqrt{1+|y-y_*|^2}
\]
on \(\bar L\). The value at \(x_*\) is at least \(-T-1\), so its maximizer \((y,z)\) has \(|y-y_*|\le2T+1\). The upward support now has \(|\nu\cdot d|\ge1/\sqrt{1+(S+1)^2}\) and a vertical rival-free ray. If \(y\) is farther than \(B_S/\sqrt{k}\) from every projected center, this entire ray is true-module-free as well. The same support contradiction forces \(y\) into that horizontal neighborhood of some center. By the displacement bound and the Lipschitz graph condition, \(x_*\) is within \(C'_S/\sqrt{k}\) of a center. Thus every connected rival component is contained in one of these balls, which are pairwise disjoint after decreasing \(\sigma\). This use of a vertical accessible ray is essential: equality of full complex fields on an arbitrary shielded part of a rival wall would not follow directly from Rellich.

The explicitly continued real quadrature \(V\), however, agrees throughout the entire connected exterior of any rival minus its finite pole set. Every pole is therefore inside a rival solid and none on a wall. On a candidate hard solid \(H\) contained in one of the localized balls and enclosing at least one positive pole, integrate the real field equation distributionally, or excise small pole balls and take their radii to zero:
\[
 4\pi a_{\min}\le4\pi\sum_{z_j\in H}a_j
    =\int_{\partial H}\partial_\nu V + k^2\int_H V
    =k^2\int_H V\le C_S\sqrt{k}.
\]
Here \(a_{\min}>0\) is the smallest of the fixed module charges. The uniform upper bound for \(V\) follows from its nonpositivity inside the true modules, boundedness up to their walls in the fixed exterior collars, and (3) away from the modules. Shrinking \(k\) first excludes charged hard solids. With connected exterior a compact smooth connected solid boundary component encloses the corresponding solid without hidden cavities; in particular the label applies to its full enclosing wall. All poles must now be in soft rival solids. Every compact soft boundary is one of the \(N\) true compact nodal walls by Section 3. Each module contains a pole and the true module interiors are disjoint and unnested, so every true module is occupied. An additional uncharged hard solid would now be contained in the true exterior within a localized ball. The real field is positive there: its sign near the true wall is positive, and throughout these \(O_S(k^{-1/2})\) balls no exterior nodal slab occurs because \(|k(z-d\cdot p_i)|=O_S(\sqrt{k})\). Integration over the extra hard solid would give \(\int_H V=0\), a contradiction. This establishes the unknown-label conclusion on graph arrays.

To realize unbounded capacity and minimum width **with the graph hypothesis**, use \(m^2\) sites
\[
 (Li,Lj,L\min(i,j)),\qquad 0\le i,j<m .
\]
Choose \(L\) a multiple of \(2\pi/k\) of order \(A_0m\) for one large fixed \(A_0\). At most \(8q\) projected neighbors have maximum-coordinate distance \(q\), so \(\sigma\le8(m-1)/L\). A smooth interpolating graph with uniform Lipschitz bound is \(g(x,y)=(x+y-L H((x-y)/L))/2\), where \(H\) is smooth, \(H(j)=|j|\) at all integers, and \(H'\) is bounded. For example take \(H(t)=|t|\) times a smooth cutoff vanishing near zero and equal to one for \(|t|\ge1/2\). With \(D=(m-1)L\), the four corner centers are \(0,(D,0,0),(0,D,0),(D,D,D)\). If their width in a unit direction \(e\) is \(W\), then \(|e_1|,|e_2|,|e_1+e_2+e_3|\le W/D\), hence \(|e_3|\le3W/D\) and \(W\ge D/\sqrt{11}\). The minimum width, enclosing radius and capacitary radius are all of order \(N=m^2\). The axial tetrahedron with vertices \(0,Le_1,Le_2,Ld\) used in Section 4 does not itself satisfy the graph hypothesis, since two horizontal projections coincide. The present replacement does.

**What worked.** Penalized support planes give both full-complex accessibility and a local enclosure for each rival component even though some centers are many wavelengths above others. A positive pole absorbs a fixed flux, while the \(k^2\)-mass of real field available in one localized ball is only \(O(\sqrt{k})\).

**Where it stops.** This mixed-label conclusion uses a uniform Lipschitz graph of centers and locally small modules with fixed positive charges. It does not establish the same result for the unrestricted three-dimensional cubic arrays of Section 4.
