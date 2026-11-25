# Gaussian receivers distinguish nested nonsymmetric physical obstacles at arbitrarily high exact shell multiplicity

For every prescribed \(k>0\) and every integer \(l\ge1\), there exist strictly nested strictly convex real-analytic solids in \(\mathbb R^3\), with distinct centroids and trivial common symmetry group, such that their Dirichlet shell has eigenvalue \(k^2\) of multiplicity exactly \(2l+1\). At that same frequency they can be distinguished for every traveling incident direction by a Gaussian receiver whose central line grazes the outer wall and misses the smaller solid. Its angular width can be selected inside any preassigned open interval with the waist at tangency, or fixed arbitrarily if the waist can slide slightly along its tangent line. Finite grazing-receiver pairs also separate the two actual conormal quadratures from the complete \((2l+1)\)-dimensional shell-conormal image. The numerical triple example supplies stronger explicit data gaps for \(l=1\). [Interval-certified triple](soft-gaussian-shell-angle-at-a-triple.md) · [Complete grazing receiver transform](soft-complete-grazing-gaussian-receivers.md)

## 1. Isolate one high angular cluster

Scale to \(k=1\). For inner radius \(a\) sufficiently large choose the outer radius \(b=b(a)\) at the first further zero of the real degree-\(l\) radial solution vanishing at \(a\). This zero is simple, hence \(b(a)\) is real analytic. The transformed radial equation is \(-v''+l(l+1)v/r^2=v\). Its first-zero distance tends to \(\pi\) from above as \(a\to\infty\) by Sturm comparison against constant potentials \(0,l(l+1)/a^2\). In particular \(\pi<b-a<2\pi\). At this annulus all first radial levels of degrees less than \(l\) are strictly below 1, and those of higher degrees are strictly above 1 by comparison of their centrifugal potentials. Every second radial level exceeds 1 because even the degree-zero second level is \(4\pi^2/(b-a)^2>1\). Thus the only eigenmodes at \(1\) are exactly the \(2l+1\) real spherical harmonics of degree \(l\) times their common radial factor.

Choose two degrees \(h,h+2\) distinct from \(l\) (use \(h=0\) unless \(l=2\), in which case use \(h=1\)). Choose \(a\) sufficiently large with \(j_l(b)j_h(b)j_{h+2}(b)\ne0\). This is possible since \(b(a)\to\infty\) is continuous and each Bessel zero set is discrete. Write \(C_j=j_j(b)/h_j^{(1)}(b)\). Then
\[
         \Im(\overline{C_h}C_{h+2})\ne0.
\]
Indeed \(h_{h+2}^{(1)}/h_h^{(1)}=(2h+3)h_{h+1}^{(1)}/(b h_h^{(1)})-1\), and the imaginary part of the adjacent Hankel ratio is nonzero by the spherical Wronskian. The regular Bessel ratio is real nonzero. The shell conormal transforms on the outer sphere span exactly the degree-\(l\) angular patterns because \(j_l(b)\ne0\). In the true ball's physical conormal signature, the two other zonal degrees have the nonreal relative phase just calculated. Passing from a real boundary density to its far transform gives the same real/imaginary convention for these two degrees up to a real sign since they differ by two. Both physically measured quadratures are therefore independent modulo the entire shell subspace. The argument holds for every \(d\), by rotation.

The physical columns themselves are different already in the monopole: the monopole scattering eigenvalue returns on concentric radii precisely when \(b-a\in\pi\mathbb Z\), excluded above. This conclusion concerns the actual incident wave, which has a nonzero projection on the monopole for every \(d\).

## 2. Pin all \((2l+1)(l+1)\) matrix entries

Keep the perturbations of the inner body used in the triple example: a triaxial ellipsoid of semiaxes \(a(1+\epsilon t_i)\), distinct \(t_i\), centered at \(\epsilon(1,1,1)\) in its principal frame. Vary the outer radial graph in all **even** spherical harmonics of degrees \(0,2,\ldots,2l\). This control space has dimension \((l+1)(2l+1)\), equal to \(\dim{\rm Sym}_{2l+1}\). Its derivative into the symmetric matrix of the shell cluster, in an analytic orthonormal frame, is
\[
       g\longmapsto-c\left(\int_{S^2}g\,Y_{li}Y_{lj}\right)_{ij},
       \qquad c>0 .
\]
This derivative is an isomorphism. The multiplication map from \({\rm Sym}^2\mathcal H_l\) to the even harmonic degrees through \(2l\) is equivariant under rotations. Its range contains all rotations of \(P_l(\hat x\cdot d)^2\). In the expansion of \(P_l(t)^2\), each coefficient of \(P_{2j}(t)\), \(0\le j\le l\), is
\[
 (4j+1)
 \left[\frac{(l+j)!}{j!^2(l-j)!}
 \sqrt{\frac{(2j)!^2(2l-2j)!}{(2l+2j+1)!}}\right]^2>0 .
\]
This is the triple Legendre integral and the zero-magnetic-index \(3j\) formula. Distinct harmonic degrees are inequivalent irreducible rotation representations, each occurring once in the target, so an invariant subspace with nonzero projection on each contains the full target. Equivalently the orthogonal projector onto the range commutes with rotations and is the identity on each such degree. Equal dimension proves invertibility, hence also invertibility of the adjoint control map. [NIST, triple Legendre integrals and \(3j\) symbols](https://dlmf.nist.gov/34.3)

The implicit function theorem now preserves the full cluster matrix equal to the identity, leaving all other eigenvalues separated, for sufficiently small positive inner eccentricity. The outer graph stays even, its centroid is zero, and the triaxial inner ellipsoid with all center-vector components nonzero precludes residual common rigid symmetries. Strict convexity and containment persist. The physical obstacles and their exterior waves are regular. This pins a real multiple shell resonance, not just several nearby simple ones.

## 3. Keep a genuine tangent receiver and the two-quadrature test

At the concentric reference and any \(d\), the nonzero far difference is a zonal analytic function \(f(t)\), \(t=d\cdot\omega\). At the tangent waist \(p=be\) with \(e\perp d\), the Gaussian reading, up to its positive normalization, is
\[
 2\pi\int_{-1}^1 e^{\tau t}f(t)\,J_0(b\sqrt{1-t^2})\,dt .
\]
The Bessel multiplier is nonzero near \(t=1\). The product cannot vanish identically since \(f\) is analytic and nonzero. The displayed transform is therefore a nonzero entire function of \(\tau\), by uniqueness of the Fourier transform on the finite \(t\)-interval. Some width in any prescribed open band separates the columns, and all but discrete widths work. Alternatively, at a prescribed fixed width slide \(p\) to \(be+zd\). The same transform with argument \(\tau+iz\) has isolated zeros, so any open interval of waist depths contains a separating one. This gives a strict gap at a specific width and placement before perturbing.

Joint continuity of the scattering measurement and of the support point with normal \(e\) preserves that strict gap after the eccentric deformation, moving the waist with the point of tangency. Compactness over rotations of the frame gives the same fixed perturbed pair for every incident direction. For the stronger conormal-angle test, independence of the \(2l+3\) angular signatures in §1 and the complete grazing transform supply at most \(2l+3\) tangent settings and their antipodal partners giving full signature rank on the reference. For this finite set, continuity of the measured matrix and cluster frame preserves its rank, also uniformly over rotations. Scaling gives the originally prescribed \(k>0\). No explicit eccentricity lower bound or data gap as a function of \(l\) is claimed.

**What worked.** Products of the degree-\(l\) spherical eigenmodes have exactly the right dimension to control every real entry of their eigenvalue matrix. Two other physical angular orders retain both measured quadratures, and a tangent Gaussian transform detects their nonzero full-column difference at the original frequency.

**Where it stops.** This is an existence construction of distinguishable physical pairs at any required multiplicity \(3,5,7,\ldots\). It does not say that every nested pair with that shell multiplicity has different measured columns. Persisting numerical margins for a particular eccentricity were certified only in the spherical limit for the triple, then transferred qualitatively to a neighborhood.
