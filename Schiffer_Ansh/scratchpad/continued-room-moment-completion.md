# One-wave tests after opening a free channel

Two distinct observations can prune a proposed continuation of a measured sound-soft field. A newly available free channel can supply a pair of traces on which every possible completion satisfies a local mean inequality. In a small centered residual branch a single measured far-field harmonic can suffice. Both tests work when the original comparison region has too many lower modes for *any* of the single-column Schur tests to reject the branch. The two-trace test uses exact continuation; the single-harmonic test uses a linear observable of the original far pattern.

## What all Schur probes decide

Use the notation of the [finite Schur certificate](eroded-room-schur-capacity.md). Let \(H\Subset O\) be smooth, with connected exterior of \(H\), and take \(k^2\) outside the three Dirichlet spectra of \(O,H^\circ,O\setminus H\). Disjoint smooth components of \(H\) are allowed. Work throughout over the reals. Put \(V=H^1_0(O)\), \(A(z,w)=\int_O(\nabla z\cdot\nabla w-k^2zw)\) and \(i_0,i_{\rm in},i_{\rm ext}\) for the respective strict negative counts on \(O,H^\circ,O\setminus H\). Interpolating the common interface trace by Helmholtz solutions on each side yields the \(A\)-orthogonal topological sum
\[
 V=H^1_0(H^\circ)\oplus H^1_0(O\setminus H)\oplus W.
\]
Here \(W\) is the closed space of continuous piecewise Helmholtz lifts with zero outer boundary trace. The restricted form on \(W\) is invertible and has \(s=i_0-i_{\rm in}-i_{\rm ext}\) negative squares. Indeed the two component lifts are bounded, and the ambient form and the forms on the two zero-trace summands are Fredholm invertible. Herglotz interpolants are dense in \(W\). If an interface density in \(H^{-1/2}(\partial H)\) annihilates the traces of all entire Herglotz waves, its outgoing simple layer has zero far field. Exterior uniqueness, trace continuity, interior invertibility and the conormal jump successively force the density to vanish. This proves trace density.

Let \(p\in\{1,2\}\) be the number of measured real phases. Their measured self block is \(D=M-M_0\). Write \(b_j\) for the signed measured linear moment rows on the dense space \(P\) of Herglotz interpolants. With nonresonant \(H^\circ\) these rows are well-defined on \(P\): zero trace implies a zero entire wave. For a finite list in \(P\) the test matrix is the Gram matrix of the quadratic form
\[
 \alpha^tD\alpha+2\alpha^tb(w)+ A(w,w),\quad (\alpha,w)\in\mathbb R^p\oplus P,
\]
and the allowed negative count is \(i_0-i_{\rm ext}=s+i_{\rm in}\). The sign convention in \(b\) has no effect on the result below.

Let \(L=\{\alpha:\alpha^tb\text{ is }H^1\text{-bounded on }P\}\), \(q=p-\dim L\). For \(\alpha\in L\) let \(z_\alpha\in W\) be the unique vector satisfying \(A(z_\alpha,w)=\alpha^tb(w)\). The exact supremum of the negative counts over **all finite probe lists** is
\[
 s+q+n_-\!\left[\left.D\right|_L-
   (A(z_\alpha,z_\beta))_{\alpha,\beta\in L}\right].                       \tag{1}
\]
For a proof, close the graph of \(w\mapsto(w,b(w))\) in \(W\times\mathbb R^p\). In the Hilbert orthogonal complement the possible last coordinates are exactly the elements \(\alpha\in L\), with first coordinate minus the Hilbert representative of \(\alpha^tb\). Taking the orthogonal complement again proves that the closed graph consists of all pairs \((w,y)\) with \(\alpha\cdot y=A(z_\alpha,w)\) for every \(\alpha\in L\). Thus \(y_{L^\perp}\) is free. Pairing it with \(\alpha_{L^\perp}\) adds a nondegenerate hyperbolic block of signature \((q,q)\). Any terms coupling \(\alpha_{L^\perp}\) to the other variables and to itself are removed by shifting the free \(y_{L^\perp}\). Completing the \(A\)-square in \(w\) gives (1). Dense graph approximation preserves definiteness on any finite negative plane. Any finite collection of approximants lies in a single finite probe span, which proves the claimed supremum.

When every row is bounded, passing every probe list is equivalent to being able to add arbitrary vectors in \(H^1_0(H^\circ)\) to the representers \(z_\alpha\), so that their total Gram equals \(D\). Its unrestricted positive index is infinite, and its negative index is \(i_{\rm in}\), so precisely the residual matrices with at most \(i_{\rm in}\) negatives can be realized. The added vectors need not enforce zero trace on a shared unknown wall. When \(i_{\rm in}\ge p\), **every** finite list automatically passes regardless of the moment and self data: the probe-only block has at most \(s\) negatives and adjoining \(p\) rows and columns adds at most \(p\). This last bound also holds for a resonant component or endpoint whenever the stated interpolants exist. Its proof only needs that the two zero-trace summands and the probe space are orthogonal for \(A\). Consequently any negative probe plane plus the strict negative spaces of both components gives a negative plane of dimension at most \(i_0\).

An effective positive surface potential also passes every finite inequality. Indeed if \((\Delta+k^2)U=\mu U\) with nonnegative capacitary measure \(\mu\) supported in \(H\), the measured self block exceeds the actual free-form Gram of the differences from the empty lifts by the positive semidefinite matrix \((\int U_a U_b\,d\mu)\). The signed moment cross terms remain the exact free-form cross terms. The same negative-index budget follows. It is enough to take a bounded positive density on a disk, for which all products and weak traces are ordinary. In three dimensions let \(\mu=\sigma\,dS\) on a flat disk of radius \(a\), with \(\sigma a/2<1/3\). Its outgoing single layer has \(L^\infty\) operator norm at most \(\sigma a/2\), by projecting to the support plane and integrating its decreasing radial majorant over a disk centered at the observation point. The Neumann series gives \(\|U-I\|_\infty<1/2\), including on both sides. Its forward far moment is nonzero since \(\Re\int e^{-ikd\cdot y}U(y)d\mu(y)>\mu(\mathbb R^3)/2\). No nonempty bounded \(C^2\) soft solid can yield this column. At least one of its top and bottom support points lies strictly off the screen plane, outward from that plane. Its outward vertical ray lies in the common exterior, and Rellich continuation along that ray gives the nonzero screen trace at the solid's Dirichlet point. Thus the all-probe relaxation admits actual positive surface interactions with no equivalent smooth obstacle.

This same positive screen is a limit of actual smooth soft solids. Here is the short specialization of the [annular-corrector argument](elliptic-critical-array-audit.md) to constant density. Tile the disk interior by planar squares of side \(\varepsilon\), discarding a rim of width \(O(\varepsilon)\); put an outer corrector sphere of radius \(\varepsilon/4\) at every retained center. Choose a concentric inner solid ball of radius \(b\) so that the condenser capacity \(4\pi(1/b-4/\varepsilon)^{-1}=\sigma\varepsilon^2\). The harmonic corrector \(w_\varepsilon\) is zero on the solid balls and one outside the outer spheres. Its energy is uniformly bounded and its deviation from one is supported in a region of volume \(O(\varepsilon)\), so \(w_\varepsilon\rightharpoonup1\) in \(H^1\). For any bounded sequence of \(H^1\) functions \(v_\varepsilon\) vanishing on the solids,
\[
 \int\nabla w_\varepsilon\cdot\nabla v_\varepsilon
     =\sum_Q\sigma\varepsilon^2\fint_{\partial B_{\varepsilon/4}(c_Q)}v_\varepsilon.
\]
Replacing each spherical average by the average over its planar square costs \(O(\sqrt\varepsilon)\|\nabla v_\varepsilon\|_2\) in the sum: the per-cell bound before multiplying by capacity is \(C\varepsilon^{-1/2}\|\nabla v_\varepsilon\|_{L^2(\text{cell cube})}\) by scaled trace and Poincaré. Compact trace convergence on the fixed plane and vanishing area of discarded cells give the limit \(\sigma\int_S Tv\), for any weak \(H^1\) limit \(v\).

Apply this to a fixed outgoing truncation with \(v_\varepsilon=U_\varepsilon\phi\), testing the Helmholtz equation by \(w_\varepsilon\phi\). The cross term involving \(U_\varepsilon\nabla w_\varepsilon\cdot\nabla\phi\) tends to zero by strong bulk \(L^2\) convergence. Thus every bounded subsequential limit obeys precisely the positive surface-potential problem above. An unbounded sequence, normalized by its \(H^1\) norm, would instead converge weakly to its homogeneous outgoing solution, hence to zero (the weak screen equation has real bulk and surface energies and connected exterior). Strong bulk \(L^2\) convergence contradicts unit norm by the outgoing real energy estimate, since the outer incident forcing tends to zero; on a spherical truncation the exterior outgoing DtN has nonpositive real part. This proves boundedness and therefore convergence of the actual fields, locally smoothly away from the disk. A fixed exterior integrating surface gives uniform far-pattern convergence. The limiting datum has no exact nonempty solid generator, but arbitrarily fine finite unions of disjoint smooth soft balls have data converging to it, for the same one incident wave. Consequently no continuous finite-observation rejection with a strict positive margin can distinguish this screen datum from all such solids in a fixed neighborhood of the disk.

## A local test for any newly exposed fluid region

Inside \(B_R(x_0)\) assume \(kR<j_{(n-2)/2,1}\), the first positive radial Dirichlet zero. Let \(h(r)>0\) be the regular radial Helmholtz solution normalized by \(h(0)=1\), and \(U^0\) the total field zero-extended through a putative soft solid. Then
\[
 \operatorname{div}\!\left(h^2\nabla |U^0/h|^2\right)
        =2h^2|\nabla(U^0/h)|^2\ge0                                      \tag{2}
\]
as distributions. The field need only be defined in the ball's fluid, with zero wall trace and local finite energy. Use the zero-trace product \((U^0/h)\phi\) as a weak test for the ground-transformed equation in the fluid, and extend the integrals by zero. The same identity holds for any real linear combination of the two phases. For smooth fluid and obstacle, the field is locally bounded up to its walls; alternatively truncation of the product gives its weak version. Integrating (2) on centered balls gives \(r^{n-1}h^2 X'(r)\ge0\), where
\[
 X(r)=\fint_{\mathbb S^{n-1}}\frac{|U^0(x_0+r\omega)|^2}{h(r)^2}\,d\omega .
\]
The integration constant at the center is zero in the flux identity (2) by distributional divergence on the whole ball. Thus two newly available clear spheres with \(r_1<r_2<R\) and \(X(r_1)>X(r_2)\) exclude *every* completion behind them, independently of other hidden rooms, unmeasured fields between those spheres and threshold multiplicities of a larger recovered room. A clear sphere must be in the reached physical component, or its field must otherwise be known. Identity (2) extends to a nonnegative interaction \(\mu\) with an additional positive term \(2|U|^2\mu\) on its right, so this check can reject even that relaxation under a proposed support.

## A high-index physical test

Take \(n=3,k=1\), the true sound-soft sphere \(B_8(0)\) and a plane incident along the polar axis. Consider the hypothetical residual support
\[
 H=\bar B_{5/4}(0)\cup\bar B_{16/5}(4.7e_1)
               \cup\bar B_{16/5}(-4.7e_1).
\]
These are disjoint in \(B_8\). Each satellite has a strict lower eigenmode since \(16/5>\pi\). Thus for the two measured phases all well-defined Schur lists on the *joint* enclosure automatically pass, by the dimension bound above. If a nonresonant perforated endpoint is desired, decrease both satellite radii by an arbitrarily small common amount with both radii still above \(\pi\); by strict domain monotonicity the exceptional radii are countable. The full room has at least four lower eigenmodes, including the three first degree-one modes. The outgoing partial pattern even has a smooth source in the central comparison ball, obtained by cutting the sphere's outgoing solution off near its center.

Suppose a proposed branch leaves only \(H\) available for occupied matter. The entire annulus \(1.4\le r\le1.41\) is connected to infinity in the complement of \(H\). Hence the proposed total field there must equal the continuation of the true exterior sphere solution. Its means are
\[
 X(r)=\sum_{\ell\ge0}
 \frac{(2\ell+1)[j_\ell(r)y_\ell(8)-y_\ell(r)j_\ell(8)]^2}
 {(j_\ell(8)^2+y_\ell(8)^2)j_0(r)^2}.
\]
The angular norm uses probability measure. The fixed-radius series converges on compact sets away from the center, either by the usual large-order Bessel bounds for the soft sphere coefficient or the explicit punctured-ball continuation. The [rational interval check](continued-room-mean-check.py) proves the first eight terms have a mean drop strictly between 132564174 and 132564175. Each remaining term reinforces the drop. For \(\ell\ge8\) put \(v(r)=r[j_\ell(r)y_\ell(8)-y_\ell(r)j_\ell(8)]\). The Bessel Wronskian gives \(v(8)=0,v'(8)=-1/8\), and
\[
 v''(r)=\left(\ell(\ell+1)/r^2-1\right)v(r).
\]
Positivity of the coefficient implies \(v>0,v'<0\) throughout \(0<r<8\), by integrating inwards up to any first zero. Since \(\sin r\) is positive and increasing between 1.4 and 1.41, the normalized terms proportional to \((v/\sin r)^2\) all decrease. Formula (2) now excludes **every** soft filling in the three comparison balls, including arbitrary simultaneous choices there. Only two conditional trace means occur in this test. Recovering them by continuation generally uses the exact measured column.

### Direct exclusion of a branch with one measured far coefficient

For the branch with both satellites empty and arbitrary \(K\subset\bar B_{5/4}(0)\), take \(s=4/3\) and write \(f=U|_{r=s}\). Both Dirichlet-to-Neumann maps below use the outward radial derivative. On the inside the allowed zero extensions form a subspace of the unperforated ball energy space with the same outer trace. Its homogeneous Dirichlet first eigenvalue exceeds one, so variational minimization gives \(\Lambda_K^-\succeq\Lambda_0^-\succeq(\cot s-1/s)\mathrm{Id}\). The second inequality follows from the ground transform by \(j_0(r)\). On the outside \(\Re\Lambda^+\preceq-(1/s)\mathrm{Id}\), since each \(s^2|h_\ell^{(1)}(s)|^2\) is a positive polynomial in \(s^{-2}\). Explicitly it equals
\[
 \sum_{m=0}^{\ell}\frac{(\ell+m)!\,(2m)!}
 {(\ell-m)!\,2^{2m}(m!)^2}s^{-2m},
\]
by the terminating spherical Hankel identity. Normal matching gives \((\Lambda_K^--\Lambda^+)f=g=\partial_r I-\Lambda^+ I\). Taking the real part after pairing with \(f\) gives \(\|f\|\le\|g\|/\cot s\) in angular probability \(L^2\). The Bessel Wronskian gives
\[
 \|g\|^2=\sum_{\ell\ge0}\frac{2\ell+1}{s^4 |h_\ell^{(1)}(s)|^2}
 \le\sum_{\ell\ge0}\frac{(2\ell+1)s^{2\ell-2}}{[(2\ell-1)!!]^2}<5.
\]
Indeed use the highest-degree coefficient of the positive polynomial, with \((-1)!!=1\). The first two majorant terms are \(9/16,3\); the third is \(80/81\) and each ratio from the third onwards is less than \(1/10\). The rational check also verifies \(\cot(4/3)>1/5\). In particular \(|f_{\ell 0}|^2\le\|f\|^2<125\) at every degree.

Knowing just one angular coefficient \(F_{50}\) of the far pattern dictates \(f_{50}\) under this support hypothesis: add the known incident coefficient to \(i^{6} F_{50}h_5^{(1)}(s)\), taking \(u^s\sim e^{ir}F/r\) and probability-orthonormal harmonics. For the actual radius-eight sphere this gives exactly
\[
 |f_{50}|^2=
 \frac{11[j_5(s)y_5(8)-y_5(s)j_5(8)]^2}{j_5(8)^2+y_5(8)^2}>10000,
\]
also checked by directed rational intervals. This single linear far-field observable therefore excludes an entire completion branch, including infinitely many possible shapes in its central ball. No approximation of an unknown candidate's interior field enters this test.

**Scope.** These examples compare genuine sphere data against proposed residual supports. They do not exhibit two different physical generators or an actual ambiguous singular frontier of that sphere. Formula (2) is available after any genuine chamber expansion which reveals the needed traces. Its force depends on what that expansion reveals. Formula (1) and the positive-screen example show why a general canonical continuation rule cannot be inferred from passing all of the original Schur inequalities alone.
