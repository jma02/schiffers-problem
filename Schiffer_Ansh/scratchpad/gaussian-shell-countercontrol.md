# What a Gaussian or evanescent boundary probe can distinguish at a shell resonance

**Result.** There are strictly nested, strictly convex, analytic planar soft walls with different centroids and no common nontrivial Euclidean symmetry for which two nonzero wall conormals give exactly the same boundary functional on **every** Helmholtz solution regular in their intervening shell. This includes every Herglotz Gaussian beam and every complex-direction plane wave. An explicit example even comes from a single genuine smooth Herglotz illumination of both obstacles and has nonzero scattered far field. Its illumination is a finite angular-harmonic superposition. For a prescribed *traveling plane wave*, the remaining physical constraint is an explicit conormal matching condition in Experiment 4.

## Experiment 1. The exact nullspace for paired wall traces

Let \(K\Subset D\) be smooth, \(A=D\setminus\bar K\) connected, \(k^2\) a Dirichlet eigenvalue of \(A\), and \(0\ne\phi\) a corresponding eigenfunction. Orient \(\nu_D,\nu_K\) out of their *respective bounded solids*. Write \(q_D=\partial_{\nu_D}\phi,\ q_K=\partial_{\nu_K}\phi\). For the bilinear boundary pairing, Green's second identity gives
\[
     \int_{\partial D}v q_D-\int_{\partial K}v q_K
                       =-\int_A\phi(\Delta+k^2)v.                          \tag{1}
\]
The identity also holds with \(v\) replaced by its complex conjugate. In particular every \(H^1\) weak homogeneous solution in \(A\) has identical readings on the two walls, regardless of its growth elsewhere. The normal of \(A\) on its inner wall is \(-\nu_K\), which explains the minus sign on the left. Each wall conormal is nonzero by boundary Cauchy uniqueness. For the positive ground state, \(q_D<0,\ q_K>0\) by the Hopf lemma; thus each density separately even has one strict sign.

For any imposed \(k>0\) an arbitrary prescribed smooth eccentric shell can be scaled by \(\sqrt{\lambda_1(A)}/k\). To see directly that neither boundary functional need vanish, take \(D\) the unit disk, \(K\) an ellipse centered at \(c=(0.45,0)\) with semiaxes \(0.075,0.035\) inclined by \(\pi/5\), and \(k=\sqrt{\lambda_1(A)}\). The square \((-0.75,-0.25)\times(-0.25,0.25)\subset A\) gives \(k\le\sqrt8\,\pi\). For **every** real unit \(d\), \(\cos(kd\cdot(x-c))>0\) on \(\partial K\). Hence the inner reading on each plane wave has strictly positive real part after its center phase is removed. The common far pattern is nonzero in every real direction. An isometry preserving both walls fixes 0 and \(c\); the inclined unequal semiaxes exclude reflection in the center line. This is a deterministic symmetry-free eccentric example, with true nonzero boundary signatures at every observation angle.

**Outcome.** A beam that misses one wall geometrically can still have the same complex integrated flux there as on a wall it illuminates. The conclusion uses the exact two readings, without geometric-optics approximations.

## Experiment 2. A physical nonzero-scattering Herglotz example on explicit nonsymmetric walls

Set \(k=1,\ a=1/4\). For \(m=0,1,2\) put
\[
 Z_m(r)=-\tfrac{\pi a}{2}
       [Y_m(a)J_m(r)-J_m(a)Y_m(r)] .
\]
The Bessel Wronskian gives \(Z_m(a)=0,\ Z'_m(a)=1\). Let \(b>a\) be the first further zero of \(Z_0\), simple by the second-order ODE. The strictly positive \(Z_0\) on \((a,b)\) is the radial Dirichlet ground state at eigenvalue 1, and the full annular ground state by positivity. Both \(Z_1(b)\) and \(Z_2(b)\) are nonzero. Otherwise the corresponding separated mode on the annulus would have Rayleigh quotient at least \(1+m^2/b^2\), since the radial part has Rayleigh quotient at least 1. This contradicts its Helmholtz equation at 1.

With \(0<|\delta|\) small define in \(r>0\)
\[
       W(r,\theta)=Z_0(r)+\delta\{Z_1(r)\cos\theta+
                                  Z_2(r)\cos(2\theta+\pi/4)\}.
\]
Its inner zero wall is the original circle \(r=a\). By the implicit function theorem its next zero wall is a closed analytic radial graph \(R_\delta(\theta)\) with
\[
 R_\delta=b-\frac{\delta}{Z_0'(b)}
             [Z_1(b)\cos\theta+Z_2(b)\cos(2\theta+\pi/4)]
             +O(\delta^2)
\]
in every fixed finite derivative norm. The walls enclose a strictly convex smooth obstacle apiece. The outer centroid shifts by a nonzero multiple of \(\delta(1,0)+O(\delta^2)\), by the polar first-moment formula and \(Z_1(b)\ne0\). Any isometry preserving both fixes the center of the inner circle. The nonzero first Fourier harmonic rules out all rotations except identity. If a sequence of \(\delta\to0\) admitted reflection axes, compactness would give an axis preserving the normalized perturbation in the displayed formula. Its first harmonic forces the horizontal axis, which its second harmonic with phase \(\pi/4\) excludes. Thus all sufficiently small nonzero \(\delta\) give a pair with no nonidentity symmetries. The field \(W\) has one strict sign between the walls for small \(\delta\), by its uniform simple normal slopes near both zeros and compact positivity away from them.

Each mode decomposes **exactly** into a regular incident part plus an outgoing part:
\[
  Z_m(r)=-\tfrac{\pi a}{2}
   \{[Y_m(a)-iJ_m(a)]J_m(r)+iJ_m(a)H_m^{(1)}(r)\}.
\]
Finite combinations of \(J_m(r)e^{\pm im\theta}\) are entire Herglotz waves with smooth angular densities, by the elementary plane-wave Fourier expansion. Hence the three regular terms define a single known Herglotz incident wave \(H\). The three Hankel terms constitute an outgoing scattered wave \(w\), with a nonzero monopole because \(J_0(1/4)\ne0\), for example from its convergent alternating power series. For sufficiently small \(\delta\) its far pattern is even nonzero in every direction. Both the inner disk and the outer nonsymmetric obstacle have the actual physical total field \(H+w=W\) in their respective exteriors. Their far fields coincide and are nonzero. Thus (1) is realized by bona fide exterior conormals of both scatterers under this particular coherent Herglotz illumination, not just by arbitrary source densities. All these conclusions transfer to any prescribed \(k>0\) by spatial rescaling.

**Physical limitation.** No traveling plane wave has this conormal on the inner disk, even after multiplying it by a complex scalar. Its boundary angular Fourier support here is \(\{0,\pm1,\pm2\}\). For a traveling plane wave from \(\alpha\), the \(m\)-th circular soft-disk wall conormal is
\[
             -\frac{2i\,i^m e^{-im\alpha}}{\pi a H_m^{(1)}(ka)}
\]
for every integer \(m\), by the Bessel Wronskian. All these coefficients are nonzero. The example consequently disproves a claim for arbitrary Herglotz *illumination* and every claim derived solely from the nullity of the two-wall *test* pairings. It does not give a collision of prescribed traveling-plane illuminations.

## Experiment 3. Evanescent fields, superoscillations, singular probes, and a numerical check

An evanescent test \(v(x)=e^{i\zeta\cdot x}\) with \(\zeta\cdot\zeta=k^2\) satisfies (1) with zero right hand side. The complex bilinear dot product is the dispersion relation. Finite or continuous superpositions, including Gaussian angular spectra and superoscillating Herglotz sequences with unbounded incident norms, retain exact cancellation at each sequence index. The paired traces lie in a closed proper hyperplane of \(H^{1/2}(\partial D)\oplus H^{1/2}(\partial K)\). In particular the approximation error of any proposed target \((f_D,f_K)\) in this trace norm is at least
\[
   \frac{|\int_{\partial D} f_Dq_D-\int_{\partial K} f_Kq_K|}
        {(\|q_D\|_{H^{-1/2}(\partial D)}^2+
          \|q_K\|_{H^{-1/2}(\partial K)}^2)^{1/2}} .
\]
This lower bound applies even when the angular source norm is permitted to diverge. For approximate beams, (1) bounds the mismatch by \(\|\phi\|_{L^2(A)}\|(\Delta+k^2)v\|_{L^2(A)}\). A singular Green probe with an actual point source in \(A\) can return \(\pm\phi(x)\); implementing such an interior source changes the available data. A test singular only inside \(K\) or outside \(D\) is still homogeneous in \(A\) and gives zero. The nonnegative intensity \(|v|^2\) also generally has a nonzero Helmholtz residual and does not give an additional linear Herglotz measurement.

The [reproducible computation](check-gaussian-shell-countercontrol.js) integrates the radial ODE with unit initial slopes, solves for the outer zero graph, and computes both boundary readings independently. For \(a=0.25,\delta=0.004\) it gives \(b=3.2065740019\), with \(3.1389330<R_\delta<3.2768731\) at the sampled angles. The following are absolute discrepancies with 1024 wall quadrature nodes. The complex test directions are \((\cos(\alpha+i\eta),\sin(\alpha+i\eta))\), \(\alpha=0.37\). The last row uses angular density proportional to \(\exp(32(\cos(\theta-\alpha)-1))\), the periodic localized Gaussian.

| Test | Inner reading, real part | Absolute outer/inner difference |
| --- | ---: | ---: |
| Real plane, \(\eta=0\) | 1.54634613 | \(3.1\,10^{-14}\) |
| Evanescent, \(\eta=0.8\) | 1.54659290 | \(2.9\,10^{-13}\) |
| Evanescent, \(\eta=1.5\) | 1.54692606 | \(1.3\,10^{-11}\) |
| Gaussian angular density | 1.54634626 | \(3.0\,10^{-14}\) |

**Outcome.** The analytic identity is exact. The loss of numerical digits for stronger exponential growth is consistent with cancellation of larger terms. Neither narrower beams nor exponentially large test coefficients escape the closed trace obstruction.

## Experiment 4. The distinction for a prescribed traveling plane wave

For a fixed nested pair and prescribed plane \(I=e^{ikd\cdot x}\), let \(U_D\) be the actual exterior total field for the larger soft obstacle. Coincidence of the two physical columns is exactly equivalent to
\[
   \partial_{\nu_D}U_D\ \in\
          \{\partial_{\nu_D}\psi:\psi\in\ker(-\Delta^D_A-k^2)\}.
\]
Necessity follows by Rellich and restriction of the inner-obstacle total field to the shell. Sufficiency follows by gluing this shell eigenfunction to \(U_D\) across the outer wall with matching Dirichlet and conormal traces: the resulting outgoing-corrected field solves the inner-obstacle exterior problem and has the prescribed incidence. This formulation distinguishes testing two nonradiating densities from establishing the actual physical match. Real and imaginary parts of a traveling-wave total field are independent in every open part of its exterior, since otherwise one phase of the incident plane would decay at infinity. A simple shell eigenvalue therefore cannot produce a plane-wave collision, notwithstanding Experiments 1–3. A repeated shell eigenvalue leaves the physical conormal test outstanding. Equality of all additional homogeneous Gaussian/evanescent test readings by itself does not decide that test.

## Experiment 5. A symmetry-free eccentric shell with two independent phases and nonzero radiation in every viewing direction

The simple-eigenvalue restriction is unnecessary for the beam countercontrol itself. Start with a concentric annulus \(a<r<1\), \(a>0\) small. Its first angular-degree-one radial eigenvalue \(k_a^2\) is an isolated *exact double* eigenvalue. For completeness, as \(a\downarrow0\) the Dirichlet eigenvalues converge monotonically to those of the disk by min–max with logarithmic point cutoffs. In the disk the second and third eigenvalues are precisely the fundamental degree-one pair, separated from the first and fourth: the first positive zero of \(J_1=-J_0'\) is strictly between the first two zeros of \(J_0\), and angular degrees \(\ge2\) have a strictly higher fundamental Rayleigh quotient by the centrifugal term. Cut off the two disk degree-one eigenmodes radially to recover the limiting upper bound in their own angular sectors. Thus for all sufficiently small \(a\) these sectors supply the whole isolated disk-like two-dimensional cluster. Write its normalized real basis \(F(r)\cos\theta,F(r)\sin\theta\), with \(F'(a),F'(1)\ne0\).

Keep the inner disk fixed and vary the outer radius by
\[
  r=1+\epsilon[\cos\theta+\cos 3\theta+\cos(4\theta+\pi/7)]
                         +s\cos 2\theta+t\sin 2\theta .
\]
Pull back to the fixed shell by a smooth radial diffeomorphism equal to the identity near the inner circle. The isolated spectral projection, and a real orthonormal frame obtained by projecting and orthonormalizing the old basis, vary analytically in the three parameters. This follows directly from the resolvent contour around the isolated cluster for the pulled-back elliptic form and the analytic inverse of its two-dimensional Gram matrix. In that frame the cluster is represented by a real symmetric \(2\times2\) matrix \(M\). Its traceless entries \(M_{11}-M_{22},\,2M_{12}\) have first derivative in an outer normal velocity \(h\) equal to a common nonzero factor times
\[
     \left(\int_0^{2\pi}h\cos 2\theta\,d\theta,\
           \int_0^{2\pi}h\sin 2\theta\,d\theta\right).
\]
This is the Dirichlet Hadamard formula on the eigenspace, also obtained by differentiating the zero boundary values, then integrating against the old eigenmodes. The first derivative from the moving orthonormal frame has no traceless commutator with the scalar unperturbed cluster. The \(s,t\) Jacobian is invertible; the \(\epsilon\) column is zero by Fourier orthogonality. Therefore analytic \(s(\epsilon),t(\epsilon)=O(\epsilon^2)\) preserve an exact double eigenvalue \(k_\epsilon^2\) and its gap to the rest. The first and fourth harmonics again give no common reflection or rotation, and the first harmonic displaces the outer centroid. Both obstacles remain strictly convex. Rescale the pair if a particular \(k\) is prescribed.

Let \(\phi_\epsilon\) be the first real frame vector plus \(i\) times the second. Its real and imaginary parts are independent. The two boundary conormals converge smoothly to \(F'(1)e^{i\theta}\) and \(F'(a)e^{i\theta}\), pulled back to their circle parameters; use smooth elliptic boundary regularity for these varying smooth domains. Consequently both are nowhere zero, have winding number one, and have no constant phase. Their layer radiation signatures agree by (1). At \(\epsilon=0\) the inner signature is a nonzero constant times \(J_1(k_a a)e^{i\arg\omega}\), uniformly nonzero since \(a\) is small. Uniform convergence in direction preserves this property for small nonzero \(\epsilon\).

Nevertheless these examples still fail the physical single-plane matching test, uniformly over all incidence orientations. The inner obstacle remains a disk. Its true plane-wave conormal has a nonzero constant Fourier coefficient at \(k_a\), independent of orientation, as given in Experiment 2. Every vector of the limiting two-dimensional complex eigenspace conormal span on the inner wall has zero constant Fourier coefficient. The two-dimensional conormal spaces converge in the Grassmannian as \(\epsilon\to0\) since the frame converges with independent limit. The disk plane-wave conormals depend continuously on frequency and orientation, and the latter parameter is compact. They therefore remain at positive \(L^2\) distance from the shell eigenspace conormal span for sufficiently small \(\epsilon\). A matching physical pair would restrict to one of those shell conormals on its inner wall, which is impossible in this construction.

**Outcome.** Exact cancellation for every Herglotz or evanescent probe is compatible at once with eccentric walls of trivial symmetry, a double shell resonance, two independent complex phases, nonvanishing winding conormals, and a common radiation signature nonzero in every direction. The traveling-plane trace retains information absent from all these structural tests. In this explicit perturbative family its constant angular coefficient detects the mismatch.

## Experiment 6. One of the two conormals can be the actual prescribed plane-wave conormal on any obstacle

Fix any soft \(K\), its actual physical one-plane-wave conormal \(q_K\), and any smooth enclosure \(K\Subset D\) with connected exterior and \(k^2\) outside the *filled \(D\)* Dirichlet spectrum. Define \(T:H^{1/2}(\partial D)\to H^{1/2}(\partial K)\) by solving the regular Dirichlet Helmholtz equation in \(D\) and restricting it to \(\partial K\). Its kernel is smooth because the boundaries are separated. Every Herglotz or complex-direction entire test has paired traces exactly of the form \((f,Tf)\). In fact their closure is the full graph of \(T\). To verify density on \(\partial D\), if \(\sigma\in H^{-1/2}(\partial D)\) annihilates every Herglotz trace, its single layer has zero far field and hence is zero outside. It has zero interior Dirichlet trace by continuity and vanishes inside by nonresonance; the conormal jump then gives \(\sigma=0\). The graph claim follows by the boundedness of \(T\).

The smooth equivalent outer density \(q_D=T^{\rm t}q_K\), with bilinear transpose, therefore reproduces the actual inner wall functional on **every** entire homogeneous test. This works at nonresonant shell frequencies too. All far-pattern identities, including any optical-theorem scalar check computed from that actual measured column, are inherited automatically. Choose an enclosing sphere sufficiently far out that the actual total \(U_K\) is nowhere zero on it (the scattered pressure decays uniformly; the incident modulus is one), avoiding its discrete Dirichlet radii. If this \(q_D\) were the physical conormal for that soft enclosure at the same incident wave, the far fields would coincide and Rellich would force \(U_K=0\) on the sphere. Thus even the full set of exact test readings and a physical one-plane conormal on **one** proposed wall fail to make the other equivalent density physical.

There are two different probe spaces. Allowing *all* homogeneous solutions on the shell, including solutions singular in the filled inner solid, gives a larger test space than restrictions of entire waves. Its joint trace range on the two walls is exactly the space satisfying all the compatibility relations (1) from the shell's Dirichlet eigenspace. Indeed lifting the two boundary values and applying the interior Dirichlet Fredholm alternative gives precisely those relations. In particular, the full-shell trace range is surjective off the shell spectrum. Entire-beam testing instead has the graph restriction just proved, even there. Poles physically placed inside \(K\) would supply additional tests unrelated to a fixed measured far-field column.

**Outcome.** An arbitrarily remote fictitious outer wall can represent data from a known traveling plane hitting an arbitrary genuine obstacle on every Herglotz and evanescent receiver. The missing information is the homogeneous physical boundary condition on the fictitious wall. A nonradiating shell eigenmode provides an obstruction even after allowing all shell-regular tests.

## Experiment 7. Physical nonzero Herglotz controls for all combinations of soft and hard walls

This extension permits the two competing obstacles to have either boundary label separately. Fix \(k=1\) and an inner circle of small radius \(a>0\). For \(m=0,1,2\) put
\[
 T_m(r)=J_m(r)-\eta_m Y_m(r),\qquad
 \eta_m=\begin{cases}J_m(a)/Y_m(a)&\text{inner soft},\\
                      J_m'(a)/Y_m'(a)&\text{inner hard}.
       \end{cases}
\]
Each \(T_m\) satisfies the chosen inner condition. Their real coefficients \(\eta_m\to0\) as \(a\downarrow0\) by the small-argument Bessel expansions; choose \(a\) small enough that the denominators and \(\eta_0\) are nonzero. Hence \(T_m\to J_m\) with derivatives on compact subintervals of \((0,\infty)\). Define \(W=T_0+\delta[T_1\cos\theta+T_2\cos(2\theta+\pi/4)]\). As in Experiment 2, it is a single finite-harmonic smooth Herglotz incident wave plus a nonzero outgoing Hankel combination. Taking \(\delta\) sufficiently small after fixing \(a\) keeps its outgoing far amplitude nonzero in every observation direction.

For an outer soft wall, take a simple zero \(b\) of \(T_0\) near the first positive zero of \(J_0\). There \(T_1(b)\) and \(T_2(b)\) are nonzero for small \(a\), since \(J_1=-J'_0\) and \(J_2=2J_1/r-J_0\). The zero graph from Experiment 2 gives a strictly convex analytic outer wall with shifted centroid and no common symmetry with the inner disk.

For an outer hard wall take instead \(b\) a simple zero of \(T'_0\) near the first positive zero \(b_0\) of \(J_1\). At \(\delta=0\) the gradient vector field \(\nabla T_0\) has \(r=b\) as a compact invariant circle consisting of equilibria. The linearized time-one map is identity tangentially, and multiplies the radial direction by \(e^{T''_0(b)}\ne1\). This normally hyperbolic invariant manifold therefore persists under the analytic small perturbation \(\nabla W\) as a \(C^2\) circle \(r=R_\delta(\theta)\) close in \(C^2\) to \(b\); the unperturbed gap dominates every prescribed finite tangential regularity order. One may extend the vector fields smoothly outside a compact annular neighborhood to take complete flows. The invariant circle of the flow has \(\nabla W\) tangent everywhere and hence exactly \(\partial_\nu W=0\), including at stationary points. [Fenichel, persistence theorem](https://iumj.org/article/2158/)

The radial graph satisfies
\[
   \partial_r W(R_\delta,\theta)
          =R_\delta'(\theta)\partial_\theta W(R_\delta,\theta)/R_\delta^2 .
\]
As \(\|R_\delta-b\|_{C^1}\to0\), the right side is \(o(\delta)\). Uniform Taylor expansion first gives \(\|R_\delta-b\|_\infty=O(\delta)\) by \(T_0''(b)\ne0\), and then
\[
 R_\delta=b-\frac{\delta}{T_0''(b)}
   [T'_1(b)\cos\theta+T'_2(b)\cos(2\theta+\pi/4)]+o(\delta).
\]
Both coefficients are nonzero since at \(b_0\), \(J'_1(b_0)=J_0(b_0)\ne0,\ J'_2(b_0)=2J_0(b_0)/b_0\ne0\). The first harmonic gives distinct centroids and the incompatible second harmonic excludes a common reflection, as before; strict convexity follows from the \(C^2\) convergence. This argument yields the \(C^2\) class needed for the physical obstacle, without asserting analytic regularity of the persisting hard wall.

The same entire incident \(H\) and outgoing scattered \(w\) solve both exterior problems with their prescribed label. For any homogeneous shell test \(v\), its Wronskian wall functional \(\int(v\partial_\nu W-W\partial_\nu v)\) agrees on both walls by Green's identity, reducing to the natural soft or hard testing term at each wall. For a hard inner disk its physical boundary pressure under a genuine single plane has nonzero Fourier coefficient at every order by the Bessel Wronskian and \(H_m^{(1)\prime}(a)\ne0\); the present physical Herglotz control has only finitely many orders there. The corresponding soft disk distinction was already computed in Experiment 2.

**Outcome.** Exact Herglotz-illumination equality is realizable with a nonzero scattered far field on strictly nested smooth, eccentric, strictly convex obstacles with trivial common symmetry for all four pairs of the two labels. The hard wall uses an invariant gradient circle. The construction supplies a control for proposed detection proofs using arbitrary coherent illuminations or homogeneous receiver tests; it does not supply a prescribed traveling-plane collision.

## Experiment 8. What a Gaussian spectrum used as a new illumination can certify

Let the *actual illuminating field* be \(H_g(x)=\int_{S^{n-1}}e^{ikd\cdot x}g(d)\,dS(d)\) with smooth angular density \(g\); write the scattered asymptotic in the convention \(w(r\omega)=r^{-(n-1)/2}e^{ikr}(F(\omega)+o(1))\). If its total wave has constant phase \(e^{i\chi}\) in any nonempty open part of the connected physical exterior, the same reality condition holds throughout by continuation. Stationary phase for \(H_g(r\omega)\) at its two nondegenerate stationary directions \(\omega,-\omega\) compares outgoing and incoming components of this real-up-to-phase total and gives
\[
       F(\omega)=C_{n,k}\,[e^{2i\chi}\overline{g(-\omega)}-g(\omega)],
       \qquad C_{n,k}=(2\pi/k)^{(n-1)/2}e^{-i\pi(n-1)/4}.
\]
If \(g\ne0\) is supported in a cap of angular radius strictly less than \(\pi/2\), this would make the analytic \(F\) vanish on an open part of the observation sphere and then everywhere. The remaining antipodal relation is impossible for such support. Thus genuinely one-sided smooth incident angular spectra always supply two independent real phases.

For the entire analytic localized Gaussian spectrum \(g(\omega)=\exp(\beta d\cdot\omega)\), \(\beta>0\), compact support is unavailable. Nevertheless for every real \(e\perp d,\ |e|=1\), continue the identity along the complex angular geodesic \(\omega_s=\cosh(s)d+i\sinh(s)e\). Its right hand side in modulus grows as a nonzero constant times \(\exp(\beta\cosh s)\). In the ordinary far-field representation over the physical obstacle boundary, each integral kernel is \(e^{-ik\omega_s\cdot x}\) times a factor polynomial of degree at most one in \(\omega_s\). Thus
\[
   \beta\le k\,\sup_{x\in\bar K}e\cdot x,\qquad
   \beta\le k\,\sup_{x\in\bar K}(-e)\cdot x .
\]
Consequently any transverse width of the physical obstacle smaller than \(2\beta/k\) proves that the two real phases of its actual total are independent. In particular such an illumination cannot generate a collision on a strictly nested shell of simple eigenvalue for the pertinent homogeneous separated boundary conditions. A prescribed traveling plane already has independent phases by its nondecaying far behavior. The angular Gaussian arriving as a receiver test of the one prescribed plane in Experiments 1–7 is governed by the zero on the right side of (1), not this distinct new-illumination test.
