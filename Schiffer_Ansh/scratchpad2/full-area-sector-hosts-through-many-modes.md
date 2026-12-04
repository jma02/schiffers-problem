# Two narrow notches and full-area hosts with many interior modes

Write \(B\) for the unit disk. There are real analytic nonconvex planar Jordan solids with area arbitrarily close to \(\pi\), just two opposing radial notches, and exactly eight interior Dirichlet eigenvalues strictly below \(k^2\) at every \(7.02\le k\le7.588\). Each is identified among all admissible sound-soft rivals by each single prescribed plane wave at every \(0<k\le7.588\).

More generally, fix \(0<c<1/\pi\). For every sufficiently large prescribed \(K\) there are real analytic nonconvex Jordan solids, arbitrarily close to \(B\) in filled Hausdorff distance and area, with exactly \(\lfloor cK\rfloor\) actual Dirichlet eigenvalues below \(K^2\). The same solid is identified among all admissible rivals, including disconnected material, by each prescribed single plane wave at **every** \(0<k\le K\). No lower bound on the depth of a buried rival is imposed. The construction specifies a formula and proves that its parameters can be taken sufficiently small. The smallness threshold is qualitative.

## Notches and their interior spectral limit

Fix a finite partition of the circle into angular intervals, with endpoints \(\theta_j\). Put
\[
 P(\theta)=\prod_j(1-\cos(\theta-\theta_j)),\qquad
 \rho_h(\theta)=1-(1-h)\frac{h}{h+P(\theta)},\quad 0<h<1.
\]
The solid \(D_h=\{r\le\rho_h(\theta)\}\) is a real analytic star-shaped Jordan solid. Its radius equals \(h\) at the partition endpoints and converges locally uniformly to one away from them. Its area converges to \(\pi\) by dominated convergence, and it converges in filled Hausdorff distance to \(B\) by first displacing any angle away from those finitely many rays. These bodies are nonconvex for small \(h\): two points at positive fixed radius with angles immediately to either side of an endpoint have a chord crossing the missing part of its ray.

The Dirichlet spectrum converges, with multiplicity at each fixed index, to the direct sum of the Dirichlet spectra of the open circular sectors. For the upper bound take compactly supported smooth approximations to the first finitely many sector modes. Their supports are eventually inside \(D_h^\circ\). For the lower bound take bounded-energy modes on \(D_h^\circ\), extended by zero to \(B\). Weak \(H^1_0(B)\) and strong \(L^2(B)\) compactness preserve orthogonality. On every closed subsegment of each marked open radius away from its endpoints the traces are eventually zero. Weak continuity of the straight-line trace gives zero trace there for the limit. The restrictions to each Lipschitz sector have zero boundary traces almost everywhere, hence belong to its \(H^1_0\). Lower semicontinuity and min–max give the other bound. This proof applies directly to sectors of angle at most \(\pi\), as used below.

## Two half disks at a moderate frequency

Use just \(0,\pi\) as endpoints. The limiting eigenfrequencies of either half disk are \(j_{m,n}\), \(m,n\ge1\), once per angular sine mode. Exactly four lie below every \(k\in[7.02,7.588]\): \(j_{1,1},j_{2,1},j_{3,1},j_{1,2}\). The [128-bit checker](two_notch_band_check.py) verifies the counts at both endpoints by consecutive-order interlacing and the signs of Bessel functions, and verifies at least seven sign reversals of a scalar projection of the physical disk conormal on one half circle throughout the interval, in 24 closed subintervals. Disk reflection duplicates those sign reversals. Thus \(\lambda_8(D_h)<7.02^2<7.588^2<\lambda_9(D_h)\) for sufficiently small \(h\). Here \(\lambda_i\) counts multiplicity.

The [folded-wall proof](hausdorff-one-wave-near-disk.md) transfers the cyclic order and strict signs to the true conormal, and puts every distinct matching rival strictly inside the true host. It applies on positive compact frequency bands because the disk exterior nonzero set is connected at each frequency and for all directions. The endpoints of the measured sign arcs and the scalar target phase may depend on the limiting \(k,d\). A compactness argument makes the host neighborhood uniform. [Disk exterior theorem](../scratchpad/soft-disk-angular-fibers.md)

At least fourteen cyclic alternating signs on the outer boundary of a matching shell force at least eight nodal domains of that real physical quadrature. The restrictions to those domains, and the other real quadrature, span at least nine nonpositive Dirichlet trial directions at \(k^2\). The other quadrature is independent of the nodal restrictions because proportionality on an open nodal component contradicts the traveling incident wave by unique continuation. It is form-orthogonal to the restrictions by its eigen-equation. Zero extension from the shell to the host contradicts \(\lambda_9(D_h)>7.588^2\). [Planar boundary sign and nodal-domain theorem](winding-test.md)

The same nine trials apply down to \(k=6.35\) by the existing [disk frequency atlas](disk_frequency_atlas_check.py). For \(0<k\le6.35\) use the existing [rough-disk uniqueness theorem](disk-dipole-endpoint.md), whose threshold exceeds \(j_{1,2}>7\). This supplies the whole stated band on one fixed host for all sufficiently small \(h\).

## Growing the actual host spectral index at nearly full area

For \(K\) large, the illuminated disk physical conormal is \(K e^{iKs}(2is+O(K^{-1}))\) on each fixed compact interval of \(s=d\cdot\nu\in(-1,0)\). Pick such an interval of length greater than \(\pi c\). A real projection at equally spaced incident phases supplies \(m\) half-circle reversals with \(m\ge \lfloor cK\rfloor\) for large \(K\), using a fixed extra interval length to absorb the endpoint losses. The chosen strict signs persist on a window \([K-\eta,K]\), \(\eta>0\). Rotation covers all single directions. [Previously established illuminated sign count](disk-high-frequency-thin-hosts.md)

Write \(N=\lfloor cK\rfloor\). In a sector of angle \(\pi/\nu\) the first eigenfrequency is \(j_{\nu,1}\) and the next is \(\min(j_{2\nu,1},j_{\nu,2})\), strictly larger. Choose \(\nu=\nu_*\) solving \(j_{\nu_*,1}=K\) by continuity and strict angular monotonicity. The classical fixed-first-zero asymptotic \(j_{\nu,1}/\nu\to1\) gives \(\nu_*/K\to1\). Decrease \(\nu\) slightly so that \(K-\eta/2<j_{\nu,1}<K\) and the second frequency still exceeds \(K\). Make \(N\) sectors of this width. They fit with room to spare since \(N\pi/\nu\to c\pi<2\pi\), choosing the decrement as small as needed. Divide the remaining angle into finitely many narrow sectors with \(\pi/\text{width}>K\), so even their fundamental frequencies exceed \(K\). [Large-order Bessel zeros](https://dlmf.nist.gov/10.21#viii)

The spectral limit now implies
\[
 (K-\eta)^2<\lambda_1(D_h)\le\lambda_N(D_h)<K^2<\lambda_{N+1}(D_h)
\]
for all sufficiently small \(h\) (choose \(0<\eta<K\)). Exterior containment and contact follow from disk convergence on compact positive subbands. Frequencies tending to zero are covered uniformly by the [small-capacity theorem](../scratchpad/soft-planar-capacity-projection.md), since \(D_h\subset B\). Below \(K-\eta\), no nonzero shell eigenmode can fit. In the top window the transferred signs yield \(m+2>N\) independent nonpositive directions for any proposed matching shell, contradicting the displayed spectral gap. This argument allows the notch angles, their number and the host to depend on \(K\).

## Outcome and limitations

Shrinking the angular width of a radial cut costs arbitrarily little area and still enforces a zero trace on the limiting interior modes. The two-notch example uses this fact beyond the previous \(0.983\pi\) area condition in the \(7.274\) band. The growing family keeps nearly full area while retaining linearly many subthreshold modes, whereas [the earlier sign and area construction](disk-high-frequency-thin-hosts.md) required area of order \(1/K\). Bare current conservation on a separating crosscut gives zero net flux, and a signed positive-part flux estimate retains an unmeasured interface term. The proof instead uses the actual global spectrum after the cuts and the measured signs on the outer wall. It gives a deterministic class of truths at one incidence and does not resolve an arbitrary unstructured host.
