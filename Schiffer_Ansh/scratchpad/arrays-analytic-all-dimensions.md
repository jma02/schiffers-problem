# Near-ball obstacles and their separated arrays in all dimensions

Fix \(n\ge2,\ k>0,\ d\in S^{n-1}\) and a finite list of positive radii \(a_1,\ldots,a_m\). Let \(R_\theta\) be real rotation through \(\theta\) in a fixed coordinate two-plane. For a real height \(g\) on \(S^{n-1}\), a strip norm \(\|g\|_B\) bounds the \(C^2(S^{n-1})\) norms of the \(2\pi\)-periodic holomorphic extensions of \(\omega\mapsto g(QR_\theta\omega)\) to \(|\Im\theta|<B\), uniformly over \(Q\in SO(n)\). Set it to infinity if the extensions do not exist.

**Theorem.** There exist \(B<\infty,\ \epsilon>0,\ L<\infty\), depending on the fixed data above, such that the following true obstacle is uniquely determined among all bounded admissible \(C^2\) sound-soft rivals by the prescribed single wave:

\[
 D=\bigcup_{i=1}^m\{c_i+r\omega:\ 0\le r<a_i+g_i(\omega)\},\qquad
 \|g_i\|_B<\epsilon,\qquad |c_i-c_j|>L\quad(i\ne j).
\]

The component profiles need have no common shape, orientation or symmetry. This includes any finite list of independently chosen near-spherical triaxial ellipsoids in three dimensions, near-circular ellipses in the plane, and bounded-degree perturbations of the radii by spherical polynomials. With \(g_i=0\) it proves uniqueness of separated arrays of balls of arbitrary individual size \(ka_i\), in **every** dimension. Taking \(m=1\) gives one connected near-ball throughout the same dimensional range. The strip width, size threshold and separation are existential. In particular, the statement does not specify a usable numerical separation for a particular array.

## 1. The role of the new even-dimensional ball theorem

Scale to \(k=1\). For the isolated ball of any radius \(a\), write \(U_a\) for its one-plane-wave field continued to real \(r>0\). The [angular-fiber sphere theorem](soft-disk-angular-fibers.md) proves that the conjugate pair has no nonconstant-radius meridian zero curve on the logarithmic continuation, including in the plane and in even space dimensions. Since constant-radius zero walls occur only at \(r=a\), the quotient

\[
 V_a(r,\omega)=U_a(r,\omega)/(r-a)
\]

has only isolated meridian zeros at real \(r>0,-1\le b=\omega\cdot d\le1\). A complex curve at \(r=a\) for the divided pair would force the normal derivative to vanish on an entire angular arc. This is impossible by boundary Cauchy uniqueness. Finiteness on every compact meridian strip follows because the angular functions are analytic on both sides of \(b=\pm1\).

In physical space these zeros form finitely many smooth latitudes and axial points on every closed annulus. A latitude at \(-1<b<1\) has dimension \(n-2\); when \(n=2\) it consists of two points. Their union in a fixed closed room, together with the center, is a compact set \(S_a\) of zero inhomogeneous \(H^1\) capacity. A logarithmic cutoff in two transverse variables proves this for each compact smooth codimension-two stratum, including points in dimension two. Take countable unions over shrinking annuli and add the center. Inside a ball or connected annulus the complement is path connected: after keeping a particular path away from the center, finitely many smooth codimension-two strata can be avoided by a small generic polygonal perturbation with fixed endpoints. This is a deterministic topological statement. The exterior of a large containing ball is zero-free for the whole isolated total field.

## 2. Uniform control of the incoming wave contributed by other components

Suppose the asserted triple \(B,\epsilon,L\) does not exist. For integer \(N\to\infty\), choose counterexamples with strip width \(N\), profile norms \(<1/N\), and pairwise separations \(>N\). When \(m=1\) the last condition is vacuous and the interactions below vanish. All translated local shapes converge to their fixed reference balls in \(C^2\). Use \(s=(n-1)/2\).

The actual scattered wave is a sum of outgoing fields \(w_{i,N}\) in the translated rooms. Their outgoing Cauchy data on fixed-radius enclosing spheres are uniformly bounded. Here and below the local coordinates in \(w_{i,N}\) are centered at \(c_i\). One proof uses outgoing single-obstacle Dirichlet extensions \(T_{i,N}\) from prescribed Dirichlet traces, as in [the separation argument](separated-components.md). Pullback to the reference ball chart gives uniform boundedness of these extensions as operators into local \(H^1\). Their transfer to any other physical boundary has norm \(O(N^{-s})\) by Green representation on a fixed surrounding sphere and the fixed-\(k\) outgoing kernel estimates (including one derivative). The product of the \(m\) boundary spaces has fixed finite length and norms uniformly equivalent to the reference ones. The interacting boundary-data system is identity plus this off-diagonal operator and is invertible by a Neumann series. Uniform outgoing traces on any fixed outer annulus follow by interior regularity. These uses of the real fixed-radius resolvent do not require a continuation into the individual components.

Consequently, near each center the actual incoming field is a translated plane wave plus the fields of the other rooms. Denote it by \(h_{i,N}\), and put \(\alpha_{i,N}=e^{id\cdot c_i}\). For every **fixed** complex Cartesian ball \(\{z\in\mathbb C^n:|z|\le M\}\), this incoming field extends holomorphically there for large \(N\), with

\[
 \sup_{|z|\le M}|h_{i,N}(z)-\alpha_{i,N}e^{id\cdot z}|
       \le C_M N^{-s}.
 \tag{1}
\]

Indeed write each distant field by Green representation on its fixed real enclosing sphere. The bilinear squared distance from the complex observation point to a point on that sphere has positive real part for large separations, with its square root on the branch of positive real part equal to the real-room separation plus \(O_M(1)\). Its imaginary part is bounded by a constant depending on \(M\), and its real part grows with the separation. Thus the outgoing fundamental solution, its normal derivative on the source sphere, and any fixed additional observation derivatives are \(O_M(N^{-s})\) by the large-positive-argument sector Hankel asymptotics. No logarithmic-cut ambiguity arises in even dimensions. The actual integration data on these source spheres are uniformly bounded as above. These estimates also give real field convergence of each room's outgoing contribution to the phased isolated-ball wave on external fixed annuli (by continuous dependence on the real boundary and illumination). Green representation then gives uniform convergence with an \(o(1)\) bound on the entire exterior of a larger fixed room.

## 3. Inward annular continuation with complex rotation of the local incidence

Fix any punctured compact radial interval \(\delta\le r\le R'\). For one room with base radius \(a\), choose a free observation sphere of radius \(R>a+1\). The outgoing trace difference on \(r=R\), relative to \(\alpha_{i,N}\) times the isolated ball, has exponentially small high spherical degrees at an arbitrarily large fixed rate. This yields continuation of the actual interacting local total field into that punctured interval, uniformly converging there in \(C^1\) up to its phase.

To see this, fix first \(B'>\max(0,\log(R/\delta))+1\) and \(B''>B'\). Rotate the local shape and its local incident function together. For real \(\theta\), evaluation of the scattered trace at \(QR_\theta\omega\) is the ordinary real covariance identity on the rotated shape of height \(g_i(QR_\theta\,\cdot)\) and illumination \(z\mapsto h_{i,N}(QR_\theta z)\). The comparison ball receives \(\alpha_{i,N}e^{id\cdot QR_\theta z}\). Holomorphically extend this formula in \(\theta\) to \(|\Im\theta|<B''\). On a fixed truncated domain the pullback matrix for the principal part is \(\det J\, J^{-1}J^{-T}\); all its coefficients and the mass density vary holomorphically and uniformly by \(O(1/N)\) from the real reference. Exact outgoing DtN on a fixed outer sphere and the inner zero-trace space are unchanged. The variational inverse is uniformly bounded by the Neumann series about the ball's invertible real operator. Formula (1), used at a complex radius \(M\) large enough to contain every rotated truncated real domain for this **fixed** strip, makes the difference of the boundary illumination forcings \(O_{B''}(N^{-s})\), with spatial derivatives by Cauchy's estimate on a larger ball. Thus the rotated trace difference has \(L^2\) norm \(o_{B''}(1)\) throughout the fixed strip. [Fixed-domain near-sphere calculation](analytic-near-sphere.md)

For \(n\ge3\), use the weight-\(\ell\) harmonic proportional to \((\omega_1+i\omega_2)^\ell\). Shifting the periodic contour by \(iB'\) or \(-iB'\) bounds its inner product with each real rotation of the trace by \(o(1)e^{-B'\ell}\). Averaging over real rotations gives

\[
 \|\Pi_\ell(\text{trace difference})\|_2
       \le \sqrt{\dim{\cal H}_\ell}\,o(1)e^{-B'\ell},
\]

because \({\cal H}_\ell\) is irreducible under \(SO(n)\), and the average of the rotated normalized rank-one projection is scalar of trace one. The degree dimension grows at most polynomially, including \(n=4\). For \(n=2\), the complex irreducible representations are the one-dimensional characters \(e^{ij\theta}\), and the degree-\(\ell\) space for \(\ell>0\) has the **two distinct** weights \(\pm\ell\). Shift the angular Fourier integral separately in the two directions to bound each coefficient by \(o(1)e^{-B'\ell}\). The degree-space bound has the harmless factor \(\sqrt2\), and \(\ell=0\) is covered by the original trace estimate. No averaging or irreducibility of a two-dimensional planar space is used.

With \(\eta=(n-2)/2\), continue the outgoing degree-\(\ell\) trace by multiplying it by

\[
 (R/r)^\eta H_{\ell+\eta}^{(1)}(r)/H_{\ell+\eta}^{(1)}(R).
\]

Uniform fixed-positive-argument large-order estimates on the real compact interval bound this multiplier by \(C_\delta(R/r)^{\ell+n-2}\); only geometrically significant is its degree factor \((R/r)^\ell\). Fixed radial derivatives cost polynomial factors in \(\ell\), by the three-term recurrence. Angular evaluation and derivatives also have polynomial cost. Thus \(B'>\log(R/\delta)\) gives the asserted normally convergent continuation and convergence with derivatives. Local real Helmholtz regularity makes the continued solution real analytic. Integer Hankel orders in even dimensions cause no problem on a positive real interval. Add the locally regular incoming field from (1). These arguments work for each fixed \(\delta>0\) along the same counterexample sequence, taking \(N\) sufficiently large after \(\delta\) is fixed.

Write \(\rho_{i,N}(\omega)=a_i+g_i(\omega)\). The divided field \(V_{i,N}=U_{i,N}/(r-\rho_{i,N}(\omega))\) satisfies

\[
 V_{i,N}(r,\omega)=\int_0^1 \partial_r U_{i,N}
     (\rho_{i,N}(\omega)+t(r-\rho_{i,N}(\omega)),\omega)\,dt .
\]

Consequently it converges uniformly on each compact annulus to \(\alpha_{i,N}V_{a_i}\), in the sense that their difference tends to zero. This uses exact vanishing on the **current** true wall, while regularity of other shapes and their eventual orientations is immaterial.

## 4. From the continuation estimate to equality with all rival components

For completeness, apply the geometric comparison without any compactness or uniform regularity assumption on the rival sequence. Choose a fixed room radius large enough that each isolated scatterer has scattered amplitude \(<1/(4m)\) outside it. By the real Green bounds of Section 2 the actual total field is nonzero outside the union of these rooms for large \(N\). First contact along paths from infinity confines every rival to that union. By using rooms of radius increased by one, leave an exterior collar. The per-room outgoing contributions of the rival and the true obstacle agree individually: represent rival outgoing fields by the distributions of their boundary sources grouped by room. A difference for one room equals the negative sum of all other differences outside the rooms, hence extends analytically through its room by that sum and remains outgoing. It is zero identically as an entire outgoing field. The local incoming illuminations are therefore also identical.

No rival can protrude beyond the union of the **current** true components. To prove this, in each fixed translated room exclude a thin spherical collar about \(r=a_i\) and an arbitrarily small open neighborhood of the compact polar residual \(S_{a_i}\). The remaining compact region outside the reference ball can be reached by finitely many path tubes in the nonzero exterior of the reference sphere, since the complement of the finitely many latitudes in a compact annulus is connected. The paths start outside the room and stay a positive distance from the reference sphere. For large \(N\) they stay in the actual true exterior and remain zero-free. First contact then excludes every point along them from the rival. Also the true component fills the part \(r<a_i\) away from the thin collar. Thus any component of the exterior discrepancy (true exterior outside the closure of the unbounded joint exterior) lies in one room, of which only these arbitrarily small-volume exceptional regions remain available. A nonempty component must support a nonzero Dirichlet eigenfunction at \(k^2\), given by some real part of the true field rotated by a constant phase, and Faber–Krahn gives a fixed positive minimum volume. Its zero-trace condition follows from the two walls and Rellich, with \(H^1_0\) membership by truncation. Choosing the regions smaller yields the claimed inclusion.

If a rival part meets the true boundary from inside, the exposed same-side contact theorem gives that entire connected true component by propagation; the rival fills it because its exterior is connected. [Contact proof](contact-audit.md). Otherwise the proper part has positive clearance from the current true wall for this index \(N\). It is eventually contained in every fixed open neighborhood \(O\) of \(S_{a_i}\). To see this, cover the compact possible locations outside \(O\) in a ball of radius slightly exceeding \(a_i\) by finitely many path tubes from outside that room avoiding \(S_{a_i}\). They can now cross the original and the actual true walls. On them \(|V_{i,N}|\) stays positive for large \(N\), by Section 3. Follow the actual continued field to the first possible rival contact: the two fields agree all the way to that point by continuation in the rival exterior along the path. A contact off the true wall would require \(V_{i,N}=0\); a contact on it was already excluded for this proper part.

On a subsequence of distinct rivals, fix one index at which there is a proper part. Its translated inhomogeneous \(H^1\) capacity tends to zero by the confinement just proved and the definition of polar capacity. With incoming local wave uniformly bounded in \(C^1\) on a fixed enclosing ball, its outgoing field tends to zero outside the room. One can see this directly from Section 2 of [the all-dimensional Bessel-capacity proof](capacity-all-dimensions.md): a capacitary cutoff equal to one on the rival part costs \(O(\sqrt{\mathrm{cap}})\) in \(H^1\); the incident boundary functional consequently has this norm, and the outgoing single-layer charge has the same bound in \(H^{-1}\). A fixed cutoff and the smooth exterior Green kernel bound its field on a fixed observation sphere. This is valid in dimension two: neither Newtonian capacity nor a homogeneous planar Sobolev estimate is needed. The empty part has zero outgoing contribution. The exactly equal outgoing field for the true room instead converges, modulo its phase, to the scattered field of the reference ball. This field is nonzero on every enclosing sphere by exterior uniqueness and the incompatibility of the incident plane wave with the soft wall. The contradiction proves the theorem.

**What worked.** The angular-fiber rigidity proof supplies the codimension-two interior zero set for even-dimensional balls, including isolated points for the disk. Complex rotation of the local illumination controls all inward-continuation estimates in an interacting array just as for a single isolated component. Each proper rival part would scatter negligibly and yet has the measured nonzero individual outgoing field.

**Where it stops.** The argument yields a common small wide-strip neighborhood of the chosen radii and a common lower bound on their separations. It does not transfer automatically from a uniqueness result for an arbitrarily selected individual shape outside this neighborhood, nor does it permit arbitrary \(C^2\) perturbations without angular control.
