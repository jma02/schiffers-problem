# One incident plane wave can leave exactly two choices

**For the shortest test of nonuniqueness, read the [six-page planar proof](../../one_wave_pair.pdf) or [its LaTeX source](../../one_wave_pair.tex).** This proves existence of two different obstacles. The separate exact-count argument rules out further rivals for selected examples.

**Only the true scatterer confined.** In the plane, for \(A=\max(1,kR)\), the hidden area times \(k^2\) plus the base-two logarithm of the full list is \(O(A^4)\). No radius bound is assumed on rivals. The [component and frequency ledger](349-component-covers.md) explains the improvement over the [earlier \(14/3\) estimate](348-native.md).

**Optimal planar growth exponent.** When counting every candidate fitting a common disk of radius \(R\), the largest possible \(\log_2 L\) has order \((kR)^2\). One can realize exactly \(2^q\) unrestricted choices in any packing of \(q\) disks of radius \(12.781/k\). The shared material has many components. A separate choice of radii gives the perimeter and enclosure tradeoff. [Proof and numerical scope](346-packing.md).

**Rotationally symmetric data.** In every dimension \(N\ge3\), the corresponding maximum in a common ball also has logarithm of order \((kR)^2\) when the pattern is invariant under rotations fixing the incident direction. Any rival then inherits the symmetry. The examples give a lower bound for general data in space. [Proof and checks](347-axis.md).

## A. Verdict

**Proposed counterexample with a complete mathematical argument in research drafts.** The drafts give distinct admissible sound-soft obstacles with identical complex far fields for one prescribed incident plane wave. They also give exact lists of unbounded length across patterns. The Neumann construction gives a separate nonuniqueness result. There has been substantial internal adversarial review and partial formal verification. The full proof has not been formalized or independently reviewed by an outside expert. No priority claim is intended.

The [illustrated notebook](../../counterexample/one_wave_walkthrough.pdf) has an [editable source](../../counterexample/one_wave_walkthrough.tex). An alternative derivation with a fixed reference pair is in Sections 1–4 and the Bessel appendix of the [longer construction](../../counterexample/one_wave_construction.pdf). The exact count, higher dimensions, computation and reflector estimates are independent further questions. The [previous ledger](341-review.md) predates the construction.

## B. Statement and quantifiers

Use the exact experiment of [Problem 1](../../problem_setup.pdf). A candidate is a nonempty bounded open subset \(D\) of \(\mathbb R^N\) with one-sided \(C^2\) boundary and connected exterior \(E_D=\mathbb R^N\setminus\overline D\). The material can have several components. The incident plane is \(P(x)=\exp(ikd\cdot x)\). The total field \(U=P+w\) solves \((\Delta+k^2)U=0\) in \(E_D\), with outgoing \(w\). The boundary condition is either \(U=0\) on every component or \(\partial_\nu U=0\) on every component. Measure the coefficient \(F(\hat x)\) of \(r^{-(N-1)/2}e^{ikr}\) in \(w(r\hat x)\) for **every** observation direction. Let \(\mathcal L(F)\) be the full list with that boundary condition, \(k\) and \(d\). No size bound, symmetry, bound on component count, or knowledge of common material is imposed on rivals.

**Dirichlet.** For each integer \(N\ge2\) there is a finite constant \(C_N\) such that for **every** \(k>0,\ d\in S^{N-1},\ q\in\mathbb N,\ q\ge1\), there exists \(F\) with
\[
 \mathcal L(F)=
 \left\{A\cup\bigcup_{i=1}^q D_i:
                 D_i\in\{K_i,W_i\}\right\},\qquad K_i\Subset W_i .
\]
All the named pieces are connected real-analytic domains. The closures of \(A,W_1,\ldots,W_q\) are disjoint, contained in one ball of radius \(C_Nq/k\). The \(2^q\) choices have \(q+1\) components apiece. The common solid \(A\) can be diffeomorphic to a ball and of arbitrarily small volume. In higher dimensions the changing components are tubular. The fields agree everywhere outside the largest choice. For a member \(T\) using \(s\) of the \(W_i\), let \(b(T)\) count the bounded connected components of \(\{x\in E_T:U_T(x)\ne0\}\). Then
\[
     b(T)=q-s,\qquad
     b\left(A\cup\bigcup_i K_i\right)=q=\log_2|\mathcal L(F)|.
\]
In particular \(q=1\) gives precisely two candidates, each with two pieces, and a least obstacle contained in every candidate. See [the one-reflector count, §6](../../counterexample/one_wave_two_components.pdf). The same count holds for regular closed solids with connected complement under the variational zero-trace condition of [the exact-count appendix](../../counterexample/one_wave_exact_count.pdf). General screens have to be distinguished from solids.

**Other Dirichlet examples.** In the plane a different construction achieves the exact count with arbitrarily small total perimeter of the least member and finitely many common disks. The infimum of \(kr\) for a disk enclosing the single changing outer component \(W\), with \(K\Subset W\) and all common pieces disjoint from \(\overline W\), is \(j_{1,1}\). It is never attained. This radius omits the distant common pieces. The small perimeter and the linear bound on the entire enclosure come from separate arguments.

**One fixed solid and many inputs.** In the plane any finite subset of \(0<|\xi|\le K_*\) can be the exact set of exceptional wave vectors of one fixed obstacle in that band. Each exceptional input can have its own prescribed number of independent binary choices. For the constructed obstacle the lists at distinct inputs have only that obstacle in common. See the [proof and its verification record](345-exceptions.md).

**Neumann.** For every \(N,k,d,q\) as above there is a pattern with at least \(2^q\) choices of the displayed form, allowing \(A\) to have several components. In the plane it can consist of congruent hard disks on a circle. In that case, for any \(\epsilon>0\), each \(K_i\) can fit in a disk of radius \(\epsilon/k\) and \(W_i\) in a concentric disk of radius \((j'_{1,1}+\epsilon)/k\). See the [Neumann proof](../../counterexample/one_wave_hard.pdf). We have no exact count from this argument.

The pattern and obstacles depend on the prescribed incidence. These are **one-wave** assertions. They do not give a fixed pair with equal data for two prescribed directions. The [finite-list theorem](../../finite_list_short.pdf) and the consequence for an adaptive second wave are consistent with all the examples.

## C. Proof and dependencies

### The six-page proof and the longer version

Both proofs solve for two moving walls, then use a real finite array to supply the local wave from a single plane at infinity. The shorter proof uses two simplifications.

* Take \(a>0\) small, \(\beta=-J_1(a)/Y_1(a)\), and take the larger root \(b(a)\) near \(j_{1,1}\). For each fixed \(n\), the ratio \(|H_{n+1}|/|H_{n-1}|\) diverges at \(a\downarrow0\) and has a finite limit at \(b(a)\). Analyticity on the open interval excludes all but countably many \(a\) across all orders. Choose one such good \(a\) first, then use the invertible limiting matrix as \(n\to\infty\). No uniform smallness in \(a\) is assumed. The longer proof uses Nicholson's formula for any reference pair, including \(\beta=0\).
* Write the local input as \(p=p_0+TC\), where \(p_0\) is the plane plus the isolated array response and \(T\) maps the outgoing coefficients to the correction returned by the array. At \(T=0\) the partial derivative in \(C\) is unchanged. The implicit function theorem therefore accounts for all interactions at once. The longer proof uses a contraction for this last step.

### A local pair of walls

At \(k=1\) put \(Z=J_1+\beta Y_1\). Split the field \(Z(r)e^{i\theta}\) into a regular input \(p_*=(1+i\beta)J_1(r)e^{i\theta}\) and outgoing correction \(w_*=-i\beta H_1^{(1)}(r)e^{i\theta}\). Use two successive zeros \(a<b\) of \(Z\) for Dirichlet. The reference field alone decays at infinity. The crucial result is openness in the entire space of local regular incident fields on a sufficiently large fixed disk.

Normalize the outgoing angular coefficients \(C_m\) on a circle \(h<a\) and take them absolutely summable. For \(u=p+w_C\), the equation \(\Re(u/z)=0\), \(z=re^{i\theta}\), gives two radial graphs by its nonzero radial derivative. Treat \(z,\zeta\) as independent continuations of \(z,\bar z\). At \(j=a,b\) write \(z\zeta=j^2(1+s)\), take \(j<\ell_j<j^2/h\), and give Laurent series the norm
\[
       \sum_m |f_m|\max(h^m,\ell_j^m).
\]
For \(r=j\sqrt{1+s}\) the critical outgoing factor is \((h/z)^n r^nH_n(r)/(h^nH_n(h))\). Its first factor has norm one, and the second is bounded on a fixed complex disk of scalar \(s\) uniformly in order. The other angular sign has the strictly smaller power \((hz/r^2)^n\). For the physical conjugate, signs exchange. The regular field is controlled by both \(\ell_j\) and \(j^2/h\) being strictly inside its reporting radius. Cauchy estimates in scalar \(s\) prove convergence after substituting \(s(z)\) in the same algebra. This is the missing convergence issue in a purely formal series argument.

Solve the first real equation on each continued graph and impose vanishing negative Laurent coefficients of the continued \(\Im(u/z)\) at radius \(h\). At the base the second quadrature is identically zero, so its graph displacement term vanishes. The derivative pairs \(C_{1-n}\) with \(\overline{C_{1+n}}\). Its two rows, apart from \(1/(2i)\), tend to \((1/h,-h/j^2)\). They are independent for each finite \(n\) by the strict order comparison from Nicholson's formula. The inverse on the two copies of \(\ell^1\) is bounded. Fix one real order-one coordinate and use the other to set the inner real constant to zero. The implicit function theorem gives the correction.

On the physical curves the continued quantities are real by uniqueness of the small scalar graph root. A negative-free Laurent series extends inside. The maximum principle and holomorphy therefore make the remaining quadrature a real constant on each curve. On the outer curve \(u=icz\). The imaginary part of Green's identity on the shell gives
\[
                 c\Re\int_{\partial W}\bar z\,\partial_\nu u=0 .
\]
The multiplier equals \(2\pi b^2 Z'(b)\ne0\) at the base. Both walls thus have zero pressure **exactly**. See [construction, §2](../../counterexample/one_wave_construction.tex).

### Putting the prescribed plane at infinity

There are three proofs of the illumination step. Only one is needed. Write \(\mathcal B_A f\) for the outgoing response of the fixed common scatterers to the input \(f\) on their collars. We require \(P+\mathcal B_A P\) as close as desired to a local Herglotz target on a disk, and arbitrarily small return there from every outgoing \(v\) bounded by \(r^{-1/2}\) away from the disk.

1. [Construction, §3](../../counterexample/one_wave_construction.pdf) divides the target among finitely many distant rings. A sound-soft disk with radius exponentially small in the square root of distance has scattering strength comparable to inverse square root of distance. A bounded radial adjustment sets its phase. Later rings approximate their assigned fields on all earlier fixed disks. An exponential weight in the ring index bounds the full interaction inverse. A separate estimate controls its action on the plane.
2. [One ring](../../counterexample/one_wave_ring.pdf) instead uses a subset of a regular polygon and congruent disks. With \(n\) vertices at radius \(n\), the leading propagation is a cyclic convolution in rotated local coordinates. The discrete Fourier multipliers are \(O(n^{1/3})\), uniformly over all frequencies. A strength \(O(n^{-1/2})\) therefore gives \(O(n^{-1/6})\) interaction in the root mean square of local uniform norms. Integrating the estimates over enlarged receiving disks is needed to move the supremum inside the sum. Deleting vertices is a contraction before applying the convolution. A real modulation specifies the target and deterministic Hilbert-space rounding chooses the subset. This proof also works for hard disks. Several incident directions can be given independent approximate local targets, using two rings if antipodal directions occur.
3. [One reflector](../../counterexample/one_wave_reflector.pdf) uses the first variation of a long, shallow ripple on a Dirichlet line. An open arc of directions suffices by an annihilator argument. The phase of the ripple cancels the propagation phase. A strip estimate bounds the higher corrections. First truncate to a finite screen, then thicken and smooth it while keeping strict error margins. This route supplies a single common solid.

Fix one finite array or reflector with the strict bounds. For a single target solve
\[
                  p=P+\mathcal B_A P+\mathcal B_A w(p)
\]
on the reporting disk. The return bound times the local Lipschitz bound is less than \(1/2\). For several widely separated sites, include all the other outgoing fields as incoming terms. Separation and the return bound still give a contraction. At the fixed point the field \(P+\sum_i w_i+\mathcal B_A(P+\sum_i w_i)\) satisfies the actual boundary condition on the array and both possible walls at every site. All terms except the prescribed plane are outgoing. The auxiliary source circles are inside both alternatives. Exterior uniqueness identifies this single field for each choice. No limit of obstacles is used to assert equality.

### Counting every rival

The [planar counting proof](../../counterexample/one_wave_exact_count.pdf) first chooses a small positive \(\beta\), so the first radius is small and the second tends to \(j_{1,1}\). There are no zeros between the two reference circles. The simple radial crossings give the same conclusion near the perturbed walls. A high angular perturbation breaks any further zero circles in the reporting disks. Outside those disks auxiliary small scatterers vary both real components of the field, including the feedback through the moving walls. Transversality, collar estimates and decay at infinity leave the nonzero set outside the greatest choice connected and dense. For a single common reflector the [alternative argument](../../counterexample/one_wave_two_components.pdf) obtains the variations from a temporary auxiliary corner and then smooths it. Its thin slab cannot contain a separate Dirichlet chamber.

Let a rival have the same pattern. Rellich and unique continuation give equality on the unbounded common fluid. Its relative boundary in reference fluid consists of zeros. The connected nonzero region outside the largest choice is accessible from infinity, so no open rival material lies there. Each zero-free gap is either entirely accessible or entirely missed. If missed, its outer boundary is covered by rival material, since a hole would give access. Connectedness of the rival exterior forces the whole filling. Any remaining missing material is inside a small core or a common component. It would support a nonzero Dirichlet eigenfunction at \(k^2\) by restriction of the rival's field, impossible in a slab of width less than \(\pi/k\). The same classification for regular closed variational rivals uses the localized Sobolev indicator argument in the counting appendix.

### Higher dimension, size, and the Neumann change

The [meridian kernel proof](../../counterexample/one_wave_dimensions.pdf) conjugates the rotationally invariant field by \((\rho/T)^{(N-2)/2}\), moves the configuration far from the axis, and controls the outgoing orbit-integrated kernel including its logarithmic term on the auxiliary circle. Invertibility of the full coupled planar derivative persists at a large finite radius. The proof of exact count does not impose symmetry on rivals.

For the [linear enclosure with a single reflector, §6](../../counterexample/one_wave_two_components.pdf) the direct and image kernels differ by \(O(s^{-3/2})\) at horizontal separation \(s\). This is summable on the row. With screen radius \(S=5qD\), the edge correction per source-to-receiver block is \(O(S^{-3/2})\), by the product of two approximation errors in the screen energy. The incident plane costs \(O(S^{-1/4})\) per receiver. Thus one large spacing \(D\) suffices for every \(q\), in the maximum product norm. The earlier [disk-array size argument](../../counterexample/one_wave_linear_size.pdf) cancels propagation along the row using separate disks.

For [hard walls](../../counterexample/one_wave_hard.pdf) choose \(\beta<0\) small and take zeros of \(Z'\). Remove the mean period of the current form before taking a primitive. At zero period a level is a streamline. Imposing \(\Im(\overline{u_r}u_\theta)=0\) there forces the normal derivative to vanish because the tangential current is nonzero. First derivatives cost one weight \(1+|m|\) in the outgoing coefficients. No derivative of the solved graph enters this formulation. The two levels fix both real constant equations. A phase comparison proves invertibility for orders \(n\ge3\), while \(n=1,2\) are checked separately. The hard disk angular factor \(1+2d\cdot\omega\) has two avoidable zero directions. In the rotational lift use the physical derivative in the gauged coordinates, \(\partial_\xi-\gamma\partial_\xi\rho/\rho\). Omitting this correction changes the boundary condition.

## D. Verification record

A separate reading of the six-page proof reconstructed the graph projection, normalized matrix, flux constraint and exact array map. A translation of \(J_1(r)e^{i\theta}\) translates both zero circles with no outgoing correction. A perturbation by \(\epsilon J_0\) instead gives a nonzero first-order correction in orders zero and two. In a numerical first-order check, halving \(\epsilon\) from 0.01 to 0.005 reduced each wall defect by about four. These controls test signs and indexing. The proof uses no numerical threshold.

The last part of [OneWaveModes](../../verification/lean/OneWaveModes.lean) checks the countable exceptional set, simultaneous radius choice and bounded inverse under analyticity, asymptotic and nonvanishing inputs. [OneWaveReturn](../../verification/lean/OneWaveReturn.lean) checks the change to \(p_0+TC\) and existence for a single actual array under strict differentiability, partial surjectivity and closure of the attainable parameter pairs. Establishing those hypotheses for the concrete Helmholtz maps is still a mathematical argument.

| Question assigned separately | What was checked | Limit of the check |
|---|---|---|
| Could continuing to \(h\) lose a derivative or an exponential factor? | Independent derivations of both angular signs, conjugation, physical graph identification, scalar gauge, limiting determinant and log-integral ratio. Fresh checks included \(n=1\) and the closed annulus. | The complete functional-analytic proof is in prose. |
| Are the far disks delivering a different source? | The ring phase, small-disk constants, interactions in both directions, uniform return and exact boundary cancellation were reconstructed independently. A separate reconstruction obtained the one- and two-ring cancellation, including opposite incidences. | Illumination is approximate. For several inputs the wall equations in [the extension](345-exceptions.md) close at different sites. |
| Could an extra rival hide behind the outer surface? | Independent checks of paths, relative boundaries, the variational indicator, gap filling, zero capacity and slab inequalities. | These use Dirichlet traces. The Neumann count remains a lower bound. |
| Does the dimensional passage preserve the equations? | Separate checks of the chord endpoints including \(N=3\), logarithmic coefficients, the critical trace, axis regularity, the coupled inverse and the corrected physical hard derivative. | No uniformity as \(N\to\infty\) is used. |
| Can an infinite plane be replaced by one bounded object? | The flat-screen limit was independently reconstructed with energy estimates. Separate audits checked the thin limit, angular product independence at the temporary corner, the large row, and the exact count after analytic smoothing. | The enclosure constant is existential. |
| Is the proposed Neumann solution real and physical? | A second derivation using direct displacement gave the same projected two-by-two rows as the stream function method. The hard disk expansion and all three ranges \(n=1,2,\ge3\) were checked independently. A fresh reviewer followed the written proof and finite-radius transfer. | The same obstacles for two prescribed incident directions have not been constructed. |

The [Lean replay and interval-check guide](../../verification/README.md) records versions, actual theorem names via the script, inputs and coverage. The Lean modules compiled on Lean 4.24.0 with only the usual logical axioms in the audited declarations. They cover selected estimates and implications, not the full PDE or the complete existence assertion.

Three numerical experiments must be kept separate.

* A [367-disk illustration](../../numerics/README.md) gave maximum sampled gaps about \(3.55\cdot10^{-15}\) and \(1.28\cdot10^{-14}\) with two solvers. Holding the circles fixed gave approximately \(3.92\cdot10^{-4}\) and \(3.93\cdot10^{-4}\). This is floating-point evidence only.
* The [500-disk interval check](../../counterexample/one_wave_certificate.pdf) in \(kR=52\) bounded its two output norms by \(1.3\cdot10^{-10}\) and \(3.2\cdot10^{-10}\).
* The separate [1,790-disk check](../../counterexample/one_wave_certificate.pdf) in \(kR=40\) gave \(4.9\cdot10^{-9}\) and \(3.2\cdot10^{-11}\). Both product balls had radius \(10^{-8}\). Both files passed a complete replay. The checker rejected coincident centers and a deliberately corrupted coefficient. A separate reviewer repeated the smaller check. The input centers are fixed. Existence of adjusted radii and two walls also uses the analytic infinite-tail estimates and fixed point argument in the paper.

## E. Rejected inferences and controls

* The [earlier perturbation calculation](../../Schiffer_Ansh/scratchpad/bifurcation.md) motivates the local approach. Solvability to every finite order alone would not justify convergence. An inverse that works on strictly smaller annuli at each iteration would not close the proposed Banach-space argument.
* A pair of Bessel zero circles gives the wrong field at infinity. In fact any two unchanged concentric circular Dirichlet walls bounding a full annular gap force a finite angular expansion there, since order \(m\) costs at least \(m^2/b^2\) at outer radius \(b\). That finite Bessel sum continues throughout the punctured plane and decays. It cannot be a physical total field in a connected exterior. The varying walls are genuine deformations.
* A hypothetical continuation regular through the hidden source cannot replace the outgoing field. The [two-circle continuation obstruction](../continuing-two-dipole-zero-circles.md) must be read with its assumptions on regularity and the physically prescribed incoming wave.
* Adding common disks to an existing ambiguity can destroy it. All incident fields, including waves from the newly added disks, must enter the solved equations. The local walls are recomputed.
* A bare uniform \(L^2\) bound for the planar screen multiplier fails at grazing. The proof uses the energy weight \(|1-|\xi|^2|^{-1/2}\) with a factor of order \(S^{1/4}\) for densities supported at size \(S\).
* An auxiliary corner, a zero-thickness reflector, a singularity in the physical fluid, approximate far-field coincidence and a regular Herglotz wave alone each fail at least one hypothesis of the experiment. The physical examples are chosen after smoothing, at finite sizes and with an exterior incident plane.
* A small extra bridge does not automatically give connected examples. Keeping a common exposed patch runs into contact propagation. Even when every old wall moves there is a [planar spectral obstruction](344-bridge.md) for bridges through the first angular doublet. A trapped common fluid pocket must be counted along with any additional material discrepancy.

## F. Consequences within this project

The finite-list chamber inequality is attained for arbitrarily large list lengths. At fixed wavelength a radius of order \(\sqrt{\log L}\) suffices in the packing examples with many common pieces. For one common piece the available construction uses a radius of order \(\log L\). Small total planar perimeter alone also gives no such bound. The one-ring estimate gives a separate result on local control of several incident fields, with exact multiple scattering included. The Neumann streamline method avoids differentiating the solved wall. These are mathematical consequences and proof devices. Their priority relative to the literature is unassessed here.

## G. What remains uncertain

The central claim should receive independent specialist review. Start with pages 3–4 and 6 of the [minimal proof](../../one_wave_pair.pdf). The longer version gives more detail on [the graph substitution and negative-mode matrix](../../counterexample/one_wave_construction.tex) against the actual real trace, followed by the array resolvent and order of parameter choices. A mistake in the subsequent counting, dimensional, reflector or arithmetic work would have to be assessed at that level. None of those results is an input to the initial planar disproof. The exact list with one reflector has more dependencies, especially the corner variation and the uniform finite-screen estimate. The stated constant \(C_N\) is not computed. The explicit layouts give at least two choices, not a certificate that there are no further ones.

## H. Next discriminating questions

1. For the adviser meeting, check the one-site, one-wave planar proof first. In the longer version its reference parameter can be \(\beta=0\) if small inner size is unimportant. Keep the two estimates for the array separate. The required input is approximate and the required return norm must be small on a whole ball.
2. To attack connected material, one needs a mechanism compatible with the area obstruction in the plane. A crossing pair may enclose appreciable additional common fluid. Simple thinning of an attached bridge with no such change cannot work for the small-core examples.
3. Multiple incident directions require simultaneous exact wall equations and enough independent real modes in the same discrepancy. Local approximation of each incident field alone does not address that rank condition.
4. For Neumann exact counts, the unresolved possibility of a deeply buried component is particularly important. Arbitrarily thin necks can defeat diameter-only Neumann eigenvalue arguments. Any extra exclusion needs a continuation or spectral argument applicable to the actual measured column.
