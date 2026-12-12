# Exponentially many candidates in the area of a disk

## A. Verdict

**Complete argument in a research draft, awaiting expert review.** See the [packing manuscript](../../finite-list/one_wave_packing.pdf), [editable LaTeX](../../finite-list/one_wave_packing.tex) and [walkthrough, page 12](../../counterexample/one_wave_walkthrough.pdf). The exact numerical cell radius uses two independent interval checks. The growth exponent can also be obtained without them. The nonlinear existence proof and the classification of all rivals have not been formalized.

## B. Quantifiers

Fix a real unit incident direction and \(k>0\). Use the sound-soft class and the full complex far field in [Problem 1](../../problem_setup.pdf), with connected exterior and one-sided \(C^2\) walls. In the plane let \(M(x)\) be the largest number of matching solids **each** compactly contained in the same specified disk of radius \(R=x/k\). The construction and the localized [finite-list upper bound](../../finite_list_short.pdf) give

\[
  0.00555\ldots=\frac{\pi}{2\sqrt3(12.781)^2}
 \le\liminf_{x\to\infty}\frac{\log_2 M(x)}{x^2}
 \le\limsup_{x\to\infty}\frac{\log_2 M(x)}{x^2}
 \le\frac1{12}.
\]

For any finite packing of \(q\) disks of radius \(12.781/k\), the examples have unrestricted list exactly \(2^q\), all fitting in those cells. A single cell gives exactly two obstacles inside some ball with \(kR<12.781\). All their components are strictly convex analytic domains. All common components together can have arbitrarily small perimeter. With different radii, the least member can have \(kP\le q\eta\) and the whole list fits in \(kR\le C\sqrt q/\eta\), for any \(0<\eta\le1\).

These statements permit the number of material components to grow. The [one-reflector result](../../counterexample/one_wave_two_components.pdf) has a less efficient enclosure and needs only one common component. The earlier [native size bound](238-lobe-list.md) allows every rival an arbitrary size even in the upper estimate. Its larger exponent is a distinct issue.

## C. Proof in stages

- Each cell contains a nearly closed circular chamber. In the closed limit take the angular field \(Z(r)e^{i\theta}\), with \(Z=J_1(a)Y_1-Y_1(a)J_1\) zero at four successive radii \(a,b,c,L\). The first two give the chosen walls. The last is a temporary external boundary. Use \(h<a\) and \(b^2/h<T<L\) to continue both imaginary quadratures to the same inner circle as in [the local proof](343-one-wave.md). The free sources are outgoing and will be hidden inside either wall.
- An interior boundary condition at \(L\) replaces the old Hankel columns by \(X_m(r)=J_m(L)Y_m(r)-Y_m(L)J_m(r)\), up to scalars. The \(m=-1\) column at angular difference two vanishes at both walls. Freeze both \(m=\pm1\) coefficients and use two real second harmonics of the large boundary. They give the replacement column \(J_1(r)/J_1(L)-J_3(r)/J_3(L)\). The two-column matrices are invertible, including at high order.
- Shape the first-order trace on each enclosing curve as \(\varepsilon e^{-i\alpha_i}w_i g_i\), using a real positive weight on the actual exterior normal derivative of the configuration of closed chambers. Cauchy uniqueness supplies a nonzero weighted first harmonic. Divide the remaining inner scalar by \(\varepsilon\) and solve it for \(\alpha_i\). The other scalar follows by flux. A high harmonic in the large boundary destroys the extra zero circle at \(c\) even accounting for the refit. All margins can depend on the particular finite configuration.
- Use a jump of normal derivative \(U/(\delta w_i)\) with continuous trace. The trace equation is uniformly coercive in the squared norm \(\|v\|_2^2+\delta\|v\|_{H^{1/2}}^2\). Its solution on the smooth inputs gives convergence of the regular interior fields and their first control derivatives as \(\delta\downarrow0\), after fixing \(\varepsilon>0\). The residual inverse persists.
- At fixed finite jump, approximate each surface by \(n\) tiny soft disks. The mesh approximates the single-layer equation on the parameter circles in operator norm, with error \(O((\log n)/n)\) including control derivatives. Each disk's mean charge is its mesh weight times an unknown value. Its radius is exponentially small so that the constant self-interaction gives precisely that value. The mean-zero self-interaction is an isomorphism from mean-zero \(L^2\) to mean-zero \(H^1\). Exponentially small errors dominate the polynomial costs of mesh spacing. Solve the nonlinear equations again at finite \(n\). The field outside the chosen walls now solves the original scattering problem.
- Add a finite set of still smaller disks inside a protected patch. Recompute the walls and array. The direct disk derivative has a logarithmic singularity in the trial center. All refitting terms depend on loads on separated sets. Analytic continuation and Sard's theorem make the remaining exterior zeros simple. Discrete zeros and the spectral guard argument give the exact count, including for nonnested rivals.
- The tree proof in the short manuscript selects chambers in exterior growth regions or inside a leaf's material. Every one of these chambers stays in the common enclosing disk. Three independent modes per chamber and an elementary square decomposition give the upper estimate. Translate the triangular lattice for the lower estimate.

## D. Checks

Independent audits focused on the vanishing mode, the scalar equation at zero forcing, shape derivatives of the strong interface, the single-layer normalization and angular high modes at the finite disks, the compact observation set, and arbitrary competing solids. An independent reconstruction with the radial data and previous wall method supplied the same high-harmonic and flux controls. A second approach with logarithmic capacitary cutoffs recovered the same transmission law in the weak limit. The proof uses the layer approach for differentiation.

Both the [pure integer checker](../../verification/one_wave/cell_rational.py) and the [Arb calculation](../../verification/one_wave/cell.py) passed. The first attempted \(h=3.27487\) failed the continuation test. With \(h=3.27489\), \(a=3.2749\) and \(T=12.78090\), the strict margins exceed \(1.69\cdot10^{-5}\) and \(2.86\cdot10^{-5}\). The lower and upper finite rows have nonzero determinants at orders 1 through 13. The original column in order two and a smaller source radius are rejected by the saved negative controls. [Replay instructions](../../verification/README.md). Twelve Lean modules checking selected parts of the related arguments were replayed. None verifies the full transmission or scattering construction.

For the computation-free variant, a separate reconstruction checked the expansions for all fixed orders with the three radii moved out along successive phases, including the first noncancelling terms of order \(a^{-3}\) and \(a^{-2}\). This proves nonidentity of the two determinant types. The radial Wronskian eliminates the tail uniformly on compact parameter intervals. A second audit checked the polygon-area and convexity argument for unequal cells.

## E. What failed

The unmodified radial system loses a full complex column. Constant weights need not excite the intended angular coefficient for an arbitrary collection of chambers. No uniform inverse is claimed when the exterior forcing tends to zero. Smallness of \(\delta(\Lambda_{\rm in}-\Lambda_{\rm out})\) as a bounded operator on \(L^2\) would be false. A weak limit of disk solutions would not by itself permit the inverse argument for the wall equations. Even at a single cell, the small-diameter strip test fails for the chosen core, so both phases and the second eigenvalue are needed. The text makes the sign of the outer Dirichlet-to-Neumann form explicit.

## F–H. Further implications and limits

Within this family of disjoint circular reporting disks the sharp limiting cost for \(k^2 RP/q^{3/2}\) is \(2\pi j_{1,1}^2\sqrt{2\sqrt3/\pi}\) as \(q\to\infty\). It follows by clipping the power diagram to a polygon and comparing with equal-size triangular packings as the core radius tends to zero. It imposes no universal cost on unrelated constructions.

The example places exact ambiguity between the common-ball disk test at the first dipole and the cell bound above. The optimal radius, the optimal growth coefficient, the general upper estimate when only the true solid fits in the disk, and the connected-material question remain unresolved. The [one-wave ledger](343-one-wave.md) and [exceptional input theorem](345-exceptions.md) distinguish these questions from the two-direction experiment.
