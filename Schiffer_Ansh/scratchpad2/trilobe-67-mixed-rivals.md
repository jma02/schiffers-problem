# Zero-free exterior at \(k=6.7\) and competitors with unknown wall conditions

Let the true obstacle be the planar sound-soft Jordan solid with radius \(\rho_0(\theta)=1+0.12\cos3\theta\). For **each single prescribed incident direction** at \(k_0=6.7\), its complex total pressure has no zeros anywhere in its exterior. Consequently **every** obstacle with the same far field and arbitrary componentwise sound-soft or sound-hard wall conditions is contained in the true solid. The earlier [all-soft theorem](trilobe-full-uniqueness.md) gives equality when the rival is soft.

There is also an explicit all-rival shape result with unknown labels. Let \(\rho\) be any positive, periodic \(C^2\) radial graph satisfying

\[
 \max_{0\le j\le 2}\left\|\partial_\theta^j
 \big[(k/k_0)\rho-\rho_0\big]\right\|_\infty\le 10^{-10}.
\]

If this true soft wall has even one germ that fails to be real analytic, its one prescribed plane wave identifies the solid **and its wall condition**, among every admissible planar rival with arbitrarily many disjoint soft or hard components. Without the germ hypothesis, the same condition gives containment of every mixed rival. The containment theorem uses the [real phase and current in the measured exterior](anchored-wall-width-and-signed-pockets.md), which also handles contacts between two candidate walls.

## The exterior calculation

Write \(h=r-\rho_0(\theta)\). The [inner-cube proof and reproduction steps](trilobe-67-zero-free-inner-field.md) give \( |U|>0.00046h\) throughout \(0<h\le1.5\). Since \(\min\rho_0+1.5=2.38\), this includes the first radius of the following independent outer computation.

From the directory containing the frozen coefficients and the original [ring routines](trilobe-exterior-rings.py), run `python trilobe-67-whole-outer.py` with NumPy and python-flint. The [outer checker](trilobe-67-whole-outer.py) and [saved numerical output](trilobe-67-whole-outer.log) cover all radii \(r\ge19/8\). The certified minimum of \(|U|\) exceeds \(0.02188\) on \([19/8,7]\) and \(0.05007\) on \([7,33]\). The [monotone outgoing cap](trilobe-exterior-rings-67.log) is less than one from \(r=32.2\) to infinity.

For the first region, subdivide the radial interval into 296 pieces and use 896 angular and 180 incident-angle subdivisions on the physical full observation circle and symmetry-reduced incident sextant. In each closed three-dimensional prism select one of \(\Re U,-\Re U,\Im U,-\Im U\) whose eight corner values exceed all interpolation and native errors. For the second region, take 416 radial pieces and a \(288\times72\) angular grid. Bound the convex norm of the scattered trial by its largest corner magnitude plus all interpolation and native errors. Angular interpolation comes first, separately on each radial face. For interpolation between these faces, with Hankel radial normalization coefficients \(a_{nm}\), a valid uniform bound for the radial second derivative of the scattered trial is

\[
 {k^2\over4}\sum_{n,m}|a_{nm}|\bigl(
  |H^{(1)}_{|n-2|}(kr_*)| + 2|H^{(1)}_n(kr_*)|+
  |H^{(1)}_{n+2}(kr_*)|\bigr).
\]

Both sine and cosine coefficient tables enter the sum. Here \(r_*\) is the initial radius of the region. This follows from the two order recurrences and monotonicity of each Hankel modulus on the positive axis. Add \(k^2\) for the incident wave in the first region. Ordinary linear interpolation costs the second-derivative bound times \(\Delta r^2/8\). Taking the larger endpoint angular interpolation error pays for both faces. No mixed derivatives enter. This outer estimate has an independent audit of its interpolation, outgoing normalization, radial and angular bounds.

## Moving the wall and the frequency

Scale the geometry to \(k_0\), and put \(\epsilon=10^{-10}\) for the normalized wall perturbation. Compare the physical base and new fields at the same polar angle and the same wall height \(0<h\le1.5\), using the frozen trial \(T\). Its divided value \([T(\rho+h)-T(\rho)]/h\) changes by at most \(8515\epsilon\) by averaging its radial derivative. The uniform bound on the second radial derivative holds for all \(r\ge.87\) by Hankel monotonicity. The [shape-radius calculation](trilobe-67-explicit-shape-band.md) bounds the additional divided comparison expense inside the first reporting circle by \(10^{-5}\) and the added absolute native error beyond it by \(4.64\times10^{-7}\). These estimates apply to all physical angles of the new wall. Symmetry is used solely to bound the reference pressure.

In the original collar \(r\le1.45\) the measured wall residual gives native divided comparison error less than \(5.59\times10^{-8}\). Beyond that circle one can even use the earlier conservative native absolute error \(2\times10^{-5}\) and wall residual less than \(10^{-11}\). There \(h>0.3299\) for either wall, so each of the two native-to-trial divided comparisons, including the perturbation and the moved wall residual, costs less than \(7\times10^{-5}\). This is also an upper bound on the respective collar comparisons. Together with \(8515\epsilon\) these losses fit strictly inside the base margin \(0.00046\). For \(r\ge19/8\) compare the same frozen trial at the identical physical point. The reference and perturbed native budgets of at most \(2\times10^{-5}+4.64\times10^{-7}\) each fit inside the smallest outer margin. The two regions still overlap by at least \(.005-\epsilon\). This proves the perturbed zero-free exterior and its mixed-label consequences.

For a concrete nonsymmetric example at \(k=6.7\), take a positive \(C^\infty\) bump \(g\) supported on the closed interval \([\pi/12,\pi/10]\), strictly positive in its interior and flat at its endpoints. For instance use \(\exp[-1/((\theta-\pi/12)(\pi/10-\theta))]\) on the open interval and zero elsewhere, extended periodically. Add \(10^{-11}g/\|g\|_{C^2}\) to \(\rho_0\). The curvature is still negative at \(\theta=\pi/3\), the two endpoints give the required nonanalytic germs, and the three lobes at angles \(0,2\pi/3,4\pi/3\) still uniquely determine the smallest enclosing circle. Any Euclidean symmetry would fix this circle's center and permute the three lobes. The chosen bump interval is preserved by no nonidentity element of that permutation group. The mixed-label uniqueness theorem applies to this fixed nonconvex wall for every prescribed direction separately.

**What worked.** Resolving the small inner pressure minimum with angle-dependent Cartesian projections made a global phase lift available. The earlier ring-and-path enclosure alone did not provide that lift. A strictly buried competitor carrying a hard wall remains possible under these tests for the exact analytic reference. Its nonanalytic neighbors have a boundary germ which every contained competitor must meet.
