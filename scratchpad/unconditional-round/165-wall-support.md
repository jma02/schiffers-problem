# A single plane identifies every planar sound-soft obstacle with enclosing radius at most 1.90/k

Fix the incident direction and positive wavenumber in advance. If the true obstacle is contained in a closed disk of radius \(19/(10k)\), its exact complex far field over the observation circle identifies it among all admissible planar sound-soft obstacles. The walls can be one-sided \(C^{1,\mathrm{Dini}}\), the exterior is connected, and the number of solid components and the dimensions of the rival are unrestricted. Together the [pressure and derivative certificate](165-wall-support.py) and [Dirichlet spectrum certificate](163-grid.py) prove the bound. The previous shifted circular enclosure reached \(1/k\). A [pressure-only rectangular comparison](164-rectangle.md) reaches \(1.36/k\).

## What an outermost wall point must do

Translate the reference disk to the origin, scale to \(k=1\), and rotate the incidence to \(e^{ix}\) with Cartesian coordinates \((x,y)\). For a normal \(v=(v_x,v_y)\), suppose its outer half-plane \(v\cdot X\ge b\) misses the true obstacle. A rival reaching this half-plane maximizes \(v\cdot X\) at a wall point \(p\) there. The open half-plane beyond its supporting line is common fluid connected to infinity. The native and rival pressures agree there by Rellich's lemma and continuation. In a small coordinate box around \(p\) the native field is analytic. The exterior side of the rival graph is connected and meets that open half-plane. Equality extends throughout the exterior side, so native pressure vanishes along the graph. In particular
\[
 U(p)=0,\qquad \partial_\tau U(p)=0,\qquad \tau=(v_y,-v_x).
\]
This uses only a tangent to the rival wall. We certify exclusion of this simultaneous zero over the *whole half-plane*. A simultaneous zero of the real and imaginary pressures elsewhere in the exterior is compatible with the test. [Earlier supporting-contact argument](145-contact-directions.md)

For all references in the radius-1.90 disk the following three upper supports and their reflections across the incident axis hold. Thus every rival is strictly inside the same polygon \(P\).
\[
  \tfrac12 x+|y|<5,\qquad -\tfrac14 x+|y|<3,\qquad
                  -\tfrac12 x+|y|<\tfrac{25}8 .
\]
All six comparisons have the true disk on their inner side. Reflected references and rivals remain in the same class under this fixed incident wave. The vertices are \((10,0),(8/3,\pm11/3),(-1/2,\pm23/8),(-25/4,0)\).

## One inequality for the pressure and its derivative

Write \(a=1.9\), \(H_n=J_n+iY_n\), and \(w_n=2\) for \(n\ge1\), \(w_0=1\). For a nonnegative multiplier \(\lambda\) with positive weights use
\[
 q_n=J_n(a)/(\lambda J_n(a)-Y_n(a)),\qquad T_0=\sum_{n\ge0}w_nq_n.
\]
The [boundary-energy proof](../quantitative-trace.md) applies because \(J_0(t)\ge1-t^2/4>0\) for \(0\le t\le1.9\), so the filled-disk Dirichlet energy is positive on functions with zero rim trace. The criterion for higher-order positivity and the tails at this radius are verified by [the rational trace computation](162-trace.py). The completed square is a *single* ball for all outgoing Fourier coefficients. Propagate any linear functional of those coefficients from that ball to the observation point before taking absolute values.

More explicitly, let \(p=e^{ix}\), \(\beta=\tau\cdot e_r\), \(\eta=\tau\cdot e_\theta\), and choose any complex \(l,z\). Put
\[
 R_n=lH_n(r)+z\beta H_n'(r),\qquad B_n=z\eta nH_n(r)/r .
\]
Completing the square in the trace inequality from Appendix B of the [short paper](../../finite_list_short.tex), followed by Cauchy–Schwarz, gives
\[
 \left|l U+z\partial_\tau U-M\right|\le V,\qquad
 M=(l+iz\tau_x)p-\frac{\lambda+i}{2}
 \sum_{n\ge0}w_nq_n i^n(R_n\cos(n\theta)-B_n\sin(n\theta)),
\]
\[
 V^2=\frac{1+\lambda^2}{4}T_0
             \sum_{n\ge0}w_nq_n(|R_n|^2+|B_n|^2).
\]
The incident Fourier coefficients are regular; the ball center in each outgoing coefficient is \(-i^{|m|}(\lambda+i)q_{|m|}/2\). Applying the functional to the paired modes \(m=\pm n\) makes the angular cross term cancel in the sum of squared moduli. No symmetry of the obstacle or physical scattered field enters. A single choice with \(|M|>V\) rules out a matching wall contact at that point. Good choices depend on the point and on the prescribed facet normal. A numerical search only selects the multiplier and two complex coefficients. The interval check verifies each choice throughout an entire closed polar box.

First use a strict native enclosure. For \(r<5/2\) all three half-planes are empty. On \(r\ge32\) the ordinary scalar trace bound gives \(|U-e^{ix}|<0.840\) throughout. On \(5/2\le r\le32\) start with 64 radial by 128 angular intervals covering the full circle, discarding boxes strictly inside the corresponding guard. For the rest propagate the midpoint Hankel bounds using \(|H_n'|\le |H_{n+1}|\) and \(|H_n''|\le|H_{n+2}|\). Both follow from the derivative recurrence and Nicholson's monotonicity in order; the magnitudes decrease with radius. The nine multipliers tested are \(2,2.5,3,4,5,6,8,12,20\). Only positive weight rows are used. The finite sum includes both signs through order 16. The [point evaluations](164-hankel.py) use integer interval power series for both Bessel quadratures. The trace tails bound the omitted sums for every larger order; a bound for each omitted functional, after dividing by \(|H_n(r)|(1+n/r)\), is \(|l|+2(|v_x|+|v_y|)|z|\). This factor enters once in the center tail and squared in the variance tail. Finite operations for verification use outward-rounded intervals. No zero test uses a floating-point eigenvector or selected multiplier without the subsequent interval inequality.

The last boxes passed after respectively 9, 6 and 5 subdivisions. For a native disk enclosure allowing contact apply the same estimates to the scaled reference \(tD\), \(t\uparrow1\). At a fixed exterior point the native field and first derivatives converge by dilation and continuity of the direct problem with respect to positive frequency. Each certified box has a fixed witness and strictly positive lower bound independent of \(t\). The far bound is also uniform, so the exclusion survives this limit. [Bessel derivative recurrences](https://dlmf.nist.gov/10.6) · [Nicholson integral](https://dlmf.nist.gov/10.9.E30)

## Why the polygon excludes a second candidate

If two different candidates lie strictly inside \(P\), some nonempty bounded open connected discrepancy region lies inside \(P\). On this region the real and imaginary parts of one native total field give independent Dirichlet eigenfunctions at one. One can take a component of one exterior outside the closure of the common unbounded exterior; regularity of its seams is unnecessary by truncation at small nonzero values. Independence follows from continuation to the traveling plane at infinity. The ground state is simple, so this discrepancy forces \(\lambda_3(P)\le1\).

To certify the opposite inequality, extend each test function in \(H^1_0(P)\) by zero and take its averages \(m_i\) on square cells of width \(h=1/8\). The Neumann Poincaré inequality on each square bounds the squared norm lost by averaging by \(h^2\|\nabla u\|_2^2/\pi^2\). Jensen's inequality applied to the translation by \(he_j\) gives \(\sum_{i,j}|m_{i+e_j}-m_i|^2\le\|\nabla u\|_2^2\). Thus a subspace with Rayleigh quotients at most one maps injectively, without exceeding quotient \(t=h^2/(1-h^2/9)\) for the integer matrix with diagonal four and entry minus one at grid neighbors. Here \(\pi^2>9\). The check includes all cells that can meet the polygon. It counts at most two eigenvalues of the matrix at or below \(t\) on 4,236 cells.

The verifier builds a dyadic triangular factorization at a slightly larger shift and computes its residual in integer arithmetic. The exact spectral norm bound by the maximum absolute row sum is smaller than the difference of shifts. The quadratic form at the desired threshold is therefore strictly positive on the nonnegative subspace of the dyadic factorization. Its diagonal has only two negative entries. This gives \(\lambda_3(P)>1\) for the continuum polygon and contradicts the necessary discrepancy.

The first command checks the half-planes and passes those same six sides to the spectral checker. The second runs the spectral part on its own. NumPy is the sole third-party package required for the full check. Independent floating-point tests of 5,760 linear functionals on four disks, including three off-center disks, gave a largest ratio \(|lU+z\partial_\tau U-M|/V\) of 0.865 rounded up. The spectral checker returned the correct counts 0, 1 and 3 on squares of sides 2, 5 and 8.

```sh
uv run --offline --no-project --python 3.11 --with numpy python -IB scratchpad/unconditional-round/165-wall-support.py
python3 -IB scratchpad/unconditional-round/163-grid.py
```

## Distance to the unrestricted problem

The support condition at a rival wall point is valid at every size. The one-sided enclosure and its spectral exclusion have been verified here through \(kR=1.90\). For any fixed bounded planar obstacle this covers every sufficiently long incident wavelength. Whether uniqueness holds at arbitrary prescribed wavelength remains open. For arbitrary large solids, every polygon enclosing the whole solid may already have three eigenvalues below the measurement frequency; the discrepancy itself can still be smaller. Nothing here excludes such a remaining pair.

There is also a physical obstruction to extending the same positive-energy estimate blindly across its first disk resonance. Use the actual unit sound-soft disk at \(k=1\), and let the cut-circle radius \(a\) decrease to \(j_{0,1}\) from above. The mean total pressure on that circle is \(J_0(a)-J_0(1)H_0(a)/H_0(1)\), with a nonzero limit. The filled disk solution with those measured boundary values has energy contribution \(2\pi aJ_0'(a)|U_0(a)|^2/J_0(a)\to+\infty\). Every higher mode stays regular there. The remaining sum is bounded by uniform angular smoothness of the measured trace and \(aJ_n'(a)/J_n(a)=O(n)\) uniformly for large orders on this interval. The physical energy stays finite on the varying bounded annulus. Consequently the physical-minus-filled energy becomes negative even for genuine one-plane data. There is no counterexample to uniqueness in this calculation. Going further at unrestricted size requires information about the actual discrepancy or control of the negative disk modes. [Related indefinite energy comparison for buried obstacles](../../Schiffer_Ansh/scratchpad/buried-soft-operator-guards.md)
