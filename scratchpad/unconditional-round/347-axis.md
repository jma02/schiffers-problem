# Counting all rivals from rotationally symmetric data

## A. Verdict

The [manuscript](../../finite-list/one_wave_axis.pdf) and its [LaTeX source](../../finite-list/one_wave_axis.tex) give a full mathematical argument conditional on the local analytic estimates and the finite-list theorem cited below. The argument has undergone internal adversarial review. The complete theorem has not been formalized or checked by an outside expert.

## B. Statement

Use a unit plane of direction \(d\), wavenumber \(k>0\), the full complex far field and the one-sided \(C^2\) sound-soft class in [Problem 1](../../problem_setup.pdf). For \(N\ge3\) let \(M_N^{\rm ax}(x)\) be the largest number of candidates inside a common open ball of radius \(R=x/k\) centered at zero, maximizing over far fields invariant under \(SO(N-1)\) fixing \(d\). Every rival is allowed irrespective of symmetry. We obtain

\[
  3\lceil\log_2 M_N^{\rm ax}(x)\rceil
      \le \#\{(\ell,p)\in\mathbb Z_{\ge0}\times\mathbb Z_{\ge1}:
                                  j_{\ell+(N-2)/2,p}<x\},
\]
\[
 \frac{\pi}{4\sqrt3(12.781)^2}
 \le \liminf_{x\to\infty}x^{-2}\log_2 M_N^{\rm ax}(x)
 \le \limsup_{x\to\infty}x^{-2}\log_2 M_N^{\rm ax}(x)
 \le 1/24 .
\]

In the examples the **whole** list fits inside the ball, with exactly two choices per cell independently. The list size for general data in that ball is therefore at least exponential in \(x^2\). The upper estimate here concerns invariant data only.

## C. Proof and dependencies

* Rotating a candidate produces a continuous orbit in the finite list. This orbit is a single point. The witness in the [splitting proof](../../finite_list_short.pdf), all its chambers and all three trial functions in each chamber are invariant. Count one angular function per harmonic degree by spherical separation. Comparison with the planar disk in [the packing argument](346-packing.md) gives the upper bound.
* Fix one planar closed cell of radius \(12.781\) at \(k=1\). Use the closed boundary's second harmonic to replace a vanishing source column. A higher harmonic breaks the spare circle. Transfer the two nonconstant wall equations to the meridian of a tube using the gauged kernel and logarithmic estimate in [the dimensional argument](../../counterexample/one_wave_dimensions.pdf). In the closed cell the trace is zero on the surrounding surface, so conservation of flux eliminates both real constants exactly. This stage chooses a threshold distance from the axis independent of the eventual number of cells.
* Now take any finite packing at this distance or farther. Drive each cell using a positive smooth weight on the normal derivative of the actual exterior plane solution for the closed cells. The remaining divided real equation has a simple phase derivative by flux and the nonzero weighted overlap. Its inverse can be arbitrarily large. All subsequent choices may depend on the whole configuration.
* At a fixed small drive, take a large derivative jump, then realize it to arbitrarily high accuracy including first control derivatives by a finite mesh of small tubes. At each stage refit the actual walls by an invertible derivative. The temporary sources are behind either wall. The final field solves precisely the original one-plane problem.
* Refit with small additional tubes inside a protected region to make exterior zeros discrete in the meridian and absent on the axis. The singular part at the axis has a nonremovable harmonic projection in a physical ball. The protective spectral exclusion uses only invariant modes. Finally translate a triangular lattice in a half-disk to obtain the growth rate.

## D. Checks

Independent checks treated the invariant spectral count, orbit measures and mesh transfer, preservation of the simple scalar equation under shifts of the orbit, and the placement of the quantifiers. A separate reconstruction starting from the desired uniform distance bound recovered the closed-first argument. Two further audits of the written manuscript focused on the touching-contour derivative, the rank at the axis, missing material, and the distinction between the response and its first variation. Both caught an imprecise rate for the small probe. The text now retains \(2\pi t/(1+2\pi t B(y,y))\) before estimating the remaining exponential error.

The numerical radius inherits the [two independent radial checks](../../verification/README.md) for the planar cell. Using a fixed cell from the analytic construction in Section 8 of the packing paper gives the same exponent without a numerical constant. No new machine-verified PDE claim is needed for the lift.

## E. Failed shortcuts

* Moving a solved planar array out to a radius depending on the entire array leaves its rate of growth uncontrolled.
* The ordinary second eigenvalue of a thick enough section revolved into a long tube can drop below the forcing frequency squared. The first meridian mode multiplied by low-degree transverse harmonics supplies explicit trial functions. Restriction to invariant modes is essential.
* The monopole response of a shrinking tube generally differs from its linearization by order \(t^2\). Differentiating an exponential remainder estimate for the entire nonlinear correction would give the wrong bound.
* Counting all angular modes gives an upper exponent of order \(x^N\). The smaller exponent here uses symmetry of the measured far field and the entire witness orbit.

## F–H. Significance and open points

The uniform closed-cell construction makes it possible to spend a bounded amount of meridian area per independent binary choice even in a deeply screened array. The radius \(12.781/k\) measures a cell in the meridian. The example also needs the offset from the axis. It does not give that same radius for a full ball in physical space. The gap between constants, unrestricted upper growth for general data in higher dimensions and upper bounds given a radius only for the true material remain separate problems. A useful expert check would be to reconstruct the gauge normalization and trace equation at the jump and then the finite mesh with its shape derivatives.
