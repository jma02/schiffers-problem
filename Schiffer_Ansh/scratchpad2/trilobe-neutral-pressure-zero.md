# An isolated, uncharged zero in the exterior of an identifiable obstacle

Take a unit-amplitude plane wave \(e^{8ix_1}\) and a sound-soft wall with polar radius

\[
                      \rho(\theta)=1+t\cos(3\theta),\qquad 0\le t\le 3/25.
\]

At some \(0<t_*<3/25\) the actual total pressure has at least one isolated exterior zero and **every isolated exterior zero has degree zero**. At that parameter the complete column confines every componentwise sound-soft/sound-hard competitor to the true obstacle. A sufficiently small fixed smooth nonanalytic wall bump gives a family with the same conclusion at its own first transition; its marked member with neutral zeros is uniquely determined, including its label, against all admissible mixed competitors. Rotating and scaling the family works at any prescribed positive frequency and any prescribed incident direction. Neither the transition parameter nor the exact number of transition zeros is specified.

## The three physical checks

At \(t=0\) the exact disk pressure is zero-free in its whole exterior and its conormal has a strictly positive lower bound. At \(t=3/25\) a loop entirely within the physical exterior has pressure winding \(-1\), while its mirror image has winding \(+1\). An additional issue is the two-dimensional parameter cylinder of conormals: a zero could enter through the wall, in which case the first-transition argument alone would not yield a fluid zero. The uniform certificate below gives

\[
                   |\partial_r U_t(\rho(\theta),\theta)|>0.0187
                   \quad\text{for every }(t,\theta).
\]

Here \(\partial_r\) is taken at fixed angle in physical Cartesian space. Its value equals \((e_r\cdot\nu)\partial_\nu U_t\) on the true soft wall. [Disk](disk-eight-zero-free-exterior.md) · [Endpoint winding check](trilobe-endpoint-winding.py) · [Full parameter-cylinder check](trilobe-neutral-birth-check.py)

The scattering fields vary continuously under this smooth compact shape family, up to first derivatives in a transported collar, and the outgoing fields decay uniformly at infinity. The uniform conormal bound thus gives a zero-free disjoint-from-wall collar on the fluid side, and one fixed large circle encloses all the zeros for the entire family. Let \(t_*\) be the infimum of the parameters at which an isolated nonzero-degree zero exists. Nonzero boundary degree on a small disk persists under parameter variation. If the zeros inside this disk cease to be discrete, a compact component of the interior analytic joint arc graph encloses a bounded face: scalar analytic nodal branches continue through crossings and have even valence; no arc reaches the zero-free disk boundary. Its stream is constant on the graph, so that face has a strict stream extremum and hence a definite charged pressure zero. This shows that the parameter condition is open even in the presence of entire joint curves. The same argument on the endpoint loop's disk proves the condition holds at \(t=3/25\). Stability of the initial disk supplies an initial interval where it fails. The compact fluid collar argument now gives a pressure zero at \(t_*\), but no isolated charged zero exists there. The connected-wall theorem excludes any native joint zero arcs at this charge-free parameter. Hence at least one actual zero is isolated and has degree zero. Its conclusion about all mixed rivals gives the stated containment. [First-transition proof](first-neutral-vortex-transition.md) · [Connected-wall charge criterion](anchored-wall-width-and-signed-pockets.md)

For the marked version add a fixed nonzero \(C^\infty\) graph bump which is flat at one end of its support and has nonzero points arbitrarily near that end. At the chosen endpoint the resulting radial graph is nonanalytic for every \(t\). Taking its norm sufficiently small preserves the positive conormal bound on the compact family, the endpoint loop windings, and the initial zero-free exterior with its collar and far margins. Apply the same transition argument. A strictly contained matching rival misses the mark and would analytically continue the field through it; a nested same-sided contact propagates the entire connected matching wall. The marked true solid is therefore a singleton among mixed rivals. This also establishes a physical distinction between a zero-free field and the charge-free hypothesis.

## Verification over every parameter and wall angle

Write \(t=(3/50)(1+\cos w)\). The exact trial pressure is

\[
 T=e^{8ir\cos\theta}+\sum_{n=0}^{108}
       \left(\sum_{m=0}^{32}c_{mn}\cos(mw)\right)
       (1-t)^n\frac{H_n^{(1)}(8r)}{H_n^{(1)}(8)}\cos(n\theta).
\]

The real and imaginary parts of the coefficients are fixed dyadic rationals, stored as exact hexadecimal floating-point values. The verifier tests their residual directly; coefficient selection by floating linear least squares has no role in the validation. The outgoing part has its only possible spatial singularity at the origin, inside every solid. Denote the trial residual on its wall by \(f(\theta,w)=T(\rho(\theta),\theta,w)\), its trial partial radial derivative by \(Q(\theta,w)\), and \(F_j=\sup|\partial_\theta^j f|\). [Frozen coefficients](trilobe-pressure-coeffs.json) · [Coefficient generator](trilobe_trial_coefficients.py)

Use the real half-period grids for the even variables \(\theta,w\) with respective steps \(h=\pi/1152\), \(g=\pi/150\). The verified half-period contains 174,103 parameter-angle nodes. In each cell the four complex values of \(Q\) have one common real projection larger than \(0.040-2\times10^{-9}\), and \(|f|<1.2\times10^{-8}\) at every node. The rigorous raw tests use 140-bit Arb enclosures of the integer-order Hankel functions via the defining two initial values and the three-term recurrence. For each first-quadrant lobe angle \(0\le j\le1152/3\), a single Hankel table applies at indices \(j,2(1152/3)-j,2(1152/3)+j\); the angular cosine factors and the incident pressure are still evaluated at their actual indices. The verifier overlaps blocks by two rows to test every interior second difference. [Rows 0–52](trilobe-neutral-birth-a.log) · [Rows 50–102](trilobe-neutral-birth-b.log) · [Rows 100–150](trilobe-neutral-birth-c.log)

For the analytic tail, on the pure angular strip \(|\Im\theta|\le1/2\) with real \(w\) the residual is bounded by \(3.43\times10^{34}\). On the pure parameter strip \(|\Im w|\le2\) with real \(\theta\) it is bounded by \(1.64\times10^{48}\). These strip bounds also follow for the partial derivative \(Q\) using the adjacent Hankel orders. The half-widths keep the arguments of the Hankel functions in the open right half-plane. The [uniform conormal comparison](three-lobe-uniform-conormal.md) derives their initial Schläfli-integral majorants and the two successive de la Vallée Poussin interpolation bounds. With angular and parameter cutoffs \(a=325,b=90\), they give

\[
       2481F_0+358F_1+0.331F_2 <0.016610,
       \qquad |\partial_r U_t-Q|\le 2481F_0+358F_1+0.331F_2.
\]

The last comparison holds for arbitrary nonzero residuals of this trial and follows from a star-shaped exterior multiplier, a free Green bound on a displaced face and a subcritical radial collar barrier. All constants in the displayed combination round the physical comparison upwards.

For the interpolation of \(Q\) itself, form its rectangular Fourier truncation \(P=S_\theta^a S_w^b Q\). The two pure-strip tails imply \(\|P-Q\|_\infty<\delta=10^{-12}\). Indeed \(I-S_\theta S_w=(I-S_\theta)+S_\theta(I-S_w)\), and \(\|S_\theta\|\le 2a+1\). The second central differences of \(Q\) divided by their squared mesh steps have rigorous node bounds \(800\) in \(\theta\) and \(8\) in \(w\); the even continuations supply the endpoint stencils. Here is a direct Bernstein estimate that turns these small actual differences into uniform derivative bounds for \(P\). Put \(A=\|P_{\theta\theta}\|_\infty\). At every node the difference between the second central quotient of \(P\) and \(P_{\theta\theta}\) is at most \(h^2\|P_{\theta\theta\theta\theta}\|/12\). Bilinear interpolation of \(P_{\theta\theta}\) costs at most \((a^2h^2+b^2g^2)A/8\), by two applications of the one-dimensional linear interpolation error and Bernstein's inequality in each variable. Therefore

\[
     A\le\frac{800+4\delta/h^2}{1-5a^2h^2/24-b^2g^2/8},\qquad
     \|P_{ww}\|_\infty\le\frac{8+4\delta/g^2}{1-5b^2g^2/24-a^2h^2/8}.
\]

Both denominators are positive. The difference between \(Q\) and its nodewise bilinear interpolant is consequently at most \(2\delta+h^2 A/8+g^2\|P_{ww}\|_\infty/8<0.004611\). Bilinear interpolation preserves the common corner projection. Subtracting this error and the physical transfer proves the uniform \(0.0187\) lower bound.

Reproduce the full cylinder using `python trilobe-neutral-birth-check.py --grid`, or the three blocks `--start 0 --stop 52`, `--start 50 --stop 102` and `--start 100 --stop 150` in addition to `--grid`. Run `python trilobe-endpoint-winding.py` separately for the two endpoint loops. Both use standard `python-flint` and the same frozen coefficient file. The geometry provides reflection symmetry for the finite certificate; the nonanalytic perturbation requires only strict margins and compact continuous dependence.

**Experiment outcome.** A first charged-zero parameter by itself gives no control on where zeros enter. In this family the complete conormal cylinder and the remote exterior stay zero-free, so the transition occurs in the actual fluid. A preliminary low-order disk partial-wave scan produced an apparent vortex at \(kR=46\); increasing the angular truncation removed it. The successful proof instead uses a three-lobed deformation at \(kR=8\), with independently verified starting and ending fields.
