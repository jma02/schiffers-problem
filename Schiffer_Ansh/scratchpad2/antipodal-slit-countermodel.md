# A straight antipodal segment can leave nine strictly low chamber modes

At \(k=7.5357\), let \(S=[-0.72,0.72]\times\{0\}\) inside the unit disk \(B\). Then \(\lambda_9(B\setminus S)<k^2\). The same strict inequality holds for all sufficiently thin smooth ellipses with semimajor axis \(0.72\) in place of \(S\). These are connected half-turn-invariant solids that cross every central radius up to \(0.72\), with the orientation of the antipodal marks fixed throughout. Thus the nine-trial necessity for a one-wave match, combined with any central exclusion radius below \(0.72\), permits actual smooth twofold candidates at this frequency. The argument gives no far-field equality. The unit disk and these ellipses have distinct data.

## Seven trials from the cut disk

Split the disk along its full horizontal diameter. In the subspace of functions odd in \(y\), four free disk modes vanish on this diameter and lie below \(k\). They have angular factor \(\sin(n\theta)\), orders \(n=1,2,3\), and radial indices \(h=1,2\) for \(n=1\) and \(h=1\) otherwise. In the subspace even in \(y\) and even under the central half-turn, take three more modes with \((n,h)=(1,1),(1,2),(3,1)\). Use the usual upper-half-disk sine modes with even reflection across the diameter. The latter have zero trace on the diameter and preserve the cut-disk Rayleigh quotients. All seven remain admissible on the shorter slit. Their spectral count follows directly from the free disk Bessel root count. [Disk counts](radial_transfer_check.py)

## Two trials in the remaining parity

Write \(A_n(\theta)=\operatorname{sgn}(\sin\theta)\sin(n\theta)\) for \(n=2,4\). This piecewise smooth angular function is continuous, even in \(y\), odd under the half-turn, and vanishes on the horizontal axis. Define the radial polynomial
\[
 P_{n,z}(r)=\sum_{i=1}^{14}\frac{(-1)^i(z/2)^{n+2i}}{i!(n+i)!}
              (r^{n+2i}-r^n).
\]
Set \(F=P_{2,5.13562}\), \(G=P_{4,7.58834}\). These are rational trial polynomials vanishing exactly at \(r=1\); no assumption that the indicated rational numbers are Bessel roots is needed. Put \(a=0.72\), \(t=(r-a)/(1-a)\), and take \(H(r)=t(1-t)\) for \(a<r<1\) and zero for \(0\le r\le a\). Two functions of the indicated unused parity are
\[
 v_1=F(r)A_2(\theta),\qquad
 v_2=G(r)A_4(\theta)+H(r)\sum_{m=1,3,5,7,9}c_m\cos(m\theta),
\]
where \( (c_1,c_3,c_5,c_7,c_9)=(.114,.102,.092,.067,.050)\). They are in \(H^1_0(B\setminus S)\). For example they are continuous with zero trace on both sides of the segment and on the rim; phase truncations away from zero give compactly supported Sobolev approximants in the open slit disk. The angular parity makes both mass and gradient cross terms with all seven previous directions vanish.

To evaluate \(Q(v,w)=\int(\nabla v\cdot\nabla w-k^2vw)\), use \(\int A_n\cos(m\theta)=4n/(n^2-m^2)\) for even \(n\), odd \(m\). The angular derivative pairing is \(m^2\) times this value by integration by parts against the smooth cosine. The diagonal angular pairings for the \(A_n\)'s and cosines are the ordinary orthogonal pairings with squared norm \(\pi\). All radial integrals are rational except for terms proportional to \(-\log a\). Rational integration and 180-bit outward bounds for this logarithm and \(\pi\) give
\[
 Q_{11}=-5.51160257365\ldots,\qquad Q_{12}=-0.0706276591559\ldots,
 \qquad Q_{22}=-0.00691249315974\ldots,\qquad
 \det Q=0.0331106488517\ldots .
\]
The matrix is strictly negative definite, completing the nine-dimensional strict trial space. For a thin solid, approximate these finitely many modes simultaneously by compact smooth functions in the slit complement. They avoid a common whole neighborhood of \(S\), and strict negative definiteness persists. Every sufficiently thin ellipse of the stated semimajor axis lies inside that neighborhood. [Rational and interval checker](antipodal_slit_countercheck.py)

**What worked.** Full-diameter eigenmodes leave one reflection and half-turn parity in which local release of the slit constraint is particularly effective. An outer radial bump coupled to five cosines lowers the required second quotient in that subspace. A simpler annular test already gives nine at slit half-length \(0.505\). **What failed.** Replacing the angular energy just by the minimum allowed on each occupied circle discards the parity channels. The strict countermodel at \(0.72\) establishes that even an exact spectral calculation cannot extend the [rotating triple criterion](threefold-angular-spectrum.md) to every antipodal pair at shorter radii using only the ninth eigenvalue. A nonradial pressure identity or additional independent trial directions would give different information.
