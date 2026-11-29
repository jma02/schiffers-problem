# Finite ends of the exponential-curvature wall in the two native geometries

At \(\epsilon=0.01\), write the curvature radius as \(\rho(t)=\exp q(t)\), using \(q\) from `counterexample_exponential_curvature_insert.py`. Assume exact closure, equivalently \(\rho_1=\rho_{-1}=0\) in its Laurent series, and take zero first support harmonics. The test covers the full intervals \(a,b\in[0.000025,0.000035]\), \(c\in[-0.00298,-0.00295]\), \(d\in[0.00295,0.00298]\). The numerical closure and dipole fit lies inside these intervals. The interval test makes no assertion of exact dipole degeneracy at a particular displayed numerical tuple.

Let \(t=r e^{i\phi_j}\) with \(\phi_j=-\pi/16+j\pi/2\), and follow \(1\le r<\infty\). For a physical rotation \(\alpha\) and scale \(s\) the two physical projections are \(Z=s e^{i\alpha}z\) and \(G=s e^{i\alpha}\overline w\). The central wall has \(z'=\rho\) and \(w'=-\rho/t^2\). Both primitives have finite limits on all four of these rays.

| End \(j\) | Turned host and insert | Unturned host and insert | Enclosure for \(\lvert Z_\infty\rvert\) across both configurations |
| --- | --- | --- | --- |
| 0 | Entire ray and endpoint accessible | Entire ray and endpoint accessible | [1.7543, 1.7592] |
| 1 | Endpoint inside native material | Entire ray and endpoint accessible | [1.9882, 1.9937] |
| 2 | Endpoint inside native material | Endpoint inside native material | [2.0635, 2.0696] |
| 3 | Entire ray and endpoint accessible | Entire ray and endpoint accessible | [1.7884, 1.7936] |

The turned case uses `counterexample_asymmetric_native_choice.json` and orientation in \([0.7319,0.7322]\) radians. The unturned case uses `counterexample_product_gap_control_unfiltered.json` and zero orientation. Both permit every scale in \([0.995,0.997]\). All the outer projected endpoints lie beyond the radius-1.59 disk. The calculations establish access through the open part of each specific native geometry.

The verifier obtains the starting point by expanding \(\exp q\) through the fourth power of \(q\) in the absolutely summable Laurent-coefficient norm, bounding the omitted norm by \(e^{0.192}0.192^5/5!\). It integrates the two derivatives on 640 radial intervals using midpoint quadrature with an interval bound on the second derivative of each integrand. It also tests enclosures of the entire intervening trajectories. For \(r\ge5\) it proves \(\Re q(re^{i\phi_j})\le-0.04r^4\), so the total remaining displacement in \(z\) is at most \(e^{-25}/20\), and in \(w\) at most \(e^{-25}/500\). Each accessible trajectory, including its tail, stays in the product of open native exteriors. Reciprocal conjugation exchanges its two projections and gives the same classification for the corresponding inward tracts.

For geometric checks the native radial shift \(D(\theta)\) is evaluated at the *physical* polar angle. Native material at that angle has radius at least \(r_{\rm inner}+D(\theta)\), since \(r_0+\chi(r_0)D(\theta)\) increases in the old radius. Alternatively, points below radius 2.085 are free within the verified narrow angular cores of either native slot. For the three inaccessible entries the endpoint lies inside the original power-80 superellipse at a radius where all native deformations vanish.

~~~sh
python scratchpad/counterexample_exponential_end_access.py
~~~

The callable `endpoint_box(j, orientation="0", scale="0.99617")` returns interval rectangles for \((Z_\infty,G_\infty)\); the default orientation is zero. Pass decimal strings for the intended exact scale and rotation.
