# A two-obstacle trial with the complex ends behind material

We compare the acoustic field of two disjoint sound-soft solids to that of the same solids plus a central solid, at one frequency and one traveling plane wave. The central oval has no rotation or reflection symmetry. An interval enclosure guarantees an exact double Dirichlet eigenvalue at this specified one-percent deformation, for a shape within \(10^{-6}\) of the stated two splitting controls. The other two controls close the oval exactly. Its dilation to the physical wave number \(k=3.8317059702665555\) lies between 0.99612 and 0.99623. The geometric tests below hold throughout a wider parameter box containing this exact shape. The scattering values are computed at the printed central coefficients. [Exact finite-amplitude resonance](exact-doublet-at-one-percent-exponential-curvature.md)

**The two revised pairs are excluded.** The energy and parameter-plane tests below both pass. A separate real-plane continuation reaches a point where the surrounding wall is three times continuously differentiable but has a jump in its fourth derivative. An analytic Helmholtz field cannot vanish on that arc. The exclusion holds at every incident direction and positive frequency throughout the certified closed-wall box, including the enclosed exact doublet. [Why the field continues to the join](schwarz-continuation-at-a-native-wall.md) · [First contact with the wall](counterexample_inward_eigenmode_seam.md)

The old chamber exposed two finite ends of the analytically continued wall. At such an end the two complex coordinates tend to a finite point in a way that no nonzero analytic function can follow with zero trace. The original pair is therefore excluded even after adjusting the four parameters within the certified box to achieve exact closure and resonance. Direct optimization of its two far fields produced a relative RMS discrepancy of roughly \(4.53\times10^{-6}\); the endpoint test also excludes that fitted pair. [Finite-end proof](finite-decay-ends-of-exponential-curvature-walls.md) · [Optimizing the original pair](counterexample_direct_far_control.md)

## Where material was needed

The four limiting outer coordinates lie at polar angles near 33°, 126°, 207° and 296° after the chosen rotation of the insert. In the original geometry the first and fourth points were in the fluid. The dashed curve on the right of the figure is the original material boundary. Each red cross marks the planar position of an outer characteristic coordinate; it is distinct from the actual central oval.

[View the two physical faces and all four endpoints](two-inward-faces-and-four-endpoints.pdf)

Write \(H(r)=1\) for \(r\le1.94\), falling smoothly to zero between 1.94 and 1.975. On the original material map
\[
             (r,\theta)\longmapsto(r-s(\theta)H(r),\theta).
\]
The nonnegative displacement \(s\) is 0.111 on a short arc centered at 33.4°, and 0.082 on a second arc centered at −63.6°. It is constant for angular distances at most 0.016 radians from either center and decreases to zero by distance 0.115. The transition polynomial has three vanishing derivatives at its endpoints. At each fixed angle the new radius is strictly increasing in the old one. Thus the two surrounding solids stay disjoint, finite, and connected, with both original passages open. They remain clear of the insert: even the universal old lower-radius bound \(1.7712679-0.36\), decreased by 0.111, exceeds 1.30, while the insert stays within radius 1.22. [Geometry and endpoint tests](counterexample_two_inward_faces.py)

For each of the two previously free endpoints its whole certified box lies in the constant part of its angular displacement. Adding the displacement to its radius pulls the box back to native material between radii 1.858 and 1.94. The other two boxes lie beyond 1.975 and were already in material. The inverse parameter end at zero interchanges the two coordinate projections by reciprocal conjugation. Thus this construction covers the terminal projections of all four decay sectors at both parameter ends.

There is a simpler expanding two-sector layout that also covers all four endpoints. The requisite outward radii grow on the scale \((5.25\epsilon)^{-1/4}\) as the ripple \(\epsilon\) decreases. Along each central decay direction \(v\), the outer coordinate satisfies \((5.25\epsilon)^{1/4} z_*\to v\int_0^\infty e^{-s^4}ds\). This follows from the scaled integral in the finite-end proof. The limiting integral lies between 0.8 and 1.095 by integrating \(1-s^4\) over \([0,1]\) for the lower bound and using \(s^4\ge1+4(s-1)\) on \([1,\infty)\) for the upper bound. The selected scaled solids contain each limiting endpoint strictly, hence contain the corresponding endpoints also on the exact small-deformation branch. At \(\epsilon=.01\), however, a strict growth ray passes between these shorter sectors to infinity. This independently excludes that numerical design for every incident direction. The two local changes in the long host preserve its curved outer passages. [Expanding shapes and endpoint bounds](counterexample_expanding_sectors.py) · [Certified escaping ray](a-growth-ray-through-the-expanding-sectors.md)

## Why curved paths are also trapped

One can go farther than checking the four endpoints. In the complex parameter plane there is a closed polygon winding once around the physical unit circle. On each of its 6,100 short pieces, at least one characteristic projection lies inside native material. This was interval-verified over the full box containing the exactly closed resonant insert, separately for the original inward moves and for the further five-parameter fit. The reciprocal polygon gives an inner boundary. Every allowed continuous path from the physical oval therefore stays within \(1/3.028<|t|<3.028\). The projections of both polygons are confined to \(|\Re x|<17.68\); harmonicity extends the bound across the annulus between them. Each native solid contains a point outside that strip. Thus every accessible loop has zero winding about either solid in either projection. The two physical passages stay open. This bounds all continuations that avoid both solids. The real-plane argument at the native join excludes a vanishing trace for both tested hosts. [Polygon and winding proof](counterexample_inward_parameter_barrier.md) · [Injectivity of the parametrized wall inside the barrier](counterexample_inward_nodes.md)

## Physical measurements

At the fixed incidence angle 3.7579338623159404 radians the initial revised pair had relative far-field RMS discrepancies of 0.001333 and 0.001329 at 1,500 and 2,050 nodes per surrounding solid, respectively. The interior field RMS on the circle \(kr=1.84\) was 1.143, while its trace RMS on the added wall was 0.0691. The outgoing solution driven by that trace and direct subtraction of the two predicted far-field patterns agreed within \(7\times10^{-14}\) on 1,201 independent observation directions.

Five further shape adjustments of the long host keep exactly the same two inward displacements. At incidence 3.8617876110907345 the 1,560- and 2,180-node solves gave relative far-field RMS differences of 0.0007901 and 0.0007842. The latter mesh gave interior RMS 1.3224, wall RMS 0.06847 and a ratio of 0.291 for the smaller and larger singular values of the two real quadratures on the interior circle. These figures concern a unit traveling wave that excites the chamber. [Initial parameters](counterexample_two_inward_faces.json) · [Adjusted parameters](counterexample_two_inward_faces_fitted.json)

~~~sh
OPENBLAS_NUM_THREADS=1 python scratchpad/counterexample_two_inward_faces.py --certify --nodes 1000 1500 2050
OPENBLAS_NUM_THREADS=1 python scratchpad/counterexample_two_inward_faces.py --record scratchpad/counterexample_two_inward_faces_fitted.json --certify --nodes 1560 2180
~~~

## What the wave is doing inside the chamber

Let \(V\) be the eigenspace on the exact inserted solid. Take any centered circle inside it with \(kr=1.84\), and let \(u\) be the original total field. Vanishing on the proposed wall is equivalent to the trace of \(u\) on the interior circle belonging to the traces of \(V\). Indeed, matching a linear combination there forces equality inside the circle by uniqueness for the Dirichlet problem on that smaller disk; its first eigenfrequency satisfies \(j_{0,1}>1.84\). Unique continuation extends equality throughout the insert. The forward implication is restriction of an eigenfunction. This gives a direct test of the internal matching condition.

For the fitted surrounding geometry we scanned the incidence angle using 384 incident directions to interpolate the complex fields and 4,096 angles for selection. The comparison below uses the two numerical center trials, scaled to the physical frequency. It is a numerical estimate of the mismatch with the interior eigenspace. Selecting a direction with a small measured difference does not enforce exact matching. At 1,820 and 2,260 fresh nodes per surrounding solid, the measurements were:

| Incident angle in radians | Relative far-field RMS | Interior RMS | Relative mismatch with the two center trials |
| ---: | ---: | ---: | ---: |
| 0.862867 | \(2.42\)–\(2.46\times10^{-7}\) | 0.00057 | 2.16–2.19% |
| 3.528156 | 0.000321–0.000322 | 1.516 | 2.10% |
| 3.764389 | 0.000750 | 1.065 | 1.34% |

The first row barely illuminates the chamber. For the last two rows the scan required interior RMS greater than 0.5 and a quadrature ratio greater than 0.14. The second was selected for the far-field objective; the third was selected for interior matching. No equality of patterns is established. [Incidence scan and interior projection](counterexample_two_inward_incidence.py)

~~~sh
OPENBLAS_NUM_THREADS=1 python scratchpad/counterexample_two_inward_incidence.py --record scratchpad/counterexample_two_inward_faces_fitted.json --search-nodes 1280 --verify 1820 2260
~~~

A final fit changed six outer passage parameters while fixing every point within radius 18.6. Optimizing the incidence alone gave a 1.3115% mismatch with the two interior trials. Changing the passage mouths as well gave 1.3095%, with chamber RMS 1.0584 and a relative far-field difference of 0.000790 on the finest mesh. The changes preserve the first contact with the native wall, so the analytic exclusion also applies to this fit. [Outer fit and mesh checks](counterexample_outer_match.md)
