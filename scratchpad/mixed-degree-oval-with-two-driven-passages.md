# A fixed resonant oval with two passages for one incident wave

Take the single real oval
\[
 (zw)^5-\tfrac1{10}(z^{10}+w^{10})+a zw=1+a,
 \qquad a=10^4,\quad z=x+iy,\quad w=x-iy.
\]
The two native solid sectors leave a connected exterior. A subsequent real-plane argument excludes silence for the two unequal surrounding solids, including the version with separately tuned chamber resonance. [Exclusion by rotated chambers](rotated-chambers-and-a-silent-dipole-insert.md) The rival adds the interior of this oval. We chose the term \(a zw\) after an exactly resonant homogeneous oval gave an extra complex copy of its entire zero wall inside the empty chamber. In that example the copy would have forced a nonreal Dirichlet eigenvalue. A different ninefold algebraic oval introduced unbounded real zero arcs, which together with the native solids enclosed domains too small to support the frequency. [Complex dilation](complex-dilation-of-a-homogeneous-resonant-oval.md) · [Finite-branch obstructions](finite-branches-inside-the-protected-sectors.md)

## Properties of the insert

In the physical plane put \(p=r^2\) and \(b(\theta)=1-0.2\cos10\theta\). The equation becomes \(b p^5+a(p-1)=1\). The left side strictly increases for \(p\ge0\), so there is exactly one positive radius for each angle and there are no other real components. The region lies between disks of radii 0.98 and 1.03. Deforming the ripple from 0 to 0.2 preserves this inclusion and the dihedral symmetry. Disk comparison separates the second and third eigenvalues from the first and fourth, and their joint eigenspace continues to carry the real irreducible dipole representation of the disk. The two eigenvalues therefore agree exactly. We prescribe \(k=\sqrt{\lambda_2}\) for this oval. Numerically \(k=3.83170597026656\) using three cutoffs of the Fourier–Bessel expansion. A common dilation of all solids changes this frequency to any prescribed positive value.

There is no finite singular point on the complex curve. The two partial derivative equations at a putative singular point require \(z^{10}=w^{10}=5p^5+ap\). Neither coordinate can vanish there. Multiplying shows \(z^{10}=w^{10}=\sigma p^5\) for \(\sigma\in\{1,-1\}\). Thus \((5-\sigma)p^4=-a\). Substitution in the wall equation instead gives \(p=5(1+a)/(4a)>0\), a contradiction.

The whole initial empty physical disk of radius 1.8 cannot furnish a second radial copy of this wall by the homogeneous dilation construction. In its complex bidisk, every zero satisfies
\[
 |p-1|\le [1+1.2(1.8)^{10}]/a<0.044.
\]
With the canonical square root near 1 set \(t=z/\sqrt p\). Both \(|t|\) and \(1/|t|\) are below 1.85. For each such \(t\) there is just one root in \(|p-1|<0.05\) of
\[
 [1-0.1(t^{10}+t^{-10})]p^5+a(p-1)-1=0.
\]
On the boundary of that disk the modulus of \(a(p-1)\) is 500 and the sum of the remaining terms is smaller than 70. Rouché's theorem gives the root count, and simplicity makes this root holomorphic in \(t\). This statement concerns the initial bidisk. A continuation that passes farther along both physical passages requires its own analysis.

## A first placement of the two surrounding solids

The two sector cross sections have the degree-24 rounded angular profile used in the [earlier two-passage geometry](two-open-passages-around-a-resonant-insert.md). Their unmodified inner and outer radii are 1.80 and 21. At radii between 3.65 and 6, the only free angles lie within 0.26 radians of 18° or 90°. At radius 18 the only free angles lie within 0.06 radians of 4.5° or 85.5°. Each solid is connected and reaches radius 18. The CLI below checks the stated angular bounds with rational inequalities for the actual profile.

On the complex curve suppose \(\max(|z|,|w|)=6\), and, by symmetry, take \(|z|=6\). Writing \(u=(w/z)^5\) gives
\[
 |u-0.1(1+u^2)|\le[1+a(1+6^2)]/6^{10}.
\]
Using \(|u|\le1\) and substituting the resulting improved bound once yields \(|u-0.1|<0.0105\), \(3.65<|w|<3.9\), and \(|\arg u|<0.106\) modulo \(2\pi\). If both \(z\) and \(\bar w\) were in free passages, five times the sum of their angles would be within \(10(0.26)\) of \(\pi\bmod 2\pi\). It must also be within 0.106 of zero by the estimate on \(u\), which is impossible. Thus the accessible continuation of the real wall through the product of native exteriors stays within projected moduli less than 6.

Every accessible loop then has zero component winding, since each connected component of material contains a point beyond radius 6. At the outer test radius, every nonidentity dihedral symmetry moves each of the two slot centers at least 9° from the original set, while the two combined angular uncertainties are less than 0.12 radians. Thus none of the 19 nonidentity symmetries gives an overlapping exterior passage from the chamber to infinity. These conclusions apply also to inner-face changes leaving the test bands and the distant portions of the same two solids intact. They verify particular necessary conditions for silence. They do not establish a global description of the analytic continuation of a physical eigenfunction or its incoming wave.

## A placement that also separates the other four radial branches

At each real angle, the wall equation has four complex roots in addition to the physical radius. All four satisfy \(|zw|>8\). If the zero boundary value could be continued to one of the corresponding closed curves, and the field continued over its filled interior, integration by parts would force the interior field to vanish. In the revised layout even the boundaries of the four copies are inaccessible along paths for which both characteristic coordinates avoid the surrounding solids. [Energy identity and geometric proof](product-coordinate-shield-for-the-mixed-degree-oval.md)

![The surrounding solids and the optional insert](mixed-oval-and-two-driven-passages.pdf)

The first passage opens near 0° at small radii and bends to around 15.6°. The second passage follows the same bend starting near 80°. To see why the bend matters, consider the first point on a putative continuation path at which \(|zw|=7.5\). The wall equation bounds the two projected radii to \((1.864,2.071)\) and \((3.620,4.024)\). Let \(\alpha\) be the angle of the projection at the larger radius, and \(\beta\) the angle at the smaller radius, using the physical coordinates \(z\) and \(\bar w\). The same equation forces \(9\alpha+\beta\) to be within \(0.504\) radians of zero modulo \(2\pi\). But in the two open passages that sum lies within \(9(0.145)+0.49\) radians of either 140° or 220°. These angular intervals are disjoint. Thus one projected point necessarily meets a solid, whichever passage it takes.

Throughout the accessible component both projected points remain inside radius 4.024. Either solid reaches radius 18, so a loop remaining in that component has winding number zero about either solid in each projection. The passage openings at radius 18 also miss all their nonidentity dihedral transforms. These statements concern the specified paths in the projected exteriors. The field on the real wall still has to be computed for the actual incident plane wave.

The figure uses an inner radius of 1.771267921197018, outer radius 21 and angular superellipse power 80. At the fixed incidence angle 3.9492263116576494 radians the following measurements use 1,001 angular samples each on the oval and on the interior circle \(r=1.84/k\). The final column gives the smaller-to-larger singular value ratio for the real and imaginary parts on that interior circle.

| Nodes per solid | Wall RMS | Interior RMS | Wall/interior | Quadrature ratio |
| ---: | ---: | ---: | ---: | ---: |
| 1,100 | 0.14101744 | 0.65241509 | 0.21614682 | 0.34980702 |
| 1,500 | 0.14101448 | 0.65240624 | 0.21614520 | 0.34978913 |
| 1,900 | 0.14101462 | 0.65240683 | 0.21614522 | 0.34978913 |

An exact counterexample would require the complex trace to vanish at every point of the oval. The 1,100- and 1,500-node calculations give relative far-field RMS changes of 0.12980 and 0.12977 upon adding the insert. The direct difference and the outgoing solution driven by the residual on the insert agree pointwise at the sampled directions to within \(7\times10^{-14}\).

~~~sh
OPENBLAS_NUM_THREADS=1 python scratchpad/counterexample_implicit_oval_passages.py --sheet --inner 1.771267921197018 --incidence 3.9492263116576494 --certify --far --nodes 1100 1500 1900 --figure scratchpad/mixed-oval-and-two-driven-passages.pdf
~~~

## A lower residual under the radius-six test

With the first placement, before imposing the \(|zw|=7.5\) constraint, the 1,060- and 1,450-node calculations give a wall RMS of 0.125064 and an interior RMS of 0.706996 at the same incidence angle 3.216009129571701 radians. A deformation of the inner faces lowered the wall RMS to 0.01906472 at angle 4.158665821896969. At 900, 1,320 and 1,592 nodes the wall-to-interior ratio was 0.02150898 with interior RMS 0.886361 and quadrature ratio 0.16164. The deformations preserve the radius-six test and the outer passage geometry. Separation from all four secondary sheets by the product criterion has only been checked for the placement described in the preceding section. [Inner-face parameters](counterexample_mixed_inner_face_choice.json)

~~~sh
OPENBLAS_NUM_THREADS=1 python scratchpad/counterexample_implicit_oval_passages.py --mixed --certify --nodes 1060 1450
OPENBLAS_NUM_THREADS=1 python scratchpad/counterexample_coercive_oval_inner_scan.py --mixed --check scratchpad/counterexample_mixed_inner_face_choice.json --nodes 900 1320 1592
~~~
