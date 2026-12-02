# Native list and rival radius for one prescribed plane wave

Suppose a planar sound-soft obstacle lies in a closed disk of radius \(2.35/k\). Its full complex far field for any one prescribed traveling plane wave has at most two matching obstacles in the connected-exterior, one-sided \(C^{1,\mathrm{Dini}}\) class. The location, size and number of components of a rival are unrestricted. Every distinct rival must have minimum enclosing radius greater than \(3.80/k\). On the class in which every candidate fits in some disk of radius \(3.34/k\), one wave is injective, allowing a different center for each candidate.

The same five-mode count extends the structural test for this last pair to \(kR\le2.35\). A properly contained rival is impossible because a disagreement in the true disk needs three modes. If the rival contains the true obstacle, exactly one material component adds material and that component alone has minimum enclosing radius greater than \(j_{1,1}/k\). If neither contains the other, one rival component intersects every concentric closed disk with scaled radius from \(2.35\) through \(j_{1,1}\) in a disconnected set. Its boundary crosses almost every such circle at least four times. The proof uses only the five-mode count, the enclosing native disk and the disk dipole threshold. The earlier inball calculation uses its own smaller polygon. [Component and crossing argument](201-last-component.md)

## First contact with a dilating polygon at native radius 2.35

Set \(k=1\), center the native disk at zero and use incidence \(e^{ix}\). Let \(P\) have the seven upper or axial facets in the table, together with each reflection in the incidence axis. Each row means \(v\cdot X<b\).

| \(v\) | \(b\) | Last polar depth |
|---|---:|---:|
| \((1,0)\) | \(125/16\) | 8 over 28 strips |
| \((1/4,1)\) | \(85/16\) | 7 |
| \((-3/16,1)\) | \(153/32\) | 6 |
| \((1/8,1)\) | \(159/32\) | 6 |
| \((-3/8,1)\) | \(79/16\) | 8 |
| \((-1,1)\) | \(233/32\) | 4 |
| \((-3/2,1)\) | \(157/16\) | 4 |

For a rival \(K\), maximize \(v\cdot X/b\) over \(X\in K\) and every reflected or upper facet. If the maximum \(t\ge1\), a maximizing point lies on a supporting line of \(K\) of normal \(v\). The line also supports \(tP\) there. The outward ray misses both solids because the native disk lies strictly inside \(P\). Thus the native wall-jet obstruction applies. For every competing facet \((w,c)\) the same point satisfies \((b w-c v)\cdot X\le0\). This restricts the test to the cone in which the chosen facet realizes the maximum. The [verifier](206-contact-cones.py) uses the strictly larger guards \((b w-c v)\cdot X<2^{-20}\), including ties. The [uniform radial guard](184-far-guard.md) excludes radius 32 and beyond. Every tested support is strictly farther than \(5/2\) from the origin. The squared real-energy tests cover the entire remaining range. Reflection of the measurement configuration gives the lower supporting inequalities. [Supporting contact criterion](172-walls.md) · [Real-energy test](182-real-jets.md)

For the forward facet, partition the vertical coordinate at all multiples of \(1/8\) from 0 to 2, then at \(3,4,5,6,7,8,9,10,12,16\), retaining the two infinite end strips. Relax each finite edge by \(2^{-20}\) before using it as a strict guard. All 28 strips pass. They use 238,710 polar boxes in total, counting every subdivision level. The six upper oblique facets pass without strip subdivision.

The full polygon has exactly 21,718 occupied cut cells of width \(1/14\). The integer residual calculation certifies at most five Dirichlet eigenvalues through one. Every matching solid lies inside this convex polygon. Three matching solids would force two disjoint bounded chambers of one physical field there, with six modes through one, counting their two strictly lower ground states. This gives the native list bound at \(47/20=2.35\). [Cut-cell proof](178-cut-cells.md) · [Comparison-tree placement](196-beveled-list.md)

## A native radius of 2.34

Normalize \(k=1\), center the native disk at zero and take incidence along the positive horizontal axis. The [native verifier](206-native.py) evaluates the trace bounds at the exact radius \(117/50\). The uniform farthest-contact certificate applies through radius \(2.4048255\) and places every rival inside radius 32. Every row then excludes supporting contacts from its exterior half-plane between radii \(5/2\) and 32, including the supporting line itself. The support caps also enclose the entire disk of radius \(5/2\). Each verification uses the reflected inequalities from all preceding rows.

Use the 17 rows of the [earlier supporting polygon](196-beveled-list.py), with three increased caps. Row 9 uses \(-x<29/4\), row 11 uses \(-3x/16+|y|<37/8\) and row 12 uses \(x/8+|y|<155/32\). Rows 0–3 and 9–16 use the [squared real-energy test](182-real-jets.md). Rows 4–8 use the complex trace and curvature test with the multipliers of the earlier polygon. In row order the terminal depths are
\[
7,5,7,7,8,5,5,3,3,5,4,8,7,7,4,4,4.
\]
Every row terminates with zero unresolved boxes. The final polygon uses rows 0, 3, 11, 12, 13, 15 and 16 with their reflections. Its exact weighted count on 15,226 cut cells of width \(1/12\) gives at most five Dirichlet eigenvalues through one. Three distinct matches would supply two disjoint bounded chambers in a single field inside this polygon. Their ground states below one and independent real quadratures at one would supply six trial modes. [Comparison and spectral argument](196-beveled-list.md)

The original, smaller polygon still contains every candidate through native radius \(467/200=2.335\). To verify this intermediate result, run the native verifier with `--radius 2.335`. Rows 11 and 12 use the squared real-energy test. All other rows use the complex trace and curvature test. All 17 rows terminate with zero unresolved boxes. The original five-mode spectral count uses 15,174 cells.

## Two independently centered disks

Use the [disk-union certificate](199-rival-radius.md) with the updated radii. A distinct matching pair inside overlapping disks would supply a three-mode chamber in their union, whereas disjoint enclosing disks exclude a match by gluing. The program sweeps all possible center separations from zero through tangency, enclosing the moving disk by rectangles on each substrip. Every accepted interval has exact upper count at most two.

| Scaled radii | Initial separation step, mesh | Unresolved parent range | Refined step, mesh | Accepted intervals |
|---|---|---|---|---:|
| \(2.35,3.80\) | \(1/4, 1/8\) | \([11/4,4]\) | \(1/16,1/14\) | \(20+20\) |
| \(3.33,3.33\) | \(1/8, 1/8\) | \([21/4,47/8]\) | \(1/32,1/14\) | \(49+20\) |

For the asymmetric radii, the refined intervals use 10,160 to 11,248 occupied cells. For the equal radii, they use 13,222 to 13,672. Scaling and translation give the stated bounds on the minimum enclosing radius. The enclosing-circle chord argument also gives a strict lower bound \(3.80\sqrt{3}/k\) on the diameter of a distinct rival to a native in the smaller disk. [Minimum-circle geometry](199-rival-radius.md)

At radius \(3.34\) for each obstacle, [the independent-disk verifier](206-independent-disks.py) obtains at most two modes for all center separations. Outside \([41/8,6]\), 47 intervals of width at most \(1/8\) pass the original count at \(h=1/8\). Inside this range, use intervals of width \(1/32\) at \(h=1/20\), and split the eight intervals between \(173/32\) and \(181/32\) into sixteen of width \(1/64\) at \(h=1/32\). Thus 20 intermediate intervals and 16 finest intervals complete the 83-interval cover. The strip cover of the moving disks is exactly symmetric across the centerline. The [even and odd grid forms](205-symmetric-count.py) can therefore be built from its upper half, rounding all edge weights down. The eigenvalue bound is the sum of the two verified inertia bounds. On the finest intervals these counts are two even and zero odd.

From the repository root with NumPy installed, run

```sh
OPENBLAS_NUM_THREADS=1 python3 -B scratchpad/unconditional-round/206-contact-cones.py
python3 -IB scratchpad/unconditional-round/199-disk-union.py --native 2.35 --rival 3.80 --step 1/4 --refine-h 1/14
python3 -IB scratchpad/unconditional-round/206-independent-disks.py
```
