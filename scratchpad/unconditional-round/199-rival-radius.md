# A second planar obstacle must be larger in every enclosing disk

Suppose one sound-soft obstacle fits in a closed disk of radius \(2.33/k\). Any distinct obstacle giving the same full complex far field for the prescribed traveling plane satisfies
\[
 k\,\operatorname{rad}(K)>3.79,\qquad k\,\operatorname{diam}(K)>3.79\sqrt3,
 \qquad k\,\operatorname{width}_e(K)>3.25\quad\text{for every unit }e.
\]
Here \(\operatorname{rad}\) is the minimum enclosing radius over *all* centers, and the width is the length of the projection of the entire solid onto the specified line. The native class has at most one distinct rival. The radius and diameter conclusions use the two enclosing disks alone. The width also uses the previously certified outer polygon for the rival. [Two-candidate bound and outer polygon](196-beveled-list.md)

A separate symmetric computation gives **injectivity on the class of planar obstacles with minimum enclosing radius at most \(3.32/k\)**. Two members of that class cannot match, even if their enclosing disks have different unknown centers. This is a class prior on both obstacles. For a native disk of radius \(2.33/k\), the asymmetric conclusion permits at most one rival of unrestricted size, and forces its minimum radius above \(3.79/k\). Both cases allow arbitrary numbers of material components within the one-sided \(C^{1,\mathrm{Dini}}\), connected-exterior class of the comparison theorem.

## Two moving disk centers

Scale to \(k=1\). Let \(0<a\le b\) be enclosing radii. If the two enclosing disks are disjoint, the native solids are disjoint and their joint exterior is connected: a path from a fluid point in either disk to its first exit can use that obstacle's connected exterior, and one can then continue to infinity outside the two disks. Equal far fields imply equal fields on the joint exterior. The two fields therefore glue on their individual exteriors to an entire field with an outgoing scattered part, which vanishes by uniqueness. The remaining traveling plane cannot obey a soft wall. Hence it suffices to take center separations \(0\le d\le a+b\).

The union of these two closed disks is star-shaped about any point of intersection. Its exterior connects to infinity by outward rays. The unbounded joint exterior contains that exterior. A distinct pair yields a bounded discrepancy chamber inside the disk union, carrying a strictly lower ground state and two independent physical quadratures at eigenvalue one. Indeed the growing branch in the two-candidate comparison tree gives the chamber in the difference of the two unbounded collective exteriors. Its zero extensions furnish three modes of Rayleigh quotient at most one in any open enclosure of the disk union's interior. Thus an upper count of two through one excludes the pair. This applies across disk tangency as well. [Comparison and chamber cost](../../finite_list_short.tex) · [Placement in a solid enclosure](184-far-guard.md)

Put the radius-\(b\) disk at zero and the other center at \((d,0)\). A whole interval \(d\in[d_0,d_1]\) is enclosed by the fixed bigger disk and the union of translates of the smaller disk over this interval. The [disk-union verifier](199-disk-union.py) bounds the Dirichlet count of this region by square averages. It divides each grid square into 16 equal horizontal strips, and in each strip takes the greatest circle half-chord at its height closest to the horizontal centerline. An integer square root rounds the half-chord outwards to a multiple of \(h/2^{16}\). The translating disk adds the two outward-rounded center endpoints to the horizontal interval. The program merges overlapping intervals before integrating. This gives an exact outer cover, including when the disk sections are disjoint on a strip.

In grid ticks \(P=2^{16}\), a rectangle \([x,y]\times[u,v]\) in a cell has integer area \(E=(y-x)(v-u)\). The exact area and local first moments in unit-cell coordinates, multiplied by \(2P^3\), are \(2PE,(x+y)E,(u+v)E\). These are precisely the three quantities entering the [cut-cell tent estimate](178-cut-cells.md). That proof integrates a squared difference between adjacent cell means against the portion of its tent above the open region; it applies to a union of rectangles of arbitrary shape. The program rounds edge weights down and uses the existing integer residual verification of the shifted grid inertia.

| Enclosing radii | Grid | Maximum separation step | Intervals | Upper count on every interval |
|---|---:|---:|---:|---:|
| \(2.33,3.79\) | \(1/8\) | \(1/4\) | 25 | 2 |
| \(3.32,3.32\) | \(1/8\), refined to \(1/14\) | \(1/8\), refined to \(1/32\) | 69 accepted | 2 |

The first run uses 3,008 to 4,198 occupied cells per interval. For a simpler single-domain check at \((2.33,3.60)\), the convex hull of the disks at tangency contains their hull at every smaller separation. Indeed the smaller disk at each intermediate center is contained in the convex hull of its two endpoint translates, and its translate centered at zero is inside the larger disk. For every rational unit normal \(n\), the upper support at tangency is \(\max(b,a+(a+b)n_x)\). Forty such supports give a polygon with certified count two on 6,680 cells at \(h=1/10\). [Single-polygon verifier](199-rival-radius.py)

For a compact planar set the minimum enclosing circle is supported by an antipodal pair or by a triangle containing its center. In the triangle case one central angular gap is at least \(2\pi/3\) and no gap exceeds \(\pi\). Its longest chord is therefore at least \(\sqrt3\) times the minimum radius, giving the diameter bound. Also every orthogonal pair of projection widths satisfies \(k^2(w_1^2+w_2^2)>4(3.79)^2\), since the bounding rectangle lies in a disk of half its diagonal.

## Every direction needs width larger than 3.25

The certified outer polygon lies inside the disk about the native center of radius \(\rho=\sqrt{70561}/32<8.302\). For \(x\ge0\), maximize the convex quadratic \(x^2+(83/16-x/4)^2\) over \([0,61/8]\). For \(x\le0\) use \(|x|\le77/12\) and \(|y|\le73/16\), which give a smaller upper bound. These constraints follow from the [seven certified polygon supports](196-beveled-list.md).

If a rival has projection width at most \(w=13/4\), enclose it in a strip of this width, rotate the coordinates to make the strip horizontal and reflect so its centerline has offset \(s\ge0\) above the disk center. We need only \(s\le a+w/2\): if the strip misses the native disk, enclosing the rival by a sufficiently long rectangle in the strip gives the same separated gluing argument as for disjoint disks. The native disk and the rectangle \([-\rho,\rho]\times[s-w/2,s+w/2]\) contain the pair. They overlap and are convex, hence their union has connected exterior and contains the discrepancy witness as above.

Make Neumann cuts at \(x=\pm17/7\). Each outside piece is a rectangle of length \(\ell=\rho-17/7<5.874\), with one Neumann end and the other three sides Dirichlet. Its first eigenvalue exceeds one, since already \((3.14/(2\cdot5.874))^2+(3.14/3.25)^2>1\). In the central slab the remaining region is the union of the native disk and the strip, truncated by the two cuts. The [strip verifier](199-strip.py) sweeps \(s\) from zero to \(791/200\) in 16 intervals of length at most \(1/4\). At \(h=1/7\) the Neumann cuts lie on grid lines. The squares are extended by zero to fill the slab across the Dirichlet walls. Grid edges crossing the two Neumann cuts are omitted: the remaining tent integrals still sum to at most the full gradient energy, and the Poincaré inequality on each full square still holds. On each substrip a rectangle covers the whole slab width if any of the allowed strips meets it. Otherwise the disk half-chord gives the section. The exact grid upper count is at most two on each interval. Neumann bracketing now excludes three independent chamber modes in the entire region and proves the directional bound.

For the symmetric endpoint, 49 of the 54 initial separation intervals passed directly. The five from \(21/4\) to \(47/8\) passed after subdivision into 20 intervals. Each refinement covers its entire parent interval.

## Replay

From the repository root, all four commands run with the standard Python library. The default asymmetric command checks all 25 center-separation intervals. The next three reproduce the symmetric prior, directional width and single-hull fallback.

```sh
python3 -IB scratchpad/unconditional-round/199-disk-union.py
python3 -IB scratchpad/unconditional-round/199-disk-union.py --native 3.32 --rival 3.32 --step 1/8 --refine-h 1/14
python3 -IB scratchpad/unconditional-round/199-strip.py
python3 -IB scratchpad/unconditional-round/199-rival-radius.py
```

At \((2.33,3.80)\) the grid \(h=1/8\) with separation step \(1/8\) returned upper count three on \([3,25/8]\). The verified asymmetric endpoint here is 3.79. The calculation excludes small second candidates and leaves the last unrestricted rival open.
