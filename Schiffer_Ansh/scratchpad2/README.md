# One incident plane wave, second research round

We use one prescribed plane wave, one positive wavenumber and its full complex far field. The main question is whether two different sound-soft obstacles can give exactly these data.

## Starting point in John's December 1 additions

- A second obstacle strictly inside a planar reference can approach the outer wall along a sequence of matching measurements only at a point from which at least two exterior arcs of zero total field emerge in the limit. A separate fixed-frequency test uses a ball crossing the wall and checks how the nonzero parts of its inner spherical cap reach the rim. [Wall clearance](https://github.com/jma02/schiffers-problem/blob/9d89b8e/scratchpad/unconditional-round/128-wall-clearance.md)
- For the planar walls specified by a standing plane wave plus an entire diffuse wave, any strictly buried match must put material in each of two transverse regions. This gives a region to test when attempting to exclude a buried obstacle. [Two compulsory regions](https://github.com/jma02/schiffers-problem/blob/9d89b8e/scratchpad/unconditional-round/129-geometry.md)
- Near a simple third Dirichlet eigenvalue, certain sequences of buried matches would have to produce a limiting slit with a square-root singularity at at least one end. John's statement specifies the two-cell and limiting-screen hypotheses. [Slit-tip test](https://github.com/jma02/schiffers-problem/blob/9d89b8e/scratchpad/unconditional-round/131-native-pair.md)

## Results

- [Clearing buried obstacles with a ball crossing the wall](chamber-geometry.md). At any frequency, a ball satisfying the continuation and cap conditions misses every buried match that is minimal under deletion of components. A separate eigenvalue bound clears the ball of *all* matching material. At a planar supporting line its explicit sufficient radius condition is `kr ≤ 6.38016` (rounded value of the first positive zero of `J₃`; use the exact zero at the endpoint).
- [Reflection of the scattered wave](reflection-of-scattered-wave.md). For any connected sound-soft obstacle and any single plane wave, the outgoing scattered wave cannot be odd about a plane. This rules out strictly buried competitors in an interval above a simple third eigenvalue whenever the corresponding eigenfunction has a flat nodal patch. The [independent calculation](flat-source-audit.md) gives a strictly positive distance from all odd reflection patterns using only the measured data.
- [Curved zero arcs of an entire pressure phase](arc-continuation.md). A curved arc must belong to a complex curve with infinitely many real intersections with every line parallel to incidence. This rules out the exceptional phase for explicit nonalgebraic ovals, including an example whose unbounded branches already have the expected asymptotes.
- [Elliptical test regions](passing-ball-audit.md). The same removal and spectral count proved for balls hold for planar ellipses of arbitrary eccentricity, including at their own Dirichlet eigenfrequencies.
