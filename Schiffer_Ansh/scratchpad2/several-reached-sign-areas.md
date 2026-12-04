# How much can several measured sign regions add to the disk area test?

Let a strictly buried rival to a planar analytic host at the prescribed frequency require at least \(p\) nodal domains of one real part of the native field in the intervening region. Suppose there are pairwise area-disjoint, connected, strictly signed patches reached by continuation from the wall, with measured areas \(a_i\). Write \(A=\pi j_{0,1}^2/k^2\). Then any such rival requires
\[
                   |D|>pA+\sum_i(a_i-A)_+ .
\]
No test of which same-sign patches might join farther in is needed. For every actual nodal domain, its area is at least the maximum of \(A\) and the sum of the areas of the patches assigned to it. This maximum is at least \(A+\sum (a_i-A)_+\) in that domain. Sum over all domains and include the rival's own positive material area. Further information on the order of the wall samples can give the sharper [noncrossing partition bound](weighted-rim-area-partitions.md).

The [floating-point scan](disk_sign_area_scan.py) tested the continued unit disk on \(.36<r<1\), (140) radial bins and (440) half-circle bins, with 48 phases. It measured the components whose sampled signs reach the wall. Reflection doubles the area of a component meeting the incident axis. A component missing both axes gives two separate reflected patches. The best sampled excess over disk area was about \(+.031\) at \(k=7.10\), \(-.038\) at \(7.20\) and \(-.336\) at \(8\). In these examples nearly all the gain is contributed by the largest component. Sampled connectivity near nodal points and the pressure sign count can change under refinement, so these estimates are exploratory. The [certified sign-box computation](reachable-disk-phase-area.md) proves the earlier result through \(7.05\).

**What worked.** Contributions above the Faber–Krahn area of a single domain can always be added, even if the associated patches later join. **Where it stopped.** In the sampled higher bands the extra components were too small to supply the missing area. The more effective test there is the [central guard measured in wavelength units](wavelength-depth-near-disk.md).
