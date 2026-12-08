# Two chamber comparisons in three candidate disks

Consider the full far field of one prescribed traveling plane wave from a planar regular closed sound-soft solid with connected exterior. The question here is how many different matching candidates can each fit in a disk of scaled radius \(r\), with a different, unknown center allowed for every candidate. The argument applies to any triple selected from a possibly infinite rough-wall family.

**Three-disk criterion.** Suppose every matching pair in the radius class requires center separation in \([s,t]\), with \(r<j_{1,1}\). Two sufficient conditions for a list of length at most two in this class are as follows.

1. A disk of radius \(r\) together with any disk of radius \(\sqrt{r^2-s^2/4}\) admits at most two Dirichlet modes through one in the interior of their union.
2. Every union of three closed radius-\(r\) disks with pair distances in \([s,t]\) admits at most five Dirichlet modes through one in its interior.

Use coordinates with \(k=1\). Suppose three distinct candidates fit in closed disks \(A,B,C\) of this radius. Each candidate has material protruding outside either of the others. A strictly nested pair would require three Dirichlet trials in just the larger obstacle's disk, which has at most one mode through one. Hence the native field of the candidate in \(A\) has a bounded nonzero chamber \(V_B\) behind its common exterior with the candidate in \(B\), and another \(V_C\) behind its common exterior with the candidate in \(C\). The chambers lie in \(A\cup B\) and \(A\cup C\) respectively. Regular closedness and the Sobolev indicator of the joint exterior suffice for this construction. [Two-sided chamber argument](322-equal-radius.md)

If the two chambers coincide, their common open set lies in \(A\cup(B\cap C)\). For centers \(b,c\), every point \(x\) of the lens satisfies
\[
 \left|x-\frac{b+c}{2}\right|^2
 =\frac{|x-b|^2+|x-c|^2}{2}-\frac{|b-c|^2}{4}
 \le r^2-s^2/4 .
\]
The chamber therefore has three trials in the two-disk region of condition 1, a contradiction. If the chambers differ, they are disjoint components of the nonzero set of **one physical field**. Their zero-extended trial spaces have zero cross mass and zero cross energy. Together they provide six independent trials through one inside the union of the three disks, contradicting condition 2. The argument puts no assumptions on the relation between different native fields on trapped common-fluid pockets.

## At most two candidates through \(3.375/k\)

Every one-wave measurement has at most two matching regular closed solids of circumradius at most \(3.375/k\), even with unrelated unknown centers. At scaled radius \(r=27/8=3.375\) the two-disk sweep gives \(s=39/8\) and \(t=49/8\). Enlarge each candidate's bounding disk about its own center to radius \(r\). Disjoint placements cannot match. Among the remaining placements, the rational square-average certificate on a center-separation grid of width \(1/8\) bounds the count by two on all intervals outside \([s,t]\). For the lens one has
\[
       r^2-s^2/4 < 2.367^2,\qquad r<3.807 .
\]
The previously certified two-disk count with radii \(2.367\) and \(3.807\) therefore proves condition 1, by domain monotonicity on intersecting enlarged disks. Disjoint enlarged disks separately have at most one mode each. [Asymmetric disk count](231-list-two.md) · [Pair and triple verifier](322-three-disks.py)

For the three-disk calculation place the longest side \(d\) at \((-d/2,0),(d/2,0)\). By interchanging its ends and reflecting, the third center \((x,y)\) has \(x,y\ge0\). Its distances to the ends are between \(s\) and \(d\). Subtracting their squares gives \(2dx\le t^2-s^2\). In this separation band \(x<d/2\). The smaller-distance inequality gives \(y^2\ge s^2-t^2/4\), and the larger-distance inequality gives \(y^2\le3t^2/4\). Thus the rectangular parameter box
\[
 [s,t]\ \times\ [0,(t^2-s^2)/(2s)]\ \times\ [15/4,43/8]
\]
contains every triple up to isometry. For each subbox the calculation sweeps all three disks over their respective center rectangles. Within each horizontal strip it rounds the disk chords outward, takes the union of these intervals, and accumulates the area and two coordinate moments in every intersected mesh cell. The existing certified grid comparison bounds the number of Dirichlet modes of every union in that subbox. Geometry discards only boxes whose distances violate the required interval throughout. The full sweep closed 148 terminal boxes. Geometry excluded 68, eight had spectral upper count four and 72 had upper count five. For the full-plane matrix the code translates the occupied grid above an empty row, so every exterior Dirichlet edge is included and there is no symmetry assumption on the triangles. [Square-average proof](178-cut-cells.md)

A two-candidate bound here concerns candidates with the stated size prior. If only one true obstacle has a radius bound and its competitors may have arbitrary size, the established explicit two-member result uses \(2.367/k\) and the one-sided \(C^{1,\mathrm{Dini}}\) class. These arguments permit a matching pair outside the one-wave uniqueness regime. [Unrestricted-rival two-candidate theorem](231-list-two.md)

To replay both the separation test and the three-disk count from the repository root, run

~~~sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/322-three-disks.py --jobs 6
~~~
