# A five-mode enclosure gives at most two candidates at true radius 2.3675

A planar true sound-soft obstacle in a disk of radius \(2.3675/k\) has at most two matching compact one-sided \(C^{1,\mathrm{Dini}}\) solids with connected exterior, for one fixed incident plane wave at frequency \(k\). No radius or material-component count is imposed on the rivals. An enclosure with at most five Dirichlet modes through \(k^2\) gives the list bound: three distinct candidates would provide two disjoint chambers, each contributing two independent pressure quadratures and a strictly lower ground state. The remaining possible rival is not excluded. [Comparison tree](../../finite_list_short.tex) · [Original one-wave enclosure argument](231-list-two.md)

Use the seven upper normals \(v_j\) and heights \(h_j\) from the 325 enclosure, including their reflections across the incidence axis. Its polygon is \(Q\). The already certified prior is \((33/32)Q\) for a true disk of radius \(2.368/k\). Scale to \(k=1\) and define \(P\) by replacing heights \(h_j\) with \(s_jh_j\), where
\[
 s_3=129/128,\qquad s_j=513/512\quad(j\ne3).
\]
The Dirichlet count through one is at most three even and two odd modes, certified on 50,822 upper-half cells of width \(1/30\). This moves the upper face of normal \((1/8,1)\) and its reflection farther outward than the other faces. The original seven angular sectors consequently change. [Mixed polygon verifier](329-enclosure.py) · [Original wall panel certificates](327-enclosure.tsv) · [Cut-cell bound](178-cut-cells.md)

Here is the geometric condition for transferring the other certificates. At a supporting point \(z\) of a maximally dilated \(P\), choose a face \(j\) active for the new polygon and a face \(i\) active for the original polygon. Reflection of the entire scattering configuration handles the lower half-plane, since the prescribed incident wave is unchanged. Thus \(z_2\ge0\) can be assumed and upper representatives can be used for both choices. If the maximal dilation is at least one, \(v_j\cdot z\ge s_jh_j\). The support there has normal \(v_j\), so its pressure, tangency and curvature readings satisfy the original one-wave necessary conditions for this normal.

Whenever \(j\) is active for the old polygon too, the original panel certificate applies directly if its tested height is at most \(s_jh_j\). This use is pointwise: the supporting normal at \(z\) is supplied by the *new* maximizing dilation, and the old angular guards are satisfied at \(z\). If the old maximum is strictly greater than the old normalized reading of \(j\), write \(M_i=v_i\cdot z/h_i>M_j=v_j\cdot z/h_j\). The new maximum gives \(M_i/s_i\le M_j/s_j\), and \(M_j>0\) forces \(s_i>s_j\). It suffices to test the physical support conditions for the new normal \(v_j\) on
\[
 z\in(33/32)\overline Q,\quad z_2\ge0,\quad M_i\ge M_l,\quad
 M_j/s_j\ge M_l/s_l\ (0\le l<7),\quad M_j\ge s_j.
\]
It suffices to check strictly violating dilations to obtain closed containment.

The sets in this display are bounded rational intersections of half-planes. Enumerate every intersection of two independent boundary lines and test it against every inequality. A nonempty bounded planar polyhedron has a vertex; keeping even a single point or segment prevents an erroneous rejection at a degeneracy. For the factors above only the ordered pairs \((3,1)\) and \((3,2)\) survive. Both check at the larger true radius \(2.368\), on 243 and 2,376 polar boxes respectively. The analytic interval checker pads every containing guard outward before applying its strict guard predicates. All padded inputs are exactly representable binary numbers.

For points where face \(j\) is active in both polygons, the manifest covers every preliminary panel and every required final panel at the appropriate height except the two central quarters of panel 85. That panel tests face 3 for \(2\le x\le3\). Imposing both its old and its new cone, the prior enclosure, the outward height \((129/128)h_3\), and \(9/4\le x\le11/4\) gives a direct exclusion at the true radius \(947/400\) on 263 polar boxes through depth seven. The verifier checks the geometry, the inherited coverage, all three additional wall exclusions and the spectrum. The new height cannot simply be substituted while keeping all old angular guard sectors; the two cone transitions are part of the proof. [Original stage geometry](231-list-two.md) · [Saved panel coverage and its independent replay](327-enclosure-replay.py)

Run from the repository root.

~~~sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/329-enclosure.py --jobs 4
~~~

Add `--from-scratch` to recompute the coarse guards and every applicable inherited wall record at its recorded radius, as well as the three mixed-face checks and the spectral count.

## Three forward intervals at 2.368

The joint wall test with a second polygon gives a complete two-candidate proof at this radius. The three intervals below are still obligations for confining the family in the first polygon alone. [Two-polygon proof](329-enclosure-pair.md)

At true radius \(296/125\), use the upper face factors
\[
(1027/1024,\ 513/512,\ 513/512,\ 129/128,\ 513/512,\ 257/256,\ 1).
\]
The cut-cell count is at most three even and two odd modes on 38,282 upper cells at mesh \(1/26\). The five new cone transitions are \((0,1),(3,1),(3,2),(5,4),(5,6)\). Their wall tests close on 1,546, 243, 2,376, 23 and 442 boxes respectively. Those tests allow the larger forward factor \(257/256\) in the new cone inequalities. Decreasing the forward factor can only shrink the cone of each tested new face, since each of those faces has index different from zero. The verifier also checks inclusion exactly on the vertices. The middle half of panel 85 closes on 323 boxes, and the remaining quarter of panel 97 on 1,593 boxes. [High-radius replay](329-enclosure-high.py)

The remaining obligations in this calculation are forward supports on panels 38 and 40, for \(y\in[1,17/16]\), \([3/2,25/16]\), and \([25/16,13/8]\) in the upper half-plane. The following command verifies the spectral result and the other wall exclusions. Its final line reports the currently unfilled eighths, counting from zero. The optional argument `--finish` also attempts the required forward intervals and asserts success on each before printing the two-candidate conclusion.

~~~sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/329-enclosure-high.py --jobs 4
~~~
