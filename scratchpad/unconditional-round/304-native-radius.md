# One prescribed plane wave identifies a planar obstacle through \(kR=2.3005\)

A bounded planar sound-soft obstacle with one-sided Lipschitz boundary and connected exterior is uniquely determined by one prescribed incident plane wave and its exact complex far field in all observation directions whenever it fits in a closed disk of radius \(R\) with \(kR\le4601/2000\). A competing obstacle may have arbitrary size, location and number of components. The wavelength is \(2\pi/k\), so the disk spans at most \(2.3005/\pi\) wavelengths across its diameter. [Corollary 8](../../finite_list_short.pdf#page=20)

Use the polygon from the 2.30 proof, scale lengths by \(k\), and put the origin at the center of the true disk. Its third Dirichlet eigenvalue exceeds \(4097/4096\). The calculation below shows that this polygon still contains every matching obstacle when the true disk grows to 2.3005. [Polygon and spectrum](296-fitted-curve.md)

1. A support test confines all rivals to the disk of radius 32. Nine successive supporting lines give the coarse half-planes needed for the face search, with the full set certified at both 2.3005 and 2.305. [Coarse enclosure](307-coarse-supports.md)
2. At 2.3005 the 164 polar searches for the preliminary polygon \(W\) leave 126,883 cells. Their enclosures reduce to 395 closed Cartesian rectangles over the 18 faces. The outward checks on all of them put every rival strictly inside \(W\). [Face proof](306-envelope.md) · [Cartesian certificate](306-cartesian.tsv)
3. Inside \(W\), 36 rear and 21 forward tests put every rival strictly between \(x=-37763/8192\) and \(x=50063/8192\). [Axial proof and coverage check](305-axial-caps.md)
4. On this strip all 205 closed pieces of the 108-panel curved wall exclude the regular and critical contact equations at 2.3005, over every vertical offset up to \(W\). Pressure, gradient and Hessian use separate estimates for the infinite angular tail throughout. The recorded counts are 40,210 accepted spatial tiles, 252,147 curvature intervals and 67,639,762 projective nodes. The exact comparison also checks that every supporting tangent separates the larger true disk. Reflection in the incident axis gives the lower wall bound. [Transverse verifier](304-fixed-wall.py) · [Physical manifest](304-fixed-wall.tsv) · [Tail estimate](301-forward-tail.md)

Two distinct matching obstacles inside the resulting polygon would enclose a chamber with two independent real Dirichlet eigenfunctions at one and a ground state strictly below one. The polygon permits only two modes through one. The contradiction works for the stated Lipschitz class, including corners. [Chamber and contact arguments](300-lipschitz-contacts.md)

## What remains at larger radius

At 2.305 all nine coarse supports and the three central panels on \([-1/8,1/8]\) have passed. Extending the full result to that radius still requires a complete preliminary enclosure, axial supports and a transverse wall on the resulting strip. At arbitrary size the general finite-list theorem for the Dini class still leaves open whether two candidates can agree. [Central-panel proof at 2.305](308-shoulder.md) · [Previous independent reconstruction at 2.30](299-independent-audit.md)

The first command audits the transverse partition. The second recomputes its physical inequalities piece by piece.

~~~sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/304-fixed-wall.py --audit
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/304-fixed-wall.py --jobs 8
~~~
