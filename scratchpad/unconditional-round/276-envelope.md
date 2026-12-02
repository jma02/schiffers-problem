# A universal three-mode polygon at native radius 2.28

Every obstacle matching the complex one-wave far field of a true obstacle in a disk of radius \(2.28/k\) lies strictly inside the fixed polygon \(W=(69/64)Q\) in dimensionless coordinates centered on this disk, with incident wave \(e^{ix}\). Its exact Dirichlet count through one is bounded by two even modes and one odd mode. A matching obstacle can be arbitrarily located and may have any size. [Polygon and spectral count](253-three-modes.md)

## Which coarse guards persist through 2.30

The radius-32 theorem is valid through \(2.4048255\). The preliminary polygon in 262 also used a rear constraint \(-x<21/4\), whose cited certificate ends at 2.27. In the present search the rear constraint is \(-x<55/8\). Each remaining coarse half-plane is one of the final or middle supports of 186, valid through 2.30. The verifier checks the exact set difference before running the polar screen. Final strips are unbounded at the outside end. The same 164 upper/axial strips therefore cover the enlarged search. The old closed face cones and the clipping by the corresponding widened supporting half-planes still apply. Every face strictly separates the native disk. [Radial bound](184-far-guard.md) · [Coarse supporting lines](186-list-two.md) · [Dilation and polar-to-Cartesian reduction](262-envelope.md)

At native radius \(23/10\) the ordinary energy and phase-square tests through polar level six leave 124,653 cells. Snapping their Cartesian coordinate rectangles outward to multiples of \(1/1024\) and intersecting them with the supporting half-plane yields 582 initial rectangles. The rear axial face now contributes 58 rectangles. For it take \(s=-x\), \(t=y\), so the incident wave becomes \(e^{-is}\). The outgoing cosine and sine symbols acquire factors \((-1)^n\) and \((-1)^{n+1}\), respectively. Reflection of the full physical field across the horizontal axis accounts for \(t<0\). The other 17 normal directions keep the Cartesian symbols of 262. [Rear axial reflection](255-axial-caps.md) · [Verifier](276-envelope.py)

On each remaining spatial rectangle the interval verifier enforces \(U=U_\tau=0\) and \((1-\rho)U_{\tau\tau}-\rho U_v=0\) for all \(0\le\rho\le1\). The physical monopole is arbitrary. The fourth-moment interval tail beyond order 24 and all four interpolation corners enter each curvature-endpoint matrix. In homogeneous coordinates of the common monopole, a positive energy row throughout each projective box excludes that box. The prescribed multiplier triples are dyadic and enter the same optical and phase-square inequalities as in 262. [Projective test](250-forward-projective.md) · [Additional rows](276-rows.json)

## The complete 2.28 comparison

The replay uses native energy radius \(57/25\) on 157 pieces and \(23/10\) on the seven single strips with face indices 3, 4, 8, 12, 13, 15 and 16. A native obstacle fitting the smaller disk fits the larger disk with the same center, so either certificate excludes its corresponding contact. The 164 accepted runs left 67,997 polar cells for Cartesian completion, which accepted 7,587 spatial tiles and 150,697 curvature intervals. The projective searches on those accepted tiles visited 7,182,428 nodes. The released higher-radius row banks contain all rows used in the seven successful searches. Adding rows may reduce subdivision counts on replay. [Per-piece radii and counts](276-replay.tsv)

A discrepancy chamber would have \(\lambda_1<k^2=\lambda_2=\lambda_3<\lambda_4\). The centered reflection-symmetry consequence of 253 therefore gives one-wave uniqueness for that measured symmetry class through 2.28. The three-mode bound leaves the unrestricted double-second-eigenvalue case open. [Chamber and symmetry argument](253-three-modes.md)

~~~sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/276-envelope.py --jobs 8
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/253-three-modes.py --spectrum
~~~
