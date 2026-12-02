# How much the two-mode enclosure can widen near the rear wall

Use dimensionless lengths, and let \(Y\) be the centered physical spline from the [2.23 proof](245-translated-enclosure.md). The two possible translations there require an upper and a lower graph. A future proof can widen one graph on a short interval without admitting a third Dirichlet mode. The following are rigorous counts on outer enclosures. The original axial endpoints are retained.

| Interval in \(x\) | Height added | Sides raised outwards | Spectral count through one | Grid cells |
| --- | ---: | --- | --- | ---: |
| \([-21/8,-19/8]\) | \(1/8\) | One | At most two | 33,646 |
| \([-11/4,-9/4]\) | \(1/16\) | One | At most two | 33,647 |
| \([-3,-2]\) | \(1/32\) | One | At most two | 33,649 |
| \([-21/8,-19/8]\) | \(1/16\) | Both | At most two even and zero odd | 16,823 upper |
| \([-11/4,-9/4]\) | \(1/32\) | Both | At most two even and zero odd | 16,823 upper |

A row permits any smaller increase supported inside its stated interval. In particular, a smooth shoulder can occupy part of the interval. The local lifting test at \(kR=2.235\) needs extra height of order \(0.027\) at the left-hand jet of \(x=-5/2\). This fits several certified rows. It remains to place every rival in such an enclosure at that larger radius, including locations where the supporting curve returns to its original height.

To build the comparison, use the upper tangents to \(Y\) at every physical cut and at the multiples of \(1/8\) from \(-38/8\) through \(46/8\). Concavity puts the unperturbed graph below these tangents. Away from the indicated interval intersect their hypographs with the original polygon \(Q\). Inside it add the stated height to the tangents and intersect with \(W=(33/32)Q\). Exact evaluation of each quadratic panel at its endpoints and stationary points checks that the raised physical curve stays below every face of \(W\). The resulting section heights dominate those in the table. A vertical jump at an end of the interval is allowed.

Each interval endpoint lies on a grid line of the mesh \(1/24\). The upper cell moments are therefore the original moments outside that column range and the raised moments inside. Their common edges have zero area. For two raised sides, the even sector already has at most two modes by inclusion in \(W\); the program checks the odd sector directly. For one raised side, reflect the original lower cells, transform their local vertical moments by \(m_y\mapsto A-m_y\) with cell area \(A\), and append the raised upper cells. A whole-grid translation takes the assembled domain away from the implementation's symmetry seam. There are then no seam terms and the ordinary full-domain inertia bound applies. The cut-cell energy comparison uses the zero extension of a Dirichlet test function to the grid, so it also applies to this domain with stepped edges. [Cut-cell inequality](205-symmetric-count.md) · [Rational construction and verifier](252-local-spectral-room.py)

For the first and last rows respectively run the following from the repository root.

```sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/252-local-spectral-room.py --one-side -- -21/8 -19/8 1/8
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/252-local-spectral-room.py -- -11/4 -9/4 1/32
```
