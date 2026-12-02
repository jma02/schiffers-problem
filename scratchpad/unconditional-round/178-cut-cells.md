# A square cut by the polygon wall

The hexagon with vertical sides \(x=-71/16,89/16\) and oblique sides \(-5x/16+|y|=113/32\), \(5x/16+|y|=129/32\) has at most two Dirichlet eigenvalues at or below one. This is the enclosure supplied by the supporting-wall proof at \(kR=17/8\). For a distinct rival its third eigenvalue would have to be at most one. The following square-grid certificate takes account of how much of each boundary square is fluid. A second calculation uses a triangulation following the boundary exactly. [Full uniqueness proof](179-radius.md) · [Square-grid verifier](178-cut-cells.py) · [Independent triangle certificate](177-fitted-grid.md)

Extend \(u\in H^1_0(P)\) by zero to the plane. Divide the plane into squares \(Q_i\) of side \(h\), and take the mean \(m_i\) of this extension on each **full** square. Consider an oriented edge to the next square in either of the two positive coordinate directions \(e\); write its neighbor as \(Q_{i+e}=Q_i+he\). The fundamental theorem along the segments and Fubini give
\[
 h^2(m_{i+e}-m_i)=\int_P \ell_{i,e}(z)\,\partial_eu(z)\,dz,\qquad
 \ell_{i,e}(z)=|\{0\le s\le h:z-se\in Q_i\}|.
\]
The formula follows first for smooth functions and extends by approximation. The weight rises from zero to \(h\) across the first square and falls from \(h\) to zero across the next. Put \(\theta_{i,e}=h^{-3}\int_P\ell_{i,e}\). By Cauchy–Schwarz the squared difference divided by \(\theta_{i,e}\) costs at most \(h^{-1}\int_P\ell_{i,e}|\partial_eu|^2\), with zero contribution when \(\theta=0\). Since \(\sum_i\ell_{i,e}=h\) almost everywhere, summing gives
\[
 \sum_{i,e:\,\theta_{i,e}>0}\frac{|m_{i+e}-m_i|^2}{\theta_{i,e}}\le\|\nabla u\|^2.
\]
The square Neumann Poincaré inequality separately gives \(h^2\sum |m_i|^2\ge\|u\|^2-(h^2/\pi^2)\|\nabla u\|^2\). On a space of quotient at most one the map to averages is injective and the weighted grid quotient is at most \(h^2/(1-h^2/\pi^2)\le h^2/(1-h^2/9)\). Min–max transfers the count to the continuous polygon.

The verifier clips each boundary square against rational half-planes. The area and both first moments of the portion inside \(P\) give the exact tent integral on each edge. Every square with positive intersection area is kept. Edges to missing squares still contribute the squared difference to a zero neighbor. Replacing the edge weight by \(\min(16,2^{-16}\lfloor2^{16}/\theta\rfloor)\) only reduces the grid energy, and makes the matrix dyadic. The [integer residual check](163-grid.py) bounds its count at the enlarged threshold. At \(h=1/8\) there are 3,976 squares and the verified count is two. Run from the repository root:

```sh
python3 -IB scratchpad/unconditional-round/178-cut-cells.py
```

This computation bounds every open subset of the hexagon. Applying it at a higher frequency or a larger disk radius first requires a verified enclosure for all the possible rivals.
