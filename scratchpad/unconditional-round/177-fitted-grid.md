# A boundary-fitted eigenvalue certificate for the radius-17/8 hexagon

In units \(k=1\), the open hexagon
\[
   -71/16<x<89/16,\qquad |y|-5x/16<113/32,\qquad
                              |y|+5x/16<129/32
\]
has at most two Dirichlet eigenvalues at or below one. The certificate uses 8,664 triangles and 12,882 interior edge averages. Once the supporting contacts place every matching obstacle inside this polygon, its spectral count excludes a distinct match. The calculation below independently verifies the spectral part and accepts general bounded convex polygons with rational facets. [Boundary-fitted verifier](177-fitted-grid.py) · [Combined radius verifier](179-radius.py)

## Interpolation by edge means

Form a fan of triangles from an interior point to the vertices and subdivide each fan triangle into \(N^2\) congruent triangles. Write \(h\) for the maximum small-triangle diameter, and \(Iu\) for the affine interpolant on each triangle with the same three edge means as \(u\in H^1_0(P)\). It belongs to the Crouzeix–Raviart finite element space with zero boundary edge means. On each triangle \(T\), the interpolant error \(e=u-Iu\) has zero edge integrals, and thus \(\int_T\nabla e=0\) by integration by parts. The broken gradients of \(e\) and \(Iu\) are orthogonal.

Let \(c\) be the triangle centroid. Since \((x-c)\cdot\nu\) is constant on each edge, the divergence theorem gives \(2\int_T e=-\int_T(x-c)\cdot\nabla e\). Writing \(\ell_i\) for the side lengths, barycentric integration gives \(\int_T |x-c|^2/|T|=(\sum_i\ell_i^2)/36\). Cauchy–Schwarz therefore bounds the squared norm of the mean of \(e\) as a constant function by \((h^2/48)\|\nabla e\|_T^2\). The mean-zero remainder costs at most \((h^2/\pi^2)\|\nabla e\|_T^2\) by the convex Poincaré inequality. Adding these two orthogonal parts gives \(\|e\|^2<h^2\|\nabla_h e\|^2/8\) when the error is nonzero. [Payne and Weinberger](https://doi.org/10.1007/BF00252910)

For the \(j\)-th continuous and discrete eigenvalues one obtains
\[
                 \lambda_j(P)\ \ge\ (1/\lambda_{j,h}+h^2/8)^{-1}.
\]
In the first \(j\) continuous eigenspace span choose a nonzero \(u\) for which \(Iu\) is mass-orthogonal to the first \(j-1\) discrete eigenvectors. Then
\[
  \|u\|\le \lambda_{j,h}^{-1/2}\|\nabla_h Iu\|
         +(h/\sqrt8)\|\nabla_h e\|
   \le (1/\lambda_{j,h}+h^2/8)^{1/2}\|\nabla u\|.
\]
This also covers \(Iu=0\). Thus a discrete eigenvalue count through \(t=(1-h^2/8)^{-1}\) bounds the continuum count through one when \(h^2<8\) and the first discrete eigenvalue above \(t\) exists. For the general case in which all discrete eigenvalues are counted, any additional continuous trial can be taken in the kernel of \(I\); the error estimate then gives Rayleigh quotient at least \(8/h^2>1\). Guaranteed eigenvalue bounds from this nonconforming projection are established in the finite element literature with sharper interpolation constants. [Carstensen and Gedicke](https://www.math.hu-berlin.de/~cc/cc_homepage/download/2014-CC_JG-Guaranteed_lower_bounds_for_eigenvalues.pdf)

## Exact assembly and inertia bound

The local shape function for edge \(i\) is \(1-2\lambda_i\), where \(\lambda_i\) is the opposite barycentric coordinate. Consequently the local mass matrix is diagonal, with entries \(|T|/3\). For consistently oriented edge vectors \(s_i\) the local stiffness is \(s_i\cdot s_j/|T|\). The latter is unchanged by the translations, uniform scalings and central reflections producing all the small triangles in a fan sector. Polygon intersections, diameters and all local matrix entries are rational.

Multiply the matrix \(A-tM\) by \(S=2^{62}\), rounding each local coefficient downward to an integer before assembly. This gives at most six units of absolute row-sum error for each interior edge, since the edge meets precisely two triangles. Subtract \(2^{28}\) from each diagonal entry. The verification then performs symmetric elimination, choosing a remaining row of minimum graph degree. With integer pivot \(p\) and off-diagonal column \(v\), it subtracts \(\lfloor v_jv_l/p\rfloor\) from each trailing entry in the affected neighbor set. This differs from an exact Schur update by less than one integer unit per updated entry, even for a negative pivot.

Equivalently, at each step extract the exact rank-one form \((p,v)(p,v)^T/p\). The rounding discrepancy stays on the original trailing coordinates. Repetition expresses the initial shifted matrix as a unit-triangular congruence of the successive pivots plus the sum of these embedded local errors. The verifier accumulates at each touched row the number of neighbors in that step. The maximum final row bound, including the assembly error, is checked strictly smaller than the subtracted diagonal margin. Hence the exact \(S(A-tM)\) exceeds the matrix with the pivot inertia as a quadratic form. The number of nonpositive exact eigenvalues is at most the number of negative pivots.

Run from the repository root with

~~~sh
python3 -IB scratchpad/unconditional-round/177-fitted-grid.py
~~~

The default \(N=38\) gives two negative pivots on the stated hexagon. For checks with known spectra, the same code at \(N=12\) gives counts 0, 1 and 3 for Dirichlet squares of sides 2, 5 and 8, respectively.
