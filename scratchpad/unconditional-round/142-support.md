# One generic pressure quadrature retains every continuation sheet

Fix one calibrated traveling-plane column in \(\mathbb R^n\), \(n\ge2\), at any positive frequency. Let \(U\) be its total germ at a real exterior basepoint, and \(U^\#(Z)=\overline{U(\bar Z)}\) its spatial reflection. For any postprocessing phase \(\alpha\in\mathbb R/\pi\mathbb Z\), start with \(a_\alpha=\Re(e^{-i\alpha}U)\) on real space. There is one countable exceptional set, depending on this germ, such that for **every** other phase:

* A real path from the basepoint permits analytic continuation of \(a_\alpha\) exactly when it permits continuation of \(U\).
* Two such paths to the same real point give equal terminal scalar germs exactly when their full terminal germs agree.
* Thus the same compact sets with connected complement are real continuation carriers for either datum, including arbitrary nonconvex carriers. This holds simultaneously for all tested sets.

The first two statements apply also to **all complex spatial paths**, comparing the holomorphic extension of the scalar to the joint pair \((U,U^\#)\). A complex path may permit \(U\) alone without permitting its reflected germ. No paths or loops need be specified before selecting the postprocessing phase.

## Countable access charts

Take a countable basis of balls in real space, or in complex space for the joint assertion. Use finite chains of overlapping balls starting with a fixed base ball; these encode all compact paths of analytic continuation by subdivision, including neighborhoods of both endpoints. A chain is successful for a germ if it extends to each successive ball and agrees on the overlaps. Ball intersections are connected. For two distinct phases the two scalar functions recover both native quadratures by a constant nonsingular real matrix on every ball. Consequently a chain on which the full pair fails can succeed for at most one scalar phase. Remove these exceptions over the countable chains.

Next consider pairs of successful full chains terminating in the same ball. If their full germ pairs differ there, at most one phase can make the scalar projections agree, by the same matrix argument. Remove these countably many additional phases. Equality of terminal germs at any point can be tested on a smaller common terminal basis ball, so this also covers returns at nonrational points and arbitrary path homotopies. On real paths, continuation of \(U\) automatically continues its real and imaginary parts and hence its reflection. Single-valued continuation on a connected open region now transfers in both directions by existence along paths and equality of endpoint determinations. For carriers choose the basepoint in the common exterior at infinity, or use a fixed distant base and the countably many successively larger real exterior base balls linked there. Adding or subtracting the known entire incident plane preserves each carrier.

## A fixed clock and variable reference direction

There is a second version. Form
\[
       a_e(x)=\Re(e^{-ik e\cdot x}U(x)),\qquad e\in S^{n-1}.
\]
For all but countably many \(e\), this scalar has the same continuation and sheet properties just stated. Only the spatial phase used to process the original datum varies. The incident direction stays fixed.

Indeed for distinct \(e_1,e_2\) the holomorphic equations are
\[
             2a_{e_j}=e^{-ik e_j\cdot Z}U+
                               e^{ik e_j\cdot Z}U^\#.
\]
Their determinant is a nonzero constant times \(D(Z)=\sin(k(e_1-e_2)\cdot Z)\). On a ball where both measured scalars extend, inversion initially gives quotients \(N/D\) with analytic numerator. They solve Helmholtz wherever reached from the original germs. After clearing \(D^3\), the differential identities hold on the entire ball by analytic uniqueness. At any zero of \(D\) they give \(2N\sum_l(\partial_lD)^2=0\). The sum equals \(k^2|e_1-e_2|^2>0\) there even in the spatial complexification, since these hyperplanes have real normals. Thus each numerator is divisible by the local defining function \(D\), and both apparent poles are removable. Iterating on the chain gives the full pair. Two coincident scalar determinations for distinct reference directions likewise determine coincident full germs. The preceding countability proof now applies to the reference directions themselves. It applies also to a fixed reference direction with a variable constant clock offset by the elementary constant-phase argument.

## Quantifying what an ordinary real quadrature can miss

Let \(C\) denote the least convex carrier of \(U\) and \(C_\alpha\) that of \(a_\alpha\), taking the empty set for an entire scalar. Least convex carriers exist: extensions off two compact convex carriers agree off their union because this exterior is connected; gluing gives extension off their intersection. Compact exhaustion yields the full intersection. For any two distinct phases,
\[
                    C=\operatorname{conv}(C_\alpha\cup C_\beta).
\]
Each scalar carrier lies in \(C\); linear inversion continues the full pair outside the hull. If one scalar is entire, all other scalar carriers equal \(C\). Otherwise write \(h_C\) for the support function. The open sets of directions \(\{\omega:h_{C_\alpha}(\omega)<h_C(\omega)\}\) for distinct phases are pairwise disjoint. In particular a fixed support plane can be missed by at most one phase.

There is a deterministic finite-phase estimate. Put \(C\subset B_R\) after translation, \(R>0\), and \(\delta_\alpha=d_H(C,C_\alpha)\) for nonempty scalar carriers. Then
\[
              \sum_{\alpha:\delta_\alpha>0}
                    (\delta_\alpha/R)^{n-1}\ \le C_n.
\]
Indeed each support-function difference is \(2R\)-Lipschitz on the unit sphere, with maximum \(\delta_\alpha\). Its strictly positive set contains the cap of Euclidean radius \(\delta_\alpha/(4R)\) about a maximizer. These caps are disjoint and have area bounded below by a dimensional constant times the indicated power. Among \(N\ge2\) distinct prescribed phases at least one consequently recovers the full convex carrier to Hausdorff error \(C'_n R N^{-1/(n-1)}\); the entire exception is already covered by the preceding exact alternative. [Least convex carrier from the exterior germ](../when-the-convex-continuation-carrier-is-common-material.md)

For the spatially demodulated scalar \(a_e\) there is **exact convex-carrier equality for each prescribed \(e\)**. This is a consequence of the axial reconstruction of [136](136-forced-segments.md). To see it, suppose \(a_e\) extends off a compact convex \(C'\); write \(t=e\cdot x\) and \(y=x-te\). Starting at either of two distant reporting planes with the known physical value \(b_e=\Im(e^{-ikt}U)\), integrate \(\partial_t b_e=\Delta a_e/(2k)\) along each axial segment missing \(C'\). The residual of the second demodulated equation, \(\Delta b_e+2k\partial_t a_e\), has zero \(t\) derivative by the continued equation \(\Delta^2a_e+4k^2\partial_t^2a_e=0\). The residual vanishes near either reporting plane. Every point outside \(C'\) is reached from at least one side because each nonempty axial section is a closed interval. In the overlap the two answers differ by a harmonic function of \(y\) on the complement of the transverse projection of \(C'\). It vanishes on the distant lines where the physical solution is known throughout the segment. Every component of that transverse complement is unbounded by convexity, giving agreement throughout the overlap. The locally open forward and backward access regions therefore glue to a single physical continuation off \(C'\). If the scalar is entire, the same argument with \(C'=\varnothing\) gives an entire total, impossible for an attainable nonempty obstacle and a traveling plane. This convex conclusion needs neither the exceptional-direction elimination nor a finite-mark hypothesis.

## What a carrier can decide about strict nesting

These results apply to the fixed measured column of an arbitrary nested or crossing pair, without first finding any accessible complex wall loop. For a generic postprocessing scalar, exhibiting a continuation carrier, a failure on a specified real access, or two unequal returning germs gives the same test for the complex field. Using many rotated scalar continuations cannot reveal an additional real singularity missing from every generic one. By contrast a false wall may be a smooth compact scalar zero surface while the companion is nonzero along it. [Compact real walls of a uniquely identifiable traveling-wave obstacle](24-phase-walls.md)

In fact every compact real-analytic outer wall already allows its **full** measured field to continue on a real collar through the wall, at every fixed positive frequency and incidence. The Dirichlet analytic boundary estimates and compactness give local full extensions; on a sufficiently narrow normal collar, they agree on overlaps by continuation from the exterior. Removing the rest of the outer solid leaves a strictly interior compact carrier. Thus even complete knowledge that the full field, with all its generic scalar determinations, has a carrier inside a proper core cannot by itself exclude a nested pair. A buried rival must additionally impose zero Dirichlet trace on its own entire material boundary. No general contradiction for that requirement follows here. [Uniform analytic wall extension on compact parameter sets](128-wall-clearance.md)
