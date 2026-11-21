# Low-frequency outer containment for an arbitrary hard reference in 3D

The zero-mean test from the [hard-ball experiment](hard-ball.md) gives a
shape-independent *argument*, though not a shape-independent frequency
threshold. For **each fixed admissible sound-hard \(D\subset\mathbb R^3\)**
there is \(k_0(D)>0\) such that, at any one \(0<k<k_0(D)\) and for **any
one incident direction**, every hard obstacle with the same far field is
contained in \(D\). The rival is not assumed small or close to \(D\).
This is a one-sided result: a strictly smaller rival is not excluded by
this argument applied only to the reference.

## A uniform-in-incidence estimate

Take \(\bar D\subset B_b(0)\). Let \(S_k\) be the single-layer potential
on \(\partial D\) with kernel \(e^{ik|x-y|}/(4\pi|x-y|)\), and \(K'_k\)
the adjoint double-layer boundary operator. With the exterior normal in
the PDF, \(\partial_\nu^+ S_k=-I/2+K'_k\). At \(k=0\) this latter operator
is invertible on \(C(\partial D)\). Indeed \(K'_0\) is compact: the
\(C^2\) surface gives \(|(x-y)\cdot\nu(x)|=O(|x-y|^2)\) locally, so
cutting out the diagonal in its weakly singular kernel gives a norm limit
of compact operators. A null density would give a decaying harmonic
potential with zero exterior normal derivative, hence zero in the connected
exterior by Green's identity. Continuity and interior Dirichlet uniqueness
then give zero in each component of \(D\); the derivative jump gives zero
density. Fredholm's alternative applies.

The \(K'_k\) kernel is the static kernel times
\((1-ik|x-y|)e^{ik|x-y|}\), uniformly \(1+O_D(k^2|x-y|^2)\) on the
boundary. Hence the inverse stays bounded for small real \(k>0\). Solve
for the density with datum \(-\partial_\nu e^{ikx\cdot d}\), of magnitude
at most \(k\). Then \(\|\varphi\|_\infty\le C_D k\), independently of \(d\),
and the scattered field is \(s=S_k\varphi\). In particular
\[
 \sup_{x\in E_D}|s(x)|\le C_D k,\qquad
 \sup_{|x|\ge 1/k}|\nabla s(x)|/k\le C_D k^2
 \quad(kb<1/2).
\]
For the first bound, \(\int_{\partial D}|x-y|^{-1}ds_y\) is uniformly
bounded, including the boundary limit, by the surface-area estimate in
local charts. For the second, \(|x-y|\ge1/(2k)\) there and the differentiated
kernel is \(O(k/|x-y|+|x-y|^{-2})=O(k^2)\). Constants in these estimates
are for the fixed surface; they have not been bounded over the full class.

## Apply the estimate to arbitrary rivals

Choose \(k_0(D)\) so the second bound is below one and the first below
\(\cos 1\). The two supporting normals \(d,-d\) in the
[hard enclosure argument](hard-support.md) now put every matching rival
in the slab \(|kx\cdot d|\le1\). On the part of this slab exterior to \(D\),
the reference total field has \(\Re u\ge\cos 1-C_D k>0\). If any rival
protruded outside \(D\), the resulting nonempty bounded comparison
component in \(E_D\) would lie in this slab and have \(\int u=0\) by the
Neumann test with \(1\). This is impossible. The empty reference is
also distinguished immediately since a plane wave cannot satisfy
Neumann on an entire nonempty boundary.

Consequently for **two fixed obstacles** one wave distinguishes them at
every \(k<\min(k_0(D_1),k_0(D_2))\), by containment in both directions.
This is not a uniform small-\(k\) uniqueness theorem on an unrestricted
class: a hypothetical rival may change with \(k\). The ball experiment
gets further inward precisely because it controls the reference field
*across* the true boundary; the small exterior layer estimate here does not.
