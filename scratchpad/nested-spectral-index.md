# Strict spectral counts for a nested sound-soft collision

Let \(K\Subset D\) be nonempty admissible sound-soft obstacles in
\(\mathbb R^n\), \(n\ge2\), and let \(D\) be connected. Both exteriors
are connected. The inner solid can have several connected components
\(K_i\). At a fixed positive \(k\), suppose the two obstacles have the
same complex far-field columns \(A_j\) for prescribed traveling-wave
incidences \(d_j\). All spectral counts below are for the Dirichlet
Laplacian, with multiplicities. Write \(N_<(V),N_\le(V)\) for its
counts strictly below and at or below \(k^2\) on \(V\). Set
\(b_i=\dim\ker(-\Delta^D_{K_i}-k^2)\) and \(C=D\setminus\bar K\).

Write \(U_j\) for the physical total fields of \(K\). Let \(W\) be
the real span of their real and imaginary parts on \(C\), and set
\(h=\dim W\). In the convention \(u^s(r\omega)\sim
e^{ikr}r^{-(n-1)/2} A(\omega)\), let \(\gamma_{n,k}\ne0\) be the
coefficient in that same convention for the outgoing fundamental
solution of \(-\Delta-k^2\). Put \(B_j=A_j/\gamma_{n,k}\).
Define \(g\) to be the dimension over \(\mathbb R\) of the range
of the real-linear map

\[
 (c_j)\longmapsto
 \frac{B_c(\omega)+\overline{B_c(-\omega)}}{2},
 \qquad B_c=\sum_jc_jB_j,\qquad(c_j)\in\mathbb C^m .
\]

Then the necessary endpoint inequality is

\[
 \boxed{\displaystyle
 N_<(D)\ \ge\ N_\le(K)+N_<(C)+h-
        \min\{h-g,\min_i b_i\}.}
\]

For one prescribed traveling wave, \(h=2\) and \(g\ge1\).
Consequently a strictly nested collision requires
\(N_<(D)\ge N_\le(K)+2\). The bound improves to
\(N_<(D)\ge N_\le(K)+3\) if any \(K_i\) is nonresonant or
if \(A(\omega)\) and \(\overline{A(-\omega)}\) are linearly independent
over \(\mathbb C\). Larger values of \(N_<(C)\) further increase
both bounds. These counts allow arbitrarily large inner and outer
diameters. They are necessary conditions on proposed nested pairs.

## Which real quadratures extend across the inner walls

Let \(L=-\Delta-k^2\) and extend each \(U_j\) by zero in \(K\),
writing \(U_j^0\). Its zero Dirichlet trace gives an \(H^1_{\rm loc}\)
extension. The distribution \(S_j=LU_j^0\) is supported on
\(\partial K\), and \(U_j^0-e^{ikd_j\cdot x}=\Phi_k*S_j\) by
outgoing uniqueness. With the Fourier convention \(e^{-ik\omega\cdot x}\),
the restriction of \(\widehat S_j\) to \(kS^{n-1}\) equals \(B_j\).
The Fourier restriction of \(S=\Re\sum c_j S_j\) is exactly the
displayed real-linear map. Thus it vanishes precisely when the real
field \(w=\Re\sum c_j U_j\) extends to an entire Helmholtz solution.

Indeed an entire extension \(v\) agrees with the physical field on
the connected exterior. Then \(w^0-v\) has compact support and its
image under \(L\) equals \(S\). Its Fourier transform vanishes on
the characteristic sphere after multiplication by \(|\xi|^2-k^2\).
Conversely, when the restriction of \(\widehat S\) vanishes, the
outgoing potential \(\Phi_k*S\) has zero far field and vanishes
throughout the exterior of \(K\) by Rellich and unique continuation.
Then \(w^0-\Phi_k*S\) is an entire extension. It is real since its
imaginary part is an entire solution vanishing on the exterior.

A dependence \(w|_C=0\) already implies \(w=0\) in the connected
physical exterior of \(K\). It therefore gives an entire extension
and lies in the kernel of the real-linear map. Hence that map factors
through \(W\), and the real space of extendible quadratures in \(W\)
has dimension \(h-g\). Each such entire extension vanishes on both
walls and is a Dirichlet eigenfunction on \(D\) and on each \(K_i\).
Restriction to each is injective by continuation. In particular
\(h-g\le\min_i b_i\), and a nonresonant inner component forces
\(g=h\). Also \(g\ge\dim_\mathbb C
\operatorname{span}\{A_1,\ldots,A_m\}\), since complex linear
combinations of the map at \(c\) and \(ic\) recover \(B_c\).
At one incidence the plane wave has independent real and imaginary
parts even after adding the decaying scattered field, by continuation
to infinity. Its far field is nonzero by Rellich and its nonzero
incident boundary values. Thus \(h=2\), and \(g=2\) exactly when
the two indicated antipodal functions are complex-linearly independent.

## Counting the eigenfunctions that can glue

Equal columns imply \(U_j=0\) on \(\partial D\). Indeed the true
exterior of \(D\) is connected, is contained in the exterior of \(K\),
and supports the common field by Rellich. The physical inner field
already vanishes on \(\partial K\). Consequently \(W\) consists of
Dirichlet eigenfunctions of \(C\) at \(k^2\).

Take the direct sum of all inner modes on \(K\) with eigenvalue
\(\le k^2\), all shell modes with eigenvalue \(<k^2\), and \(W\).
Extend by zero to \(D\). Traces vanish on the interfaces, so these
functions belong to \(H^1_0(D)\). Their sum is direct, its quadratic
form for \(L\) is nonpositive, and its dimension is
\(N_\le(K)+N_<(C)+h\).

Project this space orthogonally onto the strict lower spectral
subspace of \(D\). A vector in the kernel of the projection has
nonnegative form by the spectral theorem, so it has zero form and
is a global \(D\)-eigenfunction at \(k^2\). In its split expansion
all strictly lower coefficients vanish. Its restriction to \(C\)
belongs to \(W\), and its restriction to each \(K_i\) belongs to
the corresponding \(b_i\)-dimensional eigenspace. Every one of those
restrictions is injective on the kernel by interior unique continuation
in the connected outer solid. Furthermore its restriction to \(C\)
extends to an entire Helmholtz solution. Glue its \(D\)-eigenfunction
to the corresponding physical quadrature on the exterior of \(K\),
using their exact agreement on the overlap \(C\). These two open
sets cover \(\mathbb R^n\) because \(\bar K\subset D\).
The kernel thus has dimension at most
\(\min\{h-g,\min_i b_i\}\). Rank-nullity gives the inequality.
Conversely, every entire extension supplied above restricts to a
global eigenfunction in this kernel, so its actual dimension is \(h-g\).

One may instead take **all** shell eigenfunctions at the endpoint.
Write \(b_C,b_D\) for the full endpoint multiplicities of \(C,D\).
Then
\[
 N_<(D)\ \ge\ N_\le(K)+N_\le(C)
       -\min\{b_D,\min_i b_i,b_C-g\}.
\]
Indeed the subspace of shell endpoint modes that can glue to inner
modes intersects \(W\) in dimension \(h-g\), and hence has
codimension at least \(g\) in the full shell endpoint space.
The other two bounds on loss follow by restriction into \(D\)
and into every \(K_i\). This version retains the contribution of
shell eigenfunctions independent of the physical quadratures.

This proof also permits a disconnected shell by using its full
Dirichlet direct sum and the restrictions of the same physical
quadratures. On any nonempty connected component \(C_0\), restriction
of \(W\) is injective by continuation in the exterior of \(K\).
At one incidence \(k^2\) has multiplicity at least two there and
is above the simple ground state, so \(N_<(C)\ge1\).
Connectedness of \(D\) enters when bounding the kernel from
*each* \(K_i\) separately.

## Touching nested walls

The same conclusions hold for \(K\subset D\), \(K\ne D\), whenever
\(\Sigma=\partial K\cap\partial D\) has empty relative interior in
\(\partial D\). No derivative bound on the separation of the two
walls is required. In this case \(C=D\setminus\bar K\) may have a
cusp. Physical quadratures remain continuous on its closure, vanish
on its frontier, and belong to \(H^1(C)\). For each such quadrature
\(w\), the difference of \((w-\epsilon)_+\) and \((-w-\epsilon)_+\)
belongs to \(H^1_0(C)\) by compact support in \(C\) and converges to
\(w\) in \(H^1\). Thus the variational construction still applies.

For the gluing step use the kernel eigenfunction inside \(D\) and
the corresponding physical quadrature of \(K\) outside \(\bar D\).
Both traces on \(\partial D\) vanish, giving a global
\(H^1_{\rm loc}\) field. Its normal derivatives on the two sides
agree on \(\partial D\setminus\Sigma\), where an open collar is
disjoint from \(\bar K\). The interior eigenfunction is \(C^1\)
up to the \(C^2\) boundary of \(D\), and the physical gradient
of \(K\) extends continuously to its wall, by Dirichlet boundary
regularity. Hence the normal-derivative jump is continuous on
\(\partial D\). It vanishes on a dense set and therefore everywhere.
Green's identity gives a global weak Helmholtz solution. This supplies
the entire continuation used in both counts.

There is a version even with common open wall patches. Let
\(\mathcal H_\Sigma\) be the real vector space of Fourier restrictions
to \(kS^{n-1}\) of \(f\,dS_{\partial D}\) for real continuous
\(f\) supported on \(\Sigma\). Define \(g_\Sigma\) as the real
rank of the map defining \(g\), followed by the algebraic quotient
by \(\mathcal H_\Sigma\). Both boxed and full-shell inequalities
hold with \(g_\Sigma\) in place of \(g\). Indeed the just-constructed
global piecewise field has a distributional source equal to a real
continuous conormal jump supported on \(\Sigma\). Its difference from
the zero-filled physical quadrature is compactly supported in \(\bar D\).
Applying \(L\) to such a compact difference gives zero Fourier
restriction on the characteristic sphere. Hence the real source
signature of each gluable quadrature lies in \(\mathcal H_\Sigma\).
This bounds the dimension lost in the projection by \(h-g_\Sigma\),
or \(b_C-g_\Sigma\) for the full shell trial. The quotient can have
smaller rank when open patches coincide. Empty relative interior
makes \(\mathcal H_\Sigma=\{0\}\) by continuity.

Regardless of the common-wall area, the projection to any one inner
component bounds its kernel by \(b_i\). In particular
\[
 N_<(D)-N_<(K)
 \ \ge\ N_<(C)+h+\sum_i b_i-\min_i b_i .
\]
Thus in every dimension each proper nesting of nonempty equal-data
solids with connected outer solid increases the number of strictly
subfrequency Dirichlet modes by at least three for one traveling
plane wave. A chain of \(p+1\) properly nested connected candidates
requires an increase of at least \(3p\), including when consecutive
members share open wall patches.

## The strict spectral count for intersecting obstacles

There is also a one-wave test for two obstacles with arbitrary relative position. Let \(G\) be their unbounded common exterior, and take any connected component \(H\) of \(\mathbb R^n\setminus\overline G\). Work with the Dirichlet form on \(H^1_0(H)\). Fix one obstacle \(D_i\), denote its connected material components in \(H\) by \(P_1,\ldots,P_t\), and let \(X_1,\ldots,X_\ell\) be the connected components of \(H\cap E_i\). A connected material component that meets \(H\) lies wholly in it because it is disjoint from \(\overline G\). In the following count assume \(t,\ell\ge1\), write \(P=\bigcup_jP_j\), and let \(b_j=N_{=}(P_j)\). An equality of one prescribed column forces
\[
 \boxed{\displaystyle
 N_<(H)-N_<(P)\ \ge\
 \sum_{a=1}^{\ell}\bigl(N_<(X_a)+2\bigr)+\sum_{j=1}^t b_j
                -\min(2,b_1,\ldots,b_t)
 \ \ge\ 3\ell.}
\]
In particular, suppose both obstacles are connected, their interiors overlap, their common exterior is connected, and neither contains the other. In this case \(H=\operatorname{int}(\overline D_1\cup\overline D_2)\) is connected, as the regularization of the connected open union. Equality would require
\[
 N_<(H)\ \ge\ 3+\max\{N_<(D_1),N_<(D_2)\}.
\]
Thus a strict count difference of at most two on **either** side distinguishes these two obstacles by every single traveling wave at the stated \(k\), whatever their size. For a general pair the boxed componentwise statement uses the filled union, which includes bounded common fluid pockets.

To prove the bound, the total field of \(D_i\) vanishes on the frontier of each \(X_a\). On its own wall this is the Dirichlet condition. At a point of that frontier in \(E_i\), the point lies on the frontier of \(G\) and hence on the other wall. Equality in \(G\) and continuity give the zero value. Truncation gives \(H^1_0(X_a)\) for its two real phases. They are independent on each \(X_a\) by continuation in the connected physical exterior and the nondecaying sine and cosine incident parts. Hence \(N_<(X_a)\ge1\), since the connected ground state is simple. Each such component has a positive lower area or volume bound by Faber–Krahn, so \(\ell\) is finite.

In \(H^1_0(H)\) use zero extensions of the inner modes at or below \(k^2\) on every \(P_j\), all strictly lower modes on each \(X_a\), and the two physical phases at \(k^2\) on **each \(X_a\) separately**. Independent coefficients on different chambers are permitted. All supports are disjoint in measure between pieces. Their nonpositive form subspace has dimension
\[
 N_\le(P)+\sum_a (N_<(X_a)+2).
\]
A vector in the kernel of its orthogonal projection to the strict lower modes of \(H\) is an \(H\)-eigenfunction at \(k^2\). Its strictly lower modes on all pieces vanish by the form identity. Restriction of this kernel to *any* one piece is injective by interior unique continuation on connected \(H\). Restriction to \(X_a\) has image of dimension at most two, and restriction to \(P_j\) has image of dimension at most \(b_j\). Subtracting the smallest of these bounds proves the claim. The argument uses no boundary derivative on the filled hull.

The amount lost in this projection can itself be characterized for a specified pair. For each \(P_j\) take real coordinates in its endpoint eigenspace. For each \(X_a\) take the two physical phase coordinates. On every internal interface, require equality of the normal derivatives from the two pieces, using the same normal. These are linear equations on \(\sum_j b_j+2\ell\) real coefficients. Their simultaneous nullity equals the dimension lost. Indeed, the value traces already vanish. At any interface point in \(H\), the physical wall of \(D_i\) is smooth, with exactly one \(P_j\) and one \(X_a\) on the two sides in a small ball. Matching first derivatives makes the joined field a weak eigenfunction locally. Off the interfaces it solves the equation on each piece. Compactly supported tests in \(H\) and density in \(H^1_0(H)\) give the global weak equation. Conversely an eigenfunction is analytic in the interior of \(H\) and has matching derivatives there. Since the coefficient space is finite-dimensional, finitely many point evaluations on the internal interfaces attain the full equation rank. This is a pairwise criterion from the one physical wave and the ordinary interior modes of the proposed materials. It supplies no exterior continuation at a prescribed collision for which all these tests admit the requisite spectral counts.

For a criterion with no ordering or connectivity requirement on the pair, put \(H_*=\mathbb R^n\setminus\overline G\). Let \(L_i\) be the number of components of \(H_*\cap E_i\) and let \(e_i\) count the components of \(H_*\) containing no material of \(D_i\). An equal column requires, on both sides,
\[
 \begin{aligned}
 N_<(H_*)-N_<(D_i)&\ge 3L_i-2e_i,\\
 N_\le(H_*)-N_\le(D_i)&\ge 3L_i .
 \end{aligned}
\]
Indeed a component of \(H_*\) with no material of \(D_i\) is entirely in \(E_i\). It is a single discrepancy chamber with one strictly lower mode and a physical doublet. A component occupied by material alone contributes equally to the two counts. Sum the boxed bound over the components containing both material and fluid. For the nonstrict count, use the full nonpositive trial subspace without subtracting any projection loss. At least one \(L_i\) is positive for two distinct regular open obstacles, since one of their open differences contains a ball. Consequently an unequal pair costing at most two additional modes at or below \(k^2\) in the filled union relative to **each** individual solid is distinguished by every prescribed single traveling wave. Eigenvalues deep inside large common material enter both sides of this comparison.
