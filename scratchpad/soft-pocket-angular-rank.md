# A local rank test for a one-plane-wave Dirichlet discrepancy

Fix \(k>0\), \(N\ge2\), a prescribed direction \(d\), and a bounded
sound-soft obstacle \(D\) with \(C^2\) wall and connected exterior
\(E_D\). Let \(U=I_d+w\), \(I_d=e^{ikd\cdot x}\), with \(w\) outgoing.
A necessary configuration for a collision is a nonempty connected
bounded open \(W\subset E_D\) where \(U|_W\in H^1_0(W)\). Such a
component can touch the true wall. Rellich gives equality of fields
only in the unbounded common exterior; the Dirichlet discrepancy
argument takes zeros from its accessible side and from the true wall.
It does not require field equality in any hidden common-fluid pocket.

Write \(E\) for the *real* Dirichlet eigenspace of \(W\) at \(k^2\).
The usual test is \(\dim E\ge2\). Here the local behaviour of the modes
also matters. Unlike [the outgoing-completion test](soft-pocket-outgoing-completion.md),
there is no hypothesis that one of them has a known continuation. The
tests are on a proposed geometry, not additional measurements.

## Rotational derivatives must be independent at every order

Choose any origin \(o\), write \(y=x-o\), and complete \(d\) to an
orthonormal frame \(d,e_1,\ldots,e_{N-1}\). Set
\[
 X_i=(y\cdot d)\partial_{e_i}-(y\cdot e_i)\partial_d,\qquad
 X^\alpha=X_1^{\alpha_1}\cdots X_{N-1}^{\alpha_{N-1}}
\]
in this fixed order. Fix *any* open ball \(B\Subset W\) and any integer
\(p\ge0\). The real Gram matrix on \(L^2(B)\) of
\[
 \{X^\alpha v_j:\ |\alpha|\le p,\quad (v_j)\text{ a real basis of }E\}
\]
must have rank at least \(2\binom{N-1+p}{p}\). In particular at a
double eigenvalue it must have **full column rank for every \(p\)**.
In the plane the test consists just of the first \(p\) angular
derivatives and the values of both modes about any chosen centre.

Proof: the physical pair \(\Re U,\Im U\) lies in \(E\). Suppose a
real combination of its differentiated columns vanishes in \(B\).
This is \(\Re\sum_\alpha c_\alpha X^\alpha U=0\) there, with complex
constants \(c_\alpha\). Rotations commute with Helmholtz, so the
identity continues throughout \(E_D\). Every fixed rotational
derivative of \(w\) is still outgoing and \(O(r^{-(N-1)/2})\):
cut it off near the obstacle to express its far germ as the
convolution of the outgoing fundamental solution with a smooth compact
source. Simultaneous rotation of source and observation coordinates
leaves the kernel invariant; integration by parts transfers the
derivative to the compact source. The same argument works for
translations and for fixed finite words in these generators.

If the largest order with a nonzero coefficient is \(h\), the incident
sum equals \(I_d\) times a polynomial in \(y\) with leading term
\[
                 (-ik)^h\sum_{|\alpha|=h}c_\alpha
                          \prod_i (y\cdot e_i)^{\alpha_i}.
\]
Applying a rotation to polynomial coefficients does not increase
their degree; applying it to \(I_d\) supplies the displayed linear
factor. Distinct monomials cannot cancel identically. Choose a real
unit ray where this term and \(y\cdot d\) (at unit radius) are nonzero.
Along a sequence of radii the rotating incident phase makes its real
part have magnitude at least a fixed positive multiple of \(r^h\).
This contradicts the decaying scattered sum, also for \(h=0\).
Hence all coefficients vanish. Including the whole real eigenspace
instead of the physical pair cannot lower the rank.

For a smooth \(W\) the entries can be formed from **only the conormals**
of the interior modes: differentiate their interior Green formula
\(v_j(x)=\int_{\partial W}\Phi_k(x-z)\partial_\nu v_j(z)\,dS_z\)
for \(x\in B\), where \((-\Delta-k^2)\Phi_k=\delta_0\).
No outgoing/incoming decomposition on a circle just surrounding
\(W\) is used. A true Gram rank defect is an exclusion; a near-zero
singular value or a dependence on finitely many sampled points is not.

## A polynomial test that does not require invariance of the eigenspace

Write \(R_{ij}=y_i\partial_j-y_j\partial_i\). For any real symmetric
matrix \(A\) use the globally defined operator
\[
             L=-\sum_{i<j}R_{ij}^2-\sum_{ij}A_{ij}\partial_i\partial_j .
\]
For every nonzero real polynomial \(P\), the Gram matrix of
\(\{P(L)v_j\}\) on \(B\) must have rank **at least two**. In fact its
restriction to the physical two-plane is injective. For \(P\) of
degree \(h\) with leading coefficient \(c_h\), the polynomial
multiplying \(I_d\) has top term
\(c_h k^{2h}(|y|^2-(y\cdot d)^2)^h\); the constant-coefficient
second derivatives never increase degree. The same ray and decay
argument works for each nonzero real phase of \(U\).
This criterion can use a known relation on one mode at a doublet,
even if its intermediate \(L\)-iterates leave \(E\). If \(L(E)\subset E\)
then its characteristic polynomial kills *all* modes, excluding the
pocket regardless of multiplicity. [Confocal quadrics](soft-confocal-pocket-operator.md)
give an application to smooth and multiply connected discrepancies.

**Worked:** a complex traveling wave forces two independent real
families on every interior ball, not just two independent room
eigenfunctions. A relation can be checked entirely inside the room.
**What failed / remains:** a physical symmetric disk makes the odd
angular derivatives vanish on the incidence axis, even though the
full local rank is compulsory. Without an exact relation or an
independently verified rank bound one cannot exclude an arbitrary
room; the test is necessary, not sufficient.
