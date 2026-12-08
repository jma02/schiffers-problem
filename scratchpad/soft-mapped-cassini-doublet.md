# An analytic non-lemniscate with positive Schwarz capacity and an exact doublet

The [mapped-pocket theorem](soft-mapped-pocket-angular-type.md) tests a
polynomial image of a lemniscate lobe, not just a relabelled rational
lemniscate. For instance take \(P(q)=q^2-a^2,\ 0<a<1\), and map its
unit sublevel by \(F(q)=q+\epsilon q^2\) for sufficiently small
nonzero real \(\epsilon\). The map embeds a neighbourhood of the
closure by the divided difference \(1+\epsilon(q_1+q_2)\).
No open arc of the image oval lies on \(\{|L(z)|=1\}\) for any
nonconstant rational \(L\). Indeed put \(B=L\circ F\). The complex
curve \(h^2=a^2+1/P(q)\) is irreducible (simple poles at \(\pm a\)
prevent a square). A unit-level arc forces \(B(q)B^*(h)=1\) as a
meromorphic identity on its normalization. Switching \(h\) to \(-h\)
shows \(B\) is even. But \(F(-1/\epsilon-q)=F(q)\) already, so
\(B\) has a nonzero translation period. A rational function with
such a period is constant, a contradiction.

Here is a different explicit family for which the Dirichlet
multiplicity test is **exactly** inconclusive. Fix \(0<e<1/4\) small,
and let \(W_e\) be the component of \(\{|P_e(q)|<1\}\) containing
0, where \(P_e(q)=q+e q^2\). Set
\[
  f_e(t)=\frac{2t}{1+\sqrt{1+4et}},\quad
  F_s(q)=q+s q^3,\qquad
  G_{e,s}(t)=F_s(f_e(t)).
\]
Use the square root near \(+1\). This branch embeds a neighbourhood
of the closed disk onto a neighbourhood of \(\bar W_e\), since
\(P_e\circ f_e=t\) and the critical value \(-1/(4e)\) is outside.
For small real \(s\), \(F_s\) likewise embeds there by its divided
difference. The image \(\Omega_{e,s}=G_{e,s}(\mathbb D)\) is
strictly convex for small parameters by \(C^2\) closeness to the disk.

## Pin the dipole without removing the branch

The domains are symmetric about the real axis. In the even and odd
subspaces separately the two eigenvalues near
\(j^2=j_{1,1}^2\) are simple at the disk. They continue analytically
in real \((e,s)\): on the disk the energy is unchanged and the mass
weight is \(|G'_{e,s}|^2\), positive and real analytic in these
parameters. The spectral gaps to other modes persist. Denote the
odd eigenvalue minus the even one by \(D(e,s)\).

At the disk, displacing its conformal embedding by \(v(t)=t^3\) has
normal speed \(\cos 2\theta\). The squared normalized conormals
of the even and odd modes are \(2j^2\cos^2\theta/\pi\) and
\(2j^2\sin^2\theta/\pi\), by the radial Bessel norm or the disk
Rellich identity. The Hadamard formula gives \(D_s(0,0)=2j^2\).
It is important to check that the control \(s\) actually has to be
nonzero. Compare \(G_{e,0}\) to the genuine circle embedding
\(M_e(t)=t/(1+e t)\). Uniformly analytically on a disk of radius
slightly larger than one,
\[
   f_e=t-et^2+2e^2t^3+O(e^3),\qquad
   M_e=t-et^2+e^2t^3+O(e^3).
\]
The shifted disk defined by \(M_e\) has exactly zero splitting at
every \(e\); its centre lies on the same reflection axis.
Interpolating between \(M_e\) and \(f_e\) and differentiating in
the displacement gives \(D(e,0)=2j^2e^2+O(e^3)\): the normalized
displacement tends to \(t^3\) with \(O(e)\) error and the two simple
parity eigenvalue derivatives vary analytically near the disk.
Equivalently introduce an independent parameter \(b\) multiplying
\((f_e-M_e)/e^2\), an analytic map-germ also at \(e=0\), then evaluate
the Taylor expansion at \(b=e^2\).
The implicit function theorem now gives
\[
                      s(e)=-e^2+O(e^3),\qquad D(e,s(e))=0 .
\]
For every sufficiently small positive \(e\) this is a nonzero
control, and the second and third eigenvalues coincide with
multiplicity exactly two. For any prescribed \(k>0\) dilate by
\(\sqrt{\lambda_2}/k\) to put the doublet at \(k^2\); this composes
the image polynomial with a nonzero dilation and changes none of
the geometric exclusions.

## No rational level arc and no vanishing-capacity cut

Write \(s=s(e)\ne0\). If a rational function \(L\) has constant
unit modulus on an image wall arc, \(B(q)=L(F_s(q))\) obeys
\[
                       B(q)B^*(h)=1,\qquad P_e(q)P_e(h)=1 .
\]
The quadratic in \(h\) is irreducible over \(\mathbb C(q)\), since
the discriminant \(1+4e/P_e(q)\) has simple poles. Thus the identity
holds on the entire irreducible normalized curve and is invariant
under its deck change \(h\mapsto c-h,\ c=-1/e\). As the projection
to \(h\) is nonconstant and \(c\) is real this gives \(B(c-q)=B(q)\).
Postcompose \(L\), if necessary, by a fractional linear map sending
its value at infinity to infinity, preserving this last invariance.
For nonconstant \(L\), its leading term at infinity is then
\(\ell z^m,\ m>0\). Consequently \(B\) has a pole of order \(3m\)
there and has **zero** coefficient of \(q^{3m-1}\), since \(F_s\)
has no quadratic term. Invariance about \(c/2\) forces \(3m\) to
be even and also \(3mc=0\) by comparing the next coefficient,
impossible. In particular this excludes every *local* rational-level
description of an open arc, not only global representations of the
filled domain.

For the [Schwarz-carrier invariant](soft-pocket-schwarz-capacity.md)
use the disk coordinate \(t\). The wall Schwarz germ is
\[
       S(G_{e,s}(t))=F_s(h),\qquad
       h=\bigl(-1\pm\sqrt{1+4e/t}\bigr)/(2e).
\]
Its monodromy is nontrivial around either of \(0,-4e\) alone:
\(F_s(h)\not\equiv F_s(c-h)\), by the odd cubic leading degree.
For any compact carrier \(K\Subset\Omega_{e,s}\), the pulled-back
cut \(\tilde K=G_{e,s}^{-1}K\) must meet **each** vertical chord of
the disk at abscissa \(u\in(-4e,0)\). Otherwise close that chord
on its right by the wall collar; a slight inset loop avoids the cut
and encloses just 0, contradicting single-valued continuation of
the germ from the wall. The cut need not have connected complement.
For every smooth compact test \(\phi\ge1\) near \(\tilde K\),
each of those **entire vertical lines** costs at least 2 in
\(\int(\phi^2+|\partial_y\phi|^2)\,dy\), by integrating
\(2|\phi\partial_y\phi|\) on each side of a maximum. Thus
\({\rm Cap}(\tilde K)\ge8e\).
If \(\psi\) tests \(K\), pull it back by \(G_{e,s}\) and multiply
by a fixed smooth cutoff equal to one on the closed disk and
supported in a slightly larger disk of univalence. The new squared
\(H^1\) norm is bounded by \(C_G\|\psi\|_{H^1}^2\), by change of
variables and the bounded nondegenerate Jacobian. It follows that
\(b(\Omega_{e,s})\ge 8e/C_G>0\), uniformly over all its carriers.
This is a lower bound, not a converse to the capacity obstruction.
The oval is not an ellipse either: at \(q=0\) on the complexified
wall, \(z=F_s(q)\) is finite and \(w=F_s(h)\) has a pole. A
noncircular ellipse has a nonzero constant \(w^2\) coefficient in
its quadratic equation in \(z,w\) and admits no such end; a circle
already is a rational level.

Thus the **same fixed** analytic oval passes both the exact
multiplicity and positive-capacity necessary tests and has no rational
lemniscate arc, but the [physical growth theorem](soft-mapped-pocket-angular-type.md)
rules it out at every frequency and incidence. The disk-pencil
calculation in `soft_mapped_pocket_control.py` is an independent
check of the splitting, not the existence proof. For \(e=0.085\)
it gives \(s/e^2=-1.02897,-1.02908\) in two increasing bases,
against the rigorous limiting coefficient \(-1\).
