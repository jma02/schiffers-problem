# Six prescribed waves identify any finite selection of periodic nodal ovals

Fix \(k>0\) in the plane and let \(d_1,d_2\) be unit vectors making
an angle \(120^\circ\). Then \(d_3=d_1+d_2\) is also a unit vector.
Use the same six fixed traveling incidences \(\pm d_j\) in every
experiment. In the linear coordinates \(u=kd_1\cdot x,\ v=kd_2\cdot x\)
put
\[
 P(x)=\cos u+\cos v+\cos(u+v).
\]
The physical obstacle may be **any nonempty finite union of the positive
nodal domains of \(P(x-t)\)** for any translation \(t\in\mathbb R^2\).
The translation and the selected domains can be unknown. Its six full
complex far-field patterns identify it among *all* admissible sound-soft
obstacles, including ones of unrestricted shape, diameter and component
count. The same prescribed experiment covers arbitrarily many widely
separated or neighboring selected cells.

## Geometry of the cells

Tile the \(u,v\) plane by translates of \([-\pi,\pi]^2\) through
\(2\pi\mathbb Z^2\). \(P=-1\) on every tile edge and \(P=3\) at
the center. In the central tile write \(c=\cos(u/2)\). For
\(-\pi<u<\pi\) we have
\[
 P=2c^2-1+2c\cos(v+u/2).
\]
The zero equation is
\(\cos(v+u/2)=1/(2c)-c\). The right side is at least \(-1/2\),
and is below \(1\) precisely for \(c>(\sqrt3-1)/2\).
At such \(u\) the positive vertical slice is a single open interval:
on the circle in \(v\) it is one arc, and the tile edges are in its
negative complement. At the two endpoint values of \(u\) the two
zero graphs meet with nonzero \(u\) derivative, since \(c\) there
has nonzero derivative and \(2c^2+2c-1\) has a simple positive root.
On the two interior graphs the \(v\) derivative is nonzero.
Hence the entire zero set consists of one smooth simple oval strictly
inside each tile, with \(P>0\) in that oval and \(P<0\) in the connected
region around the ovals. The same holds after the invertible coordinate
change and translation. On each positive cell \(K\), \(P\) (or its
translate) is a positive Dirichlet eigenfunction at \(k^2\), so that
eigenvalue is its simple ground state. [Earlier standing-wave construction](../Schiffer_Ansh/scratchpad/soft-angular-slopes-reciprocity.md)

## How the six individual columns exclude every rival

By linearity their weighted sum with the known expression for \(P(x-t)\)
gives zero scattered wave for the true obstacle, because that entire
incident field already vanishes on its wall. If a rival gives the same
six columns, the same combination scatters to zero there as well.
Rellich forces the rival's boundary to lie in the zero set of
\(P(x-t)\). The argument uses the actual translation of the true
solid in the proof. The six physical directions are independent of it.

Each connected smooth rival boundary component is a whole oval.
Inclusion in the regular zero set makes it open in that oval by the
local manifold theorem and closed by compactness. The distinct ovals
are disjoint and unnested. Boundedness, connected exterior, and the
matter occupying one side of each boundary component make the rival
the union of the cell interiors belonging to a finite selection of
ovals. In particular the joint exterior of the two selections is
connected. This also follows directly by detouring paths around the
finitely many disjoint closed smooth cells.

If a cell occurs in exactly one selection, the other selection has
a physical field on its whole closure. The common unbounded exterior
reaches every point of this cell wall. Equality of any one measured
column and continuity give zero Dirichlet trace for this other
physical field around the cell. Its real and imaginary parts are two
linearly independent eigenfunctions at \(k^2\): a real relation would
continue through the connected physical exterior, contradicting the
two independent plane-wave phases and decaying scattered correction
at infinity. This contradicts simplicity of the cell ground state.
Thus all selected cells agree. General obstacles need not support a
transparent finite standing-wave sum with these nodal domains.
