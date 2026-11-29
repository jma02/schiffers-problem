# Two open passages around an exactly resonant insert

Take two disjoint sound-soft solids in the plane, with two passages connecting a central chamber to infinity. The rival adds the green solid in the figure. Its interior supports two independent modes at the chosen frequency. The surrounding solids simultaneously block three tests that excluded earlier candidates. A further test at the center rules out equality for this particular insert. The computed field on its boundary is appreciable. [Geometry](two-ordinary-sectors-and-a-resonant-insert.pdf) · [Geometry, rational checks and scattering solver](counterexample_offset_open_rings.py)

## The interior resonance and the obstruction at infinity

The central wall, in polar coordinates, is \(r=1+0.05\cos(9\theta)\). Take \(k^2=\lambda_2\) of its Dirichlet Laplacian. Then \(\lambda_3=k^2\) exactly. Indeed, along the deformation from the unit disk obtained by turning on the ripple, the domains lie between disks of radii 0.95 and 1.05. Disk comparison isolates the second and third eigenvalues from the first and fourth. Their joint real eigenspace carries the standard dipole representation of the dihedral group of order 18 at the disk and continuously thereafter. Its representation type is constant. A selfadjoint operator on this irreducible real two-dimensional representation that commutes with the group is scalar. Numerically, retaining 7 and 10 angular sidebands of the dipole gives \(k=3.872326586495667\) in both computations.

Complex continuation of the wall has coordinates
\[
 R(t)=1+(t^9+t^{-9})/40,\quad f=tR(t),\quad g=R(t)/t.
\]
On the physical wall \(|t|=1\), the two points \(f(t),\overline{g(t)}\) in the plane agree. A remaining zero wall would allow one to continue its zero trace along any parameter path where *both* points avoid the surrounding solids. Reaching a pole of unequal orders in these two coordinates contradicts plane-wave growth. An accessible loop with nonzero component winding can also preclude a two-dimensional eigenspace. Both effects can be tested on a candidate before interpreting its predicted far field. [Unequal pole orders](complex-wall-escape-for-the-band20-doublets.md) · [Winding and dimension](one-accessible-satellite-excludes-the-explicit-dipole-insertion.md)

## Why this radial insert still fails

At the indentation angle $\theta=\pi/9$, put $t=s e^{i\theta}$. Then $R=1-(s^9+s^{-9})/40$ has two reciprocal positive radial roots, with $s^9=20\pm\sqrt{399}$. Both projected coordinates reach the origin at either root. Along either segment from $s=1$ to its root, $0\le R\le0.95$ and $\max(s,1/s)<1.51$. Both coordinates therefore remain in the source-free disk of radius 1.8 for these walls. Both branches reach the same analytic germ at the physical origin, since that disk gives a simply connected product for the layer kernels. Their tangent ratios $g'/f'=1/t^2$ have unequal absolute values. If a nonzero analytic Helmholtz field vanishes on them, its leading homogeneous term at the origin must be harmonic. In characteristic coordinates it is $a z^m+b w^m$, and its nonzero finite tangent ratios all have the same modulus. This contradicts the two branches. Thus an exact interior doublet and geometric protection against escape and winding still leave a local obstruction on this particular algebraic curve. [Accessible branches and exact scope](finite-branches-inside-the-protected-sectors.md)

## How the two solid sectors are placed

Each sector extends radially from 1.80 to 21. On a given radius write \(b\) for half the angular separation of its two nominal passage centers, \(\beta\) for the intervening sector midpoint and \(\eta\) for the passage half-width. The sector interior is
\[
 \left(\frac{r-11.4}{9.6}\right)^{24}
 +\left(\frac{\operatorname{arg}(e^{i(\theta-\beta)})}{b-\eta}\right)^{24}<1
\]
with angles in radians. The complementary sector uses the other arc between the same passage centers. The two centers are 24° and 96° through radius 3.4, then 15° and 105° between radii 7 and 10.84. In these ranges \(\eta=0.21\). Beyond radius 17.8 they are 15° and 85°, with \(\eta=0.052\). The code interpolates the sector midpoints and angular half-spans in the intervening radial intervals with a monotone degree-seven polynomial with three vanishing endpoint derivatives. The walls are regular \(C^3\) simple curves and do not touch. Both passages remain open.

Let \(T=1.8\). On \(t=T e^{i\theta}\), write \(R=A e^{9i\theta}+e(\theta)\), with \(A=T^9/40\) and \(|e|\le B=1+T^{-9}/40\). Here \(|\arg R-9\theta|<0.204\) modulo \(2\pi\). The projected radii obey
\[
 2.199<|g|<3.311,\qquad 7.125<|f|<10.727.
\]
In these two radial bands the displayed sector equation covers every angle farther than 0.30 radians from both respective passage centers. If both projections were free, their angles would therefore be within 0.30 radians of an outer angle \(a\) and an inner angle \(b'\). All four choices satisfy \(4a+5b'=\pi\bmod 2\pi\). Yet
\[
 4\arg f + 5\arg\overline{g}=9\theta-\arg R
\]
is within 0.204 radians of zero. The total angular uncertainty is below \(9(0.30)+0.204<\pi\). Thus every point of \(|t|=T\) meets some solid in at least one projection. Reflection \(t\mapsto1/\bar t\) interchanges the projections, giving the same result at \(|t|=1/T\). Neither pole is accessible from the physical wall in this product of exteriors.

Throughout the resulting annulus both projected moduli are at most \(T(A+B)<10.727\). Each of the two connected solids contains a point of modulus 18. Every accessible loop has zero winding in each coordinate about those points. Winding is constant on a connected solid disjoint from the loop, so every component winding vanishes.

At radius 18 the free angles lie within 0.06 radians of either 15° or 85°. For each of the 17 nonidentity symmetries of the central wall, the transformed pair of centers stays at least 10° from the original pair. Since \(2(0.06)<10\pi/180\), the free angular sets are disjoint. The intersection of the native exterior with its transformed copy therefore has no path from the chamber to infinity. This also blocks the reflected-exterior test along curved paths. [Reflection criterion](a-curved-channel-test-for-a-dihedral-central-doublet.md)

These tests concern continuations available in the product of the physical projected exteriors and in the indicated real overlaps. Kernels or fields could continue farther through other analytic determinations. Passing the geometric tests alone gives no equality of measured fields.

## Physical field on the fixed insert

For a unit incident plane wave at angle 4.3941063746678735 radians, the 900- and 1,300-node combined-field solves give original wall RMS 0.2359785 and 0.2359797. The corresponding interior RMS values at \(kr=1.84\) are 2.133552 and 2.133564. The smaller-to-larger singular value ratio for its real and imaginary parts is 0.24746. The computed field is excited in two quadratures, but the wall RMS is still 11.06% of the interior RMS. This incidence was selected from 96 directions by minimizing the ratio subject to an interior amplitude and rank threshold.

Run from the repository root with NumPy and SciPy available.

~~~sh
OPENBLAS_NUM_THREADS=1 python scratchpad/counterexample_offset_open_rings.py --certify --protected 1.80 21 --gap .21 --angles 96 --nodes 900 1300
~~~
