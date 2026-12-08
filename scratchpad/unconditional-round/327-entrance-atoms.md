# How much extra incoming atomic mass a flat entrance requires

Fix a planar wavenumber \(k>0\). Suppose two nested sound-soft obstacles have equal full far fields for an incident finite complex angular measure \(\mu\). The larger wall contains a straight open segment on \(x=T+s\tau\), with \(|\tau|=1\). Assume the component of this line outside the smaller solid that contains the segment extends to infinity in at least one direction. A line missing the smaller solid satisfies this assumption. Let \(\rho\) reflect directions across \(\mathbb R\tau\). Then every nontangent direction \(\omega\) obeys the exact atom identity
\[
 e^{ik\omega\cdot T}\mu\{\omega\}
 + e^{ik\rho\omega\cdot T}\mu\{\rho\omega\}=0.                    \tag{1}
\]
A tangent direction carries no atom. This applies with an arbitrary diffuse component, including singular continuous measures. For a rectangle with a strictly buried smaller solid and an oblique prescribed atom of coefficient one, the other three directions in its rectangular reflection orbit must each carry an atom of modulus one. Thus the additional illumination has total variation at least three. This cost is sharp for suitable rectangles. Two accessible faces with irrational angle in units of \(\pi\) exclude every atom, since two reflections generate an irrational rotation and all elements of its infinite orbit would carry equal positive mass in total variation.

Indeed the smaller total vanishes on the segment by the measured equality, and along the full connected free interval by real analyticity. On its unbounded ray the outgoing wave decays to zero. The restriction of the incident wave there is the Fourier transform of the pushforward of \(e^{ik\omega\cdot T}d\mu\) by \(\omega\mapsto k\omega\cdot\tau\). Its Cesàro average against \(e^{-ias}\) converges to zero on that ray. Integrating the exponential first and applying dominated convergence identifies the same limit as the pushforward atom at \(a\). Each interior projection value has the two preimages in (1), and each endpoint has just one. A single sine product on a wavelength lattice, normalized so its positive-positive atom has coefficient one, attains the rectangular cost on strictly nested squares and has zero scattered field on each. These arguments use the original field. In particular a single traveling plane separates any such pair.

## Exact symmetry of the entire illumination

In fact the whole incident wave is odd across each accessible line, after reflection in the **affine** line in physical coordinates. To see this, let \(S\) be that reflection and \(U=P+w\) the smaller total. The solution \(U+U\circ S\) has zero Dirichlet and normal data on the free segment. It vanishes on a neighborhood and then on the unbounded common exterior of the smaller solid and its reflection: the escaping line interval connects that neighborhood to infinity while missing both. Hence the entire solution \(P+P\circ S\) is outgoing at infinity, being equal there to \(-w-w\circ S\). It vanishes identically. Fourier uniqueness gives the reflected measure identity underlying (1) on all Borel sets. The scattered solution is also odd on the unbounded common exterior.

Two accessible parallel faces at distance \(h>0\), with unit normal \(\nu\), therefore force \(P\) to be periodic by translation \(2h\nu\), and force its angular measure to be supported on the finite planar set
\[
 \{\omega\in S^1: kh\,\nu\cdot\omega\in\pi\mathbb Z\}.
\]
The same periodicity holds for \(w\) outside a sufficiently large ball by composing its two reflection identities. Its far field consequently vanishes away from this finite set, hence everywhere by continuity. Rellich uniqueness gives \(w=0\) throughout the smaller exterior. An irrational pair of accessible nonparallel faces in fact excludes **every nonzero incident measure**. Translate their intersection to the origin. The entire illumination is invariant under their product rotation, hence by density under all rotations about the origin. Oddness across either line then makes it identically zero.

## A sharp mass cost under weak angular resolution

For returning illuminations on rectangular enclosures with axes fixed, suppose \(\mu_j\{d\}=1\) and \(\mu_j\to\delta_d\) weak-*, for a fixed \(d=(a,b)\) in the open first quadrant. The smaller obstacles are compactly buried. Then
\[
                  \liminf_j\|\mu_j\|_{\rm TV}\ge 4(1+2/\sqrt3).
                                                                    \tag{4}
\]
Positions and dimensions of the rectangles may vary. Such a sequence exists precisely when \(a^2/b^2\) is rational; in that case (4) is sharp for the fixed direction and axes. All four first-quadrant reflections of their measures have equal variation. The elementary cost of three extra atoms on a single rectangle leaves out the mass needed to cancel them at finite angular resolution.

Let \(T\) be the lower left corner in units \(y=kx\), varying with \(j\), and select a continuous \(0\le\chi\le1\) supported strictly in the first quadrant, equal to one at \(d\). For \(\omega=(a',b')\) set \(X=e^{2i(a'-a)T_x}\), \(Y=e^{2i(b'-b)T_y}\). The four moments against \(1,X,Y,XY\) of \(\chi\mu_j\) tend to \(1,0,0,0\). For the last three, each is the reading of the reflected test function against \(\mu_j\), up to a constant of modulus one depending on \(j\), by the exact odd symmetries. Those three fixed reflected tests vanish at \(d\). Subtracting the atom at \(d\) gives limiting moments \(0,-1,-1,-1\). On the unit torus the polynomial \(-1/2+X+Y+XY\) has sup norm \(3\sqrt3/2\): first maximize over \(Y\), then maximize \(\sqrt{5/4-c}+\sqrt{2+2c}\) over \(-1\le c=\Re X\le1\), where the maximum occurs at \(c=1/2\). Its limiting reading is \(-3\), so the extra variation in this quadrant has liminf at least \(2/\sqrt3\). Adding its calibrated mass and summing the four disjoint quadrants proves (4).

For sharpness choose \(d=(3/5,4/5)\), the three directions \(d_l=(a_l,b_l)\) obtained by rotating it by \(2\arctan(l/M)\), \(l=-1,0,1\), and \(T=M(-5\pi/48,-25\pi/36)\). Use the standing waves \(V_l\) and nested lattice squares constructed below. Assign positive-positive coefficients \(c_0=1,\ c_{1}=i/\sqrt3,\ c_{-1}=-i/\sqrt3\). At the two extra directions both \(X\) and \(Y\) tend to \(e^{il\pi/3}\). Their combined limiting readings at \(1,X,Y,XY\) are \(0,-1,-1,-1\), since \(\sin(\pi/3)=\sin(2\pi/3)=\sqrt3/2\). Thus the full four cluster masses tend to \(1,0,0,0\), including the harmless unit carrier factors on the three vanishing clusters. The measures converge weak-* to \(\delta_d\), have its prescribed coefficient exactly one at every stage, and have total variation exactly the right side of (4). Rotation realizes the example for any prescribed laboratory direction, with the rectangular axes chosen accordingly.

For the fixed-axis classification, the two parallel-face quantizations force \(u=a'/a,\ v=b'/b\) to be rational for every active direction. Hence \(c u^2+v^2=c+1\), with \(c=a^2/b^2\). For irrational \(c\) the only options have \(u^2=v^2=1\). The three reflected coefficients then all have modulus one on three fixed distinct directions and cannot tend weak-* to zero.

For rational \(c>0\), take the second intersection of the rational line \(v=1+m(u-1)\) with the same conic:
\[
              u(m)=1-\frac{2(c+m)}{c+m^2},\qquad v(m)=1+m(u(m)-1).
\]
At \(m=-c\) this is \((1,1)\), and both derivatives are nonzero. Use the three directions \((a\,u(-c+l/M),b\,v(-c+l/M))\), \(l=-1,0,1\). Choose separate large axis periods that are integer multiples of \(\pi/a,\pi/b\), respectively, clearing all denominators of the corresponding \(u\)'s and \(v\)'s. They give inner and outer nested lattice rectangles by the construction below, with the two periods in place of \(L\). With \(\dot a=a u'(-c)\), \(\dot b=b v'(-c)\), choose \(T=M(t_x,t_y)\) with \(2t_x\dot a=2t_y\dot b=\pi/3\) modulo \(2\pi\). Both \(X,Y\) again converge at the two extra directions to \(e^{il\pi/3}\). The same three coefficients prove sharpness and existence in the original fixed axes.

## Bounded incoming mass and two simultaneous entrance tests

There are strict nested pairs of squares at this same \(k\) and returning measures \(\mu_M\) with the following properties. Each has at most 40 atoms, including the prescribed atom with coefficient exactly one. The total variations stay bounded. The measures converge weak-* to the prescribed atom. In an expanding laboratory disk in the discrepancy the returning pressures and all their fixed-order derivatives converge uniformly to those of the prescribed plane. On expanding windows on both illuminated faces of the outer square, the conormals and any fixed number of their tangential derivatives converge uniformly to those of the exact Dirichlet half-plane solutions for that prescribed plane, with their actual laboratory phases. Their conormal phase speeds consequently stay strictly signed throughout both windows. Every individual square pair distinguishes the single prescribed atom by (1).

The face comparator is the solution for the tangent half-plane. Convergence to the actual single-plane conormal of the bounded outer square is a separate question. The earlier concentric disk model gives smooth walls and nonzero scattering, with incoming densities of diverging total variation. The earlier square construction interpolates the bounded outer square's actual conormal to arbitrary finite order at one point. [Concentric disk return](39-two-walls.md) · [Exact entrance jet](321-entrance.md)

Use dimensionless coordinates \(y=kx\). Rotate so \(d=(3/5,4/5)\). For integers \(0\le l\le9\) set \(d_l=(a_l,b_l)\) to be the rotation of \(d\) by \(2\arctan(l/M)\); write \(d=(a,b)\). All these directions have rational coordinates, and for large \(M\) they are distinct in the open first quadrant. Take
\[
 T=M(t_x,t_y),\qquad t_x=-5\pi/12,\qquad t_y=-40\pi/27.
\]
For each \(l\) use the four-plane field
\[
 V_l(y)=
 (e^{ia_l y_1}-e^{2ia_lT_x}e^{-ia_l y_1})
 (e^{ib_l y_2}-e^{2ib_lT_y}e^{-ib_l y_2}).
\]
It vanishes on the two lines through \(T\) parallel to the axes and on their common lattice translates. Choose \(L=\pi D\) with \(D\) a common multiple of all coordinate denominators and large enough that \(L>M^2\). The outer square \(T+[0,6L]^2\) and inner square \(T+[3L,4L]^2\) have all eight sides on these zero lines. Every linear combination is therefore both the incident and total field on each exterior. The common scattered field is identically zero.

Set \(c_0=1\). Choose \(c_1,\dots,c_9\) by the nine complex linear conditions, \(p,q\in\{0,1,2\}\),
\[
 \sum_{l=0}^{9}c_l
 e^{i[p(a_l-a)T_x+q(b_l-b)T_y]}=h_p h_q,\qquad
 (h_0,h_1,h_2)=(1,1,0).                                          \tag{2}
\]
Since \(M(d_l-d)\to 2l(-4/5,3/5)\), the matrix on columns \(1,\ldots,9\) converges to the matrix with entries \(z_{pq}^l\), where
\[
 z_{pq}=\exp(2\pi i[p/3+q/9]).
\]
Indeed the unreduced \(y\)-increment is \(-16\pi/9\). These nine distinct ninth roots give an invertible Fourier matrix, so (2) is solvable for all large \(M\). Its limiting matrix is three times unitary, and the right hand side after removing column zero has Euclidean norm \(\sqrt5\). Thus \(\limsup\sum_{l=1}^9|c_l|\le\sqrt5\). For \(V=\sum c_lV_l\), the corresponding incoming measure has total variation \(4\sum|c_l|<13\) for all large \(M\). Distinct reflected directions from different modes never coincide.

In each quadrant the directions lie within \(O(1/M)\) of the corresponding reflection of \(d\). The four group masses are exactly \(1,0,0,0\), by (2) with \(p,q=0,2\), including the common carrier factors for the reflected groups. The difference from \(\delta_d\) against any Lipschitz angular test is consequently \(O(M^{-1})\) times its Lipschitz seminorm. Bounded total variations give weak-* convergence against every continuous test. For each fixed derivative order \(m\), differentiating the exponentials gives on \(|y|\le r\) the estimate
\[
   \|V-e^{id\cdot y}\|_{C^m}\le C_m(1+r)/M.                       \tag{3}
\]
Taking \(r=\sqrt M\) puts this entire disk in the shell, with \(V\ne0\) and phase gradient converging uniformly to \(d\). It belongs to a bounded nonzero chamber of the inner field since the outer perimeter is a zero set.

For the bottom face write \(y=(z,T_y+u)\). Its positive-positive coefficient at that origin is \(c_le^{ib_lT_y}\), and its reflection in the bottom face is its negative. The positive and negative horizontal groups, after removing the constant carrier phases, therefore have sums \(h_0h_1=1\) and \(h_2h_1=0\). The same estimate as (3), now in \((z,u)\), compares \(V\) to
\[
 e^{ibT_y}e^{iaz}\big(e^{ibu}-e^{-ibu}\big).
\]
For the left face in \(y=(T_x+u,z)\), (2) with \(p=1\), \(q=0,2\), gives the comparator \(e^{iaT_x}e^{ibz}(e^{iau}-e^{-iau})\). The length-\(2\sqrt M\) intervals centered at the two origins lie in the relative interiors of the faces. On the lines \(u=0\) the derivatives in the inward direction have moduli \(2b,2a\) and tangential phase speeds \(a,b\), respectively. The uniform differentiated bounds give nonvanishing and signed speeds for the exact returning conormals.

Thus a calibrated atom, weak-* angular resolution at bounded mass, and two extended patches with the traveling plane's specular conormal phase and its derivatives admit exact returns on polygonal pairs of growing size. The extra atoms can be detected by resolving their individual directions. The isolated smooth pair with one exact incident atom remains open.
