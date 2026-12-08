# The sharp mass of one incoming atom at a simple smooth shell

For every \(\epsilon>0\) there are strictly nested planar sound-soft solids with real analytic Jordan boundaries and a positive illumination on eight directions which gives zero scattering for both. Each of four atoms carries more than \(1/4-\epsilon\) of the incoming mass. Every single traveling plane distinguishes these same solids. The returning space of incoming distributions has complex dimension one.

The constant \(1/4\) is the strict upper bound for the fraction carried by any single direction in a purely atomic return when the intervening Dirichlet shell mode is simple. The statement permits complex coefficients and countably many atoms with finite total variation. It holds in every dimension at least two. For a return comprising atoms and a smooth density, simplicity also forces every atom to have an antipodal partner of the same absolute mass. The polygonal reflection argument bounds masses on accessible straight faces. The present bound uses one tangency to a closed smooth wall. [Flat entrance test](327-entrance-atoms.md) · [Incoming distributions for a shell](331-incoming-trace.md)

## A mass bound from a closed wall

Let \(K\Subset W\) be bounded solids with smooth boundaries, connected exteriors and connected shell \(O=W^\circ\setminus K\). Suppose \(k^2\) is a simple Dirichlet eigenvalue of \(O\). A common total for an incoming finite complex measure \(\mu\) restricts to a Dirichlet eigenfunction of this shell. A nonzero input has nonzero restriction by continuation and uniqueness of the incoming amplitude. After multiplication by a constant phase the common total is real on \(O\), and hence throughout the smaller obstacle's exterior. Write this phase-adjusted total as

\[
 U=P_\mu+w,\qquad P_\mu(x)=\int e^{ik\omega\cdot x}\,d\mu(\omega),
 \qquad J\mu(A)=\overline{\mu(-A)}.
\]

Consequently \(P_{\mu-J\mu}=\bar w-w\) decays uniformly at infinity. Its atom at a direction \(d\) is recovered by averaging \(e^{-ikd\cdot x}P_{\mu-J\mu}(x)\) on growing centered balls. The normalized ball transform is bounded by one and tends to zero at every nonzero frequency, so dominated convergence recovers precisely \((\mu-J\mu)(\{d\})\). The decay forces this number to vanish. In particular a measure with just one nonzero atom cannot return for such a pair, even with arbitrary diffuse corrections. If the whole measure is purely atomic then \(\mu=J\mu\), the incident wave is real, and the real outgoing field \(w\) is zero by the radiation condition and Rellich uniqueness. These conclusions also follow from the smooth correction in scattering time reversal. [Time reversal on angular measures](03-incoming.md)

Suppose now that the measure is purely atomic, with atom \(c\ne0\) at \(d\). Let \(A=|c|\), and let \(\nu\) be the measure with this atom and its conjugate at \(-d\) removed. Choose a unit direction \(v\perp d\). At a point \(p\) maximizing \(v\cdot x\) on the outer wall, \(d\) is tangent, so \(P_\mu(p)=\partial_dP_\mu(p)=0\). Adding \((ik)^{-1}\) times the derivative to the value gives

\[
 2A\le\int(1+d\cdot\omega)\,d|\nu|(\omega)=\|\nu\|_{\rm TV}.
\]

The equality on the right uses antipodal invariance of \(|\nu|\). Therefore \(4A\le\|\mu\|_{\rm TV}\). To see strictness, suppose equality held. The weight \(1+d\cdot\omega\) is strictly positive on the remaining atoms. Equality of the complex triangle inequality forces all their phased coefficients at \(p\) to have one argument opposite to that of \(ce^{ikd\cdot p}\). Their antipodal conjugation forces both arguments to be real signs. All sine contributions vanish, so \(\nabla P_\mu(p)=0\). For the sign \(\sigma=ce^{ikd\cdot p}/A\in\{-1,1\}\),

\[
 \partial_d^2 P_\mu(p)
   =-\sigma k^2\left(2A-\int(d\cdot\omega)^2\,d|\nu|(\omega)\right)\ne0.
\]

Indeed \(\|\nu\|_{\rm TV}=2A\) and each remaining atom has \(|d\cdot\omega|<1\). Twice differentiating the zero trace along a smooth wall curve through \(p\) with velocity \(d\) instead gives zero, since the full gradient vanishes. This proves the strict bound. In particular, when the coefficient at a prescribed direction is exactly one, every such returning atomic illumination needs more than three units of additional total variation.

There is a directional refinement for any complex finite measure whose incident wave itself vanishes on a closed smooth wall. It needs no spectral simplicity. Set \(M=\|\mu\|_{\rm TV}\), \(m=\int\omega\,d|\mu|(\omega)\), and \(A=|\mu(\{d\})|\). Every unit direction \(e\) is tangent to the wall at some extremum of a perpendicular height. At that point \(P_\mu+(ik)^{-1}\partial_eP_\mu=0\). Isolating the atom and using the nonnegativity of the weight \(1+e\cdot\omega\) gives \(2A(1+e\cdot d)\le M+e\cdot m\). Optimizing over \(e\) yields

\[
 |2A d-m|\le M-2A,\qquad
 4A(M-d\cdot m)\le M^2-|m|^2.
\]

In fact the choice \(e=d\) gives the strict inequality \(4A<M+d\cdot m\), including for complex measures. If its triangle inequality were an equality, choose phase so the main atom contributes \(+A\) at the tangency. Outside \(\{d,-d\}\) every phased contribution is then negative real with respect to its variation. Write \(C\) for the mass of that remaining variation. The zero trace forces the atom at \(-d\), including the possibility of zero mass, to contribute the real number \(C-A\). Thus \(\nabla P_\mu\) is purely imaginary there, while the second derivative along \(d\) is the real number
\[
 -k^2\int_{\omega\ne d,-d}(1-(d\cdot\omega)^2)\,d|\mu|(\omega)<0.
\]
Here \(C>0\) since two atoms at \(\pm d\) alone cannot cancel the \(1+d\cdot\omega\) test. The real part of the twice-differentiated wall trace contradicts this sign. In particular every atom has mass below \(M/2\), and every complex transparent measure of balanced variation \(m=0\) satisfies the strict quarter bound regardless of shell multiplicity. For a general physical return with nonzero scattering the vanishing trace belongs to the total field and this transparent-field inequality requires further information.

## Eight positive atoms and two analytic walls

Fix \(k=\sqrt2\) and, for \(t>0\), take the entire real solution

\[
 P_t(x,y)=\cos x\cos y+t\{\cos(\sqrt2 x)+\cos(\sqrt2 y)\}.
\]

Its positive incoming measure has four atoms of mass \(1/4\) in the diagonal directions \((\pm1,\pm1)/\sqrt2\) and four of mass \(t/2\) in the axial directions. Its total mass is \(1+2t\).

At \(t=0\) the central positive square is \((-\pi/2,\pi/2)^2\). Its four edge neighbors are negative squares. At the four vertices of the central square the perturbing term has the strictly negative value \(2\cos(\pi/\sqrt2)\). At the eight other vertices of these four negative squares its value is the strictly positive number \(\cos(3\pi/\sqrt2)+\cos(\pi/\sqrt2)\). Indeed \(2\pi/3<\pi/\sqrt2<3\pi/4\) and \(0<3\pi/\sqrt2-2\pi<\pi/4\).

Here is the local and global topology for all sufficiently small positive \(t\). Use disjoint small disks about these twelve grid vertices. The unperturbed crossings are nondegenerate saddles. Each corresponding perturbed saddle moves by \(O(t)\) and its critical value is \(t\) times the perturbing value at the vertex, up to \(O(t^2)\). The Morse normal form and transverse intersections with the small disk's boundary show that the two negative sectors connect inside exactly the four central vertex disks. In the other eight they stay separate. In narrow disjoint edge strips outside the disks the transverse derivative of the unperturbed field stays away from zero, hence each edge deforms to one separating arc. Outside the edge strips and vertex disks on the closure of the four cells and a small surrounding collar the unperturbed sign is bounded away from zero. This finite decomposition accounts for every exit from the four negative cell interiors.

More explicitly, rounding off the four corners of each negative square first gives four topological disks. The connections in the central vertex disks attach one band for each consecutive pair in their cyclic order. At all the outer vertices the neighboring negative sectors are separated by the positive sectors, so there is no further band or exit. The resulting connected bounded planar nodal domain has the topology of a regular neighborhood of a four-cycle, hence of an annulus. Both boundary components are smooth embedded real analytic curves since they consist of regular zero arcs. Fill each curve by its bounded Jordan interior to obtain strictly nested solid closures \(K_t\Subset W_t\).

The positive function \(-P_t\) on the intervening annulus has zero trace on its two walls, hence realizes its simple first Dirichlet eigenvalue \(k^2=2\). Both obstacles have zero scattered field for \(P_t\). For any other matching incoming distribution the total in the annulus is a complex multiple of \(P_t\), and continuation through the smaller exterior determines the full total. Incoming-amplitude uniqueness then gives that same multiple of the eight-atom measure. Equivalently, the distributional shell map of 331 is injective. The kernel is one-dimensional and no individual plane returns. The fraction \(1/[4(1+2t)]\) tends to the sharp upper bound. Multiplying the illumination by four and rotating gives coefficient one at any prescribed direction and additional variation exactly \(3+8t\). Scaling the obstacles gives the same examples at every prescribed positive frequency. [Distributional injectivity](331-incoming-trace.md)

## Positive illumination with atoms and nonzero scattering

The same construction also permits a nonzero common scattered field if a smooth positive background is included. Fix one small working \(t\), then add to its positive measure the density \(\eta(1+\omega_1)d\sigma\), \(\eta>0\), with probability circle measure. Put \(R_0(x)=J_0(k|x|)\) and \(H_0(x)=H_0^{(1)}(k|x|)\). The new incident field is \(P_t+\eta(R_0-i\partial_1R_0/k)\). Choose the outgoing field \(w=i\eta\partial_1H_0/k\). Their sum is the real solution

\[
 P_t+\eta\big(J_0(k|x|)-k^{-1}\partial_1Y_0(k|x|)\big)
\]

away from the origin. The origin is inside the inner Jordan curve because the central positive cell contains it and the cycle of four negative cells surrounds it. On a closed neighborhood of the shell the perturbation tends to zero in \(C^2\). The two simple zero curves persist, the sign on the remaining compact annular core persists, and the perturbed shell again has a simple ground state. The dipole singularity stays inside the inner solid, where both exterior problems exclude it. The common outgoing field is nonzero, its incident measure is finite and positive, and neither obstacle shares its plane-wave column with the other for any direction. The main atom fractions tend to one quarter by taking first \(t\) small and then \(\eta\) small. The strict upper bound above was proved for purely atomic illumination.

The same necessity holds if the returning space for finite measures has complex dimension one, even when the full shell eigenvalue is repeated. Indeed conjugating a returning total gives a returning total whose incoming measure is the reflected conjugate of the original measure plus a smooth density, by scattering time reversal. In a one-dimensional returning space the two totals are proportional, so multiplication by a constant phase again makes the total real. A returning input with one unpaired atom would therefore force at least two independent finite-measure channels. Whether a smooth pair distinguishing every plane can return one unpaired atom plus a smooth density in that case remains open. [Time reversal](03-incoming.md)
