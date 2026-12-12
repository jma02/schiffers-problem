# Exterior current degree and interior crossings of a continued pressure

In two dimensions let a fixed traveling incident plane and its measured far field admit a connected sound-soft candidate \(W\) bounded by a \(C^2\) Jordan curve. All comparisons below allow disconnected compact regular-closed \(C^2\) obstacles with connected exterior. Write \(E_W=\mathbb R^2\setminus W\), \(V=U_W\) there, and \(J=\Im(\bar V\nabla V)\). The line of \(J\) may fail to extend at any number of points, including points of the physical wall.

## A singleton test

Assume the following properties of the measured determination.

1. The exterior \(E_W\) contains no closed regular current orbit. A sufficient degree test is that \(V/|V|\) have winding zero on every closed curve in \(E_W\cap\{V\ne0\}\).
2. The full pressure has a single-valued real-analytic Helmholtz continuation to \(\mathbb R^2\setminus P\), for a nonempty finite set \(P\subset W^\circ\). The points to be used as starting points below are known to belong to the **interior** of every rival. It suffices to know this for the selected starting points. The continued pressure agrees with every rival on its exterior away from \(P\), by Rellich and connectedness after removal of finitely many points.
3. Take \(m\ge1\) curves from such starting points to \(\partial W\), with open parts in \(W^\circ\setminus P\). On those open parts require that the curves meet possible one-dimensional joint-zero branches at only finitely many points, transversely, each in a neighborhood where the joint zero set is one smooth arc. Isolated pressure zeros can be ignored. Endpoints do not enter the count.

Partition these crossing occurrences into groups. One can always take singleton groups. One may group occurrences when the corresponding local arcs continue into each other along the same embedded smooth joint-zero strand off \(P\). It suffices to check a finite connecting subarc for each such identification. For each group \(g\), let \(w_g\in\mathbb F_2^m\) record its number of occurrences on each curve modulo two. Then

\[
        {\bf1}\notin\operatorname{span}_{\mathbb F_2}\{w_g\}
              \quad\Longrightarrow\quad W\text{ is the unique candidate}.
\]

A single source-to-wall curve with no joint-zero crossing suffices. The multiple-curve version can also certify uniqueness when every single curve has possible wall crossings. Its dual certificate is a selection of an odd number of curves on which every group has even total multiplicity. Both tests permit arbitrary interior and wall defects of the current direction.

**Exterior argument.** The physical stream \(h\), defined by \(dh=-J_2\,dx_1+J_1\,dx_2\), exists on each candidate exterior. The Helmholtz equation gives closedness, and the zero-pressure walls give zero flux around each hole. It extends continuously as a constant on each solid component. Normalize two such streams to agree in the common unbounded exterior. Let \(H\) be the filled union of \(W\) and a rival \(K\), obtained by adding every bounded complementary component. If \(K\) protrudes from \(W\), a nonempty bounded component \(O\) of \(H^\circ\setminus W\) exists. The boundary of \(O\) lies in \(\partial W\cup\partial H\). At a point of \(\partial H\) either it is on \(\partial W\) or it is on \(\partial K\) and the two streams have equal traces from common infinity. Hence \(h_W(\partial O)\) is contained in the finite set of component constants of the two obstacles. The stream is analytic and nonconstant on \(O\), since it is nonconstant on connected \(E_W\) by the incident asymptotic. Select an attained regular value in the interior of its range on \(O\), avoiding the boundary constants. Its level in \(O\) is a nonempty compact regular one-manifold, hence contains a circle. It lies entirely in \(E_W\), with \(J\ne0\) tangent. Oriented by \(J\), the phase differential on this circle satisfies \(d\arg V(J/|J|)=|J|/|V|^2>0\). Its winding is strictly positive. This proves the sufficiency of the degree test and rules out every protrusion under hypothesis 1. The argument takes no filling disk of the orbit inside \(O\). [Related exterior stream obstruction](../two-disk-exterior-vortex-obstruction.md)

**Interior argument.** Any proper rival is now contained in \(W^\circ\). Indeed one-point nested contact identifies a whole wall component, and \(W\) has just one. A \(C^2\) rival wall avoiding \(P\) locally lies on the continued joint zero set. If it contains a point of a grouped arc, it follows that arc in a neighborhood. This equality propagates along the connecting strand. The set of parameter values reached is closed by compactness. At any reached point, the nonzero real Helmholtz quadrature has a finite nodal star of smooth arcs with distinct tangent lines (use any quadrature nonidentically zero). A \(C^1\) wall with the tangent of the incoming strand has a unique continuation amongst those arcs. Equality is therefore open across such points as well. This proves simultaneous ownership of each group. Only neighborhoods off \(P\) are used here. [Nested contact, Lemma `upper-inherits`](../../finite-list/finite_list.tex) · [Planar continuation along wall arcs](148-coherence.md)

On each probe, the material indicator of a proper rival begins at one and ends at zero. Every physical wall intersection is among the counted transverse marks, and each owned crossing changes that indicator. Consequently \(\sum_{g\ {\rm owned}}w_g={\bf1}\). This proves the test for all rival component counts.

## An actual prescribed plane with two wall defects and an interior pressure singularity

Take the disk of radius \(a\), plane \(e^{ikx_1}\), and outgoing Hankel function \(H_n^{(1)}=J_n+iY_n\). Write \(z=ka\), \(r=k|x|\). Its measured Fourier–Hankel continuation is single-valued on the punctured plane. Its center is in the **interior** of every rival. The continued field grows without bound along both transverse radii, uniformly also for angular changes \(O(r)\). These approach regions rule out a smooth wall through the center with either a transverse or a tangent approach. Both axial endpoints of the circle are unavoidable director defects by reflection symmetry and the distinct axial and wall-tangent limits there. [Center growth and boundary contact](../../Schiffer_Ansh/scratchpad/disk-center.md) · [Disk director defects](155-disk-director.md)

On the inward perpendicular spoke \(0<r<z, \theta=\pi/2\), the angular factors \(i^n\cos(n\pi/2)\) vanish for odd \(n\) and equal one for even \(n\). Consequently

\[
 V(r,\pi/2)=\sum_{n\ge0,\ n\ \mathrm{even}}\epsilon_n A_n(r),
 \qquad
 A_n(r)=J_n(r)-\frac{J_n(z)}{H_n^{(1)}(z)}H_n^{(1)}(r),
 \qquad \epsilon_0=1,\quad\epsilon_{n>0}=2 .
\]

For \(0<z<j_{0,1}\), every summand has strictly positive imaginary part. Indeed,

\[
 \Im A_n(r)=
 \frac{J_n(z)\,[J_n(r)Y_n(z)-J_n(z)Y_n(r)]}{J_n(z)^2+Y_n(z)^2}.
\]

Both \(J_n(r)\) and \(J_n(z)\) are positive before the first positive zero, which increases with \(n\). The bracket is positive because \((Y_n/J_n)'=2/(\pi rJ_n^2)>0\). At \(z=j_{0,1}\) the \(n=0\) term is real and every even \(n\ge2\) still gives a strict inequality. The series converges absolutely at every positive \(r\) by the fixed-argument large-order Bessel estimates. Thus \(\Im V(r,\pi/2)>0\) throughout the open spoke. [NIST DLMF, Wronskians](https://dlmf.nist.gov/10.5) · [Monotonicity of Bessel zeros](https://dlmf.nist.gov/10.21.iv)

The existing exterior certificate proves \(V\ne0\) throughout \(E_W\) in this band. The phase degree on the exterior annulus is zero, since on a large circle \(V=e^{ikx_1}+O(r^{-1/2})\) is homotopic through nonvanishing values to the plane wave. For the paper's \(k=1,a=0.45\), a rerun of the enclosing interval \([0.4375,0.46875]\) certified exterior nonvanishing with 1,457 boxes, including 16 wall boxes. The radial-derivative lower bound reported for those boxes was \(0.6855\). Reproduction command from the repository root follows.

```sh
uv run --offline --python 3.11 --with numpy --with scipy python -IB scratchpad/soft_disk_cert.py 1 0.4375 0.46875
```

This gives one probe, no interior crossing, and therefore the singleton result for genuine disk data for \(0<ka\le j_{0,1}\), including the plotted experiment. The existing angular-fiber argument establishes disk uniqueness for a wider range. The new ingredients here are the positive imaginary pressure along an entire buried spoke and the multi-probe parity test for general measured continuations. Neither a one-point director nor a count of its further singularities is required. [Exterior interval certificate](../soft-disk-2d.md) · [Existing disk angular-fiber result](../../Schiffer_Ansh/scratchpad/soft-disk-angular-fibers.md)
