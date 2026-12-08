# Two chambers in a six-mode enclosure

Let \(Q\) be a bounded convex open planar enclosure symmetric about the horizontal incident axis \(\ell\). At \(k^2\) assume it has at most four even and two odd Dirichlet modes, counted with multiplicity and including the endpoint. Let \(C_1,C_2\subset Q\) be disjoint bounded complex-nonzero chambers of the **same** physical total \(U=e^{ikx_1}+w\) of a nonempty sound-soft solid \(K\) with connected exterior. Use the one-sided \(C^{1,\mathrm{Dini}}\) class for the physical current statements below. In the finite-list application, three distinct candidates force a witness with two such chambers. The witness itself may be a different solid from the original small native obstacle. [Six-mode certificate and axial crossing](325-list-two.md) · [Tree witness](../../finite_list_short.tex#L449)

Each chamber has \(\lambda_1<k^2=\lambda_2=\lambda_3<\lambda_4\). Indeed the other chamber already uses three modes, and the two independent physical quadratures and the positive ground state realize the three on this chamber. Each clock has exactly two sign domains by the second-eigenfunction nodal theorem. The phase winding subgroup is \(\mathbb Z\), and \(J=\Im(\overline U\nabla U)\ne0\) throughout both chambers by the earlier order bound. [Winding, stagnation and spectral cost](315-current-order.md)

## Each chamber spends positive area beyond both sides of a strip

The odd count means \(\lambda_3(Q\cap\{y>0\})>k^2\) by odd reflection; the same holds below. Choose \(h,g>0\) so that both slightly enlarged halves \(Q\cap\{\pm y<2h\}\) have third eigenvalue at least \(k^2+g\). Such parameters exist. Otherwise along \(h\downarrow0\) take three normalized low modes with zero extensions in \(Q\); weak \(H^1_0(Q)\) and strong \(L^2\) compactness would give three low trials in the closed limiting half. The limiting functions have zero trace on its cutting line and belong to the half-domain Dirichlet space. One may instead certify \(h,g\) directly on the two enlarged halves.

With \(H=e k^2/(4\pi)\) and \(z_0=2g/(k^2+\sqrt{k^4+4g(g+h^{-2})})\), for each \(i\) we have

\[
            |C_i\cap\{y>h\}|\ge z_0^2/H,\qquad
            |C_i\cap\{y<-h\}|\ge z_0^2/H.                          \tag{1}
\]

Take the span of the first three orthonormal chamber modes. Every unit \(f\) in it satisfies \(|f|^2\le H\), by the diagonal Dirichlet heat-kernel bound at time \(1/k^2\) on their summed squares. Put \(z^2=H|C_i\cap\{y>h\}|\). Use the cutoff \(\eta=1\) up to \(y=h\), decreasing linearly to zero by \(2h\). If \(z\ge1\) the estimate follows since \(z_0<1\). Otherwise \(\|\eta f\|_2^2\ge1-z^2\), and we can choose \(f\) of norm one with \(\eta f\) orthogonal to the first two modes of the enlarged lower half. Let \(A_i\) denote the chamber Dirichlet Laplacian. The cutoff identity gives

\[
 g(1-z^2)\le \int (|\nabla(\eta f)|^2-k^2|\eta f|^2)
 =\langle(A_i-k^2)f,\eta^2 f\rangle+\int|\nabla\eta|^2|f|^2
 \le k^2z+h^{-2}z^2 .
\]

Here take real \(f\); its uncut shifted energy is nonpositive, \(\|(A_i-k^2)f\|_2\le k^2\), and \(\|(1-\eta^2)f\|_2\le z\). Solving yields (1) and reflection gives the other side.

## Four distinct current intervals on almost every cut

Both chambers meet each horizontal line at offset \(|t|\le h\). Except at finitely many such offsets, the same native function
\[
               s\longmapsto J(s,t)\cdot(0,1)
\]
has at least two different positive components and two different negative components, with one of each sign in **each** chamber. Components here are open intervals on the line where the indicated current has strict sign, using zero in material. Each chamber takes equal positive and absolute negative integrated normal flux over its own intervals on that line. The two assignments cannot share a strict-sign interval, since the whole interval is connected nonzero native fluid. A putative two-chamber witness with fewer such intervals on infinitely many offsets of the strip is excluded.

Indeed each zero-extended chamber current is divergence free by testing its two Dirichlet eigenfunction equations against the other quadrature times a smooth cutoff. It is continuous across its boundary: at an interior field zero the factor \(U\) vanishes, and at a native wall the Dirichlet trace is zero with bounded native gradient in the stated class. Its compact support and divergence give zero total flux on every parallel line (first almost everywhere, then everywhere by continuity). It therefore gives both signs unless its normal component vanishes on the whole chamber slice.

The exceptional offsets for each chamber are locally isolated on the larger interval where both chambers cross. At any fixed offset select a little rectangle in the chamber straddling the line. The analytic function \(J_y\) cannot vanish identically in this rectangle. Otherwise it does so in the native exterior. On the free upper half-plane the pressure phase along each vertical ray would then be the limiting incident phase \(kx_1\), first on its nonzero far portion. Consequently \(e^{-ikx_1}U\) is real there, by analyticity. The imaginary part of its Helmholtz equation gives \(\partial_{x_1}(e^{-ikx_1}U)=0\); the remaining vertical function is affine and its limiting value is one. This yields the unscattered plane throughout the exterior, impossible on the nonempty soft wall. In the selected rectangle, choose some fixed horizontal coordinate where \(J_y\) is not identically zero as a function of height. Its height zeros are locally finite. They contain every exceptional offset nearby. The chamber's projection is open and contains the closed strip of (1), so compactness gives finiteness there. The same argument works on a slightly tilted strip if its enlarged halves satisfy the same spectral gap. When the incident normal component is nonzero the far-field asymptotics immediately rule out identically zero native normal current. [Previously established whole-line current and chamber projection](318-rival-flux.md)

## What symmetry of the two spatial chambers would require

If **both chamber sets** are invariant under reflection in \(\ell\), each doublet has exactly one even and one odd real eigenfunction. Their positive grounds are even. At least one threshold eigenfunction on each chamber has a nonzero axial value since the two physical quadratures span the eigenspace, \(\ell\) meets the chamber and the complex field is nonzero there. Hence the chamber already uses at least two even modes. The four-even ambient budget forces equality for both. This is a statement about spatial chamber symmetry; no symmetry of the obstacle or its datum was assumed.

The odd eigenfunction in chamber \(C_i\) must be one fixed real clock of \(U\). Thus the values of \(U\) on all its axial intervals lie in a single real line in the complex plane. Its axial current vanishes there, and its normal current is nonzero by nonstagnation. The corresponding native axial fluid intervals (components of \(\ell\setminus K\)) must all be bounded: along any such interval that real clock vanishes by one-variable analytic continuation. On an unbounded axial interval its nondecaying standing incident phase contradicts this identity. In particular a material section \(K\cap\ell\) that is connected or empty excludes two reflection-invariant chambers. A reflection-symmetric native obstacle excludes two chambers altogether. Its field is even, and each chamber meets the axis so its reflection coincides with itself, whereas an odd threshold clock would be necessary.

**A measured list bound.** Suppose the complex far field in coordinates centered on \(\ell\) is invariant under reflection \(S\) in \(\ell\), in addition to the six-mode enclosure assumptions. Then at most two connected admissible candidates have connected or empty intersection with \(\ell\). In particular there are at most two convex admissible candidates. The candidates themselves need not have reflection symmetry, and other members of the full list can have different axial sections.

For any candidate \(K\) of this subclass, \(SK\) matches the same datum because the incident plane is reflection invariant. Each bounded chamber \(C\) of \(K\) meets the axis. Indeed if \(C\) lay on one side its three Dirichlet trials could be oddly reflected into \(Q\), contradicting the odd count. From any \(x\in C\cap\ell\) at least one axial ray misses \(K\) since the material section is connected or empty. The same ray misses \(SK\). Hence \(x\) belongs to the unbounded common exterior, where \(U_K=U_{SK}=U_K\circ S\). The two fields have the same nonzero germ near \(x\), which identifies their spatial chambers; the chamber of \(SK\) there is \(SC\). Thus \(SC=C\), and the two analytic fields agree throughout it. Both physical quadratures and its ground are even. Two chambers of this same candidate would give six even trials, so it has at most one. For any finite subfamily of the connected candidates specified above the connected-candidate tree gives a witness in that very subfamily with at least its cardinality minus one bounded chambers. This yields the claimed bound. [Connected-family witness](../../finite_list_short.tex#L599) · [Spatial chamber identification](../counting-one-wave-obstacles-from-overlapping-continuations.md)

## An exact shared-field model saturating all six modes

Take \(L=\pi\sqrt5/k\) and set

\[
 U(x,y)=\sin(\pi x/L)\sin(2\pi y/L)
          +i\sin(2\pi x/L)\sin(\pi y/L).
\]

Both quadratures solve the same Helmholtz equation throughout the plane. The adjacent squares \((0,L)\times(0,L)\) and \((L,2L)\times(0,L)\), each with its center removed, are two bounded complex-nonzero chambers of this single field. The four sides are joint zeros; there is precisely one interior zero per square. Its removal is polar and leaves the Dirichlet spectrum unchanged. The chamber doublets are the first excited square modes, with one even and one odd about \(y=L/2\). Both chambers cross that axis.

For \(Q=(0,2L)\times(0,L)\), the dimensionless eigenvalues in units of \(\pi^2/L^2\) are \(m^2/4+n^2\), \(m,n\ge1\), with threshold \(5\). Below or at that threshold there are exactly four modes with \(n=1\) and two with \(n=2\), respectively even and odd about the horizontal midline. The next eigenvalue is \(25/4\). A centered dilation by any factor \(1<s<\sqrt{5/4}\) makes all six eigenvalues strictly lower than \(k^2\) and keeps the seventh above it. The pressure stays fixed and the two chambers are compactly inside the new convex rectangle. The switching of the normal current is not a stagnation: in square coordinates \(X=\pi x/L,\ Y=\pi y/L\), the field equals \(2\sin X\sin Y(\cos Y+i\cos X)\). Away from the central zero both partial phase derivatives can vanish only if \(\cos X=\cos Y=0\). Each chamber has primitive winding about its puncture.

This example realizes simultaneous exact chambers for the same analytic field and the full four-even/two-odd partition. Its source is a finite coherent superposition of plane waves. The single traveling incidence and the physical sound-soft source remain additional constraints on an actual minimal pair.

Even a fixed single incident plane plus adjustable compact outgoing sources can approximate this common pressure in \(C^j\) on the two closed squares for any finite \(j\). To see the limitation precisely, fix a small open source disk disjoint from the closed rectangle. Outgoing point-source kernels with poles in that disk approximate any Helmholtz field defined near the rectangle there. In \(L^2\) on a slightly enlarged rectangle avoiding the disk, an annihilating functional gives a compact volume density whose outgoing potential vanishes in the source disk. By exterior continuation it vanishes in the entire complement; Green’s identity makes the density annihilate every field homogeneous on a neighborhood of the enlarged rectangle. Interior elliptic estimates then give the desired \(C^j\) approximation on the smaller rectangle. Apply this to \(U-e^{ikx}\). The construction imposes neither a sound-soft material boundary on the sources nor persistence of the exact zero walls under approximation.
