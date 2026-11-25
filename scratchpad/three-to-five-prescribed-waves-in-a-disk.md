# Three, four, and five prescribed plane waves in a disk

Let two bounded planar sound-soft solids with \(C^2\) walls and connected exteriors lie in a common closed disk of radius \(R\). Suppose their full complex far fields agree at one wavenumber \(k>0\) for \(m\) distinct prescribed incident directions. Each solid may have any number of components. The following conditions imply that the solids coincide.

| Number of waves | Sufficient condition |
|---|---|
| 3 | \(kR\le j_{1,2}+\epsilon_3,\quad j_{1,2}=7.01558667\ldots\) |
| 4 | \(kR\le j_{2,2}+\epsilon_4,\quad j_{2,2}=8.41724414\ldots\) |
| 5 | \(kR\le j_{5,1}+\epsilon_5,\quad j_{5,1}=8.77148382\ldots\) |

Here \(j_{\nu,n}\) is the \(n\)-th positive zero of \(J_\nu\). All three positive margins are universal and qualitative. The four-wave proof controls a trace on a quarter of the internal nodal circle. [Four-wave margin](four-prescribed-waves-above-the-second-disk-quadrupole.md) The three-wave margin for all obstacles uses a comparison of the angular modes on a circular interface. For a chamber with connected complement the last section gives an independent, shorter proof. [Three-wave margin on arbitrary chambers](three-prescribed-waves-above-the-second-disk-dipole.md)

## Opposite pairs and the chamber count

Write \(G\) for the unbounded common exterior and \(E_i\) for the exterior of the \(i\)-th solid. For unequal solids at least one \(E_i\setminus\overline G\) has a nonempty connected component \(C\). The native real quadratures restricted to each such \(C\) have rank \(2m-s\). A positive defect \(s\) produces a nonzero real standing plane-wave sum vanishing on the entire wall of either solid. Only antipodal pairs from the given list can occur in that sum. [Rank and discrepancy trace](planar-prescribed-wave-index.md)

At most two antipodal pairs occur for \(m\le5\). With one contributing pair, the zero set consists of parallel lines. With two contributing pairs, an invertible real affine change of coordinates puts the standing wave in the form \(a\cos X+b\cos Y\) with \(a,b>0\). If \(a>b\), its zero set is the union of disjoint smooth global graphs \(X=2n\pi\pm\arccos(-(b/a)\cos Y)\). Each graph is unbounded. Interchanging the variables covers \(b>a\). For \(a=b\), the product formula gives two transverse, locally finite families of straight lines. A regular \(C^1\) curve in this union must follow a single line through each crossing by continuity of its tangent. In every case the zero set cannot contain a compact regular wall component. This proves \(s=0\), also for longer lists having at most two antipodal pairs.

Consequently \(C\) carries at least \(2m\) threshold modes and at least \(3m+1\) modes through \(k^2\). For the latter count, the interior nodal argument gives at least \(m\) strictly lower modes. Equality at \(3m\) would make the native quadratures a basis for the entire eigenspace. Independence of their products on a physical Dirichlet wall and the planar multiplicity bound at first index \(m+1\) then give dimension at most \(2m-1\). Extending the chamber modes by zero and projecting onto the strictly lower enclosure spectrum is injective, since any vector in the kernel would be a disk eigenfunction vanishing on an open material ball. [Product independence, planar multiplicity, and strict projection](two-wave-disk-bound-by-native-eigenfunction-products.md)

In increasing order the disk wavenumbers through \(j_{5,1}\), scaled by \(R\), have indices
\[
j_{0,1}\ (1),\quad j_{1,1}\ (2,3),\quad j_{2,1}\ (4,5),\quad
j_{0,2}\ (6),\quad j_{3,1}\ (7,8),\quad j_{1,2}\ (9,10),\quad
j_{4,1}\ (11,12),\quad j_{2,2}\ (13,14),\quad j_{0,3}\ (15),\quad
j_{5,1}\ (16,17).
\]
Thus the three endpoints have respectively \(8,12,15\) strictly lower modes, below the required \(10,13,16\). The ordering follows from separation in polar coordinates, tabulated Bessel zeros and their strict increase with order. [NIST, zeros](https://dlmf.nist.gov/10.21) · [NIST, tables of zeros](https://dlmf.nist.gov/10.75.iii)

## Five waves above the first order-five doublet

Rescale to the unit disk \(B\) and set \(a=j_{5,1}\). If no uniform margin exists, choose a sequence of collision chambers at frequencies tending to \(a\) from above. Every chamber has at least 16 modes through its frequency and at least ten exactly there. The eighteenth disk level stays strictly above these frequencies squared. Relaxed Dirichlet compactness gives a subsequential limiting nonnegative capacitary measure \(\mu\) on \(B\) and the form
\[
 {\cal X}=H^1_0(B)\cap L^2(\mu),\qquad
 Q_\mu(v)=\|\nabla v\|_2^2+\int |\tilde v|^2\,d\mu .
\]
The zero-extended resolvents converge in norm and the bounded ordered eigenvalues converge. Passing to a subsequence fixes the ten indices exactly at the chamber frequency squared. Thus \(16\le N=N_{\le}(Q_\mu,a^2)\le17\) and \(N_{=}(Q_\mu,a^2)\ge10\). The upper bound is ordinary disk min–max. [Relaxation and norm resolvent argument](two-prescribed-waves-above-the-disk-sextupole.md) · [Bucur, Buttazzo and Stefanelli, §2.2](https://ems.press/content/serial-article-files/36490?nt=1)

On the kernel of projection from the relaxed low spectral space to the fifteen strict lower disk modes, equality holds in \(a^2\|v\|_2^2\le Q_0(v)\le Q_\mu(v)\le a^2\|v\|_2^2\). Hence each vector there belongs to the ordinary order-five doublet and has zero \(\mu\)-energy. If \(N=17\), both doublet profiles have zero \(\mu\)-energy. The sum of their squares is positive for \(0<r<1\), and the center has zero capacity. This forces \(\mu=0\), contradicting the required threshold multiplicity.

When \(N=16\) at most six relaxed eigenvalues are strictly lower. Rotation and scaling give one kernel vector \(g=J_5(ar)\cos(5\theta)\). Its ten equal nodal sectors yield ten independent restrictions \(g_i=g\mathbf1_{S_i}\) with disjoint interiors, zero \(\mu\)-energy and constant Rayleigh quotient \(a^2\) on their span. Orthogonality to the strictly lower relaxed space gives at least four independent coefficient vectors \(c\) for which \(\sum c_i g_i\) is a relaxed eigenfunction. Choose a nonconstant one. At every jump between consecutive coefficients, all \(v\in{\cal X}\) have zero trace along the intervening open ray. Indeed test the weak eigenfunction equation with a smooth cutoff times \(v\) near a compact subarc of that ray. Integration by parts on its two sides gives the coefficient jump times the pairing of the cutoff with \(\partial_\nu g\,\operatorname{Tr}v\) on the ray. There \(|\partial_\nu g|=5J_5(ar)/r>0\). At least two rays have jumps, by cyclic order. [Detailed ray trace argument](two-prescribed-waves-above-the-disk-sextupole.md)

Cutting those rays bounds \(N\) by the ordinary Dirichlet count of the resulting sectors. They have angles \(s\pi/5\) with positive integers \(s\le9\) summing to ten. In each sector the angular orders are \(5l/s\), \(l\ge1\). The first radial roots contribute exactly \(s\) modes. A second radial root can contribute only for \(l<s/2\), because \(j_{5/2,2}>9>a\). A third radial root always exceeds \(a\), since \(5l/s\ge5/9>1/2\) and \(j_{1/2,3}=3\pi>9\). Therefore the total second-root count is an integer strictly less than \(\sum s/2=5\). The sector count is at most 14, contradicting \(N=16\).

For the numerical comparison, the normalized Bessel series at \(x=9\) starts at \(t_0=1\) and has \(t_{i+1}/t_i=-81/[4(i+1)(i+\nu+1)]\). For \(\nu=5/2,5\) the respective sums through \(i=10\) are \(-49444080284237/42643458457600000\) and \(-7475537112578653/2106638509015040000\). Both subsequent alternating tails start negative with decreasing magnitudes. Thus \(J_5(9)<0\), so \(a<9\). Also \(J_{5/2}(9)<0\) and \(j_{5/2,3}>j_{1/2,3}=3\pi>9\). The sign places 9 between the first and second positive zeros of \(J_{5/2}\). [NIST, Bessel zeros and monotonicity](https://dlmf.nist.gov/10.21)

## Three waves and a connected chamber complement

Set \(b=j_{1,2}\) in the unit disk. Suppose collision chambers \(C_j\) have connected complements and \(k_j\to b\) from above. A ten-dimensional low chamber space contains two orthonormal vectors perpendicular to the first eight ordinary disk modes. Extending by zero, their energies lie between \(b^2\) and \(k_j^2\). Disk spectral decomposition and the gap above the doublet give, along a subsequence, strong \(H^1_0(B)\) convergence to an orthonormal basis \(g_1,g_2\) of the doublet. Approximate each vector by \(f_{j,i}\in C_c^\infty(C_j)\) with \(o(1)\) error in \(H^1_0(B)\). For a constant \(c>0\),
\[
 |g_1(r,\theta)|^2+|g_2(r,\theta)|^2=c\,J_1(br)^2.
\]
If the complement of \(C_j\) meets \(B_\rho\) for fixed \(0<\rho<1\), its connectedness and the presence of the disk exterior force it to meet every circle of radius \(r\in(\rho,1)\). At a common point of vanishing of both smooth approximants on each such circle, the one-dimensional \(H^1\) bound gives
\[
 cJ_1(br)^2\le C\sum_{i=1}^2
      \|f_{j,i}(r,\cdot)-g_i(r,\cdot)\|_{H^1(S^1)}^2 .
\]
Integrate on any fixed nontrivial closed radial subinterval of \((\rho,1)\). The right side tends to zero, while the left has positive integral despite the isolated interior radial zero. Thus every compact subdisk lies eventually in \(C_j\).

Six orthonormal exact chamber modes now have weak \(H^1_0(B)\) and strong \(L^2(B)\) limits after zero extension and extraction. Compact inclusion of every interior test-function support permits passage to the Helmholtz equation on \(B\). The six orthonormal limits would lie in a disk eigenspace of dimension two. This contradiction proves the uniform connected-complement margin.
