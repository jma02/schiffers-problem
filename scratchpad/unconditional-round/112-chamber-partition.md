# Joint zeros of enclosure modes at the chamber-count threshold

Let \(\Omega\subset\mathbb R^n\) be bounded, open and connected, \(h\ge1\), and put
\[
 \mu=\lambda_{3h}^D(\Omega),\qquad r=3h-N_\Omega^<(\mu).
\]
Thus \(r\) is the position of the \(3h\)-th slot within the eigenvalue cluster, counted from its lower end. Define the packing energy
\[
 P_h(\Omega)=\inf_{\substack{C_1,\ldots,C_h\subset\Omega\\
                     \text{disjoint nonempty open sets}}}
                           \max_i\lambda_3^D(C_i).
\]
It is at least \(\mu\). If the measured hull's interior fits in \(\Omega\), a one-plane list with \(L>2^{h-1}\) or \(L_c>h\) forces \(k^2\ge P_h(\Omega)\). One actual candidate then has \(h\) distinct bounded chambers. Each carries its ground state and two independent real Dirichlet modes at \(k^2\). The earlier scalar test required one enclosure eigenfunction at \(\mu\) with at least \(2h\) nodal domains. Several enclosure eigenfunctions from the same limiting trial space give a stronger condition. [Single-candidate witness](../../finite_list_short.tex) · [Scalar nodal test and its equality cases](85-chamber-packing.md)

**Joint-zero criterion.** If \(r\ge3\), then \(P_h(\Omega)>\mu\). If \(r=2\), equality \(P_h(\Omega)=\mu\) holds **if and only if** there exist two real independent enclosure eigenfunctions \(\phi,\psi\) at \(\mu\) for which
\[
       \Omega\setminus\{x:\phi(x)=\psi(x)=0\}
                     \quad\hbox{has at least \(h\) connected components.}       \tag{1}
\]
For every pair satisfying (1), there are exactly \(h\) such components. Each has one Dirichlet eigenvalue strictly below \(\mu\) and has \(\mu\) as both its second and third eigenvalues. If \(h\ge2\) it has no other eigenvalue at \(\mu\). Those joint nonzero components attain the packing infimum. Whenever the criterion gives a strict gap, the same list bounds \(L\le2^{h-1}\) and \(L_c\le h\) hold on an interval of squared wavenumbers extending beyond \(\mu\), provided the indicated enclosure condition continues to hold.

## A partition shared by the threshold eigenspace in the trial span

Suppose \(P_h(\Omega)=\mu\). Take disjoint sets \(C_{ij}\), \(1\le i\le h\), with their third levels at most \(t_j\to\mu\). Take orthonormal real triples of the first three modes and extend by zero. For a sequence of physical chambers one may instead take the positive ground state and an orthonormal basis of the two physical quadratures at \(t_j=k_j^2\). In either case each triple span has Rayleigh quotients at most \(t_j\). Passing to a subsequence gives strong \(L^2\) and weak \(H^1_0(\Omega)\) convergence of all \(3h\) entries. Distinct limiting blocks have disjoint supports almost everywhere, by convergence of the products in \(L^1\), and hence are also orthogonal in Dirichlet energy. The resulting \(3h\)-space \(V\) has all quotients at most \(\mu\). Its intersection with the orthogonal complement of the strictly lower enclosure modes has dimension at least \(r\) and consists of genuine \(\mu\)-eigenfunctions. Fix an \(r\)-plane \(W\) there with basis \(\phi_1,\ldots,\phi_r\).

Write \(\phi_{ai}\) for the component of \(\phi_a\) in block \(i\). On \(G=\{x:\sum_a\phi_a(x)^2>0\}\), the functions
\[
                \frac{\sum_a\phi_a\phi_{ai}}{\sum_a\phi_a^2}
\]
belong to \(H^1_{\rm loc}(G)\) and take only the values zero and one almost everywhere, by block disjointness. They are therefore constant on each connected component of \(G\), labeling it by one block. All members of block \(i\) vanish almost everywhere outside its labeled union. Every block has nonzero mass and \(G\) has full measure by interior analyticity. Thus \(G\) has at least \(h\) components.

On each component \(J\) of \(G\), every restriction from \(W\) is a Dirichlet eigenfunction at \(\mu\). The restriction map is injective by unique continuation. To check the boundary condition, each \(\phi_a\) vanishes on \(\partial J\cap\Omega\). Its positive and negative scalar truncations at height \(\epsilon\), restricted to \(J\) and extended by zero, vanish near each interior frontier point. They are locally Sobolev in \(\Omega\), have finite energy and are dominated in modulus by \(|\phi_a|\in H^1_0(\Omega)\), so the Sobolev ideal property places them in \(H^1_0(\Omega)\). Their quasi-continuous representatives vanish quasi-everywhere off \(J\), so they belong to \(H^1_0(J)\). Letting \(\epsilon\downarrow0\) gives the restriction assertion. The eigen-equation follows on testing inside \(J\). [Chamber restriction by truncation](../../finite_list_short.tex#L292)

Suppose \(r\ge2\). The ground state on each connected \(J\) is simple, so its eigenvalue is strictly below the \(r\)-fold level supplied there. Choose any \(\ell\) of the components. Their ground states and \(r\) restricted eigenfunctions apiece span \((r+1)\ell\) nonpositive directions for the form shifted by \(\mu\). Project this space onto the strictly lower enclosure modes. A kernel vector is a global \(\mu\)-eigenfunction, since its quotient is both at most and at least \(\mu\). Its ground-state coefficients vanish by strict negativity on those directions. Its restriction to any selected \(J\) thus lies in \(W|_J\) and determines it by continuation. The kernel has dimension at most \(r\), giving
\[
                       (r+1)\ell-r\ \le\  N_\Omega^<(\mu)=3h-r.          \tag{2}
\]
Taking \(\ell=h\) proves \(r\le2\). For \(r=2\) it also rules out \(\ell>h\), and each block labels exactly one component. Conversely, if (1) holds, each of any \(h\) such components gives three admissible tests by the same restriction argument. This proves equality. At \(r=2,\ell=h\), one extra strictly lower mode in any component could be added to the trial space with the same kernel bound. The resulting dimension contradicts (2). For \(h\ge2\) an extra threshold mode in one component gives the same contradiction by bounding the kernel rank using a different component. These arguments prove the criterion, including the strict gap by compactness of the limiting triples.

## What each near-extremal physical chamber retains

At \(r=2\) and saturation, write \(J_i\) for the joint nonzero component labeled by \(i\). For any \(\phi\in W\), use its fixed coefficients in the limiting \(3h\)-space to form approximants in the original triples. Their sum converges **strongly** in \(H^1_0(\Omega)\), since its limiting eigenfunction attains the upper energy bound and its \(L^2\)-norm converges. Weak lower semicontinuity in each of finitely many disjoint blocks gives convergence of the Dirichlet energies separately. Thus each block approximant converges strongly to \(\mathbf1_{J_i}\phi\).

These two strong approximations clear every compact \(K\Subset J_i\) in relative Dirichlet capacity:
\[
                    \operatorname{cap}_{B}(K\setminus C_{ij})\to0
\]
for a fixed ball \(B\) enclosing \(\overline\Omega\). Indeed \((\phi^2+\psi^2)^{1/2}\) has positive minimum on \(K\). The norm of the pair of block approximants converges strongly in \(H^1\) to the norm of its limiting pair, and the approximants vanish quasi-everywhere off \(C_{ij}\). A fixed smooth cutoff times the truncated absolute error divided by that positive minimum is a capacity test. Multiplying interior smooth trials in \(J_i\) by one minus such cutoffs gives strong admissible approximations on \(C_{ij}\). In particular
\[
             \limsup_j\lambda_1(C_{ij})
                         \ \le\ \lambda_1(J_i)\ <\ \mu.
\]
For each block approximant above its shifted energy at \(t_j\) tends to zero by strong convergence and the eigen-equation on \(J_i\). In the physical triple this energy is exactly \(-[t_j-\lambda_1(C_{ij})]\) times the squared ground-state coefficient. That coefficient must therefore be zero in the limit. The restrictions of \(\phi,\psi\) are independent on every \(J_i\), exhausting the two remaining slots. Consequently the span of the normalized physical quadratures on every chamber converges in \(H^1\) to \(\operatorname{span}\{\mathbf1_{J_i}\phi,\mathbf1_{J_i}\psi\}\) along the extracted sequence. This follows by inverting the fixed two-by-two matrix of coefficients, without assuming any lower bound on the original phase Gram determinants.

The normalized nonnegative ground-state limits have unit \(L^2\) mass supported on their corresponding \(J_i\) up to a null set. If every \(H^1_0(\Omega)\) function supported almost everywhere on \(J_i\) belongs by restriction to \(H^1_0(J_i)\), as for a Lipschitz cell, then these ground states converge strongly to the normalized ground state of \(J_i\). Indeed the weak limit gives the matching lower Rayleigh bound, the displayed upper bound gives equality, and equality gives strong convergence. For cells with internal cracks, almost-everywhere support alone supplies no trace condition on the cracks. The joint-mode and compact-interior capacity conclusions require no such regularity.

## A square where the scalar nodal count permits saturation

On \(\Omega=(0,\pi)^2\) take \(h=2\). The first six squared frequencies are \(2,5,5,8,10,10\), so \(\mu=10,\ r=2\). Its whole eigenspace has basis
\[
                        \sin x\sin(3y),\qquad \sin(3x)\sin y .
\]
The difference is a nonzero multiple of \(\sin x\sin y\,(\cos^2 y-\cos^2 x)\). Its diagonal nodal lines give four nodal domains, meeting the previous scalar threshold \(2h=4\). But the two basis modes vanish simultaneously only at the four points \((a\pi/3,b\pi/3)\), \(a,b\in\{1,2\}\). Removing them leaves a connected square. By (1), \(P_2(\Omega)>10\), and a measured hull's interior contained in this square has \(L\le2\) throughout some positive-width band above \(10\). No numerical gap width is asserted.

The opposite endpoint occurs on \((0,h\pi)\times(0,\pi)\) at \(\mu=5\), where the two modes \(\sin x\sin(2y)\) and \(\sin(2x)\sin y\) have \(h\) joint nonzero components, the cells of width \(\pi\) with their centers removed. Their doublet is the second and third eigenvalue on each cell. The known standing-wave example realizes the packing equality for every \(h\). Its illumination differs from one prescribed traveling plane. The joint-zero criterion decides a spectral packing obstruction and leaves physical attainability of the endpoint partitions open. [Strip modes and illumination](85-chamber-packing.md)
