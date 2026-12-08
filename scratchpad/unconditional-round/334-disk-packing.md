# Every planar disk threshold after the first has a chamber-packing gap

Let \(B\) be the open unit disk, \(b\ge2\) an integer and \(\mu_b=\lambda_{3b}(B)\), counted with multiplicity. Then
\[
 \inf_{\substack{C_1,\ldots,C_b\subset B\\
                  \text{nonempty disjoint open sets}}}
                 \ \max_{i\le b}\lambda_3(C_i)>\mu_b .                 \tag{1}
\]
Consequently there exists \(\eta_b>0\) such that, for one prescribed traveling wave, at most \(2^{b-1}\) candidates can lie in one common closed disk of radius \((\sqrt{\mu_b}+\eta_b)/k\). At most \(b\) members of this list are connected. The same bounds apply to the full fibre if its measured hidden set fits in the disk. The obstacle class is the one in the one-wave finite-list theorem. The gaps are allowed to depend on \(b\). For \(b=2\) the comparison is with the second radial zero \(j_{0,2}=5.520078\ldots\). For \(b=1\) the abstract packing infimum equals \(\lambda_3(B)\) by inner disk exhaustion. [List theorem and path witnesses](../../finite_list_short.tex) · [Disk-list setting](334-disk-list.md)

The general compactness and nodal-domain criterion were proved in 85, and the joint-eigenfunction refinement in 112. The disk calculation below supplies a uniform high-mode estimate, a finite exact check, and a two-cell argument for the three thresholds where the scalar nodal count alone allows equality. [Scalar packing theorem](85-chamber-packing.md) · [Joint-zero refinement](112-chamber-partition.md)

## What a limiting packing must support

By the scalar packing theorem, equality in (1) would produce \(b\) mutually disjoint three-dimensional trial spaces supported in \(B\), each with all Rayleigh quotients at most \(\mu_b\). Their direct sum contains a real enclosure eigenfunction \(\phi\) at \(\mu_b\) orthogonal to the strictly lower eigenspaces. The nodal domains of \(\phi\) partition into \(b\) groups. Every entry of a trial space is supported almost everywhere in the union of its group's nodal domains, and each group contains at least two. For the last assertion, the ground-state identity on a single labeled nodal domain forces every trial there with quotient at most \(\mu_b\) to be a multiple of \(\phi\). This argument does not require trace regularity of limiting trial supports. Hence equality would require at least \(2b\) nodal domains. An absence of limiting triples gives a strict gap by weak \(H^1_0(B)\) and strong \(L^2(B)\) compactness. [Proof at equality and passage to the limit](85-chamber-packing.md)

On the disk write \(R=j_{m,p}=\sqrt{\mu_b}\), where \(m\ge0\) is angular order and \(p\ge1\) the radial index. Distinct integer orders have no common positive Bessel zero. Thus every real eigenfunction at this level has precisely \(2mp\) nodal domains for \(m>0\), or \(p\) for \(m=0\). The cosine and sine combinations only rotate the sector partition. [Disk eigenfunctions and nodal counts, Bobkov](https://ems.press/journals/dm/articles/8965567)

## An effective large-frequency estimate

For \(0\le u\le R\) put \(G_R(u)=\pi^{-1}\int_u^R\arccos(v/R)\,dv\), and continue \(G_R\) by zero to the right. If \(N_m(R)=\#\{p:j_{m,p}\le R\}\) and \(0\le m\le R\), the Bessel zero counting inequalities of Filonov, Levitin, Polterovich and Sher imply
\[
 G_R(m)-5/4\ \le\ N_m(R)\ \le\ G_R(m)+1/4 .
\]
Indeed their Proposition 3.1 bounds the two counts for the function and its derivative above by \(\lfloor G_R(m)+1/4\rfloor\) and below by \(\lfloor G_R(m)+3/4\rfloor\), respectively. Interlacing gives \(N_m(R)\ge N'_m(R)-1\), also using their zero-at-origin convention for \(J'_0\). [Bessel counting inequalities, Proposition 3.1](https://doi.org/10.1007/s00222-023-01198-1) · [Interlacing of Bessel zeros](https://dlmf.nist.gov/10.21)

Let \(N(R)\) count all disk frequencies through \(R\) with multiplicity. Convexity of \(G_R\) and the trapezoidal inequality on successive unit intervals give \(G_R(0)+2\sum_{m\ge1}G_R(m)\ge 2\int_0^R G_R(u)\,du=R^2/4\). The integral follows by changing integration order and integrating \(v\arccos(v/R)\). Hence \(N(R)\ge R^2/4-5(2R+1)/4\). Since the disk multiplicity is at most two, the position \(3b\) of this occurrence is at least \(N(R)-1\).

For \(0\le x\le1\), convexity of \(\arcsin\) on \([0,1/\sqrt2]\) gives \(\arccos x=2\arcsin\sqrt{(1-x)/2}\le(\pi/2)\sqrt{1-x}\). Therefore, with \(x=m/R\),
\[
 mG_R(m)\le \frac{R^2}{3}x(1-x)^{3/2}
 \le R^2\,\frac{2}{15}(3/5)^{3/2}<R^2/16 .
\]
For \(m>0\) this gives \(3mp<3R^2/16+3R/4\). If \(R\ge53\), then \(R^2/16>13R/4+9/4\). The lower bound on \(N(R)-1\) thus gives \(3mp<3b\). The radial case has \(p\le R/\pi+1/4<2b\) by the same lower bound. This proves the strict nodal cutoff throughout \(R\ge53\).

## The finite spectrum and the three exceptions

The [rational Bessel checker](334-disk-spectrum.py) orders 346 distinct positive roots through \(53\), giving 675 disk eigenvalue slots and covering every \(2\le b\le225\). For \(b\ge2\), the only indices \(3b\) in this range where the nodal count reaches \(2b\) are

| \(b\) | \(m\) | \(p\) | Nodal domains |
| ---: | ---: | ---: | ---: |
| 4 | 4 | 1 | 8 |
| 6 | 3 | 2 | 12 |
| 8 | 4 | 2 | 16 |

Each count equals \(2b\). Therefore every group in a limiting partition would consist of exactly two cells. Rescale the disk to radius \(j_{m,p}\) so that the threshold eigenvalue is one. Each cell has angular width \(\pi/m\). Its radial interval is \((0,j_{m,1})\) or, for \(p=2\), \((j_{m,1},j_{m,2})\). The separated angular orders and the following comparisons show that *every* pair of cells supports at most two variational modes through one.

- If the cells do not share an edge, each carries just its simple ground state through one. Contacts at finitely many corners do not join their Dirichlet spaces.
- Two angular neighbors in the same radial interval make a sector of angle \(2\pi/m\) on that interval. Its angular orders are \(m/2,m,3m/2,\ldots\). Order \(m\) has its simple radial ground at one. All higher angular orders have radial ground strictly above one, by the positive centrifugal term. On the inner interval the second radial eigenvalue of order \(m/2\) is above one since \(j_{3/2,2}>j_{1,2}>j_{3,1}\) and \(j_{2,2}>j_{4,1}\). On the outer annular interval conjugation by \(\sqrt r\) gives the one-dimensional Dirichlet operator \(-\partial_r^2+((m/2)^2-1/4)/r^2\). Its second eigenvalue is at least \(\{2\pi/(j_{m,2}-j_{m,1})\}^2>1\), since both radial widths are less than four. Thus order \(m/2\) contributes at most one further mode.
- Two radial neighbors form a sector of angle \(\pi/m\) on \((0,j_{m,2})\). Order \(m\) gives its first two radial modes through one. All other orders start above one since \(j_{6,1}>j_{3,2}\) and \(j_{8,1}>j_{4,2}\).

Here monotonicity in Bessel order follows also from the radial Rayleigh quotient. The integer-order comparisons and the two widths are checked in the finite certificate. For the support statement, extend the \(H^1_0(B)\) trials by zero to the plane. On the interior of the closed union of two edge-neighbor cells the boundary is piecewise smooth Lipschitz, so an \(H^1\) function zero almost everywhere outside belongs by restriction to its Dirichlet space. For cells meeting only at corners, first truncate the trial to be bounded and cut it off near the finitely many contacts using logarithmic cutoffs of vanishing Dirichlet energy. The same restriction on the separate cells, followed by removal of the cutoffs and truncations, gives their Dirichlet direct sum. This justifies the two-mode comparison for all the limiting trials.

A group of two cells therefore cannot accommodate its required three-dimensional nonpositive trial space. This eliminates all three exceptional disk levels and proves (1). Finally the comparison tree for a sublist in one closed disk only charges chambers inside that disk: a growth edge opens a region outside the previous collective exterior, which already contained the exterior of the disk, and a fixed-exterior edge charges a chamber inside a terminal material component. The general tree requires \(b\) chambers once \(L>2^{b-1}\). The connected sublist requires \(b\) once \(L_c>b\). Scaling (1) and choosing a closed interval strictly inside the resulting open gap gives the stated bounds. The radius condition involves one common disk; separately placed reporting disks need a different enclosure argument.
