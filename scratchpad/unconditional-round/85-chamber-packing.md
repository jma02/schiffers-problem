# Packing several chambers at an enclosure eigenvalue

Fix a bounded connected open enclosure \(\Omega\subset\mathbb R^n\), \(n\ge2\), and \(b\ge1\). Set \(\mu=\lambda_{3b}^D(\Omega)\), with multiplicity. Suppose every real eigenfunction at \(\mu\) has fewer than \(2b\) nodal domains. Then a number \(\delta(\Omega,b)>0\) exists such that
\[
 \max_{1\le i\le b}\lambda_3^D(A_i)\ \ge\ \mu+\delta(\Omega,b)
 \tag{1}
\]
for **every** family of \(b\) pairwise disjoint open subsets of \(\Omega\). The sets can be disconnected and can fill the enclosure up to measure zero. The gap depends only on the enclosure and the integer.

For the fixed traveling-wave problem, \(L>2^{b-1}\) forces one candidate to carry \(b\) distinct bounded chambers, each supporting three Dirichlet trials at energies at most \(k^2\). Thus (1) gives \(L\le2^{b-1}\) for \(k^2<\mu+\delta(\Omega,b)\). The connected-candidate bound similarly gives \(L_c\le b\) in this range. This improves the enclosure spectral threshold even for sequences in which material volume tends to zero. The prior material-volume estimate gives a different improvement that uses a positive lower bound on that volume. Classical ground-state partition results compare \(r\) disjoint single-mode cells with \(\lambda_r\); here each cell supplies three modes. [Single candidate carrying the path](../one-candidate-carries-a-finite-list-path.md) · [Material-volume threshold](../material-volume-forces-a-gap-at-the-last-pair.md) · [Helffer, Hoffmann-Ostenhof and Terracini on ground-state partitions](https://doi.org/10.1016/j.anihpc.2007.07.004)

## What equality would force

Call \(b\) triples admissible at energy \(t\) if their entries belong to \(H^1_0(\Omega;\mathbb R)\), are orthonormal within each triple, and every vector in each triple's span has Rayleigh quotient at most \(t\). Require the products of entries in different triples to vanish almost everywhere. Dirichlet modes on disjoint open sets give such triples by zero extension. Bounded energy yields compactness in \(L^2(\Omega)\) of every entry, with weak \(H^1_0\) convergence. Hence admissibility is closed under decreasing energy limits. The product condition passes to the limit in \(L^1\), orthonormality persists, and weak lower semicontinuity gives the energy inequalities for all combinations.

The direct sum of the triples has dimension \(3b\) and the same energy bound. Indeed gradients of Sobolev functions vanish almost everywhere on their zero sets, so distinct triples are also energy-orthogonal. Min–max gives \(t\ge\mu\). If such triples exist at \(t=\mu\), their sum contains a real unit vector \(\phi\) orthogonal to the strictly lower enclosure modes. Its spectral expansion makes it a \(\mu\)-eigenfunction. Decompose \(\phi=\sum_i\phi_i\) in the triple spans. Analyticity and connectedness imply \(\phi\ne0\) almost everywhere. At a point where a triple has any nonzero entry, almost everywhere only that triple can contribute to \(\phi\). Thus \(\phi_i/\phi\) equals zero or one on \(\{\phi\ne0\}\), and each triple has positive-measure support on which its quotient is one. The quotient belongs to \(H^1_{\rm loc}\) on each nodal domain and has zero weak gradient there since it takes only two values. It is therefore constant on each connected nodal domain. This partitions the nodal domains into \(b\) nonempty groups. Every entry of triple \(i\) vanishes almost everywhere outside its group's union.

A group consisting of just one nodal domain \(D\) can support only one independent trial with energy at most \(\mu\). Here is a proof requiring no regularity of the boundary of \(D\). Change the sign of \(\phi\) so that it is positive on \(D\). For bounded \(f\in H^1_0(\Omega)\) supported almost everywhere on \(D\), test the **enclosure** eigenfunction equation with \(f^2/(\phi_++\epsilon)\). This gives
\[
 \int_D\left|\nabla f-\frac{f\nabla\phi}{\phi+\epsilon}\right|^2
  =\int_D|\nabla f|^2-\mu\int_D\frac{\phi}{\phi+\epsilon}|f|^2.
\]
The test is admissible by the Sobolev product and composition rules. Letting \(\epsilon\downarrow0\) and using Fatou proves
\[
 \int_D \phi^2|\nabla(f/\phi)|^2
 \le \int_\Omega(|\nabla f|^2-\mu |f|^2).
 \tag{2}
\]
Truncating \(f\) at heights \(\pm M\) and passing to \(M\to\infty\) gives (2) for arbitrary \(f\). When the Rayleigh quotient is at most \(\mu\), \(f/\phi\) is constant on the connected \(D\). A three-dimensional trial span cannot fit into this one-dimensional space. Hence \(\phi\) has at least \(2b\) nodal domains. Compactness of the triples proves the positive gap in (1) when this count fails.

There is a more precise endpoint test. For each group \(J\) of nodal domains of \(\phi\), let \(X_J\subset H^1_0(\Omega)\) consist of functions vanishing almost everywhere off their union. Equality for the relaxed triples is equivalent to the existence of some \(\mu\)-eigenfunction whose nodal domains partition into \(b\) groups, each \(X_J\) admitting three independent tests with Rayleigh quotient at most \(\mu\) throughout their span. The proof above gives necessity. Taking the tests for the respective groups gives sufficiency. In particular a group of two domains of the *same* sign is also impossible. Apply (2) on their union, with the same sign choice, to see that its low-energy space has dimension at most two. Allowing tests across an internal interface between domains in the same group matters for opposite-sign neighbors. For \(b=2\), the paper's finite-dimensional projection and overlap test will certify the gap at every fixed energy strictly below this relaxed packing threshold: if its projected overlap minima tend to zero, the same compactness argument produces disjoint triples at that energy. [Projection and overlap test, section “Minimum volume shared by distinct inner chambers”](../../finite-list/finite_list.tex)

## Rectangles, including arbitrarily many chambers

On \(\Omega=(0,\sqrt{6/5})\times(0,1)\) the sixth eigenvalue is the simple \(\mu=59\pi^2/6\). In increasing order the six mode pairs are \((1,1),(2,1),(1,2),(2,2),(3,1),(1,3)\), from \(\lambda_{p,q}/\pi^2=5p^2/6+q^2\). Its eigenfunction has three horizontal nodal rectangles. Two chambers would require at least four. Hence \(L\le2\) on an interval extending strictly past \(59\pi^2/6\) in squared wavenumber, provided the hidden hull lies in this enclosure. The proof establishes a positive interval width without assigning it a numerical value.

In every fixed planar rectangle of irrational squared aspect ratio the spectrum is simple, and the \((p,q)\) mode has \(pq\) nodal domains. For side lengths \(a,c\), the arithmetic-geometric mean inequality gives
\[
 pq\le \frac{ac}{2\pi^2}\lambda_{p,q}.
\]
Counting positive lattice points in the corresponding quarter ellipse gives \(\lambda_m=4\pi m/(ac)+o(m)\): unit squares along the ellipse's boundary contribute \(O(\sqrt{\lambda})\) lattice-count error. For \(m=3b\), the number of nodal domains divided by \(b\) is therefore at most \(6/\pi+o(1)<2\). Thus (1) holds at **every sufficiently large** \(b\) in each such rectangle. The argument gives a separate gap for each \(b\).

## Why a geometry-independent uncovered-volume charge needs additional input

Write \(W_{n,k}=\inf\{|A|:\lambda_3(A)\le k^2\}\) over bounded open sets. For every \(b\) and every \(\epsilon>0\), a connected smooth enclosure of volume less than \(bW_{n,k}+\epsilon\) can contain \(b\) disjoint connected smooth sets with third eigenvalues at most \(k^2\). To see this, start with a near-minimizer of the infimum; approximate its first three Dirichlet tests in \(H^1\) by compactly supported smooth functions so their span has quotient at most \(k^2+o(1)\). A finite union of small balls compactly contained in the open set covers those supports. Take a smooth relatively compact neighborhood within the open set around this compact cover, retaining only the finitely many components used. Join its components by finitely many thin tubes with arbitrarily small additional volume, round the joins outwards, and dilate slightly to restore the upper bound \(k^2\). Use \(b\) disjoint translates and connect slightly enlarged copies by further arbitrarily thin tubes to form the enclosing domain. This shows that a universal gain over \(bW_{n,k}\) cannot follow from disjointness, connectedness of the enclosure and third eigenvalues alone. The strict single-chamber gain \(W_{n,k}>2v_k\) remains in force. [Third-eigenvalue volume theorem](../third-dirichlet-eigenvalue-finite-list.md)

Even global analytic continuation of both local quadratures permits zero uncovered area and exact second/third multiplicity in every cell. In the plane take the entire Helmholtz field at \(k^2=5\)
\[
 U(x,y)=\sin x\sin(2y)+i\sin(2x)\sin y
       =2\sin x\sin y\,(\cos y+i\cos x).
\]
Its nonzero chambers are the squares between successive grid lines \(x,y\in\pi\mathbb Z\), each with its center removed. Removing the center preserves the Dirichlet spectrum: a point has zero \(H^1\)-capacity in the plane. The two real quadratures are independent modes at \(\lambda_2=\lambda_3=5<\lambda_4=8\) on every cell. Any \(m\)-by-\(\ell\) rectangle of cells is covered by them up to area zero.

In fact **the enclosure spectral packing bound is attained for every \(b\)** on the strip \(\Omega_b=(0,b\pi)\times(0,\pi)\). Its eigenvalues are \(p^2/b^2+q^2\). Strictly below \(5\) are \(2b-1\) modes with \(q=1\) and \(b-1\) modes with \(q=2\). The two remaining modes \((2b,1),(b,2)\) lie at \(5\), giving \(\lambda_{3b}(\Omega_b)=5\). Exactly \(b\) cells of the same globally analytic field fit there at this energy. Every eigenfunction at this energy has exactly \(2b\) nodal domains. It has the form \(2\sin x\sin y\,(a\cos x+c\cos y)\), and on each cell the coordinates \((X,Y)=(\cos x,\cos y)\) take the cell diffeomorphically to \((-1,1)^2\). The line \(aX+cY=0\) cuts that square into two sign domains. This shows the strict nodal-count cutoff in (1) is sharp. If a positive uncovered volume and strict containment of all chamber closures in the enclosure are required, center a strip with both dimensions increased by the factor \(1+\epsilon\) around the original one. The cell modes still have energy \(5\), the enclosure eigenvalue becomes \(5/(1+\epsilon)^2\), and its uncovered volume tends to zero.

Here the incoming field is a finite superposition of plane waves, and the squares have \(k^2|A|=5\pi^2\). This example tests local propagation, area coverage, exact multiplicity and the enclosure spectrum simultaneously. At the last-pair step \(b=1\) the nodal-count improvement can never apply: every third eigenfunction on a connected enclosure changes sign, so it already has at least two nodal domains. For one free comparison cell, inner exhaustion of the enclosure also makes its third eigenvalue tend to the enclosure's own third eigenvalue. To decide whether that cell can support an actual second obstacle, the argument must use more of the prescribed traveling plane.
