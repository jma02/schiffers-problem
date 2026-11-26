# One matching obstacle carries every chamber on a comparison-tree path

Fix one incident wave \(e^{ikd\cdot x}\) and its exact complex far field. Let \(\mathcal F\) be the full list of bounded, nonempty \(C^2\) sound-soft solids with connected exterior that reproduce it, in dimension \(n\ge2\). Write \(U_D=e^{ikd\cdot x}+w_D\) in \(E_D=\mathbb R^n\setminus D\), using closed solids, and let \(b(D)\) count the bounded components of \(\{U_D\ne0\}\) in \(E_D\).

**Theorem.** Build the binary comparison tree for any nonempty finite subfamily of \(\mathcal F\). For every completed path ending at \(D\), there exists a matching obstacle \(H\subseteq D\) whose own field has a distinct bounded nonzero component for every edge of the path. If there are \(s\) edges on which the collective exterior stays fixed, then \(b(H)\ge b(D)+s\). Any inclusion-minimal member of \(\mathcal F\) contained in \(H\) also carries all these chambers. The construction works without an a priori bound on the number of material components, with arbitrary \(k,d\). [Binary comparison tree and its two types of charge](../Schiffer_Ansh/scratchpad/soft-fiber-binary-bound.md)

### Selecting the chambers

At a node let \(O\) be the unbounded joint exterior before the chosen edge, and \(O'\) the one after. On every edge where \(O'\supsetneq O\), use the *same terminal candidate* \(D\) to select the witness. The open set \(O'\setminus\overline O\) contains a ball with a point where \(U_D\ne0\). The component of \(\{U_D\ne0\}\) through the point lies entirely in that difference, since \(U_D\) vanishes on both frontiers wherever it is in its physical fluid. It is bounded since \(O\) contains the far exterior. The growth regions along a path have disjoint interiors. Thus all such edges already have distinct witnesses in \(E_D\). This applies also to an owner edge on which the collective exterior grows.

An edge with \(O'=O\) retains owners of one whole material component \(\overline B\) of \(D\). Its entire outside collar belongs to \(O\). Indeed the boundary \(\Gamma\) through the split is a connected compact separating hypersurface. The connected exterior of each owner cannot enter its bounded side \(B\), so the owner fills \(\overline B\). A small outside collar of all of \(\Gamma\) misses the other components of the finitely many owners. It is connected and meets \(O\) at the split patch, hence it lies in \(O'=O\). These locked components are distinct on the path, since every survivor of a previous owner decision includes its whole component and a later split requires a nonowner that is fluid at the mark.

Choose for each such \(B\) a discarded nonowner \(W_B\) at its split. A neighborhood of the marked point \(q\in\Gamma\) is in \(E_{W_B}\). The entire outside collar lies in \(E_{W_B}\), and on it \(U_{W_B}=U_D\) by equality on the parent collective exterior. In particular \(U_{W_B}=0\) on \(\Gamma\cap E_{W_B}\) by continuity from this collar. Some nonzero point of \(U_{W_B}\) lies just inside \(B\) near \(q\). Its full nonzero component \(A_B\) in \(E_{W_B}\) lies in \(B\), as any exit would cross that zero wall or the material of \(W_B\).

### Replacing the locked material components

Take an open neighborhood \(B^+\) of each \(\overline B\) by adjoining a thin outside collar. The finitely many \(\overline{B^+}\) can be chosen pairwise disjoint and clear of the other material components of \(D\). Their boundaries and an open neighborhood of each boundary lie in the respective free outside collars. Replace each \(\overline B\) by \(W_B\cap B^+\), and retain the other components of \(D\). Each replacement consists of whole compact \(C^2\) components of \(W_B\), all contained in \(\overline B\), since \(W_B\) misses a neighborhood of \(\partial B^+\) and the entire collar outside \(\overline B\). This operation cuts no material boundary, even if an inserted component touches \(\Gamma\) from within.

Write \(H\) for the resulting compact solid. Its fluid contains \(E_D\). A new fluid point in \(\overline B\) can follow a path in the connected \(E_{W_B}\) up to its first exit from \(B^+\), where it can proceed to infinity in \(E_D\). Thus \(E_H\) is connected. Define its field on \(E_D\) by \(U_D\) and in \(B^+\cap E_{W_B}\) by \(U_{W_B}\). These open sets cover \(E_H\) and their fields agree on each overlap by the collar equality. The result solves Helmholtz throughout \(E_H\), has the soft trace on every retained and inserted component, and has the prescribed incident and outgoing waves. If all material had disappeared, its scattered wave would be an entire outgoing Helmholtz solution, hence zero. The measured scattered wave is nonzero because a unit-modulus incident wave alone cannot satisfy the Dirichlet condition on \(D\). Therefore \(H\ne\varnothing\) and \(H\in\mathcal F\). Its membership in the original *subfamily* is unnecessary. [Related gluing of disjoint measurement rooms, Experiment 5](../Schiffer_Ansh/scratchpad/soft-fiber-binary-bound.md)

Every old nonzero component in \(E_D\) stays a full nonzero component in \(E_H\). Any path leaving \(E_D\) crosses \(\partial D\), where the glued field is zero at points in \(E_H\), by continuity and the original soft trace. Each \(A_B\) also stays a full component, since the glued field inside \(B\) is the field of \(W_B\) and \(\Gamma\) is a zero surface wherever it belongs to \(E_H\). These new chambers are in distinct components of the terminal material, disjoint from all old ones. This proves both claims about \(H\). The same persistence argument applies whenever \(H'\subseteq H\) are two matching candidates, since their fields agree throughout the connected \(E_H\). Finiteness gives an inclusion-minimal matching candidate below \(H\).

Any subset of the \(s\) replacements works by the same construction. The \(2^s\) choices give distinct matching obstacles below \(D\), since replacing \(\overline B\) frees material just inside the mark \(q\). For the original path the open material interior of \(H\) in particular supplies a ball disjoint from every charged chamber, and it lies outside the initial collective exterior because \(H\subseteq D\). This gives the independence needed to count neutral directions of the measured boundary matrix on the same path. [All-depth measured index](finite-list-private-material-on-every-path.md)

### A list bound from the energy of one candidate at a time

Let \(\mathcal M\) be the inclusion-minimal members of \(\mathcal F\), and set \(b_* = \max_{H\in\mathcal M}b(H)\). The binary tree applied to the full fiber has depth at most \(b_*\), so
\[
                      |\mathcal F|\le 2^{b_*}.
\]
Equivalently at least one inclusion-minimal candidate has at least \(\lceil\log_2 |\mathcal F|\rceil\) bounded nonzero chambers of its own field. The previously established geometric packing bound allowed the witnesses on a single path to come from different fields. If the full fiber is known to be connected-candidate only, the existing linear ordered bound is stronger. [Earlier fixed-candidate charges for the nonowner edges](finite-list-two-counts.md)

For \(0<\tau<1/2\), write
\[
 v_k=\omega_n(j_{n/2-1,1}/k)^n,\qquad
 B_\tau(H)=\int_{E_H} (|w_H|^2-\tau)_+\,dx,\qquad
 B_* = \max_{H\in\mathcal M}B_\tau(H).
\]
These energies are finite by outgoing decay and local finite energy. A bounded chamber \(A\) costs strictly more than \((1/2-\tau)|A|\) and has volume at least \(2v_k\). Therefore, whenever \(L=|\mathcal F|\ge2\),
\[
           B_* > (1-2\tau)v_k\,\lceil\log_2 L\rceil .
\]
In particular \(B_*\le m(1-2\tau)v_k\) for a positive integer \(m\) gives \(L\le 2^{m-1}\). For instance \(B_*\le2(1-2\tau)v_k\) gives at most two candidates even when disconnected candidates occur. The earlier ordered energy bounds required connected candidates. This bound concerns the full fiber or an independently certified upper bound on the minimal candidates' energies. Energies for a selection of nonminimal candidates need not bound the new members produced by gluing. [Single-chamber momentum and energy estimate](scattered-energy-cost-of-a-finite-list-split.md)

### Charging the material and the chambers together

Use the smooth nonresonant reporting enclosure \(\Omega\), exterior mode count \(a\), and measured two-quadrature boundary matrix \(M\) of the [all-path index theorem](finite-list-private-material-on-every-path.md). Enclose every bounded nonzero chamber, as one can by taking a ball in the zero-free far region. Set \(t=k^2\), \(N=N_\Omega^<(t)\), and let \(m(H)=N_{H^\circ}^<(t)\) count the strictly lower Dirichlet eigenvalues on the entire material interior of a candidate \(H\). Every member satisfies
\[
              3b(H)+m(H)+a+n_{\le0}(M)\le N .
\]
Indeed take the two defects zero-filled from the common unbounded nonzero chamber, the exterior test space and the three modes from each bounded chamber of \(H\), as in the [individual chamber bound](finite-list-two-counts.md). The lower material modes are disjoint from the chamber and exterior tests. They are also orthogonal to the defects for \(Q(v,w)=\int_\Omega(\nabla v\cdot\nabla w-tvw)\): on the material a defect is the negative of a regular enclosure solution. In any linear relation, pairing with its material-mode term forces that term to vanish by strict negativity of \(Q\) on this space. The original independence argument then applies. The inequality follows by min–max. Use a test region in the common unbounded nonzero chamber, with a spare accessible ball if its threshold modes are counted unless the real Dirichlet traces are independent.

Applying this inequality to a minimal candidate carrying a longest path gives
\[
      3\lceil\log_2 L\rceil+\min_{H\in\mathcal M}m(H)+a+n_{\le0}(M)\le N.
\]
A certified open region of common material may replace the unknown minimizer's interior in the lower count by domain monotonicity. A proposed list of all minimal candidates can instead be checked with their individual material spectra. The original measured pair of phases supplies \(M\) in both uses. The material count can be zero.
