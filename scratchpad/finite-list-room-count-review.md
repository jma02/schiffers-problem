# Connected truth and disconnected rivals in the finite sound-soft list

Fix one prescribed traveling plane wave at \(k>0\) in \(\mathbb R^n\), \(n\ge2\), and its complete complex far field. Candidates are nonempty bounded regular open solids with compact \(C^2\) boundary and connected exterior. Suppose the list \(\mathcal F\) contains a connected candidate \(D\). Other candidates may have any finite number of components.

Exactly one intrinsic room has a nonzero partial far field. This locates every connected candidate. Certifying \(D\) against **all** rivals requires settling two independent questions. Does the compulsory room admit another filling? Does any other room admit even one individually insertable component? The second question can always be tested against additions of a single component to \(D\). The first permits replacement of \(D\) by several components within its own room.

## The polynomial for optional additions

Let \(G_j\) be the components of the interior of the compact set hidden from the measured nonzero exterior, \(\mathcal P_j\) the finite set of realized open fillings, and \(Q_j\) the partial far field of that room's share of the measured source. The full list is the Cartesian product of the \(\mathcal P_j\). A room has an empty choice exactly when \(Q_j\equiv0\). There is at least one compulsory room, since assembling only empty rooms would give zero scattering. The connected \(D\) occupies one room, so there is exactly one compulsory room \(G_*\), and \(D\subset G_*\). This conclusion alone does not count the fillings of \(G_*\). [Room product and partial far fields, §§2–4](../Schiffer_Ansh/scratchpad/recovered-room-product-audit.md) · [Existing component polynomial, Experiment 1](../Schiffer_Ansh/scratchpad/soft-component-count-from-one-wave.md)

In each optional room define a finite graph \(H_j\). A vertex is a single connected material component that is a realized filling on its own in \(G_j\). Join two distinct vertices when their closed solids intersect. Write \(I_j(z)=\sum_{S}z^{|S|}\), summed over the independent vertex subsets, including the empty subset. Write \(a_b\) for the number of fillings with \(b\) components in \(G_*\), and \(A(z)=\sum_{b\ge1}a_bz^b\). Then the exact component enumerator is
\[
 \boxed{\quad \sum_{L\in\mathcal F} z^{\,b(L)}
                  =A(z)\prod_{j\ne *} I_j(z).\quad}                 \tag{1}
\]
It also counts occupied rooms. Replacing each optional factor by \(1+y_j(I_j(z)-1)\) marks precisely the nonempty choices in that room. Formula (1) gives the optional factors in terms of individual components and pairwise intersections, without testing arbitrary unions by forward solves.

To prove the graph characterization, freeze the other rooms and choose the empty option in \(G_j\). Its physical field is the common reference for testing all optional walls. If \(L\in\mathcal P_j\) is nonempty, the corresponding global solid contains this reference solid. Their fields agree on the entire exterior of the larger solid by Rellich and continuation. The reference field therefore has zero trace on every component of \(\partial L\). Each individual component, and any subset of the components, may be added using that same field. Conversely, a collection of individually valid components with pairwise disjoint closures can all be added at once. Their walls have zero trace for this one field. A finite disjoint union of admissible smooth filled components still has connected exterior, by detouring along disjoint exterior collars. The room product permits freezing the same choices elsewhere throughout, even when room closures meet. This proves both directions. Equivalently the optional single-component test uses zero trace of the known room field \(W_j\) on its proposed wall, in the notation of the exterior Dirichlet test. The corresponding planar mixed-boundary graph construction already appears in the cited work. [Single-room exterior test, §1](../Schiffer_Ansh/scratchpad/room-dirichlet-to-far.md) · [Planar optional-component graph](../Schiffer_Ansh/scratchpad/mixed-stream-rooms.md)

Let \(v_j=|V(H_j)|\), \(V=\sum_{j\ne *}v_j\), and \(N_b=|\{L\in\mathcal F:b(L)=b\}|\). Taking the coefficients of degree one and two gives
\[
                     N_1=a_1,\qquad N_2=a_2+a_1V .                 \tag{2}
\]
Each of the \(V\) vertices gives a distinct two-component generator \(D\cup C\) for this particular \(D\). If any rival occupies an optional room, at least one such generator exists, even when that rival also replaces the filling of \(G_*\). Conversely a nonempty optional vertex supplies such a rival. Thus \(N_2<N_1\) forces every optional room always to be empty. When \(G_*\) has a unique filling, \(A(z)=z\), and \(N_2=V\). In that case **absence of a two-component rival is equivalent to uniqueness among rivals of every component count**. When \(G_*\) has several fillings, the same test still detects every optional-room ambiguity by comparing \(D\) only with \(D\cup C\) for \(C\) in those rooms.

## Local binomial bounds and a packing certificate

Let \(m_j\) be the maximum number of disjoint connected open subsets of \(G_j\) with third Dirichlet eigenvalue at most \(k^2\). Write \(B(m,s)=\sum_{i=0}^{\min(m,s)}\binom mi\) for integers \(s\ge0\). Freeze every other room and run the finite-family splitting tree on this local family. All fixed solids in the other rooms can be put in the common core, and all their free points reach the collective exterior. This bounds the depth by \(m_j\). Each owner bit records a new whole component **in the varying room**, since a fixed outside wall cannot split candidates. Padding terminal words with nonowner bits therefore gives an injection of local fillings with at most \(s\) components into binary words of length \(m_j\) with at most \(s\) ones. In an optional room the empty choice belongs to the local list. Applying this with \(s=1\) gives \(1+v_j\le1+m_j\). In the compulsory room it gives \(a_1\le m_*+1\). [Component-count binomial, §1](finite-list-component-and-wall-audit.md) · [Localization of the splitting budget, Experiment 2](../Schiffer_Ansh/scratchpad/soft-component-count-from-one-wave.md)

For an optional room, counting subsets of its vertices now yields the coefficientwise bound \([z^s]I_j(z)\le\binom{m_j}{s}\), with zero when \(s>m_j\). The general component-count tree by itself only bounds **cumulative** counts. For the global count at cutoff \(c\ge1\), one consequence of (1) is
\[
 \sum_{b\le c}N_b
 \ \le\ \sum_{s=0}^{c-1}
      [z^s]\!\prod_{j\ne *}I_j(z)\ B(m_*,c-s)
 \ \le\ \sum_{s=0}^{c-1}\binom{\sum_{j\ne *}m_j}{s}B(m_*,c-s).  \tag{3}
\]
The compulsory room consumes at least one physical component even on a terminal tree word with no owner bits.

There is a second cost inside an optional room. Suppose an independent subset of \(s\ge1\) vertices gives a **proper** nonempty filling of \(G_j\). The empty-choice field has two linearly independent real quadratures at eigenvalue \(k^2\) on each of the \(s\) solid interiors and on at least one connected open component of the remaining room fluid. The latter exists because the finite smooth filling is regular open and proper. The traces vanish on the boundaries of these regions, including the intrinsic room frontier. Positive and negative level truncations give \(H^1_0\) membership there. Linear dependence on any open piece would continue to the whole empty-choice exterior and contradict the incident traveling wave at infinity. A connected region has a simple ground state, so each of these \(s+1\) disjoint regions has third eigenvalue at most \(k^2\). Consequently
\[
                     s+1\le m_j\qquad\text{for a proper filling}.    \tag{4}
\]
A full filling is possible only as the one connected open set \(G_j\). When \(G_j\) itself has a compact one-sided \(C^2\) wall the full room is an admissible option. The empty-choice field vanishes on its wall, other selected solids are disjoint by the room junction estimate, and the assembled exterior is connected. [Optional-room wall and eigenfunction proof, §8](../Schiffer_Ansh/scratchpad/divisor-boundary-parity.md)

In particular an optional room has \(m_j\ge1\), and if \(m_j=1\) its polynomial is exactly \(1+z\) when it can be filled completely, and \(1\) otherwise. When \(m_j\ge2\), even without computing \(H_j\) we have the improved total bound
\[
                         I_j(1)\le 3\,2^{m_j-2}.
\]
Indeed \(v_j<m_j\) gives at most \(2^{m_j-1}\) independent subsets. If \(v_j=m_j\), at least one pair of vertices must be incompatible by (4), since two or more disjoint closed components cannot fill the connected \(G_j\). The subsets containing this pair exclude at least \(2^{m_j-2}\) of the \(2^{m_j}\) possibilities.

Here is a certificate against **unrestricted** rivals. If \(m_*=0\) and every optional room has \(m_j=1\), let \(t\) count those optional rooms with an admissible full \(C^2\) wall. Then
\[
               \sum_{L\in\mathcal F} z^{\,b(L)}= z(1+z)^t .
\]
The depth-zero bound fixes the compulsory filling, which has one component because the list contains a connected candidate. Each remaining room is decided by (4). Hence there are exactly \(2^t\) global generators, \(\binom{t}{b-1}\) with \(b\) components. In particular \(t=0\) certifies equality for every rival with no prior upper bound on its components. One may replace \(m_*=0\) by any independent certificate that \(G_*\) has a unique local filling. A sufficient size test for \(m_j\le1\) is \(|G_j|<2v_{k,n}\), where \(v_{k,n}=2\omega_n(j_{(n-2)/2,1}/k)^n\) is the two-nodal-domain Faber–Krahn lower bound on each packed volume. The analogous bound \(|G_*|<v_{k,n}\) gives \(m_*=0\). Existence of a traveling-wave datum with \(t>0\) is a separate question. [Packing and spectral bounds, Experiment 4](../Schiffer_Ansh/scratchpad/soft-fiber-binary-bound.md)

## Why one nonzero partial far field cannot settle the count

The list of zero versus nonzero \(Q_j\) determines which constant terms are one. The positive-degree coefficients contain more information. With just one compulsory room, each of \(A(z)=z\), \(2z\), and \(z+z^3\) obeys the constant-term constraint and the local binomial upper bounds for \(m_*\ge1\). For example, \(z\) and \(z+z^3\) both give one connected candidate and no two-component candidate. These formal polynomials show that the occupation and counting identities alone permit either outcome. Realizing the second polynomial with physical traveling-wave data would require a separate construction. Formula (2) gives the added information once the compulsory filling is certified.
