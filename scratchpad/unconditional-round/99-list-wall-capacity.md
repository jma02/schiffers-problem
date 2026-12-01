# Charging the internal walls of the finite-list witness

Fix one prescribed traveling incident plane, \(t=k^2>0\), and its full complex far field. Suppose a candidate \(D\) has \(h\ge1\) distinct bounded nonzero chambers \(C_1,\ldots,C_h\). In a bounded open reporting region \(X\) containing these open chambers, remove just their **internal walls**
\[
  S=\overline{\bigcup_{j=1}^h(X\cap\partial C_j)}.
\]
All closures here are in ambient space. On \(\partial X\), the cut includes only limits of internal wall points. Fix a ball \(B=B_R\) strictly containing \(\overline X\), put \(T=R^2/(2n)\), \(M_t=(et/(2\pi n))^{n/4}\), and set
\[
         K_t=M_t^2(1+4tT),\qquad \gamma=\operatorname{cap}_B(S).
\]
Capacity uses the energy \(\int_B|\nabla p|^2\) with zero Dirichlet data on \(\partial B\).

**Window count.** The Dirichlet spectrum of \(X\) has at least \(2h\) eigenvalues in \([t-K_t\gamma,t]\), counted with multiplicity. The upper endpoint can be made **strict** if \(X\) is connected and contains an open set disjoint from all the selected chambers. This includes a connected \(X\) containing some open native material. With \(m=N_X^<(t)\), in that case
\[
              m\ge3h,\qquad
              \gamma\ \ge\ \frac{t-\lambda_{m-2h+1}(X)}{K_t}.          \tag{1}
\]
The domain, the chambers and their mutual boundary intersections can be irregular. The number \(2h\) here counts modes in a narrow frequency-squared window. The three-mode count for each chamber also uses its ground state, whose eigenvalue may be far below that window.

To prove the count put \(P=X\setminus S\). The cut misses the interior of each \(C_j\); an interior ball there misses even the closures of the other chambers. Each \(C_j\) is an entire component of \(P\), since its relative boundary in \(X\) was cut. The real and imaginary parts of the native total on \(C_j\) belong to \(H^1_0(C_j)\) by zero-trace truncation and are independent at \(t\) by continuation to the traveling plane at infinity. Extension by zero gives \(2h\) genuine \(P\)-eigenfunctions with disjoint supports between chambers. Write \(p=N_P^<(t)\). Then \(p\ge h\) since each chamber has a strictly lower ground state, and
\[
                   \lambda_{p+1}(P)=\cdots=\lambda_{p+2h}(P)=t .
\]
For each of those slots \(\lambda_i(X)\le t\). The capacitary estimate (A) of the [cut lemma](96-cavity-limit.md) applied to \(X,S\) gives \(t-\lambda_i(X)\le K_t\gamma\). When \(2M_t^2T\gamma\ge1\) this last bound is automatic. This proves the closed-window count.

For the strict upper endpoint, take the \(p\) lower \(P\)-modes together with the \(2h\) specified physical modes, and extend their span by zero to \(X\). Its projection to the strictly lower \(X\)-modes is injective. Otherwise a kernel vector has shifted energy both nonnegative in \(X\) and nonpositive in \(P\). Equality forces all its strictly lower \(P\)-components to vanish and makes it a \(t\)-eigenfunction on \(X\). It is now a combination solely of physical chamber restrictions, hence zero on the omitted open set. Unique continuation gives zero throughout \(X\). Thus \(p+2h\le m\), all the indicated \(X\)-slots lie strictly below \(t\), and at least \(2h\) of them belong to the window. This proves (1), even though a cut consisting of walls can have empty interior. Mere strict domain monotonicity for such cuts would be false.

On a disconnected \(X\) one can also account for the possible loss at the endpoint. Let \(q\) count the components of \(X\) on which the selected chambers have dense union. On every other component a vector in the projection kernel vanishes on an open set, hence throughout that component. On each densely covered component its restriction to a single selected chamber determines it by continuation. This leaves at most two degrees of freedom there. In fact both occur. Dense coverage excludes native material from that component because the solid is the closure of its interior. The native field therefore solves Helmholtz throughout it. Its real and imaginary parts agree almost everywhere with the sums of their zero-extended restrictions to the selected chambers there: any other nonzero chamber would be open and disjoint from the selected chambers, and the native field already vanishes at its remaining zeros. These sums are in \(H^1_0(X)\), solve the equation componentwise and are independent. The kernel thus has dimension exactly \(2q\).

Consequently at least \(2h-2q\) of the window eigenvalues lie strictly below \(t\), and \(N_X^<(t)\ge3h-2q\). One can bound \(q\) without knowing the chambers: let \(Q_X(t)\) count the components of \(X\) on which \(t\) has Dirichlet multiplicity at least two. The construction gives \(q\le Q_X(t)\). In particular, several different components each having a simple eigenvalue at \(t\) contribute nothing to \(Q_X(t)\).

## What this says about the length of the list

The finite-list theorem supplies a witness with at least \(h\) chambers whenever \(L>2^{h-1}\), and a connected witness whenever the connected list has \(L_c>h\). Thus (1), when its reporting-region hypothesis holds, is a necessary capacity cost on **every selection of \(h\) chambers of that witness**. It charges only walls inside \(X\), including internal joint zero walls in the fluid. [One-wave witness theorem](../../finite_list_short.tex) · [Earlier ordered ground-energy costs](87-list-count.md)

For a concrete way to use it, suppose \(X\) contains all possible bounded chambers and every candidate in the comparison has internal chamber walls in \(X\) whose union has relative capacity at most \(\gamma_*\) after closure. This bound can also be given by a known compact set containing those wall portions. Let \(s\) count the eigenvalues of \(X\) in \([t-K_t\gamma_*,t]\). Then
\[
                L\le 2^{\lfloor s/2\rfloor},\qquad
                L_c\le1+\lfloor s/2\rfloor .
\]
Use the half-open window when the open-set hypothesis holds for all possible witnesses. In particular, if the window contains at most one level counted with multiplicity, the comparison is unique. If imposing the wall condition only on a subfamily, the witness of the list theorem must also obey it; a bound on arbitrary selected members does not automatically constrain that witness. At fixed \(X\) with simple Dirichlet spectrum, sufficiently small \(\gamma_*\) makes the closed-window test uniform over a compact positive frequency band, since only finitely many eigenvalues and their gaps enter.

If \(s_<\) counts just the eigenvalues in \([t-K_t\gamma_*,t)\), the bound on the number of chambers per candidate improves to
\[
 h\le \min\bigl\{\lfloor s/2\rfloor,\;\lfloor s_</2\rfloor+Q_X(t)\bigr\}.
\]
Substitute this integer for \(\lfloor s/2\rfloor\) in both list bounds. A single connected component can account for at most one chamber through eigenvalues exactly at \(t\), however large their multiplicity. If it also contains open material of the candidate, it cannot account for even that exception.

The strict endpoint gives a frequency test. Fix a connected \(X\), assume the selected chambers always miss an open subset, and consider a sequence with \(h\ge1\) chambers, \(t_\ell\to t_0>0\), and internal wall capacities \(\gamma_\ell\to0\). The Dirichlet spectrum of this fixed \(X\) is discrete. Eventually the only eigenvalue that could lie in the shrinking half-open window is \(t_0\) itself. Its multiplicity must therefore be at least \(2h\), and
\[
                     0<t_\ell-t_0\le K_{t_\ell}\gamma_\ell .
\]
Even an exact multiple level at \(t_0\) cannot support such a sequence at the *fixed* frequency \(t_\ell=t_0\). A varying comparison frequency must approach that multiple level from above. This conclusion uses the same \(X\) throughout.

Choosing \(X\) matters. If \(X\) strictly encloses the entire closed boundary of a selected chamber, the resulting cut includes a whole enclosing wall. Its equilibrium potential is one throughout that chamber. Therefore \(T\gamma\ge |C_j|\ge M_t^{-2}\), using a unit chamber eigenfunction and the Dirichlet heat bound. Here \(K_t\gamma>t\) and the window gives no improvement on the cumulative count. A natural choice is \(X=\operatorname{int}H_F\), the interior of the complement of the data's unbounded nonzero chamber. It contains every bounded open chamber and automatically discounts walls already on its frontier. If it is connected, each candidate leaves out its own open material from the selected chambers, so the strict version applies. If it is disconnected, the count using \(Q_X(t)\) applies. [Common outer chamber from the measured field](../../finite_list_short.tex)

This narrows the spectral budget when the internal separating set is small. Subsequent tests give upper bounds using [candidate-independent wall locations](100-data-wall.md), [the measured continuation](102-compulsory-core.md), or [work in a region with known pressure](103-pressure-capacity.md). Their size is not guaranteed to exclude an unrestricted last pair.
