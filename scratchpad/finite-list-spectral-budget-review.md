# A sharper singleton test for one prescribed sound-soft wave

Fix \(k,d\) and the complex far field in all observation directions. Use the smooth nonresonant enclosure \(\Omega\), the real two-quadrature matrix \(M\) and the Dirichlet counts of the [prescribed-column bound](finite-list-for-prescribed-columns.md). Write \(t=k^2\) and \(N=N_\Omega^<(t)\). Counts include multiplicities. All candidates are bounded \(C^2\) sound-soft solids with connected exterior.

## Zero eigenvalues of the measured matrix count toward uniqueness

Let \(T\) be any certified open part of the common fluid accessible from infinity in \(\Omega\). Set \(a=N_T^\le(t)\) if the certified accessible exterior contains an open ball in \(\Omega\setminus\overline T\). In all cases one may use \(a=N_T^<(t)\), or take \(T=\varnothing\). **Two distinct candidates require**
\[
             N\ \ge\ a+n_{\le0}(M)+3 .
\]
Thus \(N-a-n_{\le0}(M)\le2\) certifies a singleton. For example, with \(N=3\), \(a=0\), a positive semidefinite \(M\) with a zero eigenvalue suffices. The previous negative-inertia bound alone permits two in this case.

To prove it, let \(O\) be the unbounded joint exterior of a proposed pair. Choose the member \(D_i\) for which some interior of the other solid lies in its fluid. A connected component \(C\) of \(E_i\setminus\overline O\) meeting that interior supports the two independent real quadratures of \(U_i\) as zero-trace eigenfunctions at \(t\). Its simple ground state lies strictly below \(t\). At a frontier point in \(E_i\), the common field tends to the other candidate's zero trace from \(O\). Signed truncation then gives \(H^1_0(C)\), including at irregular boundary points. Let \(V_C\) be the span of these three tests and \(V_T\) the selected spectral subspace on \(T\), both zero-extended.

For a real phase combination \(\lambda\), let \(w_\lambda=u_{O,\lambda}^0-p_\lambda\), where \(p_\lambda\) is the regular enclosure solution with the same outer Dirichlet trace. The form \(Q(v,w)=\int_\Omega(\nabla v\cdot\nabla w-tvw)\) on the defects has Gram matrix \(M\). Every defect is \(Q\)-orthogonal to \(V_T\) and \(V_C\). Crucially, if \(w_\lambda=v_T+v_C\), restriction to the open material interior of **this same** \(D_i\) gives \(p_\lambda=0\) there, hence throughout \(\Omega\). With the spare ball, \(u_{O,\lambda}\) now vanishes on it. When using strictly lower modes on \(T\), pairing the equality with \(v_T\) first forces \(v_T=0\), so \(u_{O,\lambda}=0\) on \(O\cap\Omega\). Either conclusion forces \(\lambda=0\) by continuation and the traveling incident field at infinity. The entire nonpositive spectral subspace of \(M\) therefore adds its dimension to \(V_T\oplus V_C\). Min–max on nonresonant \(\Omega\) proves the claim. For several prescribed waves the same proof gives \(a+n_{\le0}(M_{\rm red})+t_n(h)\) for a first split, where \(M_{\rm red}\) uses a basis of the \(h\) independent physical quadratures. Redundant measured phases must be removed before counting its zero eigenvalues. [Boundary-form identity](../Schiffer_Ansh/scratchpad/collective-exterior-probe-index.md)

## When the two sides of a nonnested pair can both be counted

Let \(L\) be the union of **all** components of \(E_1\cap E_2\) on which the two physical totals coincide, including \(O\). For each \(i\) choose a component \(C_i\) of \(E_i\setminus\overline L\) containing some open material of the other solid. Nonnesting ensures both exist. The same frontier proof gives a ground state and the two physical eigenfunctions on each \(C_i\). Their intersection lies in trapped joint-fluid components on which the continuations differ as functions. In particular, if the totals agree on every joint-fluid component (which includes the case of connected joint exterior), the two charges are disjoint. A nonnested collision then requires
\[
                        N\ \ge\ a+n_-(M)+6 .
\]
When the remaining budget is three, four or five, matching candidates with compatible continuations must therefore be nested. An equal-volume prior rules out distinct nested solids. For strictly nested walls the two sides supply only one discrepancy. [Matched and mismatched pockets](../Schiffer_Ansh/scratchpad/planar-mismatch-pocket-spectrum.md)

There is an exact finite trial-space test even with mismatched pockets. Choose an \(L^2(C_i)\)-orthonormal basis \(v_{ia}\) of the three tests on each side, starting with the ground state. Put \(B_{ab}=Q(v_{1a},v_{2b})\), an integral supported on \(C_1\cap C_2\), and \(A_i=\operatorname{diag}(\lambda_1(C_i)-t,0,0)\). The six vectors are independent: on each side's private open material the opposite triple vanishes, and any combination of the local eigenfunctions is analytic inside its connected \(C_i\). Their Gram matrix \(G\) has diagonal blocks \(A_i\) and off-diagonal blocks \(B,B^\mathsf T\). Consequently
\[
              N-a-n_-(M)\ \ge\ n_{\le0}(G)\ \ge\ 6-\operatorname{rank}B .
\]
For the last inequality the off-diagonal block matrix has precisely \(\operatorname{rank}B\) positive eigenvalues, and adding the negative semidefinite diagonal cannot increase that number. Thus with residual count three, a nonnested collision requires an invertible \(3\times3\) overlap matrix. Counting both triples in full merely because the *material* differences are disjoint would miss this overlap.

At residual count exactly three, a single discrepancy has precisely one lower mode and multiplicity exactly two at \(t\), by using its whole nonpositive spectral subspace in the same count. On a smooth outer patch of a nested shell, away from the inner wall, its two measured real conormals must therefore span the conormal traces of this exact double eigenspace. The trace map there is injective by zero Cauchy data and continuation. Failure of this source test rejects the proposed shell. The spectral count by itself still allows a nested doublet.
