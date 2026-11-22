# Sharp operator guard for two observed real phases, including intermediate poles

Use the energy trace space on a smooth bounded real test region \(Q\), identifying it with its dual by the real Riesz map. One can use a direct sum of trace spaces on several observation boundaries. Suppose a reference \(K_0\) is known to be occupied, and \(K_0\subset K\subset P\Subset Q\). Use zero extension on the solids. The two endpoint Dirichlet problems on \(Q\setminus K_0\) and \(Q\setminus P\) are nonresonant at \(\lambda=k^2\), with real DtN maps \(\Lambda_0,\Lambda_P\). Put

\[
 J=N^<_{Q\setminus K_0}(\lambda)-N^<_{Q\setminus P}(\lambda),\qquad B=\Lambda_P-\Lambda_0 .
\]

Let \(F\) contain the real measured traces of a traveling wave and \(Z\) the measured conormals minus \(\Lambda_0 F\). Write \(M=F^*Z\), which must be symmetric by Green's identity. The formulas allow more measured columns.

## Equal endpoint count

If \(J=0\), all intermediate Dirichlet problems are nonresonant by domain monotonicity at both eigenvalues adjacent to \(\lambda\). The usual variational difference of the two Helmholtz lifts is orthogonal in the shifted Dirichlet form to the smaller fluid space. Equal indices and nonresonance imply the difference space is nonnegative. Thus \(0\le A_K=\Lambda_K-\Lambda_0\le B\), and \(A_KF=Z\).

Such a bounded intermediate positive operator exists exactly if

\[
 M\succeq0,\qquad \ker M\subset\ker Z,\qquad ZM^\dagger Z^*\preceq B .
\]

For an actual operator, \(F^*A_K F=M\) implies the first two conditions, and the \(A_K\)-Gram matrix for the observed columns and an arbitrary test trace gives the last one by the positive block Schur complement. Conversely \(A_*=ZM^\dagger Z^*\) is positive, satisfies \(A_*F=Z\), is bounded by \(B\), and is the least such positive operator. This permits repeated or dependent measured traces. Materials and operators have different realization requirements.

## Nonzero endpoint count

There is an unconditional guard, even at an intermediate Dirichlet pole:

\[
 n_-\mathcal G\le J,\qquad
 \mathcal G=\begin{pmatrix} M&Z^*\\ Z&B\end{pmatrix}.
\]

For a measured trace column \(f_i\) with physical intermediate solution \(u_i\), use \(u_i-p_0(f_i)\) in the larger zero-trace fluid space. For any test trace \(h\), also use \(p_P(h)-p_0(h)\), with \(p_T\) the endpoint Helmholtz lift. Their real shifted-energy Gram is precisely \(\mathcal G\): the mixed term follows by testing the intermediate equation with \(p_P(h)\), which vanishes on \(K\); all terms with a regular reference lift follow by testing its equation in the larger fluid. Every difference is form-orthogonal to \(H^1_0(Q\setminus P)\). Negative directions of both spaces therefore add. No intermediate DtN map on arbitrary traces was invoked. Failure of the inequality has a finite-dimensional witness. Dependence among the measured traces is allowed in this bound, even when different intermediate conormals at a pole correspond to the same trace. This is the outward-boundary version of the [eroded-room finite Gram test](eroded-room-schur-capacity.md).

The following sharp completion calculation explains exactly the effect of poles. For clarity assume the measured traces are independent and choose coordinates in which \(F\) is an isometric inclusion onto \(V\); retain the corresponding transformed \(Z\). Set \(W=V^\perp\), \(X=P_WZ\), \(Y=P_W(BF-Z)\), \(M'=F^*(BF-Z)\), \(W_0=(X\ker M)^\perp\), \(W_1=(Y\ker M')^\perp\) within \(W\), and \(U=W_0\cap W_1\). Write

\[
 S=B_W-XM^\dagger X^*-Y(M')^\dagger Y^*,\quad
 h=\dim(X\ker M\cap Y\ker M').
\]

For a bounded selfadjoint completion \(A\) with \(AF=Z\), the minimum possible \(n_-(A)+n_-(B-A)\) is

\[
 I=n_-(M)+n_-(M')+\dim X\ker M+\dim Y\ker M'+n_-(S|_U).
\]

First remove the nonzero blocks of \(M,M'\) by Schur congruence. In a selfadjoint block \(\left(\begin{smallmatrix}0&L^*\\L&D\end{smallmatrix}\right)\) with finite-dimensional first space, each independent coupling from \(L\) contributes one negative and one positive direction, and the remaining inertia is that of \(D\) on \((\operatorname{ran}L)^\perp\), with uncoupled zeros. This follows by eliminating the invertible hyperbolic block, whose inverse is zero on the paired second-space diagonal. With \(D=A_W-XM^\dagger X^*\), the two residual negative counts are \(n_-(D|_{W_0})+n_-((S-D)|_{W_1})\). Their sum is at least \(n_-(S|_U)\). Attain this by setting the first compression to zero and the second to the extension of \(S|_U\) by zero on \(W_1\ominus U\). These prescriptions for \(D\) agree on \(U\) and extend boundedly because \(W_0,W_1\) have finite codimension. One may choose a complement to their intersection in each and prescribe the unmixed cross terms arbitrarily.

On the other hand \(\mathcal G\) is congruent on \(V\oplus V\oplus W\) to \(\left(\begin{smallmatrix}M&0&X^*\\0&M'&Y^*\\X&Y&B_W\end{smallmatrix}\right)\), subtracting the first copy of \(V\) from the second. The same elimination then gives \(n_-(\mathcal G)=I-h\), because the two null coupling ranges now enter through their sum.

This latter answer is exactly the minimum in the selfadjoint-relation relaxation. Allow a finite-dimensional vertical conormal space \(T\subset W\), and a bounded selfadjoint \(A_T\) on \(T^\perp\) taking \(F\) to \(P_{T^\perp}Z\). The relation can give arbitrary additional conormal in \(T\). Charge the cost

\[
 \dim T+n_-(A_T)+n_-((P_{T^\perp}B)|_{T^\perp}-A_T).
\]

For any \(T\), compress the full observed Gram by deleting \(T\) from its test-trace space, losing at most \(\dim T\) negatives. The remaining block count is at most the sum of the two indicated operator indices: evaluate their direct sum on \((Fv+w,w)\), with the appropriate sign on \(w\) chosen to give the same congruent block Gram. Explicitly \( \langle A_T(Fv+w),Fv+w\rangle+\langle (B_T-A_T)w,w\rangle=\langle Mv,v\rangle+2\langle Z v,w\rangle+\langle B w,w\rangle\). Thus the total cost is at least \(n_-(\mathcal G)\). Attain it by \(T=X\ker M\cap Y\ker M'\). The two null coupling dimensions each drop by \(h\), while the residual \(U\) and \(S|_U\) are unchanged. The optimal bounded completion on \(T^\perp\) and the added \(\dim T=h\) give \(I-h\).

**What worked.** Occupied references and multiple ports preserve the comparison. The exact full-trace inequality for a nonzero shift is a single measured block inertia; all its violations can be witnessed with finitely many controls. The common null coupling range describes the precise gain from permitting a resonance.

**What failed.** Requiring a bounded intermediate map at every nonzero index shift can spuriously reject compatible data. On a two-dimensional trace space with one observed \(F=e_1\), take \(B=0,\ Z=e_2\). The block has one negative square, while any bounded selfadjoint \(A\) with \(Ae_1=e_2\) has \(\operatorname{rank}A=2=n_-(A)+n_-(-A)\). A vertical line cures the discrepancy. This is an operator example, not a realization claim for obstacles. At a pole with dependent observed traces use the unconditional block inequality directly unless the corresponding vertical outputs have also been retained.
