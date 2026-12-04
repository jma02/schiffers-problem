# Every fixed finite Laurent oval has only finitely many exceptional incident directions

Fix \(k>0\). Let \(D\) be a bounded planar sound-soft Jordan solid with exterior conformal parametrization
\[
 f(w)=a w+b_0+b_1/w+\cdots+b_m/w^m,\qquad a\ne0.
\]
Assume \(f\) is one-to-one and regular up to the unit rim on its exterior side. **Only finitely many \(d\in S^1\) can admit any different admissible sound-soft rival with the same full far field at \((k,d)\).** Rivals are arbitrary \(C^2\) obstacles with connected exterior, including disconnected solids. The original Laurent coefficients and \(k\) stay fixed; the competitor can vary with \(d\). For a translated, rotated or scaled disk (\(m=0\)), every direction identifies the disk by the [soft disk theorem](../scratchpad/soft-disk-angular-fibers.md). For \(m\ge1\) take \(b_m\ne0\).

## 1. A joint family of waves on a compact parameter annulus

The map \(f:\mathbb C^*\to\mathbb C\) is proper because its modulus diverges at both 0 and infinity. In particular \(f^{-1}(D)\) is in the interior of a fixed compact annulus \(A\Subset\mathbb C^*\). On the full parameter cylinder the native lifted field \(V(w,\zeta)\) exists for every incident parameter \(\zeta\in\mathbb C^*\), where \(d(\zeta)=((\zeta+\zeta^{-1})/2,(\zeta-\zeta^{-1})/(2i))\). At real incidence \(|\zeta|=1\) this is the usual physical wave on \(|w|>1\). On \(\mathbb C^*\) it satisfies
\[
                   \Delta_w V+k^2|f'(w)|^2 V=0 .
\]

Here the developed family is jointly real analytic in the two real spatial coordinates, holomorphic in \(\zeta\), and of finite incident-parameter order even after a small complexification of any compact spatial patch. To verify the bound, the physical field on an exterior real collar of any fixed finite log width is bounded by \(C\exp(C(|\zeta|+|\zeta|^{-1}))\) using the fixed exterior solution operator. The estimates in the [global Laurent lift, Experiment 1](../scratchpad/algebraic.md), from odd reflection and the finite Fourier shifts of \(k^2|wf'(w)|^2\), are linear estimates of the lifted field on each fixed compact log cylinder by its exterior collar norm. The constants there depend on the chosen positive Fourier width and cylinder, and are independent of \(\zeta\). Thus each width can be taken strictly larger than the continuity width needed on the target chart. The same inward Fourier evolution works for a small complex radial displacement on a smaller strip: the free multiplier costs \(e^{|n||\Delta s|}\), paid from the width reserve, and the finite set of analytic coefficient modes stays bounded. This supplies the complex spatial bound and joint holomorphy by locally uniform convergence of the linear construction. Equivalently one can use the [real-ray angular translation and inward Volterra argument](half-rim-reachable-area.md) at arbitrary finite depth. Critical parameters are regular points of the pulled-back equation.

Define \(S=\{w:V(w,e^{it})=0\text{ for every real }t\}\). The integral of \(|V(w,e^{it})|^2\) over one period is a real-analytic defining function. On a neighborhood of \(A\) the real joint zero set
\[
 \{(w,d): V(w,d)=0,\; w\notin S,\; f'(w)\ne0,\; d\in S^1\}
\]
has local dimension at most one. Indeed every noncritical \(w\) is reached from the native physical exterior along a parameter path avoiding the finite set of critical parameters. Local inverse charts of \(f\) along this path supply the spatial continuation tube and the finite incident-parameter order required by the [angular trace lemma, §1](../scratchpad/soft-angular-exceptional-rivals.md). Self-overlap of its physical images is allowed since the path specifies the sheet.

Restricted to \(A\times S^1\) the displayed set is globally subanalytic by finite compact coordinate charts, including the removal of \(S\) and of the critical parameters. Hence only finitely many directions have a fiber of dimension one. For each remaining direction its fiber is a finite set, even if some of its points approach \(S\) as the incident direction varies. Adding the finitely many critical parameters to that fiber leaves a finite set \(F_d\). Thus every zero of \(V(\cdot,d)\) in \(A\) lies in \(S\cup F_d\).

## 2. A buried rival would create infinitely many eigenfunctions in one bounded region

Exclude the finite protruding-direction set by the [physical exterior theorem, §2](../scratchpad/soft-angular-exceptional-rivals.md). Planar same-side contact shows that a different contained rival is strictly buried, \(K\Subset D^\circ\), since the true wall is a single Jordan curve. Fix also a direction outside the finite set in §1. Suppose this \(K\) matches. The physical rival total \(U_K\) equals the native total in the exterior of \(D\), so by continuity its trace vanishes on all of \(\partial D\), as well as on \(\partial K\).

Choose the connected component \(P\) of \(f^{-1}(D^\circ\setminus K)\) adjoining the inside of a regular true-rim chart. Such a chart has an inner open collar because \(K\) is strictly buried. Its closure \(\bar P\) is compact in the interior of \(A\). In \(P\) the developing native field satisfies
\[
                          V(w,d)=U_K(f(w),d).
\]
They agree across the starting rim by continuation from the exterior in that regular chart. On all of \(P\) both sides solve the same analytic equation, including at critical parameters by conformal covariance of the Laplacian. Connected unique continuation gives the identity. The boundary of a connected component of the open preimage maps into \(\partial D\cup\partial K\): a small connected neighborhood of any interior point of the preimage belongs entirely to one component. The physical zero traces and the identity give \(V(\cdot,d)=0\) on \(\partial P\).

It follows that \(\partial P\subset S\cup F_d\). Every other native wave \(V(\cdot,e)\), \(e\in S^1\), therefore vanishes there except at a finite set of points. Both real parts of this assertion, for the real and imaginary quadratures, give \(V(\cdot,e)|_P\in H^1_0(P)\). For detail, use boundedness and smoothness on a neighborhood of \(\bar P\), multiply by logarithmic cutoffs vanishing near \(F_d\) with gradient \(L^2\) norm tending to zero, and then truncate signed values close to zero. Each truncated restriction has compact support in \(P\); norm convergence follows by Sobolev locality at the zero level. This works for any bounded open \(P\), without regularity assumptions on its boundary.

On this one bounded region every such restriction now belongs to the kernel of the Dirichlet operator \(-\Delta-k^2|f'|^2\). Its kernel is finite-dimensional by compactness of \(H^1_0(P)\hookrightarrow L^2(P)\) and boundedness of \(|f'|\) on \(\bar P\). Yet the restrictions at any finite set of distinct directions are complex-linearly independent: a linear dependence on \(P\) continues on the full cylinder and hence to the physical exterior. There the corresponding finite superposition of distinct incident planes would decay at infinity as an outgoing scattered wave. Its expanding-ball mean square tends to the sum of squared coefficients, so they are all zero. This contradiction excludes \(K\) and proves the theorem.

**Consequence for chosen waves.** For any finite list \((k_j,d_j)\), every sufficiently small nonzero rotation of this very Laurent oval is identified against all rivals by each listed wave in its own experiment. On a fixed list of countably many Laurent ovals and prescribed frequencies, the common excluded directions form at most a countable set. No probability distribution is used. The theorem does not identify which individual directions, if any, are exceptional for an arbitrary unmodified oval.

**What worked.** Properness confines the entire pulled-back discrepancy to one fixed compact set. The finite angular theorem controls every zero there except the common locus and finitely many points. A bounded region with such a boundary would be a Dirichlet region for infinitely many independent physical incident waves.

**Where the argument stops.** An analytic conformal map with an infinite Laurent tail need not tend to infinity at the puncture, or admit the joint global lift used here. For an array of several true Laurent components, the real exterior collar in one component's parametrization may meet another component at finite radius. The single-host proof requires a global native lift, and does not extend to that array merely because each separate boundary chart is Laurent. Earlier finite-Laurent results compare two Laurent candidates, or construct perturbed shapes with full uniqueness at every wave. [Comparison of two Laurent candidates](../scratchpad/algebraic.md) · [Perturbed Laurent shapes](../scratchpad/finite-laurent-mixed-all-rivals.md)
