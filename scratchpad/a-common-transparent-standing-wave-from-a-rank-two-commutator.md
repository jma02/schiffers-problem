# A rank-two scattering commutator forces a common transparent standing wave

Fix two distinct bounded sound-soft solids with one-sided Lipschitz walls and connected exteriors in dimension \(n\ge2\). Suppose they give the same full complex far field for the traveling wave with direction \(d\) at wavenumber \(k>0\). Normalize their scattering operators as \(S_j=I+F_j\), with \(S_j\) unitary. Set \(A=S_1-S_2\) and
\[
                 H=A^*A-AA^*.
\]
The positive and negative eigenvalues of \(H\) come in opposite pairs with the same multiplicities. At least one such pair occurs. **If just one pair occurs, both solids are transparent to the same real entire incident field**
\[
    P(x)=\cos(kd\cdot x+\phi)+
          \int_{S^{n-1}}e^{ik\theta\cdot x}g(\theta)\,d\sigma(\theta),
       \qquad g(-\theta)=\overline{g(\theta)},\quad g\in C^\infty .
       \tag{1}
\]
In particular \(P\) vanishes on both complete walls, and \(k^2\) is an interior Dirichlet eigenvalue of **every material component of both solids**. If even one component is nonresonant, every matching pair has at least two positive and two negative eigenvalues of \(H\). The common transparent field in (1) also gives a third independent field on every geometric discrepancy whenever the measured far field and its antipodal conjugate are linearly independent.

The full operators here belong to the proposed candidates. The commutator is generally unavailable from the measured column alone. The claims are necessary conditions on any last pair on the deterministic list. [Earlier nonnormality criterion](traveling-atom-range.md) · [Scattering normalization and reciprocity, Section 4](https://www.math.ucdavis.edu/~saito/data/scattering/colton-coyle-monk-inv-acoust-scat.pdf)

## Finite-dimensional space of common inputs

Use angular distributions and set \(V=\ker A\). Each \(F_j\) and its adjoint map distributions to smooth functions. Put \(Jg(\theta)=\overline{g(-\theta)}\), so \(JS_jJ=S_j^*\). With \(f=F_1\delta_d=F_2\delta_d\), the measured wave and its time reverse give
\[
       u=\delta_d\in V,\qquad v=JS_1\delta_d=\delta_{-d}+Jf\in V,
       \qquad F_1u=f,\quad F_1v=-Jf.
       \tag{2}
\]
In fact \(S_jJS_j=J\), and \(S_jv=\delta_{-d}\). A nonempty soft obstacle has \(f\ne0\), since the traveling incident field cannot vanish on its boundary.

Let \(G\) be the unbounded common exterior. A geometric discrepancy \(C\) is a nonempty connected component of \(E_j\setminus\overline G\), where \(E_j\) is one candidate's exterior. Such a bounded component exists on at least one side of a distinct pair. For any input in \(V\), exterior uniqueness identifies its two total fields on \(G\), so the total for candidate \(j\) has zero trace on the boundary of \(C\). Every point of this boundary in \(E_j\) lies on the other wall, accessible in the closure of \(G\). On the rest of the boundary the original Dirichlet condition applies. The local \(H^1\) solution is continuous up to each Lipschitz wall, by the boundary Hölder estimate for the harmonic lifts \(e^{ks}\Re U,e^{ks}\Im U\) with zero Dirichlet trace. This also applies to distributional angular inputs, whose incident fields are entire smooth functions of position. Signed truncations give membership in \(H^1_0(C)\) even when \(C\) has irregular frontier. Restriction to \(C\) is an injective complex-linear map of \(V\) into the Dirichlet eigenspace at \(k^2\). Indeed, vanishing propagates through the connected \(E_j\), which makes the entire incident wave outgoing, hence zero. Fourier injectivity on the frequency sphere then gives zero input. Write \(h_C\) for this finite eigenspace dimension. [Geometric discrepancy and restriction argument](../Schiffer_Ansh/scratchpad/reversed-column.md) · [Lipschitz wall and truncation proof, section 2](../finite-list/finite_list.tex)

Define
\[
       b=\dim(V+S_1V)-\dim V .
\]
The identity \(A^*S_1=-S_2^* A\) gives \(S_1V=\ker A^*\) on distributions. As these spaces have the same dimension, \(b\) is the rank of \(A^*|_V\). Choose a \(b\)-dimensional complement of its kernel in \(V\). There the form \(\|Ax\|_2^2-\|A^*x\|_2^2\) is negative definite. Distributionally approximate its finite basis by smooth functions. Smoothing gives convergence of every Gram entry, hence a negative definite subspace of \(L^2\) of the same dimension. Thus \(H\) has at least \(b\) negative eigenvalues. Reciprocity gives \(JHJ=-H\), proving the pairing and the same lower bound on positive inertia.

## What is lost upon applying the smoothing part

Write \(F=F_1\) and \(V_s=V\cap C^\infty\). The space \(N=V\cap\ker F\) consists of common transparent inputs, since \(F_1=F_2\) on \(V\). Set \(N_s=N\cap C^\infty\). With \(\pi:V\to V/V_s\) the quotient map, one has
\[
              \operatorname{codim}_{V/V_s}\pi N\ \le\ b .             \tag{3}
\]
Indeed \(V+S_1V=V+FV\), so \(b=\dim V-\dim N-\dim(FV\cap V)\). The last intersection consists of smooth functions and is \(L^2\)-orthogonal to \(N_s\). For \(z\in N_s\), unitarity gives \(F^*z=-S_1^*Fz=0\), and testing against a distributional input to \(F\) preserves this orthogonality. Thus \(\dim(FV\cap V)\le\dim V_s-\dim N_s\), which proves (3).

The classes of \(u,v\) in (2) span a two-dimensional space \(X\) with representatives consisting of the atoms at \(d,-d\) up to smooth corrections. The entire plane wave at \(d\) plus any smooth Herglotz correction cannot vanish on the whole wall of a bounded solid. Indeed the joint complex zeros of that field and its Schwarz conjugate project along \(d\) into a proper complex analytic subset of \(d^\perp_{\mathbb C}\), by the single-atom theorem. Projecting the whole real wall of a bounded solid covers the projection of its interior, which contains an open ball in real \(d^\perp\). In particular \(\pi u\notin\pi N\), so \(b\ge1\). If \(b=1\), (3) forces \(X\cap\pi N\) to be a line. Choose a common transparent representative \(a\delta_d+c\delta_{-d}+g_0\) of a nonzero class in that line, with \(g_0\) smooth. Both atomic coefficients are nonzero by the same single-atom argument. The entire incident field vanishes on both walls. A real quadrature has a nonzero atomic part for some choice of phase, since at least one of the real and imaginary parts retains an atom. After multiplication by a real constant that quadrature is exactly (1). Its angular distribution is nonzero, so unique continuation ensures that its restriction to each material interior is a nonzero Dirichlet eigenfunction. This proves the assertion whenever \(H\) has only one positive eigenvalue. The same conclusion holds whenever \(b=1\), independently of any upper bound for the inertia of \(H\). [Single-atom exclusion with an arbitrary smooth correction](traveling-atom-range.md)

For a fixed reference solid and fixed \(k\), all collisions having \(b=1\), even with different rivals, occur on **at most one unoriented incidence axis**. Indeed if (1) occurs for axes \(d,e\), apply the reflection constraint for entire incident fields on the reference wall. For the initial planar slice in that argument, take the slice through an interior material ball, spanned by \(d\) and a real unit vector in \(d^\perp\) separating the projections of the second field's atoms. The common real zeros project onto an interval in the transverse coordinate because for every line through the ball parallel to \(d\), an endpoint of material lies on the wall. Thus the restricted common complex zero set contains an irreducible curve with nonconstant transverse projection. Otherwise its countably many curve components with constant projection and isolated points could project to only a countable set. The first entire field is nonzero on the complex slice by growth of a cosine atom along the imaginary \(d\) direction. The proof of the reflection constraint now applies to this common curve, starting at any regular nonvertical germ. Each atom of the second field must have a distinct partner obtained by reflection across \(d^\perp\). Its only atoms are \(e,-e\), so \(e=\pm d\). Over all positive frequencies of a fixed reference the set of these exceptional axes is at most countable, since the frequency squared must belong to the discrete interior Dirichlet spectrum of any one fixed component. [Reflection constraint and its proof](unique-deficient-direction.md#a-real-branch-of-the-complex-wall-detects-the-atomic-frequencies)

## What a two-dimensional discrepancy allows

Let \(r=\dim_{\mathbb C}\operatorname{span}\{f,Jf\}\in\{1,2\}\). If a geometric discrepancy has \(h_C=2\), (2) and injectivity give \(V=\operatorname{span}\{u,v\}\). The space \(FV=\operatorname{span}\{f,Jf\}\) is smooth and \(V\cap C^\infty=0\). Therefore **\(b=r\)**, and measured rank two forces at least two positive and two negative eigenvalues of \(H\) in this last-doublet case. The entire coincidence space is explicit even for general distributional illuminations.

More generally, if \(b=1\) and \(r=2\), (2) shows that \(F\) is injective on \(\operatorname{span}\{u,v\}\). The transparent input in (1) is therefore a third independent member of \(V\), giving \(h_C\ge3\) on every geometric discrepancy. If \(r=1\), the two original inputs still give \(h_C\ge2\). For either rank the connected discrepancy has a strictly lower ground state. Consequently, for the candidate \(D_j\) in whose exterior \(C\) lies, any connected bounded Lipschitz enclosure \(\Omega\) containing both solids and \(C\) strictly inside satisfies
\[
    N_{\Omega}^{<}(k^2)\ \ge\ N_{D_j^\circ}^{\le}(k^2)+r+2
                           \ \ge\ \#\{\text{components of }D_j^\circ\}+r+2
                           \qquad(b=1).
\]
Use all material modes through \(k^2\), the discrepancy ground state, and \(r+1\) independent discrepancy modes at \(k^2\). Their zero extensions have disjoint material and fluid supports and vanish on a spare enclosure ball. If their dimension exceeded the strict lower count, a nonzero trial orthogonal to all lower enclosure modes would have Rayleigh quotient exactly \(k^2\) and would be an enclosure eigenfunction. Vanishing on the spare ball contradicts continuation. In particular the minimal strict enclosure counts are four at rank one and five at rank two in this case.

These conditions leave pairs with two or more opposite eigenvalue pairs of \(H\) unrestricted by (1). The shared standing wave in the rank-two commutator case is forced by the governing operators. The two candidates still have the same measured traveling-wave column. A reciprocal analytic operator example has exactly the two inputs (2) in its coincidence space and only one matching plane-wave direction, even with one physical endpoint. [Operator example and physical limitation](single-complex-root-unitary-model.md)
