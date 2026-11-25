# What phase monotonicity can exclude for a nested pair

Let \(K\Subset D\) be bounded sound-soft \(C^2\) solids with connected exteriors, \(k>0\), \(S_j=I+F_j\) in the free-identity unitary convention, and \(V=S_K^*S_D\). Equality for the prescribed plane wave is precisely \((V-I)\delta_d=0\). The common measured column is \(p=F_K\delta_d=F_D\delta_d\). The single-obstacle range theorem would contradict \(p\in F_K(L^1)\), for example if \(p\) were in a finite sum of **nonzero eigenspaces of \(F_K\)**. Smoothness or membership in a finite-dimensional space belonging to a different operator does not give this range inclusion. Finite-dimensional negative eigenspaces in the usual monotonicity inequalities refer to forms on \(L^2\) incident densities. [Single-obstacle range theorem](traveling-atom-range.md) · [Obstacle monotonicity and the finite-eigenvalue order](https://publikationen.bibliothek.kit.edu/1000123682/87679145)

## An angular operator counterexample to the proposed implication

There exists a reciprocal unitary path \(S(t)=I+\text{smooth kernel}\), \(0\le t\le1\), with strictly positive clockwise generator on every nonzero angular distribution, with all the following properties.

* The relative endpoint has a nonnegative clockwise principal logarithm, injective on \(L^2\). The raw endpoint form \(\operatorname{Re}[i(S(1)-S(0))]\) also has at most two negative eigenvalues.
* The endpoint columns agree for \(\delta_d\). Their common value belongs to neither endpoint far-field range on \(L^1\).

To construct it, let \(H=e^{\Delta_{S^{n-1}}}\), \(B=\varepsilon H\), \(T=e^{-iB/2}\), with \(0<\varepsilon<1/10\). Let \(Jf(\theta)=\overline{f(-\theta)}\) and \(L=\operatorname{span}\{T\delta_d,JT\delta_d\}\). These two distributions have distinct point singularities at \(d,-d\), respectively. Let \(\Pi\) project orthogonally onto \(H^{1/2}L\), and put
\[
 E=\varepsilon H^{1/2}(I-\Pi)H^{1/2}.
\]
Its smooth positive form has distributional nullspace exactly \(L\), since \(H^{1/2}\) is injective on distributions. Both \(E\) and \(H\) commute with \(J\). Let \(P\) project onto the span of \(1,\theta\cdot d\). It is injective on \(L\) for the chosen small \(\varepsilon\): evaluation against these two harmonics at \(d,-d\) gives rows proportional to \((1,1),(1,-1)\) at \(\varepsilon=0\), and the two entries of each row acquire conjugate phases of modulus one and arguments at most \(\varepsilon/2\). Set
\[
 W(t)=e^{-2\pi itP},\qquad S(t)=T W(t)e^{-itE}W(t)T .
\]
The symmetric product gives \(JS(t)J=S(t)^*\). The generator \(iS^*S'\) is a sum of three positive conjugated forms. Its two rightmost contributions evaluated on \(f\) are \(2\pi\|PTf\|^2\) and \(\langle WTf,EWTf\rangle\). If both vanish, \(WTf=Tf\in L\) and \(PTf=0\), hence \(f=0\). All these pairings extend to distributions through smooth kernels.

At the endpoints \(W(0)=W(1)=I\). Thus \(S(0)^*S(1)=T^*e^{-iE}T\). Its clockwise principal logarithm \(T^*ET\) has distributional kernel \(T^{-1}L\), which contains \(\delta_d\) and intersects \(L^2\) only in zero. The positive generator tracked full turns in \(W\) which vanish on taking endpoint principal phases.

For the raw form restrict to \(\Pi H^{1/2}g=0\), a subspace of codimension at most two. There \(\|E^{1/2}g\|=\sqrt{\varepsilon}\|H^{1/2}g\|\) and
\(\|E^{1/2}(T^{\pm1}-I)g\|\le\|T-I\|\|E^{1/2}g\|\), since \(T\) commutes with \(H\). Write \(i(S(1)-S(0))=TE^{1/2}M E^{1/2}T\), where \(M=\int_0^1 e^{-isE}\,ds\). One has \(\|M\|\le1\), \(\|M-I\|\le\varepsilon/2\), \(\|T-I\|\le\varepsilon/2\). Expanding its quadratic form around \(\|E^{1/2}g\|^2\) bounds the error by \((3\varepsilon/2+\varepsilon^2/4)\|E^{1/2}g\|^2\). This proves the negative index bound.

Finally \(F_0=S(0)-I\) and \(F_1=S(1)-I\) are injective even on distributions. For \(F_0\) all the heat multipliers are positive and the phases are strictly between zero and \(2\pi\). For \(F_1f=0\), write \(u=Tf\), giving \(e^{-iE}u=e^{iB}u\). Subtract \(u\) on both sides before pairing with \(u\) and taking imaginary parts. This gives \(\langle u,\sin E\,u\rangle+\langle u,\sin B\,u\rangle=0\). Both forms are nonnegative by smoothing approximation and \(\sin B\ge(\sin\varepsilon/\varepsilon)B\) is strictly positive on nonzero distributions. Hence \(f=0\). Now \(F_j\delta_d=F_jg\) would force \(g=\delta_d\), which excludes \(g\in L^1\). This example concerns angular operators. Realization by a pair of acoustic obstacles is a separate condition.

## The physical resonance condition

For actual closed solids a matching total field of \(K\) restricts to a Dirichlet eigenfunction at \(k^2\) on each connected component of \(\operatorname{int}D\setminus K\). Its real and imaginary parts are independent there by continuation and the traveling-wave behavior at infinity. A nonresonant component or a simple shell eigenvalue therefore excludes a collision. This argument uses no inverse interior boundary map and is valid at interior Dirichlet eigenvalues of either solid. At a multiple shell resonance phase counting constrains multiplicity and winding. A physical example of a full turn is the monopole for concentric 3D spheres \(b-a=\pi/k\), with \(S_0(r)=e^{-2ikr}\) in that channel. The dipole has a different endpoint phase and distinguishes every traveling wave for that pair. [Relative shell counting and spherical calculation](../Schiffer_Ansh/scratchpad/soft-nested-relative-phase-index.md)

The missing step for a general nested pair is a physical estimate excluding the point mass from the **distributional** nullspace of \(V-I\) at such a resonance, or an identity placing \(p\) in the range of one obstacle's \(F_j\). The two endpoint signs above, reciprocity, and strict phase motion together do not supply either step. Exact semidefiniteness of a rotation of the **raw** difference is a stronger sufficient condition already established in the project. [Raw difference criterion](collision-numerical-range.md)
