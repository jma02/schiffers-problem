# Testing a fixed shell doublet by translating the inner obstacle

Fix strictly nested planar \(C^2\) sound-soft solids \(K\Subset D^\circ\) with connected exteriors and connected bounded shell \(C=D^\circ\setminus K\). Suppose \(\lambda=k^2\) is an isolated Dirichlet eigenvalue of \(C\) of real multiplicity exactly two. For an \(L^2(C)\)-orthonormal real eigenbasis set \(b_j=\partial_{\nu_K}\phi_j\) on the inner wall, with normal pointing out of the material. The real symmetric matrix
\[
 M(a)_{ij}=\int_{\partial K}(a\cdot\nu_K)b_i b_j\,ds
\]
gives the two first derivatives of the cluster under translation \(K\mapsto K+ta\) through its eigenvalues. The sign is positive because the inner normal of the shell is \(-\nu_K\). When only the signs and determinant identities below are used, any real basis is allowed.

**If the two eigenvalue slopes have opposite signs for every nonzero translation, the unchanged pair has different complex far fields for every single traveling plane wave at \(k\).** More generally a rank-two map \(a\mapsto M(a)\) permits a match only if the quadratic form \(Q(a)=\det M(a)=a^\mathsf{T}Ha\) is indefinite. For an actual returning direction \(d\) and \(e\) obtained by rotating \(d\) counterclockwise by \(\pi/2\) one must have
\[
             Q(e)>0,\qquad
             \operatorname{tr}M(e)\ d^\mathsf{T}He<0 .
\]
In particular both principal axes of \(H\) are excluded. The strict sign chooses at most one orientation even on an axis passing the first test. An explicit family of nonsymmetric analytic pairs has the opposite-slope property at its exact first shell doublet. [Annulus construction](asymmetric-annuli-with-indefinite-translation-pencils.md)

## Bilinear pressure and transport of the original wave

At a collision \(U=u+iv\) for the plane wave \(e^{ikd\cdot x}\) gives a real basis \(u,v\) on \(C\). Independence follows by continuation throughout \(E_K\) and the plane wave asymptotic. Write \(q=\partial_{\nu_K}U\). The Hermitian and bilinear translation pressures are the real vector \(P=\int_{\partial K}\nu_K|q|^2\) and the complex vector \(B=\int_{\partial K}\nu_K q^2\). In the normalization \(U-e^{ikd\cdot x}=r^{-1/2}e^{ikr}F(\omega)+O(r^{-3/2})\),
\[
 P=2k^2\int_{S^1}(\omega-d)|F(\omega)|^2\,d\omega,\qquad B=\beta d ,
\]
where \(\beta\) is a fixed nonzero normalization factor times \(F(-d)\). In particular \(d\cdot P<0\) since \(F\) is nonzero and analytic. For the second assertion let \(W_a=(a\cdot\nabla-ik\,a\cdot d)U\). It is outgoing, has wall value \((a\cdot\nu_K)q\) and has far field \(ik\,a\cdot(\omega-d)F(\omega)\). Green's *bilinear* identity between \(W_a\) and \(U\) pairs the traces at the wall into \(a\cdot B\). At infinity the two outgoing terms have zero bilinear pairing, and pairing against the incident plane evaluates the far field of \(W_a\) at \(-d\), times a fixed nonzero constant. The Hermitian momentum identity uses the same column. The arguments apply to the original fixed shape at its measurement frequency. [Momentum identity in all dimensions](../Schiffer_Ansh/scratchpad/plane-wave-wall-momentum-tensors.md) · [Bilinear pressure and torque](../Schiffer_Ansh/scratchpad/nested-translation-and-torque-pencil.md)

Let \(\widetilde M\) be expressed in the physical basis \(u,v\), by real congruence from \(M\). Its trace is \(P\cdot a\), and \(\widetilde M_{11}-\widetilde M_{22}+2i\widetilde M_{12}=\beta(d\cdot a)\). Thus
\[
 4\det\widetilde M(a)=(P\cdot a)^2-|\beta|^2(d\cdot a)^2,\qquad
 \widetilde M(e)=\tfrac12(P\cdot e)I .
\]
Congruence multiplies \(Q\) by one positive constant. For all pencil ranks \(M(e)\) must therefore be definite or zero. If the pencil has rank two it cannot be zero on \(e\). Moreover \(\beta\ne0\), since otherwise all matrices have the same scalar matrix direction in the physical basis. Also \(P\) and \(d\) must be independent, since otherwise \(\widetilde M(a)\) depends only on \(a\cdot d\). The displayed determinant then factors into two distinct real linear forms. This proves \(\det H<0\) and \(Q(e)>0\), and shows that a matching rank-two pencil requires both nonzero backscatter and nonzero transverse momentum transfer.

Polarization of the determinant and evaluation at \(e\) yield two dimensionless identities involving only the specified shell, incidence and measured pressures:
\[
 \frac{P\cdot a}{P\cdot e}=\frac{e^\mathsf{T}Ha}{Q(e)},\qquad
 \frac{|\beta|}{|P\cdot e|}=\frac{\sqrt{-\det H}}{Q(e)} .
\]
For the second identity take the matrix determinant of the polarized form \((P P^\mathsf T-|\beta|^2dd^\mathsf T)\), and use \(|\det(P,d)|=|P\cdot e|\). For the first sign test \(M(e)\) is definite with the sign of \(P\cdot e\), so its trace in any real basis has this sign. Combining the first identity at \(a=d\) with \(P\cdot d<0\) gives the strict inequality stated above. If the pressure vector is supplied, \(H^{-1}P\) fixes the line of \(e\). These are obstructions before trying to extend either shell eigenfunction to infinity.

## Computing at most two oriented incidences from zeroth and first angular moments

The pressure and the wave direction can both be unknown. For each real conormal \(b_j\) compute \(h_j(\omega)\), the far field of the outgoing negative single layer \(-S^+_{\partial K}b_j\), with the normalization above. It is a known fixed scalar multiple of \(\int_{\partial K}e^{-ik\omega\cdot y}b_j(y)\,ds_y\). The two functions require no exterior boundary solve. Define
\[
 A=2\int_{S^1}\omega\,\Im(h_1\overline{h_2})\,d\omega,\qquad
 G_{ij}=\Re\int_{S^1}h_i\overline{h_j}\,d\omega,\qquad S=H-k^4 AA^\mathsf T .
\]
These integrals and the original pressure pencil suffice to return a list of **at most two oriented directions containing every actual match**. A list with no entries excludes the fixed pair at every direction using only these moments. The test applies to any isolated shell doublet and to zero backscatter.

For a hypothetical match write \(W\) for the invertible real coefficient matrix of \(u,v\) in the original real eigenbasis, in its two columns. Put \(\delta=\det W\ne0\) and \(m=\int|F|^2>0\). The physical far field is \(F=\sum_j(W_{j1}+iW_{j2})h_j\) by the Dirichlet representation. Since the \(b_j\) are real, \(h_j(-\omega)\) is a common unit factor times \(\overline{h_j(\omega)}\). The even terms in the intensity have zero first moment and the odd term is \(2\delta\Im(h_1\overline{h_2})\). Hence
\[
 m=\operatorname{tr}(GWW^\mathsf T),\qquad
 \int\omega |F|^2=\delta A,\qquad P=2k^2(\delta A-md).
\]
The following are all the rank cases.

1. For a rank-two pencil form \(S\) above. A match requires \(\det S<0\). Take the two real null lines \(e^\mathsf{T}Se=0\). For each unit representative \(e\), set \(d=-Re\), where \(R\) rotates counterclockwise by \(\pi/2\). Retain only representatives satisfying \(Q(e)>0\) and
   \[
              e^\mathsf{T}S d=-k^2\operatorname{tr}\bigl(G\,\operatorname{adj} M(e)\bigr).
   \]
   At most **one** representative on each line passes. The earlier drag inequality also applies.
2. For rank one, factor \(M(a)=(v\cdot a)M_0\), with a fixed nonzero real vector \(v\) and a nonzero symmetric matrix \(M_0\). If \(A\) is parallel to \(v\), including \(A=0\), only the two directions on the line of \(v\) need be considered. If these vectors are independent, \(M_0\) must be definite. Choose the factor signs to make it positive. The only candidates are the unit vectors, if any, among
   \[
       \frac{\displaystyle \sigma A/\sqrt{\det M_0}-v/k^2}
            {\displaystyle\operatorname{tr}(G M_0^{-1})},
              \qquad \sigma=1,-1 .
   \]
   When the denominator vanishes no direction matches.
3. A rank-zero pencil excludes every direction by strict drag.

For the rank-two formula, bilinear pressure factorization gives
\[
 a^\mathsf{T}Sa=-2k^4(m/\delta)(A\cdot a)(d\cdot a)
           +\left(k^4(m/\delta)^2-|\beta|^2/(4\delta^2)\right)(d\cdot a)^2 .
\]
In particular \(S(e,e)=0\) and \(S(e,d)=-k^4(m/\delta)A\cdot e\). The latter is nonzero, since \(P\cdot e=2k^2\delta A\cdot e\ne0\) at rank two. This proves \(S\) is indefinite. From \(W^\mathsf TM(e)W=(P\cdot e)I/2\) infer \(WW^\mathsf T=k^2\delta(A\cdot e)M(e)^{-1}\) and \(Q(e)=k^4(A\cdot e)^2\). Substitution for \(m/\delta\) gives the displayed adjugate formula. Reversing the sign of \(e,d\) keeps the nonzero left side fixed and reverses the right side, because the adjugate is linear for two-by-two matrices. If \(\det S\ge0\) there is consequently no match, even when \(H\) by itself admits directions with \(Q(e)>0\).

In this case a further simple check often leaves at most one direction. Write \(g\cdot e=\operatorname{tr}(G\,\operatorname{adj}M(e))\). On either null line of \(S\), \(|e^\mathsf{T}S d|=\sqrt{-\det S}\). Two surviving lines would therefore give \(|g\cdot e_1|=|g\cdot e_2|\ne0\). Their unit representatives may be chosen symmetric about an eigenaxis of \(S\), and their two coordinates in its eigenbasis are nonzero. The equality forces \(g\) to be an eigenvector of \(S\). Thus \(g\ne0\) with \(Sg\) nonparallel to \(g\) allows at most one oriented direction after the moment test.

At rank one \(P\) lies on the line of \(v\) and is nonzero. If \(A\) is on this line, the Hermitian momentum formula puts \(d\) on it as well. If \(A\) is independent of \(v\), the same formula forces \(d\) off this line. Both components of the bilinear force also lie on the complex span of \(v\); since \(B=\beta d\), necessarily \(\beta=0\). In the physical quadrature basis \(W^\mathsf T M_0 W=cI\), with \(c\ne0\). This proves definiteness and allows \(c>0\) after the sign choice. Now \(P=2cv\), \(m=c\,\operatorname{tr}(G M_0^{-1})\), and \(\delta=\sigma c/\sqrt{\det M_0}\). Substitute in the same Hermitian formula to obtain the two vectors. If \(A\cdot v\ne0\) these have different lengths, so at most one is a unit vector. All the tests concern a prescribed pair without any incident-direction sweep. A surviving direction can be checked with the full conormal or the interior single-layer criterion. [Exact test on the fixed pair](finite-list-interior-layer-test.md)

## The translated Dirichlet spectrum near a double eigenvalue

Decompose the matrix in an orthonormal eigenbasis as
\[
 M(a)=(t\cdot a)I+\begin{pmatrix}(La)_1&(La)_2\\(La)_2&-(La)_1\end{pmatrix},
\]
with a real \(2\times2\) matrix \(L\). If \(L\) is invertible, the eigenvalues separate to first order in every direction. Under any match one must have \(\lVert L^{-\mathsf{T}}t\rVert>1\). Indeed for \(e=d^\perp\) the matrix is nonzero and definite, so \(|t\cdot e|>|Le|\), whereas the norm in question is \(\sup_{a\ne0}|t\cdot a|/|La|\). Equality of the norm to one still excludes all directions. A norm strictly less than one gives an open exclusion criterion.

More precisely in the strict case there is a neighborhood of \((K,D)\) and a positive frequency interval about \(k\) on which **each** pair in the neighborhood is separated at **every** individual incidence and frequency. Furthermore each sufficiently small independent smooth perturbation of the endpoints can be adjusted by a unique small rigid translation of its inner obstacle so that the two shell eigenvalues coincide again, at a possibly shifted frequency. At this adjusted doublet the all-direction exclusion still holds.

To see this, pull the shell energy and mass forms back by smooth collar diffeomorphisms, with translations cut off away from the inner wall. Project the original real basis onto the isolated two-dimensional spectral cluster and orthonormalize in its mass form. The reduced real symmetric matrix depends smoothly on the translation, with first derivatives continuous under small \(C^2\) changes of the end walls. These assertions follow from norm convergence of the pulled-back forms and their first parameter derivatives, a contour resolvent integral and smooth inversion of the two-dimensional Gram matrix. At a scalar matrix the derivative is exactly \(M(a)\) by the Dirichlet Hadamard formula. Thus the two coordinates of the traceless part have derivative \(L\), independent of first derivatives of the moving orthonormal basis there. The inverse function theorem (or local inversion uniform under \(C^1\)-small perturbations) gives the adjusted translation. The nearby eigenvalue gap is at least a positive constant times distance from that translation, since it equals twice the Euclidean norm of the traceless coordinates. At every nearby doublet \(L,t\) still pass the strict exclusion by continuity. At all other frequencies in a small fixed interval the cluster contributes at most one eigenfunction, insufficient for a traveling wave. The spectral gap to the rest of the original shell spectrum persists throughout the neighborhood.

This test still permits a rank-one pressure pencil or a rank-two pencil with sufficiently large scalar slope and a compatible incidence. In particular a double eigenvalue by itself does not exclude matching.
