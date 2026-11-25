# An exterior Dirichlet-to-Neumann test for one wave at a nested shell

Let \(K\Subset O\) be bounded connected \(C^2\) sound-soft solids with connected exteriors and connected shell \(C=O\setminus\overline K\) in dimension \(n\ge2\). Fix \(k>0\), let \(E\) be the real shell Dirichlet eigenspace at \(k^2\), and let \(Q\) be its outer normal derivatives on \(\Gamma=\partial O\). Use the normal \(\nu\) pointing out of \(O\), the curvature sum \(\kappa=\operatorname{div}_\Gamma\nu\), positive on spheres, and the outgoing exterior Dirichlet-to-Neumann map \(\Lambda\) with this same normal. Boundary Cauchy uniqueness gives \(\dim Q=\dim E=m\).

For the prescribed unit direction \(d\) define the scalar boundary operator
\[
 L_d q=\sum_{j=1}^n\nu_j\Lambda(\nu_j q)+\kappa q+ik(d\cdot\nu)q .
 \tag{1}
\]
A match of the two obstacles requires a nonzero \(q\in Q_{\mathbb C}\) with \(L_dq=0\). **In the plane this condition is also sufficient at every shell multiplicity.** The \(d\)-independent part on \(Q\) requires at most \(nm\) scalar exterior Dirichlet solves on the specified outer geometry. They use known boundary values \(\nu_j b_\alpha\) for a real basis \(b_\alpha\) of \(Q\). No second physical measurement or derivative in the incidence is used.

## A direction-independent matrix obstruction

Form the complex symmetric matrix
\[
 H+iR=\left(\int_\Gamma\kappa b_\alpha b_\beta+
       \sum_{j=1}^n\langle \Lambda(\nu_j b_\beta),\nu_j b_\alpha\rangle\right)_{\alpha\beta},
 \qquad
 M(d)_{\alpha\beta}=\int_\Gamma(d\cdot\nu)b_\alpha b_\beta .
 \tag{2}
\]
Duality in (2) uses real tests; complex quadratic forms below conjugate the test. Exterior bilinear Green reciprocity makes \(H,R\) real symmetric. Outgoing flux gives \(R>0\). In fact for real \(b\ne0\), at least one \(\nu_j b\) is nonzero, and each corresponding imaginary pairing is \(k\) times the squared norm of its outgoing far pattern. A nonzero Dirichlet value has nonzero far pattern by Rellich's lemma.

At an actual match let \(x=u+iv\) be the complex coefficients of its outer conormal in this real basis. Then
\[
  [H+i(R+kM(d))]x=0,\qquad u^tHu+v^tHv=0.
 \tag{3}
\]
The real vectors \(u,v\) are independent. Otherwise a nonzero real quadrature of the common total has zero outer conormal and zero Dirichlet trace in the shell. It vanishes there by boundary Cauchy uniqueness and throughout the exterior of \(K\) by continuation. At infinity that quadrature is a nonzero standing plane wave plus a decaying scattered quadrature, which cannot vanish identically. The second identity of (3) is the real part after multiplication on the left by \(x^*\).

Thus **if \(H\) is semidefinite and \(\dim\ker H\le1\), every single plane-wave direction separates the specified pair**. A positive or negative semidefinite form can have zero sum on \(u,v\) only with both vectors in its kernel. At a doublet this rejects every nonzero semidefinite \(H\), including a matrix of rank one. The same test for a prescribed \(d\) applies to *every* real linear combination of \(H\) and \(R+kM(d)\), by the imaginary part of (3).

At \(m=2\) and indefinite \(H\), put \(J_d=R+kM(d)\). Every surviving direction must satisfy the two real equations
\[
  \det J_d=\det H<0,\qquad
  \operatorname{tr}((\operatorname{adj}H)J_d)=0.
 \tag{4}
\]
These follow by expanding \(\det(H+iJ_d)=0\). The second equation is affine in \(d\). In dimension two a nonconstant affine condition leaves at most two points of the incident circle before the determinant check. In higher dimensions the affine condition can leave an \((n-2)\)-sphere. If \(H=0\), (3) and the independence of \(u,v\) instead force \(R+kM(d)=0\) as a matrix. The matrices in (3) only test the boundary equation against \(Q\). A candidate passing them is tested by the full residual (1).

## The outer boundary calculation

Write \(U\) for the physical total and \(W=(\nabla-ikd)U\) in the exterior of \(O\). This vector is componentwise outgoing, since the differential operator annihilates the incident plane. On the zero wall its trace is \(\nu q\), where \(q=\partial_\nu U\), so its componentwise exterior normal derivative is \((\Lambda(\nu_jq))_j\). The Helmholtz equation gives
\[
  \operatorname{div}W+ikd\cdot W=0 .
\]
At the wall \(\operatorname{div}W=\nu\cdot\partial_\nu W+
\kappa(W\cdot\nu)+\operatorname{div}_\Gamma W_\top\), and \(W_\top=0\). This gives (1). The momentum condition in the imaginary part of (3) includes radiation from the differentiated components. The real part also uses the real exterior Dirichlet response and the curvature of the same wall. All terms are computed at the prescribed positive frequency, including when either filled solid has an interior resonance. [Translation momentum identities](../Schiffer_Ansh/scratchpad/plane-wave-wall-momentum-tensors.md)

## Why one scalar boundary equation suffices in two dimensions

Suppose \(0\ne q\in Q_{\mathbb C}\) satisfies (1), and choose the shell eigenfunction \(V\) with outer conormal \(q\). Define \(W_{\rm in}=(\nabla-ikd)V\) in \(C\). Let \(W_{\rm out}\) be the componentwise outgoing Dirichlet solution with trace \(\nu q\) on \(\Gamma\). Their traces agree. Equation (1) says that the outgoing field \(\operatorname{div} W_{\rm out}+ikd\cdot W_{\rm out}\) has zero Dirichlet trace and hence vanishes. Thus its vector far pattern \(G\) obeys \((\omega+d)\cdot G(\omega)=0\). For \(\omega\ne\pm d\) in the plane, the orthogonal complement of \(\omega+d\) is spanned by \(\omega-d\). Consequently \((\omega-d)\times G(\omega)=0\) everywhere by continuity. The outgoing Helmholtz field \(\operatorname{curl}W_{\rm out}-ikd\times W_{\rm out}\) has zero far field and is zero by Rellich. Here the cross product and curl denote their scalar planar versions.

Glue the two \(W\)'s across the wall. The equations
\[
 \operatorname{div}W=-ikd\cdot W,\qquad
 \operatorname{curl}W=ikd\times W
\]
hold on both sides and distributionally across the wall, since the vector trace agrees. Applying the planar div–curl identity then gives \((\Delta+k^2)W=0\) throughout the exterior of \(K\). For example with \(d=(1,0)\), \(\Delta W_1=\partial_1\operatorname{div}W-\partial_2\operatorname{curl}W=-ik\operatorname{div}W=-k^2 W_1\), and \(\Delta W_2=\partial_2\operatorname{div}W+\partial_1\operatorname{curl}W=ik\operatorname{curl}W=-k^2 W_2\).

In the shell Green representation writes \(V=P+w\), with \(P=S^+_\Gamma q\) regular throughout \(O\) and \(w\) the negative outgoing single layer of the inner conormal. Now \(W-(\nabla-ikd)w\) is outgoing in the exterior and equals \((\nabla-ikd)P\) on the shell. Gluing with the latter throughout \(O\) yields an entire outgoing field, hence zero. This proves \(P=a e^{ikd\cdot x}\). If \(a=0\), the outer layer is zero both in \(O\) and in its exterior by trace continuity and outgoing uniqueness, and its jump gives \(q=0\). Rescale to \(a=1\). The exterior total \(e^{ikd\cdot x}-S^+_\Gamma q\) then has Dirichlet value zero and conormal \(q\) at \(\Gamma\). Gluing it to \(V\) gives the physical solution for \(K\). [Interior layer representation and jumps](finite-list-interior-layer-test.md)

For \(C^2\) boundaries the shell eigenfunctions belong to \(H^2(C)\), so \(q\in H^{1/2}(\Gamma)\); (1) takes values in \(H^{-1/2}\). In the converse the divergence of the \(H^1_{\rm loc}\) exterior vector, locally up to the wall, is \(L^2\) and solves Helmholtz there. Its weak Dirichlet trace has order \(H^{-1/2}\). The divergence trace formula follows first for \(H^2\) exterior solutions, then by smooth trace approximation, continuity of the exterior solution operator and continuity of that weak trace in the \(L^2\) Laplacian graph norm on a bounded collar. A zero weak Dirichlet trace suffices for ordinary uniqueness. Cut the scalar field off in a collar, using a cutoff equal to one at \(\Gamma\); subtract the zero-Dirichlet solution of its \((1-\Delta)\) source on the bounded truncated exterior. The difference is zero by testing against the range of \(1-\Delta\) on \(H^2\cap H^1_0\), which is all of \(L^2\). Thus the field is \(H^2\) near the wall and exterior uniqueness applies. In dimension above two the orthogonal complement used in the far-pattern argument has extra polarizations. Equations (1)–(3) still give necessary conditions there.

## A finite list from a planar complex derivative

Write \(\nu_+=\nu_1+i\nu_2\), \(\tau_+=i\nu_+\) for the counterclockwise unit tangent on the outer Jordan wall, \(\partial_+=\partial_1+i\partial_2\), and \(c=ik(d_1+i d_2)\). Acting on \(V\) by \(\partial_+-c\) gives trace \(f=\nu_+ q\) and normal derivative \(\partial_s(\tau_+q)-cq=i\partial_s f-c\bar\nu_+ f\) on the outer wall. Indeed \(\partial_\nu^2 V=-\kappa q\), the mixed Hessian is \(\partial_s q\), and \(\partial_s\tau_+=-\kappa\nu_+\). These tangential identities also hold in trace duality, by the planar divergence and curl formulas for a gradient. Thus the full equation is
\[
  (i\partial_s-\Lambda) f=c\,\bar\nu_+ f,\qquad f\in Y=\nu_+Q_{\mathbb C}.
 \tag{5}
\]
It is equivalent to matching for a specified real \(d\). For sufficiency (5) glues the shell derivative to the exterior outgoing solution of trace \(f\). Subtract the differentiated inner layer as above to get \(\partial_+P=cP\). Since \((\partial_1-i\partial_2)\partial_+=\Delta\), necessarily \((\partial_1-i\partial_2)P=-k^2P/c\); these two equations fix precisely the plane-wave gradient.

Test both sides of (5) against a basis of \(Y\) using the usual conjugated test. The matrices \(A,B\) of the resulting two forms give a single polynomial \(\det(A-cB)\) of degree at most \(m\), with **nonzero constant term**. Indeed \(i\partial_s\) is self-adjoint in this boundary pairing and exterior radiation gives strictly negative imaginary part for the form of \(A\) on every nonzero \(f\). Thus \(A\) is invertible. Every real matching direction gives a root on \(|c|=k\), and the full equation checks each retained root. The same polynomial contains all matching complex plane directions under \(d_1^2+d_2^2=1\); they have \(c\ne0\). Only \(m\) auxiliary scalar Dirichlet solves, with boundary values \(\nu_+ b_\alpha\), are needed for this polynomial or the full planar equation (5).

## A strict sign at a first shell doublet

Take the planar annulus \(a<r<1\) with \(a\) sufficiently close to one. Its second and third Dirichlet eigenvalues coincide at the first radial level of order one. Indeed after the substitution \(w=\sqrt r\,f\) the potential of angular order \(\ell\) is \((\ell^2-1/4)/r^2\); the first radial level increases strictly with \(\ell\), while the second radial level of order zero is at least \(4\pi^2/(1-a)^2-1/(4a^2)\) and the first of order one is at most \(\pi^2/(1-a)^2+3/(4a^2)\). At this doublet \(k\to\infty\) as \(a\uparrow1\), and \(Q\) consists of the first angular harmonics. For every \(b\in Q\) the functions \(\nu_j b\) have orders zero and two. On either order the real part of the unit circle exterior multiplier \(kH_\ell^{(1)\prime}(k)/H_\ell^{(1)}(k)\) is \(-1/2+O(k^{-1})\) by the fixed-order Hankel expansion. Since \(\kappa=1\) and \(\sum_j\|\nu_j b\|^2=\|b\|^2\), formula (2) gives \(H(b,b)=(1/2+O(k^{-1}))\|b\|^2>0\). Thus the real sign criterion does occur at exact second shell eigenvalues. [Hankel function and derivative asymptotics](https://dlmf.nist.gov/10.17)

The sign is a sufficient certificate on a given pair. An indefinite matrix can pass (3) and (4); the arbitrary pair still requires the exact planar boundary equation or the interior-layer criterion. Neither forces a universal exclusion from multiplicity alone.
