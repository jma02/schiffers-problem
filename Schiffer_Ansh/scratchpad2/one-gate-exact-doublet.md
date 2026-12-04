# A single shrinking opening can preserve an exact shell doublet

Let \(W\) be any fixed smooth filled planar Jordan body containing a disk \(\overline B_b(c)\) in its interior. Fix \(k=j_{1,1}/b\). There are connected smooth Jordan solids \(K_\epsilon\Subset W^\circ\) for every sufficiently small \(\epsilon>0\) such that

\[
 \sup_{p\in\partial W}\operatorname{dist}(p,K_\epsilon)=O(\epsilon),
 \qquad
 \lambda_1(\Omega_\epsilon)<\lambda_2(\Omega_\epsilon)
    =\lambda_3(\Omega_\epsilon)=k^2<\lambda_4(\Omega_\epsilon),
 \qquad \Omega_\epsilon=W^\circ\setminus K_\epsilon .
\]

The only limiting open pocket is \(B_b(c)\). A single thin passage connects it to the outer boundary collar. The result applies with a fixed asymmetric analytic pole-marked \(W\) and any \(k\) for which \(W^\circ\) contains a closed disk of radius \(j_{1,1}/k\). The construction fits the geometry and multiplicity of a proposed rival. For analytic \(W\) its disagreement with the measured traveling wave can be diagnosed locally.

## 1. A one-opening shell with three adjustable shape parameters

Start with the inner parallel body of \(W\) at distance \(\epsilon\). Remove the closed pocket \(B_b(c)\) and connect it to the exterior by a tube of width comparable to \(\epsilon\). For instance a radial segment from \(c\) to one of its nearest wall points \(p_0\) meets the two end walls transversely and lies in the fluid after opening. Round the four junctions in \(O(\epsilon)\) neighborhoods, leaving a passage of positive width and preserving the parallel outer wall away from \(p_0\). The remaining material \(K_{\epsilon,0}\) is one smooth Jordan disk. Apart from a width-\(O(\epsilon)\) outer collar and the one passage there is only the central chamber. These properties follow equally by starting with wall-normal rectangular end charts of the tube and rounding the resulting single Jordan boundary. As \(\epsilon\to0\), the material sets converge in Hausdorff distance to \(W\setminus B_b(c)^\circ\).

Use polar coordinates about \(c\). Choose a smooth nonnegative cutoff \(\chi(\theta)\) supported on an arc disjoint from the tube root and positive on a smaller open interval. For \(v=(a,t,u)\) in a small ball, deform the reference pocket boundary radially to
\[
          r=b\{1+\chi(\theta)(a+t\cos 2\theta+u\sin 2\theta)\}.
\]
Use a fixed smooth radial cutoff near \(r=b\) to extend this to an ambient diffeomorphism \(\Psi_v\), equal to the identity outside the inner collar and throughout both tube junctions. Put \(K_{\epsilon,v}=\Psi_v(K_{\epsilon,0})\), \(O_v=\Psi_v(B_b(c)^\circ)\). The distance from every outer boundary mark to material remains \(O(\epsilon)\), uniformly in these parameters.

For every \(\epsilon_j\downarrow0,\ v_j\to v\), the Dirichlet forms on \(W^\circ\setminus K_{\epsilon_j,v_j}\), with zero extension to a fixed enclosing disk, converge in the sense of Mosco to the form on \(O_v\). Indeed the complements in that disk have at most two components and converge in Hausdorff distance to the complement of \(O_v\). This is precisely the planar Dirichlet domain-continuity theorem for a bounded number of complementary components. Hence the zero-extended resolvents \(T_{\epsilon,v}=(-\Delta_{\Omega_{\epsilon,v}}+1)^{-1}\) converge in operator norm to \(T_{0,v}=(-\Delta_{O_v}+1)^{-1}\), uniformly for \(v\) in a sufficiently small compact ball. Strong resolvent convergence and the uniform \(H^1_0\)-bound give this upgrade by Rellich compactness and self-adjointness: if the operator differences failed to converge on unit vectors, pass to a weakly converging subsequence of those vectors, then identify both strongly converging image subsequences by testing against fixed vectors. For each fixed \(\epsilon\) the map \(v\mapsto T_{\epsilon,v}\) is norm-continuous by the same complement theorem, or by smooth change of variables. [Planar Mosco setting and compact spectral passage](analytic-host-buried-competitors.md)

## 2. Preserve both modes at the prescribed frequency

On the disk the second and third eigenfunctions can be normalized as \(f(r)\cos\theta,\ f(r)\sin\theta\); their common eigenvalue \(k^2\) is isolated from the first and fourth. Fix a contour separating their two resolvent eigenvalues \(\mu=(1+k^2)^{-1}\) from all other resolvent spectrum including zero. For small \(v,\epsilon\), the spectral projector enclosed by the contour has rank two. Form a real orthonormal frame \(g_i\) by projecting the two zero-extended reference modes to this cluster and multiplying by the inverse positive square root of their Gram matrix. It is well-defined by closeness to the base projector. The continuous real symmetric matrix \(M_{\epsilon}(v)=(\langle g_i,T_{\epsilon,v}g_j\rangle)\) converges uniformly to \(M_0(v)\).

The derivative of \(M_0(v)\) at zero is invertible as a map from the three shape parameters onto the real symmetric \(2\times2\) matrices. In a differentiable transported orthonormal frame the Dirichlet eigenvalue matrix at the doublet has first variation
\[
    -\int_{\partial B_b} V_n \,(\partial_\nu f_i\,\partial_\nu f_j)_{ij}\,ds .
\]
Here \(V_n=b\chi(a+t\cos2\theta+u\sin2\theta)\) and the two conormals are a common nonzero radial derivative times \((\cos\theta,\sin\theta)\). The integrand matrix entries span \(1,\cos2\theta,\sin2\theta\), whose Gram matrix for weight \(\chi\) is positive definite by linear independence on any open arc. Taking the resolvent multiplies the eigenvalue-matrix derivative by \(-\mu^2\). This Hadamard computation also gives the derivative in the projected frame used above: two continuous orthonormal frames equal at zero differ by an orthogonal matrix \(I+o(1)\), and conjugating \(\mu I+L(v)+o(|v|)\) by such a matrix leaves the first-order term unchanged. A differentiable comparison frame on the fixed disk follows by smooth pullback of the forms and their cluster projectors. [Multiple-eigenvalue Hadamard matrix, pp. 3–4](https://cvgmt.sns.it/media/doc/paper/1398/BBH.pdf)

Identify \(\operatorname{Sym}(2)\) with \(\mathbb R^3\). On a sufficiently small parameter sphere, \(M_0(v)-\mu I\) differs from its invertible first-order map by less than half its smallest singular value times the radius. It therefore has nonzero degree at zero on the enclosed ball. Uniform convergence preserves this degree when \(\epsilon\) is small. Thus some \(v_\epsilon\) has \(M_{\epsilon}(v_\epsilon)=\mu I\), which proves the two exact equalities with \(k^2\). Taking successively smaller parameter balls as \(\epsilon\to0\) gives a choice \(v_\epsilon\to0\). The spectral gaps to the first and fourth modes persist. No symmetry of \(W\) or of the slit enters.

## 3. A local test with the measured conormal

Assume \(W\) is real analytic and use a fixed traveling plane whose physical exterior total for \(W\) is \(U_W\). On any open outer arc away from the passage choose \(p\) with \(q_W(p)=\partial_\nu U_W(p)\ne0\); otherwise zero Cauchy data and unique continuation would kill the physical total. It has an analytic inward continuation through this arc. For all sufficiently small \(\epsilon\),
\[
     \operatorname{Re}\bigl[\overline{q_W(p)}\,U_W(p-\epsilon\nu(p))\bigr]
                              \le -\tfrac12\epsilon |q_W(p)|^2 .
\]
The evaluation point lies on an unchanged parallel wall of \(K_\epsilon\), and the intervening normal segment belongs to the actual shell. Every shell mode has zero trace at the evaluation point. If a complex linear combination of the two modes had the measured outer conormal throughout any open subarc of this patch, zero Dirichlet data and boundary Cauchy uniqueness would identify it with \(U_W\) locally and then along the free strip up to the evaluation point. The inequality is a contradiction. Thus the data-restricted conormal lies outside the full two-dimensional complex mode-trace span on the patch. This conclusion concerns each exact shell; it gives no uniform lower bound on the difference of the far fields as the opening shrinks.

**What worked.** Three deformations supported away from the opening restore the entire symmetric doublet matrix, even for a prescribed outer wall and frequency. The material reaches every boundary mark and surrounds a single limiting pocket. Multiplicity and the number of marks alone cannot exclude that configuration.

**What remains.** This model does not reproduce the outer conormal of a physical traveling wave. Its directly comparable parallel patch reveals the discrepancy. A buried boundary allowed to vary arbitrarily need not possess any known parallel patch on which to apply the test.
