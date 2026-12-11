# Five fluxes suffice generically on every planar double-resonance component

Fix \(k>0\). Let \(K\Subset D^\circ\) be filled planar \(C^2\) Jordan solids and \(\Omega=D^\circ\setminus K\). Keep the **exact** constraint
\[
             E=\ker(-\Delta^{\rm Dir}_\Omega-k^2),\qquad \dim_{\mathbb R}E=2 .
\]
There is a relatively open dense set of such nested pairs distinguished by **every single traveling incident plane wave**. One certificate throughout this set is the [odd flux resultant](native-shell-spectral-test.md) with \(m=1\), using only the orders \(-3,1,3,-5,5\) on a smooth separating curve. In particular the same certificate works generically on every component, without a path to a circular annulus. Density is in the topology of \(C^2\) embeddings of both walls. It holds in the smooth topology as well. The argument allows independent local variations on any one open patch of each wall, subject to the double-resonance constraint.

Here is the stronger fact behind the assertion. Scale to \(k=1\) and use the notation \(b,P_l,B_l\) of the [finite test](native-shell-spectral-test.md). For any finite list of **distinct positive odd** orders \(p\), consider
\[
       \mathcal B(\Omega,f)=\big((B_p(f_i,f_j))_{i,j=1,2}\big)_p
            \in \prod_p {\rm Sym}_2(\mathbb C)
\]
on the constrained domains with arbitrary ordered real bases \(f=(f_1,f_2)^T\) of \(E\). The target is a real vector space. **The differential is onto on an open dense set.** The use of a free basis is convenient. Changing it acts by simultaneous invertible congruence, which leaves the resultant zero test invariant.

For the implication take \(p=1,3,5\). The negative rows are determined by conjugation before the phase normalization \(i^{-|l|}\). The resultant is not the zero polynomial on this real target. Set \(B_3=\operatorname{diag}(1,i)\), take \(B_1\) with nonzero off-diagonal and zero diagonal, and set \(B_5=0\). The first three rows are independent and the two added endpoint rows vanish, giving nonzero multiples of \(Y^5,X^5\). Near a submersion point the image contains an open set by restricting to finitely many parameters. A nonzero real polynomial (or the squared modulus here) cannot vanish throughout that set. Continuity and the basis invariance give the claimed open dense set of unframed pairs.

## 1. Consequences of a persistent rank defect

As in [the exact constraint argument](native-shell-spectral-test.md), the doublet locus is a local codimension-three analytic submanifold. Write \(\nu\) for the **shell-outward** normal on both walls, \(q=\partial_\nu f\). Its tangent speeds are exactly
\[
                  \int_{\partial\Omega} h q q^T\,ds=0.              \tag{1}
\]
Three correcting displacements can be supported in any open patch. No linear combination of the two real eigenfunctions can have identically zero conormal on an open patch by Cauchy uniqueness. Hence \(q\) spans the plane on every patch, and where \(q\ne0\) its projective direction is never locally constant. In particular its quadratic products span three dimensions. Smooth elements are dense by first smoothing both embeddings and then restoring the three cluster entries with fixed smooth vector displacements using the implicit function theorem. One may choose ambient smooth fields for these corrections. Interior jets and their finite-parameter derivatives are continuous in the \(C^2\) charts by the fixed-collar argument.

Suppose an open set of rank defect exists. On its smooth part take a point of maximal rank and a neighborhood where this rank is constant. One may throughout use the differential tested on smooth parameter families, since the tangent constraint has smooth corrections and smooth displacement fields are dense in the \(C^2\) tangent space at smooth embeddings. Choose a nonzero smoothly varying real annihilator of the differential there. To do this, retain a maximal independent list of derivative columns and project a fixed covector onto their annihilator. The columns extend locally by the implicit coordinates of (1). All smooth dependence below need only hold along smooth finite-dimensional families of smooth walls.

Represent the annihilator by real constant-coefficient operators
\[
       T_{ij}=T_{ji}=\sum_p \Re(c_{p,ij}P_p),
       \qquad A_i=\sum_j T_{ij}f_j,
\]
where the real part is on the coefficients. Not all complex symmetric matrices \(c_p\) are zero. For every tangent family with Eulerian derivative \(g\) of the basis, annihilation reads
\[
                       \sum_i b(A_i,g_i)=0 .                       \tag{2}
\]
Indeed the two derivative terms coincide by symmetry of the odd forms, and the separating curve stays fixed. Varying the basis at fixed domain gives \(b(A_i,f_j)=0\) for every \(i,j\).

Let \(H_i\) solve Helmholtz on the shell with inner trace \(A_i\) and zero outer trace. The Fredholm compatibility conditions hold precisely because \(b(A_i,f_j)=0\), by lowering the flux to the inner wall. Select initially the solution perpendicular to \(E\). This is smooth in smooth families by inversion on the orthogonal complement of the isolated cluster. Put \(R=A-H\), so \(R\) vanishes on the inner wall. Since \(g=-h q\) on both boundaries, moving the \(H\) flux to the outer wall and the \(R\) flux to the inner wall turns (2) into
\[
      \int_{\partial D} h q\cdot\partial_\nu H\,ds
        -\int_{\partial K} h q\cdot\partial_\nu R\,ds=0 .
\]
The sign difference comes from the reversed normal on the inner component. By (1) the two densities, with the indicated signs, equal \(q^T Cq\) for the same real symmetric matrix \(C\). This matrix depends smoothly on the family, as one may solve with the same three controls. Replace \(H\) by \(H-C f\) and \(R\) by \(R+C f\). Now on each wall there is a vector \(V\) of two Helmholtz solutions, respectively \(H\) on the outer and \(R\) on the inner wall, satisfying
\[
                V=0,\qquad r=\partial_\nu V,\qquad q\cdot r=0.   \tag{3}
\]
These identities persist in the constant-rank neighborhood. With velocities restricted to two patches the conormal identities hold on the allowed patches, which suffices below.

## 2. Differentiating the conormal relation

Fix a small arc on one of the walls. Vary this wall alone at arbitrary smooth normal speed \(h\) supported on the arc, adding three corrections away from the arc on the same wall to satisfy (1). The variations of \(f,V\) have traces \(-h q,-h r\) there. On that wall the material derivatives of the conormals equal the normal derivatives of the Eulerian variations plus \(-h\kappa q,-h\kappa r\), respectively, where \(\kappa=\operatorname{div}\nu\). This follows from the equation with zero Dirichlet trace, and the tangential derivatives of both zero traces vanish. The curvature terms cancel when differentiating \(q\cdot r=0\).

Let \(\Lambda\) be the real symmetric Dirichlet-to-Neumann map obtained in a thin smooth collar on the shell side of this wall with zero condition at the remote collar boundary. The collar is chosen with first eigenvalue above one. On the chosen arc, differentiation therefore gives that
\[
       h\longmapsto r\cdot\Lambda(hq)+q\cdot\Lambda(hr)           \tag{4}
\]
is a smoothing operator plus an operator of finite rank with smooth range.

Here are details justifying the reduction at a resonance. Modulo finite rank, the Eulerian variation of \(f\) is obtained by applying the reduced Dirichlet Poisson operator to the boundary trace \(-hq\). The corrections and the choice of the two homogeneous modes are finite rank. The reduced operator for compatible data is given by the boundary normal derivative of the reduced Green kernel (the inverse on \(E^\perp\), extended by zero on \(E\)). For arbitrary traces the additional interior source from the spectral projection is smooth of finite rank, by Green's identity. The kernel and its derivatives on separated boundary collars are smooth by elliptic regularity in both variables. In particular all jets of the variation on the other wall are smoothing in \(h\) modulo finite rank. The variation of \(V\) on that opposite fixed wall has trace given by differentiating \(A=T f\) there, hence is also smoothing modulo finite rank, including the variation of \(T\). Applying the same reduced Poisson construction to \(V'\) shows that both variations have smoothing traces on the remote collar boundary modulo finite rank. Solving on the thin collar gives (4). These statements about off-diagonal kernels can equivalently be obtained by subtracting the finite-dimensional pole of the ordinary resolvent before restricting it to separated compact patches.

In fact (4) has a smooth kernel on the arc. It is symmetric, so after symmetrizing the smoothing term its finite-rank remainder is symmetric with smooth range. Such a remainder has a smooth kernel. Pair against tests dual to a basis of the range and use symmetry to express each coefficient as a pairing with a smooth function.

On an interval with \(q\ne0\) write \(r=cJq\), where \(J\) rotates through \(\pi/2\) and \(c\) is real smooth. In arclength the off-diagonal kernel of (4) is
\[
       (c(y)-c(z))\,Jq(y)\cdot q(z)\ N(y,z),
\]
where \(N\) is the collar DtN kernel. Its expansion is, up to overall sign,
\[
           N(y,z)=\frac{1}{\pi(z-y)^2}
                      -\frac{1}{2\pi}\log|z-y|+O(1).
\]
This is the [local collar symbol calculation](../scratchpad/shape-hessian-audit.md), with wavenumber one. In a conformal chart the leading factor before division by the metric is \(|\xi|\), with no degree-zero term, and the degree-minus-one term is a nonzero multiple of \(1/|\xi|\). The logarithm is essential. If \(c'(y) Jq(y)\cdot q'(y)\ne0\), the amplitude is \((z-y)^2\) times a smooth nonzero factor at \(y\). After subtracting the smooth principal contribution one gets a nonzero multiple of \((z-y)^2\log|z-y|\) plus \(O((z-y)^2)\), impossible for a smooth kernel.

The projective derivative \(Jq\cdot q'\) is nonzero on a dense open subset of that interval by Cauchy uniqueness. Thus \(c\) is constant on the interval. The zero Dirichlet data and (3) then give \(V=cJf\) throughout the connected shell by Cauchy uniqueness. Doing this on the two walls proves, throughout the constant-rank neighborhood of smooth shapes,
\[
                          T f=A=M f                              \tag{5}
\]
for a spatially constant matrix \(M\). It varies smoothly, for instance by projecting \(A\) on \(f\) over a fixed interior open set.

## 3. The highest derivative cannot persist

Among the orders whose coefficient matrix is nonzero somewhere in this neighborhood choose the largest \(p\) and a smooth point where \(c_p\ne0\). Differentiate (5) in the same arbitrary local velocities with remote corrections. In Eulerian coordinates
\[
                (T-M)g=(M'-T')f .
\]
The trace of the right side is finite rank in \(h\) with smooth range. On the left, up to smoothing and finite rank as in Section 2, \(g\) is the decaying collar lift of \(-hq\) to the shell. Its order-\(p\) boundary operator after \(T\) has zero principal symbol. Indeed a pseudodifferential operator of finite rank with smooth range is smoothing locally, since pairing with fixed dual tests gets its coefficient functionals from the transpose, which also takes smooth compactly supported tests to smooth functions.

Explicitly, in a unit tangent direction \(\tau=J\nu\) with cotangent coordinate \(\xi\), the principal symbol of a Cartesian derivative applied to the lift is \(i\xi\tau+|\xi|\nu\). This follows by freezing the boundary and using \(e^{i\xi s-|\xi|t}\) at inward distance \(t\), or by the collar DtN principal symbol and the equation for higher normal derivatives. Its first component plus \(i\) times its second is
\[
                    (|\xi|-\xi)(\nu_1+i\nu_2).
\]
The opposite combination is \((|\xi|+\xi)(\nu_1-i\nu_2)\). Thus for \(\xi<0\) precisely the \(P_p\) term of \(\Re(c_p P_p)\) survives at top order, and the symbol identity forces \(c_p q=0\) everywhere on the arc. Since the values of \(q\) span the real plane there, \(c_p=0\), the required contradiction.

This proves dense submersion and the resultant assertion. The argument about localized perturbations applies to smooth starting walls in the smooth topology. For the \(C^2\) density statement one may first smooth globally as in Section 1.

**Limit.** A nonzero resultant excludes all prescribed directions for the pair actually tested. The submersion result does not imply nonvanishing for every unmodified pair. It does not exclude higher multiplicity, and it does not control the projection of exceptional pairs onto either one of the unknown obstacles.
