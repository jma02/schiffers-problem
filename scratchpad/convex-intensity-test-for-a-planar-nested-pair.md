# A convex alternative for two strictly nested planar sound-soft walls

Fix bounded planar Jordan domains \(K\Subset O\) with \(C^2\) walls and a real wavenumber \(k>0\). Let \(m\) be the real multiplicity of \(k^2\) in the Dirichlet spectrum of the shell \(C=O\setminus\bar K\). For a real basis of its eigenspace take its outer normal derivatives \(b_1,\ldots,b_m\) on \(\Gamma=\partial O\), pointing out of \(O\). On a ball \(B\Subset O\) write \(z=(S^+_\Gamma b_1,\ldots,S^+_\Gamma b_m)^t\), using the outgoing single layer. The following feasibility problem uses the two candidate shapes and \(k\). For a fixed \(x_0\in B\), seek a Hermitian matrix \(Q\) such that
\[
 Q\succeq0,\qquad \operatorname{tr}Q=1,\qquad
 z(x)^*Qz(x)=z(x_0)^*Qz(x_0)\quad(x\in B).                 \tag{1}
\]
These are finitely many independent real linear equalities. They can be obtained as the null space of the Gram matrix of the components of \(z(x)z(x)^*-z(x_0)z(x_0)^*\) integrated over \(B\), in any real Hermitian basis.

**At multiplicity \(m\le3\), (1) is feasible if and only if the two obstacles have equal full complex far fields for some real incident plane wave at \(k\).** In the feasible case the solution is unique and has rank one. Factoring \(Q=cc^*\) recovers the only possible direction as \(\nabla(c^*z)(x_0)/(ik\,c^*z(x_0))\). In the infeasible case a real linear combination of the Hermitian intensity differences is strictly positive definite. In particular this alternative gives a convex certificate that rejects every direction for the specified pair. The earlier rank-one test works at any multiplicity, and the earlier differential test already bounds the number of possible directions by one at \(m\le3\), also in higher dimensions. The addition here is exactness of the convex relaxation in the plane and its strict dual certificate. [Interior layer and rank-one test](finite-list-interior-layer-test.md) · [Existing direction bound](invariant-interior-layers-and-a-reciprocal-doublet.md)

## Constant total intensity in the plane

Factor a feasible matrix of rank \(r\) as \(\sum_{j=1}^r c_jc_j^*\), with independent \(c_j\), and set \(f_j=c_j^*z\). The layer maps the conormal space injectively to its interior span \(V\). Indeed an interior-zero single layer also vanishes outside by trace continuity and outgoing uniqueness. Its jump and hence the original conormal vanish, and Cauchy uniqueness kills the shell mode. The \(f_j\) are independent and \(\sum |f_j|^2=c>0\). Writing out real and imaginary parts gives a real \(2r\)-vector \(X\) with \((\Delta+k^2)X=0\) and \(X\cdot X=c\).

Each \(f_j\) extends to a finite sum of traveling plane waves on **at most \(r\) common unoriented axes**. Here is a proof including the case in which the map has deficient differential rank. The normalized map \(X/\sqrt c\) is a sphere-valued harmonic map of constant energy density on a flat surface, a setting studied by Bryant. [Bryant's account of his classification](https://sites.math.duke.edu/~bryant/Writings.html.obs) · [Bryant, *Minimal Surfaces of Constant Curvature in \(S^n\)*](https://scholars.duke.edu/publication/648295)

Applying the Laplacian successively to squared norms gives
\[
 \sum_{a_1,\ldots,a_j=1}^2
       |\partial_{a_1}\cdots\partial_{a_j}X|^2=k^{2j}c
 \qquad (j\ge0).
\]
At a point of \(B\) these bounds make the Taylor series converge on all of \(\mathbb C^2\), agreeing locally with the analytic field. The real identities extend to all of \(\mathbb R^2\), so every real derivative is bounded there. Write \(D=(\partial_1-i\partial_2)/2\) and \(\bar D=(\partial_1+i\partial_2)/2\), with \(D\bar D X=-\lambda X\), \(\lambda=k^2/4\). Use the complex bilinear dot product. All \(B_{pq}=D^pX\cdot D^q X\) are constant. For the induction by total degree start with \(B_{00}=c\) and \(B_{01}=0\). For \(p,q\ge1\) the induction hypothesis makes
\[
 \bar D B_{pq}=-\lambda(B_{p-1,q}+B_{p,q-1})
\]
constant. A bounded function on the plane with constant \(\bar D\)-derivative is constant. Integration on disks first makes the constant derivative zero by the perimeter-to-area ratio, then Liouville's theorem applies. At each degree \(L\ge2\), use \(D B_{0,L-1}=0\) to get \(B_{0,L}=-B_{1,L-1}\). Conjugation gives the corresponding pure \(\bar D\) products. For mixed products \(C_{pq}=D^pX\cdot\bar D^qX\), differentiation of \(C_{p,q-1}\) gives \(C_{pq}=\bar D C_{p,q-1}+\lambda C_{p-1,q-1}\) for \(p,q\ge1\). Thus they too are constant. Mixed derivatives of \(X\) reduce by its equation, and all inner products of real jet vectors are constant.

At a real base point take the span of all real jet vectors. A constant linear relation among their values there holds everywhere, since its squared norm is constant. Differentiation therefore defines two commuting endomorphisms on this span. They are skew-symmetric by constancy of the inner products. Taylor's formula expresses \(X(x)\) as the product of their translation exponentials applied to the initial vector. Simultaneous diagonalization over \(\mathbb C\) pairs each active character with its conjugate, using two real dimensions per axis. The Helmholtz equation restricts each frequency to the radius-\(k\) circle and excludes the trivial character. This proves the assertion.

## The reality of a shell conormal constrains the rank

On \(V\) let \(J(S^+b)=S^+\bar b\), an antilinear involution. On \(B\),
\[
 Jf-\bar f=(S^+-S^-)\bar b,\qquad f=S^+b .
\]
The right side is entire and decays at real infinity, since it is a Herglotz wave with smooth spherical density. Put \(W=\operatorname{span}_{\mathbb C}\{f_j\}\), \(\dim W=r\). If \(f,Jf\in W\), the left side extends as a finite sum of plane waves. A finite plane sum decaying at infinity vanishes identically, by the mean square on expanding disks. The jump between outgoing and incoming kernels is therefore zero for \(\bar b\). Its spherical Fourier density vanishes, and conjugating and reversing the directions gives the same for \(b\). The exterior outgoing layer \(S^+b\) has zero far field, so it is zero in the exterior and its trace on \(\Gamma\) is zero. The entire incident extension of \(f\) thus vanishes on \(\Gamma\). It also vanishes on the inner wall, by applying the shell gluing identity to this entire incident field and exterior uniqueness. [Layer gluing and radiation identity](finite-list-interior-layer-test.md)

When \(W\) uses at most two axes, a nonzero \(f\in W\cap JW\) is impossible. A nonzero real quadrature of \(f\) that vanishes on \(\Gamma\) would have the form \(A\cos s+B\cos t\), where \(s,t\) are independent real affine coordinates if both axes occur. For \(A>B>0\), its zeros have \(\sin s\ne0\), so \(t\) has no extremum along a regular closed zero curve. Interchange coordinates for \(B>A\). Equal amplitudes give a transverse grid of straight lines and a regular \(C^1\) curve cannot turn at a crossing. One axis gives parallel lines. Thus \(m\ge\dim(W+JW)=2r\) for such a form. In particular rank two requires \(m\ge4\).

More generally, if \(s\ge3\) axes occur, the space of complex plane sums on those axes vanishing on \(\Gamma\) has dimension at most \(s-2\). This is the curved-arc factor bound: if this space is nonzero then a nonzero real quadrature makes the regular wall analytic, and a closed analytic wall contains a nonstraight arc. The factor and leading-height argument uses only this arc and the paired frequency set. Thus \(m\ge2r-s+2\ge r+2\) for feasible forms using three or more axes. In particular rank three requires \(m\ge5\). [Paired-frequency dimension bound and proof](antipodal-rank-from-a-curved-nodal-factor.md)

The low-multiplicity theorem needs no factor bound. If \(r=m\) then \(W=V\), so every \(f_j\) has zero trace by the involution argument. Their sum of squares is the positive constant \(c\) up to \(\Gamma\), a contradiction. For \(m\le3\) this and the two-axis obstruction leave only rank one. A scalar constant-modulus Helmholtz solution is a single plane wave, also following directly from the \(r=1\) rotation representation. Conversely a matching plane is an interior layer of a shell conormal, by Green representation, and gives (1) after scaling. The average of different normalized rank-one positive matrices has rank at least two, proving uniqueness. The strict dual certificate follows by separating the compact trace-one positive cone slice from the linear equality subspace when they are disjoint.

## A real certificate in every multiplicity

For every \(m>0\), a real symmetric feasible \(Q\) is impossible. Factor it with real \(c_j\). Each resulting \(f_j\) is fixed by \(J\), hence has zero trace by the same finite-sum and radiation argument. The positive constant intensity again contradicts this on \(\Gamma\). Separation in the real symmetric space now shows that a linear combination of the **real parts** of the interior matrix differences is positive definite. Equivalently, there is one finite signed combination of intensity samples with total weight zero that is strictly positive on every nonzero real shell conormal. This holds at every wavenumber with \(m>0\) for the specified pair.

The complex Hermitian certificate can still fail. At small multiplicity its failure is exactly the unresolved possibility of a genuine match. At higher multiplicity a positive semidefinite form may pass the relaxation with rank greater than one. The arguments here do not assert that a distinct pair passing (1) exists.
