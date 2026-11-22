# A physical one-wave field cannot have a free flat-faced or separable chamber

Let \(D\) be any nonempty compact admissible obstacle with connected exterior in \(\mathbb R^n\), \(n\ge2\), with one homogeneous sound-soft or sound-hard condition on each component. Let \(U=e^{ikd\cdot x}+w\) be its field for a single traveling plane wave at \(k>0\). Suppose \(\Omega\) is a bounded connected Lipschitz domain whose closure is in \(E_D\), and each one of its finitely many open faces carries either zero trace of \(U\) or zero normal derivative of \(U\). The field is analytic on a neighborhood of \(\bar\Omega\). The faces can meet at corners and the choice of label can change there. The proofs more generally need a real-analytic germ on a neighborhood of the closed chamber with a physical continuation from any point of its interior to infinity. In particular, merely knowing exterior wall traces on one side of the chamber does not suffice.

The complex far field \(F\) is nonzero. Otherwise Rellich gives \(w=0\), which fails the soft condition and also fails the hard condition at a support point in the incident direction of any hard component.

## 1. Flat-faced chambers in every dimension

A chamber with all faces flat is impossible, without any restriction on its dihedral angles, facet labels, convexity or size. For each \(j\ge0\), take the entire Cartesian derivative tensor \(\nabla^j U\), with its Euclidean Hilbert norm, and define \(E_j=\int_\Omega|\nabla^jU|^2\). Every component is Helmholtz. Integration by parts on the Lipschitz polyhedron gives
\[
 E_{j+1}=k^2 E_j+
 \operatorname{Re}\int_{\partial\Omega}
      \langle\partial_\nu\nabla^jU,\nabla^jU\rangle .
\]
The complex inner product of tensors can be evaluated in a different orthonormal frame adapted to each face. Across its supporting hyperplane the field is odd for Dirichlet and even for Neumann, by local analytic Cauchy uniqueness. In that frame each individual tensor component has a definite reflection parity, determined by its number of normal factors and the wall label. Either that component or its normal derivative vanishes. The contracted boundary term is therefore identically zero on all open faces. Edges have zero surface measure. This proves \(E_j=k^{2j}E_0\) for every \(j\).

Fix an interior ball and point \(p\). The fixed-equation interior estimate at \(p\) for each scalar derivative gives \(|\partial^\alpha U(p)|\le C_{p,k}k^{|\alpha|}\|U\|_{L^2(\Omega)}\), since its \(L^2\) norm is at most the corresponding full-tensor norm. Its Taylor series thus converges on all of \(\mathbb C^n\), extending the physical germ as an entire Helmholtz solution. By continuation on connected \(E_D\) it equals \(U\) there. Subtract the incident plane wave from this entire solution. The result is an entire radiating Helmholtz solution and hence zero, contradicting the nonzero scattering.

**What worked.** Full-tensor contraction eliminates every flat-face contribution in every derivative energy. Neither a periodic polygonal tiling nor a discrete Euclidean reflection group is required.

**What remains.** The derivative estimate uses smoothness through all faces and corners. An unknown solid occupying the interior of a polygon is outside the statement.

## 2. All four planar orthogonal separable coordinate systems

In the plane such a chamber cannot have boundary made from pieces of one Cartesian, polar, confocal elliptic or confocal parabolic coordinate web. Branches and centers of coordinates can lie in the chamber. The ordinary open faces are regular coordinate curves. Finite isolated coordinate degeneracies do not affect any boundary integral. This result includes nonconvex stepped cells and unknown compound labels on their faces.

The underlying argument is finite dimensional. In the coordinates for each web, identify a globally defined Cartesian differential operator \(L\) commuting with Helmholtz. On its solutions \(L\) has *two* representations, each acting in only one web coordinate with coefficients depending only on that coordinate. At a regular coordinate face choose the tangential representation to evaluate the trace and the normal derivative, first writing zero Neumann trace as vanishing of the transverse coordinate derivative. That transverse derivative commutes with the tangential representation. Thus \(LU\) has the same homogeneous label on every face as \(U\). The same reasoning applies to every iterate \(L^jU\). All are regular on \(\bar\Omega\) by their Cartesian formulas and lie in the same finite-dimensional \(k^2\) eigenspace of the mixed Laplacian on the bounded Lipschitz domain. Boundary conditions across interfaces are valid by direct integration by parts. Compactness follows from the \(H^1\) compact embedding; the closed variational space requires only vanishing on the prescribed open Dirichlet faces. Hence there is a nonzero polynomial \(P\) with \(P(L)U=0\) on \(\Omega\). The physical continuation gives
\[
                         P(L)U=0 \quad\hbox{on }E_D.
\]
No bound on the degree of \(P\) is needed. The relation has positive degree because \(U\) is nontrivial. It can be contradicted at physical infinity for every web, as follows. Let \(R=x\partial_y-y\partial_x\) in Cartesian coordinates centered at the web origin. Any fixed word in translations and \(R\) preserves \(w=O(r^{-1/2})\), by differentiated outgoing asymptotics, since \(R=\partial_\theta\). The leading far field of \(\partial_y w\) is \(ik\sin\theta\,F\), and that of \(Rw\) is \(F'\).

* **Cartesian.** Take \(L=\partial_x^2=-\partial_y^2-k^2\) on solutions. Then \(P(-k^2d_x^2)=0\) by the leading incident part, and hence \(P(L)w=0\). Consequently \(P(-k^2\cos^2\theta)F(\theta)=0\). The multiplier is nonzero on a dense open set, so \(F=0\).
* **Polar.** Take \(L=-R^2=-\partial_{\theta\theta}=r^2\partial_{rr}+r\partial_r+k^2r^2\) on solutions. Along a generic ray, \(L^j e^{ikd\cdot x}\) equals the same exponential times a polynomial in \(r\) of degree \(2j\), whose leading coefficient is nonzero. Indeed each action of \(R\) on the phase multiplies by \(ik(xd_y-yd_x)\); differentiating its polynomial coefficients preserves their degree. The top term in \(P(L)\) cannot be canceled by the outgoing terms, all \(O(r^{-1/2})\).
* **Elliptic.** Take \(x=c\cosh s\cos t,\ y=c\sinh s\sin t\), \(c>0\), and \(q=k^2c^2/2\). On Helmholtz solutions
  \[
       L=-\partial_{tt}+q\cos 2t
          =\partial_{ss}+q\cosh 2s
          =-R^2+c^2\partial_y^2+q.
  \]
  The equality of the first two formulas is the Helmholtz equation times its conformal scale. The last follows from \(\partial_{tt}=R^2-c^2\partial_y^2-k^2c^2\sin^2t\) on solutions. The principal growth of \(L^j\) on the incident wave is exactly that of \((-R^2)^j\), since translations do not increase the polynomial degree of a plane wave times a polynomial. The polar contradiction applies.
* **Parabolic.** Take \(x=(s^2-t^2)/2,\ y=st\). On solutions the operator is
  \[
       L=-\partial_{tt}-k^2t^2
          =\partial_{ss}+k^2s^2
          =-(R\partial_y+\partial_yR).
  \]
  The conformal scale is \(s^2+t^2\). For the Cartesian identity substitute \(\partial_{tt}=t^2\partial_{xx}-2st\partial_{xy}+s^2\partial_{yy}-\partial_x\). If \(d_y\ne0\), application to a plane wave times a polynomial increases its polynomial degree by one, with nonzero leading multiplier \(2k^2d_y(xd_y-yd_x)\). Thus the incident part of \(P(L)\) dominates on a generic ray as in the polar case.

  When \(d_y=0\), \(L e^{ikd\cdot x}=ikd_xe^{ikd\cdot x}\). The leading incident term forces \(P(ikd_x)=0\), hence \(P(L)w=0\). On far fields \(L\) gives
  \[
      \mathcal A F=-ik\{2\sin\theta\,F'(\theta)+\cos\theta\,F(\theta)\},
            \qquad P(\mathcal A)F=0.
  \]
  On each open semicircle put \(v(\theta)=2\sin\theta\), \(dt=d\theta/v(\theta)\), with either orientation. Its two endpoints map to opposite infinities. The map \(F\mapsto |v|^{1/2}F\) is unitary from that semicircle's angular \(L^2\) to \(L^2(\mathbb R,dt)\). It transforms \(v\partial_\theta+v'/2\) into \(\partial_t\). By the Fourier transform, a nonzero constant-coefficient polynomial in \(\partial_t\) annihilates no nonzero \(L^2(\mathbb R)\) function, also distributionally. Thus \(F=0\) on both semicircles, a contradiction.

**What worked.** The mixed eigenspace of the bounded chamber provides the polynomial relation even when the coordinate arcs have different labels or form a stepped outline. Parabolic axial incidence needs the continuous one-dimensional translation spectrum of the induced far-field operator.

**What remains.** A general curved edge has no second commuting operator known to preserve its boundary data. The result excludes bounded *free chambers*. An isolated corner, or a bounded cycle enclosing a true obstacle, has not been ruled out by this argument.

## 3. Higher-dimensional waveguides with arbitrary curved section

Fix any unit \(e\). Suppose every face is either locally invariant under translation along \(e\), or lies in an end plane \(x\cdot e=\mathrm{constant}\). A bounded free chamber of this kind is impossible for any \(k,d\). Take \(L=\partial_e^2\). On a translation-invariant side, \(\partial_e\) preserves the Dirichlet trace and commutes with the side normal derivative, because the normal is independent of the axial coordinate. On a cap \(\partial_e^2\) preserves the reflection parity and thus its label. The same finite-dimensional eigenspace argument yields a polynomial \(P(L)U=0\) in the entire physical exterior. On the incident wave the eigenvalue is \(-k^2(d\cdot e)^2\), which must be a root of \(P\) by the leading traveling wave. On the scattered field the resulting far-field equation is \(P(-k^2(\omega\cdot e)^2)F(\omega)=0\). Since \(n\ge2\), the polynomial multiplier is nonzero on a dense open set of directions, contradicting nonzero \(F\).

**What worked.** Curved cross-sections and multiple axial steps are allowed in every dimension. **What remains.** Curved sloping end caps can destroy the commuting tangential operator. The theorem imposes no constraint on general such chambers.
