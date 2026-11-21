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

### The controlled outer obstruction cannot itself be polyhedral in any dimension

This separate statement allows physical material in the interior. Let \(H\) be the complement of the regularized open exterior reached from a full far seed using the two measured weighted gradients. All physical generators are contained in \(H\), its interior is nonempty, and on any free regular face either the total field or its normal derivative vanishes, with a single label per connected face patch. Assume for contradiction that \(H\) is a compact regular-closed polyhedral set with finitely many faces. Choose a linear functional \(\ell\) attaining its maximum at just one vertex \(p\), nonconstant on every facet plane and with \(\ell(d)\ne0\). Such choices form a dense open set of directions. In local coordinates centered at \(p\), \(H\) is a finite union of polyhedral cones contained in \(\{\ell<0\}\cup\{0\}\). This cannot contain the entire tangent half-space of any smooth generator touching \(p\), so every generator is free at \(p\).

On any incident planar facet the physical field satisfies one homogeneous condition on a relatively open patch. Real-analytic identity on its full hyperplane gives the same condition in a disk of that plane at \(p\). Reflecting oddly or evenly, it follows that \(U(\sigma x)=\pm U(x)\) near \(p\), where \(\sigma\) is reflection in that hyperplane. As \(\ell\) is nonconstant on the plane, a fixed ray from \(p\) in it has \(\ell>0\) and lies in the common exterior of the generator and its reflection. The identity therefore propagates to infinity, where the traveling incidence enforces the plus sign and \(d\) tangent to the facet. This applies to *all* incident facets.

The finite arrangement of incident facet hyperplanes now consists of hyperplanes through \(p\) tangent to \(d\). The cone forming \(H\) near \(p\) contains a full-dimensional sign cell of the central hyperplane arrangement, since \(H\) is regular closed. For a point \(z\) in that cell the whole line \(z+t d\) has the same strict signs. The closure of this cone cell therefore contains both rays along \(\pm d\), contradicting strict support at \(p\). Thus the control construction cannot return a compact finite polyhedron from any admissible smooth physical datum. [Construction and face theorem](../../mixed-largest-controlled-obstacle.md)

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

## 4. An arbitrary confocal quadric web in every dimension

Suppose every open face of a bounded free chamber is a regular piece of a quadric in a common confocal web
\[
           \sum_{i=1}^n\frac{x_i^2}{s+a_i}=1.
\]
The same exclusion holds at every incidence and frequency. This includes pieces of hyperboloids and ellipsoids, repeated semiaxes, nonconvex stepped cells and independent choices of soft and hard faces. Additionally allowed are mirror planes through the origin with normal in a single eigenspace of \(\operatorname{diag}(a_i)\). The proof uses one global Euclidean differential operator and does not require that the entire chamber separate in coordinates.

Group equal values of \(a_i\) into a set \(\mathcal A\) of size \(l\). Put \(m_a\) for their multiplicity, \(\rho_a=|x^{(a)}|\) for the corresponding block radius, and \(L_a=\Delta_{S^{m_a-1}}\) for its spherical Laplacian (zero in a one-dimensional block). At a generic point write
\[
 Q(s)=\prod_{a\in\mathcal A}(s+a),\qquad
 p(s)=Q(s)\Big(1-\sum_a\frac{\rho_a^2}{s+a}\Big)
       =\prod_{\alpha=1}^{l}(s-\lambda_\alpha).
\]
The roots are simple real local coordinates away from the zero-block loci and discriminant. The identity \(p(-a)=-\rho_a^2 Q'(-a)\) gives \(\partial_\alpha\rho_a=\rho_a/[2(\lambda_\alpha+a)]\). The root equation gives \(\sum_a\rho_a^2/(\lambda_\alpha+a)=1\), so the distinct root coordinate vectors are orthogonal by subtraction, and
\[
       h_\alpha^2=\sum_a\frac{\rho_a^2}{4(\lambda_\alpha+a)^2}
                  =\frac{p'(\lambda_\alpha)}{4Q(\lambda_\alpha)}
\]
is their squared length. For \(l\ge2\), abbreviate
\[
 S_\alpha=4Q(\lambda_\alpha)\partial_{\alpha\alpha}
   +\left[2Q'(\lambda_\alpha)+
         2Q(\lambda_\alpha)\sum_a\frac{m_a-1}{\lambda_\alpha+a}\right]\partial_\alpha
   +\sum_a\frac{Q'(-a)}{\lambda_\alpha+a}L_a.
\]
Then \(\Delta=\sum_\alpha S_\alpha/p'(\lambda_\alpha)\). For the radial part this is the orthogonal-coordinate divergence formula: in the reduced \(l\)-dimensional radius variables, \(\prod_\beta h_\beta/h_\alpha^2\) has logarithmic \(\lambda_\alpha\)-derivative \(Q'/(2Q)\), by the Vandermonde formula for \(\prod_\beta |p'(\lambda_\beta)|^{1/2}\). In the full space there is the additional Jacobian \(\prod_a\rho_a^{m_a-1}\). For the angular part evaluate the partial fractions of \(1/p(s)\) at \(s=-a\) to get
\[
   \sum_\alpha\frac{Q'(-a)}{(\lambda_\alpha+a)p'(\lambda_\alpha)}
                  =-\frac{Q'(-a)}{p(-a)}=\rho_a^{-2}.
\]

At a point interpolate the polynomial \(C(s)U\) of degree at most \(l-1\) taking the values \(S_\alpha U\) at \(\lambda_\alpha\). Its leading coefficient is \(\Delta U\) by Lagrange interpolation. Let \(B U\) be the coefficient of \(s^{l-2}\), so it is given by the same sum with each term multiplied by \(\lambda_\alpha-\sigma\), where \(\sigma=\sum_\alpha\lambda_\alpha=|x|^2-\sum_{a\in\mathcal A}a\). This operator has the following global expression, with \(R_{ij}=x_i\partial_j-x_j\partial_i\):
\[
 \begin{split}
   B &=\operatorname{div}(K\nabla)
      =-\sum_{i<j}R_{ij}^2+
         \sum_i\Big(\sum_{a\in\mathcal A}a-a_i\Big)\partial_i^2,\\
   K&=xx^{\mathsf T}-\operatorname{diag}(a_i)-\sigma I .
 \end{split}
\]
For verification \(xx^{\mathsf T}-\operatorname{diag}(a_i)\) has eigenvalue \(\lambda_\alpha\) on the radial coordinate vector \((x_i/[2(\lambda_\alpha+a_i)])_i\), and eigenvalue \(-a\) on each block sphere tangent. In orthogonal radial coordinates \(\lambda_\alpha-\sigma\) is independent of \(\lambda_\alpha\), so it can be placed inside the corresponding divergence without extra derivative. In the angular part of the interpolation, write \(\lambda_\alpha-\sigma=(\lambda_\alpha+a)+(-a-\sigma)\). The constant correction vanishes since \(\sum_\alpha1/p'(\lambda_\alpha)=0\) for \(l\ge2\). The spherical coefficient is consequently \((-a-\sigma)/\rho_a^2\), in agreement with \(K\). Expanding the Cartesian divergence gives the claimed polynomial in Euclidean Killing fields. In particular \(B\) commutes with \(\Delta\).

Here is the wall-preservation property. Near a face \(\lambda_j=\mathrm{constant}\), the top coefficient \(\Delta U=-k^2 U\) of \(C(s)U\) is already prescribed by the equation. The remaining \(l-1\) coefficients are determined by the other \(l-1\) interpolation equations
\[
 (C(\lambda_\alpha)U)+k^2\lambda_\alpha^{l-1}U
          = S_\alpha U+k^2\lambda_\alpha^{l-1}U,\quad\alpha\ne j.
\]
Equivalently interpolate the polynomial of degree at most \(l-2\) on the right-hand side at those distinct points; its leading coefficient is \(BU\). This expresses \(B\) on *every Helmholtz solution* as a purely tangential differential operator with coefficients independent of \(\lambda_j\), on a neighborhood of that face. It therefore preserves zero trace and zero \(\partial_{\lambda_j}\) separately. The latter is equivalent to the homogeneous Neumann condition by orthogonality. The regular points with nonvanishing blocks and simple roots are dense on each regular quadric face; extension of each relevant trace to the exceptional points follows by smoothness. At any allowed mirror face, \(B\) commutes with that orthogonal reflection, preserving either parity. For \(l=1\) the web is concentric spheres, and the ordinary angular operator \(B=-\sum R_{ij}^2\) is tangential independent of the radius and preserves every central mirror.

All iterates thus lie in one finite-dimensional mixed \(k^2\) eigenspace, giving \(P(B)U=0\) as in section 2. The leading term of \(B^j e^{ikd\cdot x}\) along a generic ray is the incident wave multiplied by \(k^{2j}(|x|^2-(d\cdot x)^2)^j\); the translations contribute terms of lower degree. All iterates applied to the outgoing field still decay like \(O(r^{-(n-1)/2})\), since the \(R_{ij}\) are angular derivatives and Cartesian derivatives preserve outgoing decay. This contradiction finishes the proof.

**What worked.** Eliminating just one separated coordinate in the interpolation gives a tangential formula for the same global operator on *each* candidate face, including a mixed set of quadric families. Repeated semiaxes contribute explicit spherical derivative terms but leave the far-field contradiction unchanged.

**What remains.** A general collection of quadric patches with unrelated foci does not share this operator. The local chamber still has to be physically free throughout its closure.

The [independent numerical substitution](../../check-confocal-chamber-operator.js) evaluates \(S_\alpha\) directly on a plane wave, divides out the common phase, and compares both interpolated coefficients with the Cartesian Laplacian and \(B\). The maximum absolute errors were \(1.07\times 10^{-14}\) in dimension two, \(5.78\times10^{-15}\) in dimension three, \(1.78\times10^{-14}\) with block sizes \(2,1,2\) in dimension five, and \(1.78\times10^{-15}\) with two size-three blocks in dimension six. These checks test the signs and the block multiplicities; the preservation of the wall traces uses the exact interpolation argument above.
