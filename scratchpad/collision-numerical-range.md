# The signs of every rotated far-field difference at a prescribed-wave collision

Let \(S_i=I+F_i\) be the unitary scattering matrices of two distinct
nonempty bounded \(C^2\) sound-soft obstacles with connected exteriors
in \(\mathbb R^n\), \(n\ge2\), at a fixed \(k>0\). Write \(A=S_1-S_2\)
and, on \(L^2(S^{n-1})\), form the compact self-adjoint operators
\[
 B_\phi=\tfrac12(e^{i\phi}A+e^{-i\phi}A^*),\qquad \phi\in\mathbb R .
\]
Multiplying the physical far-field operator by its fixed normalization
only rotates and rescales this family. Then the following statements
hold at the prescribed frequency.

- A collision at one prescribed plane-wave direction forces **at
  least one positive and one negative eigenvalue of every \(B_\phi\)**.
  In particular the origin is interior to the numerical range of \(A\).
  If even one rotation is semidefinite, every single traveling wave
  distinguishes the two obstacles.
- Collisions at two distinct nonantipodal prescribed directions force
  **at least two positive and two negative eigenvalues of every
  \(B_\phi\)**, with multiplicities.
- If either obstacle has a nonflat algebraic wall patch, collisions
  at \(m\) distinct prescribed directions require at least \(m\)
  eigenvalues of each sign in every \(B_\phi\), including antipodal
  configurations. The same \(m\) bound holds for incidences on \(m\)
  different unoriented axes if either obstacle has a deficient real
  radiation signature at some individual direction.

## A finite-dimensional measure of the kernel mismatch

Let \(V=\ker_{\mathcal D'} A\), where \(\mathcal D'\) is the space
of distributions on the angular sphere. The difference kernel is
smooth. \(V\) is finite dimensional: the physical total fields for
these incidences restrict injectively to a Dirichlet eigenspace of a
bounded nonempty discrepancy chamber at \(k^2\).
[Distributional argument](../Schiffer_Ansh/scratchpad/reversed-column.md)
Set \(T=S_1\). From \(A^*T=-S_2^* A\) and the inverses of the
scattering matrices on distributions,
\[
 TV=\ker_{\mathcal D'} A^*,\qquad
 r=\dim V-\dim(V\cap TV)=\dim(V+TV)-\dim V .
\]
The integer \(r\) is symmetric on interchanging the obstacles, since
\(S_1=S_2\) on \(V\). For any \(\phi\), \(B_\phi\) on \(V\) is
\(e^{-i\phi}A^*/2\), with image of dimension \(r\). Its Hermitian
form vanishes on \(V\times V\): one term contains \(Af\) and the
other \(Ag\), both zero. Pairings of the smooth outputs with
distributions are well defined.

Select \(v_1,\ldots,v_r\in V\) with linearly independent \(B_\phi v_i\).
There exist smooth \(w_1,\ldots,w_r\) making their cross Gram matrix
the identity, for instance by inverting the \(L^2\) Gram matrix of
those smooth outputs. The Hermitian matrix of the form on these
\(2r\) vectors is
\[
             \begin{pmatrix}0&I\\ I&H\end{pmatrix},
             \qquad H=H^* .
\]
It has \(r\) eigenvalues of each sign by an elementary congruence
to the matrix with \(H=0\). This inertia lower bound applies on
\(L^2\): replace the finitely many distributions \(v_i\) by their
smooth angular mollifications. The Gram entries converge because a
smooth kernel maps a distributionally convergent, bounded-order
sequence to a sequence converging in every \(C^j\) norm. Equivalently
pair the fixed smooth kernel with the product of two angular
mollifications. The finite Gram matrix stays nonsingular with the
same inertia. The variational principle now gives at least \(r\)
eigenvalues of each sign for \(B_\phi\).

## How many prescribed incidences force \(r\) to increase

Let \(\mu_i=\delta_{d_i}\in V,\ 1\le i\le m\). Suppose their
positive-power responses \(\{F_1^j\mu_i:j\ge1,\ 1\le i\le m\}\)
are jointly linearly independent. Then the iterates
\(\{T^j\mu_i:0\le j\le L,\ 1\le i\le m\}\) are independent for
every \(L\): use the binomial change of basis between \(T^j\) and
\(F_1^j\), and independence of the distinct atoms modulo smooth
functions. On the other hand
\[
 \dim\Big(\sum_{j=0}^L T^j V\Big)\le\dim V+Lr .
\]
At each step already \(T^{L-1}V\) lies in the preceding sum, and
the dimension gained by adding \(T^L V\) to that last subspace
alone is \(r\), by invertibility of \(T\). Consequently
\(m(L+1)\le\dim V+Lr\) for every \(L\), forcing \(r\ge m\).

The required independence follows from the
[one-atom theorem](traveling-atom-range.md) for \(m=1\), and from the
[two-atom theorem](two-traveling-atoms.md) for two nonantipodal
directions. For the other two cases argue as follows. A polynomial
relation among these smooth positive-power responses would, after
canceling common powers of \(F_1\) on \((\ker F_1)^\perp\), give
\[
 F_1\left(\sum_i c_i\delta_{d_i}+g\right)=0
\]
with some \(c_i\ne0\) and \(g\) real analytic on the sphere (a finite
combination of smooth far responses analytic in observation angle).
The resulting entire incident field vanishes on the physical wall.
On a nonflat algebraic patch this is excluded for *every* nonempty
atomic set by the [algebraic-curve argument](algebraic-quadrature.md).
At an obstacle having a deficient individual direction, every such
atomic part must contain both antipodes of that exceptional axis by
the [far-branch calculation](two-traveling-atoms.md); an experiment
with distinct unoriented axes forbids this. Relabel the two obstacles
if necessary to put the relevant hypothesis on the first.

Finally the numerical range is convex by the Toeplitz–Hausdorff
theorem. If its closure did not have the origin in its interior, it
would have a separating line through zero (including strict separation
when zero is outside the closure). This would make some \(B_\phi\)
semidefinite. In the plane a convex set and its closure have the same
interior, so zero is also interior to the actual numerical range.
These tests use properties of the proposed pair of full scattering
operators. A measured column alone need not provide either inertia
or numerical range.

## The same inertia on any positive-measure aperture

Let \(E\subset S^{n-1}\) be measurable with positive surface measure,
and compress \(B=B_\phi\) to \(L^2(E)\) by extending inputs by zero
and restricting outputs. The positive and negative eigenvalue counts
of this compression are **the same** as those of \(B\), including an
infinite count. This applies to each \(\phi\) separately. The
incident directions whose equal columns triggered the inertia bounds
need not lie in \(E\).

To verify the required angular analyticity, take any unit degree-\(l\)
spherical harmonic \(Y\). Then \(\|B Y\|_2\le C e^{-cl}\) for some
fixed \(c>0\) independent of the harmonic. For example center a fixed
ball around both obstacles. The regular Helmholtz wave with density
\(Y\) has Taylor terms of orders \(<l\) equal to zero by orthogonality
to lower-degree spherical polynomials. Expanding \(e^{ik\theta\cdot x}\)
on a slightly larger ball therefore bounds the incident \(C^1\)
norm by \(C C_0^l/(l-1)!\) for \(l\ge1\): a first derivative can
lower the starting Taylor order by at most one. Boundedness of the
exterior Dirichlet solution map gives the same far-field bound up to
a fixed constant. For the adjoint use \(F_i^*=J F_i J\) from reciprocity,
since \(J\) preserves degree and norm. Thus all four terms defining
\(B\) have the asserted decay.

Set \(P=|B|^{1/2}\). For unit harmonics,
\[
 \|P Y\|_2^2=\langle Y,|B|Y\rangle
       \le \||B|Y\|_2=\|B Y\|_2 .
\]
It follows by self-adjointness of \(P\) that the degree-\(l\)
harmonic coefficients of \(P f\) decay exponentially, uniformly
on the unit sphere of \(L^2\). In particular \(P f\) is real analytic
on the angular sphere: the harmonic series extended radially by the
factor \(r^l\) converges on a ball of radius greater than one, since
the multiplicities and sup norms of unit harmonics grow at most
polynomially by the addition formula. The harmonic extension is
analytic in the interior of this enlarged ball.

If \(f\) is orthogonal to \(P L^2(E)\), self-adjointness gives
\(P f=0\) almost everywhere on \(E\). A nonzero real-analytic
function on the connected sphere has a zero set of measure zero,
so \(P f=0\) everywhere. Hence \(P L^2(E)\) is dense in
\((\ker B)^\perp=\overline{\operatorname{ran}P}\). Given any
finite set of positive orthonormal eigenvectors of \(B\),
approximate them in \(L^2\) by \(P\) of functions supported in
\(E\). In the form for \(\operatorname{sgn} B\) their Gram matrix
is arbitrarily near the identity. The corresponding \(E\)-supported
preimages then have positive definite Gram matrix for \(B\), since
\(B=P\operatorname{sgn}(B)P\). The same argument gives all finite
negative counts. The reverse inertia inequality holds for every
compression by the variational principle. In particular the
origin-interior numerical-range conclusion also holds on each such
aperture for the compression of \(A\).
