# An outward moving wall cannot trace a real algebraic curve of far fields

Fix one real plane wave \(I(x)=e^{ikd\cdot x}\) in dimension \(n\ge2\). Let \(D_t\) be a smooth nested family of bounded sound-soft obstacles with connected exteriors. Suppose that on a time interval some wall patch has strictly positive outward speed. After shrinking this interval, assume that the patch keeps moving strictly outwards. Denote its complete ordinary far-field column by \(F_t\).

**Proposition.** On any such interval the columns cannot lie in a real affine algebraic curve in a finite-dimensional real affine space of angular amplitudes. This includes any curve parameterized by finitely many trigonometric harmonics, with arbitrary reparameterization, and any curve parameterized by rational functions of a real parameter. In particular a returning column along an outward path has infinitely many nonzero temporal Fourier coefficients in every continuous increasing parameter on the loop. The statement applies to the full physical column at one fixed frequency and requires no spectral assumption on the shell.

The earlier positive-area argument excludes one circular harmonic at equality in its sharp path-length inequality. The proof here addresses any finite set of positive and negative harmonics and any nonsingular projective parameter curve. [Single-column phase bound](../Schiffer_Ansh/scratchpad/monotone-scattering-path.md)

## Common zeros of two meromorphic sections

First, no moving interval has constant column. Indeed Rellich uniqueness would make one total field zero on the open set swept by a later moving patch. This conflicts with its incident wave at infinity. Restricting to smaller intervals with positive wall speed retains this observation.

Suppose the proposition fails. A real affine algebraic curve has finitely many irreducible components and singular points. Shrink the time interval so that its nonconstant continuous image belongs to a single smooth real arc. One can do this by choosing an image point outside the finite exceptional set and restricting to a small neighborhood of that point. Use the normalization \(X\) of the irreducible complex projective closure of the arc. This smooth projective curve has an antiholomorphic real structure \(\tau\), and the affine coordinates are real meromorphic functions on it, meaning \(f(\tau z)=\overline{f(z)}\). The physical column on the arc has a meromorphic parametrization on \(X\). No analytic dependence of \(t\) on the normalization coordinate is required.

Let \(A\) be the real affine span of the arc. Its affine linear equations hold on the entire complexified curve by the identity principle. Choose physical columns on an early open part of the interval affinely spanning \(A\). Indeed a proper affine subspace containing that early image would contain a nonconstant subarc and hence the entire algebraic arc. Use the chosen columns as an affine frame. The finitely many associated scattered fields are all outgoing and defined on the connected exterior \(E\) of the last of these early obstacles. Affine interpolation gives a meromorphic family \(W(z,x)\) of outgoing fields in \(E\), involving the same meromorphic coordinates on \(X\). The sum of the affine coefficients equals one. For a physical parameter \(z_t\) later in the interval, Rellich gives \(I(x)+W(z_t,x)=U_{D_t}(x)\) in the exterior of \(D_t\), since it is contained in \(E\).

Consider the meromorphic functions of \(z\)
\[
 P_x(z)=I(x)+W(z,x),\qquad
 Q_x(z)=\overline{I(x)}+\overline{W(\tau z,x)}.
\]
Use the pole divisor \(B\) of the outgoing-field-valued meromorphic map \(W\), taking the actual orders after any linear cancellations among outgoing fields. At every pole its highest Laurent coefficient is a nonzero outgoing field on \(E\). The functions \(P_x,Q_x\) define holomorphic sections of \(\mathcal O(B),\mathcal O(\tau B)\), respectively. Their coefficients in fixed finite bases depend real analytically on the real variable \(x\in E\). At a wall point swept by the moving patch after the early interval, the physical parameter \(z_t\) is a common zero since \(\tau z_t=z_t\). Positive normal speed supplies an open set of such points in \(E\).

Pairs of sections with a common zero form a closed algebraic set in the product of the two finite-dimensional spaces of sections. Indeed their incidence with the zero point is closed in this product times \(X\), and projection from the projective curve is closed. Therefore every polynomial equation defining this set holds on the swept open set and, by real analytic continuation, throughout \(E\). In particular **at every sufficiently distant real point** a common zero exists on the compact complex curve, possibly away from its real locus. [Projective projection is closed](https://stacks.math.columbia.edu/tag/01WC)

## The incident and outgoing radial phases separate all the possible poles

Choose \(\omega\ne d\) where every nonzero leading Laurent coefficient of \(W\) at the finitely many poles has nonzero far field. This is possible by Rellich and angular real analyticity. Put \(p=(n-1)/2\) and \(\gamma=k(1-d\cdot\omega)>0\). At \(x=r\omega\), away from \(B\), the scattered terms tend uniformly to zero on compact subsets of \(X\), whereas \(|I|=1\). The analogous assertion holds away from \(\tau B\) for \(Q\). Hence common zeros for an unbounded sequence of radii must accumulate, after extraction, at a point \(b\in \operatorname{supp}B\cap\operatorname{supp}(\tau B)\). At the poles themselves the corresponding regularized sections have nonzero leading coefficients for all large \(r\) by the choice of ray.

Use one local holomorphic coordinate \(w\) vanishing at \(b\) and write \(m,\ell\) for the positive respective pole orders. Let \(A_b,C_b\ne0\) be the respective outgoing and conjugate-outgoing leading far amplitudes in this coordinate. Clearing the two poles at a common zero \(w\to0\) gives
\[
 w^m=-r^{-p}e^{i\gamma r}(A_b+o(1)),\qquad
 w^\ell=-r^{-p}e^{-i\gamma r}(C_b+o(1)).
\]
For the first equation, multiply by \(w^m/I\). The coefficient of the outgoing part is \(r^{-p}e^{i\gamma r}(A_b+O(|w|)+O(r^{-1}))\) by the ordinary far-field expansion of finitely many fixed fields. For the second, multiply by \(w^\ell/\bar I\) and use the conjugate expansion. This also justifies the estimates when \(w\) varies with \(r\).

The moduli force \(m=\ell\), since \(p>0\). Division then gives \(e^{2i\gamma r}=C_b/A_b+o(1)\). There are only finitely many possible ratios. Choose radii tending to infinity with \(e^{2i\gamma r}\) equal to a unit complex number outside that list. Extracting any convergent subsequence of common zeros on the compact parameter curve gives the contradiction. This proves the proposition.

For the temporal Fourier assertion, a finite Fourier series traces a real rationally parameterized algebraic curve in the real span of its finitely many angular coefficients. For a continuous loop, equality to a finite sum in temporal \(L^2\) gives pointwise equality. Thus even a finite sum that winds many times cannot give an exact return path for this problem.

## Three independent shape derivatives on a dense open set

In the ordinary normalization the plane-wave optical theorem for each intermediate obstacle gives
\[
 \|F_t\|_{L^2(S^{n-1})}^2+2\operatorname{Re}(\overline{C_n}F_t(d))=0,
 \qquad C_n=(2\pi/k)^{(n-1)/2}e^{-i\pi(n-1)/4}.
\]
This follows from unitarity in the form \(I+C_n^{-1}F\), subtracting the free identity before taking the diagonal of the smooth kernel. On any real affine plane of columns the left side is a real quadratic polynomial with positive definite quadratic part. Its zero set is a circle in the induced angular Hilbert metric, a point, or empty. The proposition therefore gives a parameter-free consequence. On **every** interval of strict movement, the columns have real affine span of dimension at least three. Four of them can be chosen affinely independent. On any prescribed open receiver aperture, three real scalar readings (each a real or imaginary part at a point) distinguish those three independent differences, by angular analyticity and linear algebra. [Far-field identities for sound-soft scattering](https://epubs.siam.org/doi/10.1137/S0036139997332257)

For a \(C^3\) family of columns the real vectors \(F'_t,F''_t,F'''_t\) are linearly independent on a dense open subset of the moving interval. To see this, work on any open subinterval. Some smaller interval must have \(F',F''\) independent. Otherwise, near any point with nonzero derivative, the normalized tangent has zero derivative, giving a straight subarc. If the three derivatives remained dependent on the smaller interval, \(F'''=a F'+b F''\) with continuous real coefficients obtained from the invertible Gram matrix. Project this linear system orthogonally to the span of \(F',F''\) at one time. Uniqueness for the homogeneous ordinary differential system keeps the projected derivatives zero, putting that whole subarc in an affine plane. Both alternatives contradict the preceding result. Independence is open by its Gram determinant. The differentiability here is that of the ordinary shape path at fixed incidence and frequency. [Domain differentiation for sound-soft obstacles](https://people.math.ethz.ch/~hiptmair/Seminars/SHAPECALC/Papers/KIR93.pdf)

The proposition does not force an outward path between two matching obstacles to lie in a finite-dimensional algebraic curve. Even a closed space curve can have three independent derivatives on a dense open set. Unrestricted endpoint uniqueness remains open.
