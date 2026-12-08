# Repeated shell resonances required for a one-dimensional far-field curve

Use one incident traveling plane at a fixed wavenumber \(k\), in dimension \(n\ge2\).
Let \(K\Subset W^\circ\) be smooth hard solids with connected exteriors, let
\(V=W^\circ\setminus K\) be a connected shell, and assume both boundaries are
\(C^\infty\). In the exterior of \(K\) add the real potential \(t1_V\).
Write \(p_t\) for the far field, \(p_W\) for the hard outer far field and
\(q=\partial_\nu U_W\) on \(\Gamma=\partial W\), with the normal pointing
out of the solid. The same normalization of the far field is used throughout.

If the curve \(\{p_t:t\ge0\}\) lies in one complex affine line, then all
of the following hold.

1. For **each** shell Dirichlet eigenvalue \(\lambda\), the positive boundary
   operator
   \[
   R_\lambda f=\sum_{\ell:\,\lambda_\ell=\lambda}
      (\partial_\nu\phi_\ell)|_\Gamma
      \langle(\partial_\nu\phi_\ell)|_\Gamma,f\rangle
   \]
   has \(q\) as an eigenvector, possibly in its kernel. Here the \(\phi_\ell\)
   form a real orthonormal eigenbasis on \(V\) and the boundary inner product
   uses conjugation in its first factor. In particular a simple shell
   eigenvalue must satisfy \(R_\lambda q=0\). Testing one simple
   eigenfunction with nonzero pairing rules out an affine line for the
   unmodified, spatially constant filling.
2. At every active level \(R_\lambda q\ne0\), the contrast
   \(t=k^2-\lambda\) gives exactly \(p_t=p_W\). Some complex
   Dirichlet eigenfunction at this level has *exactly the prescribed*
   conormal \(q\) on the whole outer boundary. Its two real parts
   (real and imaginary quadratures) are independent. The square roots
   of the distinct active levels have bounded gaps at high frequency.
3. With \(\Delta_\Gamma\) the positive boundary Laplacian and
   \(\mathsf H,\mathsf K\) the mean and scalar curvature in the
   Han–Hassell–Hezari–Zelditch convention, there is one real constant
   \(\eta\) such that
   \[
   \left[\Delta_\Gamma-\frac{(n-1)^2}{4}\mathsf H^2+
          \frac{(n-1)(n-2)}{2}\mathsf K\right]q=\eta q.
   \]
   This test only needs the hard outer wall and its pressure for the
   prescribed plane.

For hard endpoints that match, equality in the one-column bound \(E\ge2\pi\)
forces such an affine line by the temporal Fourier identity. Each failed
test therefore makes the inequality strict. The auxiliary negative contrasts
in item 2 are comparisons at the original frequency. They enter the proof by
analytic continuation of the contrast; the cost \(E\) itself uses only
nonnegative contrasts. [Barrier and return cost](327-nested-barrier.md) ·
[Temporal Fourier identity](327-nested-column.md)

## Boundary spectral proof

The constant barrier converges to the hard outer field for large positive
contrast. For each finite real contrast the radiating problem is uniquely
solvable, even for attractive potentials, by flux, exterior uniqueness and
interior unique continuation. The volume resolvent identity then gives local
real analytic dependence at every real contrast. Thus an affine line
containing the positive-contrast curve also contains the limit \(p_W\) and
all its real-contrast values. The curve is nonconstant: its initial
one-plane work is a positive constant times \(\int_V|U_K|^2\).
Take a nonzero outgoing column difference from \(p_W\), with outgoing
field \(v\) in the outer exterior, trace \(f\) and conormal \(g\) on
\(\Gamma\). Exterior uniqueness gives the representation
\(U_t=U_W+c(t)v\) there. Its trace \(f\) is nonzero by uniqueness
for the exterior Dirichlet problem. At a finite step the transmission
conditions and smooth separated walls give smooth traces on \(\Gamma\).

Let \(D(z)\) be the shell Dirichlet-to-Neumann map at squared interior
frequency \(z\), with zero trace on \(\partial K\) and output restricted
to \(\Gamma\). Away from its poles and from zeros of \(c\),
\[
                 D(z)f=g+q/c(k^2-z).
\]
Testing against any smooth function orthogonal to \(q\) and continuing
meromorphically shows that every residue applied to \(f\) lies in
\(\mathbb C q\). The residue at \(\lambda\) is \(R_\lambda\) with the
convention \(D(z)\); only its range is needed. This also follows by
Green's identity against the shell eigenspace. [Boundary residues of the
Dirichlet-to-Neumann map](https://www.numerik.math.tugraz.at/~behrndt/BehrndtKuehnRohlederPAMM2013.pdf)

Extend \(f\) by zero to \(\partial K\), which is separated from \(\Gamma\).
The smoothed boundary spectral sum in Theorem 1 of Han, Hassell, Hezari
and Zelditch is a scalar combination of the \(R_\lambda f\) on \(\Gamma\).
Their leading term gives \(f\in\mathbb C q\). Their next term, obtained
after subtracting \(f\) and multiplying by the squared spectral frequency,
gives item 3. The operator in that term is real and selfadjoint on the
closed boundary, making \(\eta\) real. In particular every \(R_\lambda q\)
is a real nonnegative multiple of \(q\) by positivity. [Theorem 1, equations
(1.1) and (1.2)](https://arxiv.org/pdf/1311.0935#page=2)

At an active level the actual shell trace at \(t=k^2-\lambda\) must
be orthogonal to all conormals of this eigenspace by Green's identity.
Since that trace equals \(c(t)f\), this forces \(c(t)=0\). The exterior
field is exactly \(U_W\), so transmission gives the prescribed outer
conormal to the interior Dirichlet eigenfunction. If a rotated real part of
\(q\) vanished on any open outer patch, the corresponding real part of
\(U_W\) would have zero Cauchy data there and vanish in the entire outer
exterior. The real part of a traveling plane has nonzero limiting mean
square on a ray parallel to its direction, whereas the scattered field
decays. This proves independence and rules out simple active levels.

The boundary Kuznecov formula for the same zero extension gives
\[
 \sum_{\sqrt\lambda<R}
 \frac{\langle q,R_\lambda q\rangle}{\lambda}
 = \frac{2}{\pi} R\|q\|^2_{L^2(\Gamma)}+O_q(1).
\]
Taking differences at \(R\) and \(R+L\) gives a strictly positive sum for
a sufficiently large fixed \(L\), uniformly for large \(R\). Hence each
such interval contains an active level. Merely having infinitely many
multiple eigenvalues says less: these levels must reproduce the same
outer complex conormal and occur with bounded gaps in square-root frequency.
[Theorem 6](https://arxiv.org/pdf/1311.0935#page=3)

## What a matching pair can test at small positive contrasts

Whenever this curve is nonaffine, **every two distinct sufficiently small
positive contrasts**, together with contrast zero, give three
complex-affinely independent columns. Indeed let \(a_1=p'_0\ne0\)
by the initial work identity, and let \(m\ge2\) be the first Taylor
order with a coefficient independent of \(a_1\). It exists by
analyticity. Choose two continuous linear functionals so that the first
detects \(a_1\) and the second kills it but detects the coefficient of
order \(m\). Their ratio (second over first), applied to \(p_t-p_0\),
is \(b t^{m-1}+O(t^m)\) with \(b\ne0\). After a constant rotation its real
part has strictly positive derivative for all sufficiently small positive
\(t\). The two ratios therefore differ, proving the claim.
The fields can also be projected onto an appropriate pair of angular
Fourier or spherical harmonic coefficients since these harmonics are
complete. Nonaffinity and the three-sample width yield
\(A(E-2\pi)\ge 2\pi^2 w^2>0\) for any collision, where \(w\) is the least
maximum distance of these three columns to a complex affine line.
The separate local planar calculation establishes nonaffinity from an
exposed smooth wall arc. [Planar wall proof](329-uniform-planar.md)

## An annulus realizes the frequency spacing for a different incident field

Take concentric disks of radii \(a<b\) in two dimensions and use the
regular incident cylindrical wave \(J_1(kr)e^{i\theta}\). It is a
Herglotz wave with just one angular harmonic. Choose \(k^2\) to be
the first radial Dirichlet eigenvalue in degree one on the annulus.
Starting with the inner disk, the radial total vanishes at \(a\)
and solves that same second-order equation, so it also vanishes at \(b\).
The exterior incident and outgoing parts give a nonzero total field.
Thus the hard disks have the same column for this input. For every
uniform real contrast only degree one scatters. At each degree-one
radial eigenvalue \(\lambda_j\), the annular eigenfunction can be scaled
to have the same nonzero conormal on \(r=b\), by radial ODE uniqueness.
It then glues to the hard outer field. The square roots of these levels
are \(j\pi/(b-a)+O(1/j)\): the substitution \(v=\sqrt r\,u\) gives
a one-dimensional Dirichlet interval with bounded potential
\(3/(4r^2)\), so comparison with the free interval proves the estimate.
The example realizes linear growth in the number of distinct active
levels. It also explains the use of the incident plane at infinity in
the separate planar exclusion. In higher dimensions the curvature and
boundary spectral tests above still leave open whether the uniform shell
curve can lie on an affine line for a traveling plane.
