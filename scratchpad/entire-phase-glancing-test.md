# A full-column test for the singularities of the two real phases

Fix a nonempty admissible sound-soft obstacle, \(k>0\), the traveling
wave \(e^{ikd\cdot x}\), and the exact far field \(F\) in the convention
\(u^s(r\theta)\sim r^{-(n-1)/2}e^{ikr}F(\theta)\).
Write \(s_n=|S^{n-1}|\), with ordinary surface measure. If any real
quadrature of the total field has a single-valued entire Helmholtz
continuation, its measured cross section obeys
\[
 \|F\|_2^2\ \ge\
 \frac{8(2\pi/k)^{n-1}}{s_n(1+\rho_n)},\qquad 0\le\rho_n<1 .
 \tag{1}
\]
The constant is specified below. In three dimensions one may take
\(\rho_3=1/3+\sqrt{1+\pi^{-2}}/(2\pi)<0.501\). In particular, below
this cross section *every* nontrivial real quadrature fails entire
continuation. There are no shape, size or component-count assumptions.
This tests the whole column. A source associated with just one of
several recovered rooms can have a different rank.

The same continuation, or a measured scalar continuation with finitely
many point monopoles, gives a finite catalogue of possible smooth wall
components from the support points of a single scalar zero set. Three
or fewer admissible support points identify the entire obstacle. In the
plane one predetermined transverse support direction suffices.

## The real field determined by the data

Set \(L_n=(2\pi/k)^{(n-1)/2}e^{-i\pi(n-1)/4}\). For \(|\alpha|=1\)
the phase \(\operatorname{Re}(\alpha U)\) admits the asserted entire
continuation precisely when
\[
 g(\theta)=\frac{\alpha F(\theta)}{2L_n},\qquad
 g(-\theta)=\overline{g(\theta)}.
 \tag{2}
\]
Then the actual field in the exterior agrees with the restriction of
the real function
\[
 v(x)=\operatorname{Re}(\alpha e^{ikd\cdot x})
           +H_g(x),\qquad
 H_g(x)=\int_{S^{n-1}}g(\theta)e^{ik\theta\cdot x}\,dS_\theta .
\]
Here and below only the chosen real phase of the actual field is
identified with \(v\). For smooth \(g\), the outgoing coefficient of
\(H_g\) is \(L_ng(\theta)\) and the incoming coefficient is
\(\overline{L_n}g(-\theta)\), by stationary phase at the two poles.
Physical far fields are real analytic in the receiving angle.
If (2) holds then both coefficients match those of
\(\operatorname{Re}(\alpha u^s)\). In their difference the spherical
coefficients of both the incoming and outgoing radial Hankel functions
vanish, so the difference vanishes outside, and then on the connected
exterior. Conversely, if the phase extends, subtract its incident
sinusoid and \(H_g\) using the indicated \(g\). The result is an
entire solution with only incoming spherical waves outside a ball,
hence zero by flux conservation and incoming Rellich uniqueness.
Reality of the entire correction forces the symmetry in (2), by
injectivity of the Fourier transform on finite measures. This is the
whole-column version of the [single-real-phase test](../Schiffer_Ansh/scratchpad/soft-room-standing-phase-audit.md).
[Herglotz asymptotics](https://doi.org/10.1002/mma.4794)

## Two points where the incident direction is tangent to the wall

On every smooth solid component \(D\), the restriction \(v|_D\) is a
nonzero Dirichlet eigenfunction at \(k^2\). Choose a unit \(e\perp d\)
and let \(p_+,p_-\) maximize and minimize \(e\cdot x\) on its closure.
The slab width \(w=(p_+-p_-)\cdot e\) obeys \(kw>\pi\). Indeed slicing
the zero-extended eigenfunction along \(e\) gives the interval Poincaré
bound \((\pi/w)^2\); equality in the full Rayleigh quotient would force
all transverse derivatives to vanish, impossible for a nonzero compactly
supported function. At both points \(d\) is tangential, so \(v=0\)
and \(\partial_dv=0\). Consequently
\[
 H_g(p_\pm)+(ik)^{-1}\partial_d H_g(p_\pm)
     =-\alpha e^{ikd\cdot p_\pm}.
 \tag{3}
\]
This already gives \(\|g\|_1>1\). The left side of (3) is
\(\int(1+d\cdot\theta)g(\theta)e^{ik\theta\cdot p_\pm}\).
Its absolute value is bounded by \(\|g\|_1\), since \(|g|\) is even.
Equality at both points forces \(e^{ik\theta\cdot(p_+-p_-)}\) to be
constant on an open subset of the nonzero set of \(g\), which is
impossible for two distinct points.

For (1), work in the real Hilbert space of Hermitian densities with the
ordinary \(L^2(dS)\) norm. The functional
\(\operatorname{Re}\{e^{-i\beta}(H_g+(ik)^{-1}\partial_dH_g)(p)\}\)
has Riesz vector
\[
 f_{p,\beta}(\theta)
   =(\cos\beta+i(d\cdot\theta)\sin\beta)e^{-ik\theta\cdot p}.
\]
Its norm squared is \(s_n(\cos^2\beta+n^{-1}\sin^2\beta)\).
Define \(\rho_n\) as the supremum of
\(|\langle f_{p,\beta},f_{q,\gamma}\rangle|/s_n\) over both phases and
point differences satisfying \(k|P_{d^\perp}(p-q)|\ge\pi\), with
\(P_{d^\perp}\) orthogonal projection. Scaling and rotation leave only
the dimension in this number. As \(k|p-q|\to\infty\) the pairings
tend uniformly to zero by stationary phase for the finitely many
polynomial sphere densities of degree at most two in this expression.
On any bounded range, Cauchy–Schwarz equality at value one would require
both phases to have zero sine by the norm bound. It would then require
\(e^{ik\theta\cdot(p-q)}\) to be constant, which violates the
separation. Compactness yields \(\rho_n<1\).

Choose the two phases to give value one on the right sides of (3).
Then \(2=\langle g,f_{p_+,\beta}+f_{p_-,\gamma}\rangle\), and the
squared norm of that sum is at most \(2s_n(1+\rho_n)\). Substitution
of (2) gives (1).

In \(n=3\) set \(t=k|p-q|\), \(a=d\cdot(p-q)/|p-q|\) and
\(j(t)=\sin(t)/t\). The real \(2\)-by-\(2\) pairing matrix in the
cosine and sine coordinates, divided by \(s_3\), has diagonal entries
bounded in absolute value by \(1/t\) and \(1/3\) respectively. The first
is the uniform spherical average \(j(t)\); the second uses the spherical
mean of \((d\cdot\theta)^2\). Both off-diagonal absolute values equal
\(|a j'(t)|\) by differentiation of the radial average. Since the
transverse separation gives \(t\sqrt{1-a^2}\ge\pi\),
\[
 |a j'(t)|\le
  \sqrt{1-\pi^2/t^2}\,\frac{\sqrt{1+t^{-2}}}{t}
  \le \frac{\sqrt{1+\pi^{-2}}}{2\pi}.
\]
The last step uses \(x\sqrt{1-x^2}\le1/2\) for \(x=\pi/t\).
The matrix operator norm is bounded by the common bound on both
absolute row and column sums, giving the stated \(\rho_3\).

The three-dimensional optical theorem in this normalization reads
\(\|F\|_2^2=(4\pi/k)\operatorname{Im} F(d)\). It follows by evaluating
the conserved imaginary flux of the total field on a large sphere;
the scattered flux is \(k\|F\|_2^2\), and stationary phase in the
two incident–scattered cross terms gives
\(-4\pi\operatorname{Im} F(d)\). Hence the single forward reading
\[
 k\,\operatorname{Im}F(d)
       <\frac{2}{1+1/3+\sqrt{1+\pi^{-2}}/(2\pi)}
\]
already excludes an entire continuation for every real phase. The
threshold is approximately \(1.3330\). In particular small nonempty
soft balls give physical data satisfying the strict test, by the
[small-ball estimate](nested-shell-second-multiplicity.md).

## All possible planar walls from the simultaneous zeros

Allow the real continuation \(v\) to have finitely many distinct
nonzero logarithmic monopoles. For example choose known real weights
and sites, write \(\Psi\) for the corresponding sum of outgoing
fundamental solutions, and use \((\alpha F-F_\Psi)/(2L_2)\) in (2).
If this residual density is Hermitian, the continued total phase is
\(\operatorname{Re}(\alpha e^{ikd\cdot x}+\Psi)+H_g\) off the sites,
by the same outgoing and incoming coefficient comparison. At each
nonzero monopole \(v\) tends to a signed infinity. Every generating
obstacle must contain the sites in its interior, since its own phase
agrees on its connected exterior with the sites removed and is bounded
up to its wall. The case \(\Psi=0\) gives the entire phase.

Compute the set
\[
 \Gamma=\{x:\ v(x)=0,\quad \partial_d v(x)=0\}
\]
in the punctured plane. It is finite. At infinity the contributions
from \(H_g,\operatorname{Re}\Psi\) and their first derivatives decay
uniformly, while the incident sinusoid and its normalized longitudinal
derivative have squared moduli summing to one. Near a monopole the
field has a fixed nonzero sign. Thus \(\Gamma\) is compact in the
regular region. At any zero the first nonvanishing homogeneous Taylor
term of the real Helmholtz field is a harmonic homogeneous polynomial
of degree \(\ell\ge1\). Its restriction to the circle has \(2\ell\)
simple zeros. Dividing the polar expansion by \(r^\ell\) and applying
the analytic implicit function theorem gives \(\ell\) analytic nodal
arcs with distinct tangent lines, regular away from their possible
common crossing at the center. An accumulating sequence of simultaneous
zeros would therefore give a regular nodal subarc whose tangent
everywhere equals the direction \(d\): use the identity theorem for
\(\partial_d v\) on the associated analytic arc. This subarc is a
straight line segment. Analytic continuation along its line reaches
either a monopole, where \(v\) diverges, or infinity, where the
incident sinusoid oscillates with nonzero amplitude. Both rule out
identical vanishing.

Every possible connected wall has at least two distinct marks of
\(\Gamma\) at its extrema transverse to \(d\). At a given mark only
one local nodal branch can have tangent \(d\). If two closed smooth
wall curves follow that branch, they agree along their whole lengths:
the local analytic arc with their continuing tangent is unique at
regular points and at every crossing. Formally, the set of local
agreement is open on either curve and closed there by this same
branch uniqueness and continuity of the tangent lines. The mark
can therefore serve as a transverse extremum for at most one distinct
closed wall curve in the entire physical catalogue. There are at most
\(\lfloor|\Gamma|/2\rfloor\) possible wall components and at most
\(2^{\lfloor|\Gamma|/2\rfloor}-1\) nonempty configurations. One can
trace the branches with tangent \(d\) from the marks, retain closed
embedded curves and test the admissible selections against the
original full column. If \(|\Gamma|\le3\), existence of a nonempty
generator already forces a single possible wall and one filled solid.

This last test permits interior poles and critical crossings of the
scalar zero set. Equation (1) concerns an entire scalar phase; a
logarithmic pole inside the solid invalidates the interior-eigenfunction
step in the width estimate. A general measured column need not admit
either scalar continuation used here.

## Support points in all dimensions

Let \(v\) have the same entire-phase or real-monopole representation in
\(n\ge2\). A real monopole diverges at its site with a definite sign
also in \(n\ge3\), by the Laplace leading term of the fundamental
solution. All the physical walls lie in the nonsingular region of \(v\)
and in its zero set. A point of the latter is called regular if
\(\nabla v\ne0\); a regular point has two choices of unit normal.
For almost every unit \(e\ne\pm d\), the set \(T_e\) of regular
points with unit normal \(e\) or \(-e\) is finite, and **every**
connected \(C^2\) wall of any generator attains both extrema of
\(e\cdot x\) in \(T_e\). At most \(\lfloor|T_e|/2\rfloor\)
different connected walls can therefore occur. In particular
\(|T_e|\le3\) certifies a unique physical generator for such \(e\).
The directions to avoid are described by the measured real field.

Fix a compact normal aperture separated from \(\pm d\). At large
distances, a zero of \(v\) makes its incident cosine small. Its
gradient is then a nonzero vector of almost full incident amplitude
pointing uniformly close to one of \(\pm d\), since the scattered
correction and its first derivatives decay. The diverging monopoles
give zero-free neighborhoods of their sites. Thus all regular zero
points with a normal in the aperture or its negative, and all
critical zeros, are in the interior of one compact spatial region
bounded by spheres and separated from the poles. Enlarge the aperture
slightly when taking limits of normals.

On this compact spatial region take the graph \(Y\) of the two unit
normal choices at all regular zeros in its interior. It is subanalytic
and has dimension at most \(n-1\), because \(v\) is real analytic
across the compact region. Its frontier \(\overline Y\setminus Y\)
has dimension at most \(n-2\). Discard directions in the projection of
that frontier and all directions with a positive-dimensional fiber of
\(\overline Y\) under the normal projection. The latter exceptional set
also has dimension at most \(n-2\), by subanalytic stratification and
the fiber dimension bound. A remaining fiber is compact and
zero-dimensional, hence finite. These tests specify the exceptional
set in each aperture; countably many such apertures cover the
nonparallel directions. [Subanalytic stratification and dimension](https://pmihes.centre-mersenne.org/articles/10.1007/BF02699126/)

On an open patch of any possible \(C^2\) wall, \(\nabla v\) cannot
vanish identically. That would give zero Cauchy data for \(v\), hence
local vanishing by extension by zero and unique continuation. Every
point of a physical wall is therefore approached by regular nodal points
on it, whose unoriented normal lines tend to the wall normal line. A
critical extremum with normal \(e\) or \(-e\) would put this normal in
the excluded frontier projection. Both extrema are thus regular and
give two distinct members of \(T_e\).

For the count it remains to propagate wall agreement through possible
critical points. In fact any two \(C^1\) local hypersurfaces on which
the same real analytic Helmholtz solution vanishes and which have a
common tangent at one point \(p\) coincide near \(p\). To verify this,
write their graphs over the tangent plane with \(p=0\),
\(x_n=f_i(y)\), \(\nabla f_i(0)=0\). If they separate arbitrarily
near zero, after relabeling take \(y_j\to0\) with
\(h_j=f_2(y_j)-f_1(y_j)>0\), and put \(p_j=(y_j,f_1(y_j))\).
Let \(L\) be the finite vanishing order of \(v\) at \(p\), and set
\[
 M_j=\max_{|\gamma|\le L}
          h_j^{|\gamma|}\,|\partial^\gamma v(p_j)|.
\]
Since some derivative of order \(L\) at \(p\) is nonzero,
\(M_j\ge c h_j^L\). The degree-\(L\) Taylor polynomials of
\(v(p_j+h_j x)/M_j\) have bounded coefficients with one normalized
derivative of absolute value one. On each fixed compact set their
remainders are \(O(h_j^{L+1}/M_j)=O(h_j)\). Passing to a subsequence
therefore gives a nonzero polynomial limit. It is harmonic by the
rescaled equation. On these scales both graph slopes converge to zero
and their heights converge to the parallel planes \(x_n=0,1\); the
polynomial vanishes on both. It must be odd about each plane, by
harmonic Cauchy uniqueness applied to its even part. Their reflections
compose to a nonzero translation, so the polynomial is periodic in
\(x_n\) and independent of \(x_n\). Its value on the first plane now
forces it to vanish identically, a contradiction. This local proof uses
the continuation of the *single measured scalar field* to both sides
of each wall.

Two compact connected smooth walls through a common regular mark have
the same tangent there and coincide locally. Local agreement is closed
along either wall because a limit point again has a common tangent by
continuity, and the preceding argument restores local agreement. They
are the same entire wall. This proves the asserted count, including
when parts of a proposed wall are screened from the unbounded joint
exterior of a pair of candidates. The test uses only a scalar
continuation that is physically known on every candidate wall.
