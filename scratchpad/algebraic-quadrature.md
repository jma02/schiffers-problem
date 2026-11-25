# One traveling wave gives two independent radiation signatures at an algebraic wall patch

Let \(n\ge2\), \(k>0\), and let \(K\) be a bounded admissible sound-soft
obstacle. Use a prescribed \(e^{ikd\cdot x}\), and write \(A(\omega)\)
for its complex scattered far field. Suppose a nonflat relatively open
wall patch lies on a real algebraic hypersurface. Then
\[
 A(\omega)\quad\text{and}\quad\overline{A(-\omega)}
 \qquad\text{are linearly independent over }\mathbb C.
\]
The same holds for a relatively open planar patch whose normal is not
parallel to \(d\). The wavenumber may belong to the interior Dirichlet
spectrum, with any multiplicity. The conclusion concerns the data from
each individual incidence.

The strict lower spectral count for every nested rival therefore takes
its rank-two form whenever the walls have positive clearance or their
common boundary has empty relative interior on the outer wall.
[Nested index and precise hypotheses](nested-spectral-index.md)

## The entire field forced by a deficient radiation signature

Let \(\gamma_{n,k}\) be the far-field coefficient of the fundamental
solution \(\Phi_k\) for \(L=-\Delta-k^2\), and \(B=A/\gamma_{n,k}\).
The column is nonzero by Rellich. If \(A\) and its antipodal conjugate
were dependent, the anti-linear involution \(B^\#(\omega)=
\overline{B(-\omega)}\) would give \(B^\#=\beta B\) for a unit
\(\beta\). Choose \(|c|=1\) with \(c+\bar c\beta=0\).
For the physical total field \(U\), extended by zero inside \(K\),
put \(S=L U^0\). Then the Fourier restriction of \(\Re(cS)\) to
\(kS^{n-1}\) vanishes. Its outgoing potential vanishes throughout
the physical exterior. Thus on that exterior
\[
 \Re(cU(x))=\cos(kd\cdot x+\arg c)+H(x),\qquad
 H=-\Im\Phi_k *\Im(cS).
\]
Indeed \(U^0=e^{ikd\cdot x}+\Phi_k*S\), and the term from the real
part of \(cS\) vanishes there. The imaginary part of the outgoing
fundamental solution is a real constant times the spherical integral
of \(e^{ik\omega\cdot x}\). Consequently
\[
 H(z)=\int_{S^{n-1}} h(\omega)e^{ik\omega\cdot z}\,d\omega
\]
for a smooth angular density \(h\), the Fourier restriction of a
compactly supported real distribution times a real constant. This
entire quadrature vanishes on the wall by continuity. The same identity
follows by matching regular and outgoing radial coefficients on any
enclosing sphere. [Source and spherical representation](../Schiffer_Ansh/scratchpad/one-column-probe-index.md)

## Algebraic zeros of a sinusoid with a smooth Herglotz correction

In coordinates \(d=e_n\) write \(W(z)=\cos(kz_n+\phi)+H(z)\).
Assume that \(W\) vanishes on a regular algebraic hypersurface patch.
It suffices to work on an open smooth analytic graph piece of the
patch. Such pieces are dense in an algebraic hypersurface after
passing to its square-free irreducible factors and discarding their
singular loci and pairwise intersections. A nonflat \(C^2\) patch
has a point of nonzero curvature on one of these pieces, since
curvature is continuous.

If \(d\) is tangent throughout a smaller open piece, the constant
vector field \(d\) is tangent and its integral line through each
point lies locally on the wall. Analytic continuation of \(W\) along
that line gives zero for all real line parameters. The Herglotz
correction tends to zero at infinity by stationary phase, while the
sinusoid takes values of modulus one arbitrarily far along the line.
Thus there is a graph \(z_n=f(y)\) over \(y\in d^\perp\) at a
transverse point. If its height is locally constant then this piece
is a plane perpendicular to \(d\). For a nonflat patch choose the
transverse graph in a region of nonzero curvature, and for an oblique
plane take any transverse graph. In either case \(f\) is nonconstant,
so some real transverse line \(y=y_0+re\), \(|e|=1\), gives a
nonconstant real analytic height near \(r=0\). The defining polynomial
can be chosen nonsingular with nonvanishing \(z_n\) derivative there.
Its restriction to this two-plane is therefore a nonzero polynomial.

The germ of \((r,f(y_0+re))\) lies on a nonvertical irreducible
complex plane curve \(p(r,t)=0\), with nonconstant height \(t\).
The entire function \(W(y_0+re+td)\) vanishes on that curve:
use the identity theorem on the connected regular part, or on its
normalization. The projection to \(r\) is nonconstant. At all sufficiently
large positive real \(r\), take any branch \(t(r)\) above \(r\).
It is continuous and has a convergent Laurent–Puiseux expansion at
infinity. This follows by the local parameter theorem on the normalized
projective curve over a pole of \(r\). No nonconstant real branch
extending from the physical wall to infinity is required.

Write \(t=a+ib\). The bound
\[
 |H(y_0+re+td)|\le C
     e^{k|b|}(1+|b|)^{-(n-1)/2}
\]
holds uniformly in the real \(y_0,r,a\). It follows by estimating the
absolute spherical integral near and away from its maximum direction.
For example the ratio to \(e^{k|b|}\) is bounded by a Gaussian
surface integral in the distance from that pole. Since
\(|\cos(k(a+ib)+\phi)|\ge\sinh(k|b|)\), the zero equation bounds
\(|b|\) by a constant.

When \(|b|\) is bounded, use stationary phase on the sphere with
the real spatial vector \(y_0+re+ad\), of length at least
\(r-|y_0|\). The amplitude \(h(\omega)e^{-kb\omega\cdot d}\)
has uniformly bounded angular derivatives of every order. Uniform
rotation of the stationary phase computation gives \(H=o(1)\),
regardless of \(a\). Thus \(t(r)\) approaches the discrete real
zero set of the sinusoid. Since the zeros have constant spacing,
continuity for all sufficiently large real \(r\) forces \(t(r)\)
to approach one fixed zero \(t_0\).

If \(t(r)\) is not constant, its convergent Puiseux expansion gives
\(t(r)=t_0+c_0 r^{-\alpha}+o(r^{-\alpha})\) for a rational
\(\alpha>0\) and \(c_0\ne0\). Simplicity of the sinusoidal zero
gives a nonzero constant limit for
\(r^\alpha\cos(kt(r)+\phi)\). Apply stationary phase again, now with
fixed phase \(ke\cdot\omega\) and large parameter \(r\). Its only
critical points are \(e,-e\), with phase values \(k,-k\). The
amplitude \(h(\omega)e^{ik(y_0+t(r)d)\cdot\omega}\) has a
convergent expansion in \(r^{-1/M}\) in every fixed \(C^j\) norm,
for a common Puiseux denominator \(M\). Through any prescribed order
the stationary phase expansion of \(H\) therefore consists only of
terms
\[
 r^{-\nu}(c_{\nu,+}e^{ikr}+c_{\nu,-}e^{-ikr}).
\]
The exponents below a fixed cutoff are finite and the remainder can
be taken \(o(r^{-\alpha})\). If there is a nonzero coefficient at
some smallest \(\nu<\alpha\), multiplying the zero equation by
\(r^\nu\) gives a nonzero trigonometric polynomial tending to zero,
contrary to its positive mean square. At exponent \(\alpha\) the
same argument applies after adding the nonzero constant contributed
by the sinusoid. Thus \(t(r)=t_0\) identically. This implies
\(p(r,t_0)\equiv0\), and irreducibility gives \(p\) proportional to
\(t-t_0\), contrary to the nonconstant germ at the real patch.

The argument excludes every nonflat algebraic patch even on an
otherwise nonalgebraic obstacle. A perpendicular planar patch is
compatible with the analytic lemma precisely when its height is a
sinusoidal zero and the Herglotz correction vanishes on that plane.
The lemma concerns a *single globally extendible real quadrature*.
A hypothetical equal-data pair with both radiation signatures independent
still requires a separate test on its discrepancy.

## Any finite set of angular atoms

In fact consider an entire function
\[
 W(z)=\sum_{\omega\in\mathcal A} a_\omega e^{ik\omega\cdot z}
          +\int_{S^{n-1}}h(\omega)e^{ik\omega\cdot z}\,d\omega ,
\]
where \(\mathcal A\) is a nonempty finite subset of the real sphere,
the atomic coefficients do not vanish, and \(h\) is smooth. Suppose
\(W\) is real on real space, so the two atoms on a represented axis
are present with conjugate coefficients. Then \(W\) cannot vanish
on any nonflat real algebraic wall patch. The real hypothesis suffices
for scattering applications. For a complex field one may take any
real quadrature retaining an atom.

Choose any represented axis \(d\). On a piece everywhere tangent to
\(d\), continue along a real \(d\)-line as above. Squared-mean
orthogonality distinguishes the frequency \(k\) of the \(d\) atom
from all the others; the Herglotz term decays. Otherwise choose a
transverse graph with nonzero curvature. In the slice construction
choose \(e\in d^\perp\) so the height germ is nonaffine and the
following two generic conditions hold for
\(u_\omega=\omega\cdot e,\ b_\omega=\omega\cdot d\).

1. Distinct atoms having equal \(b_\omega\) have distinct \(u_\omega\).
2. For three distinct atoms with not all \(b_\omega\) equal, their
   projected points \((b_\omega,u_\omega)\) are not collinear.

For the first condition avoid finitely many transverse hyperplanes.
For the second, a vanishing determinant imposes orthogonality of \(e\)
to a linear combination of \(\omega_2-\omega_1,\omega_3-\omega_1\)
with coefficients \(b_3-b_1,-(b_2-b_1)\). This vector lies in
\(d^\perp\) and is nonzero: three distinct sphere points cannot
be collinear. A nonzero second directional derivative of the graph
is an open nonempty condition on \(e\) at a point of nonzero
curvature. In dimension two these conditions hold for either choice
of the tangent unit vector to \(d^\perp\).

As before take one Laurent–Puiseux branch \(t(r)=a(r)+i b(r)\) on
the irreducible complex slice through this germ. Along that branch
\(|b(r)|\) is bounded. If it grew along a sequence, one of the
atoms at \(d,-d\) would dominate exponentially all the other atoms,
and dominate the bounded-density integral by the spherical Laplace
estimate. Put \(x(r)=y_0+re+a(r)d\) and \(\rho(r)=|x(r)|\);
\(\rho(r)\) tends to infinity. Use a single integer \(M\) such that
in \(s=r^{1/M}\) the real functions \(a,b,\rho\) and \(x/\rho\)
have convergent Laurent series at infinity in integer powers of \(s\).
Increase \(M\) if needed to accommodate the half powers from stationary
phase. For any unbounded real phase in the following computation
its positive powers in \(s\) constitute a real polynomial with no
constant term, called its polynomial part. For a bounded phase take
its polynomial part to be zero.

For an atom the polynomial part \(P_\omega\) is that of
\(k\omega\cdot x(r)\). The atom is \(e^{iP_\omega(s)}\) times
a nonvanishing factor analytic at \(1/s=0\), since \(b\) is bounded.
The Herglotz integral has just two polynomial parts \(P_+,P_-\),
those of \(\pm k\rho(r)\). To verify this expand by stationary phase
in \(\rho\) with real direction \(x/\rho\) and smooth amplitude
\(h(\omega)e^{-kb\,\omega\cdot d}\). Its two critical points are
\(\pm x/\rho\). The expansion coefficients depend smoothly on
\(x/\rho,b\) as they approach their limits. Taylor expansion after
the Puiseux substitution gives expansions to every finite order in
\(1/s\) for the two prefactors, each tending to zero because of
\(\rho^{-(n-1)/2}\). Uniform remainders follow by using rotated
stationary-phase coordinates near the limiting direction.

In the resulting zero identity the summed prefactor of each distinct
polynomial part has all its asymptotic coefficients zero. Indeed at
the first surviving order one would have
\(\sum_P c_P e^{iP(s)}=o(1)\), with some \(c_P\ne0\).
Its mean square tends to \(\sum_P |c_P|^2\). For two distinct
polynomial parts the difference is a nonconstant real polynomial,
whose exponential has mean zero on \([S,2S]\) as \(S\to\infty\)
by integration by parts off its finitely many critical points.

At most two atoms can have the same polynomial part. Such atoms
have bounded phase differences, so
\((u_i-u_j)r+(b_i-b_j)a(r)\) is bounded. Equal \(b_i,b_j\) would
contradict condition 1. With unequal \(b_i,b_j\), necessarily
\(a(r)/r\) tends to a finite real slope fixed by this pair. Three
members of the class would then contradict condition 2.
If a class has one atom, its leading prefactor is nonzero and
the two possible Herglotz prefactors tend to zero, a contradiction.
If a class has two atoms, it cannot contain either \(P_+\) or \(P_-\).
Indeed equality to that polynomial would force
\(\omega\cdot x/\rho\to\pm1\) for each atom in the class, impossible
for two different unit vectors and the same limiting direction.
The two analytic atomic prefactors must therefore cancel identically
near infinity, since their sum has every coefficient zero. The ratio
of the two exponentials is constant, which makes
\((u_i-u_j)r+(b_i-b_j)t(r)\) constant by continuity. This gives an
affine \(t(r)\). As in the one-wave proof, the irreducible curve then
is a line, contradicting the choice of the nonaffine germ.

Consequently **the far columns of such an obstacle at any finite set
of distinct prescribed directions are complex-linearly independent.**
If a linear combination had zero column, its outgoing scattered wave
would vanish by Rellich. Its nonzero incident finite exponential sum
would vanish on the whole wall. A nonzero real quadrature retaining
an atom contradicts the lemma with \(h=0\).

Moreover for \(m\) distinct prescribed directions on \(m\) different
unoriented axes, the measured rank \(g\) in the nested index equals
\(2m\). For any nonzero complex coefficients the real incident
quadrature retains an atom because no antipode of a measured
direction was measured. A zero in the real radiation map would
extend this quadrature to the plane-wave sum plus a smooth Herglotz
correction, as in the source formula above. The lemma forbids that
extension on the algebraic patch. This gives the full \(2m\) strict
endpoint contribution for nested pairs even at inner resonances.

## A consequence for commuting scattering operators

Use the lossless plane-wave scattering matrix convention with free
value \(I\), and put \(F_K=S_K-I\). This differs from the physical
far-field operator by a fixed nonzero scalar in this convention.
\(F_K\) is compact and normal on \(L^2(S^{n-1})\), since \(S_K\)
is unitary. Its kernel is jointly smooth and acts on distributions.
For an obstacle \(K\) with a nonflat algebraic wall patch and any
nonzero finite sum \(\mu\) of point masses, its smooth response
\(p=F_K\mu\) has nonzero projections onto **infinitely many distinct
nonzero eigenspaces** of \(F_K\).

In fact \(p\perp\ker F_K^*\), since \(\langle F_K\mu,v\rangle\)
is the action on \(F_K^*v\), a smooth function also for \(v\in L^2\).
If there were only finitely many nonzero spectral components,
\(p=F_K g\) for \(g=\sum_{\lambda\ne0}\lambda^{-1}\Pi_\lambda p\)
with a finite sum. Its summands are smooth by the eigenfunction
equation. Then \(\mu-g\) has zero scattered wave and its entire
incident wave vanishes on the physical wall. Taking a real quadrature
retaining an atom contradicts the preceding lemma. In particular
\(p,F_K p,F_K^2p,\ldots\) are linearly independent, since a nonzero
polynomial cannot vanish on infinitely many different eigenvalues.

For a single incident point mass the assertion about infinitely many
eigenvalues holds for **every** admissible sound-soft \(K\), at
every \(k>0\). The additional input here is that a complex plane
wave plus a smooth Herglotz wave cannot vanish on a compact closed
real wall. Here is the short argument for this input. In coordinates
\(x=(y,t)\) along \(d\), write \(U=e^{ikt}+H\) and
\(U^\#(z)=\overline{U(\bar z)}\). Their common complex zero set
\(Z\) is closed analytic. Above each strip \(|\Im y|\le M\),
\(|\Im t|\) is bounded on \(Z\): when it is large one of the two
atoms grows like \(e^{k|\Im t|}\), whereas the corresponding Herglotz
term, divided by that factor, tends uniformly to zero by the spherical
Laplace estimate with the extra multiplier at most \(e^{kM}\).
Now \(\Im z\) is bounded. Both smooth Herglotz tails tend uniformly
to zero as \(|\Re z|\to\infty\) by stationary phase on the sphere,
but at least one of the atoms has modulus at least one. Thus \(Z\)
above the closed strip is bounded. Its projection to
\(\mathbb C^{n-1}\) is proper, and its image is a complex analytic
set by Remmert's proper mapping theorem. A compact \(C^2\) wall has
a transverse graph at a support point in direction \(d\). Its presence
in \(Z\) puts an open set of \(\mathbb R^{n-1}\) in the analytic
image, forcing the image to be all \(\mathbb C^{n-1}\) by the
identity theorem. This contradicts boundedness over real \(y\).
Therefore \(F_K\delta_d=F_K g\) with smooth \(g\) is impossible.

It follows that **any one prescribed plane distinguishes every pair
of distinct admissible sound-soft obstacles whose scattering matrices
commute at the measured frequency**. To prove it suppose
the matrices commute and the two measured columns agree. The smooth
kernels give commutation on distributions as well, by continuity
from smooth functions. The kernel of \(F_K-F_D\) contains \(\delta_d\)
and is invariant under \(F_K\), hence contains all of the independent
vectors just exhibited. For distinct physical obstacles it is finite
dimensional even on distributions. Indeed choose a bounded discrepancy
chamber. The total field of the obstacle physically defined there
restricts to a Dirichlet eigenfunction in that chamber for every
incident distribution in the difference kernel. A zero restriction
forces the whole exterior total field to vanish. The incident entire
Herglotz field is then outgoing outside a ball and hence vanishes,
and Fourier injectivity gives zero incident distribution. The chamber
eigenspace is finite dimensional. [Distributional incidence argument](../Schiffer_Ansh/scratchpad/reversed-column.md)

This includes frequencies at which every material component resonates.
Commutation involves the full two scattering operators and does not
follow from a single shared column. The finite-atom statement on
algebraic walls allows arbitrary linear combinations of plane waves,
including standing sums with opposite atoms; these can be transparent
on some nonalgebraic walls.
