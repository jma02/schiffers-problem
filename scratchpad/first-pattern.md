# A sound-soft first pattern bounds every competitor

There is a useful intermediate quantifier between the all-incidence theorem
and Problem 1. Fix \(k>0\) and any infinite sequence of distinct directions.
**For every individual sound-soft obstacle, some finite prefix identifies it
against the entire class**, with no a priori size bound on its competitors.
The prefix length can depend on the first pattern. This is *not* the
assertion that a preassigned prefix works for all obstacles.

## Farthest-point argument (all dimensions)

Take one realisation \(D\) of the first far field \(A\). Choose \(R\) large
enough that \(D\subset B_R\) and its first scattered field has
\(|u_D^s(x)|<1\) for \(|x|\ge R\). Such an \(R\) exists by the uniform
outgoing asymptotic and \(N\ge2\). If another realisation \(D'\) extends
outside \(\overline B_R\), choose a farthest point \(p\in\overline{D'}\).
The ray beyond \(p\) is in the common unbounded exterior, where the fields
agree. Taking the limit to \(p\) gives
\[
       0=u_{D'}(p)=e^{ik p\cdot d_1}+u_D^s(p),
\]
which is impossible since the first summand has modulus one. Thus a *single*
ball contains **every** realisation of \(A\). This argument only uses
nonvanishing of the reference total field in the outer region.

Now apply the [finite-wave ball bound](finite-waves.md) to all those
candidates. The rank \(r\) there is at least \(2q\ge m\) for any \(m\)
distinct directions, so \(\lambda_{m+1}(B_R)>k^2\) is sufficient.
The Dirichlet eigenvalues tend to infinity. Hence some finite \(m\)
works, for **any** choice of the remaining distinct directions. There is
no inference here that this upper bound on \(m\) is sharp or uniform in
\(A\). The farthest-point cancellation used here is Dirichlet-specific.
For a different Neumann enclosure, and a reason its spectral sequel fails,
see [tilted supporting planes](hard-support.md).

## An explicit certificate using only the first data (3D)

Use the far-field normalisation in the PDF. Write \(A_{\ell m}\) for the
coefficients of \(A\) in orthonormal spherical harmonics with the usual
area measure, and \(h_\ell=h^{(1)}_\ell\) for the outgoing spherical Hankel
function. Form the nonnegative, possibly infinite number
\[
 L_A(R)=k\sum_{\ell=0}^{\infty}\sqrt{\frac{2\ell+1}{4\pi}}\,
         \|A_{\ell,\cdot}\|_2\, |h_\ell(kR)|.
\]
**If \(L_A(R)\le1\), every realisation of \(A\) is contained in
\(\overline B_R\).** In particular, if also \(kR<4.493409\ldots\)
(the first positive zero of \(j_1\), not its rounded value), the one
measurement identifies the obstacle among *all* admissible sound-soft
competitors. There is no assumption that competitors have a known shape,
location or size.

To verify the certificate, outside any ball containing a given realisation,
the coefficient of \(h_\ell(kr)Y_{\ell m}\) in the outgoing field is
\(k i^{\ell+1}A_{\ell m}\), by the far-field asymptotic of \(h_\ell\).
For positive real \(z\), the finite sum-of-squares identity
([DLMF 10.49.17-18](https://dlmf.nist.gov/10.49.E18)) gives
\[
 |z h_\ell(z)|^2=\sum_{s=0}^{\ell}
   \frac{(\ell+s)!}{(\ell-s)!}\binom{2s}{s}(2z)^{-2s}.
\]
All coefficients are positive, so
\(|h_\ell(kr)|\le(R/r)|h_\ell(kR)|\) for \(r\ge R\).
Cauchy-Schwarz over \(m\) and the addition theorem
\(\sum_m|Y_{\ell m}(\omega)|^2=(2\ell+1)/(4\pi)\) then give
\[
       \sup_\omega |u^s(r\omega)| \le (R/r)L_A(R)
\]
whenever \(r\ge R\) and the sphere of radius \(r\) encloses the obstacle.
If a farthest point had radius \(b>R\), take \(r\downarrow b\) from above
in its direction. The bound is at most \(R/b<1\), contradicting Dirichlet.
This does not assume the expansion converges inside the candidate obstacle.

For every exact physical \(A\), a certificate radius exists: on a sphere
of radius \(R_0\) beyond a realisation, the scattered trace is smooth, so
the series of its degree-wise coefficient norms times
\(\sqrt{(2\ell+1)/(4\pi)}\) converges. That series is \(L_A(R_0)\);
\(L_A(R)\le R_0L_A(R_0)/R\) for \(R\ge R_0\). This is an exact-data
criterion, not a stable stopping rule for noisy harmonic coefficients.
A small **truncated** \(L_A\) without a bound on its tail is not a certificate.

## Example: the competitor need not be a ball

For data of a sound-soft ball of radius \(a\) centred at the origin, the
degree coefficients give
\[
 L_A(a)=\sum_{\ell\ge0}(2\ell+1)|j_\ell(ka)|\le e^{ka}.
\]
Indeed \(c_\ell=-j_\ell(ka)/h_\ell(ka)\) in the plane-wave expansion.
The Poisson integral for \(j_\ell\) bounds its modulus by
\((ka)^\ell/(2\ell+1)!!\): take absolute values inside the integral of
\(e^{ika t}(1-t^2)^\ell\) over \([-1,1]\). Multiplication by \(2\ell+1\)
and \((2\ell-1)!!\ge\ell!\) give the exponential majorant, with
\((-1)!!=1\). Therefore \(R=a e^{ka}\) is a certificate radius.
For instance at \(ka=1\) one has \(kR=e<\pi\); even the first Dirichlet
ball eigenvalue excludes every different competitor. This is more than
distinguishing two parametrised spheres: **no other sound-soft \(C^2\)
shape, anywhere, can have this particular one-wave pattern.**

Experiment 4 also evaluates \(L_A(4)\) at \(k=1\) for several reference
radii \(a\le4\), where \(4\) is below the single-wave cutoff. It bounds
the omitted degrees \(\ell>L\) by
\[
  \frac a4\,\frac{a^{L+1}}{(2L+1)!!}\,\frac1{1-a/(2L+3)}.
\]
This follows from the same Bessel bound and a geometric majorant for the
successive tail ratios. The low modes are evaluated in floating point;
the all-shape conclusion for \(ka=1\) above requires no numerics.
