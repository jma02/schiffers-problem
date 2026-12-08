# The one-plane cost of uniformly filling a planar annulus can be arbitrarily large

The strict planar return test uses the integral \(E\) of the speed squared of the
far-field column divided by its positive work rate. Does the spatially uniform
filling itself put an upper bound on that integral? Consider sound-soft disks
of scaled radii \(a\) and \(b=2a\) at \(k=1\), with the same incident traveling
plane. Add the constant potential \(t\) throughout their annulus and let
\(t\) increase from zero to infinity. For integer \(a\ge1\),
\[
                   E\ \ge\ \frac{L^2}{A}\ \ge\ \frac{3a^2}{16a+4},
\]
where \(L\) is the angular-column path length and \(A\) is its integrated
work. Already at \(a=40\), this exceeds \(7.45>2\pi\). The hard disks
are distinguishable at the prescribed incidence. Thus a universal upper
bound of one turn on this particular cost is impossible. A proof excluding
all matches would need to use the additional information that the measured
hard endpoint columns actually coincide. [The strict planar test](329-uniform-planar.md)

## Lifting the radial phases

In the angular basis \(e^{im\theta}\) with probability measure the fixed
plane atom has squared coefficient one for each \(m\in\mathbb Z\).
The scattering eigenvalues stay on the unit circle. Their clockwise angular
speeds \(b_m(t)\) are nonnegative by the positive volume derivative.
Thus \(A=\int\sum_m b_m(t)\,dt\) and \(L=\int(\sum_m b_m(t)^2)^{1/2}dt\).
Write \(D_m=\int b_m(t)\,dt\). Tonelli and the triangle inequality for a
finite vector, followed by a limit, give
\[
              A=\sum_m D_m,\qquad L^2\ge\sum_m D_m^2 .
\]
Cauchy–Schwarz with the work rate gives \(L^2\le AE\).

For the hard disk of radius \(r\), the scattering eigenvalue is
\(-\overline{H_m^{(1)}(r)}/H_m^{(1)}(r)\); the Wronskian gives its clockwise
speed \(s_m(r)=4/(\pi r |H_m^{(1)}(r)|^2)\). For the uniform annulus
barrier the **lifted** change of each phase is
\[
                             D_m=\int_a^b s_m(r)\,dr .
\]
To see this without choosing an argument modulo \(2\pi\), vary the outer
radius \(R\in[a,b]\) of the potential and its strength \(t\in[0,\infty]\).
The sides \(R=a\) and \(t=0\) of this rectangle both give the original disk.
At \(t=\infty\) the column for this angular channel converges to the hard
disk of radius \(R\), uniformly in \(R\) even as the annulus shrinks.
Indeed the real reduced radial solution \(y=\sqrt r\,u\), with
\(y(a)=0, y'(a)=1\), solves
\[
               y''=[t-1+(m^2-1/4)/r^2]y.
\]
For \(\mu^2=t-1-1/(4a^2)>0\), comparison with
\(\sinh(\mu(r-a))/\mu\) gives \(y'/y\ge\mu\coth(\mu(r-a))\).
This follows by differentiating their Wronskian, which starts at zero.
The outer logarithmic derivative of \(u\) is consequently at least
\(\mu-1/(2a)\). Matching to the incoming and outgoing Hankel waves
converges uniformly to the Dirichlet value, since \(|H_m^{(1)}|\) has
a positive minimum on the compact interval. The continuous unit scalar
on the compactified rectangle has a continuous argument, giving equality
of the two lifted changes. [Scattering generator and disk convention](327-nested-column.md)

The same lower bound holds for a monotone, piecewise smooth radial schedule
with bounded nonnegative potentials at finite times that increase to infinity
almost everywhere in the annulus. Indeed each angular phase has a single
clockwise lift, based at zero potential, on the convex set of bounded radial
potentials. The lift is monotone under pointwise ordering by the positive
volume derivative. A constant potential equal to the essential supremum at
that time bounds it above by the uniform hard limit. For each fixed \(M\),
the truncated potential \(\min(q_t,M)\) bounds it below and converges to
the constant \(M\) in \(L^1(a,b)\). The radial ODE depends continuously
on this coefficient in \(L^1\), uniformly also along straight-line paths
from zero, so the truncated lifts converge to that constant-potential lift.
Taking \(M\to\infty\) proves the same total change \(D_m\) on each channel.

## An explicit lower bound

Put \(M_m(r)=|H_m^{(1)}(r)|\). Nicholson's integral after substituting
\(u=2r\sinh s\) becomes
\[
 rM_m(r)^2=\frac4{\pi^2}\int_0^\infty K_0(u)
 \frac{\cosh(2m\operatorname{arsinh}(u/(2r)))}{\sqrt{1+u^2/(4r^2)}}\,du.
\]
For \(0\le x<1\), the integral of \(K_0(u)\cosh(xu)\) is
\(\pi/(2\sqrt{1-x^2})\). Insert the integral representation
\(K_0(u)=\int_0^\infty e^{-u\cosh v}dv\), integrate in \(u\) first and
substitute \(z=\sinh v\). In particular \(s_m(r)\ge2\sqrt{1-(m/r)^2}\)
when \(|m|<r\). Every \(|m|\le a/2\) therefore gives
\(D_m\ge\sqrt3 a\), with at least \(a\) such integers.
[Nicholson's integral, 10.9.30](https://dlmf.nist.gov/10.9.E30) ·
[Modified Bessel integral, 10.32.9](https://dlmf.nist.gov/10.32.E9)

For \(|m|\ge1\), \(\cosh(2m s)\ge\cosh s\) in the same formula so
\(s_m(r)\le2\). For \(m=0\), the bound
\((1+w)^{-1/2}\ge1-w/2\) and the second derivative at \(x=0\) of the
preceding integral give \(s_0(r)\le2/(1-1/(8r^2))<3\) for \(r\ge1\).
Nicholson's formula also gives \(M_{m-1}(r)\le M_m(r)\) for \(m\ge1\).
The Hankel recurrence now implies
\(M_{m+1}\ge(2m/r-1)M_m\ge3M_m\) for \(m\ge4a\), since \(r\le2a\).
Beyond orders \(\pm4a\) the two tails of the speed sum cost at most
\(4\sum_{j\ge1}9^{-j}=1/2\). It follows that
\(\sum_m D_m\le (16a+4)a\), while \(\sum_m D_m^2\ge3a^3\).
This proves the claimed bound. Also \(0<D_m\to0\) as \(|m|\to\infty\),
so some nonzero plane coefficient undergoes a strictly positive change
less than \(2\pi\). Its endpoints differ. Distinguishability here follows
from this same calculation.

For fixed thickness \(h=b-a>0\) there is a sharper large-radius limit for
the lower bound:
\[
              \frac{\sum_m D_m^2}{\sum_m D_m}\longrightarrow
                    \frac{16h}{3\pi}\qquad(a\to\infty).
\]
For \(|m|/r\to x<1\), dominated convergence in Nicholson's formula gives
\(s_m(r)\to2\sqrt{1-x^2}\). For \(x\ge1\), Fatou's lemma makes the
modulus integral infinite in the limit and the speed tends to zero.
Restricting the integral to \(u\in[1,2]\) gives
\(s_m(r)\le C\exp(-c|m|/r)\) for \(r\ge1\). This supplies an integrable
majorant for the rescaled Riemann sums. Their two limiting integrals,
over \(-1<x<1\), are \(\pi\) and \(16/3\) after dividing by \(h\)
and \(h^2\), respectively. In particular, even at fixed thickness
\(h=3\pi/2\) the lower bound tends to eight, while the degree-zero
endpoint difference tends to two.
