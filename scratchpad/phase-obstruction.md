# One prescribed plane wave: every discrepancy must carry a phase winding

Fix the original \(k,d\), either boundary condition, and any two distinct
admissible obstacles with equal data. Let \(\Omega\) be **any** nonempty
bounded comparison component in \(E_2\) as in
[the comparison proof](angular-obstruction.md), and use the total field
\(u=u_2\) there. Put \(Z=\{u=0\}\), \(P=u/|u|\) off \(Z\). Then:

1. In **each connected component** \(C\) of \(\Omega\setminus Z\), there
   is a closed curve on which \(P\) has nonzero winding number. In
   particular there is no globally single-valued real phase on \(C\).
2. The finite positive measure
   \[
       d\mu=\frac{|\Im(\bar u\nabla u)|^2}{|u|^2}\,dx
       \quad(u\ne0),\qquad d\mu=0\quad(u=0)
   \]
   on each such \(C\) pushes forward under \(P\) to **uniform** measure
   on the circle, with total mass \(\mu(C)>0\). It is the phase *energy*,
   not the volume distribution of phases, that is uniform.

No differentiability of the seam, frequency change, extra incidence,
size condition or simple connectivity is assumed. The conclusions use
the specified plane wave at infinity as well as interior conservation.

## A global current test with no division problem at the nodes

Write \(J=\Im(\bar u\nabla u)\). Since the Helmholtz potential is real,
\({\rm div}\,J=0\), and \(J\cdot\nu=0\) on the boundary pieces, for
Dirichlet as well as Neumann. We use
\[
                             \int_\Omega J\cdot\nabla\psi=0 . \tag{1}
\]
In particular this holds for bounded real locally \(C^1\) tests with
bounded gradient in \(\Omega\), without requiring a unique trace of the
test across a seam. One direct justification is to localize first
away from \(\partial D_2\) with the exterior normal-distance cutoff of
`angular-obstruction.md`. The error is bounded by a constant times
\(\|\psi\|_\infty\sup_{0<t<2\epsilon}|J\cdot\nabla t|\to0\), as the
collar volume is \(O(\epsilon)\). Here \(u,\nabla u\) are bounded up to
the original smooth boundary, and either \(u=0\) or \(\partial_\nu u=0\)
there. Away from that collar the boundary is locally a smooth exposed
\(\partial D_1\) patch, and the same zero-flux property holds; the
bounded-gradient test extends Lipschitz on smaller local half-charts
or one may use a second such local cutoff. Dominated convergence gives
(1). This uses no spectral assertion for a rough Neumann Laplacian.

On \(C\), locally \(P=e^{i\chi}\), and \(\nabla\chi=J/|u|^2\).
Take a smooth cutoff \(\eta_\epsilon(|u|)\) zero below \(\epsilon\),
one above \(2\epsilon\), with derivative bounded by \(c/\epsilon\).
If a real global lift \(\chi\) exists on \(C\), use
\(\psi=\eta_\epsilon\arctan\chi\) on \(C\), zero elsewhere.
It has bounded gradient for fixed \(\epsilon\), since
\(|\nabla\chi|\le|\nabla u|/|u|\); cutting off also separates it from
any other component internally. In (1) the term differentiating the
cutoff is bounded by
\[
   {\rm const.}\int_{C\cap\{\epsilon<|u|<2\epsilon\}}|\nabla u|^2
        \longrightarrow 0 .
\]
The other term converges to \(\int_C (1+\chi^2)^{-1}d\mu\), since
\(d\mu\le|\nabla u|^2dx\). Thus \(J=0\) on \(C\). Without assuming a
lift, for every real smooth **periodic** \(f\) use instead
\(\eta_\epsilon f(\arg u)\) on \(C\). The same estimate gives
\(\int_C f'(\arg u)\,d\mu=0\). The derivatives of smooth periodic
functions include the real and imaginary parts of every nonconstant
Fourier character. Uniqueness of Fourier coefficients for finite
measures gives \(P_*(\mu|_C)=\mu(C)\,d\theta/(2\pi)\).

It remains essential to check \(J\) does not vanish identically on any
such open \(C\). If it did, the phase would be constant on a small ball
of nonzeros. Some \(\Im(e^{-i\beta}u)\) would then vanish in that ball,
hence on the **connected exterior** by unique continuation. This is
impossible at infinity: \(\sin(kx\cdot d-\beta)\) does not decay whereas
the scattered part does. Thus \(\mu(C)>0\) and there is no lift. The
covering-space criterion for a map from a connected open set to \(S^1\)
now gives a loop of nonzero winding (it can be chosen piecewise smooth).

**Multiple measurements.** The same flux tests apply to any complex
linear combination of the measured total fields. For directions distinct
even modulo sign, every nonzero combination has genuinely independent
real and imaginary parts, by averaging its incident frequencies at
infinity. For \(m\ge2\) the resulting complex \(m\)-field vector on a
discrepancy must therefore meet **every complex linear hyperplane through
zero** if that discrepancy is simply connected: otherwise the nonvanishing
combination has a phase lift. Without simple connectivity this last
argument only forces winding, not a zero.

## A data-driven hard enclosure, with no gradient bound

Several consequences use exactly the data type of Problem 1:

- If the reference exterior phase already lifts on each component of
  \(E_D\setminus Z\), no matching obstacle can protrude beyond \(D\).
  Restricting a lift to a smaller connected set still gives a lift.
  Nonvanishing by itself suffices if the reference exterior is simply
  connected, but is not needed in the statement with lifts.
- For a reference ball \(B_a\), suppose its scattered field \(s\)
  satisfies \(|s|<1\) everywhere outside the ball. Then **every**
  matching hard competitor lies in \(B_a\): on the ball's exterior
  the total field has the explicit lift
  \[
       kx\cdot d+\arg\!\left(1+e^{-ikx\cdot d}s(x)\right),
  \]
  because the argument is taken in the open right half-plane. For
  an arbitrary reference, an estimate \(|s|<1\) outside a trial radius
  \(R\) is not enough: protrusion past \(R\) does not guarantee that a
  whole comparison component stays outside \(R\).
- For hard-ball data, if \(|s|<1\) continues even to \(|x|>\eta a\)
  and a rival contains \(B_{\eta a}\), its connected exterior avoids
  the center. There the continued ball field agrees with the rival
  field by continuation from infinity. Both possible directions of
  discrepancy therefore have lifts; the rival must equal the ball.
  The condition \(\Re u>0\) on the whole gap from the older
  [zero-mean argument](hard-ball.md) is unnecessary. The incident phase
  \(kx\cdot d\) need not lie in any short slab.

## Certified example and failure controls

The later [equatorial disk argument](hard-sphere-equator.md) uses a different
test inside the ball, removing the core hypothesis throughout \(0<ka\le1\).

For a 3D hard ball with **\(ka=1\)**, `hard_ball_phase.py` proves with
rational interval arithmetic that \(|s|<1\) for **all** \(|x|\ge0.97a\).
Thus every matching hard obstacle is inside the true ball; if it contains
the concentric radius-\(0.97a\) core it equals the ball. This is a one-wave
result against arbitrary rivals, not just a comparison of spheres.
In the hard sphere series, bound each \(|P_\ell|\) by one and use radial
monotonicity of \(|h_\ell|\) to test at the innermost radius. With
\(z=ka=1,\eta=0.97\), the sum through degree 12 is at most 0.996420318.
The summand for \(\ell\ge13\) is at most
\((\ell+1)/(\ell!\,\eta^{\ell+1})\), by the Hankel ratio and Poisson
bounds in [the ball calculation](hard-ball.md). Successive ratios of
this majorant decrease, giving a tail below \(3.74\cdot10^{-9}\).
The low degrees use rational bounds for sine and cosine from two
consecutive alternating Taylor sums, interval propagation of the
spherical recurrences, and upper square roots rounded *outward* by
integer square root. At \(\eta=0.96\) the test is inconclusive.

`phase_current.py` checks two different pitfalls. On the square
\((0,\pi)^2\), \(u=\cos x+2i\cos y\) is an exact Neumann eigenfield
and winds once round its center. Its **unweighted** second phase moment
approaches about \(-0.410\); the weighted one approaches zero. Cutting
the square at \(x=\pi/2\) retains the PDE but not zero normal current;
the weighted first moment is then about \(0.637\), not zero. Finally the
exact 3D Helmholtz field
\(e^{iz}-2e^{i(r-2)}/r\) is a plane wave plus an outgoing monopole.
At the meridian point \((\rho,z)=(2,0)\) its first derivatives are
\(\partial_\rho u=1/2-i,\ \partial_z u=i\), of real rank two. It has
a vortex ring with winding one on a small meridional loop. This is not
claimed to satisfy an obstacle boundary condition.

**Worked:** positive phase-energy conservation yields both a topological
obstruction and infinitely many exact moment tests on any discrepancy.
The cutoff proof tolerates arbitrary zeros and rough seams. **What
failed:** plane wave plus radiation does not itself imply zero winding,
and winding in a computed exterior does not imply a closed false wall.
Neither this test nor the certified core example rules out every inward
rival.
