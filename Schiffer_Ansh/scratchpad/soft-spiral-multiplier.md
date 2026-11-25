# One soft column for domains preserved by a contracting spiral

Replace the radial star-shapedness condition in the [measured volume certificate](soft-far-field-volume-certificate.md) by
\[
       (A x+c)\cdot\nu_D(x)\ge 0 \qquad(x\in\partial D)
\]
for a real matrix \(A\) and vector \(c\). With \(H=(A+A^\mathsf T)/2\), \(s=d^\mathsf THd\), assume \(B=2H-sI\) is positive definite. As before the certificate uses one complex incident plane wave and excludes all soft rivals. In particular any \(A=I+\Omega\) with \(\Omega^\mathsf T=-\Omega\) gives \(B=I\), irrespective of the rotation rate. Smooth solids preserved by a contracting spiral about a center \(b\) use \(c=-Ab\). This family includes connected true solids that are not star-shaped about any point.

## Experiment 1. An affine boundary pressure identity

Inside an enclosing ball let \(v=e^{-ikd\cdot x}\tilde U\) for the zero-extended Dirichlet field. Put \(X=Ax+c\), \(q=\operatorname{tr}A\), \(J=\Im(\bar U\nabla U)\) and
\[
 L=2\Re[(X\cdot\nabla\bar U)\nabla U]
       +X(k^2|U|^2-|\nabla U|^2)+(q-s)\Re(\bar U\nabla U)
       -2k(x\cdot Bd)J .
\]
Then the measurable quantity \(Q(A,c)=\int_{\partial B_T}L\cdot\nu\) satisfies
\[
 \int_{B_T}\nabla\bar v\cdot B\nabla v+
       \int_{\partial D} X\cdot\nu_D\,|\partial_{\nu_D}U|^2
       =Q(A,c).
\]
Indeed the divergence of the first three terms is \(\nabla\bar U\cdot B\nabla U+sk^2|U|^2\). The last term has divergence \(-2k(Bd)\cdot J\), since \(J\) is divergence-free. Completing the square gives \(\nabla\bar v\cdot B\nabla v\) because \(d^\mathsf TBd=s\). On the physical boundary the zero Dirichlet data leave exactly the pressure term shown.

The identity is linear in \(A,c\), so one can use a support function over any bounded specified set of allowed multipliers. If \(\lambda_{\min}(B)\ge\beta>0\) and \(Q_*\) upper bounds the flux for the true multiplier, \(Q_*/\beta\) replaces \(Q_*\) in the explicit discrepancy-volume test. If only an enclosing ball, frequency band and a compact family of normalized multipliers with \(\beta\) bounded below are prescribed, a sufficiently small measured norm already suffices. For the latter assertion normalize any putative unbounded sequence of total fields in a fixed enclosing ball. Their outer traces tend to zero by Rellich, the fluxes tend to zero uniformly over the multiplier family, and the positive identity bounds the demodulated gradient. The normalized outer trace and a fixed-ball Poincaré inequality imply convergence to zero, contradicting normalization. For bounded fields with vanishing columns the outer traces converge to the incidence, so the same identity forces strong \(H^1\) convergence of the demodulated zero extensions to one. Their capacities tend to zero by cutoff testing. [Capacity argument](soft-small-column-capacity.md)

**What worked.** A skew part in the multiplier changes the observable angular momentum flux and the sign condition on the wall while contributing nothing to the interior quadratic form. **Limit.** A general smooth obstacle need not admit any affine field satisfying both the flux sign and the coercivity condition.

## Experiment 2. A long smooth family with no ordinary star center

In \(n\ge3\), fix a rotation in a real two-plane with nonzero angular speed, a radius \(R\), and let \(S\) be the orbit \(e^{-t}e^{-t\Omega}p\), \(t\ge0\), together with the origin, for \(|p|=R\) in that plane. The orbit has finite length. Its compact closure has zero \(H^1\) capacity. For example, cover a finite-length rectifiable arc by at most \(C(1+L/r)\) radius-\(r\) balls by arclength partition; the \(r\)-tube has volume \(O(Lr^{n-1}+r^n)\). For \(n=3\) a cutoff logarithmic in distance between radii \(h\) and \(\sqrt h\) has energy \(O(1/|\log h|)\) by summing dyadic layers, and in \(n>3\) the same estimate improves.

Write \(\rho=\operatorname{dist}(\cdot,S)\). For \(\Phi_t=e^{-t}e^{-t\Omega}\), one has \(\Phi_t S\subset S\) and \(\rho(\Phi_tx)\le e^{-t}\rho(x)\). Thus \(X\cdot\nabla\rho\ge\rho\) almost everywhere for \(X=(I+\Omega)x\). Mollify \(\rho\) on a ball of radius \(\sigma\) with a positive unit-mass kernel. Since \(|\nabla\rho|\le1\),
\[
    X\cdot\nabla\rho_\sigma \ge \rho_\sigma-\|I+\Omega\|\,\sigma .
\]
Take \((1+\|I+\Omega\|)\sigma<h/4\). The level \(\rho_\sigma=h\) is smooth and transverse to \(X\); its inner sublevel \(D_h\) lies in the \(2h\)-tube of \(S\) and contains \(S\). Its interior is connected along the contracting flow and its exterior is connected along the expanding flow. For all sufficiently small \(h\) it has no ordinary star center, since otherwise centers and sets would converge along a subsequence to a star center of \(S\), which contains no nonconstant straight segment. The capacities tend to zero, so the genuine measured exterior data approach zero and the affine certificate passes on any fixed positive band for sufficiently small \(h\). The diameter can be many wavelengths by choosing \(R\).

**What worked.** The construction supplies smooth non-star-shaped members and rules out a hidden translated star center. **Limit.** Thin tubes about this particular curve were already covered by small capacity. The new data test covers other solids in the affine-multiplier class without a given thin tube.

## Experiment 3. No upper bound on rotation rate is necessary in the plane

For a sequence of planar smooth true solids in a fixed ball, assume each is invariant under all contractions \(b_j+e^{-t}R_{\omega_jt}(x-b_j)\). If \(\|F_j\|_2\to0\) in a compact positive band, their diameters tend to zero, even without a bound on \(\omega_j\). For bounded speeds apply the positive identity and small capacity. A connected planar continuum with diameter bounded below has capacity bounded below in a fixed ball: project across a diametral interval and lift its normalized one-dimensional length measure to a measurable section of fibers; distances can only increase, and the logarithmic energy stays bounded. One may select a section by taking the lowest point in each compact fiber.

For unbounded speeds pass to a subsequence with \(b_j\to b\) and maximum radius \(\max|x-b_j|\to r\). Each center belongs to the solid closure by invariance; all points beyond maximum radius lie in its exterior. Suppose \(r>0\). Starting at a point of maximum radius, the full inward spiral lies in the solid closure. Along every radial line from \(b_j\), consecutive intersections with this spiral have radii in fixed ratio \(\exp(-2\pi/|\omega_j|)\to1\). Consequently any normalized zero-extended physical \(H^1\) field of bounded energy tends to zero in \(L^2\) on compact annuli \(0<r_1<|x-b|<r_2<r\). Indeed use one-dimensional Dirichlet Poincaré between consecutive spiral radii on each ray, whose maximum interval length tends to zero, and bound the radial weights on a slightly larger compact annulus. Actual fields are continuous and zero on the spiral, so each radial restriction has the required zero endpoints for almost every ray. Bounded global \(H^1\) norms give no point or shell concentration in \(L^2\).

Rule out unbounded physical norms by normalizing once more: the limit vanishes in the limiting disk by these annuli and outside it by exterior radiation, hence its strong \(L^2\) limit is zero. The energy identity drives the gradient norm to zero as well. A bounded sequence with vanishing columns would instead have weak limit zero inside that disk and equal to incidence outside. This violates a single \(H^1\) trace on the circle. Thus \(r=0\). In particular small measured norm identifies the planar obstacle against all soft rivals over this entire spiral-rate family, by the one-sided small-capacity theorem.

**What worked.** A rapidly rotating contracting orbit gives a Dirichlet Poincaré mesh on each radial line, which makes a nontrivial limiting disk incompatible with weak scattering. **Limit.** This last argument is two-dimensional; fast rotations in higher dimensions may leave an entire fixed axis.

## Experiment 4. Nonlinear shears along the incident direction

Write \(x=z d+y\), \(y\in d^\perp\). For a real smooth \(f(y)\) use \(X=x+f(y)d\). Its divergence is \(n\), its symmetric derivative is \(I+(d\otimes\nabla f+\nabla f\otimes d)/2\), and
\[
 B=I+d\otimes\nabla f+\nabla f\otimes d,\qquad
 Bd=\nabla(z+f(y)),\qquad d^\mathsf TBd=1 .
\]
In Experiment 1 replace the last term of \(L\) by \(-2k(z+f(y))J\) and take \(q-s=n-1\). Differentiating this scalar weight uses only its gradient, and differentiating the Rellich expression uses only first derivatives of \(X\). The exact identity remains valid, with this variable \(B\). If \(\|\nabla f\|\le 1-\beta\) on the measuring ball, the measured pressure bounds the demodulated energy by \(Q/\beta\). The fixed-band weak-column consequence is uniform over such multipliers when the wall has \(X\cdot\nu_D\ge0\), \(f\) is uniformly bounded there and on the measuring surface, and the enclosure and \(\beta>0\) are fixed. The plane-wave boundary flux is zero on every closed surface. Its perturbed flux is uniformly small when the exterior Cauchy traces tend smoothly to incidence, since \(X\) and \(z+f\) are uniformly bounded there.

For a concrete construction apply the coordinate shear \(T(s,y)=(s+m(y),y)\) to any ordinary star-shaped solid about the origin. Push its radial dilation field forward. This gives exactly \(X=x+f(y)d\) with \(f=y\cdot\nabla m-m\). The sign \(X\cdot\nu\ge0\) on the deformed wall follows by pushforward of the inward-invariant contraction. The condition on the measurement ball is simply \(|D^2m(y)y|\le1-\beta\); large affine slopes do not affect it. Narrow tubes about a curved shear of a straight segment need have no ordinary star center, as one sees by the Hausdorff-limit segment test in Experiment 2.

**What worked.** Matching \(Bd\) to the gradient of a scalar allows the phase current to cancel the first-order term with no unidentified volume integral. **Limit.** For an unrestricted vector field \(Bd\) need not be a gradient; a second angular momentum or current term would be needed.

A further possibility, checked independently in the boundary calculation, is \(X=x+d\,g(x)\), allowing longitudinal dependence of \(g\). Keep the scalar coefficient \(n-1\) in the stress and use the phase weight \(z+g(x)\). Then
\[
 B=I+d\otimes\nabla g+\nabla g\otimes d-(d\cdot\nabla g)I,\qquad
 Bd=d+\nabla g,\quad d^\mathsf TBd=1+d\cdot\nabla g.
\]
The two eigenvalues on the active two-plane are \(1\pm|\nabla g|\), with \(1-d\cdot\nabla g\) on its orthogonal complement. Thus \(|\nabla g|<1\) uniformly again gives coercivity. This identity follows directly by expanding the same flux with the variable divergence of \(X\); no derivatives of the scalar coefficient \(n-1\) occur.

## Experiment 5. A numerical check on a smooth bent obstacle without a star center

In the plane start from an ellipse \(z^2/a^2+y^2<1\), \(a=0.072\), and shear it to \(x=z+0.34 y^2\). For incidence in the \(x\)-direction at \(k=2\), use \(X=(x+0.34y^2,y)\). The proposed star center \((b_x,b_y)\) for the ordinary radial multiplier would have to satisfy \(|b_x|\le a\) at the two wall points with \(y=0\). At any \(y=\pm u\) the two side graphs give an interval for \(b_x\) centered at \(-0.34u^2+0.68yb_y\) and of half width \(a(1-yb_y)/\sqrt{1-u^2}\). Averaging the requirements at \(u=0.8\) forces \(|b_x+0.34u^2|\le a/\sqrt{1-u^2}\). These constraints are inconsistent because \(0.34u^2>a(1+1/\sqrt{1-u^2})\).

The [point-source scattering check](soft_shear_pressure_check.py) uses two sheared confocal ellipses as the wall and the measuring curve. It integrates the wall pressure, the volume energy with the variable \(B\), and the outer flux independently. At 320 interior sources, \(Q=15.51719251\), the wall pressure was \(7.09006082\), and the energy was \(8.42719365\). The relative identity error fell from \(3.12\times10^{-4}\) at 192 sources to \(3.99\times10^{-6}\) at 320. The maximum Dirichlet residual on a separate boundary grid was \(3.19\times10^{-4}\) at 320.

**What worked.** Three boundary equations per source and a truncated singular-value solve suppressed spurious near-wall fields. **What failed.** The first square collocation system gave boundary residuals above one and incorrect pressures even though its outer flux looked stable. The corrected calculation tests the identity; it does not certify an inverse threshold for this particular obstacle.
