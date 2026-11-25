# Mixed small obstacles with at most \(n\) convex Neumann components

I find the dimension-only theorem in [the mixed-component proof, experiments 6–7](weak-hard-against-soft.md) valid. In \(\mathbb R^n\), \(n\ge2\), the true and rival configurations may each have up to \(n\) convex hard components and any number of arbitrary soft components. For sufficiently small acoustic diameter of the true configuration, depending only on \(n\), one prescribed plane wave identifies its shape and labels, with no a priori diameter assumption on the rival. The quantitative argument below yields the explicit sufficient condition \(k\operatorname{diam}(D)\le10^{-8}\) in three dimensions.

## 1. Slicing, tightness and phase through soft walls

The support-diameter inequality for a function \(g\) on the exterior of at most \(n\) disjoint compact convex hard pieces reads \(\|g\|_2\le(2L/\pi)\|\nabla g\|_2\), where its support has diameter at most \(L\). For one convex piece each line section has exterior intervals with an endpoint on the free side of the support, giving the one-end interval inequality by reflection. With several pieces use the normal of a strictly separating plane for two of them. Every parallel hyperplane then meets at most one of that pair, and the dimension and the maximal number of pieces both drop by one. The relevant restrictions are \(H^1\) on almost every slit slice by interior local Sobolev slicing. Tangential derivatives are controlled by the full gradients. The directions may be chosen separately in an induction on each slice, since the resulting scalar bound has a common constant. The relevant supports need not be connected. Disjoint compact components of each actual admissible configuration are strictly separated; the inequality has no dependence on that separation.

Normalize to \(k=1\), put the shrinking obstacle in \(B_t\) and work on a fixed outer ball. Fill the true soft components by zero. The normalized total field then belongs to \(H^1\) on the ball minus only the hard pieces. Away from the origin its subsequential finite-energy limit solves Helmholtz. A point is removable in \(H^1\) for \(n\ge2\), using logarithmic cutoffs when \(n=2\). A diverging-amplitude sequence has zero normalized incident wave; the limiting entire outgoing field is zero. On a freely accessible fixed annulus the convergence is smooth. A cutoff equal to one in \(B_\rho\), supported on \(B_{2\rho}\), applied in the slicing inequality gives
\[
 \|v_j\|_{L^2(B_\rho\setminus H_j)}^2
   \le C\rho^2\|\nabla v_j\|_2^2+
        C\|v_j\|_{L^2(B_{2\rho}\setminus B_\rho)}^2 .
\]
First let \(j\to\infty\), then \(\rho\downarrow0\). This precludes concentration despite arbitrary hard-core clearances and the soft filled sets. The global real energy identity for the normalized total field, using its smooth limiting Cauchy data at the outer sphere, contradicts unit norm. For the actual bounded sequence the same exterior argument recovers the incident plane wave on every fixed free sphere, and the outgoing cutoff representation controls the full remaining exterior.

Translate the constant incident phase to be one near the shrinking body. On a fixed sufficiently small sphere the real total trace is strictly positive. Its negative part inside that sphere has zero trace at its outer face and on all soft pieces, and is a valid mixed energy test. Extending it by zero across the soft pieces and outside the sphere gives the support-diameter inequality above with constant less than one. Testing the equation forces the negative part to vanish. The strong minimum principle gives strict interior positivity. The relevant inner fluid is connected: any exterior point can reach the small enclosing sphere along a path to infinity, and the interior free annulus around that sphere is connected. On a hard component positivity up to the wall also follows by Hopf if desired.

In the inner fluid take \(\arg U\in(-\pi/2,\pi/2)\). It is bounded even when \(U\) tends to zero at a soft wall. In the outer region \(|w|<1\) gives \(d\cdot x+\Im\log(1+e^{-id\cdot x}w)\), and the two branches agree on a small annulus after adjusting an integer multiple of \(2\pi\). On compact sets \(|U|^2|\nabla\arg U|^2\le|\nabla U|^2\). For distance cutoffs near a boundary, \(\arg U\) remains bounded, the individual soft-wall current tends to zero by zero trace and regularity, and each hard-wall normal current tends to zero by Neumann data. The layer volume is \(O(h)\) for the two actual \(C^2\) walls. Therefore the usual phase-current flux proof applies also on the unbounded common exterior, through all mixed contacts. It confines any rival inside the small true enclosure. Since the rival also satisfies the geometric component condition, repeat in reverse; equality of labels follows by Cauchy uniqueness.

**What worked.** The center point is removable for bounded energy even though arbitrary thin trapped rooms could otherwise make that energy unbounded. Slicing eliminates precisely the missing near-center concentration term. The argument makes no assertion of a nonzero field value at a Dirichlet wall.

## 2. A constructive fixed-ball estimate

For an independent proof take \(B_R\) about the enclosure center, with all pieces in \(B_t\), \(2t<R/4\). For all \(H^1\) test or solution fields \(v\) outside the hard pieces, zero-filled on any soft ones, set \(M=\int|v|^2,\ G=\int|\nabla v|^2,\ B=\int_{\partial B_R}|v|^2\), with volume integrals in \(B_R\setminus H\). Cut off \(v\) to be one times itself on \(B_{R/2}\) and zero beyond \(B_{3R/4}\), with cutoff derivative at most \(4/R\). Its support diameter is \(3R/2\), so the squared slicing constant is \((3R/\pi)^2<R^2\). The inner mass is at most \(2R^2G+32M_{\rm ann}\), where the annulus is \(R/2<|x|<R\). On that free annulus integrate along each outward radius. Cauchy–Schwarz and \(r^{n-1}\le s^{n-1}\) for \(r\le s\) give \(M_{\rm ann}\le R B+(R^2/2)G\). Consequently
\[
                  M\le33 R^2(G+B/R).
\]

For \(n=3\) take \(R=1/16\). The outgoing spherical DtN has \(\Re\Lambda\le -I/R\), by the positive sum of inverse-even-powers formula for \(r^2|h_l^{(1)}(r)|^2\). [DLMF 10.49.17–18](https://dlmf.nist.gov/10.49#iv) The real part of the truncated form controls \(0.87(G+B/R)\) since \(1-33R^2>0.87\). Take \(\chi=0\) on \(B_t\), \(\chi=1\) outside \(B_{2t}\), and interpolate linearly in the radius. The field \(z=U-\chi I\) obeys the mixed homogeneous test restrictions, and \(\chi\phi\) extends by zero to both types of piece for every permitted \(\phi\). Testing the free incident equation with \(\chi\phi\) and subtracting gives the exact residual, up to sign,
\[
          \int \nabla\chi\cdot(I\nabla\bar\phi-\bar\phi\nabla I).
\]
There is no differentiated boundary trace of a cutoff. Here \(\|\nabla\chi\|_2^2=(28\pi/3)t<30t\). With \(\phi=z\), coercivity and the mass bound yield
\[
 (G_z+B_z/R)^{1/2}<
 \frac{(1+\sqrt{33}R)\sqrt{30}}{0.87}\sqrt t<8.6\sqrt t,
 \qquad M_z^{1/2}<3.1\sqrt t .
\]

On \(R/4\le|x|\le7R/8\), use the Helmholtz ball mean of radius \(R/8\). These balls avoid \(B_{2t}\) at the stated numerical threshold, so \(z=w\) there. As in the [effective convex estimate](effective-convex-hard-3d.md), the coefficient multiplying \(M_z^{1/2}\) is less than \(708\), hence \(|w|<2200\sqrt t\). For \(|x|\ge7R/8\) take the radial cutoff increasing from zero at \(R/4\) to one at \(R/2\) using the cubic \(3s^2-2s^3\). Its gradient and Laplacian are bounded by \(6/R\) and \(144/R^2\). The cutoff sources are supported where \(w=z\). Their distance to every such \(x\) is at least \(3R/8\). The three-dimensional free-space representation gives
\[
 |w(x)|\le \frac{2}{3\pi R}|B_{R/2}|^{1/2}
       \left(\frac{12\cdot8.6}{R}+
                    \frac{144\cdot3.1}{R^2}\right)\sqrt t
       <4460\sqrt t .
\]
At \(t\le10^{-8}\) the outer scattered norm is below \(0.446\) and the inner free-annulus norm below \(0.22\). The real total trace on \(\partial B_{R/4}\) is positive, so experiment 1 finishes the phase argument.

For any fixed \(n\ge3\) the same construction gives a bound \(O_n(t^{(n-2)/2})\) away from the small ball. At a sufficiently small fixed radius the outgoing DtN has real part bounded above by \(-c_n/R\). For example \(\Lambda\)'s multipliers are \(R^{-1}(-\nu+R H_{\ell+\nu}^{(1)\prime}(R)/H_{\ell+\nu}^{(1)}(R))\), \(\nu=(n-2)/2\). The Hankel modulus is decreasing at positive real argument by Nicholson's positive integral formula, implying \(c_n=\nu\) suffices. In dimension two the nonconstant angular modes tend to their negative static values after rescaling the sphere, and the constant mode has \(-\Re (R H_0^{(1)\prime}/H_0^{(1)})\asymp1/|\log R|\). Uniformly over all angular orders this last mode bounds the others from below: in Nicholson's integral for \(J_l^2+Y_l^2\), increasing \(l\) reweights \(K_0(2R\sinh s)\,ds\) by the increasing factor \(\cosh(2ls)\). The logarithmic decay rate of its integrand \(uK_1(u)/K_0(u)\), \(u=2R\sinh s\), is increasing. Its derivative is \(u((K_1/K_0)^2-1)>0\) by the Bessel equation and the positive integral for \(K_\nu\). Positive covariance of increasing factors then proves the assertion. Choose \(R\) so that this logarithmic coercive coefficient dominates \(33R^2\). A logarithmic radial \(\chi\) between \(t\) and \(\sqrt t\) gives an \(O(|\log t|^{-1/2})\) rate on the free outer region by the same residual identity.

The positive Hankel-modulus integral used for all angular orders appears in [DLMF 10.9.30](https://dlmf.nist.gov/10.9.E30).

**What worked.** Multiplying the weak test by the incident cutoff transfers the missing near-hole derivatives exactly to \(\nabla\chi\). The three-dimensional numerical threshold involves no hidden trace or chart constants. **Limitation.** These constants are conservative. More hard components require an additional geometric condition for this slicing estimate.
