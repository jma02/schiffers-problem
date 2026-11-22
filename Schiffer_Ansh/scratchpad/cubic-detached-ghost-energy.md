# A signed energy criterion for detached soft components

Let \(U\) be the physical total field of the unmodified cubic, \(k=16\), and let \(d\) be its single incidence. The whole true component is already fixed by that column. If a second same-column solid has an additional filled connected component \(G\), then \(U|_G\) is a nontrivial complex Dirichlet eigenfunction: the two fields agree in the common exterior \(E_K\), and \(U\) is smooth across the detached wall belonging to \(K\). Consequently, for every real constant \(b\),
\[
 \int_G\mathcal Q_b=0,\qquad
 \mathcal Q_b=\operatorname{Im}(\bar U\,\partial_dU)
             +\frac b k (|\nabla U|^2-k^2|U|^2).
\]
Indeed \(\nabla\cdot\operatorname{Im}(\bar U\nabla U)=0\), and the current's boundary flux is zero; take the multiplier \(x\cdot d\). The energy identity follows by testing the Dirichlet equation. All fields and quantities come from the same incident wave. [Occupied-component result](cubic-all-directions-occupied-component.md)

There is an exact simplification next to the native wall. Let \(V=U\,1_G\) be the zero extension and take the outer radial collar \(\{r_D(\theta)<r<r_D(\theta)+h\}\). On each ray \(V\) has zero value at its initial endpoint. The one-ended interval Poincaré inequality, including the polar weight, gives
\[
 \|V\|_2\le\mu\|\partial_r V\|_2,\quad
 \mu=2h\sqrt{1+h/1.5}/\pi .
\]
Thus, for \(b>0\), the integral of \(\mathcal Q_b\) over \(G\) in that collar is at least \((b/k-\mu-bk\mu^2)\int|\nabla V|^2\). In particular \(b=.1,h=.008\) gives a strictly positive coefficient. This argument requires no separation distance for the ghost and no pointwise field derivative test in the first .008 units. At the outer end the restriction of \(V\) is arbitrary.

The universal exterior-sector estimate confines any extra component to the forward half-plane; for \(r\ge2.7\), it also confines the transverse coordinate \(p=x\cdot d^\perp\) to \(|p|<2.1\). On the remainder of that set, a strictly positive pointwise \(\mathcal Q_b\) is sufficient for exclusion. If a tested portion is already free of ghost *material* by an independent native access proof, it may be omitted. Ruling out only ghost boundary in a radial band, as a separate criterion, is not automatically sufficient for this particular sign integral. A weaker area criterion is available: if the integral of the smallest values of \(\mathcal Q_b\) over every allowed set of measure \(\ge 2\pi j_{0,1}^2/k^2\) is positive, exclusion follows. The area lower bound is the two-nodal-sign Faber–Krahn bound for the two independent real quadratures. [Co-rotating exterior restriction](cubic-exterior-modal-sectors.md)

## Numerical experiments

One exploratory computation sampled the front Cartesian region to longitudinal coordinate 10 at 16 incident angles. The longitudinal current alone is sometimes negative. On the tested mesh, adding a small positive energy term supplied a positive integrand at every tested point for a suitable constant \(b\) at each tested angle. The improved real-kernel interpolation used cubic Hermite values for both \(H_0,H_1\), after a preliminary linear interpolation created spurious tiny negative values at some locations. [Cartesian pilot](cubic-ghost-current-pilot.py) · [Recorded results](cubic-ghost-current-pilot-results.csv)

A finer direction scan checked 256 incident azimuths, 101 wall-to-radius-2.7 near layers and 208 polar layers from 2.7 to 11. The first .006 of physical radial distance was omitted, within the allowed .008 collar. Each feasible interval was calculated directly from the signed values of the energy term. Their intersection contained \((.04977,.13597)\); in particular the **same** \(b=.1\) worked at every sampled angle and location. The minimum observed value of
\[
 \mathcal Q_{.1}/\big(k|U|^2+|\nabla U|^2/k\big)
\]
was .01240, at incident angle 5.4978, near \(x=1.6764-.9280i\). This relative margin is more informative than a small absolute floor in the deep shadow. [Angular survey](cubic-ghost-energy-angular-survey.py)

The current identity and the collar inequality are exact. The two grid surveys are numerical diagnostics. Continuum bounds and physical gradient errors in the remaining near layers are still needed before these experiments can exclude every detached component. A locally verified energy sign on the near layers must be joined to a compatible positive-integral or material-exclusion criterion on the outer part of any ghost.
