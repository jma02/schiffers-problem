# The forward shadow of the asymmetric sound-soft oval

At \(k=16\) let the true boundary be the image of the unit circle under \(2z+.32e^{.22i}/z+.16e^{.85i}/z^2+.045e^{-.41i}/z^3\). For every incident direction \(d\), its native total field is nonzero everywhere at radius \(r\ge7\). Each statement uses the original single plane \(e^{16id\cdot x}\) for that direction. Every equal-column rival lies inside \(r<7\), and its portion beyond \(r=2.7\) must obey \(x\cdot d>0,\ |x\cdot d^\perp|<2.1\). The conclusion allows disconnected rivals. [Outside-strip certificate](cubic-exterior-modal-sectors.md) · [Fixed-incidence and inward proof](soft-cubic-one-wave-full-uniqueness.md)

## Direct interference test

Write \(\alpha=\arg d,\ p=x\cdot d^\perp,\ t=R/r\) in a forward radial band starting at \(R\). On \(|p|\le2.1,\ x\cdot d>0\), put \(\phi=\arcsin(pt/R)\) and \(\lambda=16p^2t/[R(1+\sqrt{1-p^2t^2/R^2})]\). Divide the physical field by its incident plane of modulus one. The existing certified source extraction gives, uniformly to \(4\,10^{-6}\), the following finite approximation:
\[
 1-\sum_{|m|\le100,\ |\ell|\le112}B_{m\ell}
 \frac{e^{-16ir}H_{|m|}^{(1)}(16r)}{H_{|m|}^{(1)}(43.2)}
       e^{i[m\phi+(m-\ell)\alpha+\lambda]} .
\]
This retains the relative phase of scattered and incident fields in the deep forward shadow. The incidence variable is used to prove uniformity, never to combine physical columns.

The script uses four-node interpolation in each of \(p,\alpha,t\). Pure fourth derivative bounds follow from the normalized gamma integral for the demodulated Hankel function given in the outside-strip certificate. The factor \(\sqrt t\) and the Hankel integral are differentiated separately with the product rule. The power coefficients of \(\arcsin(pt/R)\) and of the rationalized \(\lambda\) are nonnegative for positive \(p,t\); reflection bounds the pure derivatives on the entire grid at \((2.1,1)\). Angular differentiation multiplies each coefficient by \((m-\ell)^4\). The product-rule expansion and constants are evaluated with Arb.

Eight corner values bound the modulus of each trilinear interpolant from below by projecting them on the direction of their average. To compare the cubic tensor interpolant with that chord, take maximum grid second differences in every coordinate. Four equally spaced nodes have cubic-to-linear cost bounded by \(0.30\max|\Delta^2|\) on a one-sided cell and \(0.125\max|\Delta^2|\) on a centered one. The relevant Lebesgue constants are at most 2 and 1.25, respectively. Telescoping in order \(p,\alpha,t\) assigns weights \(1,2,2.5\). The analytic fourth derivative remainders use \(\Delta^4/24\) on one-sided stencils and \(9\Delta^4/384\) on centered stencils. The centered angular grid is periodic. The finite-sum coefficients have total modulus below 60 and the Hankel ratios have modulus at most one. On the reported bands the finite phase argument is below 40. The error in each angle reduction, FFT and 201-term scalar product, and the effects on projections and second differences, fit within an added \(2\,10^{-7}\). [Independent constants and floating-point audit](cubic-forward-shadow-independent-audit.md)

| Radial band | Certified lower bound inside the forward strip |
|---|---:|
| 7 to 7.5 | 0.0005014 |
| 7.5 to 8 | 0.0029743 |
| 8 to 10 | 0.0046397 |
| 10 to 12 | 0.0155164 |
| 12 to 20 | 0.0264952 |
| 20 to 38 | 0.0734723 |
| 38 to 65 | 0.1641396 |

The outside-strip proof gives scattered amplitude below .99644 throughout the complementary forward/backward region from 2.7, and below .990 everywhere from radius 65. From every point excluded above a radial ray to infinity stays in the excluded region, so its nonvanishing precludes first contact with a matching solid. At a maximal-radius point of any rival extending to \(r\ge7\), its own outer fluid is accessible radially. Rellich agreement from infinity forces the true total field to vanish there, a contradiction.

**What worked.** Dividing by the incident wave and using transverse distance and inverse radius avoids estimating two large nearly cancelling quantities separately. An earlier second-order test certified only from radius 12. **What failed.** The same fourth-order grid on \(6.5\le r\le7\) gave a cell lower projection of \(-.00186\), despite positive values at the sampled nodes. A lower working precision also triggered a checked Hankel midpoint assertion on the next band. The reported near-band runs use 448-bit precision. Newton trials on rings between 2.65 and 6 yield zeros numerically, and blind multidimensional searches did not establish any general jet separation. The certificate leaves near-wall protrusions unresolved for directions outside the existing fully identified intervals. [Finite-sum verifier](cubic-forward-shadow-nonzero.py) · [Ring search](cubic-vortex-ring-search.py) · [Jet pilot](cubic-isolated-zero-jet-pilot.py) · [Fold search](cubic-isolated-zero-fold-search.py)

Run the verifier with its default arguments for bands from 8 to 65. For the bands from 7 to 8, use \(\texttt{--bands 7 7.5 8 --angles 2048 --tol 0.00002}\). Both use the same frozen model bank as the previous exterior proof.
