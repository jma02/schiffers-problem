# At most one physical zero on each exterior circle of the unmodified cubic

At frequency 16 on the specified sound-soft cubic, for **every** possible incident direction and every radius \(r\ge2.7\), the intersection of the spatial common zero set with the circle of radius \(r\) has at most one point. Every nonzero point of that circle lies in the nonzero physical component reaching infinity. In particular the upper contribution of this whole region to the hidden-room gradient-image integral is exactly zero. Each conclusion applies to its original single traveling incident wave.

The [outside-sector certificate](cubic-exterior-modal-sectors.md) gives a nonzero radial path to infinity at all points on such a circle except possibly in \(x\cdot d>0,\ |x\cdot d^\perp|<2.1\). The [far shadow certificate](cubic-forward-shadow-and-singular-barriers.md) gives global nonvanishing beyond radius 7. The new computation covers the entire intervening forward region; it allows the [observed isolated physical vortices](cubic-near-shadow-vortex.md).

## Computed bands and the geometric implication

Let \(\phi=\arg x-\arg d\) on \([-.9,.9]\) and \(\alpha=\arg d\). For a box in \((r,\alpha)\), collect the angular mesh cells where the complex field enclosure still includes zero. Cells wholly outside the known forward strip are discarded. If this leaves cells, take their full angular span. Certify that a *single* real projection of the angular derivative is positive throughout that entire span at all parameter values in the box. The constant projection can change between parameter boxes. It can never change inside a given possible span. The projected field is strictly increasing there at each fixed \((r,\alpha)\). Hence the actual circle has at most one common zero. A circle minus at most one point is connected, and includes the nonzero rear point with its known radial path to infinity.

The [verifier](cubic-ghost-angular-access.py) was rerun from the SHA-checked native bank on both bands with the following arguments. Its grid columns are radial intervals, angular intervals on \([-.9,.9]\), and periodic incidence intervals.

| Band | Grid | Smallest projected derivative margin on all possible-zero spans | Remaining slices |
|---|---:|---:|---:|
| 2.7 to 3.1 | 40 × 288 × 512 | .10115454 | 0 |
| 3.1 to 7 | 330 × 200 × 512 | .26213459 | 0 |

    python cubic-ghost-angular-access.py --band 2.7 3.1 --grid 40 144 512 --max-area 0
    python cubic-ghost-angular-access.py --band 3.1 7 --grid 330 100 512 --max-area 0

Without the derivative test the maximum cross-sectional area upper sums per incidence bin were .01450 and .27269. Their width is computed by taking the extreme possible zero cells for each slice. Individual weak cells need not themselves contain any actual zero.

## Native approximant and derivative error

Use the previously extracted binary matrix \(B_{m\ell}\) with \(|m|\le100,\ |\ell|\le112\) and summed absolute mass below 60. Its finite model for \(e^{-ikr}U\) is
\[
 e^{ikr(\cos\phi-1)}-\sum_{m,\ell}B_{m\ell}
      \frac{e^{-ikr}H^{(1)}_{|m|}(kr)}{H^{(1)}_{|m|}(43.2)}
                       e^{im\phi+i(m-\ell)\alpha}.
\]
The existing input proof gives aggregate angular coefficient error below \(5\,10^{-7}\) through \(|m|=320\), discarded observed mass below \(3.68\,10^{-7}\) at \(101\le |m|\le320\) and the absolute tail below \(4\,10^{-11}\). The all-incidence wall RMS bounds the physical correction by \(4.57\,10^{-9}\) at every point more than .01 from the true wall. Thus the total model value error is below \(9\,10^{-7}\). [Frozen mode and continuation estimates](cubic-exterior-modal-sectors.md)

For the angular derivative, multiply those finite coefficient errors by at most 320. The omitted analytic tail follows from \(2(4\,10^5)\sum_{m>320}m e^{-m/8}<1.2\,10^{-8}\). The same bounds hold at all larger physical radii by real Hankel monotonicity of each ratio. The native-minus-original-trial field is source-free Helmholtz and bounded by \(4.57\,10^{-9}\) on the whole radius-\(1/k\) disk about every relevant point: that disk stays farther than .01 from the true wall because \(2.7-1/16-2.525>.01\). Taking its first circular Fourier coefficient bounds every real unit directional derivative by \(2k(4.57\,10^{-9})/(\pi J_1(1))\). The angular derivative multiplies this bound by at most 7. In total the physical-model angular derivative error is below .00030. The phase \(e^{-ikr}\) is constant along each angular circle.

## Continuous interpolation in all three parameters

Every axis uses the centered 12-node Lagrange interpolant on nodes \(-5,\ldots,6\) on its cell \([0,1]\). Let \(P_i\) denote this interpolant and \(L_i\) its endpoint chord. Its Lebesgue constant is below 1.633, checked in Arb; the verifier uses 2. Its interpolation error is bounded by the pure twelfth derivative supremum times
\[
 h_i^{12} \prod_{j=0}^5(j+1/2)^2 / 12!.
\]
Indeed the absolute node product is maximized at the cell midpoint by pairing nodes symmetrically. The bound applies to a complex field by its real scalar projections. The tensor error relative to \(P_rP_\phi P_\alpha\) is at most the pure errors with factors \(1,2,4\), by telescoping. The radial and angular grids are padded through all required stencils; incidence is periodic.

For the finite outgoing model \(\partial_\alpha^{12}\) or \(\partial_\phi^{12}\) multiplies each mode by \(|m-\ell|^{12}\) or \(|m|^{12}\). Radial model differentiation uses the product rule for \(e^{-ikr}\) and
\[
 H_n^{(j)}(x)=2^{-j}\sum_{s=0}^j(-1)^s {j\choose s}H_{n-j+2s}(x).
\]
Taking absolute values and using Nicholson monotonicity at the smallest padded radius bounds all radial derivatives. The direct phase in the radial variable has frequency at most \(16(1-\cos\phi_{\max})\). Its angular derivative of order \(j\) is bounded by the complete Bell polynomial with each argument equal to \(16r_{\max}\), evaluated by its elementary recursion. For one additional \(\phi\) derivative all three computed pure-error bounds can be multiplied by 192: the modal term costs at most 100, angular direct differentiation costs at most \(16r_{\max}+12\) by the Bell polynomial degree/recursion, and radial differentiation of the extra direct factor \(-16ir\sin\phi\) costs at most \(16r_{\max}+192/[16(1-\cos\phi_{\max})]\). Each latter constant is checked below 192. The three value remainders on the lower band are below \(2.46\,10^{-9},1.11\,10^{-10},2.75\,10^{-8}\); on the upper they are below \(1.62\,10^{-8},1.186\,10^{-4},2.41\,10^{-8}\).

For the tight local comparison to a trilinear chord, the centered interpolant has the exact Everett formula
\[
 P_i F(s)=L_iF(s)+\sum_{j=1}^5\left[
 E_j(1-s)\delta_i^{2j}F_0+E_j(s)\delta_i^{2j}F_1\right],
 \qquad E_j(s)=\frac{s\prod_{m=1}^j(s^2-m^2)}{(2j+1)!}.
\]
This is polynomial interpolation through the twelve equally spaced nodes (equivalently, balance the forward divided differences about the central endpoints). The sum of absolute coefficients of the two order-\(2j\) differences is bounded by \((j!)^2/(2j+1)!\), since \(0\le s\le1\). The verifier actually computes each even difference on the needed local stencil. Telescope the product by
\[
 (P_r-L_r)P_\phi P_\alpha + L_r(P_\phi-L_\phi)P_\alpha
                                      + L_rL_\phi(P_\alpha-L_\alpha).
\]
The radial surplus uses all twelve transverse nodes in each other variable and Lebesgue factors \(2^2\). The angular-\(\phi\) surplus uses both radial nodes, twelve incidence nodes, and factor 2. The incidence surplus uses only the four radial/angular corners. A unit projection of the eight physical-cell corner values thus gives a lower bound after the proven surplus, interpolation and model errors. Apply exactly the same calculation to the analytic angular derivative model, using its separate derivative errors.

The normalized twist and radix-two incidence transform use the previously audited routines. The smaller of the two grids still has 512 incidence nodes, so the 225 input orders in each row have distinct residues. Exact real trigonometric grid quantities and complex Hankel ratios are enclosed in Arb before conversion, except the existing rigorously range-reduced unit phase polynomial. The checked padded coefficient mass after radial rescaling is below 100. A 201-term complex dot with absolute sum at most 100 incurs less than \(10^{-11}\) from the sum/product operations even by a conservative \(8\cdot201\) binary64-unit bound. Each retained Hankel ratio has disk error below \(10^{-14}\); unit phase factor errors from angular conversion, reduction and Taylor evaluation are below \(10^{-13}\) on these bounded arguments. The radix-two perturbation is bounded by its stage count as in the earlier coefficient proof. Together these cost below \(6\,10^{-11}\) per raw field node, or \(10^{-8}\) on an angular derivative node after the mode and direct multipliers. For Everett surpluses, the sum of binomial absolute-difference amplification factors \(\sum_{j=1}^5 4^j (j!)^2/(2j+1)!\) is below 2.434; all axes together cost at most \(7\) times that sum. The value guard includes \(2\,10^{-8}\) above the model and the theoretical interpolation remainder. The derivative guard multiplies this added numerical allowance by 192 and adds \(10^{-7}\), well above accumulation, normalization, and projection roundoff. A tiny projection direction is divided by the larger of its magnitude and \(10^{-100}\) so it remains of norm at most one up to roundoff. The mathematically relevant choice is only its direction and constancy on the box.

**What worked.** A nonzero angular derivative across the whole possible zero span proves at most one root on a full circle without finding it, differentiating in incidence, or showing that the spatial Jacobian has one sign. Allowing that point gives complete accessibility on all these rings.

**What remained after this experiment.** Radii below 2.7 still require separate wall-adjacent guards, because the retained outgoing Hankel series is controlled only from its physical anchor circle outwards.
