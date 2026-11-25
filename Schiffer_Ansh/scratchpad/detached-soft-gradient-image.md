# Detached planar soft components, signed small-value degree and logarithmic gradient image

Let \(U=u+iv\) be a native physical traveling plane plus outgoing field in the exterior of a compact soft obstacle. A detached soft component bounded by a smooth Jordan curve supplies a bounded simply connected domain \(C\) with closure in the true fluid and \(U=0\) on its whole boundary. Both quadratures are independent in every open set by continuation to the incident plane at infinity. All conditions below concern one fixed incident wave.

## What a zero wall forces in its interior

It need not enclose a negative-index zero by interior Helmholtz reasoning alone. On the disk of radius \(j_{1,1}/k\), \(J_1(kr)e^{i\theta}\) is an exact smooth doublet with a circular common zero wall, one positive simple zero, and no negative zero. Its conjugate reverses both statements. This doublet alone is not a plane-wave scattering example.

The signed Jacobian \(B=\det D(u,v)\) must take both signs in a physical room. Its integral is zero by Stokes since both traces vanish. If \(B\equiv0\), the current \(J=u\nabla v-v\nabla u\) is both divergence-free and curl-free, hence each Cartesian component is harmonic in the room. Its full boundary trace is zero, so \(J\equiv0\). This would give constant phase on each open nonzero patch, contrary to native independence.

In fact a detached room contains **oppositely oriented preimages of every sufficiently small nonzero regular complex value**. Some simple closed loop \(\gamma\) in the nonzero part of this room has nonzero phase winding. Otherwise the phase lifts to a single-valued smooth real function \(\phi\) on each nonzero component and \(J=|U|^2\nabla\phi\) there. Test its divergence with \(\eta_\epsilon(|U|)\arctan\phi\), where the cutoff is zero below \(\epsilon\) and one above \(2\epsilon\). The cutoff error tends to zero by boundedness of \(\nabla U\), the bound \(|J|\le |U||\nabla U|\), and the shrinking measure of \(0<|U|<2\epsilon\). The other integrand is nonnegative, forcing zero phase gradient throughout the component. The function cut off away from the zeros can be extended by zero across the component boundary. One can choose the loop simple by decomposing a piecewise smooth loop into simple loops after a small generic perturbation in the open nonzero set. [Current argument for bounded physical chambers](nested-contact-and-pressure.md)

For \(0<|w|<\min_\gamma|U|\) the degree of \(U-w\) on the inside of \(\gamma\) is nonzero. Its degree on the entire room is zero because its outer boundary value is constant \(-w\). The complementary part therefore has the opposite signed degree, hence positive and negative regular preimages occur for each regular such \(w\). This leads to a measurable count. Let \(L\) be a known enclosure containing all plausible detached rooms, from which all certified nonzero points reachable from infinity can be removed. For \(N\) disjoint rooms, the area formula gives
\[
 N\le\liminf_{\epsilon\downarrow0}\frac1{\pi\epsilon^2}
   \min_{\sigma=\pm1}\int_{L\cap\{0<|U|<\epsilon\}}[\sigma B]_+\,dx.    \tag{1}
\]
For a fixed finite number of rooms take the smallest of their positive loop margins. Critical values have two-dimensional measure zero. An isolated simple vortex contributes exactly one local unit of its orientation at small \(\epsilon\), but the other orientation can be supplied by points approaching the common wall. This explains why merely counting negative *zeros* would be incorrect.

## Gradient-image criterion with a specified target set and no unknown cutoff

Write \(A=|U|\), \(f=-\log A\) off its zeros. For **every** \(p\in\mathbb R^2\), the bounded positive function \(A(x)e^{p\cdot x}\) achieves its positive maximum in the interior of each bounded component of \(C\cap\{U\ne0\}\). At that maximum,
\[
                      \nabla f=p,\qquad D^2 f\succeq0 .                       \tag{2}
\]
Equivalently, with \(L_0=|U|^2\) and \(g=\operatorname{Re}(\overline U\nabla U)\), its squared weighted maximum satisfies \(g+pL_0=0\) and \(|\nabla U|^2\le(k^2+2|p|^2)L_0\) by the trace of its Hessian and the Helmholtz equation. A negative Hessian determinant of that positive weighted field excludes a maximum even if the first-jet tests pass. The positive maximum exists irrespective of regularity of the nonzero chamber. The identical argument for any real scalar projection applies separately on each positive and negative nodal chamber. Each sign occurs in a detached room since that projection is orthogonal to its positive simple first Dirichlet eigenfunction: the physical eigenspace has dimension at least two.

The area formula applied to the map \(x\mapsto\nabla f(x)\) on its positive-semidefinite Hessian region gives an Aleksandrov–Bakelman–Pucci gradient-image estimate. For each nonnegative integrable target weight \(w\),
\[
 \int_{L\cap\{A>0,\,D^2f\succeq0\}} w(\nabla f)\det D^2f\,dx
                     \ \ge N\int_{\mathbb R^2} w(p)\,dp .                    \tag{3}
\]
The field is smooth off its zeros, so the ordinary locally Lipschitz area formula on an exhaustion suffices. Equation (2) gives the surjection onto the entire target plane for each room. The same inequality with a scalar \(A=\pm\operatorname{Re}(e^{-i\beta}U)>0\) holds for each of its two signs separately.

For a directly bounded integrand take \(w=4\mathbf 1_P/(k^2+|p|^2)^2\). With \(j=\operatorname{Im}(\overline U\nabla U)\) define a real symmetric matrix
\[
 H=g\otimes g-j\otimes j-L_0\operatorname{Re}(\overline U D^2U).
\]
Then \(\nabla f=-g/L_0,\ D^2f=H/L_0^2\), and the Helmholtz equation gives \(\operatorname{tr}H=k^2L_0^2+|g|^2-|j|^2\). Thus the left hand side of (3) is the integral, on \(L_0>0,\ -g/L_0\in P,\ H\succeq0\), of
\[
          0\ \le\ \frac{4\det H}{(k^2L_0^2+|g|^2)^2}\ \le\ 1.              \tag{4}
\]
This bound follows from \(4\det H\le(\operatorname{tr}H)^2\) on the positive cone. When \(|p|\le bk\), every qualifying point also satisfies
\[
                  |\nabla U|\le k\sqrt{1+2b^2}\,|U|.
\]
Indeed \(|g|\le bkL_0\), while nonnegative trace requires \(|j|^2\le k^2L_0^2+|g|^2\). This clears neighborhoods of regular zeros without dividing by small amplitudes. For each fixed physical plane and compact continuation patch it also clears a neighborhood of every common planar zero: one real phase with minimal vanishing order \(m\) has nonzero leading homogeneous planar harmonic of degree \(m\), whose gradient has length \(c r^{m-1}\) on each radius, while \(|U|=O(r^m)\). The neighborhood need not have parameter-uniform thickness around a limiting degenerate incidence. Area bound one remains valid there.

For one fixed target interval instance take
\[
       P_d=\{p:\ p\cdot d>0,\quad .35< |p|/k <1.4\}.
\]
The per-room requirement in (3) is then
\[
 Q=\frac{2\pi}{k^2}\left(\frac{1.4^2}{1+1.4^2}
                                -\frac{.35^2}{1+.35^2}\right).
\]
No directional bound needs unwrapping. The target constraints are the polynomial inequalities \(-g\cdot d>0\) and \((.35kL_0)^2<|g|^2<(1.4kL_0)^2\).

## Tests on the unmodified native cubic at frequency 16

Using the given frozen 448-source, 225-angular-mode data, the [gradient-image pilot](cubic-ghost-gradient-image-pilot.py) sampled the whole remaining enclosure: from the true radial wall to radius 2.7 include all angles, and from radius 2.7 to 7 include \(x\cdot d>0, |x\cdot d^\perp|<2.1\). The earlier physical external certificates clear its complement. It uses polar area quadrature and spatial derivatives of the native incident-plus-outgoing trial through second order. On a 600 by 300 spatial grid at 32 equally spaced incident azimuths, the ratio of (4) integrated over this enclosure and fixed target \(P_d\) to the required \(Q\) was **between .00215 and .06258**. No per-angle selection of the target set was used.

Reproduce with `python cubic-ghost-gradient-image-pilot.py --grid 600 300 32`. Its columns begin with the incidence, the ratio for the whole target plane, the ratio for \(P_d\), and the best explored individual bin. The 400 by 200 grid at 16 azimuths gave ratios between .00174 and .05778. These are exploratory floating-point samples; no integral or interpolation error for this pilot has been bounded. The full-target-plane integrals failed, ranging from 1.36 to 3.23 budgets on the finer grid. Replacing (4) by the first-jet upper bound \((1-|j|^2/(k^2L_0^2+|g|^2))_+^2\) also failed: that relaxation returned between 28 and 69 budgets on the 400 by 200 grid despite the directional restriction.

A sufficient continuum verification would enclose \(U,\nabla U,D^2 U\) over physical position/incidence boxes. If any target or PSD inequality is impossible, charge zero. Otherwise use the smaller of one and an interval upper bound in (4), and multiply by the spatial box area. A wall collar or unresolved near-zero cell can always be charged its area. The sums must be below \(Q\) on **each** incidence interval, without multiplying by the incidence width. The reciprocal phase compensation \(e^{-ikd\cdot x}U\) leaves \(f\) invariant and may improve the enclosures of its derivatives in the forward strip. An alternative verifies (2) for just one missing slope using the polynomial first-jet equalities and the Hessian tests above. Neither continuum verification has been run here.

## A genuine physical obstruction to two simpler tests

At exactly \(d=(1,0)\), the original cubic has a unique simple **negative-index** zero within \(3\,10^{-6}\) of \((2.961832933996874, .17170422356676623)\). It also has a positive local maximum of \(|U|\) in the radius-.0008 disk about \((-2.3632601728291474,-1.1590772777695333)\), an entire disk within the radius-2.7 trial enclosure. The physical exterior nonzero chamber at this very incidence is independently known to be connected, so there is no detached zero wall. Thus seeing a negative vortex or a native amplitude maximum is insufficient to infer a detached component. [Native exterior certificate](cubic-oval-exterior-network.md)

The [Arb verifier](cubic-negative-vortex-certificate.py) certifies both assertions. For the vortex, floating-point searches supply only the center. With the given source entries treated as exact dyadics its computed complex Jacobian determinant at that center is below \(-5.5335\,10^{-5}\), least singular value above .00055588. The sum of physical value error, trial-center residual, and second/third Taylor terms on the ball boundary is below \(6.720\,10^{-10}\), smaller than the affine margin \(1.667\,10^{-9}\). The variation of the true Jacobian relative to this central trial Jacobian is below .00008832 on the whole ball, giving injectivity and preserving the negative sign. The physical value error uses the star-shaped estimate with the verified parameter RMS \(3.403\,10^{-12}\) and \(ds\le2.775\,dt\), as in the earlier external certificate. The derivative and Taylor bounds use the circular Fourier–Bessel expansion with \(k r=1\) and real polarization as in the [positive-vortex certificate](cubic-near-shadow-vortex.md).

For the maximum the verifier expands the native trial around the marked center on its radius-.0008 circle with Graf's formula, through angular order eight. The trial on the larger circle of radius \(1/k\) is bounded by \(1+\sum |c_s|/4\) by the source clearance and Nicholson monotonicity. Each Fourier coefficient on the smaller circle is therefore at most \(2(1+\sum |c_s|/4)(k\rho)^{|n|}\) by the regular power series and its alternating first-term lower bound at argument one. The retained intensity polynomial is checked on 1,024 nodes using its exact Fourier second-derivative bound for interpolation. After restoring the tail and physical errors on both the center and boundary, the central positive modulus exceeds the maximum over the whole circle by **more than \(2.838\,10^{-8}\)**. A positive maximum of the native modulus lies inside. No assumption of nondegeneracy of this maximum is needed.

**What worked.** A detached component forces maxima under all exponential tilts and positive area in every target-gradient sector. One common forward sector discards most of the measured gradient-image mass in the cubic pilot. The negative-vortex and zero-tilt maximum tests have explicit, interval-certified physical false positives.

**What remains.** The small-target degree test has a room-dependent scale. The gradient-image integral removes that scale and offers a unit bound on the contribution of unresolved spatial boxes, but the all-incidence upper sum for the cubic is not certified yet.
