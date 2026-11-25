# A finite union of star-shaped pieces against arbitrary rivals at the first disk dipole

Let two planar sound-soft compact solids with \(C^2\) walls and connected individual exteriors lie in a known closed disk of radius \(R\). Measure the full complex far field of one prescribed traveling plane wave. Write \(a=j_{1,1}\).

* If the true solid is a union of at most \(M\ge1\) compact star-shaped sets, the measurement identifies it among all these rivals throughout \(0<kR\le a+10^{-33}/M^4\). The sets can overlap and their star centers may lie on their boundaries.
* If the true solid is a union of at most \(M\) compact connected sets, each containing a disk of radius \(\tau\) times its diameter, the interval extends through \(kR\le a+10^{-22}\tau^2/M^2\), for \(0<\tau\le1/2\). This case allows pieces with curved indentations. For a union of disks one may take \(\tau=1/2\).

The rival can have arbitrarily many components of arbitrary shape. The earlier finite-star-piece theorem forced any matching rival to be contained in the true obstacle. The argument here also distinguishes such contained rivals. [Star-piece nesting, Experiment 3](../Schiffer_Ansh/scratchpad/soft-bare-ball-endpoint-shapes.md)

## Flux reaching the differing component

Rescale to \(R=1\). Strict disk eigenvalue comparison settles \(k\le a\). For a putative collision above \(a\) in either indicated band, the filled union consists of a piecewise smooth Jordan solid \(H\) containing all discrepancies and a union \(S\) of separate shared material components. This description holds for nested and nonnested pairs. The actual common exterior total \(W\) is the sound-soft total for \(T=H\cup S\). On \(\partial H\) its projective conormal has cyclic variation at most \(4\pi\). Moreover \(\lambda_3(H^\circ)\le k^2\). Writing \(h=\sup_{B\setminus H^\circ}(1-|x|)\), with \(h=0\) for the whole disk, gives
\[
      \overline B_{1-h}\subset H,\qquad
      h\le4000\sqrt{k^2-a^2}.
\]
Both bands lie well inside the range \(k^2-a^2\le10^{-9}\) of this depth estimate. [Active component and variation budget](complete-harmonic-screening-on-disk-arcs.md) · [Explicit depth estimate](explicit-depth-cost-at-the-disk-dipole.md)

Let \(m=\omega_T^\infty(\partial S)\), the harmonic measure of the shared components seen from infinity in the common exterior. Let \(g\) be the normalized conformal map from the exterior of \(H\) onto the exterior unit disk. Push the actual complex conormal on \(\partial H\) to this angular circle, writing \(\mu=g_*(\partial_\nu W\,ds|_{\partial H})\). Let \(q\) be the unit-disk conormal at the current frequency and direction. In the certified dipole interval and for \(h\le10^{-3}\),
\[
              \|\mu-q(t)\,dt\|_{\rm TV}
                  \le 4000h+2\pi\|q\|_\infty m.                         \tag{1}
\]

Here is the extension of the one-component flux estimate to the shared components. Take smooth angular data \(|v|\le1\). Let \(b_0\) be their bounded harmonic extension in the exterior of \(H\), in the coordinates \(g\), and let \(b\) be the bounded harmonic extension in the exterior of \(T\) with the same data on \(\partial H\) and zero on \(\partial S\). Both have supremum norm at most one and finite Dirichlet energy. For the latter, an extension of the boundary data of finite energy is obtained by cutting off \(b_0\) near the separate shared components for each fixed pair. The maximum principle gives \(|b_0-b|\le\omega_T^x(\partial S)\) at every exterior point, including the boundary by continuity. Consequently
\[
   \left|\int_0^{2\pi}q(t)(b-b_0)(e^{it})\,dt\right|
               \le2\pi\|q\|_\infty m .
\]
Indeed the circular average of the bounded harmonic hitting probability equals its value at infinity, by inversion.

For clarity, the rest of the bound is uniform in \(S\). The zero extension of \(W\) vanishes on \(B_{1-h}\). The radial energy estimates for the outgoing disk map therefore give \(\|W(1,\cdot)\|_2\le3h\|q\|_2\) and \(\|W\|_{L^2(B)}\le3h^{3/2}\|q\|_2\). They use the variational total itself as test on \(T\) and use only the inner zero disk. Comparing the Green identities for \(W\) and the unit-disk total with harmonic test \(b\), on a free circle decreasing to radius one, yields
\[
 \left|\langle\mu,v\rangle-\int q(t)b(e^{it})\,dt\right|
 \le (15\sqrt{2\pi}+3k^2\sqrt{\pi h})h\|q\|_2.
\]
The shared-wall term vanishes by the boundary data for \(b\). The outer-circle estimate uses the same outgoing-minus-harmonic radial multiplier of norm at most five for every bounded harmonic test on that exterior circle. Finally the unmasked estimate for \(b_0\) costs at most \(2\pi h\sum n^2|q_n|\). It depends only on the exterior map of \(H\) and on \(\operatorname{cap}_{\log}(H)\ge1-h\). The certified bounds \(\|q\|_2<45\) and \(\sum n^2|q_n|<800/\pi\) give (1). [Energy and Fourier multiplier proof](linear-conormal-transfer-in-a-disk-collar.md)

On this interval \(\|q\|_\infty<18\). If the right side of (1) is below \(0.0006\), the 64 ordered disk samples give projective conormal variation strictly exceeding \(4\pi\) on \(\partial H\). The sampling argument applies directly to \(\mu\), since the common field is smooth up to each exposed regular arc and the finitely many exceptional points carry no conormal mass. This contradicts the active-wall budget. [Sampling inequality and certified frequency interval](explicit-single-wave-margin-above-the-disk-dipole.md)

## Angular extent of the shared pieces

Assume \(0<h\le1/8\). Suppose the radial projection of \(S\) lies in a union of \(s\) circular arcs of lengths \(\ell_i\). In the exterior of \(\overline B_{1-h}\), harmonically extend the indicator of these arcs enlarged by \(4h\) at each end, and call the resulting function \(P\). At a point of \(S\) of radius \(r\), its evaluation uses the ordinary circle Poisson density with parameter \(\beta=(1-h)/r\ge1-h\). For \(0<|t|\le\pi\), this density is bounded above by \(\pi h/(4\beta t^2)\), using \(1-\cos t\ge2t^2/\pi^2\). Its mass at angular distance greater than \(4h\) is at most \(\pi/(8\beta)<1/2\). Thus \(P\ge1/2\) on \(S\). By the maximum principle, or by optional stopping in the exterior of the inner disk,
\[
                    m\le 2P(\infty)
                        \le \frac{1}{\pi}\sum_{i=1}^s(\ell_i+8h).       \tag{2}
\]
The use of indicator boundary data can equivalently be justified by continuous majorants with arbitrarily small enlargement. When \(h=0\), \(H=\overline B\) and \(S\) is empty.

Every connected piece of a cover of the true solid lies in a single true material component. Those pieces that meet \(S\) are thus contained in \(S\) and cover it. They lie in the collar \(1-h\le |x|\le1\), even when other true components penetrate deeply into the disk.

Any straight segment lying in this collar has endpoints at angular distance at most \(2\arccos(1-h)\). In fact, if the angle is \(\theta<\pi\) and endpoint radii are \(r_1,r_2\), the segment meets the angular bisector at radius \(2r_1r_2\cos(\theta/2)/(r_1+r_2)\le\cos(\theta/2)\). Antipodal endpoints would force the segment through the origin. A star-shaped piece is consequently covered in radial projection by a single arc of length \(4\arccos(1-h)\le8\sqrt h\), centered at the direction of its star center. The inequality follows from \(1-\cos u=2\sin^2(u/2)\) on this range, or by integration of the derivative of \(\arccos(1-h)\). Equation (2) gives \(m\le 6M\sqrt h\).

For \(k-a\le10^{-33}/M^4\) we have \(k^2-a^2<8\cdot10^{-33}/M^4\), so \(\sqrt h<6.0\cdot10^{-7}/M\). The right side of (1) is then below \(0.00041\). This proves the first assertion.

A disk in the collar has radius at most \(h/2\), by taking its radial diameter. Under the second hypothesis a piece of diameter \(d\) therefore has \(d\le h/(2\tau)\). For any two of its points the chord distance between their radial projections is at most \(d/(1-h)\), since \(|ru-sv|^2=(r-s)^2+rs|u-v|^2\) for unit vectors \(u,v\). The projected piece is covered by an arc of length at most \(\pi d/(1-h)\le2\pi d\), centered at the direction of any chosen point, taking the whole circle if the bound exceeds \(2\pi\). Equation (2) gives \(m\le3Mh/\tau\). For \(k-a\le10^{-22}\tau^2/M^2\) the depth is at most \(1.14\cdot10^{-7}\tau/M\). Since \(\tau\le1/2\), (1) is then below \(0.00027\). This proves the second assertion.

In a sequence of exact collisions approaching \(a\), any star-shaped cover of even just the separately exposed shared components must therefore use at least order \(((kR)^2-a^2)^{-1/4}\) pieces. For pieces with the stated fixed thickness ratio the lower bound has order \(((kR)^2-a^2)^{-1/2}\). The estimates allow both candidates to be disconnected. They leave open configurations whose shared material wraps around a macroscopic arc using increasingly many pieces.

## Perimeter and inward turning without a piece decomposition

Let the true solid have at most \(M\) connected components of arbitrary shapes. There is \(\epsilon(M)>0\) giving the same unrestricted-rival conclusion through \(kR\le a+\epsilon(M)\) if either
\[
   \operatorname{length}(\partial D)\le 9.54R,\qquad
   \sum_{\Gamma\subset\partial D}\int_\Gamma\max(-\kappa,0)\,ds\le1.63.
\]
Curvature is signed with each constituent oriented so its interior is on the left. The more precise cutoffs are any fixed bounds strictly below \((2\pi+2L)R\) and \(L\), respectively, where \(L=(22.341-2\pi)/9.848>1.63056\). The margin here is qualitative and may depend on the chosen bounds. In particular a total absolute curvature ceiling of \(15.82\) alone suffices, without a separate component-count hypothesis. Indeed every Jordan component costs at least \(2\pi\) in absolute curvature, so there are at most two. A connected true solid has a universal margin already. For two components the ceiling gives inward turning at most \((15.82-4\pi)/2<1.63\). [Connected true obstacle with arbitrary rivals](strict-disk-enclosure-gap-against-detached-additions.md)

To prove the cutoffs, use unit scale and suppose a sequence of distinct collisions has \(k_j\to a\). If the rival protrudes beyond the true obstacle, the finite-component screen limit requires limiting total perimeter at least \(4\pi\) and limiting inward turning at least \(2\pi\), in the sense of lower limits. Thus only a rival properly contained in the true obstacle needs attention. In this case \(H_j\) is one entire component of the true solid, and the other true components form \(S_j\). The nested active-wall variation budget is \(2\pi\), so the angular screening inequality gives \(\liminf m_j\ge L/(2\pi)\). [Protrusion costs, Experiment 4](../Schiffer_Ansh/scratchpad/soft-bare-ball-endpoint-shapes.md) · [Nested harmonic screening inequality (1)](complete-harmonic-screening-on-disk-arcs.md)

Let \(s_j\) be the sum of the ordinary polar projection lengths of the separate shared components. Each such projection is a closed circular arc, possibly the full circle. In the Poisson estimate used for (2), enlarge the arcs by \(\sqrt{h_j}\) at each end. The same tail integration now gives \(P\ge1-O(\sqrt{h_j})\) everywhere on \(S_j\). Hence
\[
      2\pi(1-O(\sqrt{h_j}))m_j
                        \le s_j+2M\sqrt{h_j},\qquad
                         \liminf s_j\ge L .
\]
For a shared Jordan solid the angle has a continuous real lift throughout the solid because it avoids the origin and is contractible. Its extrema are attained on the wall since the angle has nonzero gradient. The variation of this lift around the wall is at least twice the oscillation, which is at least twice the length of the projected arc. Since the wall stays at radii at least \(1-h_j\), the sum of the shared perimeters is at least \(2(1-h_j)s_j\). The wall of \(H_j\) surrounds the inner disk and costs at least \(2\pi(1-h_j)\) by its angular winding. Adding these gives the claimed lower limit \(2\pi+2L\) for the true perimeter.

For turning, pass to a subsequence realizing its lower limit and assume the total inward turning is bounded, as otherwise the bound holds immediately. The component count then bounds total absolute curvature. Integration by parts for each arclength parametrization in the unit disk gives \(\operatorname{length}(\Gamma)=-\int\Gamma\cdot\Gamma''\le\int|\kappa|\), providing equicontinuity of constant-speed wall parametrizations on a common parameter circle. Fix the number of components by extraction and take uniform limits separately. Every shared limiting wall lies on the unit circle and has degree zero about the origin. If its periodic lifted angle has oscillation \(w\), the limiting lower bound for its absolute curvature is \(2\pi+2w\). For \(w>0\), inscribe vertices at successive equal angular increments from the minimum to the maximum and back. The two turns at the reversal points are \(\pi\), and with mesh tending to zero the other turns sum to \(2w\). Total curvature bounds every ordered inscribed polygon, also after passage to a uniform limit with nonzero polygon edges. A constant limiting wall retains the prelimit bound \(2\pi\). This is the same polygon argument as in the protrusion estimate above. Signed total curvature is \(2\pi\) on each actual component, so the inward turning of the shared walls costs at least the sum of their lifted oscillations. Under uniform convergence into a shrinking annulus those oscillations converge, by choosing the angle lifts uniformly close, and each prelimit oscillation dominates its projected arc length. Their sum is therefore at least \(L\) in the limit. The active component only adds nonnegative inward turning. This proves the second cutoff.
