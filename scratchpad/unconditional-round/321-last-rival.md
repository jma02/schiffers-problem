# A 99 percent filled circumdisk excludes the last rival through 2.367

Let \(D\) be a bounded regular closed planar sound-soft solid with connected exterior, contained in a closed disk \(B_R\). If
\[
                   kR\le2.367,\qquad |D|\ge0.99\pi R^2,
\]
then every prescribed incident plane wave and its full complex far field determine \(D\) among all bounded regular closed solids with connected exterior. The comparison permits arbitrary rival size, location and component count. The disk can be the minimum enclosing disk. In particular a hypothetical ambiguous native at this scale must leave **more than one percent of its circumdisk free of material**. The uncovered area can be spread over many fluid channels, and the material can be disconnected. The earlier radius-three estimate used missing area \(0.01/k^2\). At \(kR=2.367\) the present tolerance exceeds \(0.176/k^2\). [Earlier missing-area comparison](167-disk-fill.md) · [Interval verifier](321-last-rival.py)

## A support estimate for the true pressure

Scale to \(k=1\) and put \(a=kR\), \(m=|B_a\setminus D|\). Let \(j=j_{0,1}\). Every \(f\in H^1(B_a)\) with nonzero set of area at most \(m\) satisfies
\[
   \int_{B_a}|f|^2\le d_m\int_{B_a}|\nabla f|^2,\qquad
   d_m=\frac{8m}{\pi j^2(1-2m/(\pi a^2))},\qquad m<\pi a^2/2 .       \tag{1}
\]
Identify the disk conformally with the hemisphere of radius \(a\), with length factor \(2/(1+|x|^2/a^2)\) between one and two. Reflect \(|f|\) evenly across the equator. The spherical squared norm is at least twice the planar one, and its Dirichlet energy is at most twice the planar energy. Its nonzero set has spherical area \(s\le8m\). Spherical decreasing rearrangement preserves the squared norm and decreases Dirichlet energy. This functional version follows by spherical isoperimetry and coarea, or by approximation and rearrangement. The rearrangement is supported in a round cap of area \(s\). In tangent-normalized stereographic coordinates the cap has planar radius \(L\) satisfying \(\pi L^2=s/(1-s/(4\pi a^2))\). The conformal length factor there is \(1/(1+|x|^2/(4a^2))\le1\). The planar disk Dirichlet bound \(j^2/L^2\) therefore bounds the spherical cap eigenvalue from below. Combining these estimates and increasing \(s\) to \(8m\) proves (1). There is no trace condition on the rim of the original disk. [Sperner’s spherical Faber–Krahn theorem, reviewed by Ashbaugh and Levine](https://www.numdam.org/item/JEDP_1997____A1_0.pdf)

Let \(U_a\) be the total field of the full centered disk, \(q_a=\partial_r U_a|_{r=a}\), and \(U\) the native total extended by zero on the solid. Write \(E=\int_{B_a}|\nabla U|^2\) and \(g=U|_{\partial B_a}\). Applying the divergence theorem to \((x/a)|U|\), the zero extension and (1) give
\[
             \|g\|_1\le \sqrt m(1+2\sqrt{d_m}/a)\sqrt E.
\]
The exterior difference \(U-U_a\) is outgoing with trace \(g\), so its normal derivative is \(Tg\), for the outgoing circular Dirichlet-to-Neumann map \(T\). Radial decrease of Hankel moduli implies \(\Re\langle Tg,g\rangle\le0\). The interior variational equation gives
\[
        (1-d_m)E\le\Re\langle q_a+Tg,g\rangle
                     \le\|q_a\|_\infty\|g\|_1 .
\]
These identities apply first on strictly containing disks, then by a decreasing-radius limit to wall contact. In particular for \(d_m<1\), \(r>a\), and \(H_n=H_n^{(1)}\),
\[
 |U(r,\theta)-U_a(r,\theta)|
 \le
 \frac{\|q_a\|_\infty}{2\pi a}
 \frac{m(1+2\sqrt{d_m}/a)^2}{1-d_m}
 \sum_{n\in\mathbb Z}\frac{|H_{|n|}(r)|}{|H_{|n|}(a)|}.              \tag{2}
\]
This is the exterior Fourier series with \(|g_n|\le\|g\|_1/(2\pi a)\). The conormal maximum in (2) retains the angular cancellation of the disk field. [Rim estimate and variational limiting argument](167-disk-fill.md)

## Exterior area available to a chamber

Below \(a=2.3006\) use the existing uniform one-wave theorem, which includes its endpoint. For the remaining band the verifier encloses the reference radius by \(294/128\le a\le303/128\). The previous polygon \(Q\) of the 2.367 calculation contains every bounded component \(C\) of \(\{U\ne0\}\) in the connected true exterior, also for regular closed natives with rough walls. Its vertices satisfy \(|x|<9\). These are the only geometric enclosures required. [Uniform lower-radius theorem](315-native-radius.md) · [Bounded-chamber confinement at 2.367](312-rough-recovery.md) · [Polygon](231-list-two.md)

Choose the incident direction as the positive horizontal axis. Partition the reference disk angles \(0\le\theta\le3217/1024\) into 64 equal bins, a slight outward cover of \([0,\pi]\). For each angular bin find a stand-off \(s_i\ge1/2\) such that all points with \(s_i<r-a\le7\) satisfy \(|U_a|>\) the right side of (2). The disk field is even in \(\theta\), and its perturbation bound is uniform in angle. The reflected bins therefore apply to the actual native without assuming its symmetry. Along any protected radial segment the physical pressure is nonzero all the way to \(r=a+7>9\). Such a segment cannot meet the bounded chamber \(C\), since its endpoint is outside \(Q\).

The computation proves \(\|q_a\|_\infty<2.25\) throughout the radius band. It checks the pressure inequality over 59,904 radius, stand-off and angle boxes with outward interval bounds for disk Bessel functions and angular tails. On each angular bin it takes the upper endpoint of the last stand-off cell that could fail, over every radius bin. The resulting rational area calculation gives
\[
 |C\setminus B_a|
 \le \sum_i \Delta\theta_i\big[2(303/128)s_i+s_i^2\big]
 <33.185 .
\]
The radial Hankel kernel is bounded from above at the smallest possible outer radius and largest possible disk radius. The geometric tail uses the adjacent-order recurrence from order 20. This procedure lets the disk comparison fail over a forward sector or near the surface, and charges those points to area instead of requiring a positive margin at every exterior point. [Certified disk functions and box bounds](../soft-disk-2d.md) · [Area verifier](321-last-rival.py)

Since \(|C\cap B_a|\le m<0.177\), any native chamber would have area below \(33.362\). Each nonzero real quadrature of its field is a Dirichlet eigenfunction at one. The two quadratures are independent by continuation to the traveling plane at infinity, so simplicity of the ground state forces either quadrature to change sign. Its positive and negative restrictions each have Rayleigh quotient one, hence area at least \(\pi j^2\) by Faber–Krahn. Their total exceeds \(2\pi(2.4)^2>36.19\), which rules out the chamber.

A rival protruding outside \(D\) would force a bounded nonzero chamber of the native by the variational comparison on the unbounded common exterior. A proper submatch \(K\subsetneq D\) would instead force a chamber of its own inside \(D\setminus K\). Its area would be at least \(2\pi j^2\), larger than the entire true disk. This excludes both possibilities. The one-percent tolerance is a sufficient condition. The unrestricted last-rival question for smaller material fractions stays open. [Rough-wall discrepancy and both nesting orders](314-exterior-phase-volume.md)

Run the verifier from the repository root.

~~~sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/321-last-rival.py
~~~
