# A disk reproduces the measured complex Gaussian scalar of the asymmetric benchmark oval

For the exact outer obstacle, incidence \(e^{16ix_1}\), waist \(p\), and 96 unfiltered receivers of [the eccentric oval experiment](gaussian-beam-nested-ovals.md), there exists a round sound-soft disk of radius **less than \(0.410845\)** with exactly the same complex Gaussian reading. The disk crosses the oval boundary. This bounds the radius to which a location-free scalar exclusion can extend when the competitor may be placed anywhere. The [lower guarantee](gaussian-location-free-disk-bound.md) covers every obstacle fitting in any disk of radius \(0.132855625\).

## The two parameters and uncertainty of the target

Write \(x=16R\) for the disk radius in wavenumber units. Place its center at \(p+(X/16,0)\), and divide both physical scalar readings by \(e^{16ip_x}\). With \(\theta_j=2\pi j/96\) and the original positive normalized weights \(w_j\), the resulting disk scalar is
\[
 B(x,X)=-4i\sum_{j=0}^{95} w_j e^{iX(1-\cos\theta_j)}
 \left[\frac{J_0(x)}{H_0^{(1)}(x)}+
 2\sum_{m\ge1}\frac{J_m(x)}{H_m^{(1)}(x)}\cos(m\theta_j)\right].
\]
Indeed the disk conormal for angular mode \(m\) has coefficient \(-2i\,i^m/(\pi R H_m^{(1)}(x))\) by the Bessel Wronskian. Integrating against the test plane wave gives the stated factor. Translation of the true one-plane-wave illumination produces the displayed phase.

The fixed outer problem has normalized MFS proposal \(6.95992094829-23.57325051999i\) to the shown digits. The physical uncertainty is below \(0.001701\), including the unresolved angular structure. Thus the true scalar lies in the complex disk of radius \(0.011\) about \(b_0=6.95992-23.57326i\), and its magnitude exceeds **24.57753**. The [verifier](gaussian_benchmark_disk_collision.py) recomputes the complex proposal and checks the physical residual for that identical source vector. Its residual estimate uses the analytic-strip and star-shaped stability arguments in [the original benchmark](gaussian-beam-nested-ovals.md). To sharpen the earlier \(0.01033\) uncertainty, apply the exponential trapezoid rule directly to \(f(\theta)\overline{f(\bar\theta)}\). If \(|f|\le M\) on the strip of half-width \(u\), the angular mean of \(|f|^2\) is at most the sampled mean plus \(2M^2/(e^{Nu}-1)\). Take the square root after this bound.

## The disk map covers the entire uncertainty disk

Set \((x_0,X_0)=(6.56152,17.9574)\) and take the rectangle of respective half-widths \(h_1=.012,\ h_2=.12\). For a target \(b\), define a map on this rectangle by
\[
 (x,X)\longmapsto(x,X)-M\,(\Re(B-b),\Im(B-b))^T,\qquad
 M=\begin{pmatrix}.1751&-.4554\\5.2839&-1.3114\end{pmatrix}.
\]
The verifier bounds row by row the sum of the normalized displacement at the center and the weighted row norm of \(I-M DB\) across the rectangle. To cover every \(|b-b_0|\le.011\), it adds \(0.011\) times the Euclidean row norm of \(M\) to the center displacement. Each normalized bound is **below \(0.591\)**. The map therefore takes the rectangle strictly into itself and is a contraction in its scaled maximum norm. As \(M\) is invertible, for every such \(b\) the unique fixed point in the rectangle satisfies \(B(x,X)=b\).

For argument enclosures the calculation bounds \(J_m,Y_m\) from their midpoint values using the radial Bessel equation and Gronwall on \((s\,u,u')\), \(s=\max(1,m/6)\). Its system norm is at most \(s+1\) for this argument range. The exact derivative of \(-4iJ_m/H_m^{(1)}\) is \(-8/[\pi x(H_m^{(1)})^2]\). Angular and radial intervals are subdivided separately. From order 41 onward the verified inequality \(Y_{41}<Y_{40}<-10^{25}\) propagates to geometrically growing absolute values by the recurrence. The Poisson bound \(|J_m|\le(x/2)^m/m!\) then controls the tails for the scalar, its \(x\) derivative, and its \(X\) derivative.

Every disk in the parameter rectangle contains \(z_D(e^{1.625i})\) strictly, whereas it excludes the waist \(p=z_D(e^{2.12i})\). In particular the matching disk and true oval overlap without either being contained in the other.

**What worked.** Varying the disk radius and a translation along the incident axis spans both components of the complex reading. Covering the uncertainty disk gives an exact scalar coincidence despite the finite numerical accuracy of the outer scattering solve.

**What failed.** This family does not supply a nested equal-scalar competitor for the actual reference. It only obstructs a universal exclusion when the competitor's location relative to the oval is unrestricted. Equality here is for the one selected Gaussian scalar.
