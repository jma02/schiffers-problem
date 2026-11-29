# One real ray to a nonanalytic native face

Both two-inward-face geometries are excluded for exact insertion of the specified exponential-curvature oval. The direction is the physical ray
\[
 \theta_* =33.4^\circ-0.016\text{ radians}=32.4832675\ldots^\circ.
\]
At its first native face the physical wall is \(C^3\) and has a nonzero fourth-derivative jump. A Dirichlet eigenfunction of the central oval, continued along the ray, is real analytic across this point. The argument covers the baseline and the five-control fitted records over the same coefficient box, scales \([0.995,0.997]\), rotations \([0.7319,0.7322]\) and exact closure as the parameter-barrier certificate.

| Native host | Enclosure of physical first contact |
| --- | ---: |
| Baseline | [1.7095134, 1.7095298] |
| Fitted | [1.7171936, 1.7172110] |

## The native seam

For the small native sector, put \(I=1.771267921197018\), \(L=(21-I)/2\), \(H=40^\circ-.44\), and let \(u\) denote the original radius. For \(I\le u\le I+10^{-5}\) the inclination changes used farther out vanish, and the old radial cutoff \(\chi\) is linear. The inner face at the specified physical angle before radial shifts satisfies
\[
 (1-(u-I)/L)^{80}
 +\left[\frac{\theta_*-40^\circ}{H+\chi(u)\,x_{15}}\right]^{80}=1.
\]
At \(u=I\) the second term is strictly positive. At \(I+10^{-5}\) the sum is strictly less than one. The derivative of the first term is below \(-7\), whereas the absolute derivative of the second term is below one. Thus the first radius is a simple root and varies analytically with angle. The large sector misses this angular neighborhood. The old radial displacement \(u\mapsto u+\chi(u)D(\theta)\) is increasing at fixed physical angle, and the final radial displacement preserves that ordering. The base radius of the face is less than 1.94, where the cutoff for the final displacement equals one.

Near \(\theta_*\) the second inward face is inactive. On the side toward \(33.4^\circ\), the first displacement equals \(-0.111\). On the other side its difference from that constant starts with \(35(0.111)[(\theta_*-\theta)/(.115-.016)]^4\). All preceding contributions to the radial graph are analytic here. The jump in the fourth derivative therefore has absolute value \(840(0.111)/(.115-.016)^4\).

## A holomorphic Schwarz branch along the real ray

Work in unscaled, unrotated insert coordinates. If \(\alpha\) is the applied rotation, put \(e=\exp(i(\theta_*-\alpha))\). There is a unique launch point \(z_0\) on the strictly convex insert in this direction. Its outward normal parameter is \(t_0=e^{i\nu}\), with \(-0.1780<\nu<-0.17730\). The interval signs of \(\Im[z(e^{i\nu})/e]\) at the two endpoints give existence. Strict convexity and positive support make the polar angle monotone in the normal angle. The anchor is enclosed using the Laurent-series remainder for \(\rho=e^q\).

Follow the inverse branch for \(z=z_0+se\) and track the conjugate companion:
\[
 t'=e e^{-q(t)},\qquad
 V'= -\bar e/\bar t^{\,2},\qquad
 V(0)=0,\qquad \overline{w(t)}=z_0+V .
\]
Here \(s\) measures unscaled physical distance. Interval Taylor steps give existence up to \(s=0.709\), beyond both native seams even at the smallest admitted scale. The physical endpoint radius exceeds 1.7200641. In each of 1,000 steps an a priori complex enclosure and the speed bound \(|t'|<16\) establish existence over the full step. The endpoint enclosure uses \(t''=-q'(t)(t')^2\) and \(t'''=[2q'(t)^2-q''(t)](t')^3\).

The oval contains the open radius-0.8 disk tangent at \(z_0\) with center \(z_0-0.8t_0\). Indeed its curvature radius exceeds \(e^{-.192}>0.8\), and its support function minus 0.8 defines the convex inner parallel curve; adding the disk recovers the original support. Along the entire ray the interval bound is
\[
 \tfrac12\frac{d}{ds}|0.8t_0+V(s)|^2 < -0.0583 .
\]
The companion is thus strictly inside the central oval at every positive step, with equality only at launch. Since \(z'(t)=e^q\) never vanishes, this lift provides a holomorphic local Schwarz graph \(w=S(z)\) on overlapping neighborhoods of the entire segment.

## Why this excludes silence

For a real interior eigenfunction, its two characteristic data are conjugate to one another after subtracting half the value at the origin. The real analytic Dirichlet wall gives an initial analytic collar. Green representation on a slightly larger real contour inside this collar initializes the characteristic data throughout a neighborhood of the closed oval. With \(K=k^2/4\), write the field as \(Tf(z,w)+Tg(w,z)\), where
\[
 Tf(z,w)=f(z)-Kw\int_0^z f(v)\,{}_0F_1(2;-Kw(z-v))\,dv .
\]
The identity follows by termwise integration, or by solving the characteristic Goursat problem. On the Schwarz graph the field is zero. Split the displayed integral at \(z_0\). All terms except the integral of \(f\) along \([z_0,z]\) involve known interior data, since \(S(z)\) stays in the conjugate oval after launch. This gives a linear Volterra equation of the second kind for \(f\) on a thin neighborhood of the straight segment. Its holomorphic kernel has a convergent iterated-integral series by the factorial bound. Conjugating extends \(g\) along the reflected segment. The same representation now gives a real analytic mode across the *physical* first wall point.

If insertion were silent, choose a nonzero real quadrature of the native field. Its interior restriction is a Dirichlet eigenfunction. Continuation agrees with the native quadrature on the connected fluid side of the first face, so both neighboring arcs of this face have zero trace. A regular zero arc of a real analytic Helmholtz field is analytic. At a singular zero, the leading homogeneous harmonic polynomial has distinct real tangent lines. In the blowup chart for a fixed tangent the root is simple, giving a single analytic nodal branch with that tangent. A single \(C^3\) arc with the displayed fourth-derivative jump cannot be contained in either kind of zero. This proves the exclusion without assigning an exterior value to a truncated dipole trial.

~~~sh
python scratchpad/counterexample_inward_eigenmode_seam.py
~~~
