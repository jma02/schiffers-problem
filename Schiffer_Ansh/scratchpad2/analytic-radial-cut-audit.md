# Thirty-two thin exterior cuts in a nearly full analytic obstacle

For the reference radius
\[
 r(\theta)=1-\frac{31}{32}
 \frac{\epsilon(1+\cos32\theta)}
 {2[\epsilon+(1-\cos32\theta)(2+\cos\theta+\tfrac13\sin2\theta)]},
\]
the proposed \(k\in[7.99,8.01]\) all-rival theorem and filled-Hausdorff tolerance \(10^{-18}\) pass. Two wider safe choices of parameters also follow.

| \(\epsilon\) | Hausdorff radius about this one fixed reference | Upper bound on the reference's missing fraction of disk area |
|---|---:|---:|
| \(10^{-24}\) | \(5\cdot10^{-17}\) | \(1.68\cdot10^{-12}\) |
| \(10^{-19}\) | \(2\cdot10^{-14}\) | \(5.4\cdot10^{-10}\) |

Let \(W\) be the filled reference and \(W'\) any admissible \(C^2\) Jordan solid in the indicated neighborhood. All conclusions are uniform in the single prescribed incident direction. Put \(c(\theta)=2+\cos\theta+\sin(2\theta)/3\), so \(2/3\le c\le10/3\). The denominator is positive on the real circle and \(1/32\le r\le1\), giving a real analytic simple boundary.

**Closeness to the disk and area.** Any disk point can change its polar angle by at most \(10^{-7}\) to have angular distance at least \(10^{-7}\) from each cut center \(2\pi j/32\). For such an angle \(1-\cos(32\theta)\ge2(32\cdot10^{-7})^2/\pi^2\), by reducing to the nearest center and using \(1-\cos t\ge2t^2/\pi^2\) on \([-\pi,\pi]\). If necessary shorten the new radial coordinate to \(r(\theta)\). These two motions have total length less than \(1.0001\cdot10^{-7}\) for the first row and \(1.73\cdot10^{-7}\) for the second. Even after adding the displayed perturbation radii the filled distance to the unit disk is below \(2.5\cdot10^{-7}\), so the [quantitative exterior theorem](marked-disk-eight-band.md) puts every equal-data rival inside \(W'\).

With \(g=1-r\), the missing area fraction is \((2\pi)^{-1}\int (2g-g^2)\,d\theta\). Bounding \(g\) by \((31/32)\epsilon/[\epsilon+(2/3)(1-\cos32\theta)]\), and integrating the reciprocal by the usual tangent-half-angle substitution, gives the sharper bound \((31/16)\sqrt{\epsilon/(\epsilon+4/3)}\) in the table. The area assertions concern the specified analytic reference. An arbitrary nearby filled material need not inherit its area.

**The rays remain outside every neighbor.** If a point at radius at least \(a=.04\) on one center ray is within the claimed distance \(\eta\) of \(W\), the nearby reference point must have radius at least \(a-\eta\) and angular separation at most \(\arcsin(\eta/a)\). This is below \(1.26\cdot10^{-15}\) for row one and \(5.1\cdot10^{-13}\) for row two. Substitution of \(1-\cos(32t)\le(32t)^2/2\) and \(c\le10/3\) in the radius formula gives \(r<.034\) and \(r<.036\), respectively. Both contradict \(r\ge a-\eta\). For the originally proposed narrower radius \(10^{-18}\) the bound \(|t|\le10^{-16}\) already gives \(r<.032\).

**The Dirichlet energy.** Extend a test \(u\in H^1_0((W')^\circ)\) by zero, with full energy \(I\). For \(r>a\) its angular slices vanish on 32 equally spaced rays. Dirichlet Poincaré on the arcs gives
\[
 \int_{r>a}|u|^2\le4(1+\eta)^2 I/32^2 .
\]
First take smooth compactly supported tests; \(W'\subset B_{1+\eta}\), and density yields the inequality generally. With a cutoff equal to one on \(B_a\), tapering linearly to zero on \(B_{2a}\), use \(\lambda_1(B_{2a})=j_{0,1}^2/(4a^2)>1/a^2\). The product rule and squared triangle bound give \(\int_{B_a}|u|^2\le2a^2 I+2\int_{r>a}|u|^2\). Summation gives \(\|u\|_2^2\le[2a^2+12(1+\eta)^2/32^2] I\), where the coefficient is below \(0.014919<1/8.01^2\). A proper buried rival would yield a nonzero Dirichlet quadrature at \(k^2\) in a subdomain of \(W'\), impossible. A properly contained rival touching the outer rim is excluded by nested same-side contact. This gives full uniqueness for every stated neighbor, including when its wall is analytic.

**Asymmetry.** The 32 points with \(\cos32\theta=-1\) are at radius one. They include an antipodal pair and give the unique minimal enclosing disk centered at zero. Any isometry of \(W\) therefore fixes the origin and permutes the 32 radial minima, so it is a symmetry of their regular polygon. Away from extrema this forces invariance of \(c(\theta)\) by the explicit formula. Its degree-one cosine removes every nontrivial rotation and leaves only reflection in the horizontal axis; the degree-two sine removes that reflection.

**A wider robust neighborhood.** Another analytic reference admits filled-Hausdorff radius \(1.9\cdot10^{-9}\) and has area \(>(1-1.7\cdot10^{-6})\pi\). Put \(b=(32\cdot10^{-7})^2/2\) and replace the reference radius by
\[
  1-\frac{31}{32}\,\frac{1+\cos32\theta}
     {2\left[1+c(\theta)((1-\cos32\theta)/b)^{32}\right]} .
\]
Within \(5\cdot10^{-8}\) radians of a cut the ratio to \(b\) is at most \(1/4\), so \(r<.032\). The angle necessary to come within \(1.9\cdot10^{-9}\) of a point of that ray at radius \(a\) or more is smaller than \(5\cdot10^{-8}\). At angular distance at least \(1.6\cdot10^{-7}\) from every cut the ratio is greater than 2.55, by cosine monotonicity on the reduced angle interval and \(1-\cos t\ge t^2/2-t^4/24\) at \(t=32(1.6\cdot10^{-7})\). Thus \(1-r\le1.5/2.55^{32}<2\cdot10^{-13}\) there. Rotating a point through at most \(1.6\cdot10^{-7}\) and shortening it as needed proves that this entire neighborhood stays within the disk's containment tolerance. The fraction of angles not subject to the last radius bound is at most \(64(1.6\cdot10^{-7})/(2\pi)\), giving the stated area. The 32 absent rays, energy argument and proof of asymmetry apply without any changes in their constants.

**What worked.** The area deficit tends to zero while all 32 complementary rays extend almost to the origin. The quantitative exterior estimate uses their reference's proximity as a filled solid, and the angular energy excludes the entire buried class. **Where this improves earlier examples.** The [folded-wall example](folded-wall-audit.md) made Dirichlet eigenvalues large using material area tending to zero. The [radial-gap estimates](angular-gap-radial-spectrum.md) used angular barriers supplied by particular rivals. Here the inaccessible rays belong to the true geometry, survive a specified perturbation, and allow the true reference to occupy nearly the full disk. The eigenvalue estimate uses those rays and does not give the same conclusion for the circular disk at this frequency by itself.
