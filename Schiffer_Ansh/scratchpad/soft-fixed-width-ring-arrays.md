# Fixed-width three-dimensional rings, axial incidence and actual phase cancellation

All obstacles studied here are bounded in three-dimensional space. The competitors in the inverse statements are arbitrary admissible sound-soft solids, without symmetry, size, connectivity of the solid, or containment in a tube. Scale the wave number to one, put \(G(x)=e^{i|x|}/(4\pi|x|)\), \(Y(x)=e^{-|x|}/(4\pi|x|)\), and let \(\Gamma_R\) be the radius-\(R\) circle in \(z=0\) centered on the \(z\)-axis.

## Experiment 1. A continuous ring integral with a bound independent of its radius

For the radius-\(s\) circle at any height, put \(D=\operatorname{dist}(x,\Gamma_s)\). For \(D>0\),
\[
       \left|\int_{\Gamma_s}G(x-y)\,d\ell_y\right|
                \le C\big(1+\log^+(1/D)\big)
\]
with one absolute constant for all \(s>0\) and \(x\in\mathbb R^3\). By contrast the corresponding absolute integral can grow logarithmically with \(s\) even at fixed positive \(D\).

Let \(\rho\) be the cylindrical radius of \(x\), and parametrize the circle by arclength \(t=s\theta\), \(|t|\le\pi s\), with zero at a nearest point. Then
\[
             r(t)^2=D^2+4\rho s\sin^2(t/(2s)).
\]
If \(D\ge s/10\), the absolute integral of \(1/r\) is at most \(20\pi\). Assume \(D<s/10\), so \(9s/10<\rho<11s/10\). Also \(r(t)\asymp\sqrt{D^2+t^2}\) on the whole parameter interval, by the sine bounds on a half period. On \(|t|\ge s/5\) use the absolute estimate \(C/s\) over length \(O(s)\). On \(|t|\le\max(1,10D)\) its absolute integral is bounded by \(C(1+\log^+(1/D))\); when \(10D\ge1\) this follows by scaling \(t\) with \(D\).

It remains to consider \(\max(1,10D)\le |t|\le s/5\). On positive \(t\) one has
\[
 r'(t)=\sqrt{\rho/s}\cos(t/(2s))\,
             \frac{2\sqrt{\rho s}\sin(t/(2s))}{r(t)}
                \ge c>0 .
\]
The derivative is monotone on at most two intervals. Indeed the sign of \(r''\) is the sign of \(D^2(1-2v)-4\rho s\,v^2\), where \(v=\sin^2(t/(2s))\). This decreases in \(v\) on the positive interval. Integration by parts in \(\int e^{ir(t)}r(t)^{-1}dt\) on each such interval is uniform: the boundary term is bounded and the amplitude \(1/(r r')\) has bounded variation, since both factors are bounded monotone there and \(r\ge c\). Negative \(t\) gives the identical estimate. This proves the displayed bound. The case \(\rho=0\) was included in the first absolute estimate.

For the positive Yukawa potential of the unnormalized arclength measure \(\lambda_R\) on \(\Gamma_R\), the complementary bound is
\[
 (Y*\lambda_R)(x)\le C e^{-D_R/2}
                         (1+\log^+(1/D_R)),\qquad D_R=\operatorname{dist}(x,\Gamma_R)>0 .
\]
One can use the same arclength split. If \(D_R\ge R/10\), its absolute integral is \(O(e^{-D_R})\). Otherwise \(r(t)\asymp\sqrt{D_R^2+t^2}\), and factoring \(e^{-D_R/2}\) leaves the integrable tail \(e^{-c|t|}/r(t)\) and the stated local logarithm.

For \(R\ge1,\ b\le1/4,\ D_R\le b\) there is also a uniform lower bound \((Y*\lambda_R)(x)\ge c\log(1/b)\). Walk along the circle from its nearest point for arclength \(0\le t\le1/2\). Since \(r(t)\le b+t\), the integral is at least \(e^{-3/4}(4\pi)^{-1}\int_0^{1/2}(b+t)^{-1}dt\). Points on the source circle itself have infinite potential, which only improves this lower bound.

**What worked.** The oscillatory phase has a nonzero monotone derivative on the only arclength range that could produce growth with the ring radius. **Where it stops.** The estimate controls the angular integral before taking its modulus. An arbitrary azimuth-dependent source cannot be inserted into it.

## Experiment 2. One wave identifies arbitrary rotationally invariant solids in an arbitrarily long circular tube

There is an absolute \(b_0>0\) such that the following holds. Let \(R\ge1\) and let an admissible soft obstacle \(K\) be contained in \(\{D_R\le b\}\), \(0<b<b_0\), and be invariant under all rotations around the \(z\)-axis. One travelling wave along the \(z\)-axis determines \(K\) among every admissible soft rival. The major radius has no upper bound and the minor radius can be held fixed as \(R\to\infty\). A full solid torus with round or smooth noncircular generating cross-section is an example. Multiple cross-sectional components are permitted. In physical units the hypotheses are \(kR_{\rm phys}\ge1,\ kb_{\rm phys}<b_0\).

On the invariant subspace of \(C(\partial K)\), let \(V[f]\) solve \((1-\Delta)V=0\) on both sides of the wall with common trace \(f\) and decay at infinity. Its compactly supported charge is \(\sigma=(1-\Delta)V\), and its exact outgoing field is \(V+2G*V\). The rotation invariance of the static lift follows from uniqueness. Put
\[
             P(x)=\frac{(Y*\lambda_R)(x)}{c\log(1/b)}
\]
with the lower-bound constant of Experiment 1. This is a positive Yukawa supersolution on the entire space, at least one on the actual obstacle. The comparison bound \(|V[f]|\le\|f\|_\infty P\) follows in the interior and exterior by rotating real parts. If the source circle lies in a free region, excise a sufficiently thin tube around it first: its potential tends uniformly to infinity at the circle for this fixed \(R\), while the actual lift is bounded. Then let the excised tube shrink to zero. All estimates on the resulting lift are uniform in \(R\).

Because the lift is independent of azimuth, cylindrical coordinates give
\[
   (G*V)(x)=\int_0^\infty\int_{\mathbb R}
       V(s,z)\left[\int_{\Gamma_s(z)}G(x-y)\,d\ell_y\right]dz\,ds .
\]
For each fixed compact actual solid the original integral converges absolutely by Yukawa decay, so this regrouping is legitimate. Put \(x'=(\rho_x,z_x)\), \(y'=(s,z)\), \(c'=(R,0)\) in the meridian half-plane. Experiment 1 and the Yukawa comparison yield
\[
 |(G*V)(x)|\le \frac{C\|f\|_\infty}{\log(1/b)}
 \int_{\mathbb R^2}
      (1+\log^+(1/|x'-y'|))\,
      e^{-|y'-c'|/2}(1+\log^+(1/|y'-c'|))\,dy'
 \le \frac{C'\|f\|_\infty}{\log(1/b)} .
\]
For the second inequality the constant part uses the integrable exponential weight. The translated compactly supported logarithm belongs to \(L^2(\mathbb R^2)\), as does the remaining exponential-logarithmic factor, so Cauchy–Schwarz is uniform in both centers. The exceptional coincidence \(s=\rho_x,z=z_x\) has zero meridional area.

Choose \(b_0<1/4\) so the norm of \(2G*V\) in the preceding sup estimate is less than \(1/8\) for a unit trace, and so \(\sup_{D_R\ge1/2}P<1/2\) by Experiment 1. Inverting \(f+(2G*V[f])|_{\partial K}=-I\) in the invariant continuous space gives \(\|f\|_\infty\le8/7\). This is allowed because the incident plane wave is itself rotation invariant. The constructed radiating correction is physical by exterior Dirichlet uniqueness. For any \(D_R>1/2\), its modulus is at most \((8/7)(1/2+1/8)=5/7\).

The exterior of the closed radius-\(1/2\) tube around \(\Gamma_R\) is connected since it is the exterior of a solid torus with \(R>1/2\). It is accessible from infinity through nonzero true field. An equal-data rival cannot first meet such a path at its zero wall. Any bounded discrepancy is therefore contained in that tube. Its \(z\)-width is at most one, giving \(\lambda_1^D\ge\pi^2>1\) by the one-directional slab Poincaré inequality. This excludes the nonzero Helmholtz Dirichlet discrepancy mode and proves uniqueness. [Discrepancy lemma](finitely-many.md)

**What worked.** The positive static comparison supplies a meridional source bound while the symmetry of the actual field preserves genuine three-dimensional Helmholtz cancellation around the full ring. The proof needs no control of the rival's symmetries. **Where it stops.** A tilted incidence on the same fixed ring need not yield an invariant physical boundary trace; those angular modes are not controlled here.

## Experiment 3. Why fixed oblique incidence alone does not remove the logarithmic sum in a straight chain

Let fixed identical small soft balls of radius \(a\) have centers \(j\ell e_z,\ j=1,\ldots,N\). Consider the actual isolated-scatterer fields of the first multiple-scattering step for the prescribed plane wave \(I=e^{id\cdot x}\). At the open end \(x=0\), the incident wave on the \(j\)-th ball has translation phase \(e^{id_z j\ell}\). Its isolated outgoing field there is
\[
      e^{id_z j\ell}
       \left\{F_a(-e_z;d)\frac{e^{ij\ell}}{j\ell}
                                     +O_{a,\ell}(j^{-2})\right\}.
\]
This uses the exact large-distance expansion of the field of the fixed sphere. For every sufficiently small fixed \(a>0\), \(F_a(-e_z;d)\ne0\), uniformly in directions. Indeed its constant angular mode has amplitude \(-e^{-ia}\sin a=-a+O(a^2)\) in the convention \(w=e^{ir}F/r+O(r^{-2})\); the remaining spherical modes contribute \(O(a^3)\) uniformly by the small-argument spherical Bessel series. [Spherical partial-wave expansion](separated-components.md)

For any fixed nonaxial \(d\), choose \(\ell\) so \(\ell(1+d_z)\in2\pi\mathbb Z\), and make \(a<\ell/10\). The first physical iterate at the open end is \(F_a(-e_z;d)\log N/\ell+O_{a,\ell}(1)\). At the opposite end the corresponding phase increments are \(\ell(1-d_z)\). If the respective increment avoids \(2\pi\mathbb Z\), the endpoint sum is uniformly bounded instead, by partial summation of the geometric progression against \(1/j\). These are statements about actual isolated Dirichlet fields under the stated plane incidence, rather than about freely chosen signs of hypothetical sources.

**What worked.** Exact phase matching gives a sharp physical-input obstruction to any argument claiming uniformly small first interaction at every spacing. **Where it stops.** The logarithm is in the first coupled-scattering iteration. A fully resummed true chain need not have the same growth, and this calculation does not give a pair of indistinguishable obstacles.

## Experiment 4. Bounded discrete rings of arbitrarily many rotated cells at fixed spacing

Fix the dimensionless arclength spacing \(\ell>0\) with \(\ell\notin2\pi\mathbb Z\). For every \(n\ge3\) put \(R=n\ell/(2\pi)\), \(c_0=(R,0,0)\), and let \(Q_j\) rotate about the \(z\)-axis by \(2\pi j/n\). There is \(a_0(\ell)>0\), independent of \(n\), such that the following holds. The true solid consists of \(Q_jK_0\), \(0\le j<n\), with an arbitrary admissible smooth cell \(K_0\subset\overline B_a(c_0)\), \(0<a<a_0(\ell)\). A single plane wave incident along the \(z\)-axis determines this array among all admissible sound-soft rivals. The cell itself need not have any symmetry and may contain multiple components. Both \(ka_{\rm phys}=a\) and \(k\ell_{\rm phys}=\ell\) can stay fixed while the ring grows indefinitely.

Here is the uniform discrete estimate underpinning the coupled physical system. At a point \(x\), choose a nearest **center** \(Q_{j_0}c_0\); for zero cylindrical radius break the tie arbitrarily. For \(y\in B_{2a}(c_0)\),
\[
 K_x(y)=\sum_{\substack{0\le j<n\\j\ne j_0}}G(x-Q_jy),
 \qquad |K_x(y)|+|\nabla_yK_x(y)|\le C_\ell .
\]
The bound is uniform in \(x,n,y\) whenever \(a/\ell\) is sufficiently small depending only on the phase gap \(\operatorname{dist}(\ell,2\pi\mathbb Z)\) and \(\ell\). Also \(\Delta_y K_x=-K_x\) exactly on this ball. We supply details because controlling only the kernel at the nominal centers would not justify arbitrary smooth cell contents.

Put \(h=2\pi/n=\ell/R\), let \(s,\rho\) be the radii of \(y,x\), let \(D^2=(s-\rho)^2+(y_z-x_z)^2\), and write \(r_j^2=D^2+4\rho s\sin^2(\theta_j/2)\) with \(\theta_j=jh+\arg y-\arg x\) taken in \([-\pi,\pi]\). If \(D\ge\varepsilon R\) for fixed \(\varepsilon>0\), all terms and their first derivatives have absolute sum \(O_{\varepsilon,\ell}(1)\) since \(n/R=2\pi/\ell,\ R\ge3\ell/(2\pi)\). Otherwise \(s/R,\rho/R\) are within \(O(\varepsilon+a/R)\) of one. By taking \(a/\ell\) small, \(|\arg y|\le h/8\). For each nonomitted index its angular distance from \(\arg x-\arg y\) is at least \((m-5/8)h\), where \(m\ge1\) is its cyclic index distance from \(j_0\). Thus \(r_j\ge c_\ell\max(D,m\ell)\). This also proves that the permitted sums and their source derivatives are nonsingular.

Split the angular range once \(\varepsilon\) and a large \(M\) have been fixed. On \(|\theta_j|\ge\varepsilon\) the absolute sum is bounded as in the first case. In \(|R\theta_j|\le M D+\ell\) the same is true: if \(D\ge\ell\) there are \(O_M(D/\ell)\) terms of size \(O_\ell(1/D)\), while for \(D<\ell\) only \(O_M(1)\) nonomitted terms of size \(O_\ell(1)\) occur. First source derivatives satisfy the same bounds there, since \(r_j\ge c\ell\) for the nonomitted terms.

On the remaining part of the positive angular interval treat the index \(j\) as continuous on each unwrap of the circle. Its phase derivative is
\[
        r'_j=h\sqrt{\rho s}\cos(\theta_j/2)
          \frac{2\sqrt{\rho s}\sin(\theta_j/2)}{r_j}.
\]
By making \(\varepsilon,a/\ell\) small and \(M\) large this is uniformly within \(\tfrac14\operatorname{dist}(\ell,2\pi\mathbb Z)\) of \(\ell\). The derivative is monotone on at most two subintervals by the second-derivative calculation in Experiment 1. The negative half has derivative near \(-\ell\). Endpoint terms formed by splitting continuous intervals can be removed at bounded cost. On each remaining interval all partial sums of \(e^{ir_j}\) are \(O_\ell(1)\): the increments \(\delta_j=r_{j+1}-r_j\) are monotone in a fixed compact interval disjoint from \(2\pi\mathbb Z\). Sum the identity \(e^{ir_j}=(e^{ir_j}-e^{ir_{j+1}})/(1-e^{i\delta_j})\); the denominators' reciprocals have bounded total variation on that interval.

To apply summation by parts, the scalar amplitude \(1/(4\pi r_j)\) has bounded variation there. A first source derivative has the vector amplitude \(-(i-1/r_j)Q_j^T(x-Q_jy)/(4\pi r_j^2)\). In terms of the unit direction \(v_j=(x-Q_jy)/r_j\), the continuous derivatives satisfy \(|r'_j|\le C\ell,\ |v'_j|\le C\ell/r_j,\ |\partial_j Q_j|\le h\). Thus the amplitude derivative is bounded by \(C_\ell(\ell/r_j^2+h/r_j)\) for \(r_j\ge c\ell\). Its integral over each such interval is uniformly bounded, since \(r_j\gtrsim\ell\) times index distance from the closest angle, \(\sum_{m\ge1}m^{-2}<\infty\), and \(n^{-1}\sum_{m\le n}m^{-1}\) is bounded. This proves the discrete estimate for the derivative too.

Use a static *Newton* lift \(V[f]\) on just the seed cell with trace \(f\in C(\partial K_0)\). Its distributional charge is \(\sigma=-\Delta V\), and \(|V|\le\|f\|_\infty p_{K_0}\le\|f\|_\infty\). For \(g=G-1/(4\pi r)\), the seed radiating correction obeys \(\|g*\sigma\|_\infty\le C a\|f\|_\infty\) for \(a\le1\). Indeed test \(\sigma\) by \(g(x-\cdot)\) times a bump equal to one near \(\overline B_a(c_0)\), supported in \(B_{2a}(c_0)\), with integrals of \(|\Delta\chi|,|\nabla\chi|,\chi\) of orders \(a,a^2,a^3\). Integrate by parts onto the test: \(g,\nabla g\) are bounded, \(\Delta g=-G\), and the ball integral of \(1/|x-y|\) is \(O(a^2)\). [Continuous-trace cutoff justification](soft-capacitary-clouds.md)

For the off-nearest cells, test this same charge by \(K_x(y)\chi(y)\). The discrete derivative estimate and \(\Delta K_x=-K_x\) give \(|\langle\sigma,K_x\rangle|\le C_\ell a\|f\|_\infty\). Under axial illumination the unknown on every cell is the rotated copy of the seed trace, so the coupled physical trace equation on the seed is the identity plus the small seed correction and the off-nearest operator. At its boundary the omitted cell is exactly the seed. For small \(a\) its inverse has norm less than two, giving the exact radiating field by summing the genuinely rotated physical sources; the enforced trace on each cell is zero.

At any point outside all \(\overline B_{8a}(Q_jc_0)\) use the nearest cell as the seed for this estimate, rotating coordinates. Its static potential is at most \(\|f\|_\infty/8\) by \(p_{K_0}\le p_{\overline B_a(c_0)}\); its dynamic difference and the other cells together are at most \(C_\ell a\|f\|_\infty\). On reducing \(a_0(\ell)\) the scattered magnitude is strictly less than one everywhere outside these balls. The balls are disjoint, because the minimal chord distance is \(2R\sin(\pi/n)\ge2\ell/\pi\). Their exterior is connected. Each possible discrepancy therefore lies in one ball of radius \(8a<\pi\), whose first Dirichlet eigenvalue exceeds one. This proves the claimed all-rival result.

**What worked.** Exact cyclic covariance reduces the physical multiple scattering to one boundary trace, and the nonresonant arclength spacing cancels the potential logarithmic growth uniformly at arbitrary exterior observation points. **Where it stops.** The phase gap is a hypothesis. Neither the bound nor the theorem here covers the integer-wavelength spacings or unrelated cells along a general open straight chain.

## Experiment 5. Connected corrugated tori with only finite cyclic symmetry

Fix \(\ell>0\) with \(\ell\notin2\pi\mathbb Z\). Take \(R=n\ell/(2\pi)\ge1\) and suppose the *entire* actual soft solid in \(\{D_R\le b\}\) is invariant under rotation by \(2\pi/n\). It can be connected across successive angular cells, have an arbitrary smooth repeating corrugation, fill a complete toroidal band, or be disconnected. There is \(b_0(\ell)>0\) such that for \(b<b_0(\ell)\) a single axial plane wave identifies it against every admissible sound-soft rival, uniformly in \(n\). Here the arclength period is fixed at a nonresonant value, but neither the number of periods nor the total length is bounded.

Use the Yukawa comparison \(P\) in Experiment 2 for the entire obstacle. For any cyclic-invariant continuous boundary function, its static lift \(V\) is cyclic-invariant and obeys the same pointwise envelope. Fold its outgoing convolution onto one angular period. For a fixed source meridional pair \((s,z)\) define
\[
 B(x;s,z)=\int_{\text{one period}}
    \left|\sum_{j=0}^{n-1}G\big(x-Q_j(s\cos\theta,s\sin\theta,z)\big)\right|
                 s\,d\theta .
\]
We claim \(B(x;s,z)\le C_\ell(1+\log^+(1/D))\) when \(|s-R|\le\varepsilon R\), with \(D=|(s,z)-(\rho_x,z_x)|\) and \(\varepsilon>0\) sufficiently small depending only on the gap for \(\ell\).

For any given source angle, omit the rotated source nearest in angle to the observation point; this may now be selected separately at every integration point. The off-nearest scalar-sum proof in Experiment 4 applies whenever \(s/R\) is in the indicated interval. The small seed-angle assumption in that proof served only to keep one *fixed* index excluded on a neighborhood when differentiating; here the nearest index is selected directly and no source derivatives are taken. The integral of the off-nearest bound is \(O_\ell(1)\) since the arclength of the period is \(2\pi s/n=O(\ell)\). For the single omitted term, its relative angle sweeps exactly the centered angular period \([-\pi/n,\pi/n]\) as the source angle varies, modulo endpoints. If \(D\ge s/10\) the absolute bound follows immediately. Otherwise its integral is at most \(C\int_0^{C\ell}(D^2+t^2)^{-1/2}dt\) by the chord estimate of Experiment 1. This proves the claim.

For the complementary source radii, \(|s-R|>\varepsilon R\), use the absolute integral over the entire circle:
\[
   B(x;s,z)\le\int_{\Gamma_s(z)}|G(x-y)|d\ell_y
        \le C\big(1+\log(2+s)+\log^+(1/D)\big).
\]
Indeed for \(D<s/10\) the chord bound gives \(C\operatorname{arsinh}(Cs/D)\), and for \(D\ge s/10\) the integral is bounded. In this tail \(D_R(y)=|(s,z)-(R,0)|>\varepsilon R\), so \(s\le R+D_R(y)\le (1+1/\varepsilon)D_R(y)\). The additional logarithm of \(s\) is absorbed by half the exponential decay of \(Y*\lambda_R\).

On the folded cell the absolute outgoing convolution is now bounded by \(\int B(x;s,z)\sup_\theta|V(s,\theta,z)|\,ds\,dz\). The two estimates and the meridian logarithm integral from Experiment 2 give \(\|G*V\|_\infty\le C_\ell\|f\|_\infty/\log(1/b)\). Choose \(b_0(\ell)\) to make this a small trace perturbation. The static lift itself is uniformly small on \(D_R>1/2\) by the unchanged Yukawa comparison. Inverting on cyclic-invariant continuous traces yields nonzero true total throughout the connected exterior of the fixed transverse tube. The slab argument of Experiment 2 excludes every discrepancy.

There is uniformity even when the arclength period tends to zero. Fix \(\ell_*<2\pi\); then \(b_0\) can be chosen for **all** \(0<2\pi R/n\le\ell_*\) at once. In the near-ring meridional range integrate absolutely over the full local arc \(|R\theta|\le MD+1\) after folding, instead of just the nearest term. Its bound is again \(C(1+\log^+(1/D))\), while the far-angular arc \(|\theta|\ge\varepsilon\) costs \(O(1)\). In the intermediate arc \(r\ge c\) and the scalar amplitude has bounded variation independent of \(\ell\). By taking \(\varepsilon\) small and \(M\) large in terms of \(\ell_*\), the positive phase increments lie in \([c\ell,C\ell]\) with upper endpoint also separated from \(2\pi\) by a fixed constant; the negative ones have the opposite signs. The telescoping partial-sum proof now costs \(O(1/\ell)\), because the reciprocal-denominator derivative is \(O(1/\ell^2)\) on an increment range of length \(O(\ell)\). Integrating that bound over the physical sector arclength \(s(2\pi/n)=O(\ell)\) cancels the apparent loss. All other folded estimates were independent of this period. This proves the claimed uniform threshold for subwavelength repetition.

**What worked.** Folding the volume integral over a cyclic period retains the oscillatory off-nearest sum but permits arbitrary source variations inside that cell. Its only unsummed local singularity is integrable in the meridian variables. **Where it stops.** This finite-symmetry result still uses exact repetition and axial incidence. It does not control an unrelated sequence of local cross-sections.

## Experiment 6. Exact logarithmic growth at the omitted integer-wavelength spacings

Take the same family of regular \(n\)-gons, now with \(\ell=2\pi m\) for a fixed positive integer \(m\). At the seed center the physical row sum of isolated spherical scatterers of common small radius \(a\), each under the actual axial plane-wave incidence, is
\[
      \sum_{j=1}^{n-1} w_j(c_0)
          =\frac{4F_a(\mathrm{side};e_z)}{3\ell}\log n+O_{a,\ell}(1).
\]
The exact isolated far amplitude \(F_a\) is the same for every chord direction, since the chord lies in the equatorial plane of a sphere illuminated along its axis. The translations introduce no incident phase. The large-distance remainder is uniformly summable because the chords are bounded below by \(c\ell\min(j,n-j)\). The sideways amplitude is nonzero for all sufficiently small fixed radii, as in Experiment 3.

It suffices to evaluate the outgoing chord kernel without its common \(1/(4\pi)\) factor. For \(1\le j\le n/2\), let \(r_j=(n\ell/\pi)\sin(\pi j/n)\). Up to \(J=\lfloor n^{2/3}\rfloor\), the bounds \(|r_j-\ell j|\le C_\ell j^3/n^2\) and \(|1/r_j-1/(\ell j)|\le C_\ell j/n^2\) apply. Since \(e^{i\ell j}=1\), summing these errors against the amplitudes costs \(O_\ell(1)\). The leading half-row through \(J\) is \((2/(3\ell))\log n+O_\ell(1)\).

On a dyadic range \(M\le j\le2M\) with \(J\le M\le\varepsilon n\), subtract \(\ell j\) from the phase. Its derivative is \(\ell(\cos(\pi j/n)-1)\), monotone with size comparable to \(\ell M^2/n^2\). Choosing \(\varepsilon\) small keeps its increments away from every other multiple of \(2\pi\). The increment telescoping estimate from Experiment 4 bounds partial exponential sums by \(C_\ell n^2/M^2\). Partial summation against \(1/r_j\) then costs \(C_\ell n^2/M^3\) for that block. Summing over dyadic \(M\ge J\) costs \(O_\ell(1)\). On \(\varepsilon n\le j\le n/2\) the absolute bound is already \(O_\ell(1)\). Doubling the half-row completes the proof, including the bounded correction for a possible unpaired diametric point.

The dependency-free [finite-sum check](ring-green-check.mjs) evaluated the exact chord kernels in double precision. Here the outgoing kernel is \(e^{ir}/r\). At nonresonant spacing \(4\), its complex modulus stays small although the sum of the termwise moduli increases across this range.

| Count | Real sum at \(2\pi\) | Real sum after subtracting \(4\log n/(3\ell)\) | Complex modulus at \(4\) | Sum of moduli at \(4\) |
|---:|---:|---:|---:|---:|
| 256 | 1.040716 | −0.136007 | 0.389134 | 2.835404 |
| 4,096 | 1.637810 | −0.127275 | 0.365530 | 4.221700 |
| 65,536 | 2.227396 | −0.126051 | 0.366755 | 5.607994 |
| 1,048,576 | 2.816761 | −0.125047 | 0.368240 | 6.994288 |

**What worked.** The cubic error in replacing a chord by its arclength gives a coherent range of order \(n^{2/3}\) and the explicit logarithmic coefficient. **Where it stops.** This divergence is for the physical first multiple-scattering step. It does not rule out cancellation after solving the entire coupled system.

## Experiment 7. At exact phase matching the full solution can still be identified

Keep \(\ell=2\pi m\), \(m\) a fixed positive integer. Let the compact seed \(K_0\subset \overline B_a(c_0)\) be invariant under reflection across the vertical plane through the origin and \(c_0\), with all other cells its rotated copies. No vertical symmetry of the seed is required. For sufficiently small fixed \(a=a(\ell)>0\), the whole ring is determined by one axial travelling plane wave among all admissible smooth soft rivals, uniformly in \(n\). Together with Experiment 4 this permits **every fixed spacing** for rings of identical small balls. The proof controls one real phase after solving the full scattering interaction.

**The large interaction on the seed.** In local coordinates \(x=c_0+u,y=c_0+v\), write \(u_t,v_t\) for their components along the ring tangent at \(c_0\). Uniformly on \(|u|,|v|\le3a\),
\[
        \sum_{j\ne0}G(x-Q_jy)
         =\Lambda_n\cos(u_t-v_t)+E_n(u,v),\qquad
         \Lambda_n=\frac{\log n}{3\pi\ell}.
\]
The complex residual, its first derivatives in either variable and all its mixed derivatives with one derivative in each variable are bounded by \(C_\ell\). Here and below require \(a\ll\min(1,\ell)\). To verify the formula, put \(r_j=|c_0-Q_jc_0|\), \(e_j=(c_0-Q_jc_0)/r_j\), and take \(\theta_j=2\pi j/n\) unwrapped into \([-\pi,\pi]\). The unit vectors \(e_j,Q_j^Te_j\) differ from the tangent \(-\operatorname{sign}(\theta_j)e_t\) by \(O(|\theta_j|)\). Up to this angular error the linearized phase is \(r_j-\operatorname{sign}(\theta_j)(u_t-v_t)\). Taylor's theorem for the distance on \(|u-Q_jv|\le6a<r_j/2\) bounds the quadratic remainder by \(C a^2/r_j\), its first derivatives by \(Ca/r_j\), and its mixed derivatives by \(C/r_j\), using the explicit Hessian of the Euclidean norm. First and mixed derivatives of the reciprocal amplitude introduce at least one more reciprocal distance. The kernel minus \(G(r_j)e^{-i\operatorname{sign}(\theta_j)(u_t-v_t)}\), with the stated derivatives, is therefore bounded by \(C_\ell(|\theta_j|/r_j+1/r_j^2)\). These errors are summable uniformly since \(r_j\ge c\ell\min(|j|,n-|j|)\). Pair opposite angles and apply Experiment 6 to \(\sum_{j\ne0}G(r_j)=\Lambda_n+O_\ell(1)\); the possible single diametric index costs \(O_\ell(1)\). In particular the imaginary part of the off-diagonal kernel has no divergent term.

**Invert the positive rank-one part.** Let \(X\) be the reflection-even Newton-energy space of charges on the seed wall, with real structure and static isometry \(S_0\), and put \(c=\operatorname{cap}(K_0)\le4\pi a\). The full physical boundary charge is obtained by rotation of a seed charge \(\sigma\in X\), since the illumination and geometry have the cyclic rotations and the stated reflection. Conversely solving the single seed trace equation in \(X\) enforces all walls: its entire boundary residual is even by equivariance. Let \(g\) be the real Riesz vector of the functional obtained by testing against \(\cos v_t\). Then \(C^{-1}c\le\|g\|^2\le Cc\). For the lower bound test by the normalized equilibrium measure of the seed, which is itself even and has energy norm \(\sqrt c\); its cosine moment is at least \(c\cos a\). For the upper bound use the standard equilibrium cutoff \(\chi=(2p_{K_0}-1)_+\), with \(\|\nabla\chi\|_2\le C\sqrt c,\ \|\chi\|_2\le Cc^{3/2}\) and support inside \(B_{3a}(c_0)\). It follows also that a kernel with the above bounded first and mixed derivatives costs at most \(C_\ell c\) in energy form norm, by applying the cutoff in each variable. The self Helmholtz-minus-Newton kernel costs \(Cc\) in that same norm, including its locally square-integrable Hessian singularity. Its potential at a point is bounded by \(C\sqrt c\) times the charge norm. [Newton-energy cutoff and self-kernel estimates](capacity-independent.md)

The odd sine moment vanishes on \(X\), so the static-preconditioned seed equation takes the form
\[
       (1+\Lambda_n g\otimes g+E)\sigma=-F,\qquad
       \|E\|\le C_\ell c,\quad
       \|F\|\le C\sqrt c,\quad \|\Im F\|\le C a\sqrt c .
\]
The last inequality follows by putting the cutoff on \(\sin z\), which is \(O(a)\) in \(B_{3a}(c_0)\) and has bounded gradient. The inverse of \(1+\Lambda_n g\otimes g\) has norm one; the residual perturbation can thus be inverted uniformly. Since the rank-one part is real and positive, taking imaginary parts gives
\[
     \|\sigma\|\le C\sqrt c,\qquad
     \|\Im\sigma\|\le C_\ell a\sqrt c,\qquad
     |\langle g,\Im\sigma\rangle|
           \le\frac{C_\ell a c}{1+C^{-1}\Lambda_n c}.
\]
For the last two statements apply the rank-one inverse to \(-\Im(F+E\sigma)\); on the \(g\)-direction the inverse has eigenvalue \((1+\Lambda_n\|g\|^2)^{-1}\). The logarithmic growth therefore suppresses the radiating imaginary cosine moment.

**A uniform diagonal estimate for the imaginary kernel.** Define
\[
                 H(x,y)=\sum_{j=0}^{n-1}\Im G(x-Q_jy)
\]
with the smooth value \(1/(4\pi)\) at zero in the individual kernel. This is a positive semidefinite Gram kernel: \(\Im G(x-y)=(4\pi)^{-2}\int_{S^2}e^{i\omega\cdot(x-y)}d\omega\), and the finite angular average is the orthogonal projection to the rotation-invariant subspace in \(L^2(S^2)\), multiplied by \(n\). The preceding seed expansion and the smooth self imaginary kernel show its bilinear form norm on the seed energy space is at most \(C_\ell c\).

For any observation point whose cylindrical radius \(\rho\) lies in \([R/2,2R]\), \(H(x,x)\le C_\ell\). Indeed its nonself terms are \((4\pi)^{-1}\sum\sin r_j/r_j\) with chords \(r_j=(nL/\pi)\sin(\pi j/n)\) and spacing \(L=2\pi\rho/n\in[\ell/2,2\ell]\). Up to \(J=\lfloor n^{2/3}\rfloor\), replace these terms by \(\sin(Lj)/(Lj)\) at total cost \(O_\ell(1)\), as in Experiment 6. The sine harmonic partial sums are uniformly bounded even when \(L\) approaches a multiple of \(2\pi\): put \(\delta=\operatorname{dist}(L,2\pi\mathbb Z)\), use \(|\sin(Lj)|\le j\delta\) until \(j\le1/\delta\), then partial summation of the geometric progression. The case \(\delta=0\) gives zero directly.

The bulk \(j\ge\varepsilon n\) through \(n/2\) is absolutely bounded. For the intermediate dyadic blocks \(j\asymp M\ge J\), choose \(\varepsilon\) small so the derivative \(L\cos(\pi j/n)\) varies by less than \(\pi/8\) through \(2\varepsilon n\). Except for at most a fixed number of blocks its distance to \(2\pi\mathbb Z\) is at least \(c_\ell M^2/n^2\). Here are the details when \(L\) is near a multiple \(2\pi h\). If \(L-2\pi h\le0\), the negative drift \(L(\cos(\pi j/n)-1)\) already gives the lower bound. If \(L-2\pi h>0\), compare \(j\) with the possible crossing \(j_*\) defined by \(L(1-\cos(\pi j_*/n))=L-2\pi h\). Only the blocks \(M\) within fixed factors of \(j_*\) can fail the lower bound, by \(1-\cos(\pi j/n)\asymp(j/n)^2\) for small \(j/n\). These finitely many blocks cost \(O_\ell(1)\) individually even by absolute summation. If there is no multiple close to the derivative range the lower bound holds trivially. On every other block the monotone-increment telescoping estimate costs \(C_\ell n^2/M^2\); the total variation of \((1-e^{i\delta_j})^{-1}\) on a pole-free monotone interval is bounded by a constant times the reciprocal of its distance from the nearest pole (integrate the derivative). The weighted sums again total \(O_\ell(1)\) by \(\sum_{\rm dyadic}n^2/M^3=O(1)\). This proves the claimed diagonal bound uniformly in the observer's detuning.

Consequently the contribution of the real seed charge to the imaginary scattered field is small there:
\[
 |\langle\Re\sigma,H(x,\cdot)\rangle|
 \le H(x,x)^{1/2}\langle\Re\sigma,H\Re\sigma\rangle^{1/2}
 \le C_\ell c .
\]
The Gram inequality holds first for smooth charges by the positive integral representation and then in the energy completion by the form bound.

**Control the real kernel acting on the imaginary charge.** Still in \(R/2\le\rho\le2R\), rotate the nearest center to \(c_0\), and omit it from the following sum. Set \(d_j=|x-c_j|\) and \(\theta_j\in[-\pi,\pi]\) the relative angle from the source center to the observer, with its actual sign. If \(D^2=(\rho-R)^2+x_z^2\) and \(l\ge1\) is cyclic index distance from the omitted center, then \(d_j\ge c\sqrt{D^2+(l\ell)^2}\). The initial unit direction \(v_j=(Q_j^Tx-c_0)/d_j\) differs from \(\operatorname{sign}(\sin\theta_j)e_t\) by \(C(D/d_j+|\theta_j|)\), choosing either sign at a diameter. Indeed its two nontangential components are bounded by \(C(D+\rho(1-\cos\theta_j))/d_j\). Its tangential sign is correct and \(d_j\ge cR|\theta_j|\). The crucial summability is
\[
       \sum_{j\ne0}\left(\frac{D}{d_j^2}
                  +\frac{|\theta_j|}{d_j}+\frac1{d_j^2}\right)\le C_\ell .
\]
For the first term compare with \(\sum_{l\ge1}D/(D^2+(l\ell)^2)\); the second uses \(n/R=2\pi/\ell\).

Taylor-expand each source kernel in \(v\) around \(c_0\), as in the seed calculation. Summing the errors using this last display yields
\[
 \Re\sum_{j\ne0}G(x-Q_j(c_0+v))
     =A(x)\cos v_t+B(x)\sin v_t+O_{C^1(v)}(C_\ell),\qquad
 |A(x)|+|B(x)|\le C_\ell\log(n+1).
\]
The coefficient bound follows by absolute summation of \(d_j^{-1}\); no claim of its uniform boundedness is made. The sine term vanishes on the even imaginary seed charge. The cosine coefficient times its suppressed moment is at most \(C_\ell a\) by the rank-one estimate. Testing the bounded residual against the imaginary charge costs \(C_\ell\sqrt c\,\|\Im\sigma\|\le C_\ell ac\).

The nearest-cell self real kernel acting on \(\Im\sigma\) is its static Newton potential plus a uniformly \(O_\ell(ac)\) correction. Altogether on the ring neighborhood the full physical field satisfies
\[
       |\Im w(x)-S_0(\Im\sigma)(Q_{j_0}^{-1}x)|\le C_\ell a
\]
in its true exterior, taking the actual nearest cell \(j_0\). At the seed wall the imaginary scattered trace is \(-\sin z=O(a)\). The static nearest-cell potential consequently has trace \(O_\ell(a)\); it is continuous from the exterior there by the field representation and smooth off-cell terms. The ordinary harmonic maximum principle then bounds it by the same constant throughout the seed exterior. For \(\rho<R/2\) or \(\rho>2R\) one can bound the entire outgoing kernel sum and its first seed derivatives absolutely by \(C_\ell\), since all distances to the seed orbit are \(\gtrsim R\). The charge cutoff gives \(O_\ell(c)\) for the whole scattered modulus in these regions. We conclude
\[
                     \sup_{\mathbb R^3\setminus K}|\Im w|\le C_\ell a .
\]

Choose \(a\) small so that \(C_\ell a<1/2\), enlarging the fixed constant to exceed one if necessary. Every horizontal open band \(|\sin z|>C_\ell a\) is free of true obstacles, connected within that band to infinity, and contains only nonzero true total field there. Thus any discrepancy with an equal-data soft rival is contained in just one residual slab \(|z-h\pi|\le\arcsin(C_\ell a)\). Its width is strictly less than \(\pi\), which puts its first Dirichlet eigenvalue strictly above one. This proves uniqueness.

**What worked.** The physical interaction that diverges acts positively on the only even grazing direction of the seed charges. Its inverse damps the moment producing the large imaginary-field contribution; the absorptive kernel remains bounded by its positive angular-spectrum Gram form. **Where it stops.** Tangential mirror symmetry of the seed eliminates a second grazing direction. A general asymmetric cell can couple the two directions and is not covered at this spacing by this calculation.
