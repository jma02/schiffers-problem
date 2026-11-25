# One-wave planar soft uniqueness through the logarithmic radius 1/80

Let the true planar sound-soft obstacle have compact \(C^2\) boundary and connected exterior. Write \(a=k\,\operatorname{cap}_{\log}(\overline D)\), with logarithmic capacity normalized by the disk radius. If \(a\le1/80\), one prescribed incident traveling plane wave and its full complex far field identify the true obstacle among all admissible bounded sound-soft obstacles. The true and rival component counts and diameters are unrestricted.

## Independent check of the projected boundary argument

Scale to \(k=1\). Denote the true Yukawa equilibrium mass by \(M\), the Yukawa kernel by \(Y_s=K_0(sr)/(2\pi)\) and the outgoing kernel by \(G=iH_0^{(1)}(r)/4\). The [planar projection proof](soft-planar-capacity-projection.md) gives \(M\le2\pi/[\log(2/(sa))-\gamma]\) by comparing the probability energies of \(Y_s\) and the logarithmic kernel. The needed global comparison follows also by differentiating \(K_0(z)+\log(z/2)+\gamma\). Its derivative \((1-zK_1(z))/z\) is nonnegative since \(zK_1(z)\) starts at one and has derivative \(-zK_0(z)<0\).

For different equal-data obstacles the complement of the unbounded common exterior contains a compact connected component \(C\) of diameter \(L\ge 2\sqrt{2}j_{0,1}>6.78\). This uses the two linearly independent real field parts on a bounded discrepancy in one of the two physical exteriors, its two-nodal-domain Faber–Krahn estimate, and planar isodiametry. The physical exterior for this spectral estimate can belong to either obstacle. In both cases the component is in the same filled union. The highest point over each diametral fiber of \(C\) lies on the boundary of the filled union. If it were interior, a ball about the point would belong to its component and contain a higher point. Every such boundary point is approachable from the unbounded common exterior, so the true exterior scattered field has modulus one there by the soft trace and Rellich. This applies also on portions owned by the rival alone. Upper semicontinuity of the highest coordinate on compact fibers supplies measurability.

On the true boundary the outgoing transfer has perturbation norm at most \(M B_s\), with \(B_s=(1+s^2)\sup_x(|G|*Y_s)(x)\). The projected Yukawa contribution is at most \(1/(2sL)\) per unit mass. A radial decreasing outgoing amplitude gives projected contribution per unit mass at most
\[
P_s(L)=(1+s^{-2})\frac{2}{L}\int_0^{L/2}|G(r)|\,dr .
\]
Indeed the full convolution against \(Y_s\) introduces an extra mass \(1/s^2\), while centering a positive decreasing kernel on the projected interval maximizes its integral. In particular \(P_s(L)\) decreases in \(L\). The nonexistence of a rival follows from
\[
M\big\{B_s+1/(2sL)+P_s(L)\big\}<1.
\]
The same condition gives invertibility of the boundary transfer on continuous traces. This verifies the earlier \(1/128\) test, including its use of boundary data even when the common exterior has trapped cavities.

## Using the exact decay factor in both integrals

Set \(c=\sqrt{2/\pi}/4\). Nicholson's positive integral gives
\[
|G(r)|^2=\frac1{2\pi^2}\int_0^\infty K_0(2r\sinh t)\,dt.
\]
It proves directly that \(|G|\) decreases. Substituting \(v=2r\sinh t\) gives \(|G(r)|=c r^{-1/2}A(r)\), with
\[
A(r)^2=\frac2\pi\int_0^\infty\frac{K_0(v)}{\sqrt{1+(v/(2r))^2}}\,dv .
\]
Use \(K_0(v)=\int_0^\infty e^{-v\cosh t}\,dt\). In the inner integral substitute \(v=u\,\operatorname{sech}t\), then integrate in \(t\) with \(\sin\phi=\operatorname{sech}t\) and \(|d\phi|=\operatorname{sech}t\,dt\). This yields the exact normalized positive integral
\[
A(r)^2=\frac2\pi\int_0^{\pi/2}\int_0^\infty
\frac{e^{-u}}{\sqrt{1+(u\sin\phi/(2r))^2}}\,du\,d\phi .
\]
In particular \(0<A(r)\le1\) and \(A\) increases in \(r\). [Nicholson's identity](https://dlmf.nist.gov/10.9.E30) · [Macdonald integral](https://dlmf.nist.gov/10.32.E9)

By concentric rearrangement of the positive radial decreasing functions \(|G|\) and \(Y_s\), their convolution is largest at the origin. Relative to the earlier majorant \(c/\sqrt r\), the reduction in \(B_s\) is exactly
\[
(1+s^2)c\int_0^\infty r^{1/2}K_0(sr)(1-A(r))\,dr.
\]
At the lower length \(L_*=6.78\) the reduction in \(P_s(L_*)\) is
\[
(1+s^{-2})\frac{2c}{L_*}\int_0^{L_*/2}(1-A(r))r^{-1/2}\,dr.
\]
Fix \(s=9/5\). The [integer certificate](planar-nicholson-radius-check.py) gives lower bounds \(0.04120\) and \(0.03434\) for the two reductions, and an upper bound \(0.621274\) for the corrected kernel sum. It retains the baseline upper bound at \(L_*=6.78\), with \(\Gamma(3/4)<1.226\) and \(\gamma<0.578\) from the [original rational test](soft_planar_log_radius_check.py). The final strict test is \(\exp(\gamma+2\pi\,0.621274)<160/s\), giving the claimed closed threshold.

For the outward rounding in the script, replace \(\phi\) by the left endpoint of each of 32 equal intervals. The Taylor polynomial of degree seven for sine at \(1.57j/32\) gives a lower bound there. Replace the exponential variable \(u\) by the discrete values \(j/16\) for \(0\le j\le128\), with survival weights, in units of \(10^{-9}\), obtained from \(T_0=10^9,\ T_{j+1}=\lfloor T_jq\rfloor\), where \(q=1-h+h^2/2-h^3/6\le e^{-h}\) and \(h=1/16\). The discrete survival at each threshold is bounded by the exponential survival, and the discrete variable never exceeds the capped grid. Since the integrand decreases in \(u\), the resulting sum bounds it from above. Integer lower square roots bound its denominator from below. A final upper square root bounds \(A(r)\).

In the two radial integrals partition at \(r_j=(j/48)^2,\ 0\le j\le88\), and discard the positive tail. On each interval use the upper value \(A(r_j)\) and the lower Yukawa value \(K_0(sr_j)\), then integrate the remaining explicit power of \(r\). The latter Bessel function is bounded from below by its positive integral, restricted to \(0\le t\le4\) and partitioned at multiples of \(1/16\). Upper Taylor sums with explicit positive remainders bound \(\cosh t\) from above at right endpoints, followed by the rational lower bound \((1-y/4096)^{4096}\le e^{-y}\). All square roots, products, and exponential sign tests in the proof script are integer or rational. Decimal conversion only displays the result.

**What worked.** The same near-origin gain from the exact Hankel amplitude enters twice, through the centered planar convolution and through the projected outgoing field. **Where it stops.** The proof still bounds the physical complex convolution by the positive integral of its amplitude. The radius condition concerns a soft true obstacle and the proof treats soft rivals.
