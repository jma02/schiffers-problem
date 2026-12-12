# Two disks near the opposite pressure peaks of a hidden chamber

Fix one incident traveling plane, wavenumber \(k>0\), and its full complex sound-soft far field in the plane. Let \(D\) be any compact regular closed candidate with connected exterior, with the variational Dirichlet condition. Let \(C\) be a bounded component of \(\{U_D\ne0\}\) in the fluid. Fix any real quadrature \(q=\Re(e^{-i\alpha}U_D)\). Each sign occurs in \(C\), because both quadratures are independent eigenfunctions there and orthogonal to its positive ground state. A sign domain in \(C\) is also a full sign domain in the native exterior. [Variational chamber restriction](312-rough-recovery.md) · [Individual sign eigenfunctions](315-source-moments.md)

**Disks near the peaks.** Choose either sign and any of its nodal domains \(P\) in \(C\). Write \(M=\sup_P |q|\). At *every* \(x\in P\) with \(|q(x)|>(1-10^{-4})M\), some circle centered at \(x\), of radius strictly between \(0.4/k\) and \(0.9/k\), is entirely in \(P\) with \(|q|>M/32\) everywhere on the circle. Every fluid point inside that circle also lies in \(P\). Any material that enters the disk lies on a whole component of \(D\) strictly inside the circle. In the smaller disk \(B_{0.4/k}(x)\), material occupies at most \(2.01\%\) of the area, and at least \(95.98\%\) of the area has \(|q|>M/2\), up to null sets. For bounded material-free disks obtained this way, the lower bound \(M/32\) holds throughout the disk by the minimum principle.

In particular choose one near-peak point of each sign in each chamber, all at the same clock angle. The resulting **closed disks of radius \(0.4/k\) are pairwise disjoint** and lie inside the hidden region determined by the single far field. The larger chosen disks are disjoint as well. A small material component can meet at most one of them. Thus a connected obstacle with portions outside each disk gives genuinely material-free disks. The result allows arbitrarily many material components with arbitrarily rough walls. Earlier inradius estimates place a disk in the filled discrepancy using connectivity of its complement. Here the centers are prescribed near individual sign peaks and there is a supply of disjoint disks even without a connectivity bound on the material. [Earlier discrepancy inradius estimate](../../Schiffer_Ansh/scratchpad/planar-discrepancy-inradius.md) · [Inner-radius estimates for nodal domains on surfaces, Mangoubi](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/94586351CCBF9F5DE3D8FAAC77144ADE/S0008439500011073a.pdf/on-the-inner-radius-of-a-nodal-domain.pdf)

## A circle estimate at one peak

Scale to \(k=1\), translate \(x\) to the origin and let \(z=|q|/M\) on \(P\), extended by zero. It belongs to \(H^1_0(P)\) before extension and is a positive first eigenfunction there. Its boundedness follows, for example, from Dirichlet heat-kernel domination. Write \(\delta=1-z(0)<10^{-4}\) and \(R=9/10\). In distributions on the plane,
\[
       \Delta z+z\ge0,\qquad
       \Delta z^2=2|\nabla z|^2-2z^2 .
\]
For the first identity test the Dirichlet equation inside \(P\) with a nonnegative test times \(\min(z/\epsilon,1)\). The derivative of the truncation gives the positive term. For the second, test with a smooth function times \(z\). Since \(z\le1\), the function \(z+|y|^2/4\) is subharmonic. The circle mean inequality and the logarithmic Green formula for \(z^2\) give
\[
 \fint_{\partial B_r}(1-z)\le\delta+r^2/4,\qquad
 \int_{B_R}\log(R/|y|)|\nabla z|^2\,dy
 \le\pi\big(1-z(0)^2+R^2/2\big)<1.28.                    \tag{1}
\]
Here the integral of the log weight is \(\pi R^2/2\). These formulas follow at almost every radius by smooth approximation, or by the distributional radial mean identity since \(z\) is smooth near the center. The energy bound at \(R\) follows by monotone convergence from smaller regular radii.

For almost every \(r\), the circle trace is continuous in angle and vanishes at every point outside \(P\). Indeed compactly supported smooth approximants to \(z\) in \(P\) have a subsequence converging in circle \(H^1\) for almost every \(r\) on a fixed annulus, hence uniformly there. Inside \(P\) the trace agrees with the analytic function.

Suppose such a circle has \(\min z\le1/32\). Put \(g=1-z\), \(A=31/32\) and \(m=2\pi(\delta+r^2/4)\). Then \(\int g\le m\) and some value of \(g\) is at least \(A\). Center the periodic tent \(\phi(t)=(1-|t|/\ell)_+^2\) at that angle, with \(\ell=3m/(2A)\). For \(2/5<r<9/10\), this is smaller than \(\pi\). Two integrations on the sides of the tent give
\[
 \int g'\phi'\ \ge\ 4A/\ell-2m/\ell^2,\qquad
 \int|\phi'|^2=8/(3\ell),\qquad
 \int|\partial_t z|^2\ge\frac{16A^3}{9m}.
\]
The last inequality is Cauchy–Schwarz. If the minimum were that small at almost every such radius, the angular part of the energy in (1) alone would exceed \(1.31\). Indeed with \(a=2/5\) use \(\delta+r^2/4\le(401/400)r^2/4\) to obtain the lower bound
\[
 \frac{8A^3}{9\pi}\frac{400}{401}
 \left(\frac{2\log(R/a)-1}{a^2}+\frac1{R^2}\right)>1.31.
\]
Both decimal comparisons use only \(\pi<22/7\) and \(\log(9/4)>2(t+t^3/3+t^5/5)\) with \(t=5/13\). Hence a positive-measure set of radii gives circles lying entirely in \(P\) on which \(z>1/32\).

## Inside the circle

Take one of these circles. It has a fluid collar of the same sign. In the disk minus \(D\), the negative part of the signed native quadrature, extended by zero, is an admissible test with zero trace on the disk and on the material. Testing gives Dirichlet energy equal to its squared norm. The disk has first eigenvalue greater than one, since \(r<0.9<j_{0,1}\). Thus the negative part vanishes. The strong minimum principle gives strict positivity throughout each fluid component meeting the collar. Every interior fluid point can follow a path in the connected exterior of \(D\) to infinity. Its first exit through the circle connects it to that collar. This puts all disk fluid in \(P\). No connected component of material can cross the fluid rim.

Integration of the first bound in (1) yields \(\fint_{B_s}(1-z)\le\delta+s^2/8\). Set \(s=2/5\) and use \(z=0\) on the material and \(1-z\ge1/2\) wherever \(z\le1/2\) to get the quoted area bounds. Finally, circles belonging to distinct sign domains of the same real phase cannot intersect. One cannot surround another since every interior fluid point belongs to the enclosing circle's domain. The resulting closed disks are disjoint.

## A bound on the whole list

Let \(H_F\) be the complement of the unbounded nonzero chamber reached from infinity. For each component \(T\) of \(H_F^\circ\), let \(p(T)\) be the maximum number of pairwise disjoint closed disks of radius \(0.4/k\) it contains. Every bounded chamber lies in one \(T\). Its two selected disks are also in that \(T\), since each larger disk is entirely chamber fluid or native material and thus in \(H_F\). At a fixed clock all sign domains of distinct chambers of a candidate are disjoint. Hence
\[
 b(D)\le B_F:=\sum_T\lfloor p(T)/2\rfloor .
\]
Only finitely many summands are positive since \(H_F\) is bounded. In the full planar \(C^{1,\mathrm{Dini}}\) class the one-candidate chamber witness gives \(L\le2^{B_F}\) and \(L_c\le1+B_F\) for the number of all and connected candidates, respectively. One can take the minimum with the known spectral and volume counts. If no single component fits two disks, the datum is unique even among regular closed rough candidates: a distinct pair supplies at least one physical bounded chamber, independent of any finite-list result for that rough class. [Counting theorem](../../finite_list_short.tex#L164) · [Rough discrepancy](312-rough-recovery.md)

The same test applies inside a minimal pair enclosure \(W\). A native discrepancy chamber chosen behind the unbounded joint exterior has its two circles in \(W^\circ\). Since the exterior of \(W\) is connected to infinity and misses those circles, both full disks are inside \(W^\circ\). An owner component that meets the outer wall cannot enter either disk. For two connected crossing candidates with connected common fluid, this gives two fluid disks, one for each sign, in the interior of each owner's material difference with the other. The two pairs of disks then lie on opposite sides of the comparison. [Minimal pair theorem](../../finite-list/finite_list.tex#L9385)

## The peak centers must also be separated, in every dimension

There is an additional constraint on the same centers, including in dimensions where the circle proof is unavailable. For finitely many disjoint bounded sign domains of one candidate at one clock, choose the positive normalized restrictions \(z_i\) and points \(x_i\) with \(z_i(x_i)>1-10^{-4}\). For any \(t>0\) and weights \(a_i\ge0\),
\[
 (1-10^{-4})e^{-k^2t}\sum_i a_i
 \ \le\ \int_{H_F}\max_i\{a_i G_t(x_i-y)\}\,dy,\qquad
 G_t(x)=(4\pi t)^{-n/2}e^{-|x|^2/(4t)} .
\]
Indeed the killed heat semigroup on the \(i\)-th sign domain propagates \(z_i\) to \(e^{-k^2t}z_i\). Its free heat majorant at \(x_i\) is the convolution on the right before summing. Since the zero extensions satisfy \(\sum_i z_i\le1\) and are supported in \(H_F\), the pointwise maximum bounds the weighted sum. One may integrate only over the relevant component of \(H_F^\circ\) when all selected domains lie there. Measured regions excluded from a given sign domain can be omitted from its kernel before taking the maximum.

For two unit weights, the whole-space integral of the maximum is \(2\Phi(d/\sqrt{8t})\), where \(d=|x_1-x_2|\) and \(\Phi\) is the standard normal distribution function. The perpendicular bisector separates the two half-spaces on which the respective kernels are larger. At \(t=1/(8k^2)\) this gives **\(d>1.18/k\)** in every dimension. To check the constants, \((1-10^{-4})e^{-1/8}>0.8823\) by the cubic Taylor lower bound. For \(a=59/50\), integrating the degree-four even-index Taylor upper bound for \(e^{-u^2/2}\) gives
\[
 \Phi(a)\le \tfrac12+
 \frac1{\sqrt{2\pi}}\sum_{j=0}^{4}
 \frac{(-1)^j a^{2j+1}}{2^j j!(2j+1)}<0.8814,
\]
where \(\sqrt{2\pi}>2.505\). In higher dimensions counting points separated by \(1.18/k\) in each hidden component gives the corresponding list bound without imposing any inscribed-disk condition.

**In the plane the separation exceeds \(1.31/k\).** Again put \(k=1\). The angular average \(m(r)\) of each \(z_i\) about its own center satisfies \(m''+r^{-1}m'+m\ge0\). On an interval with \(J_0>0\) this says \([rJ_0^2(m/J_0)']'\ge0\). Its flux starts at zero, so \(m(r)\ge z_i(x_i)J_0(r)\). Integration to \(b=23/20\) gives the disk average lower bound \((1-10^{-4})2J_1(b)/b\). The two deficits \(1-z_i\) sum to at least one on the overlap of the two \(b\)-disks, because the signed restrictions live on disjoint sets. The overlap fraction relative to one disk is therefore at most
\[
 2\left[1-(1-10^{-4})\left(1-b^2/8+b^4/192-b^6/9216\right)\right]<0.314
\]
by the alternating Bessel series. At distance \(d=1.31\) the overlap fraction is \(2[\arccos h-h\sqrt{1-h^2}]/\pi>0.315\), with \(h=d/(2b)\), and decreasing the distance increases the overlap. For the numerical bounds use \(\arccos h>0.964\), from the degree-six Taylor lower bound for the cosine, and \(h\sqrt{1-h^2}<0.469\), by squaring. Positivity of \(J_0\) up to \(b\) follows from \(J_0(r)\ge1-r^2/4\).

Consequently \(p(T)\) in the planar list bound may count only closed \(0.4/k\)-disks whose centers are more than \(1.31/k\) apart. In particular, take the set of possible centers of such a disk inside each hidden component. If every one of those sets has diameter at most \(1.31/k\) (or is empty), the full rough candidate list has one member. This uses only the hidden region of the exact pattern.

The numerical constants in the three comparisons can be replayed with the [standard-library rational checker](324-sign-disks.py). For a local spectral control at \(k=1\), take the disk dipole \(J_1(r)e^{i\theta}\) up to its first radial zero. Its two real sign peaks are at opposite points of radius \(j'_{1,1}\). The two disks around them satisfy these inequalities. A local Dirichlet mode therefore exhibits the required sign geometry. The remaining question is whether a prescribed traveling plane can produce this kind of bounded chamber for an actual scattering obstacle.
