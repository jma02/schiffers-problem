# A connected compulsory solid from a focal-line far column

In three dimensions let \(I(x)=e^{ikd\cdot x}\), \(k>0\), and use \(e^{ikr}F(\omega)/r\) for the outgoing far wave. The material of a generator is a compact \(C^2\) solid with connected exterior and homogeneous Dirichlet wall. No symmetry, convexity, number of components or enclosing radius is prescribed for competitors.

## The measured line and a compulsory confocal volume

Suppose the *whole complex measured column* obeys the exact identity
\[
 F(\omega)=-\int_{-f}^f e^{-ik\omega\cdot(o+te)}\,\rho(t)\,dt ,
 \qquad |e|=1,\quad f>0 .
\]
If its line and segment are unknown, at most one such line measure exists. The outgoing difference of two representations is zero outside the two segments by Rellich and unique continuation. A finite union of segments does not disconnect any connected open three-dimensional region, by perturbing a finite polygonal path. The potentials are locally integrable, so their distributional Helmholtz sources agree. On a specified line the representation can equivalently be checked by removing its translation phase and continuing the one-variable Fourier transform from \([-k,k]\). This is an exact full-column hypothesis.

For each generator \(K\), the native solution equals
\[
 U(x)=I(x)-\int_{-f}^f {e^{ik|x-o-te|}\over |x-o-te|}\rho(t)\,dt
\]
throughout its entire physical exterior away from the segment, by the same path argument. Distributional equality in the open exterior shows that the support of the line measure is in the closed solid \(K\).

Choose a constant \(|c|=1\) with \(m=\operatorname*{ess\,inf}\Re(c\rho)>0\), and form \(L_R=\int\Re(c\rho)\), \(L_I=\int|\Im(c\rho)|\). Set \(\xi=(|x-o-fe|+|x-o+fe|)/(2f)\). Let \(\xi_*>1\) be the unique solution of
\[
 m\log{\,\xi_*+1\over \xi_*-1}
 =1+kL_I+\tfrac12 k^2 f(\xi_*+1)L_R .
\]
Then the entire open prolate spheroid \(\{\xi<\xi_*\}\), including its two foci, lies in the material interior of **every** equal-data generator. Its volume is \(4\pi f^3\xi_*(\xi_*^2-1)/3\).

Indeed \(\int_{-f}^f dt/|x-o-te|=\log[(\xi+1)/(\xi-1)]\), by the elementary axial integral, and every distance in it is at most \(f(\xi+1)\). The inequalities \(1-\cos v\le v^2/2,\ |\sin v|\le v\) give
\[
 \Re(cU)\le 1+kL_I+\tfrac12 k^2 f(\xi+1)L_R
                -m\log[(\xi+1)/(\xi-1)].
\]
This tends to minus infinity uniformly on approaching the segment, including either endpoint. Thus no such point is on a wall (the physical limit from its free side would be zero), and the segment is interior. The punctured open confocal set is connected, has negative sign, and reaches near the segment. If it included an exterior point a first crossing from its known material to that point would be a nonzero physical Dirichlet trace, which is impossible by exterior identification up to the wall. Alternatively the cruder radius \(\coth[(1+k\|\rho\|_1)/(2m)]\) follows from \(|e^{iv}-1|\le|v|\).

**A rotating complex line density.** No fixed half-plane of densities is needed if \(\rho\) is nowhere zero and its unwrapped phase \(\psi(t)\) has Lipschitz constant \(J\) on the closed segment. Extend \(\psi\) to space by evaluating it at the clamped axial coordinate. In the measured quadrature \(\Re(e^{-i\psi(x)}U(x))\), the contribution from the positive density \(|\rho(t)|\) has phase \(k|x-p|+\psi(t)-\psi(x)\), of modulus at most \((k+J)|x-p|\). The quadrature still vanishes on a physical wall and its incident part is bounded above by one. Therefore the same entire compulsory spheroid is obtained with \(m=\min|\rho|\) and with right side
\[
 1+\tfrac12(k+J)^2 f(\xi_*+1)\int|\rho|.
\]
Its phase can wind around the origin an arbitrary number of times. This multiplication is a pointwise test of the known solution in real space and makes no change to the illumination or wave equation used for continuation.

## Axial symmetry follows from the unmodified column

There is an independent data test even without any singular-carrier assumption. Let \(X=e\times(x-o)\cdot\nabla\) denote the rotation generator. If the centered complex scattered far column transforms by the azimuthal character \(e^{im\phi}\), then **every** generator is rotationally symmetric about that axis, \(m=0\), and \(d\) is parallel to the axis. Rellich in a large exterior ball and unique continuation of the differentiated Helmholtz equation give \(Xw=imw\) for its outgoing scattered field in the whole physical exterior. In particular \(X|w|^2=0\) there. On the physical Dirichlet wall \(|w|=|I|=1\). If \(X\) were transverse to the wall at any point, a one-sided local flow box from the wall would give \(|w|^2=1\) in a whole open exterior volume. Real analyticity would give the same throughout the connected exterior, contradicting far decay. Thus \(X\) is everywhere tangent to the compact wall. It preserves the wall and solid. Differentiating \(w=-I\) along the wall yields
\[
 k d\cdot(e\times(x-o))=m
\]
there. A bounded solid with nonempty interior cannot have its whole boundary in an affine plane. Hence the displayed linear functional is constant on space, giving the claims. In particular a full line-transform identity for an obliquely incident traveling plane cannot hold for a nonempty soft solid. This is based on a symmetry of the complex scattered far column, which transfers to the near field. Symmetry of the far intensity alone does not give that transfer.

The centered axis parallel to \(d\) can be tested with the optical theorem. Set \(o_\perp=\Re[i\nabla_{\tan}F(d)/(kF(d))]\), which is well-defined because \(4\pi\Im F(d)/k=\|F\|_2^2>0\). The zero column would make the plane vanish on a Dirichlet wall. Put \(f_o=e^{ik\omega\cdot o}F\) for \(o\in d^\perp\), and let \(P_0\) be the \(L^2\)-orthogonal projection onto the azimuthal mean about \(d\). Then
\[
 {4\pi\Im F(d)\over k}-\|P_0 f_{o_\perp}\|_2^2\ge0,
\]
with equality precisely when every generator is rotationally invariant about \(o_\perp+\mathbb R d\). If one generator has such an axis, forward covariance makes \(f_o\) zonal. Its tangential gradient at \(d\) vanishes, giving the exact center formula above. Conversely equality gives \(f_{o_\perp}=P_0 f_{o_\perp}\), and the transverse-flow proof applies. All area measures here are unnormalized. A bounded solid cannot have two distinct parallel rotation axes, since the half-turns about them would produce a nontrivial translation.

There is also a positive separation for any *nonaxially symmetric datum*, uniform over all possible translated axes parallel to \(d\), and independent of the sizes and profiles of the axisymmetric rivals. Set
\[
 g(F)=\inf_{o\in d^\perp}\|(I-P_0)f_o\|_2 .
\]
For any other column \(G\) generated by an arbitrary solid of revolution with axial incidence, its true centerline gives \(\|F-G\|_2\ge g(F)\). If the true shape has no rotation axis parallel to \(d\), then \(g(F)>0\). Indeed the residual norm depends continuously on \(o\) and has no zero. At \(|o|\to\infty\) it tends uniformly to \(\|F\|_2\), by the following explicit bound. With \(L=\|F\|_\infty+\|\partial_\phi F\|_\infty\), where \(\phi\) is azimuth about \(d\),
\[
 \|P_0 f_o\|_2^2\le {50\pi^2 L^2\over k|o|}.
\]
At polar angle \(\theta\) the circular mean contains the phase \(\exp(it\cos(\phi-\phi_o))\) with \(t=k|o|\sin\theta\). For \(t\ge1\) remove arcs of radius \(a=t^{-1/2}\) around the two stationary points, costing \(4a\|F\|_\infty\) in the unnormalized integral. Integration by parts on the two remaining intervals costs at most \([8\|F\|_\infty+2\pi\|\partial_\phi F\|_\infty]/(t\sin a)\), since the total variation of the reciprocal of the sine there is at most \(4/\sin a\). Division by \(2\pi\) gives \(5L/\sqrt t\), also valid trivially for \(0<t<1\). Integrating its square against \(2\pi\sin\theta\,d\theta\) proves the estimate. The residual is \(k\|F\|_2\)-Lipschitz in \(o\), so the tail estimate and a sufficiently fine finite grid give a strictly positive lower certificate. A fixed nonspherical prolate under transverse incidence has such a gap from *all* these soft bodies, even those with arbitrarily large diameter or displacement. This particular gap uses no continuation of the field through the unknown physical wall.

## Every interior focal cross-section supplies a positive disk

In the full line representation now assume only \(\rho\in L^1[-f,f]\), real analytic and not identically zero on \((-f,f)\), allowing an arbitrary changing complex phase and arbitrarily high-order zeros. The entire closed segment belongs to \(K\) by distributional support. Its open segment belongs to \(K^\circ\). Indeed the previous symmetry theorem applies. A regular rotationally invariant surface at any point on its axis has an invariant normal line, hence its tangent plane is perpendicular to the axis. The axis crosses that surface transversely. A point with *both* its axial neighbors inside the closed solid therefore cannot be on such a surface.

At each \(-f<t<f\) use the measured continuation to define
\[
 R(t)=\inf\{r>0:U(o+te+r n)=0\},\qquad n\perp e,\quad |n|=1 .
\]
It is independent of \(n\). Then \(R(t)>0\) and the disk \(0\le r<R(t)\) at this latitude is wholly in the material interior of every generator. Their union is path connected and every disk is specified by the same single-wave data. For admissible data \(R(t)<\infty\), since an outward ray from its interior axial point eventually meets the wall of any bounded generator. A first wall crossing before \(R(t)\) would contradict the measured nonzero trace. No continuity of \(R\) in \(t\) is used.

Here is a direct proof of strict positivity even at a zero of \(\rho\), where the elementary logarithmic lower bound fails. At any fixed interior \(t\), put \(y=r^2\). The radial slice near zero is
\[
 U(o+te+r n)=A_t(y)+B_t(y)\log y
\]
with convergent analytic coefficient germs. The sine kernel is regular in the squared distance. After separating the portion of the segment away from \(t\), the remaining even part of the cosine kernel numerator times the density is analytic in \((u^2,y)\), \(u\) the axial increment. On a sufficiently small symmetric interval expand in \(u^2\) uniformly on a larger complex disk. Each coefficient integral
\[
 I_j(y)=\int_0^a {u^{2j}\over\sqrt{u^2+y}}du,\quad
 I_0=\log(a+\sqrt{a^2+y})-\tfrac12\log y,\quad
 2j I_j=a^{2j-1}\sqrt{a^2+y}-(2j-1)y I_{j-1}
\]
has the asserted form. On \(|y|\le a^2/2\) the recursion bounds the two analytic coefficients by \(C_a a^{2j}\), giving normal convergence. Both slice germs cannot vanish identically, since the slice is analytic for \(r>0\) and the incident wave has modulus one at horizontal infinity while the scattered wave decays. Comparing the first nonzero orders of \(A_t,B_t\) proves nonvanishing on a punctured radial interval. This handles zeros of any finite density order with only \(C^2\) rival walls.

A translated true prolate spheroid with axial traveling incidence is a strict nonball example for these cross-sections at **every** \(k>0\). Its exact outgoing field has the requisite complex line density. The radial separation and terminal flux establish the identity without assuming analytic continuation across an unknown rival's wall. At small \(k\) its real density tends uniformly to \(m_0=1/\log[(\xi_D+1)/(\xi_D-1)]\) after removing the incident center phase. Thus the explicit single confocal volume in the first experiment converges to the whole true volume. [Separation and terminal flux](soft-distributed-phase-sources.md) · [Regular radial estimates](spheroids.md)

For this fixed prolate the coordinate deficit is \(O((kf)^2)\) as well. Here are the analytic-dependence details needed to improve mere continuity. Work at fixed \(f,\xi_D\) with complex \(k\) in a small disk about zero. In the axial angular sector the Legendre eigenvalues \(j(j+1)\) are simple and uniformly separated. The bounded perturbation \((kf)^2\eta^2\) has bandwidth two, so the Riesz projectors on fixed small circles are holomorphic and bounded uniformly in \(j\). Apply the same to their left eigenvectors by complex conjugation. The low-Legendre-projection iteration in the cited regular radial estimates uses only the modulus of the spectral gap and bandwidth two; uniformly in this disk, each high left eigenvector has a superfactorially small projection onto degrees below \(j/2\). The incoming wall trace \(e^{\pm ikf \xi_D\eta}\) itself has uniformly factorial Legendre tail by its scalar exponential series. Thus its projected wall amplitudes are \(O_b(e^{-bj})\) for each fixed \(b\). The exterior Dirichlet-to-Neumann map is bounded and holomorphic on the disk by inversion of the static three-dimensional single layer; its weighted coordinate form is diagonal on the simple angular projectors by real-\(k\) separation and holomorphic continuation. The corresponding multipliers are polynomially bounded in \(j\), since the right eigenvectors have polynomial angular Sobolev norms by ellipticity and a normalized vector's \(H^{-1/2}\) norm is bounded below by the reciprocal of its \(H^{1/2}\) norm. Both radial wall traces retain the same arbitrary exponential decrease.

The radial transfer to the logarithmic coefficient is holomorphic and has norm \(O(e^{Cj})\) uniformly on the disk. In the proof cited above choose \(y_*=\min(y_0,(1+j)^{-1})\) independent of \(k\), use \(|\lambda_j|=O((1+j)^2)\) above \(y_*\), and on the inner logarithmic variable use \(|(\lambda_j-(kf)^2\cosh^2y)\sinh^2y|\le Ce^{-2\tau}\). The Volterra integral for the limiting slope and all finite transfer operations converge uniformly there. The resulting modal sum for the line density converges normally in \(C^0[-f,f]\), since the angular eigenvectors have polynomial sup bounds. It is therefore holomorphic in \(k\) with values in this space. Conjugating the outgoing integral and incident plane at real \(k\) gives \(\rho_{-k}=\bar\rho_k\) by line-source uniqueness. Thus its real part is \(m_0+O(k^2)\) uniformly and its imaginary part is \(O(k)\). The defining equation for \(\xi_*\) now gives \(0\le\xi_D-\xi_*=O((kf)^2)\) by the nonzero derivative of the logarithm, with \(\xi_D\) fixed. Occupancy inside the true generator gives the stated sign of the deficit.

## One real projected line, and a genuinely nonaxial example

A different measurable hypothesis allows oblique incidence. Use
\[
 S_c(\omega)=(cF(\omega)+\overline{cF(-\omega)})/2,\qquad
 T_c(\omega)=(cF(\omega)-\overline{cF(-\omega)})/(2i).
\]
Suppose \(S_c\) equals the negative line transform above for **real** density \(\lambda\ge m>0\). Then the measured real phase on the entire exterior off the line is
\[
 V(x)=\Re(cI(x))-\int {\cos(k|x-o-te|)\over|x-o-te|}\lambda(t)dt
     -{k\over4\pi}\int_{S^2}e^{ik\omega\cdot x}T_c(\omega)d\omega .
\]
This follows by splitting the real and imaginary physical conormal and using the plane-wave representation of the sine kernel. It yields the first confocal-volume theorem with \(kL_I\) replaced by \(k\|T_c\|_{L^1(S^2)}/(4\pi)\) and \(L_R=\int\lambda\). This requires only a projected line transform plus the other measured angular quadrature. [Quadrature derivation](soft-physical-real-pole-domains.md)

Take the constant density \(m=1/\log3\) on \([-f,f]\), referred to a center at the origin, and \(d\perp e\). Its unit static potential wall is the nonball prolate \(\xi=2\). The [distributed-source implicit function theorem](soft-distributed-phase-sources.md) gives an actual nearby analytic soft wall for every sufficiently small positive \(kf\), scattering precisely this one traveling incident wave and satisfying the projected identity with this same prescribed density. The imaginary conormal is zero at \(k=0\) and \(O(k)\) in a fixed wall trace norm on the branch, so \(\|T_c\|_1=O(k)\) for fixed \(f\). As \(\partial_\xi\log[(\xi+1)/(\xi-1)]\ne0\) at 2, the resulting material-core coordinate is \(2-O((kf)^2)\). Dilation realizes examples at any prescribed physical frequency.

The new wall is genuinely nonaxisymmetric about its measured source line. To see this, expand the real projected wall equation on its normal graph over \(\xi=2\). In the absence of displacement its \(k^2\) coefficient consists of \(-(d\cdot x)^2/2\), the axisymmetric cosine-kernel correction \(\frac12\int |x-o-te|\,\lambda(t)dt\), and a spatial constant from the sine kernel against the \(O(k)\) imaginary wall source. The latter is spatially constant to this order since \(\sin(kr)/r=k+O(k^3)\) on the fixed collar. There is no order-\(k\) displacement; this follows directly from the same expansion and the positive static conormal \(q_0\). The order-\(k^2\) normal height is therefore \((d\cdot x)^2/(2q_0(x))\) plus an axisymmetric function, and has a nonzero azimuthal mode of order two. The uniform remainder is \(o(k^2)\) by the \(C^1\) source dependence in the implicit theorem. This wall stays a positive distance from the set of balls by convergence to the strictly prolate static shape. The full line hypothesis fails by the transverse-incidence theorem even though the projected line gives a quantitative, connected, positive-volume core for every rival.

**What worked.** The exact focal Newton potential converts positive measured density into a whole solid, including its thickness and volume. For changing phases, the constant-modulus boundary datum forces an actual rotational symmetry of every generator from the full line column; all open-segment coordinates then give first radial zero disks.

**Where it stops.** A global positive projection has not been established for arbitrary focal size on the fixed true prolate. A segment contained in a convex far carrier by itself does not provide a line potential or the projected sign bound. The transverse realization shows precisely why one must distinguish the line identity for the full complex field from the line identity for one real projected conormal.
