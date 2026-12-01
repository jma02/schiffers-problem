# What can opposite preimages tell us about a strictly buried wall?

Consider a planar sound-soft Jordan obstacle \(D\), one prescribed traveling plane, and its total \(U\) continued from the exterior across its complete wall into a collar. A strictly buried matching core \(K\Subset D^\circ\) would supply this continuation on the entire shell. Write \(Y=(\Re U,\Im U)^t\). For a counterclockwise simple closed cut \(\Gamma\) in the continued fluid let \(n_\Gamma(z)=\operatorname{wind}(Y|_\Gamma,z)\), defined off the trace image in the complex value plane. Let \(J_Y=\det DY\). All integrals in that plane use ordinary area.

### Recovering unsigned multiplicity with complete cuts

Let \(A\) be a smooth compact annular collar with a smooth depth coordinate \(s\) increasing from zero on its inner curve to one on its outer curve. Assume all levels are regular circles and \(Y\) is smooth on the collar. For \(b\in\mathbb R^2\) small set
\[
       s_b(x)=s(x)+s(x)(1-s(x))\,b\cdot x,\qquad
       n_{b,t}(z)=n_{\{s_b=t\}}(z).
\]
The end curves stay fixed, and the new cuts are still smooth nested circles: in the original product coordinates the derivative with respect to \(s\) stays positive. For almost every sufficiently small \(b\),
\[
 \lim_{N\to\infty}\sum_{j=1}^{2^N}
   \|n_{b,j/2^N}-n_{b,(j-1)/2^N}\|_{L^1(\mathbb C)}
      =\int_A |J_Y(x)|\,dx .                                           \tag{1}
\]
The left side also equals the supremum over finite ordered partitions. Thus an arbitrarily small change of the intermediate curves recovers the full unsigned Jacobian integral using their complex traces alone.

For almost every target \(z\), the preimages in \(A\) are regular, finite and disjoint from both ends, by Sard, compactness and the null area of a smooth boundary image. The winding difference between two cuts equals the sum of the signs of \(J_Y\) at the preimages in their intervening band, by degree. For each pair \(x\ne y\) of these preimages the condition \(s_b(x)=s_b(y)\) excludes at most an affine line of \(b\)'s. Indeed equality for all \(b\) would give equal depths \(0<s<1\), then \(s(1-s)x=s(1-s)y\). Fubini gives a full-measure set of \(b\)'s separating the depths for almost every target. The exceptional set is measurable by using countably many local inverse charts on the regular set. For a fixed such \(b\), discard also the images of the countably many dyadic cuts. The sums of absolute winding differences are then nondecreasing under refinement and eventually count *every* preimage of \(z\) once. Integrate by monotone convergence and the area formula. Every partition gives an upper bound of the same integral on its sum, proving (1).

The integer data for a small open set of tilts even recover the locations and signs of the individual regular preimages. For a fixed regular target away from the end traces choose one tilt separating its preimages. In a neighborhood of that tilt each unit jump of \(t\mapsto n_{b,t}(z)\) persists in the same order and has depth \(t=\alpha+b\cdot v\). Its sign is the sign of \(J_Y\) at that preimage, its affine intercept is \(\alpha=s(x)\), and \(x=v/[\alpha(1-\alpha)]\). This is exact recovery from winding numbers on complete cuts, with no stability claim or assumption that such cuts are accessible behind an unknown core.

For the physical plane, the right side of (1) is positive on every open subcollar reached by continuation from the actual exterior. Otherwise real analyticity would give \(J_Y=0\) throughout that exterior. The current \({\cal J}=\Re U\nabla\Im U-\Im U\nabla\Re U\) is divergence free, and its curl is \(2J_Y\). Its components would therefore be harmonic, bounded at infinity, and zero on the entire soft wall. In two dimensions inversion about a material point makes infinity a removable point. The maximum principle on the resulting bounded domain gives \({\cal J}=0\), contrary to \({\cal J}\to kd\) at infinity. This also applies to a collar on the inner side when there is a shared analytic continuation through the outer wall.

### What has to return behind a measured cut

Let \(B\Subset D^\circ\) be the interior of such a cut, with the continuation known on \(A=D^\circ\setminus\overline B\). Set
\[
 L_\Gamma=\int_{\mathbb C}|n_{\partial B}(z)|\,dz,\quad
 E_A=\int_A DY(DY)^t,\quad
 M=\int_{D^\circ\setminus K}YY^t .
\]
Every matching \(K\Subset B\), with arbitrary smooth shape or number of components, satisfies
\[
 H=k^2 M-E_A\succ0,\qquad \sqrt{\det H}>L_\Gamma .                     \tag{2}
\]
In fact \(H=\int_{B\setminus K}DY(DY)^t\) by the shell Dirichlet identities for both phases and their polarization. It is positive definite by continuation: a zero gradient of a real phase throughout the open fluid would force a constant, then zero by Helmholtz, contradicting the traveling incident wave at infinity. The oriented degree on \(B\setminus K\) is \(n_{\partial B}(z)\) at nonzero regular values since the entire inner trace is zero. The degree on the known annulus has the opposite sign. Thus at least \(|n_{\partial B}(z)|\) preimages, counted with the required orientation, occur behind the cut. The area formula gives \(L_\Gamma\le\int_{B\setminus K}|J_Y|\). Apply \(2|\det P|\le\operatorname{tr}(PP^t)\) pointwise to \(P=H^{-1/2}DY\) and integrate to obtain \(\int |J_Y|\le\sqrt{\det H}\). Equality when \(L_\Gamma>0\) would make \(H^{-1/2}Y\) conformal or anticonformal on an open regular patch of fixed orientation. Its components would be harmonic there and also solve Helmholtz at \(k>0\), impossible on that patch. When \(L_\Gamma=0\), positive definiteness already gives strictness. Earlier work derived scalar angular-energy and mass bounds from the winding numbers on a single cut. Equation (2) keeps the complete measured collar and the two-phase Gram matrix. [Single-cut angular energy bound](../../Schiffer_Ansh/scratchpad/soft-angular-cut-mass-and-saturation.md) · [Opposite preimages in a detached room](../../Schiffer_Ansh/scratchpad/detached-soft-gradient-image.md)

For cores star-shaped about a specified point \(o\), the unmeasured \(M\) can be removed. Write \(q=(\partial_{\nu_D}\Re U,\partial_{\nu_D}\Im U)^t\) on the outer wall and form the measured matrix
\[
 H_o=\tfrac12\int_{\partial D}((x-o)\cdot\nu_D)\,q q^t\,ds-E_A .
\]
Necessarily \(H_o\succ0\) and \(\sqrt{\det H_o}>L_\Gamma\), simultaneously for all such matching cores behind the cut. The polarized Dirichlet Rellich identity gives \(H_o-H=\frac12\int_{\partial K}((x-o)\cdot\nu_K)\, q_K q_K^t\,ds\succeq0\), with both obstacle normals pointing out of their solids. The same test applies whenever this inner quadratic form is known to be nonnegative. The outer obstacle need not be star-shaped. [Outer-wall Rellich budget](51-gauged-condenser.md)

### Actual one-plane data can cancel on every unperturbed cut

Take the disk of radius \(a\) at unit wavenumber under \(e^{ix_1}\). Reflection in the incident axis leaves its physical total invariant. Its analytic collar continuation therefore obeys \(U_a(r,\theta)=U_a(r,-\theta)\). Every concentric cut has zero winding about **every** value off its trace. More strongly, collect the values and any finitely many radial derivatives at any finite set of radii in the continuation, parametrized by the same \(\theta\). The joint trace retraces itself in reverse, so the period of every smooth one-form on this entire real vector space is exactly zero. One may include the corresponding native field and radial derivatives for a second concentric disk wherever both determinations are defined. The same two-point equality at \(\theta,-\theta\) holds for the enlarged array.

For all sufficiently small \(a\) the false inner cuts \(r=a-h\) satisfy \(\min_\theta |U_a(a-h,\theta)|\ge c_a h\) for all small \(h>0\), and their complex traces are not contained in any affine real line. To verify this, write the outer conormal as \(\sum_{m\ge0}q_m\cos(m\theta)\). Differentiating the separated disk solution and taking the Bessel Wronskian gives
\[
 q_m=-\frac{2i}{\pi a}(2-\delta_{m0})\,\frac{i^m}{H_m^{(1)}(a)} .
\]
For \(a\downarrow0\), \(|1/H_0^{(1)}(a)|\asymp 1/|\log a|\) whereas \(\sum_{m\ge1}|1/H_m^{(1)}(a)|=O(a)\). For the tail put \(y_m=-Y_m(a)\). For small \(a<1\), \(y_1>y_0>0\), and the recurrence gives \(y_{m+1}\ge(m/a)y_m\) inductively. Sum \(1/y_m\le a^{m-1}/((m-1)!\,y_1)\) and use \(y_1\asymp1/a\). The constant conormal term dominates the other modes uniformly in angle. Also \(q_1/q_2=-iH_2^{(1)}(a)/H_1^{(1)}(a)\sim-2i/a\), so the first two nonconstant cosine coefficients are linearly independent over \(\mathbb R\). Both conclusions persist for \(U_a(a-h,\cdot)/(-h)\) by uniform convergence to the conormal. This proves the assertions on the false cuts. A match with the concentric inner disk would, by continuation, force this very trace to vanish everywhere. [Separated disk solution](../../numerics/finite_list_disks.py) · [Wronskian](https://dlmf.nist.gov/10.5.E3) · [Bessel recurrence](https://dlmf.nist.gov/10.6.E1) · [Small-argument limits](https://dlmf.nist.gov/10.7)

Even the matrix test with \(o=0\) passes strictly on all sufficiently shallow concentric cuts in this physical example: \(L_\Gamma=0\), \(E_A\to0\), and the outer Rellich matrix is positive definite by the independent conormal projections and positive disk support function. The perturbed cuts in (1) detect the nonzero Jacobian missed by the concentric family. A nonzero period on an intermediate cut nevertheless permits compensation deeper inside a true shell. Neither the matrix budget nor the complete tilted-cut identity rules out every buried core, and the original strictly nested traveling-plane problem remains open.
