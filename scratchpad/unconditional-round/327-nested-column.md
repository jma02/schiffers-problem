# A nested collision requires more than a full turn in the measured column

Fix a positive wavenumber and one incident traveling plane in the plane or in three dimensions. Let \(K_t\), \(0\le t\le1\), be a smooth increasing family of compact sound-soft solids with smooth walls and connected exteriors. Assume the outward normal speed \(v_t\) is nonnegative and positive on some open wall patch at each time. No bound is imposed on the size, the frequency, or the number of material components. These hypotheses apply, for example, between two smooth strictly nested radial graphs over a common star center, by interpolating their radial functions.

Use probability angular measure, the free-identity unitary scattering matrix \(S_t\), the fixed physical input \(g=\delta_d\), and the smooth outgoing column \(p_t=(S_t-I)g\). The Hilbert inner product is conjugate linear in its first argument. Define, entirely from this one column along the proposed interpolation,
\[
 a(t)=-\Im\big(\dot p_t(d)+\langle p_t,\dot p_t\rangle\big),\qquad
 A=\int_0^1 a(t)\,dt,\qquad
 E=\int_0^1\frac{\|\dot p_t\|_2^2}{a(t)}\,dt .
\]
Both integrals are invariant under an increasing regular change of parameter. If the two endpoints have the same column, then
\[
                              E>2\pi.                                   \tag{1}
\]
In particular, finding **one** such interpolation with \(E\le2\pi\) separates the two candidate solids at the original frequency and prescribed direction. When \(E<2\pi\) the full normalized patterns satisfy the explicit inequality
\[
 \|p_1-p_0\|_\infty\ \ge \frac{A(1-E/(2\pi))}{1+\|p_0\|_2+\sqrt{AE/3}}.                       \tag{2}
\]
For a smooth deformation with either sign of normal speed, the stronger length criterion (4) also tests crossing endpoint shapes. Both criteria use forward solutions on the intermediate shapes as well as the prescribed incident direction.

## The sign of the deformation derivative

In this convention \(B_t=iS_t^*\dot S_t\) is the clockwise generator. Its pairing on smooth incoming densities \(h\) equals a positive normalization constant times \(\int_{\partial K_t}v_t|\partial_\nu U_{t,h}|^2\,dS\), with the normal pointing out of the solid. Indeed the shape derivative \(\dot U\) is outgoing and has boundary value \(-v_t\partial_\nu U\). Green's identity for \(\bar U,\dot U\) gives the wall contribution \(-\int v_t|\partial_\nu U|^2\). The outer contribution is \(2ikc\langle S_t h,\dot S_t h\rangle\), where \(c>0\) fixes the common incoming and outgoing flux normalization. Approximate the point mass by smooth angular densities. The incident waves converge smoothly on compact sets and the solution and its shape derivative converge on the moving-wall traces. Their smooth far-field kernels converge under evaluation against the approximants. This gives \(a(t)=\langle g,B_t g\rangle>0\), without assigning an \(L^2\) norm to the plane atom. Vanishing would force zero Cauchy data of the total on the moving patch, contradicting continuation to the traveling plane plus an outgoing field. Smooth dependence gives finite integrals on the compact regular path. As \(\|\dot S_t h\|=\|B_t h\|\), the positive-operator inequality \(B_t^2\le\|B_t\|B_t\) consequently gives \(E\le\int_0^1\|B_t\|\,dt\), also by smooth approximation. The one-column integral in (1) can be used in place of this larger operator-norm bound. [Kirsch's domain derivative, Theorem 2.1](https://people.math.ethz.ch/~hiptmair/Seminars/SHAPECALC/Papers/KIR93.pdf#page=3) · [Scattering and time-reversal conventions](319-angular-cut.md)

## The closed column and the equality case

Parameterize by \(s=A^{-1}\int_0^t a(t')\,dt'\). Then \(\int_0^1\|dp/ds\|_2^2\,ds=AE\). At an endpoint collision the evaluation term \(\int \dot p_t(d)dt\) vanishes, so
\[
                  A=-\Im\int_0^1\langle p,p'\rangle\,ds .
\]
Expand this closed \(H^1\) Hilbert-valued curve in temporal Fourier coefficients \(P_n\), with basis \(e^{2\pi ins}\). Parseval gives the exact deficit
\[
 E-2\pi=\frac{4\pi^2}{A}\sum_{n\ne0,-1} n(n+1)\|P_n\|_2^2.             \tag{3}
\]
Equality would put every \(p_t\) on the complex affine circle \(P_0+P_{-1}e^{-2\pi is}\). It is nonconstant since \(A>0\).

Choose two distinct columns at early times \(t_0<t_1<1\) on this circle. On the connected exterior of \(K_{t_1}\) write their analytic field pencil as \(U_{t_0}+cV\), with \(V=U_{t_1}-U_{t_0}\) outgoing. Every later total agrees with its pencil member in the exterior of its own obstacle, by the far-field relation and Rellich. The coefficients lie on a circle \(|c-c_*|=R\). On each later wall in the exterior of \(K_{t_1}\), the pencil's zero trace therefore implies
\[
                  |U_{t_0}+c_*V|^2-R^2|V|^2=0 .
\]
A later positive-speed patch sweeps an open subset of this exterior. To see this locally, use a wall graph at a time strictly after \(t_1\) where the normal speed is positive. For a sufficiently short subsequent interval the graph increases strictly on a smaller base, leaving an open layer outside its starting solid and hence outside \(K_{t_1}\). The displayed real analytic identity continues over that connected exterior. Its left-hand side tends to one at infinity, since \(V\) and the scattered part of \(U_{t_0}\) decay and the prescribed plane has unit modulus. This contradiction proves (1). The earlier countability theorem already rules out a physical interval in any complex affine line. Here it is the equality case in a quantitative integral with the fixed threshold \(2\pi\). [Physical columns on an affine line](41-curves-of-data.md) · [Limit of phase ordering alone](167-disk-fill.md#limit-of-an-argument-using-scattering-phase-ordering-alone)

Formula (3) also admits a bound from finitely many intermediate columns. If this finite set has maximal distance at least \(w\) from every complex affine line for some \(w>0\), then an endpoint collision requires \(E\ge2\pi+2\pi^2w^2/A\). Indeed \(\sum_{n\ne0,-1}1/[n(n+1)]=2\), so Cauchy–Schwarz in (3) bounds the uniform distance to the line containing \(P_0+P_{-1}e^{-2\pi is}\) by \(\sqrt{A(E-2\pi)/(2\pi^2)}\). Three columns whose two differences are complex-linearly independent already have positive width. Projection onto their finite-dimensional affine span suffices to compute it.

## A stronger test using length, also for crossing endpoint shapes

Let \(L=\int_0^1\|\dot p_t\|_2\,dt\). For every smooth path of the same physical class, even when the wall speeds change sign, keep \(A=\int a\) as a *signed* integral. A nonconstant path with coinciding endpoint columns must satisfy
\[
                             L^2>2\pi |A| .                            \tag{4}
\]
Indeed use normalized arclength as the parameter and reverse the closed curve if necessary to make its signed area nonnegative. Its squared derivative integral is now \(L^2\). The same Fourier calculation gives \(L^2-2\pi |A|=4\pi^2\sum_{n\ne0,-1}n(n+1)\|P_n\|^2\) in that orientation. Equality would put the continuous nonconstant path on a complex affine line. The physical countability theorem for one traveling incident wave precludes this also for unordered obstacles. Constant intervals can be removed in the arclength parametrization. For increasing walls Cauchy–Schwarz gives \(L^2\le AE\), so (4) strengthens (1). In the signed case the operator-norm bound for a positive generator need not apply. [Countability for unordered soft solids](41-curves-of-data.md)

For colliding endpoints the finite-width version in arclength is \(L^2\ge2\pi |A|+2\pi^2w^2\). Here the width \(w\) only needs three intermediate columns. This gives an additional cost even when the net signed work itself is small.

## When the endpoints differ

Put \(q=p_1-p_0\) and \(v(s)=p(s)-p_0-sq\), which vanishes at both ends. The integrated definition of \(A\) gives
\[
 A\le |q(d)|+\|p_0\|\,\|q\|
       +\left|\Im\int_0^1\langle v,v'\rangle ds\right|
       +2\left\|\int_0^1 v(s)ds\right\|\,\|q\|.
\]
Indeed the two mixed terms after integrating by parts are complex conjugates with opposite signs. For the closed curve \(v\), Fourier expansion bounds the absolute area term by \(\|v'\|_{L^2_s}^2/(2\pi)\). Also \(\int v=\int(1/2-s)v'\) gives \(\|\int v\|\le\|v'\|_{L^2_s}/\sqrt{12}\), and \(\|v'\|_{L^2_s}^2=AE-\|q\|^2\). Using \(\|q\|_2,|q(d)|\le\|q\|_\infty\) proves (2).

The same calculation in normalized arclength, keeping absolute values for the signed work, gives the stronger endpoint bound for an arbitrary smooth comparison path,
\[
  \|p_1-p_0\|_\infty\ \ge   \frac{(|A|-L^2/(2\pi))_+}{1+\|p_0\|_2+L/\sqrt3}.                 \tag{5}
\]
Here the squared derivative integral is \(L^2\) and \(\int\|v'\|^2=L^2-\|q\|^2\). No positivity of \(a(t)\) is needed.

**A fixed-frequency example above the sixth disk mode.** For a growing centered disk use the dimensionless radius \(r\) as parameter. The clockwise generator on angular harmonic \(m\) has eigenvalue \(4/(\pi r|H^{(1)}_{|m|}(r)|^2)\) by the Wronskian. Its norm is the order-zero term by Nicholson monotonicity in order. For \(M_0=|H^{(1)}_0(r)|\), Nicholson's integral and Jensen's inequality give
\[
   \frac{2}{\pi r\sqrt{1+1/(4r^2)}}\le M_0^2\le\frac{2}{\pi r}.
\]
Consequently the right side of (1) cannot be reached on any interval \([a,a+3]\), \(a\ge2\), since \(E\le6\sqrt{1+1/(4a^2)}<2\pi\). For the concrete interval \([10,13]\), \(E<6.012\) and \(A\ge6\) because the incident atom has unit order-zero coefficient and its generator eigenvalue is at least two. At the smaller endpoint \(\|p_0\|_2^2=4\sum_{m\in\mathbb Z}J_{|m|}(10)^2/|H^{(1)}_{|m|}(10)|^2\le4/M_0(10)^2<64\) by Parseval for the incident plane. The right side of (2) increases in \(A\) and decreases in \(E\) in this range. Using \(\pi>3.14\) and \(\sqrt{6\cdot6.012/3}<3.5\) gives \(\|p_1-p_0\|_\infty>1/50\). This supplies a numerical lower bound on the physical column disparity in the free-identity normalization. Uniqueness of disks is already known. Smooth dependence gives separation for nearby noncircular endpoint pairs as well. [Disk generator and normalization](167-disk-fill.md#limit-of-an-argument-using-scattering-phase-ordering-alone) · [Order-zero Hankel bounds](325-opposed-band.md#explicit-separation-from-every-centered-monopole)

## A resonant shell where the operator norm passes a full turn

In three dimensions take inner dimensionless radius \(a=8\). There is a unique outer radius \(b\in(8+\pi,56/5)\) at which the order-one spherical Hankel phase advances by \(\pi\). Indeed its phase speed is \(1-1/(1+r^2)\). At the upper endpoint the phase advance is \(16/5-\arctan(16/453)>\pi\); at \(8+\pi\) it is less than \(\pi\). At this \(b\) the spherical shell has a Dirichlet eigenvalue exactly one with all three order-one harmonics, and a strictly lower radial eigenvalue since \(b-a>\pi\). The full-operator speed norm along the growing spheres is exactly two, attained in degree zero. Its integral is therefore **greater** than \(2\pi\). Yet the one-plane integral obeys \(E<128/25<2\pi\) and the endpoint column disparity exceeds \(1/20\).

To check these numbers, let \(s_l(r)=2/(r^2|h_l^{(1)}(r)|^2)\) be the clockwise speed, with multiplicity \(2l+1\). A plane atom has squared projection \(2l+1\) on this subspace. Hence the integrand defining \(E\) is \(\sum_l(2l+1)s_l^2/\sum_l(2l+1)s_l\). The finite positive polynomial for \(r^2|h_l^{(1)}(r)|^2\) starts at one and its successive summand ratio at order \(n\ge1\) is \((2n-1)(l+n)(l-n+1)/(2nr^2)\), through \(n=l\). Thus the speeds increase with radius and decrease with degree. Divide \([8,56/5]\) into four equal panels. Through degree 20 the checker bounds the numerator at the right by \(8/5\) times the denominator at the left. All higher degrees satisfy \(s_l\le s_{20}<8/5\), hence \(s_l^2\le(8/5)s_l\) there also. This gives \(E<(8/5)(16/5)\). The order-zero contribution gives \(A\ge 2(b-a)>6\). At the inner radius the spherical plane-wave identity \(\sum_l(2l+1)j_l(8)^2=1\) and \(|h_l(8)|\ge1/8\) give \(\|p_0\|_2\le16\). Substitution in (2), which increases in \(A\) and decreases in \(E<2\pi\), yields the stated disparity. The example satisfies the usual shell multiplicity and lower-mode conditions. Its quantitative distinction is the strict separation even beyond the integrated operator-norm threshold along the same growing-wall path. [Exact rational checker](327-nested-sphere.py) · [Spherical Hankel polynomial and shell oscillation](../../Schiffer_Ansh/scratchpad/soft-nested-relative-phase-index.md#4-endpoint-checks-in-concentric-three-dimensional-balls)

## The fixed-plane threshold is crossed on distinguishable hard spheres

For the ordinary expanding Dirichlet spheres write
\[
 D(r)=\sum_l(2l+1)s_l(r),\quad N(r)=\sum_l(2l+1)s_l(r)^2.
\]
Then \(A=\int D\), \(L=\int\sqrt N\), and \(E=\int N/D\), with radius as the integration variable. These are the actual traveling-plane quantities in any incident direction. On \([8,13]\) an exact rational check gives **both \(E>13/2\) and \(L^2/A>13/2\)**. Nevertheless the monopole projection alone gives \(\|p_{13}-p_8\|_2\ge2|\sin5|>1\). This pair passes both necessary full-turn tests along its ordinary concentric expansion with a positive measured-column gap. An alternative deformation could have a different cost.

For the numerical bounds use 64 radius panels and degrees up to 24. In the denominator the omitted terms are bounded by the geometric tail of \(2(2l+1)13^{2l}/[(2l-1)!!]^2\), using the highest positive coefficient of the Hankel polynomial. Its ratio is \((2l+3)13^2/(2l+1)^3\) and decreases for \(l\ge25\), giving total tail below \(10^{-4}\). On each panel the finite numerator at the left exceeds \(13/10\) times the upper denominator at the right. Summing lower bounds on the square roots of those left numerators and upper bounds on the right denominators proves the second claim. [Exact rational checker](327-nested-sphere.py)

**Growth with shell thickness.** In fact \(E>(b-a)/6\) for every \(b>a\ge2\), and with a large inner radius the exact limiting coefficient is
\[
 \lim_{a\to\infty}\sup_{b>a}\left|\frac{E([a,b])}{b-a}-\frac32\right|=0.             \tag{6}
\]
For the explicit lower bound, putting \(z=l(l+1)/r^2<1\), the polynomial recurrence bounds its sum by \(\sum_{m\ge0}{2m\choose m}(z/4)^m=(1-z)^{-1/2}\). Hence \(s_l^2\ge4(1-l(l+1)/r^2)_+\), including the other degrees. Sum through the last \(n\) with \(n(n+1)\le r^2\) and put \(m=(n+1)^2\). This yields
\[
 N(r)\ge 4m-\frac{2m(m-1)}{r^2}
      =2r^2+\frac{2}{r^2}\bigl(m-(r^2-m)^2\bigr)\ge2r^2,
\]
since \(|r^2-m|\le n+1\). With \(J=\lfloor r\rfloor\), the second polynomial coefficient and the telescoping tail in the spherical-shell reference give
\[
 D(r)\le 2(J+1)^2+\frac{16r^4}{3J(J+2)}<12r^2\qquad(r\ge2).
\]
Here \(J+1\le3r/2\) and \(J(J+2)>r^2-1\ge3r^2/4\). Integration proves the bound.

For the sharp slope let \(l=\lfloor rx\rfloor\), with \(x\ge0\) fixed and \(r\to\infty\). The order-\(m\) polynomial summand tends to \({2m\choose m}(x^2/4)^m\). When \(x<1\), the same convergent majorant with a slightly larger \(x<\eta<1\) gives \(s_l(r)\to2\sqrt{1-x^2}\). At \(x\ge1\) every finite partial sum gives a lower limit for the positive polynomial, and the limiting infinite series diverges, so the speed tends to zero. Treat the two weighted sums divided by \(r^2\) as integrals of step functions over \(x\). The second coefficient gives \(s_l\le16r^4/[3(l-1)l(l+1)(l+2)]\) for \(l\ge2\), giving an integrable majorant \(C(1+x)\min(1,x^{-4})\) for both step functions when \(r\ge2\). Dominated convergence gives
\[
 D(r)/r^2\to\int_0^1 4x\sqrt{1-x^2}\,dx=4/3,\qquad
 N(r)/r^2\to\int_0^1 8x(1-x^2)\,dx=2 .
\]
Thus \(N/D\to3/2\), proving (6) also for intervals of arbitrarily small or large width. For fixed thickness \(h\), the same limits give \(L^2/A\to3h/2\). Both one-plane criteria therefore cross \(2\pi\) at limiting thickness \(4\pi/3\). At \(h=3\pi/2\) both ratios tend to \(9\pi/4\), while the monopole alone gives \(\|p_{a+h}-p_a\|_2\ge2\) at every \(a\). [Positive Hankel coefficients and telescoping tail](../../Schiffer_Ansh/scratchpad/soft-nested-relative-phase-index.md#4-endpoint-checks-in-concentric-three-dimensional-balls)

The bound uses no frequency derivative or second incident direction. It tests candidate endpoints along a chosen smooth path. Estimates (1) and (2) use the positive-speed hypothesis, while (4) and (5) also permit nonnested endpoint shapes. A volume interpolation and smooth outer exhaustion test touching rough nested pairs and changes of topology. The integral can exceed \(2\pi\). Thus (1) does not give arbitrary-size uniqueness for all pairs. Inside–outside duality and the earlier relative standing-cut calculation count eigenphase turns on whole operator paths. The present quantity uses the tangent and evaluation of one fixed physical column. [Relation of scattering phases to interior eigenvalues](https://doi.org/10.1098/rspa.2020.0612) · [Relative standing-cut count](../../Schiffer_Ansh/scratchpad/soft-nested-relative-phase-index.md) · [Volume barrier for arbitrary nested walls](327-nested-barrier.md)
