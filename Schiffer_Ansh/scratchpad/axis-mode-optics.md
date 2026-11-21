# Recovering the offset of a proposed rotation axis from one three-dimensional far-field column

Use the three-dimensional outgoing normalization $U^s(r\omega)=e^{ikr}F(\omega,d)/r+O(r^{-2})$, with ordinary area measure $dS$ on the unit sphere, one prescribed plane wave, and $k>0$. Write $F(\omega)=F(\omega,d)$ for the measured column. For a proposed affine rotation axis $c+\mathbb R e$ define $f_c(\omega)=e^{ik c\cdot(\omega-d)}F(\omega)$, and let $R_t$ denote rotation by $t$ about the parallel axis through the coordinate origin. Define

$$P_m f(\omega)=\frac1{2\pi}\int_0^{2\pi}e^{-imt} f(R_t\omega)\,dt.$$

For a fixed nonaxial direction $e$, the far field determines **at most one possible affine line parallel to $e$**. Its transverse displacement is computable from a single observation latitude. Consequently one nonaxial incident plane wave distinguishes any two bounded $C^2$ sound-soft or sound-hard obstacles of revolution with parallel axes, even when the positions of their axes are independently unknown. The soft or hard type can also be unknown for each candidate. Connected exteriors suffice.

## 1. Exact optical identities on every mode

If the proposed axis is a true rotation axis, then for every $m\in\mathbb Z$,

$$\Im(P_m f_c)(d)=\frac{k}{4\pi}\int_{S^2}|P_m f_c|^2\,dS.$$

For nonaxial incidence **both sides are strictly positive for every $m$**, including at an exactly perpendicular incidence. No cutoff by the size of the obstacle is needed.

Work in coordinates centered at $c$. Write $K(\omega,d')$ for the resulting two-direction kernel. For a finite superposition of plane waves, the real homogeneous boundary condition gives zero integrated imaginary flux. The incident field is entire and has zero integrated flux, the scattered flux tends to $k$ times its far-field squared norm, and the plane-wave cross terms contribute $-4\pi$ times the imaginary part of the forward pairing. Polarization gives

$$
\frac{K(x,y)-\overline{K(y,x)}}{2i}
=\frac{k}{4\pi}\int_{S^2}\overline{K(\omega,x)}K(\omega,y)\,dS(\omega).
$$

All normalizations follow also by polarizing the three-dimensional physical flux calculation in [the optical theorem check](intensity-symmetry.md). Approximation by finite weighted sums on the incident circle is valid by continuity of the kernel and of its far fields. Rotational covariance says $K(\omega,R_t d)=f_c(R_{-t}\omega)$. An incident density $e^{imt}dt/(2\pi)$ on this circle has scattered far field $P_m f_c$. Pairing the forward trace with the conjugate incident density gives $(P_m f_c)(d)$ since $P_m f_c(R_t d)=e^{imt}(P_m f_c)(d)$. This proves the modal identity. Shifting the origin along $e$ multiplies each mode by the same unit-modulus latitude-dependent phase, equal to one on the incidence latitude, and leaves the identities invariant.

The incident mode, up to a fixed nonzero constant, is $J_m(kb\rho)e^{im\varphi+ika z}$, where $a=d\cdot e$ and $b=\sqrt{1-a^2}>0$. If its scattered far field vanished then Rellich would make it obey the homogeneous wall condition by itself. Choose a support point in a direction with both nonzero axial and nonzero transverse components. The outward normal is the chosen direction. Such a point lies off the axis since a normal at an axial point of a smooth invariant wall must be axial. Nearby, write the meridian wall as a graph $z=z(\rho)$ because $\nu_z\ne0$. Both $\nu_z$ and $\nu_\rho$ are nonzero on a smaller patch, and $\rho$ covers an open interval. The soft condition forces $J_m(kb\rho)=0$ there. The hard condition, after dividing out the nonzero common phase, reads

$$kb\nu_\rho J_m'(kb\rho)+ika\nu_z J_m(kb\rho)=0.$$

Its real part forces $J_m'=0$ on the interval. Both conclusions contradict the nonconstant entire Bessel function. [Jacobi–Anger expansions](https://dlmf.nist.gov/10.12)

The full polarized identity also gives a finite-rotation test that needs only the measured column. With $C=k/(4\pi)$,

$$
\frac{f_c(R_{-t}d)-\overline{f_c(R_t d)}}{2i}
=C\int_{S^2}\overline{f_c(\omega)}f_c(R_{-t}\omega)\,dS.
$$

For example its real part and the ordinary optical theorem imply

$$2\Im f_c(d)-\Im f_c(R_t d)-\Im f_c(R_{-t}d)
=C\|f_c\circ R_t-f_c\|_2^2.$$

At a fixed known point $c$, put $e$ on the unit circle of any plane of directions containing $d$, and fix $t/(2\pi)$ irrational. The difference of the two sides is real analytic in $e$, by the rotation formula and real analyticity of the far field. At $e=d$ the left side is zero and the right side is strictly positive unless $f_c$ is rotationally symmetric about $d$. Consequently, when $f_c$ lacks this symmetry, only finitely many directions in that plane through $c$ can be symmetry axes of obstacles with the data. This observation requires $c$ to be fixed across the family.

In fact there are **at most two** such unoriented directions in that plane. Put $X_e f(\omega)=(e\times\omega)\cdot\nabla_{S^2}f(\omega)$, the generator of the rotations. The second derivative at $t=0$ of the finite-rotation test gives

$$Q_c(e)=-\Im(X_e^2 f_c)(d)-C\int_{S^2}|X_e f_c|^2\,dS=0.$$

This is a real homogeneous quadratic form on the three components of $e$. Moreover $X_d^2 f_c(d)=0$, since $R_t d=d$ for rotation about $d$. Hence $Q_c(d)=-C\|X_d f_c\|_2^2<0$ unless $f_c$ is rotationally symmetric about $d$. A nonzero real homogeneous quadratic restricted to a two-plane has at most two zeros in the real projective line of directions, counted without multiplicity. For example, inside a specified meridian plane take a unit vector $w\perp d$ and compute $Q_c(d),Q_c(d+w),Q_c(w)$. These determine its directional quadratic including a possible root at $w$. Higher optical moments may be used as further exact filters on these two roots.

This also bounds axes of unknown position in any nonzonal measured meridian plane. A measured plane is obtained by first removing the forward transverse phase gradient by a translation and then taking a meridional reflection symmetry plane of the resulting pattern. Such planes contain every possible generating axis and are finite in number for a nonzonal centered pattern. If a plane admits two different generating axes, the unique offset derived below makes them nonparallel. Their intersection $c$ is the unique nonremovable singularity of the resulting punctured continuation of the scattered field by the [two-axis growth theorem](oblique-axis-growth.md). Applying that theorem to every further line and the first line makes all axes in the plane concurrent. The preceding quadratic thus applies to all of them. Centering at this $c$ cannot create axial zonality if the forward-phase-corrected pattern was nonzonal. Indeed any center yielding axial zonality has the same transverse projection onto $d^\perp$ as the forward-phase correction, while a translation parallel to $d$ preserves zonality. With $M$ measured meridian planes this gives at most $2M$ distinct candidate lines; each line supports at most one obstacle of either homogeneous type by the final argument below.

### A certificate directly on the real observation sphere

It is also possible to jointly constrain tilt and offset without a puncture calculation or any complex continuation. Work at the forward-phase-corrected origin and fix a measured meridian plane with unit tangent $u\perp d$ and unit normal $v=d\times u$. Every nonaxial line in that plane is uniquely encoded by the unnormalized direction $e=u+\lambda d$ and signed scalar $h$ determined by $c\times e=h v$ for any point $c$ on the line. Write $f$ for the data centered at the chosen fixed origin and put

$$T_{e,h}=X_e+ik h(v\cdot\omega).$$

The second term denotes multiplication. Differentiating the translation phase gives $X_e^r f_c=e^{ikc\cdot(\omega-d)}T_{e,h}^r f$. For every $j\ge1$ the optical modal identity, multiplied by $m^{2j}$ and summed, therefore yields a real polynomial equation

$$P_{2j}(\lambda,h)=(-1)^j\Im(T_{e,h}^{2j}f)(d)-C\int_{S^2}|T_{e,h}^j f|^2\,dS=0.$$

Its total degree is at most $2j$. The normalization $e=u+\lambda d$ follows by homogeneity from the unit-vector equation. It is harmless that $X_e$ then parametrizes rotations at speed $|e|$. The quadratic part of $P_2$ in the variables $(\lambda,h)$ is

$$-C\|\lambda X_d f+ik h(v\cdot\omega)f\|_2^2.$$

Indeed the vector field $X_d$ and the multiplier $v\cdot\omega$ both vanish at $\omega=d$, so their linear combination and every positive power evaluate to zero there. This quadratic part is negative definite whenever no transverse shift makes the data zonal about $d$. If its squared norm vanished with $\lambda=0$, then $h=0$ since $f$ is nonzero on an open subset of the sphere. If $\lambda\ne0$, a real shift $c$ with $c\times d=(h/\lambda)v$ would give $X_d f_c=0$, contrary to that nonzonality.

Consequently $P_2=0$ in each measured plane is a bounded ellipse, a single point, or the empty set. An empty ellipse excludes that entire meridian. A one-point ellipse gives both the axis tilt and its affine offset directly. For a nondegenerate ellipse, if $P_4$ is not identically zero on it, Bézout's theorem gives at most eight admissible points for the pair of tests $P_2=P_4=0$. Any higher even moment or any of the strict mode tests can then exclude more of those points. If one line survives across all the measured meridians, the common-axis theorem proves uniqueness of the obstacle and type in the nonaxially illuminated class. This finite test uses real-sphere integrals and forward derivatives. A shared conic factor in the fourth moment can make it inconclusive.

For an independent normalization check, the [numerical experiment](axis_mode_optics_test.py) uses the explicit partial-wave kernel of a sound-soft sphere at $ka=1.7$ and applies a known displacement in the transverse plane. With 48 Gauss–Legendre latitudes and 128 azimuths, the largest optical defect for $m=0,\ldots,4$ was $1.11\times10^{-15}$ at the true axis and $0.215$ at the parallel line through the incorrect origin. The smallest tested right side was $2.76\times10^{-7}$.

**What worked.** The exact single-column equalities are independent for each mode, and missing modes exclude a proposed nonaxial axis for both homogeneous boundary conditions. **Where it stops.** The ordinary optical theorem is their sum and loses the dependence on the proposed direction. The finite-rotation test alone does not specify the center.

## 2. Two azimuthal factorials

If the obstacle is invariant about the proposed line, there are finite constants $A,C_0$ depending on this fixed obstacle, the origin and $k$, such that

$$\sup_{\omega\in S^2}|P_m f_c(\omega)|\le C_0\frac{A^{|m|}}{(|m|!)^2}.$$

The first factorial comes from the incident mode on an enclosing ball. In the plane-wave integral for this mode, expand the transverse exponential in its Taylor series. Its degree-$j$ term has azimuthal frequencies at most $j$, so only $j\ge |m|$ enter. On a fixed ball the absolute sum of that tail is bounded by $C_1 A_1^{|m|}/|m|!$. The same estimate, after enlarging $A_1$, holds for each fixed number of spatial derivatives. Differentiating the phase multiplies the angular integrand by a trigonometric polynomial of bounded degree, hence shifts the factorial by only a fixed integer. This gives the bound on the incident boundary trace or incident normal derivative for every mode.

Continuity of the fixed-obstacle outgoing Dirichlet or Neumann problem bounds the scattered Cauchy data on an enclosing sphere by $C_2 A_1^{|m|}/|m|!$. For example use the usual trace norm for the boundary condition, the solution estimate on a bounded exterior annulus, and interior regularity on a strictly enclosing sphere. Rotations commute with the exterior problem and with the sphere's normal derivative. Thus its two Cauchy traces have pure azimuthal order $m$, and its far field is $P_m f_c$.

In Green's far-field integral on that sphere the testing kernels are $e^{-ik\omega\cdot y}$ and its normal derivative in $y$. Integration against pure order-$m$ traces uses only the opposite azimuthal Fourier modes of these kernels as functions of $y$. The same transverse Taylor-tail argument gives the second factorial, uniformly in every real $\omega$. The normal derivative on a sphere adds a trigonometric polynomial of bounded degree. Multiplying the bounds and integrating on the fixed sphere proves the claim.

**What worked.** Rotational symmetry lets the same angular order be imposed separately on the incoming wave and on the outgoing test. Each application contributes its own factorial. **Where it stops.** This controls azimuthal order. A bound of the same strength for the full spherical-harmonic degree does not follow from a single axis.

## 3. Exact recovery of the offset

Choose real unit vectors $u,v,e$ forming an orthonormal frame, with $u=(d-ae)/b$ and $v=e\times u$. Parametrize the observation latitude through $d$ by the complex coordinate $\zeta=e^{i\varphi}$,

$$
\omega(\zeta)=a e+\frac b2(\zeta+\zeta^{-1})u+\frac{b}{2i}(\zeta-\zeta^{-1})v.
$$

The uncentered latitude data $H(\zeta)=F(\omega(\zeta))$ continue holomorphically to $\mathbb C^*$ via the usual far-field integral on any fixed enclosing sphere. This continuation can equally be obtained from the measured Laurent coefficients. $H(1)=F(d)\ne0$ by the optical theorem and nontrivial scattering of a single plane wave.

If the proposed direction $e$ is valid, write $H_c(\zeta)=f_c(\omega(\zeta))$. Its two-sided Laurent coefficient estimate from section 2 yields $\log^+|H_c(\zeta)|\le C(1+\sqrt{|\zeta|})$ for $|\zeta|\ge1$. Indeed $\sum_{m\ge0}x^m/(m!)^2\le e^{2\sqrt x}$ and the negative-indexed sum is bounded there. Its circular mean of $\log|H_c|$ is a finite convex function of $\log r$ by the annular Jensen formula, since $H_c$ is holomorphic and not identically zero. A supporting line gives a lower bound $-C(1+\log r)$ for $r\ge1$. Hence the circular mean of $|\log|H_c||$ is $O(\sqrt r+\log r)$, including the integrable logarithms at isolated circle zeros.

The affine translation factor gives $H=e^{A\zeta+B/\zeta+C_1}H_c$, with

$$A=-\frac{ikb}{2}\,(c\cdot u-i c\cdot v).$$

Both independent transverse coordinates of the axis are therefore recovered by the explicit complex limit

$$
A=2\lim_{r\to\infty}\frac1{2\pi r}\int_0^{2\pi}e^{-it}\log|H(r e^{it})|\,dt.
$$

Indeed the first angular moment of $\Re(Are^{it})$ is $Ar/2$. The $B/\zeta$ term contributes $O(1/r)$ before division by $r$, the constant contributes zero, and the entire remaining term is $O(\sqrt r+\log r)$ in angular $L^1$. This proves the asserted limit and uniqueness of the offset for each proposed direction. It is an exact analytic-continuation formula for noiseless data.

Two obstacles of revolution with parallel axes producing the same column now have the same actual line when the incidence is nonaxial. Isolate a common azimuthal order $|m|>kR$, with a ball of radius $R$ about a point on the line containing both obstacles. The real flux of the projected field vanishes on every soft or hard wall. Subtract Green's identity on the unbounded joint exterior from its identity on each full physical exterior. In the bounded discrepancy, $|\nabla U_m|^2-k^2|U_m|^2\ge(m^2/R^2-k^2)|U_m|^2$. A difference of shapes gives an open set where $U_m=0$, contradicting its nonzero entire incident part and outgoing scattered part. The finite-perimeter proof of the subtraction also handles arbitrary wall intersections. Equal shapes carrying different boundary types would impose zero Cauchy data on their common wall and are likewise impossible. [Common-axis flux proof](hard-nonaxial-common-axis.md)

**What worked.** A displacement transverse to the axis has azimuthal complex growth of order one, and the centered physical pattern has order at most one half. Their separation recovers the displacement and strengthens common-axis identification to parallel axes of unknown position. **Where it stops.** Two different nonparallel trial axes probe different complex curves. A comparison of two offsets for a single fixed direction does not exclude them.

## 4. A two-sheet bound for arbitrary intersecting axes

Suppose two nonparallel generating axes, with unit directions $a,b$, intersect at $c$. The directions $a,b,d$ may span three dimensions. In coordinates centered there write $Q=\{\omega\in\mathbb C^3:\omega\cdot\omega=1\}$, $X=a\cdot\omega$, $Y=b\cdot\omega$, and $s=n\cdot\omega$ for the unit normal to the plane of the two axes. Then

$$s^2=1-q_2(X,Y),$$

where $q_2$ is the positive-definite real quadratic form expressing the squared norm in the real plane in these coordinates. Both sheets satisfy $|\omega|\le C(1+|X|+|Y|)$; this follows by taking the absolute value of the square identity for $s$ and bounding the planar components by linear functions of $X,Y$. For either generating nonaxial axis the complex-rotation estimate in [the growth proof](oblique-axis-growth.md) gives $\log^+|F_c|\le C(1+|a\cdot\omega|+\sqrt{|d\cdot\omega|})$, with the same form for $b$. Thus on *both sheets*

$$\log^+|F_c|\le C(1+|X|+\sqrt{|Y|}),\qquad
\log^+|F_c|\le C(1+|Y|+\sqrt{|X|}).$$

Reflection symmetry about the plane of the two axes is unnecessary. On $Q$ decompose $F_c=g_0(X,Y)+s g_1(X,Y)$ using the even and odd parts under that reflection. The resulting functions are entire on $\mathbb C^2$: off $q_2=1$ this follows by using the two roots, and on the branch locus $dq_2\ne0$ so the convergent Taylor series in the local coordinate $s$ have the corresponding parity. The odd part divided by $s$ is even and descends in $s^2$. The function $g_0$ has the two bounds just displayed. For $g_1$ choose at every $(X,Y)$ a circle $|t|=r$, $1\le r\le4$, where $r$ has distance at least $1/4$ from the moduli of the two roots of $1-q_2(X+t,Y)$. Removing two intervals of length at most $1/2$ leaves such an $r$. The leading coefficient in $t$ is the fixed nonzero number $-q_2(1,0)$, so $|s|\ge\sqrt{q_2(1,0)}/4$ on that circle. The even and odd data on it have both bounds with at most a change of constants, since $|t|\le 4$. The maximum principle for $g_1(X+t,Y)$ carries the estimates to $t=0$.

Cauchy's formula for each entire $g_j$ applied with radii $(i+1,(l+1)^2)$ and $((i+1)^2,l+1)$ bounds its $X^iY^l$ coefficient by the geometric mean, $C^{i+l+1}/(i!l!)^{3/2}$. Restriction to the real sphere and polynomial truncation therefore give $|(F_c)_{\ell m}|\le C'^{\ell+1}/(\ell!)^{3/2}$ in every orthonormal harmonic basis. Multiplication by the real linear coordinate $s$ only shifts the truncation degree by one and costs a polynomial factor. This proves the three-halves exponent for every intersecting nonparallel pair, including the orthogonal triple.

**What worked.** The even and odd branches preserve two distinct anisotropic growth bounds, so the incident direction may lie outside the axes' plane. **Where it stops.** This local-coordinate argument begins with an actual common center. The separate complex-center proof is needed to show that two initially skew generating axes cannot occur.
