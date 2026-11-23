# One observation angle orders arbitrary nested small three-dimensional sound-soft solids

Let \(K\subset D\subset\overline{B_R(c)}\) be closed admissible sound-soft solids in three dimensions, with \(C^2\) walls and connected exteriors. The materials can have any finite number of components. Set \(x=kR>0\). Use \(U_J=e^{ikd\cdot y}+e^{ikr}F_J(\omega,d)/r+O(r^{-2})\) and \(\operatorname{cap}(B_R)=4\pi R\). For every individually prescribed incident direction \(d\) and observation angle \(\omega\), set
\[
Z=-4\pi e^{-ik(d-\omega)\cdot c}\{F_D(\omega,d)-F_K(\omega,d)\},\qquad
E(x)=x\left(6+\frac{1+3x}{1-3x}\right).
\]
If \(x\le .09\) then
\[
 \Re Z\ \ge\ m(E(x))\, [\operatorname{cap}(D)-\operatorname{cap}(K)],\qquad
 |\arg Z|\le 2\arcsin E(x)\quad(K\ne D),
\]
where \(m(e)=(1-e)^2\) for \(0\le e\le1/2\), and \(m(e)=1/2-e^2\) for \(1/2\le e<1/\sqrt2\). In particular \(m(E)>0.28\) for \(x\le1/16\), and \(m(E)>0.014\) for \(x\le .09\). The lower coefficient tends to one as \(x\downarrow0\), uniformly over nested pairs, including pairs with arbitrarily small capacity increment. For a proper inclusion of these regular filled solids that increment is strictly positive by the equilibrium maximum principle and positivity of the conormal on exposed outer patches. One real quadrature of a single far-field observation suffices to order the pair. These constants are sufficient bounds.

## 1. A uniformly controlled phase on a common sphere

Translate to \(c=0\). For either \(J\), let \(\mu_J\) be its positive Newton equilibrium charge, \(p=N*\mu_J\), \(N(y)=1/(4\pi|y|)\), and \(a=\operatorname{cap}(J)/(4\pi)\le R\). Thus \(p=1\) on \(J\), \(0\le p\le1\), and \(p\le1/3\) on the reporting sphere \(|y|=3R\) by comparison with \(B_R\). For the outgoing kernel \(G_k(y)=e^{ik|y|}N(y)\), start with \(T=I-G_k*(I\mu_J)\), \(I=e^{ikd\cdot y}\). At any point
\[
 |T-I(1-p)| \le \int \frac{|1-\exp(ik[|y-z|+d\cdot(z-y)])|}{4\pi |y-z|}\,d\mu_J(z) \le 2ka .
\]
Hence \(U_J-T\) is an outgoing correction with boundary datum of modulus at most \(2x\). For clarity the screened comparison used here is \(|w_g|\le\|g\|_\infty(p+b)/(1-3x)\), where \(b=(N-Y_k)*\mu_J\le ka\) and \(Y_k(y)=e^{-k|y|}N(y)\). To see this, lift a continuous trace by the Yukawa Dirichlet solution on both sides. Its modulus is at most \(\|g\|_\infty(p-b)/(1-x)\) by scalar comparison since \(p-b\ge1-x\) on the wall. Add \(2k^2G_k\) convolved with this lift to make it outgoing Helmholtz away from the wall. The absolute correction is bounded by \(2b\|g\|_\infty/(1-x)\) since \(k^2N*Y_k=N-Y_k\). The resulting boundary operator equals the identity plus an operator of norm at most \(2x/(1-x)\); inversion gives the displayed bound. [Screened estimate and independent sign check](uniform-soft-capacitary-radius-audit.md)

Combining these inequalities with \(|I-1|\le3x\) and \(1-p\ge2/3\) on the reporting sphere gives \(|U_J/(1-p)-1|\le E(x)\). This holds also for the reciprocal incidence \(-\omega\) used to evaluate the known model \(D\).

## 2. Propagate phase without controlling shape or clearance

Let \(H_J\) solve Helmholtz in \(B_{3R}\setminus J\), with zero wall values and outer data \(1-p\). Its Dirichlet ground energy is at least \(\pi^2/(3R)^2>k^2\), so the maximum principle applies. The harmonic comparison \(1-p\) has the same data and \((-\Delta-k^2)(H_J-(1-p))=k^2(1-p)\ge0\). Consequently \(H_J\ge1-p\) and \(\partial_{\nu_J}H_J\ge\partial_{\nu_J}(1-p)=q_J^0>0\) on \(\partial J\), with \(\nu_J\) pointing into the fluid.

Apply that same comparison to \(E H_J-\Re(e^{-i\theta}(U_J-H_J))\) for every real \(\theta\). Both field quotients \(U_J/H_J\) in the fluid and conormal quotients \(\partial_{\nu_J}U_J/\partial_{\nu_J}H_J\) on the wall lie in the complex disk \(|z-1|\le E\). Normal inequalities follow by differentiation into the fluid at a zero boundary value. For two numbers in that disk the least possible real part of their product is \(m(E)\): minimize \(1+E\cos t-E\sqrt{1+2E\cos t+E^2}\) for \(-1\le\cos t\le1\). The argument of a product is bounded by \(2\arcsin E<\pi/2\).

## 3. The exact difference identity

The outgoing difference outside \(D\) has Dirichlet value \(-U_K(d)\). The reciprocal representation for its far field gives
\[
 -4\pi(F_D-F_K)(\omega,d)=
 \int_{\partial D}\partial_{\nu_D}U_D(y,-\omega)\, U_K(y,d)\,dS_y.
\]
This uses one illumination of the unknown. The reciprocal field for the specified comparison obstacle is a forward calculation. Shared boundary values in this identity vanish, so contact between the solids is allowed. Integrate the disk-product bound from section 2. The static lower comparison integrates exactly:
\[
 \int_{\partial D} q_D^0(1-p_K)\,dS
 =\operatorname{cap}(D)-\int p_K\,d\mu_D
 =\operatorname{cap}(D)-\int p_D\,d\mu_K
 =\operatorname{cap}(D)-\operatorname{cap}(K).
\]
Here \(p_D=1\) throughout \(K\), including shared walls. Restoring \(c\) multiplies a translated far field by \(e^{ik(d-\omega)\cdot c}\). In the forward direction \(\omega=d\) no knowledge of the center is needed to align the real quadrature.

## Independent improvements and sign tests

An independent spherical Dirichlet-to-Neumann comparison gives a strictly positive, shape-uniform real margin for every \(kR\le1/5\). A localized inward deformation of a sphere reverses the centered real backscatter order at \(kR=.22768\). The simpler concentric radial check here finds a positive slope at .49 and a negative slope at .50, so two distinct spheres in that short interval have equal real backscatter. For an eccentric pair of nearly coincident spheres with radii .08999 and .09 at unit wavenumber, the verified real gap divided by the radius increment was above .94847 at backscatter and above 1.00798 at forward incidence. [Improved guard and local counterexample](ordered-capacity-spherical-guard.md) · [Radial test](ordered-capacity-sphere-check.py)

At small \(kR\), a real-imaginary comparison yields a lower coefficient \(1-95(kR)^2\) for \(kR\le1/20\), uniformly even with touching boundaries. Uniform relative upper bounds depend on the geometry: a long folded fluid passage can amplify a change deep in the passage relative to its static capacity increment. There is a two-sided quadratic estimate when either wall is star-shaped. [Quadratic lower bound](nested-capacity-relative-lower.md) · [Folded-passage construction](capacity-gap-folded-passages.md) · [One-star upper bound](capacity-gap-one-star.md)

## 4. A condition beyond the small-ball bound

For a specified, possibly high-frequency pair, the same comparison works inside any connected smooth reporting domain \(Q\) containing their walls for which \(k^2<\lambda_1(Q\setminus K)\). The spectrum for \(Q\setminus D\) then also has a gap above \(k^2\). If the respective physical boundary data for incidences \(d,-\omega\), after known phase rotations, lie in disks \(a_J(s)\{|z-1|\le e\}\) on the reporting wall with \(a_J(s)\ge a_*>0\) and \(e<1/\sqrt2\), the real part of the rotated difference is bounded below by \(m(e)a_*^2\) times the *relative* capacity increment in \(Q\). Here the static reference is the harmonic potential zero on \(J\) and one on the reporting wall. The same Green identity now uses the symmetric relative Green kernel of \(Q\). A known common core can give the required gap even when \(Q\) is large. Whether a particular pair passes the phase test is a separate forward calculation.

**What worked.** An ordinary absolute Rayleigh error would conceal the difference of very close nested obstacles. Propagating a phase disk to the entire wall before using the difference identity retains the exact capacity increment as a factor. Neither a field gradient lower bound uniform in the obstacle nor a path joining the two shapes was used. A single signed receiver works for all nested comparisons in the same small reporting ball.

**Where the argument stops.** Containment is essential to the positive weight in the identity. It also does not supply a shape-independent *upper* estimate proportional to the same capacity increment. The bound at larger size uses measured or modeled phase information on a reporting wall. A finite-frequency sphere check and high-frequency sign reversal are in [the numerical experiment](ordered-capacity-sphere-check.py).
