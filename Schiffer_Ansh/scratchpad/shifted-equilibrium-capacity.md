# Axial tests on the equilibrium potential improve the uniform capacitary radius

Let \(K\) be one admissible sound-soft solid in \(\mathbb R^n,\ n\ge3\), and let \(a=(\operatorname{cap}(K)/[(n-2)|S^{n-1}|])^{1/(n-2)}\). The sufficient condition

\[
                       \boxed{ka\le 0.3635}
\]

identifies \(K\) against every admissible sound-soft competitor from one prescribed complex plane wave. There is no prescribed diameter, location, or component-count bound. The improvement here is in three dimensions. The separately checked bound \(ka\le0.365\) in dimensions \(n\ge4\) supplies the remaining dimensions.

## 1. Independent check of the preceding one-moment and higher-dimensional tests

The [one-moment proof](soft-equilibrium-phase-hull.md) represents the convex moment body by the arc \(e^{ix}\), \(0\le x\le M\), and \(1+(M/x)(e^{ix}-1)\), \(M\le x\le2\pi\). Its proof by supporting functionals checks out. For \(f(x)=\cos(b-x)\), phase reduction modulo \(2\pi\) and clipping at \(b\) never increase the budget. If \(b>\pi/2\), the tangent join in \((b-\pi/2,b)\) is unique since \((xf'(x)-f(x)+f(0))'=xf''(x)<0\) there, and its two endpoint signs are opposite. Any earlier convex segment lies below the line by its endpoint values. In the additional initial concave segment at \(b>3\pi/2\) the function decreases but the tangent line increases. This proves the claimed majorant even for that orientation.

In its integer certificate the interpolation grids split at \(M\). On the unit-circle part the squared residual's second derivative is bounded by \(2|\alpha|\). On the remainder the representation \(W=1+iM\int_0^1e^{ivx}\,dv\) bounds the first two derivatives by \(M/2,M/3\), giving the stated second-derivative bound \(3\) for the squared residual. Hence each interval adds at most \(3h^2/8\) beyond its endpoint maxima. The second grid test reducing the scalar upper endpoint to \(s\in[1/4,2]\) also holds: outside this interval \(\log(1+s^2/(1+s^2))\le s^2\) at the small end and \(\le\log2\) at the large end, so the transfer denominator is nonpositive. On the tested interval the advertised second derivative bound \(32\) follows by direct differentiation. The two-hypothesis dual proof uses unit-disk support vectors, and both complex inner-product signs match the displayed formula. The fixed-point divisions, the real Taylor remainders and Machin bounds are outward rounded. Thus \(0.360611\) works and \(0.360612\) already fails the **one-moment relaxation**.

In dimension four the \(Q_4>3.7\) threshold in [the higher-dimensional proof](uniform-soft-capacitary-radius.md) and the previous kernel normalizations give conservative denominator \(0.06580148\) and numerator at most \(0.06314571\) at \(\kappa=0.365\). Dimension five gives \(0.56701875,\ 0.02206231\) respectively. In dimensions \(n\ge6\), the monotone gamma ratio has largest relevant even value \(\sqrt{3\pi/8}<1.086\), and the odd cost is one. The two conservative bounds are then \(0.10727842,\ 0.00863799\). Each margin is strict. [Earlier kernel audit](uniform-soft-capacitary-radius-audit.md)

**What worked.** These checks establish that an improvement in the physical three-dimensional wall residual directly improves the all-dimensional result through \(0.365\). **Where it stops.** The obstruction at \(0.360612\) allows arbitrary phase distributions constrained only by one moment. Such distributions can concentrate arbitrary positive mass on one point away from the wall point.

## 2. A further constraint from the actual conductor

In dimension three let \(N=1/(4\pi r)\), let \(\mu\) be the equilibrium measure of mass \(4\pi a\), and write \(p=N*\mu\). It equals one on \(K\) and is at most one everywhere. For each true wall point \(x\) the weight \(d\eta=N(x-y)d\mu(y)\) has integral one. Define
\[
 R=\frac{|x-y|}{a},\qquad e=\frac{x-y}{|x-y|},\qquad
 X=\kappa R(1-d\cdot e),\qquad \kappa=ka.
\]
Then \(\int R\,d\eta=1\). Evaluating the true potential at the *shifted spatial points* \(x+ab d\), for any \(b>0\), yields the extra inequalities
\[
 \int\frac{R}{|Re+bd|}\,d\eta=p(x+ab d)\le1.
\]
In particular, with \(S_0=X/(2\kappa)\), the squared denominator is \((R-b)^2+4b(R-S_0)\). These constraints follow deterministically at every wall point and do not require any sign on the physical scattering charge.

Fix \(M=0.727\) and assume \(\kappa\le M/2\). Replace \(S_0\) by \(S=(X\bmod 2\pi)/M\le S_0\), leaving \(R\) unchanged, and set \(V=R-S\). Then \(0\le S\le2\pi/M<9,\ V\ge0,\ e^{iX}=e^{iMS}\), and
\[
 \int R\,d\eta=1,\qquad
 \int g_b(S,V)\,d\eta\le1,\qquad
 g_b=\frac{R}{\sqrt{(R-b)^2+4bV}},\quad R=S+V .
\]
Increasing \(V\) in the squared denominator while holding \(R\) fixed only lowers its reciprocal. Possible axial singularities do not carry measure since the original shifted potential is finite. This is the source of the improvement over a first moment alone.

## 3. A rigorous finite verification

For \(\alpha=1.123-0.279i\), the [integer verifier](shifted-equilibrium-check.py) and its [integer multipliers](shifted-equilibrium-duals.json) prove
\[
 \left|1-\alpha\int e^{iX}d\eta\right|
 \le \frac{0.4321}{\cos(\pi/64)} .
\]
They account for the entire continuous two-variable domain, including the tail \(V\ge40\). In detail, take 64 directions \(\theta_j=2\pi j/64\) for the projected complex residual and twelve fixed shifts
\[
 b\in\{0.5,0.85,1,1.15,1.5,2.5,3.5,4.5,5,5.5,7,9\}.
\]
For each direction the stored \(13\) nonnegative integers, divided by \(10^8\), give \(\beta,\lambda_b\). Write \(\rho=0.4321\). The program checks pointwise
\[
 \Re(e^{-i\theta_j}(1-\alpha e^{iMS}))
 \le \rho-\beta-\sum_b\lambda_b+\beta R+\sum_b\lambda_b g_b .
\]
Integration and the preceding constraints yield an upper bound of \(\rho\) for that projection. A direction within \(\pi/64\) of the argument always exists, giving the asserted complex modulus bound.

The verification partitions \(0\le S\le9,\ 0\le V\le40\) and adds its infinite tail. On a rectangle \([s_0,s_1]\times[v_0,v_1]\), set \(r_j=s_j+v_j\), \(j=0,1\). A lower bound on \(g_b\) is
\[
 \frac{r_0}{\sqrt{\max((r_0-b)^2,(r_1-b)^2)+4bv_1}} .
\]
When \(v_1=\infty\) use \(r_0/(r_0+b)\) instead, from \(V\le R\). The left side has absolute \(S\) derivative at most \(|\alpha|M<1\), so its midpoint upper interval bound plus the larger half-width is an upper bound everywhere. The trigonometric calculation uses integer outward rounding and degree-64 Taylor polynomials with an absolute next-term bound, and \(\pi\) is enclosed by Machin's identity. The square root in the rectangle's denominator is rounded **up** using integer square root. If a box is inconclusive it is bisected. The certificate completed after visiting 131,514 rectangles. The [optional search script](shifted-equilibrium-search.py) was used to choose multipliers; its floating-point output is not an assumption of the verifier.

Use \(-\alpha G_k*(I\mu)\) for the outgoing comparison, as in the preceding phase test. With \(Q=2^{1/3}\pi,\ t=\kappa/Q,\ s=0.934,\ A=s^{-2}\), the Yukawa correction bound is \(L=t[1+A(1-e^{-sQ})]/[1-(2+A)(1-e^{-s\kappa})]\). The verifier uses rational Taylor bounds for decreasing exponentials to check
\[
 |\alpha|t+L\,\rho/\cos(\pi/64)<0.9995
\]
at \(\kappa=0.3635\). Since \(t,L\) increase in \(\kappa\) in this range, and the same relaxed moment constraints were proved for every smaller \(\kappa\), this gives the full interval. The strict margin still holds on a slightly larger equilibrium sublevel, which forces the usual capacity-volume confinement and excludes all admissible soft rivals.

**What worked.** A narrow spatial concentration along the incident axis increases at least one shifted Newton potential. Twelve such bounds suffice to improve the certified physical cutoff beyond the maximum permitted by the arbitrary one-moment model. **Where it stops.** The twelve-shift relaxation drops most of the equilibrium constraints and the verifier supplies a sufficient constant. It does not claim optimality or handle sound-hard obstacles.

## 4. Combining the geometric trial with two Yukawa screening masses

In three dimensions the [two-screening-mass transfer estimate](soft-yukawa-two-masses.md) is independent of the trial scalar. Use the geometric trial above, \(\alpha=1.123-0.279i\), with this newer transfer to obtain the stronger sufficient condition \(ka\le0.376\). To check the range beyond \(\kappa_0=0.3635\), fix the true wall point, equilibrium measure and direction. At any \(\kappa\ge\kappa_0\) the phase \(X_\kappa=\kappa R(1-d\cdot e)\) is a positive multiple of \(X_{\kappa_0}\) for exactly the same geometry and probability weights. Thus
\[
\left|1-\alpha\int e^{iX_\kappa}\,d\eta\right|
\le \frac{0.4321}{\cos(\pi/64)}+2|\alpha|(\kappa-\kappa_0),
\]
since \(\int R\,d\eta=1\). Below \(\kappa_0\) use the original geometric estimate.

Put \(L=1+2\kappa+4\kappa^2/3\), define \(M\log M=2\kappa L\), and set \(t=\kappa/(2^{1/3}\pi)\) and \(D=1-1.0972\kappa L\). At \(p\le t\) the modulus of the physical scattered field is bounded by
\[
|\alpha|t+\left(\frac{0.4321}{\cos(\pi/64)}+
 2|\alpha|(\kappa-\kappa_0)\right)
 \frac{Mt(2-e^{-\kappa L/(Mt)})}{D}.
\]
This is increasing on \([\kappa_0,0.376]\). For the numerator use that \(v(2-e^{-b/v})\) increases in both \(b,v>0\). The [rational endpoint check](shifted-two-screening-check.py) bounds the entire expression by \(0.998\) at the right endpoint. The slightly enlarged potential level and two-nodal-domain volume contradiction in the transfer proof now apply unchanged.

**What worked.** The stronger boundary residual and the stronger linear transfer use independent properties of the true conductor, so the improvements can be combined. **Where it stops.** The extension from \(0.3635\) uses only the mean phase variation and does not optimize the trial at the larger endpoint.
