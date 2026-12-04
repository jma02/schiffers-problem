# The grazing points themselves clear a logarithmic inward collar

The subsequent [positive-real Fock theorem](fock-positive-real-nonvanishing.md) and [logarithmic shadow transfer](logarithmic-shadow-transition-clearance.md) extend the material exclusion to the entire illuminated side and to any fixed multiple of \(k^{-1/3}\log k\) in shadow-side arclength.

Fix a planar smooth compact positively curved sound-soft Jordan obstacle \(D\) and a real incident unit vector \(d\). Assume the wall is analytic in neighborhoods of its two grazing points \(p_*\), where \(d\cdot\nu=0\). Let \(U_k\) denote its physical total field. There exist \(c,c_1>0\) such that for **each fixed \(B>0\)** and all sufficiently large \(k\), its analytic continuation satisfies
\[
 |U_k(p-\rho\nu(p))|\ \ge\ c_1 k^{2/3}\rho,\qquad
 0<\rho\le B\log k/k,\qquad
 {\rm dist}_{\partial D}(p,p_*)\le c k^{-1/3}.                 \tag{1}
\]
This includes the exact two grazing normals and points on the shadow side. A strictly buried equal-data rival, even with arbitrarily many smooth components, has no material in these collars. This complements the [strictly illuminated arc estimate](inner-clearance-on-an-illuminated-analytic-arc.md).

## The pressure at zero Fock parameter

In an arclength wall parameter \(s\), write \(q=e^{-ikd\cdot p}\partial_\nu U_k\). On either grazing patch the Melrose–Taylor expansion gives
\[
 k^{-2/3}q(s)
  =b_{00}(s)\Psi(k^{1/3}Z(s))+o(1)                             \tag{2}
\]
uniformly for bounded \(k^{1/3}|s-s_*|\); for each finite \(j\) the derivatives \((k^{-1/3}\partial_s)^j(k^{-2/3}q)\) are bounded there. Here \(Z\) has a simple zero. The coefficient \(b_{00}(s_*)\ne0\): matching the leading illuminated coefficient gives \(a_0 b_{00} Z=2i\,d\cdot\nu\), where \(a_0\ne0\) is the linear asymptotic coefficient of \(\Psi\). Both sides have a simple zero before division by \(Z\), since the curvature is positive. These normalizations are specified in (5.1)–(5.8), (5.13)–(5.15) of [Domínguez, Graham and Smyshlyaev](https://api.newton.ac.uk/website/v0/events/preprints/NI07004#page=16), using the [Melrose–Taylor physical pressure expansion](https://doi.org/10.1016/0001-8708(85)90093-3).

At zero the Fock integral (5.3) is nonzero. On rotating its integration variable by \(e^{2\pi i/3}\), its value is a nonzero phase times
\[
       \int_{-i\infty}^{i\infty}\frac{dz}{\operatorname{Ai}(z)}
       =2\pi i\sum_{j\ge1}\frac1{\operatorname{Ai}'(-a_j)},       \tag{3}
\]
where \(-a_j\) are the negative Airy zeros in order of increasing modulus. Indeed the ends of the rotated contour are in the two open decay sectors of \(1/\operatorname{Ai}\), with \(\pi/3<|\arg z|<\pi\); they can be moved to the imaginary axis within these sectors without crossing the negative zeros. The rotated contour in (5.3) crosses the negative-axis direction only at its origin, so it passes to the right of every pole. For the left semicircular closure take radii with \(2R^{3/2}/3+\pi/4\) equal to a sine extremum. Off a fixed small angular neighborhood of the negative axis the reciprocal is exponentially small. For \(z=-Re^{iu}\) with \(|u|\) small the Airy oscillatory expansion has leading sine of \(2R^{3/2}e^{3iu/2}/3+\pi/4\) and normalized additive error \(O(R^{-3/2}e^{|\operatorname{Im}(2R^{3/2}e^{3iu/2}/3)|})\). For \(|u|<R^{-3/2}\) the sine's real phase is within \(O(R^{-3/2})\) of an extremum. For the remaining angles its imaginary part in the argument gives a lower bound by a hyperbolic sine. Thus the reciprocal is \(O(R^{1/4}e^{-cR^{3/2}|u|})\); its arc integral is \(O(R^{-1/4})\). This proves (3). The simple zeros have alternating derivatives starting with positive sign. Their absolute values strictly increase, because
\[
  \frac{d}{dx}\big(\operatorname{Ai}'(-x)^2+x\operatorname{Ai}(-x)^2\big)
     =\operatorname{Ai}(-x)^2.
\]
They diverge by the real-axis Airy asymptotic. The sum in (3) is strictly positive before multiplication by \(2\pi i\). Consequently (2) has modulus bounded below by a positive constant for sufficiently small \(c\) in (1), uniformly on both sides. [Airy asymptotics](https://dlmf.nist.gov/9.7) · [Airy zeros](https://dlmf.nist.gov/9.9)

## Transfer through the physical wall

Use a local analytic conformal coordinate \(X(s,t)\) with \(X(s,0)\) the arclength parametrized wall and \(X_t(s,0)\) the inward normal. Orient the arclength accordingly. Put \(\chi=d\cdot X\), \(A=|X_s|^2\) on the real chart, with its analytic complexification. Thus \(\Delta\chi=0\) and \(\chi_s^2+\chi_t^2=A\). Fix a foot \(s_0\) in (1), and set
\[
 S=k^{1/3}(s-s_0),\quad T=k^{2/3}t,\qquad V=e^{-ik\chi}U_k(X).
\]
The continued equation is
\[
 V_{TT}=-k^{-2/3}V_{SS}-2i\chi_s V_S-2i k^{1/3}\chi_t V_T.     \tag{4}
\]
The coefficients have uniformly bounded holomorphic norms on a fixed scaled polydisk about zero: \(\chi_t(s_0,0)=O(k^{-1/3})\), and the unscaled chart and its derivatives are bounded on a fixed complex neighborhood. On \(T=0\) the value is zero, and \(V_T=-k^{-2/3}q(s)\). By (2) all its finitely many tangential derivatives are bounded on a fixed real \(S\)-interval, and \(|V_T(0,0)|\ge c_0>0\).

For an arbitrary fixed \(m\ge3\), let \(P_m\) be the total degree \(m\) Taylor polynomial of \(V\) in these scaled variables at the origin. Its coefficients are uniformly bounded in \(k,s_0\) for fixed \(m\). To obtain every normal jet from (4) induct on its normal order: the \(V_{SS}\) term has the same total order but two fewer normal differentiations. The other terms only require lower total orders or fewer normal differentiations. In particular \(P_m(S,0)=0\). Its residual in (4) has zero Taylor coefficients through degree \(m-2\); bounded analytic coefficients on the scaled polydisk give an absolute bound \(C_m(|S|+|T|)^{m-1}\) on a smaller polydisk.

Write \(L=B\log k/k\) and take \(s,t\) in a complex box of any fixed multiple of \(L\) around \((s_0,0)\). The approximate physical field \(e^{ik\chi}P_m(S,T)\) has Helmholtz residual for the conformal operator \(\partial_s^2+\partial_t^2+k^2A\) bounded by
\[
 C_{m,B} k^{4/3+C_B}(C_B k^{2/3}L)^{m-1}.
\]
Here \(k^{4/3}\) reverses the scaled equation and \(\exp(ik\chi)\) contributes at most \(k^{C_B}\). The constant in this exponent is independent of \(m\). On the real wall interval \(|s-s_0|\le C L\), Taylor's formula applied to the actual scaled conormal gives derivative error
\[
 \left|\partial_t(U_k(X)-e^{ik\chi}P_m)(s,0)\right|
       \le C_m k^{2/3}(C k^{1/3}L)^m.
\]
Indeed \(\partial_T P_m(S,0)\) is exactly the tangential Taylor polynomial of degree \(m-1\) of \(\partial_TV(S,0)\).

This last derivative has a holomorphic bound \(C_{B,m}k^{P_B}\) on a complex \(s\)-disk of radius \(CL\), with \(P_B\) independent of \(m\). For the native field, \(e^{kv}U_k(x)\) is harmonic in three real dimensions and vanishes on the analytic product wall. Its exterior norm on a larger ball of radius \(C'L\) is polynomial: the global real conormal is \(O(k)\) by the wall expansion and its global bound, and its single-layer representation on the compact smooth wall bounds \(U_k\) by a polynomial there (the two-dimensional kernel has an integrable logarithm near its pole). Uniform analytic boundary estimates after unit rescaling give the holomorphic extension on the complex \(CL\) box. A derivative costs one factor \(O(1/L)\). For the polynomial approximant the same bound follows explicitly. Details of this harmonic lift are in the [illuminated collar proof](inner-clearance-on-an-illuminated-analytic-arc.md). On either half of the complex tangential disk, the two-constants theorem transfers the small real interval bound to a fixed smaller complex disk: the harmonic measure of its diameter is bounded below by a fixed positive constant on the smaller half-disk. Thus the complex conormal error \(g\) and the complex PDE residual \(E\) can both be made \(O(k^{-M})\) for any fixed \(M\) by choosing \(m=m(B,M)\) large enough. Fixed enlargement factors in these boxes are chosen first.

For clarity the continuation of the error \(w=U_k(X)-e^{ik\chi}P_m\) now costs at most a power of \(k\), uniformly down to zero normal depth. Its equation is \(w_{tt}+w_{ss}=E-k^2Aw\), with zero value and derivative \(g\) at \(t=0\). The complex d'Alembert formula contributes \(t\int_{-1}^1 g(s+iut)\,du/2\) from the initial derivative and contributes
\[
 \int_0^t (t-v)\int_{-1}^1
        (E-k^2Aw)(s+iu(t-v),v)\,\frac{du}{2}\,dv
\]
from the source. This identity follows by differentiation for analytic data. For real \(t\ge0\) the imaginary shifts remain in the complex box, since at each integration the available width decreases by at most the change of depth. Its iterated majorant is bounded by \((t\|g\|+t^2\|E\|)\exp(Ckt)\) up to a fixed multiple of \(L\). Choosing \(M\) sufficiently large yields \(|w|\le t k^{-2}\) for all such points with real tangential coordinate sufficiently near the foot.

Finally a straight physical inward normal of length \(\rho\) has chart \(t=\rho+O(\rho^2)\), \(s=s_0+O(\rho^2)\), uniformly in the foot. There \(P_m=T(V_T(0,0)+O_m(|S|+|T|))\), since it vanishes on \(T=0\). The real gauge has modulus one. This proves (1) uniformly all the way up to the wall. Strictly buried matching identifies the rival's total with this branch until first material contact, where a zero would contradict (1).

For the material-clearance conclusion alone the initial host may be any fixed \(C^\infty\) positively curved Jordan wall. Equations (2)–(3) already give a nonzero native conormal at each true grazing point at all sufficiently large \(k\). If there is even one strictly buried match at such a \(k\), its field is analytic through the entire outer rim. At each grazing point some real quadrature has nonzero gradient; its local analytic zero curve coincides with the true rim by the implicit function theorem. This supplies actual fixed analytic neighborhoods of both grazing points. The preceding proof applies throughout those neighborhoods at all sufficiently large \(k\); if no such match occurs, the clearance conclusion is automatic. An [independent vertical contour proof](fock-zero-parameter-residues.md) gives an explicit positive lower bound for \(|\Psi(0)|\).

**Transverse support in physical coordinates.** For \(n=\pm d^\perp\), write \(h_D(n)=\max_{x\in D}n\cdot x\); the unique support point is exactly one of the grazing points. Uniformly over all strictly buried matching \(K\), for every fixed \(B\) and all sufficiently large \(k\),
\[
                 h_D(n)-h_K(n)>B\log(k)/k .
\]
Indeed for small \(\delta>0\) the cap \(D\cap\{n\cdot x\ge h_D(n)-\delta\}\) is in an ordinary tubular chart at its support. With \(x=p-\rho\nu(p)\) there, one has \(h_D(n)-n\cdot p\ge c\,{\rm dist}_{\partial D}(p,p_*)^2\) by positive curvature and \(n\cdot\nu(p)\ge1/2\) locally. Hence \(\rho\le2\delta\) and the arclength offset is \(O(\sqrt\delta)\). For \(\delta=B\log(k)/k\), this is \(o(k^{-1/3})\); taking the depth constant \(2B\) in (1) excludes the whole cap. This conclusion requires no convexity, star-shapedness, central position or component bound on \(K\).

**Limits of the experiment.** The argument proves a transition interval containing zero on the Fock scale, and works on any compact Fock-parameter interval where the physical leading profile is bounded away from zero. Its constants do not cover an unbounded intermediate Fock parameter or the deep shadow. The scaled Taylor polynomial is used over shrinking boxes; unscaled Taylor truncation of the oscillatory physical total on a logarithmic collar would incur uncontrolled high powers of \(k\).
