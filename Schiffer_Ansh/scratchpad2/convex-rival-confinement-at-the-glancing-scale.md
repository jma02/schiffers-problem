# Convex rivals are confined to the glancing distance in dimensions two and three

Fix a bounded smooth positively curved convex sound-soft host \(D\subset\mathbb R^n\), \(n=2,3\), and an origin. For every sufficiently large \(k\), every prescribed traveling plane of direction \(d\), and every bounded admissible **convex** rival \(K\) with the same full complex column,
\[
                           K\subset B(0,C_D k^{1/3}).
\]
The constants are uniform in \(d\) for the fixed host. The rival has no compactness, size or curvature prior. The bound uses exact equality. It sharpens [the transverse-tested three-dimensional estimate](three-dimensional-branch-tested-confinement.md) and, for convex planar rivals, [the earlier planar confinement for arbitrary rivals](https://github.com/jma02/schiffers-problem/blob/main/scratchpad/fresnel-confinement-of-planar-rivals.md).

## A cap and the illuminated part of the physical wall

Suppose a sequence of rivals has maximal radius \(L\gg k^{1/3}\). Pass to a convergent sequence of directions and rotate so the direction is fixed, writing \(x=(b,z)\), \(b\in d^\perp\), \(z=x\cdot d\). All rotated host charts converge smoothly. The compactness and diffraction estimates already proved give these inputs.

* \(L=o(k)\); the highest axial component of a rival point is \((1-o(1))L\). The bounded-coordinate rival limit contains the grazing rim and all its translates along \(+d\), hence contains a translated transverse disk above a disk compactly inside the limiting projected silhouette \(P\). A smaller such disk persists in the actual rivals at a fixed height. [Shadow, rim and recession](unbounded-convex-rivals-and-the-incident-shadow.md) · [Fresnel-scale confinement](convex-rivals-are-shorter-than-the-fresnel-distance.md)
* Every native wall at axial height \(z\gg k^{1/3}\) has \(|b|\le B_D\), so every rival section at those heights is transversely bounded. The three-dimensional normalized true pressure differs from the illuminated current by \(O(k^{-2/3})\) in \(L^1\); the corresponding physical error in that far strip is \(O(k^{1/3}/z)\). The illuminated surface integral is \(O((r|d-x/r|)^{-1})\) away from the fixed-width strip. In the plane the physical pressure error is also \(O(k^{1/3})\) in \(L^1\), and the separated leading surface integral is \(O((r|d-x/r|)^{-1/2})\) after all prefactors. The planar constants can be taken uniformly at fixed host as the two glancing points and non-glancing chart symbols depend smoothly on the direction and the Gauss map has positive derivative. [Three-dimensional pressure estimate and strip](exact-flat-screen-and-three-dimensional-confinement.md) · [Planar pressure estimate and strip](https://github.com/jma02/schiffers-problem/blob/main/scratchpad/fresnel-confinement-of-planar-rivals.md) · [Planar parameter uniformity](https://github.com/jma02/schiffers-problem/blob/main/scratchpad/three-marked-normals-near-a-disk.md)
* Choose \(z=sL\) with \(s>0\) fixed and sufficiently small. Convex interpolation of the bounded disk at fixed height with a maximal point of bounded transverse offset shows the section \(S_K(z)\) contains a **common open transverse disk** inside \(P^\circ\). Its total measure is bounded. Put \(X=z/k\). Then \(X\to0\), \(z\to\infty\), and \(1/z=o(\sqrt X)\), since \(z^3/k\to\infty\). The exact current on the closed part of the rival above \(z\), entirely in the true host's fluid, yields
  \[
        \|U\|_{L^2(S_K(z))}\le k^{-1}
                  \|(\partial_z-ik)U\|_{L^2(S_K(z))}.                 \tag{1}
  \]
  On the native rival wall \(U=0\); integrating the divergence-free current leaves zero axial flux on the bottom. All evaluations are of the smooth true field. [Physical cap flux](convex-rivals-are-shorter-than-the-fresnel-distance.md)

We first give the three-dimensional proof. Write \(a=y\cdot d\), \(w=y_\perp\) on the true wall, \(R=|x-y|\). On the illuminated face the open projected interior has a single lift. The physical-optics approximation to the demodulated total is
\[
 V_{\rm po}(b)=1+\frac{i}{2\pi X}\int_P
          A_z(b,w)e^{i\Phi_z(b,w)/X}\,dw,
 \quad A_z=z/R,\qquad
 \Phi_z=z(R-z+a)=\frac{z|w-b|^2}{R+z-a}.                           \tag{2}
\]
This uses exactly the leading pressure \(2ik\min(d\cdot\nu,0)e^{ikd\cdot y}\) in the outgoing physical layer. In any bounded smooth **physical wall chart** \(\Phi_z=|w-b|^2/2+O_{C^N}(z^{-1})\) for every fixed \(N\), also after bounded transverse \(b\)-derivatives. We retain \(\Phi_z\) itself in the exponents; replacing it by its limit can change the phase by an arbitrarily large amount at these distances.

## Nonzero diffracted trace on an interior transverse disk

Select a smaller disk \(J\) about a regular value of the projected rim's normal map, inside the common section. Such values have full measure by Sard's theorem. Its boundary squared-distance critical points are finitely many nondegenerate branches, with positive normal weights. These properties persist for the nearby projected silhouettes and source charts after rotations. Shrink \(J\) once so all branch separations and nondegeneracy bounds persist.

Away from grazing the only stationary point of the limiting interior phase is at \(w=b\). It remains exactly stationary for (2), with Hessian \((z/(z-a))I\), and with \(A_z(b,b)=z/(z-a)\). Uniform interior stationary phase therefore gives contribution \(-1+O(X)\) after the prefactor in (2). The unscattered plane contributes \(+1\); compact interior pieces outside this stationary neighborhood are nonstationary.

Near the true rim use coordinates \((u,t)\), where \(u\) is planar projected rim arclength, \(Y(u)\) its location, \(n(u)\) its outward unit normal, and
\[
       w=Y(u)-t^2n(u),\qquad
       dw=2t(1-\kappa(u)t^2)\,du\,dt,\qquad t\ge0.
\]
The true height \(a(u,t)\) is smooth up to \(t=0\): the inward projected distance restricted to the wall vanishes quadratically along the axial tangent at grazing, with nonzero quadratic coefficient by positive curvature. The Morse lemma in that variable with \(u\) as parameter gives this signed square-root chart on the wall. The formula for \(dw\) is the usual tubular coordinate Jacobian.

On a stationary branch integrate (2) first in \(u\) at fixed \(t\). The resulting exact reduced phase is \(\psi(t,b)=\Phi_z(b,u_z(t,b),t)\), where \(\partial_u\Phi_z=0\), and \(\phi_{\ell,z}(b)=\psi(0,b)\). Uniform stationary phase through two terms gives, before the prefactor, integrals of
\[
 t e^{i\psi/X}\big[\sqrt X\,c_0(t,b)+X^{3/2}c_1(t,b)\big]
\]
and a remainder \(O(X^{5/2})\) after integration in \(t\). Coefficients and finitely many derivatives are bounded uniformly, and \(c_0(0,b)\) stays nonzero. Use a cutoff constant one at the branch endpoint; nonstationary rim patches may be integrated arbitrarily often in \(u\). For \(t\) small,
\[
             |\psi'(0,b)|\le C/z,\qquad \psi''(t,b)\le-c<0 .
\]
Indeed \(w_t=0\) at \(t=0\); the limiting mixed \(u,t\) derivative there vanishes, and the limiting \(t,t\) derivative is \(-2(Y-b)\cdot n<0\) because \(b\) lies strictly inside \(P\). All bounds are uniform on the chosen compact test.

Set \(g(t)=(\psi'(t)-\psi'(0))/t\), extended smoothly at zero. Substituting \(t=(\psi'(t)-\psi'(0))/g(t)\) and integrating once gives
\[
 \int_0^{t_0}t c_0(t)e^{i\psi(t)/X}\,dt
   =-\frac X i\frac{c_0(0)}{g(0)}e^{i\phi_{\ell,z}/X}
        +O((X+z^{-1})\sqrt X).
\]
The upper endpoint is cut off. The two remainder integrals are bounded by the one-dimensional second-derivative van der Corput inequality. The same inequality bounds \(\int t c_1 e^{i\psi/X}\,dt\) by \(O(\sqrt X)\). Hence uniformly on \(J\),
\[
 V_{\rm po}(b)=\sqrt X\sum_\ell c_{\ell,z}(b)e^{i\phi_{\ell,z}(b)/X}
                   +O(X+z^{-1}),                                    \tag{3}
\]
where every displayed leading coefficient stays bounded away from zero, with bounded derivatives. The transverse gradients of the phases tend to \(b-Y_\ell(b)\), distinct on the smaller test disk.

Pair (3) with \(\chi(b)\overline{c_{*,z}(b)}e^{-i\phi_{*,z}(b)/X}\) for one branch and a nonnegative nonzero smooth bump \(\chi\) on \(J\). Its value has modulus \(\ge c\sqrt X\) for large indices; the other branches have nonstationary phase differences, and \(X+z^{-1}=o(\sqrt X)\). The physical pressure error in exactly this test is \(O(\sqrt X k^{1/3}/z)=o(\sqrt X)\). Indeed for any true wall source \(y\), the Hessian in \(b\) of the *tested* phase \(\Phi_z(b,y)-\phi_{*,z}(b)\) converges uniformly to \(D_bY_*(b)\). At a regular branch this matrix has a nonzero tangential eigenvalue: differentiating \((Y-b)\cdot Y'=0\) gives \(D_bY_*=(Y'\otimes Y')/[1+(Y-b)\cdot Y'']\). On a sufficiently small \(J\), a fixed direction has a uniformly nonzero second derivative. Integrate in this direction first, using the bounded first derivatives of the transverse test and the \(O(1/z)\) divided-kernel amplitude. Subsequent absolute integration over \(y\) costs \(O(k^{1/3})\) by the integrated corrected Kirchhoff estimate. Thus the **true** total satisfies \(\|U\|_{L^2(S_K(z))}\ge c'\sqrt X\).

## Axial flux is too small

At every bounded observation offset, differentiating the demodulated outgoing layer and dividing by \(k\) multiplies its amplitude by
\[
        i(v\cdot d-1)-(v\cdot d)/(kR),\qquad v=(x-y)/R ,
\]
of size \(O(z^{-2}+(kz)^{-1})\), including first source-chart derivatives. This follows directly from \(v\cdot d-1=-|b-w|^2/[R(R+z-a)]\). The incident plane cancels exactly. The pressure error thus costs at most \(C(k^{1/3}/z)(z^{-2}+(kz)^{-1})\).

The leading pressure contribution gains \(\sqrt X\) in the physical surface integral, uniformly on the **whole bounded section**, whose offsets may cross the projected caustic. The limiting phase \(|b-w|^2/2\) on the physical wall has either nonzero first derivative or a nonzero directional second derivative at every point. At a non-grazing critical point projection is regular and the Hessian is positive definite. In the signed rim coordinates above, stationarity forces \((Y-b)\cdot Y'=0\). If \((Y-b)\cdot n\ne0\) the \(t,t\) derivative is nonzero. If that product is zero, \(Y=b\) and the \(u,u\) derivative is one. Compactness, the smooth convergence of the physical phase, and finite coordinate partitions give one-dimensional integration by parts or second-derivative van der Corput on every patch. The physical-optics weight \(\min(d\cdot\nu,0)\) is uniformly Lipschitz, which suffices for these integrals. The resulting estimate is
\[
 k^{-1}|(\partial_z-ik)U|
  \le C\left[(k/z^3+z^{-2})\sqrt X
                 +(k^{1/3}/z)(z^{-2}+(kz)^{-1})\right]=o(\sqrt X).
\]
The section area is bounded. Inequality (1) contradicts the previously obtained lower bound. This proves the three-dimensional estimate.

## The same power for convex planar rivals

Here \(P\) is an interval. Use any smaller observation interval compactly inside the common section and \(P^\circ\). In the physical layer the leading Hankel amplitude replaces the prefactor in (2) by a nonzero constant times \(X^{-1/2}\), with smooth amplitude \((z/R)^{1/2}\); the relative amplitude error \(O((kz)^{-1})\) costs \(O(X^{-1/2}/(kz))=o(\sqrt X)\). The exact phase is unchanged. At \(w=b\), \(\Phi''=z/(z-a)\), so the leading stationary value again cancels the incident plane exactly. Explicitly the physical-optics prefactor is \(-e^{-i\pi/4}/\sqrt{2\pi X}\) from \((i/4)H_0^{(1)}\) and the projected leading pressure; multiplication by the stationary factor \(e^{i\pi/4}\sqrt{2\pi X}\) gives \(-1\).

Each projected endpoint has the same square-root fold, now with no tangential variable \(u\). Its Jacobian gives a factor \(2t\), \(\psi'(0)=O(z^{-1})\) and \(|\psi''|\ge c\) for the interior observation interval. The single endpoint integral computed above, with prefactor \(X^{-1/2}\), therefore again gives (3), now with the two endpoint branches only. Their transverse gradients tend to \(b-Y_\pm\), separated by the positive length of \(P\). A smooth transverse test of one branch gives a lower bound \(c\sqrt X\). The untested true-pressure error is already \(O(k^{1/3}/\sqrt{kz})=o(\sqrt X)\) when \(z\gg k^{1/3}\).

For the differentiated layer the absolute bound, including the differentiated Hankel symbol, is \(C\sqrt{k/z}(z^{-2}+1/(kz))=o(\sqrt X)\) over the whole bounded section. No curvature gain for this derivative is needed in dimension two. Formula (1) yields the same contradiction. The bounded-width section was obtained from convexity; the proof does not extend this exponent to arbitrary disconnected planar rivals.

**What worked.** Keeping the physical curved-face phase resolves the difference between a far flat screen and the true projected fold at intermediate distances. The two incident quadratures are retained throughout. A single transverse test isolates a diffracted contribution that the exact closed-cap current cannot support.

**Where it stops.** At \(z\asymp k^{1/3}\) the reduced phase at the projected fold has a first derivative comparable to the width of the stationary region. The estimated pressure correction can also have the same size as the selected branch. The proof gives a frequency-dependent confinement condition; a bounded but distinct convex rival remains compatible with that condition.
