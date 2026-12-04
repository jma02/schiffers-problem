# Exact flat-screen comparison and shorter three-dimensional rival bounds

Fix one smooth bounded strictly positively curved sound-soft body \(D\subset\mathbb R^3\). There are constants \(C,k_0\) such that for every \(k\ge k_0\), every prescribed incident direction \(d\), and every compact admissible convex rival matching that single far-field column, its maximal radius from a fixed origin satisfies
\[
                    L\le Ck^{5/9}.
\]
If the projection of \(D\) onto the plane perpendicular to the incident direction is a disk, the bound improves to \(C\sqrt k\). The host may be nonspherical. The constants are in units of the fixed host. This refines the [three-dimensional cap-flux estimate](three-dimensional-fresnel-confinement.md). The transfer to a flat screen adapts [John's planar Green identity](https://github.com/jma02/schiffers-problem/blob/main/scratchpad/fresnel-confinement-of-planar-rivals.md); both the transverse boundary formula and the integrated pressure estimate below are for the physical three-dimensional problem.

## Integrated wall pressure

Write \(W(y)=e^{ikd\cdot y}\), and \(q=\partial_\nu U\) for total pressure with normal pointing into the exterior. The three-dimensional Melrose–Taylor expansion gives
\[
 \|e^{-ikd\cdot y}q-2ik\min(d\cdot\nu,0)\|_{L^1(\partial D)}
        \le C_D k^{1/3}.                                             \tag{1}
\]
To extract the estimate, use Taylor's Eq. (5.24) for the demodulated normal derivative of the outgoing solution with plane boundary data. In his signs the Kirchhoff leading coefficient is \(ik|\nu\cdot\omega|\); subtracting that solution from the incident plane and putting \(\omega=-d\) gives the stated total-wall coefficient. In a shadow-boundary chart the first term is a bounded smooth geometric multiple of \(k^{2/3}[(A'/A)(k^{2/3}Z^2)+\rho(k^{1/3}Z)]\). The large-positive-argument outgoing Airy logarithmic derivative has its leading constant times the square root plus \(O(s^{-1})\); it and \(\rho\) are bounded on compact real arguments, and \(\rho\in S^{-2}\) by (5.15). The square-root term gives the displayed Kirchhoff coefficient by the non-glancing leading symbol on both sides. The residual of this first term is therefore bounded by \(Ck^{2/3}(1+k^{1/3}|Z|)^{-2}\). Its surface integral is \(O(k^{1/3})\), since \(Z\) is transverse to the grazing curve. The two further terms in (5.24) have coefficients \(O(k^{1/3})\) multiplying bounded profiles: \(\Psi_{10}\in S^{-1}\) and \(\Psi''_{00}\in S^{-1}\) by (5.18)–(5.19). The remaining coefficient is of order zero. Away from grazing the ordinary local expansions give bounded error. All charts and constants are uniform in the incident direction for fixed \(D\), by compactness in the joint wall-direction symbol and positive curvature of \(D\). [Taylor, Sections 5.1–5.24](https://mtaylor.web.unc.edu/wp-content/uploads/sites/16915/2018/04/diffscat.pdf#page=17) · [Melrose and Taylor](https://doi.org/10.1016/0001-8708(85)90093-3)

The proof of the cited three-dimensional cap-flux estimate now gives \(|b|\le B_D\) on every physical zero at sufficiently large radius \(r\gg k^{1/3}\), in coordinates \(x=b+zd\) transverse and parallel to \(d\). Namely that proof's estimate on the leading oscillatory surface integral remains \(C/(r|d-x/r|)\); its pressure error improves by (1) to \(Ck^{1/3}/r\). The same restriction holds for whole rival sections at these positive heights, by maximizing transverse norm on each section.

## A transverse boundary integral with the exact Helmholtz phase

Let \(P\subset d^\perp\) be the projected host. Put a plane \(z=z_0\) a fixed distance upstream of \(D\), set \(S=z-z_0\), \(X=S/k\), and keep \(b\) bounded. Write \(G=e^{ikR}/(4\pi R)\), \(R=|x-y|\), \(v=(x-y)/R\). For \(S\gg1\), replacing \(q\) in the physical layer by the illuminated leading term costs \(Ck^{1/3}/S\). Compare that term with the Green flux \(G\partial_\nu W-W\partial_\nu G\) on the illuminated face. The difference from \(2G\partial_\nu W\) has amplitude bounded by \(Ck/S^2\), since \(v-d=O(S^{-1})\), \(G=O(S^{-1})\), and \(\partial_{\nu_y}G=-(v\cdot\nu)(ik-1/R)G\). After removal of the phase its fixed first source-coordinate derivatives satisfy the same estimate on smooth face charts, for bounded transverse offsets.

Apply Green's identity to the bounded region between that face and \(\{z_0\}\times P\). The joining cylindrical surface over \(\partial P\) has horizontal outward normal, so its Green flux has the same \(O(k/S^2)\) amplitude with bounded first derivatives in smooth coordinates. This region has piecewise smooth boundary; one can also truncate the projected interior and then pass to the limit. On the upstream flat face replace the flux again by the plane single-layer term, with error of the same size. Thus, writing \(V_{\rm ph}=e^{-ikz}U(b,z)\),
\[
 F_S(b)=1+\frac{ik}{2\pi}\int_P\!
  \frac{e^{ik(\sqrt{S^2+|h-b|^2}-S)}}{\sqrt{S^2+|h-b|^2}}\,dh,
 \qquad |V_{\rm ph}-F_S|\le C(k^{1/3}/S+k/S^2).               \tag{2}
\]
The sign follows because the outward normal of the bounded interpolation region on its flat face is \(-d\). The fixed measures of its faces and side bound the absolute errors; the cylindrical side can be parameterized by projected arclength and relative height between its two smooth edge curves. No expansion of the radial phase is needed.

For \(b\notin\partial P\), differentiation in the flat variable gives the exact identity
\[
 F_S(b)=1-\mathbf1_P(b)+\frac1{2\pi}\int_{\partial P}
  e^{ik(\sqrt{S^2+|h-b|^2}-S)}
            \frac{(h-b)\cdot\nu_P(h)}{|h-b|^2}\,d\sigma(h).        \tag{3}
\]
Indeed \(\operatorname{div}_h((h-b)/|h-b|^2)=2\pi\delta_b\) in two transverse dimensions. In a projected disk of radius \(a\) this gives \(|F_S|=1\) at its center for every \(k,S>0\).

For a disk \(J\Subset P^\circ\) small enough about a regular value of the projected boundary's normal map \((h,t)\mapsto h+t\nu_P(h)\), the better local form of (2), as \(X\downarrow0\) and \(S\to\infty\), is
\[
        \sup_{b\in J}|V_{\rm ph}-F_S|
             \le C_J(k^{1/3}/S+(k/S^2)\sqrt X).                     \tag{4}
\]
Here is the oscillatory gain for the three error surfaces. On a bounded source chart write the phase with frequency \(1/X\) as
\[
       S(d\cdot y+|x-y|-z)=\tfrac12|y_\perp-b|^2+O_{C^j}(S^{-1})
\]
for each fixed chart order. On the flat face and the interior of the illuminated surface, transverse projection is a local diffeomorphism. At a stationary point of the limiting squared-distance phase its Hessian is therefore positive definite. Away from stationary points one integration in a nonstationary chart variable gives \(O(X)\), also if its smooth amplitude is cut at a fixed interval endpoint. A stationary point on a face boundary has a nonzero second derivative *along* that boundary: the projected boundary is the smooth silhouette and \(b\) avoids its focal values. A patch with boundary coordinate equal to zero can thus use one-dimensional second-derivative van der Corput in its other, tangential coordinate; where this first derivative is nonzero integrate once in that coordinate instead. This covers neighborhoods of the grazing rim on the illuminated face even though transverse projection there is singular. On the connecting cylinder, the limiting phase depends only on projected arclength, with the same first-or-second derivative condition. Parameterize the axial coordinate by relative height on \([0,1]\), so its bounds do not vary during the arclength integration. Finite covers, a smaller disk \(J\), and \(C^j\) convergence of the phases give \(O(\sqrt X)\) times the scaled amplitude bound on all three surfaces. The amplitudes used at the face and cylinder replacements have bounded first chart derivatives after division by \(k/S^2\), independently of \(b\in J\). This proves (4).

For such a smaller disk and any smooth nonnegative nonzero weight supported in it, (3) gives \(\int_J |F_S|^2\,db\ge c_J X\) whenever \(X\to0\) and \(S\to\infty\). Indeed the positive boundary amplitude has nonzero value at each stationary point. The phase \(S(\sqrt{S^2+|h-b|^2}-S)\) has the same boundary stationary points as the squared-distance phase. Their Hessians remain nonzero, and their distinct transverse gradients stay uniformly separated. Stationary phase in arclength gives nonzero leading amplitudes of order \(\sqrt X\); after squaring their cross terms vanish in the transverse weighted integral by integration by parts. Sard's theorem supplies a regular center in every open subdisk. The test works for projected silhouettes converging smoothly after varying \(d\), since regular values persist on a compact test disk and the stationary gradients and Hessians retain their lower bounds.

## Confinement and its limitation

Suppose \(L/k^{5/9}\to\infty\) in a contrary sequence. The [general Fresnel cap theorem](convex-rivals-are-shorter-than-the-fresnel-distance.md) gives \(L=o(k)\), and all escaping material directions tend to \(+d\) after taking a subsequence and rotating directions to a common axis. The limiting rival in bounded host coordinates contains sufficiently high fixed translates of every smaller disk in \(P^\circ\). This follows from the grazing rim and downstream recession, and convex interior approximation. The highest rival wall point has bounded transverse coordinate by (1) and the zero strip. Fix a sufficiently small constant \(s>0\). By convex interpolation from a bounded transverse disk at fixed height to that top point, the rival section at \(z=sL\) contains a common open disk in the interior of the limiting \(P\). Choose a smaller regular test disk \(J\) there. The whole section has uniformly bounded area by the zero strip. The exact cap-current inequality and differentiated true layer on this section give
\[
         \|U(\cdot,z)\|_{L^2(S_K(z))}\le C k/z^3 .
\]
Here \(k^{-1}|(\partial_z-ik)U|\le C(k/z^3+1/z^2)\) follows by differentiating the three-dimensional kernel at bounded offsets and using \(\|q\|_{L^1}\le Ck\); \(z=o(k)\). Its derivation and the flux identity hold on each such transverse section above the host. [Exact physical section flux](convex-rivals-are-shorter-than-the-fresnel-distance.md)

At this height \(k^{1/3}/(S\sqrt X)\to0\) by \(S\gg k^{5/9}\), and \(k/S^2\to0\). Also \((k/z^3)/\sqrt X\to0\). Hence (4) and the section flux force \(\|F_S\|_{L^2(J)}=o(\sqrt X)\), contradicting (3)'s positive averaged lower bound. This proves the general estimate. Already the direct absolute errors (2), without the oscillatory gain (4), yield \(L=O(k^{3/5})\).

For a circular projection use its center in a host-transverse coordinate system translated by a bounded amount. At small fixed \(s>0\) the section contains that center in its interior, using the same initial disk centered there and uniformly bounded tip. Convexity and compactness give an actual maximal axial intersection, hence a rival wall point on the line through the center, at height comparable to \(L\). If \(L/\sqrt k\to\infty\), the right side of (2) tends to zero there, whereas \(|F_S|=1\) by (3). This contradicts the exact wall zero and proves the second bound. The projected circularity assumption concerns the one prescribed direction.

**What worked.** The three-dimensional kernel and two-dimensional transverse divergence fit exactly. The error from transferring sources to a flat screen retains angular cancellation at regular points of any silhouette's distance function. The positive transverse mass and the axial center value then give different powers for general and circular silhouettes.

**Where it stops.** The estimates allow lengths increasing to infinity with frequency. They do not distinguish all convex pairs at an individual frequency. For disconnected or nonconvex rivals the section may lose every positive-radius subdisk, and the cap argument given here would need a different lower estimate.
