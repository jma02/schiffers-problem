# One transverse phase test confines three-dimensional convex rivals to \(O(\sqrt{k})\)

Fix a smooth bounded positively curved convex sound-soft host \(D\subset\mathbb R^3\). Every convex admissible rival matching its full far field for one prescribed traveling plane at \(k\ge k_D\) lies inside \(B(0,C_D\sqrt{k})\). The constants are uniform in incident direction for this fixed host. The test below uses the one physical total field on the hypothetical rival's own wall. No second illumination is used. The argument refines [the exact flat-screen comparison](exact-flat-screen-and-three-dimensional-confinement.md).

We recall its inputs. With \(x=b+zd\) and \(b\in d^\perp\), put a fixed plane at \(z=z_0\) upstream of the host, \(S=z-z_0\), \(X=S/k\). Write \(P\) for the orthogonal projection of the actual host and \(V=e^{-ikz}U_D\). The three-dimensional corrected Kirchhoff expansion gives an \(L^1\) error \(O_D(k^{1/3})\) on replacing the demodulated native wall conormal by \(2ik\min(d\cdot\nu,0)\). In particular all native far zeros with \(|x|\gg k^{1/3}\) are in a fixed-width forward tube. The latter follows from the two-dimensional Lipschitz-amplitude stationary-phase estimate on the host wall; convexity extends the transverse bound to every point in a high rival section. Both statements are uniform in the incident direction. [Integrated wall estimate and Green flux on the three faces](exact-flat-screen-and-three-dimensional-confinement.md) · [Taylor, §5, especially (5.24)](https://mtaylor.web.unc.edu/wp-content/uploads/sites/16915/2018/04/diffscat.pdf#page=17)

Suppose there were a sequence with maximal rival radii \(L/\sqrt k\to\infty\). After rotation and extraction, \(d\) is fixed and the rotated hosts and their projected ovals converge smoothly to limiting ones. We keep the **actual** moving ovals \(P\) in each rapidly varying phase below. Their strictly positive curvature is uniform. Let \(H\sim L\) be the top rival height. At a small fixed fraction \(z=sH\), the section is in a bounded transverse disk and contains a common transverse open disk \(J\) compactly inside the limiting projection. Indeed, the shadow-limit grazing rim and the downstream direction give a fixed disk at bounded height in the rivals, and the upper tip has bounded transverse offset by the preceding estimate. Interpolate the fixed disk with this tip by convexity. Thus \(S\gg\sqrt k\), while \(X\to0\) by the earlier Fresnel-distance confinement. [Section and cap construction](three-dimensional-fresnel-confinement.md)

For \(b\in J\) the exact upstream flat-screen reference is
\[
 F_S(b)=\frac1{2\pi}\int_{\partial P}
       e^{i\psi_S(b,y)/X}\,
       \frac{(y-b)\cdot\nu_P(y)}{|y-b|^2}\,d\sigma_y,\qquad
 \psi_S(b,y)=S(\sqrt{S^2+|b-y|^2}-S).
\]
Choose a smaller disk about a regular value \(b_0\) of the normal map of the limiting oval. All stationary points in \(y\) of \(\psi_S\) are nondegenerate there, uniformly on a smaller disk. In fact \(\psi_S\) is a strictly increasing function of \(|b-y|^2\), so they are precisely the same smoothly varying footpoints \(y_h(b)\) as for the usual distance phase, including for each actual rotated oval. The finitely many branches stay separated and all their stationary amplitudes are nonzero. Fix one branch \(y_*(b)\) and set \(\phi_S(b)=\psi_S(b,y_*(b))\). For a nonnegative smooth cutoff \(\chi\) on the smaller disk, positive on an open subset, form the scalar
\[
                  T(g)=\int \chi(b)e^{-i\phi_S(b)/X}g(b)\,db .
\]
Uniform stationary phase in the oval variable yields \(|T(F_S)|\ge c\sqrt X\). The chosen branch has a positive leading magnitude and a constant stationary phase factor (constant Hessian signature). Every other branch has a phase difference with nonvanishing \(b\)-gradient, since its gradient tends to \(b-y_h(b)\), distinct from \(b-y_*(b)\). One integration by parts in \(b\) suppresses each of those terms. The usual uniform remainder is \(O(X^{3/2})\).

## The same test suppresses the physical comparison errors

In the exact Green comparison, all sources \(p\) lie in a fixed compact region: the native wall, its illuminated face, the finite side over \(\partial P\), and the upstream flat disk. For \(R_p=|b+zd-p|\), after removing factors independent of \(b\), each error kernel has the phase \(kR_p\). Uniformly over these sources, on the support of \(\chi\),
\[
           S\nabla_b^2 R_p=I+O(1/S),\qquad
           \nabla_b^2\phi_S=I-D_b y_*(b)+O(1/S).
\]
The second assertion follows by differentiating the stationary branch; \(\psi_S\) and its bounded derivatives differ from \(|b-y|^2/2\) by \(O(S^{-2})\). The derivative \(D_b y_*\) of a regular planar normal footpoint has rank one and a nonzero tangent eigenvalue: in local normal coordinates \(b=y+t\nu_P(y)\), the tangent derivative of this coordinate map is its nonzero curvature factor, and the footpoint derivative inverts that factor. Consequently there is one fixed transverse direction in which the second derivative of \(SR_p-\phi_S\) stays bounded away from zero, uniformly for all the sources and all sufficiently late members of the sequence, after reducing the disk once. No source-dependent curvature assumption is used.

Integrate first in this transverse direction, then in the remaining coordinate. The second-derivative van der Corput bound gives an extra factor \(O(\sqrt X)\) for each tested oscillatory integral, provided its amplitude and its first transverse derivative obey the same scale bound. This applies to both errors below.

* The physical wall-pressure error has \(L^1\) norm \(O(k^{1/3})\). For fixed \(p\), the remaining kernel amplitude \(1/R_p\), with one \(b\) derivative, is \(O(1/S)\); thus its tested error is \(O(\sqrt X\, k^{1/3}/S)\). No derivative of the pressure is taken.
* Replacing the illuminated plane-wave layer by its Green flux, transferring that flux to the upstream disk and the side, and replacing the flat Green flux by the corresponding plane-wave layer, costs \(O(k/S^2)\) in amplitude on each fixed-area face. Explicitly the flux defect is \(e^{ik(p\cdot d+R_p-z)}(4\pi R_p)^{-1}[ik(d-v)\cdot\nu+O(R_p^{-1})]\), \(v=(b+zd-p)/R_p\), up to sign. The side has \(d\cdot\nu=0\) and obeys the same estimate. Here \(v-d=O(S^{-1})\), \(\partial_b v=O(S^{-1})\), and \(\partial_b(1/R_p)=O(S^{-2})\). Thus the first transverse derivative of the **amplitude** stays \(O(k/S^2)\), and its tested contribution over all faces is \(O(\sqrt X\,k/S^2)\). The exact identity can be obtained by moving the flux first on inner parallel truncations of the illuminated footprint to avoid the tangent seam. There is no Taylor replacement of the upstream radial phase in \(F_S\).

Together these give
\[
          |T(V-F_S)|\le C\sqrt X\,(k^{1/3}/S+k/S^2)=o(\sqrt X)
                   \quad\text{when }S/\sqrt k\to\infty.
\]
Hence \(|T(V)|\ge c'\sqrt X\) on the putative rival section.

On the physical cap of the rival above that section, the true total is zero on its sides and top. Conservation of \(\operatorname{Im}(\bar U_D\nabla U_D)\) gives \(\|V\|_{L^2(\text{section})}\le k^{-1}\|\partial_z V\|_{L^2(\text{section})}\). The section has bounded area, and direct differentiation of the physical layer there gives \(k^{-1}\sup|\partial_z V|\le C(k/S^3+1/S^2)\); this uses only \(\|q\|_1=O(k)\), bounded \(b\), and \(1-d\cdot v=O(S^{-2})\). Therefore \(|T(V)|\le\|\chi\|_2\|V\|_2=o(\sqrt X)\), a contradiction. This proves the stated bound.

**Experiment outcome.** Testing one noncaustic reflected branch gives a scalar of size \(\sqrt X\); the exact same test suppresses the full pressure and curtain errors by \(\sqrt X\). The method uses a scalar formed from the field in a hypothesized rival section, not a new measured receiver or illumination. Absolute pointwise bounds on the comparison errors alone lose this gain.
