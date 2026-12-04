# Three-dimensional reflected chords under filled Hausdorff convergence

Let smooth convex sound-soft hosts \(D_j\) in \(\mathbb R^3\) converge in filled Hausdorff distance to a fixed smooth strictly convex body \(D\) of positive curvature. Let \(k_j\to\infty\), \(d_j\to d\), and let \(K_j\subset D_j\) be smooth sound-soft rivals, each star-shaped about some possibly varying interior point. Assume one exact far-field equality at the prescribed \((k_j,d_j)\) for each pair. Neither side has a uniform curvature or derivative bound. Every Hausdorff limit \(K\) of the rivals meets
\[
    D\cap\{p-t[d-2(d\cdot\nu)\nu]:t\ge0\}
\]
at every \(p\in\partial D\) with \(d\cdot\nu<0\). It contains every grazing point \(d\cdot\nu=0\). In particular the [ball core](compulsory-reflection-core-of-a-ball.md) holds for these three-dimensional convex host approximations under ordinary Hausdorff convergence and exact data. Smooth host convergence and boundary-current asymptotics are unnecessary here.

## An oscillatory kernel tested in the volume of the sources

Suppose a required chord is missed, with \(p\notin K\). Both the backward reflected and incident rays miss \(K\). For the incident one use the supporting plane and \(d\cdot\nu<0\). At grazing the rays coincide, and strict convexity of \(D\) makes the line touch \(D\) only at \(p\). Work in tangent coordinates \(x_j(t)=(t,f_j(t))\) near \(p\), after a fixed rigid motion; \(t\) ranges in a small planar disk. These upper wall graphs are concave, and their slopes converge uniformly on smaller patches to those of the smooth limit graph. Indeed the local graph heights converge uniformly by convex support convergence and transversality to the chart direction; the upper and lower difference quotients in each coordinate direction squeeze the first derivatives because the limiting graph is \(C^1\). Choose a closed source neighborhood \(N\) of \(K\) and a fixed slightly larger open set clearing the two rays at \(p\). Shrink the fixed wall patch. The separation from the source set and the lower bound
\[
       |\nabla_t\phi_j(t,z)|\ge c>0,\qquad
       \phi_j(t,z)=|x_j(t)-z|-d_j\cdot x_j(t)
\]
then hold on the patch and larger source neighborhood for all large \(j\). Vanishing of that gradient would require the two tangential projections of unit directions to agree, yielding precisely the incident or reflected direction. All constants in this proof may depend on the chosen separated test, independently of \(j\).

The fixed-radius point-star resolvent gives a free-space source \(H_j\) supported in \(N\) with \(\|H_j\|_{L^2}\le C k_j\) and representing the rival scattered field on the free patch. Specifically use a fixed spatial cutoff zero about \(K\) and one off \(N\), and take its Helmholtz commutator with the physical scattered field. The homogeneous-wall point-star bound supplies local \(L^2\) norm \(O(1)\) and gradient norm \(O(k_j)\), with no inverse inradius. [Graham, Pembery and Spence, Theorem 2.5](https://arxiv.org/pdf/1801.08095) · [Cutoff proof and constants](quantified-planar-reflection-core.md)

Choose a smooth nonnegative coordinate bump \(w(t)\) of integral one with compact support in the patch. The rival scattered trace equals \(-e^{ik_jd_j\cdot x_j(t)}\) on that wall, by exact equality in the exterior of the host and the zero Dirichlet trace. The modulus of its pairing with \(w(t)e^{-ik_jd_j\cdot x_j(t)}dt\) is one. In the volume representation the tested kernel, up to a fixed constant, is
\[
   P_j(z)=\int w(t)\frac{e^{ik_j\phi_j(t,z)}}{|x_j(t)-z|}\,dt .
\]
We will prove \(\|P_j\|_{L^2(N)}=o(k_j^{-1})\), which contradicts the pairing by Cauchy–Schwarz and the source bound.

Integrate in \(t\) once by parts using \(\nabla_t\phi_j/(ik_j|\nabla_t\phi_j|^2)\). Up to a fixed complex factor, \(k_jP_j\) is a finite sum of integrals
\[
   \int e^{ik_j\phi_j(t,z)} A_j(t,z)\,d\mu_j(t).                    \tag{1}
\]
Each signed measure is a restriction of planar Lebesgue measure or an entry \(\partial_{ab} f_j(t)\,dt\) on the fixed compact patch. Indeed differentiating the integration vector produces the Hessian of the phase linearly, and the only uncontrolled derivatives in that Hessian are second derivatives of \(f_j\). The coefficients \(A_j\), including \(w\) and its derivatives, are uniformly bounded with every fixed order of **source-variable** derivatives on the larger source neighborhood; in the wall variable they involve only \(f_j,\nabla f_j\). No derivatives of curvature are taken.

There is a common estimate \(|\mu_j|(B_\ell(t))\le C\ell\) for all small \(\ell\). Use on the full patch the negative semidefinite Hessian of \(f_j\), so each absolute entry is bounded by \(-\Delta f_j\). On every disk with twice the radius still in the chart, integration against a cutoff equal to one on the disk and with gradient \(O(1/\ell)\) bounds its mass by \(C\ell\), since \(\nabla f_j\) is uniformly bounded. The support of the tested integrands is compact in the chart. In particular the total masses are bounded, and the product of any two of these total variations assigns \(O(\ell)\) mass to \(|t-t'|<\ell\).

Choose a fixed smooth cutoff \(\zeta(z)\) supported in the larger source neighborhood and equal to one on \(N\). Square the \(L^2\) norm of \(\zeta\) times (1) and integrate first in \(z\), bounding the wall measures by their total variations. For \(|t-t'|\ge\ell\), the two physical points \(x=x_j(t), x'=x_j(t')\) have \(|x-x'|\ge\ell\). The \(z\)-dependent phase difference is \(|x-z|-|x'-z|\); the incident-plane term is constant in \(z\). Its gradient can vanish only on the line \(xx'\). On the part of the fixed source neighborhood outside a tube of radius \(\sigma\) around that line, the gradient has magnitude at least \(c\ell\sigma\). This follows by bounding it below by the sine between the two range directions, whose magnitude is \(|x-x'|\operatorname{dist}(z,xx')/(|z-x|\,|z-x'|)\). The tube in the bounded source region has volume \(O(\sigma^2)\), uniformly for all such lines. Splitting with a smooth tube cutoff and integrating once by parts elsewhere, the inner integral is bounded by \(C\sigma^2+C_{\ell,\sigma}/k_j\), uniformly in \(t,t'\). The required derivatives in \(z\) of \(\zeta A_j\) are bounded even at rapidly changing wall curvatures.

On \(|t-t'|<\ell\) use the fixed-volume absolute bound and the \(O(\ell)\) product-measure estimate. The squared norm of each term (1) has limsup at most \(C(\ell+\sigma^2)\). Sending first \(j\to\infty\), then \(\sigma,\ell\to0\), proves the required little-oh bound. The resulting exact chord condition also holds if \(K\) itself is lower-dimensional; full dimension is a consequence in the convex case.

## Thickness for every strictly convex limit

The transverse projection of the grazing rim of \(D\) is the boundary of its full-dimensional planar shadow in \(d^\perp\). Thus either the grazing rim already spans three-dimensional affine space, or its affine span is a plane \(L\) transversal to \(d\). In the former case \(\operatorname{conv}K\) has interior from the rim points. In the latter case the convex hull of the rim is the entire section of \(L\) vertically above that shadow, because projection from \(L\) is affine and invertible. Above every interior shadow point this section lies strictly inside \(D\), by strict convexity and interpolation between two distinct rim points. Take an outgoing unit direction parallel to \(L\). It cannot equal the incident direction, and its specular support point on the front wall lies strictly on the incoming side of \(L\). The whole backward chord through that point is parallel to \(L\) and separated from it. A point of \(K\) on the chord together with the rim section has full-dimensional convex hull. This excludes limiting plates as well as needles for convex buried rivals. Compactness in \(d\), in the sequence of convex hosts near this fixed \(D\), and in Hausdorff limits of the rivals makes the resulting high-frequency inradius bound uniform in a sufficiently small filled-Hausdorff neighborhood.

**What worked.** One surface integration controls derivatives via the convex graph's Hessian measure. Averaging the squared tested kernel over the three-dimensional source region gives the extra decay needed to cancel a source of size \(O(k)\); the near-diagonal term is small because the curvature measures cannot concentrate at a single point.

**Where it stops.** The argument gives an exact-data geometric obstruction. The constants of the separated-patch estimates are not tracked here to a numerical rate, and no passage from small far-field errors to small errors on the rough host wall is claimed.
