# A finite number of apertures at a Dirichlet resonance of arbitrary multiplicity

Fix a bounded connected smooth sealed chamber \(O\subset\mathbb R^n\), \(n\ge2\), with compact connected wall \(\Gamma\) and connected exterior. Prescribe one traveling plane wave at \(k,d\). Write \(U_0\) and \(q=\partial_\nu U_0\) for the exterior total and outward conormal of the filled soft obstacle. Suppose its unbounded nonzero chamber has full exterior measure. Assume that \(k^2\) is an interior Dirichlet eigenvalue of multiplicity \(m\ge1\). Use a real orthonormal eigenbasis \(\phi=(\phi_1,\dots,\phi_m)^T\), with \(H=\partial_\nu\phi\) a real column vector. The following optional diagnostic identifies the simpler of two phase selections:

\[
  \text{on no nonempty open wall patch is }
  \operatorname{Re}(e^{-i\chi}q)=b^TH
  \text{ for some fixed }\chi\in\mathbb R,\ b\in\mathbb R^m.                 \tag{1}
\]

**Result.** There exist \(m+1\) fixed aperture centers and shrinking round openings with mutually comparable radii, such that sufficiently thin soft solids approximating their punctured screen are uniquely determined against all admissible soft rivals by this single far-field pattern. The theorem holds whether or not (1) is satisfied. Every ball in every dimension has the required accessible exterior at every interior resonance, including repeated ones. Together with the nonresonant two-opening theorem this gives such shells approaching every sphere at every fixed incident wave and radius. The number and locations of the apertures may depend on both the reference and the prescribed incident wave. For \(n\ge3\) the resulting material can be connected; for \(n=2\) an array of \(m+1\) separated thickened arcs is available.

## 1. What can be checked on the filled reference

For a real-analytic connected wall, violation of (1) means that a real quadrature of the exterior total extends as an entire Helmholtz solution. Indeed, the relation continues to the whole connected wall, and the matching Dirichlet eigenmode \(b^T\phi\) has the same two real Cauchy traces. Gluing the two Sobolev solutions proves the assertion distributionally. Conversely an entire continuation vanishes on \(\Gamma\) and its interior restriction is an eigenmode. Subtract the entire incident quadrature to obtain the same criterion for the scattered wave. In particular, failure of any antipodal conjugacy \(F(-\theta)=\eta\overline{F(\theta)}\), \(|\eta|=1\), of the measured filled-obstacle far field suffices for (1). In a real spherical-harmonic basis, a regular real quadrature of a rotated outgoing Hankel expansion forces all its Hankel coefficients to be real after a common rotation, by independence of the regular and singular real radial Bessel branches at the origin. The far-zone factors are a common constant times \((-i)^\ell\). These facts give the stated conjugacy condition, also for real circular harmonics when \(n=2\).

For a ball of radius \(a\), every \(H_j\) has only finitely many angular degrees, since \(J_{\ell+(n-2)/2}(ka)\ne0\) for all sufficiently large \(\ell\). For every positive degree the incident plane has a nonzero real zonal harmonic coefficient after extracting \(i^\ell\). Choose that real harmonic positive at the incident pole. By the radial Wronskian at \(a\), the corresponding coefficient of \(q\) has phase
\[
            i^\ell\,\frac{-i/H_{\ell+(n-2)/2}^{(1)}(ka)}
                                {|1/H_{\ell+(n-2)/2}^{(1)}(ka)|}.
\]
The second phase factor tends to 1 since the large-order \(Y_\nu(ka)\) is negative and dominates \(J_\nu(ka)\). The consecutive even and odd coefficients therefore cannot all belong to one real line, so no real quadrature of \(q\) can be a finite harmonic expansion. This proves (1) at every ball resonance. The exterior nonzero-chamber property for balls follows from the [isolated ball angular-fiber theorem](arrays-analytic-all-dimensions.md).

## 2. Adding one real weight to a square interpolation problem

Choose distinct \(p_1,\ldots,p_m\) with nonzero \(q_j=q(p_j)\) such that the rows \(H_j^T=H(p_j)^T\) are independent. Cauchy uniqueness shows that \(H(p)\) spans \(\mathbb R^m\) on every wall patch. The nonzero set of \(q\) is open dense. For \(m\ge2\) also choose \(q_1,q_2\) real-linearly independent: a nonzero physical conormal cannot take values in a fixed real line on an open patch, since the orthogonal quadrature has zero Cauchy data there and cannot vanish at traveling-wave infinity. The patch of acceptable second phases meets the open dense span condition on \(H_2\). Let \(S\) have these \(m\) rows, \(G=S^TS\), \(A=S^{-1}(q_j)\), and \(u=A^T\phi\).

Define the residual on the whole wall by \(C(p)=q(p)-H(p)^T A\). It cannot vanish identically. Otherwise the full complex fields on both sides would glue to an entire Helmholtz total; its scattered part is an entire outgoing solution, hence zero, whereas the incident plane wave does not vanish on the wall. Take an open patch disjoint from the base sites where \(C\ne0\). For \(m=1\) take this patch specifically where \(C\notin\mathbb R q_1\), possible because \(H^TA\) takes values in \(\mathbb R q_1\) and \(q\) does not. If the patch has an open subpatch on which \(C\) takes values in a single real line \(L\subset\mathbb C\), work in that subpatch and take \(v=\operatorname{Re}(e^{-i\chi}u)\) to be the real quadrature orthogonal to \(L\). Some base \(q_j\) is outside \(L\) by the base choice, including when \(m=1\); relabel it \(q_1\). Thus \(\partial_\nu v(p_1)\ne0\). If there is no such subpatch, the set where \(C\) avoids any specified real line is open dense in the patch. In this case choose any \(\chi\) with \(\operatorname{Re}(e^{-i\chi}q_1)\ne0\). The choice works without boundary analyticity.

The nonzero real eigenfunction \(v\) has finitely many Dirichlet nodal domains by Courant's theorem. Choose finitely many regular nodal points \(x_\alpha\) whose adjacent domains connect all these domains: join representatives by compact paths transverse to the regular nodal set and avoiding its codimension-two singular strata. Such paths have finitely many crossings by compactness. Fix short normal crossing segments at these points. Their complex normal slopes \(d_\alpha=\partial_{\nu_\alpha}u(x_\alpha)\) have nonzero \(v\)-quadrature.

For a new site \(p\) put \(h=H(p)\), \(C=C(p)\), and \(\psi_p(x)=\phi(x)^T G^{-1}h\). Choose \(p\) in the selected patch to satisfy simultaneously:

* \(C\notin\mathbb R q_1\) and \(C\notin\mathbb R d_\alpha\) at every crossing with \(u(x_\alpha)=0\). These conditions hold throughout a fixed-line subpatch by the chosen quadrature, and on an open dense subset in the remaining case.
* \(H_1^T G^{-1}h\ne0\), and \(\psi_p(x_\alpha)\ne0\) at each such crossing where \(\phi(x_\alpha)\ne0\). Each condition is nonvanishing of a nonzero eigenmode conormal at \(p\), hence is open dense.
* At every crossing where \(\phi(x_\alpha)=0\), require
  \[
       W_p(x_\alpha)=P^r(x_\alpha,p)-
          \sum_{j=1}^m (S G^{-1}h)_jP^r(x_\alpha,p_j)\ne0 .                \tag{2}
  \]
  Here \(P^r\) is the conormal Poisson kernel of the reduced real Dirichlet Green function (its projection onto the eigenspace is removed). At this \(x_\alpha\) the pole's compensating smooth volume source is zero because all \(\phi_i(x_\alpha)\) vanish. If (2) failed on a patch, its genuine Green pole would have there the Cauchy data of a linear combination of the eigenmodes. Boundary continuation in the punctured chamber contradicts that pole. The condition is open dense.

Only finitely many open dense conditions enter. Give the initial sites weights one and the additional site a fixed weight \(\lambda>0\). The complex least-squares fit of \(q\) against the real \(H\)'s has coefficient
\[
 A_\lambda=A+t C G^{-1}h,\qquad
                 t=\lambda/(1+\lambda h^TG^{-1}h).
\]
Indeed its matrix is \(G+\lambda hh^T\), positive definite. The vector of **weighted** residuals on the \(m+1\) apertures is exactly \(t C(-S G^{-1}h,1)\). In particular \(B=H_1^TA_\lambda=q_1+t C H_1^TG^{-1}h\) is not real-collinear with \(q_1\).

## 3. Narrow-hole transfer at a finite-rank pole

Write \(s=n-1\). For each geodesic cap of radius \(r\) at a chosen center let \(T_j\) be the positive inverse of \(L_0=2(1-\Delta_\Gamma)^{1/2}\) in the supported \(H^{1/2}\) space. Its mass \(\int T_j1\) lies between \(c r^n\) and \(C r^n\), by the cap estimates in [the smooth two-opening proof](soft-two-aperture-general-shells.md). Choose the radii so these masses equal \(\epsilon^n\) at the first \(m\) sites and \(\lambda\epsilon^n\) at the last. This is possible for every small \(\epsilon\). The mass is continuous in \(r>0\): smooth changes of coordinates deform one round cap to nearby ones, with uniformly convergent transformed area densities and continuous quadratic forms in \(H^{1/2}\) operator norm. For the latter use the conjugated elliptic operator on the fixed cap; its order-one symbols depend smoothly on the diffeomorphism, with convergence in \(H^{1/2}\to H^{-1/2}\). The variational inverse is coercive. Mass tends to zero at zero and the two power bounds keep the radii comparable to \(\epsilon\). The extra fixed \(\lambda\) can be as small as needed below.

The screen field is \(U_{\rm in}=a_\epsilon^T\phi+P^r g\), \(U_{\rm out}=U_0+P^+g\). The trace \(g\) is supported on the caps and satisfies the equality of fluxes and the \(m\) exact compatibilities
\[
      (L g+H^T a_\epsilon)|_{\rm caps}=q,\qquad
                     \int_\Gamma H g=0 .
\]
The reduced interior Dirichlet-to-Neumann map here uses the Poisson solution for arbitrary trace with the eigenspace forcing projected out; it is the ordinary map for compatible traces. The outgoing exterior map, with opposite sign, supplies the second principal symbol \(|\xi|\). Thus \(L=L_0+B_0\) for a fixed order-zero operator bounded on \(L^2\). The off-diagonal couplings of \(L_0\) between distinct fixed caps are smoothing. For the true compressed inverse \(T\) on all caps, with \(T_{\rm sep}=\bigoplus T_j\), the cap inequality yields
\[
       \|T_{\rm sep}\|_{2\to2}=O(\epsilon),\qquad
       \|T-T_{\rm sep}\|_{2\to2}=O(\epsilon^2).
\]
The latter is the resolvent identity/Neumann series with a uniformly bounded order-zero plus smooth perturbation. The maps are applied only on the finite aperture union. On each cap \(q,H\) vary from their central values by \(O(\epsilon)\). The support has measure \(O(\epsilon^{n-1})\); hence entrywise
\[
   \epsilon^{-n}\int H T H^T=G+\lambda hh^T+O(\epsilon),\qquad
   \epsilon^{-n}\int H T q=S^T(q_j)+\lambda hq(p)+O(\epsilon).
\]
It follows that \(a_\epsilon=A_\lambda+O(\epsilon)\), \(g=T(q-H^Ta_\epsilon)\), \(\|g\|_1=O(\epsilon^n)\), and each mass \(\int_{\mathrm{cap}\,j}g\) equals \(\epsilon^n\) times the \(j\)th weighted residual above up to \(O(\epsilon^{n+1})\). Expanding the smooth reduced kernel in its boundary slot, on each compact subset of the interior and with all fixed derivatives,
\[
          U_{\rm in}=a_\epsilon^T\phi+
                 \epsilon^n t C\,W_p+O(\epsilon^{n+1}).                    \tag{3}
\]
Exterior convergence is to \(U_0\), also up to every wall patch disjoint from the centers, in \(C^1\) and higher finite norms. The same holds for the interior convergence to \(A_\lambda^T\phi\) on those patches. This follows from the two Dirichlet kernels being smooth there in their separated boundary and spatial variables, including at the wall, and the \(L^1\) estimate on \(g\).

## 4. Keeping every interior nodal bridge open

In every open sign domain of \(v\) we can choose finitely many compact paths and compact balls containing all but a prescribed small volume of that domain. More precisely choose the balls first by exhaustion in each domain and choose paths joining their centers and the endpoints of the finitely many short crossing segments. On their union inside the open domains \(|v|\) has a positive minimum. The balls need not be disjoint and the omitted volume will be chosen below the Faber–Krahn threshold. Fix all segments and balls before taking \(\lambda\) sufficiently small, shrinking the segments initially where necessary. On these sign-domain compacts \(A_\lambda^T\phi\) stays nonzero for small \(\lambda\). The opening-side connection uses an additional endpoint in the domain incident to \(p_1\); since \(H_1^TA=q_1\ne0\), choose the phase \(\chi\) already in §2 with \(\operatorname{Re}(e^{-i\chi}q_1)\ne0\). A fixed sufficiently short inward normal segment then lies in a single sign domain before the perturbation.

Crossings with \(u(x_\alpha)\ne0\) present no further issue. At a crossing with \(u(x_\alpha)=0\) but \(\phi(x_\alpha)\ne0\), parameterize its segment by signed distance \(\sigma\) from \(x_\alpha\). The limiting field at fixed \(\lambda\) is
\[
      d_\alpha\sigma+O(\sigma^2)
          +t C \big(\psi_p(x_\alpha)+O(|\sigma|)\big).
\]
There is no zero for all sufficiently small \(t>0\): any possible zero on this sufficiently short fixed segment has \(\sigma=O(t)\) by its real projection along \(d_\alpha\); its projection perpendicular to \(d_\alpha\) then has nonzero first-order coefficient \(C\psi_p(x_\alpha)\). Compactness and (3) preserve each resulting path for sufficiently small \(\epsilon\).

At a crossing with \(\phi(x_\alpha)=0\) the resonant field vanishes there for every coefficient \(a_\epsilon\), however slowly these coefficients converge. By (3) its true value at that point is \(\epsilon^n t C W_p(x_\alpha)+O(\epsilon^{n+1})\). The complex normal derivative tends to \(d_\lambda=d_\alpha+t C\,\partial_{\nu_\alpha}\psi_p(x_\alpha)\), which is not real-collinear with \(C\). Along the sufficiently short segment its component along \(d_\lambda\) stays strictly monotone. Any zero must be at \(\sigma=O(\epsilon^n)\). Taylor expansion there, or uniform \(C^1\) convergence and the small interval, makes the projection of the field perpendicular to \(d_\lambda\) equal to the same nonzero order-\(\epsilon^n\) term up to \(o(\epsilon^n)\). Thus even hypersurfaces shared by every cavity eigenfunction have an open crossing.

## 5. Crossing the screen and excluding arbitrary rivals

At \(p_1\) there is a real linear functional \(L:\mathbb C\to\mathbb R\) positive on \(q_1\) and \(-B\), since these are noncollinear. The limiting fields \(L U_0\) outside and \(L(A_\lambda^T\phi)\) inside are strictly positive on the two sides of a small fixed ball \(B_\delta(p_1)\), up to the wall where both vanish. This follows throughout a wall chart by their strict inward-to-fluid conormal slopes. Shrink \(\delta\) so it excludes all the other centers and \(\lambda_1^D(B_\delta)>k^2\). On its spherical boundary the aperture fields converge uniformly on the separated open sides and in \(C^1\) up to the unperforated wall near the equator. Thus for all small \(\epsilon\), \(LU_\epsilon\ge0\) on this boundary. On the remaining screen inside the ball its trace is zero. Testing its negative part on the cut ball and using \(\lambda_1^D(B_\delta)>k^2\) proves \(LU_\epsilon\ge0\) throughout. The ball cut by a wall graph with a central opening is connected; the strong minimum principle for a nonnegative supersolution of the Laplacian now gives strict positivity. This is a nonzero path from a fixed exterior point to a fixed interior point, independent of the detailed pressure profile at the aperture rim.

There is no circular dependence of \(\lambda\) and these paths. Before choosing \(\lambda\) fix a small initial normal interval at \(p_1\) on either side where the projections along the original \(q_1\) have strict slopes. For all sufficiently small \(\lambda\) and sufficiently small \(\epsilon\), on any fixed compact subinterval away from the center the corresponding complex fields remain nonzero, from uniform convergence to \(U_0\) or \(A_\lambda^T\phi\), including its \(O(t)\) perturbation in slope. After \(\lambda\) is fixed, the positive crossing ball may be smaller than the initially chosen interval. Connect its endpoints to the fixed nodal-domain and exterior path endpoints by the two residual compact normal segments. The selected nonzero compact exterior points are connected to infinity by hypothesis.

Choose a sufficiently large enclosing ball with an unbounded nonzero exterior zone for all small apertures. Such a common zone follows from the uniform bound for the Cauchy data on a fixed free enclosing sphere, its outgoing representation, and the incident modulus one. Fill all but a volume smaller than that of the Euclidean first Dirichlet eigenball at \(k^2\) with the preceding finite arrays of compact nonzero balls inside and outside, linked to infinity by the paths above. For each fixed sufficiently small aperture size \(\epsilon\), all paths and finite balls have positive clearance from the screen and a positive field minimum. Sufficiently thin admissible solid neighborhoods of the residual screen retain these properties by fixed-screen Mosco convergence, with uniform far-zone control. The threshold may depend on \(\epsilon\) and applies to every admissible thickening containing the screen within the specified shrinking tube. The construction and connected exterior verification for smooth or analytic thickenings are given in [the general shell proof](soft-two-aperture-general-shells.md).

Any equal-data soft rival has identical field in the unbounded joint exterior and cannot be hit first on these paths. Both true-side and rival-side discrepancy domains consequently miss all selected balls and have volume smaller than the first Dirichlet eigenball. A nonempty discrepancy contains a physical Dirichlet eigenfunction at \(k^2\), by restriction of a nontrivial real quadrature and extension by zero using the zero traces. Faber–Krahn rules it out for either candidate, with no regularity of their mutual contacts or competitor complexity bound required.

**What worked.** One extra weighted aperture makes all leading regular sources real multiples of the same complex residual \(C\). At ordinary nodal bridges it moves the resonant coefficient in a controlled direction. At a nodal point fixed by the entire eigenspace, the same residual multiplies the first reduced Green pressure with a deterministically chosen nonzero coefficient. Noncollinear opposing fluid slopes open a path through the actual portal by a local maximum principle. When the residual has a locally fixed phase, choosing the perpendicular quadrature at the outset preserves all needed strict crossings. **What remains.** At general smooth references the proof uses the exterior full-measure nonzero sea. It prescribes aperture positions and relative masses. Arbitrary placements or thicker shells still require separate analysis.
