# One-wave identification of real-analytic approximants to arbitrary embedded tori in three dimensions

Fix a compact positive wave-number interval and the entire sphere of incident directions. In every smooth neighborhood of a bounded smooth embedded solid in \(\mathbb R^3\) whose boundary is a connected torus and whose exterior is connected, there is a real-analytic solid which each individual plane wave in this family identifies against every admissible sound-soft rival. The same result holds for finitely many disjoint such components. The solid torus may be knotted. The marking calculation by itself excludes every proper contained rival for small explicit graph modifications of **any** fixed analytically parametrized base torus throughout the band. No rotational property is required of the base field, its conormal or its competitor.

## 1. A horizontally conformal collar on any analytic torus

Use an analytic torus parametrization \(x_0(\theta,\phi)\) with two \(2\pi\)-periodic angles. Such reference parametrizations are available arbitrarily close to any smooth torus embedding by Fourier polynomial approximation in the smooth parameters. Let \(r\) be exterior signed distance in a two-sided analytic collar, with metric \(dr^2+g_{ab}(r,x)dx^a dx^b\), \(x=(\theta,\phi)\). Solve the complex eikonal equation for \(B=v+i\tau\) with initial data \(B(0,x)=i\theta\) modulo \(2\pi i\), taking the real positive normal derivative. Explicitly its Cauchy equation is
\[
 \partial_rB=\sqrt{-g^{ab}\partial_a B\partial_b B},\qquad
 \partial_r B(0,x)=\sqrt{g^{\theta\theta}(0,x)}>0.
\]
The local analytic square-root branch exists at every wall point. Analytic Cauchy existence and uniqueness glue to a uniform compact toroidal collar, with integer multiples of \(2\pi i\) accounting for the \(\theta\) lifts. The map \((r,\theta,\phi)\mapsto(v,\tau,\phi)\) is an analytic diffeomorphism on a sufficiently small full collar because it is the identity in the two angles on the wall and has \(v_r>0\) there. Write \(X(v,\tau,\phi)\) for its physical inverse. The real and imaginary parts of the eikonal say \(|\nabla v|^2=|\nabla\tau|^2=:a>0\) and \(\nabla v\cdot\nabla\tau=0\). The third coordinate is the old \(\phi\) extended along signed-distance normals. There is no requirement that \(\nabla\phi\) be perpendicular to either of the two gradients.

Dividing the Euclidean Helmholtz equation in this collar by \(a\) gives
\[
 U_{vv}+U_{\tau\tau}+(b_1\partial_v+b_2\partial_\tau)\partial_\phi U
 +c\partial_{\phi\phi}U+(d_1\partial_v+d_2\partial_\tau)U+d_3U_\phi+eU=0.        \tag{1}
\]
All coefficients are fixed real-analytic functions of the three real coordinates, uniformly at frequencies in the chosen band (only \(e=k^2/a\) uses \(k\)). The principal matrix is positive definite on the real collar. This construction removes the need for the two-plane distribution spanned by \(\nabla v,\nabla\tau\) to be integrable.

For a large integer \(m\) and fixed sufficiently large \(P\) put \(\epsilon=m^{-P}\) and
\[
 Z_m(z)=z+\epsilon e^{-m z},\qquad z=s+i\theta,\qquad
 x_m(\theta,\phi)=X(\Re Z_m(i\theta),\Im Z_m(i\theta),\phi).
\]
This is a real-analytic periodic embedded surface, arbitrarily close in every prescribed finite smooth norm when \(P\) is large enough. On \(0\le s\le s_0\) for a fixed short exterior collar, \(|Z'_m-1|\le m\epsilon\). The parameter map is injective there (on the lifted convex strip the perturbation is globally Lipschitz with constant \(<1\), also after periodic shifts), regular and on the exterior side of the new wall. Composing with \(Z_m\) sends (1) to
\[
 W_{ss}+W_{\theta\theta}+ (B_1\partial_s+B_2\partial_\theta)W_\phi
 + C W_{\phi\phi} +(D_1\partial_s+D_2\partial_\theta)W+D_3W_\phi+E W=0 .            \tag{2}
\]
The meridian Laplacian uses the usual conformal factor \(|Z'_m|^2\). Multiplying each old meridian derivative by that factor turns it into the real adjugate of the meridian Jacobian acting on \((\partial_s,\partial_\theta)\): its entries are linear in \(\Re Z'_m,\Im Z'_m\). The longitudinal derivatives commute with the holomorphic map, which is independent of \(\phi\). Thus (2) has analytic coefficients **even at \(Z'_m=0\)**, where it remains a chain-rule identity for pullbacks of physical solutions. No division by a vanishing meridian derivative occurs.

## 2. Uniform exterior angular bounds

Use the notation, Fourier norms and strips of [the curved-tube estimate, §§1–3](soft-3d-curved-tube-self-return.md), with \(T=((P-1)\log m+\log\log m+\log A)/m\), \(L=2T\), \(H=1+\log m\). On the exterior strip \(w=T-s/2\), and on the inward strip \(s=-u,\ w=T-u\), the coefficients with one meridian derivative, namely \(B_1,B_2,D_1,D_2\), have meridian Wiener norms at longitudinal frequency \(h\) bounded by \(C H e^{-\sigma_0|h|}\). For \(C,D_3,E\) the bound is \(C H^2 e^{-\sigma_0|h|}\). Indeed the fixed analytic coefficients of (1) have absolutely convergent powers/Fourier series on a fixed smaller complex collar. Composing them with the shift \(\epsilon e^{-mz}\) and its conjugated partner perturbs each of the two complexified coordinates by \(O(\log m/m)\) in the weighted Fourier algebra. Taylor expansion gives uniformly bounded norms there, with a fixed reserve in the longitudinal width. Only the one or two factors of \(Z'_m\) and its reflected partner cost \(O(H)\) each. In particular no derivative of these factors enters (2).

On \(0\le s\le s_0\), real \(s,\theta\) and small fixed \(|\Im\phi|\), the physical solution extends holomorphically in \(\phi\) with uniform bounded mixed derivatives through order four, after choosing \(P\) sufficiently large. Here are the details needed with off-diagonal principal coefficients. Before division into nondivergence coefficients, the pulled-back Euclidean operator on this *exterior* strip is the divergence-form metric Laplacian of the regular analytic embedding \(X\circ Z_m\). Its density is positive, its real principal form is uniformly coercive in the gradient and its real coefficients and finitely many derivatives are bounded uniformly in \(m\). For small complex shifts \(\phi\mapsto\phi+b\), these statements persist for the real part of its principal form, by continuity on a fixed complex longitudinal strip. The zeroth term is bounded; slab Poincaré with short fixed \(s_0\) makes its two-sided Dirichlet problem coercive, without mixed-term derivative errors. The physical Dirichlet data on the fixed top parameter surface extend to this strip uniformly because it stays in free space at positive clearance and the analytic maps and their top derivatives are bounded. Spatial analyticity there with uniform constants follows from the harmonic lift \(e^{k x_4}U\) on uniform real balls. The bottom data are zero. Holomorphic parameter-dependent inversion and translation uniqueness give the claimed longitudinal continuation of the physical solution. Real-variable Sobolev elliptic regularity for the complex-shifted, still uniformly strongly elliptic operator on the flat parameter strip gives the finite derivative estimates; at the bottom use tangential differentiation and the equation for the second transverse derivative, or ordinary homogeneous Dirichlet estimates. The fixed exact outgoing resolvent on an enclosing sphere gives uniform real bounds and \(C^3\) convergence to the base on pulled-back collars as in the planar proof. Consequently for some \(\sigma_b>0\),
\[
 \sup_{0<s\le s_0}\left[\frac{\|W_j(s)\|_0+\|\partial_\theta W_j(s)\|_0}{s}
                         +\|\partial_sW_j(s)\|_0\right]\le C e^{-\sigma_b|j|}.       \tag{3}
\]
The absolute meridian sum follows from two more bounded \(\theta\) derivatives and longitudinal contour shift. The zero bottom trace gives the factors of \(s\).

Set \(N_j=\lceil b H(1+|j|)\rceil\) at a large fixed \(b\), and
\[
 X_j=\sup_{0\le s\le L}\big(N_j\|W_j(s)\|_{w(s)}+
                  \|\partial_s W_j(s)\|_{w(s)}+\|\partial_\theta W_j(s)\|_{w(s)}\big).
\]
For \(|n|\le N_j\), (3) bounds the physical contribution to \(X_j\) by \(C(1+LN_j)e^{TN_j-\sigma_b|j|}\), uniformly summable with some positive longitudinal weight. For high meridian orders the zero-endpoint Green kernel for \(-\partial_s^2+n^2\) has weighted integrals \(\le C/N_j^2\), and its output \(s\)- and \(\theta\)-derivatives have weighted integrals \(\le C/N_j\). Pointwise one uses \(|\partial_sG_n(s,v)|\le C e^{-|n||s-v|}\) for \(|n|L\ge1\), from the explicit Dirichlet hyperbolic-sine formula. For \(|n|L<1\) that derivative is bounded by a constant, giving the same bound with a universal larger factor. Weight shifting costs at most \(e^{|n||s-v|/2}\). The homogeneous zero-bottom solution from top data \(L b_{nj}\), \(b=W(L)/L\), contributes \(O((1+LN_j)e^{-\sigma_b|j|})\) to \(X_j\). For its derivative the bounded multiplier is at most \(C(1+L|n|)\), paid by the bound on \(\partial_\theta b_j\) in (3).

With \(E_h=C e^{-\sigma_0|h|}\) the remaining high part is bounded by
\[
 \frac C{N_j}\sum_l E_{j-l}
      \left[H(1+|l|)+\frac{H^2(1+l^2)}{N_l}\right]X_l .                       \tag{4}
\]
The mixed derivative acts first on the physical input, so only \(|l|\) is needed in the first bracket. Since \((1+|l|)/(1+|j|)\le1+|j-l|\), (4) is absorbed in \(\sum_j e^{\sigma_1|j|}X_j\) for fixed small \(\sigma_1>0\) and sufficiently large \(b\). As before, cap the Wiener exponent \(w(s)|n|\) at a finite ceiling to justify the estimate first in finite norms; (3) supplies summability, and the same coefficient convolution and kernel bounds hold. Thus \(\sum_j e^{\sigma_1|j|} X_j=O(1)\).

For \(q=W_s(0)\), differentiating the Green formula at the bottom and paying the meridian weight \(e^{T|n|}\) as before yields, for \(0<\sigma_2<\sigma_1\),
\[
 \left\|q-\big((|n|L/\sinh(|n|L))b_{nj}\big)_{nj}\right\|_{T,\sigma_2}
       \le C L H\longrightarrow0.                                                \tag{5}
\]
Here \(\partial_sG_n(0,v)e^{|n|(T-w(v))}\) is uniformly bounded, and the (unintegrated) bracket of (4) has longitudinally summed norm \(O(H)\) after lowering the weight. The smooth real convergence of \(b\) to the base trace \(q_0\), (3), and the bounded multiplier \(e^{T|n|}|n|L/\sinh(|n|L)\) give modewise convergence and uniformly vanishing weighted tails for \(q\), as in the curved-tube proof.

## 3. The first-order inward Cauchy estimate

Put \(Y(u)=W(-u)\). Inward meridian weight is \(T-u\). Use the four-component state
\[
       a=Y_u,\qquad b=Y_\theta,\qquad c=H Y_\phi,\qquad e=H Y.
\]
In the absence of the other derivatives the first two components satisfy \(a_u=-\partial_\theta b,\ b_u=\partial_\theta a\). At meridian frequency \(n\) this \(2\times2\) matrix has eigenvalues \(\pm |n|\) and orthogonal spectral projectors, so the evolution is bounded by \(C e^{|n|(u-v)}\). Treat \(c_u=H\partial_\phi a\) and \(e_u=H a\) as forcing with identity free propagation. In the first equation the terms in (2) each cost at most \(CH\) times the state and one derivative in \(\phi\). In detail the mixed derivatives cost \(CH\,\partial_\phi(a,b)\), the pure longitudinal term costs \(CH\,\partial_\phi c\), and the lower terms cost \(CH(a,b,c,e)\). Signs changed by the inward variable have no effect on these bounds. The angular weight loss \(u-v\) pays for free meridian propagation. For a fixed reserve of longitudinal width \(0<\eta<\sigma_2\), distribute a loss \(\eta/p\) at each of \(p\) iterates. The norm of the \(p\)-fold Volterra iterate starting from \((-q,0,0,0)\) is bounded by
\[
 C\left(\frac{C H p}{\eta}\right)^p\frac{u^p}{p!}
       \le C\left(\frac{C' H T}{\eta}\right)^p .                               \tag{6}
\]
Since \(HT\to0\), this constructs a solution of (2) through \(u=T\), with state error \(O(HT)\) relative to free propagation. Reconstruct \(Y=\int_0^u a\); the three other state equations give its indicated derivatives. Local analytic Cauchy uniqueness at every interior real slice is justified using the positive remaining angular strips and (6) for uniqueness on short intervals; coefficient of \(W_{ss}\) is still one. The free first component is \(-\cosh(|n|u)q_{nj}\). By (5) it converges uniformly to \(-q_0\) for real angles over the complete inward interval. In particular
\[
       \sup_{0<u\le T,\theta,\phi,k,d}|Y(u)/(-u)-q_0(\theta,\phi)|\to0.           \tag{7}
\]

## 4. Exact self-return and exterior completion

The base trace \(q_0=\partial_v(U_0\circ X)(0,\theta,\phi)\) is a nowhere-zero smooth scalar multiple of the physical conormal wherever that conormal is nonzero: \(X_v\) has nonzero transverse component and the Dirichlet tangential derivatives vanish. It is nonzero somewhere on each component for each plane, and its maximum has a positive uniform lower bound over the compact wave set. Pick such a \((\theta_0,\phi_0)\); keeping \(\phi_0\) fixed choose \(\theta\) within \(\pi/m\) so that \(m\theta\in2\pi\mathbb Z\). At this longitude the physical path is
\[
                 X(-u+\epsilon e^{m u},\,\theta,\,\phi_0).
\]
It starts at level \(v=\epsilon\), immediately moves inward, and returns to exactly \(v=\epsilon\) before \(u=T\) if \(A>2P\). Indeed its endpoint is \(-T+A\log(m)/m>\epsilon\). The full path stays in the fixed true-coordinate collar. By (7) the constructed value stays nonzero for every \(0<u\le T\) along this path. A contained rival missing the component wall would have an analytic physical pullback satisfying (2) along that path for as long as its image stays in the rival fluid. It agrees at the beginning by Rellich; matching across the zero meridian derivative is legitimate by the analytic chain rule in (2). It cannot hit the rival with nonzero continued value. The second encounter with the identical physical start would then be both zero and nonzero. The componentwise same-sided-contact argument rules out every proper contained rival, including deviations on just a single component.

For the full approximation assertion, choose first a smooth reference of the prescribed toroidal topology with connected nonzero exterior for all waves, arbitrarily close to the original by the [deterministic all-wave exterior theorem](all-waves-soft.md). This property holds on a common neighborhood for the chosen compact wave band by [the uniform exterior inclusion proof](soft-compact-band-exterior-access.md). Choose a Fourier-polynomial analytic approximation of each torus embedding inside this neighborhood, retaining the isotopy class, and use it for \(X\). Apply the marking above and remain in the neighborhood. Every competitor is then contained in the marked solid and the return excludes every proper one. If desired include all \(0<k\le K\) by combining any compact band \([a,K]\) with the uniform small-frequency theorem for shapes in one fixed enclosing ball. The exterior argument is independent of the analytic-coordinate construction.

## 5. Every original obstacle topology in filled-set and forward-data approximation

Let \(D\) now be an arbitrary bounded smooth admissible solid in three dimensions. Fix a compact positive band. There are real-analytic approximants \(D_j\) with one toroidal boundary per original connected solid component, on which each tested individual plane wave gives full uniqueness against all soft rivals, such that
\[
 d_H(D_j,D)\to0,\qquad |D_j\triangle D|\to0,\qquad
 \sup_{k,d,\omega}|F_{D_j}(\omega,d)-F_D(\omega,d)|\to0.
\]
These are approximants of the **filled** solids; when the original wall has a different genus there is no assertion of normal-graph or wall-Hausdorff convergence. This corollary supplies no uniqueness verdict for the original unmodified solid.

For each connected interior use a grid of side \(h\downarrow0\) and the finitely many cubes whose closures lie inside it. They cover every fixed compact interior set up to the grid boundaries for all sufficiently small \(h\); their missing volume tends to zero by dominated convergence. Replace each closed cube by a slightly inset smoothed cube, disjoint from all the others, losing an \(o(1)\) fraction of aggregate volume and displacing its points by at most \(O(h)\). The union approximates the filled solid in Hausdorff distance: every point of the original compact closure lies arbitrarily near an interior point with positive wall clearance, and compactness gives a finite net of such interior points. Join the smoothed cubes by thin smooth handles in a tree, inside the original solid. Paths can be routed successively in the connected interior outside the already installed balls and tree: an interior embedded closed ball has connected complement in any connected three-manifold after removal (detour on a slightly larger boundary sphere); compact pairwise disjoint interior balls do too. A tree of such ball components and arcs has a rounded regular neighborhood which is again a ball. Each chosen arc is compact in the fluid assigned by this construction and can receive a positive sufficiently thin regular neighborhood. Finally attach a tiny handle to two neighboring disks of the resulting wall in an interior free patch. The result has connected toroidal boundary and remains inside \(D\). Its volume is at least the already retained cube volume. Apply this independently to the finitely many components, then apply §§1–4 to each entire approximating configuration, choosing analytic graphs close enough to keep the preceding volume and Hausdorff errors. Rounding and the analytic correction use no uniform curvature bound.

Here one needs the forward-data convergence despite newly appearing thin interior gaps; a wall-Hausdorff argument would be insufficient. In a fixed truncating ball extend all soft-fluid Dirichlet functions by zero on the solids. Weakly bounded sequences there converge subsequentially strongly in \(L^2\), and their limit vanishes almost everywhere in \(D\): use convergence in measure of the characteristic functions, strong \(L^2\) convergence of the functions, and the absolute continuity of the limit's squared integral. The smooth true wall then gives zero Sobolev trace. Conversely every smooth test supported away from \(D\) is eventually supported away from the approximants, by filled-set Hausdorff convergence. Density gives the strong recovery property. The fixed outer-sphere outgoing equation, uniform Gårding estimate, limiting direct uniqueness and interior regularity on a fixed free sphere give far convergence also along arbitrary convergent wave parameters, hence the stated uniform convergence on compact parameter space. [Fixed-sphere compactness details](soft-compact-band-exterior-access.md)

## 6. Higher-dimensional flat torus boundary charts

The same argument works in ambient \(n\ge3\) for an embedded analytic boundary parametrized by \(T^{n-1}\), and gives smooth-topology analytic density for that boundary type. Choose the first angular coordinate in the scalar eikonal equation and write the other \(n-2\) angles as \(\boldsymbol\phi\). The principal block in the two meridian variables is still the scalar plane Laplacian. There are finitely many mixed terms \(B_{i\mu}\partial_i\partial_{\phi_\mu}\) with coefficients \(O(H)\) and longitudinal terms \(C_{\mu\nu}\partial_{\phi_\mu}\partial_{\phi_\nu}\) with \(O(H^2)\). Use \(j\in\mathbb Z^{n-2}\), replacing \(|j|\) by \(|j|_1\) in (3)–(6). Simultaneous small complex shifts of the longitudinal coordinates retain real-part coercivity; take \(P\) larger to pay the dimension in Sobolev embedding. The coefficient majorants \(e^{-\sigma_0|j-l|_1}(1+|j-l|_1)\) are summable in any fixed dimension and the same scalar high-meridian threshold works. The inward state contains \(H Y_{\phi_\mu}\) for each \(\mu\) and still pays only one longitudinal derivative per time iteration. No new symmetry or separability is introduced. This extension assumes an actual embedded torus boundary and does not cover arbitrary compact manifolds which merely have a nonvanishing vector field.

**What worked.** A circle coordinate without critical points on the wall provides the real-analytic eikonal collar. Its mixed longitudinal derivatives survive the conformal branch as first-order meridian terms, and one longitudinal derivative loss per time iteration suffices for the complete system. The return reaches the identical physical starting coordinate, which makes the contradiction independent of how a rival wall is arranged behind the true one. Thin handled cube fillings also allow approximation in volume, filled Hausdorff distance and full forward data for every original topology in three dimensions.

**Where it stops.** A compact orientable surface admitting an everywhere submersive circle coordinate must be a torus: its nonvanishing tangent gradient forces Euler characteristic zero. This global coordinate proof gives no arbitrary-genus or sphere density conclusion. A purely local eikonal collar also needs a global analytic marking which preserves the required one-sided high Fourier content and a justified replacement for the two periodic Fourier estimates.

**Independent checks.** The eikonal collar, the mixed first-order Cauchy estimate, the exact return and componentwise contact in §§1–4 were reviewed independently in the geometry worktree. A second review in the shell worktree checked the complex-shifted slab coercivity, capped Fourier norms, small-\(|n|L\) Green derivative, weighted longitudinal convolution and nonhomogeneous top-data derivative in §2. For other topologies, the [Kelvin point marker](soft-kelvin-point-mark-any-topology.md) resolves the global geometry of defining a return but retains a local curved-wall estimate as a separate unresolved step.
