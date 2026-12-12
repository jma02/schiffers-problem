# A traveling wave fixes the local Helmholtz pairs with its current lines

Let \(U=e^{ikd\cdot x}+w\) be the physical planar total of a nonempty sound-soft candidate. Use \(k>0,\ |d|=1\), outgoing normalization \(w(r\omega)=r^{-1/2}e^{ikr}(F(\omega)+O(r^{-1}))\), and the positive quarter-turn \(R(x,y)=(-y,x)\). On a regular chart write
\[
 U=\rho e^{i\theta},\qquad J=\Im(\overline U\nabla U),\qquad
 \nabla h=RJ,\qquad J\ne0 .
\]
The angle \(\theta=\arg U\) and the stream \(h\) are local orthogonal coordinates. Additive choices of \(\theta,h\) play no role.

**Suppose \(V\) is any complex solution of the same Helmholtz equation on a connected open set in the native fluid, with two independent real quadratures. If its current is parallel to \(J\) on one open patch, then \((\Re V,\Im V)^t=M(\Re U,\Im U)^t\) for one constant invertible real matrix on the whole connected set.** The same holds if \(U\) on the chart is any regular determination reached by real continuation from the far germ. Only \(U\) needs such an access. In particular \(V\) may be specified only in a small ball of a buried chamber. Its current magnitudes, orientation, and Cauchy data can all be unknown. The converse follows since a real change of basis multiplies the current by its determinant. The earlier comparison on the unbounded joint exterior required the second field to reach infinity; it also tested algebraic spatial slopes. [Earlier phase and far-field comparison](34-phase-carrier.md)

## The local obstruction in phase and stream coordinates

Put \(H=\rho^4\) and
\[
              D_U=\det\big(\partial_\theta^i\partial_h^j H\big)_{0\le i,j\le2}.
                                                               \tag{1}
\]
This determinant cannot vanish identically on any open regular chart of the physical solution or any of its real continuations.

First see what failure of the stated rigidity would imply. Shrink to a box in the two coordinates with \(J,J_V\ne0\). Such a box exists: identically zero current would give constant phase locally and dependent quadratures by continuation. Conjugating \(V\) if necessary gives \(J_V=fJ,\ f>0\). Both currents are divergence free, hence \(J\cdot\nabla f=0\) and \(f=f(h)\). If \(V=\sigma e^{i\phi}\), its phase gradient is parallel to \(\nabla\theta\); hence \(\phi=T(\theta)\). The equality \(\sigma^2 T'\nabla\theta=f\rho^2\nabla\theta\) gives \(T'>0\) and
\[
                 V=\rho b(h)g(\theta),\qquad
                 b=\sqrt f,\qquad g=e^{iT}/\sqrt{T'} .
\]
The real and imaginary parts of the equation for \(U\) give
\[
 (\Delta+k^2)\rho=\rho|\nabla\theta|^2,\qquad
 \Delta\theta=-2\nabla\log\rho\cdot\nabla\theta .
\]
Also \(\operatorname{div}(\rho^{-2}\nabla h)=\operatorname{div}(R\nabla\theta)=0\), whence \(\Delta h=2\nabla\log\rho\cdot\nabla h\). Differentiate \(V=\rho b g\) in its equation, use orthogonality and \(|\nabla h|^2=\rho^4|\nabla\theta|^2\), and divide by \(\rho|\nabla\theta|^2\). This gives
\[
                  b(g''+g)+g\,\partial_h(H b')=0.                 \tag{2}
\]
In particular \(\partial_h(Hb')=b A(\theta)\) with \(A=-(g''+g)/g\). If \(b'\ne0\) somewhere, on a smaller box integration in \(h\) gives \(H=(B(h)A(\theta)+C(\theta))/b'(h)\), \(B'=b\). This sum of two separated products makes (1) vanish throughout the box. Once the nonvanishing assertion is proved, \(b\) is constant and (2) gives \(g''+g=0\). Thus \(V\) is a constant complex linear combination of \(\rho\cos\theta\) and \(\rho\sin\theta\). Its real quadratures are independent, so the real matrix is invertible. Analytic continuation gives the identity throughout the connected common chart.

## Far-field proof of the obstruction

In fixed spatial coordinates the two differentiations are
\[
          \partial_\theta=\frac{\rho^2J\cdot\nabla}{|J|^2},\qquad
          \partial_h=\frac{RJ\cdot\nabla}{|J|^2}.
\]
Thus multiplying (1) by a sufficiently large integer power of \(|J|^2\) gives a real analytic expression in the spatial jets of the two pressure quadratures. This expression continues through both pressure and current zeros. An identically vanishing germ reached by real continuation would propagate back to the physical far germ.

Fix \(\omega\) with \(F(\omega)\ne0\), \(\beta=\omega\cdot Rd\ne0\) and \(\alpha=\omega\cdot d-1\ne0\). Such directions exist since \(F\) is analytic and nonzero by Rellich and the nonvanishing incident trace. Put \(Z=r^{-1/2}e^{ikr(1-d\cdot\omega)}F(\omega)\). At \(x=r\omega\),
\[
 H=1+4\Re Z+O(r^{-1}),\qquad J=kd+O(r^{-1/2}).
\]
For the jet calculation, use the usual differentiated outgoing expansion through four spatial derivatives, obtained by differentiating the exterior Green representation on a fixed enclosing circle. On an angular neighborhood the demodulated leading term is \( |x|^{-1/2}e^{ik(|x|-d\cdot x)}F(x/|x|)\). A spatial derivative falling on its amplitude or on a previously differentiated angular direction costs an additional \(O(r^{-1})\), while differentiating its phase multiplies by \(ik(\omega-d)\). The remainder for the demodulated outgoing field and each required derivative is \(O(r^{-3/2})\). Products of two differentiated scattered factors in \(H\) cost \(O(r^{-1})\). The coefficients of \(\partial_\theta,\partial_h\) differ from those of \(k^{-1}d\cdot\nabla,k^{-1}Rd\cdot\nabla\) by \(O(r^{-1/2})\) through the three needed derivatives. Applied to \(H-1=O_{C^4}(r^{-1/2})\), all terms containing one such coefficient error are \(O(r^{-1})\).

Accordingly each positive-order entry of (1) is \(4\Re[(i\alpha)^i(i\beta)^jZ]+O(r^{-1})\). The entry at \(i=j=0\) is \(1+O(r^{-1/2})\). Its complementary \(2\times2\) block has leading entries
\[
 4\begin{pmatrix}
   -\alpha\beta\Re Z & \alpha\beta^2\Im Z\\
   \alpha^2\beta\Im Z & \alpha^2\beta^2\Re Z
 \end{pmatrix}.
\]
The other determinant terms are products of three \(O(r^{-1/2})\) entries. Consequently
\[
                  D_U(r\omega)=-16\alpha^3\beta^3 |F(\omega)|^2/r
                                      + O(r^{-3/2}).               \tag{3}
\]
This is strictly nonzero far out along that ray, and has opposite signs on suitable rays on the two sides of \(d\). It proves (1) cannot vanish on a regular open patch. In particular the open dense nonvanishing property applies separately on each regular continuation chart.

In a numerical check with a sound-soft disk of radius 0.45 at \(k=1\), the predicted limits of \(r D_U\) on the \(+90^\circ\) and \(-135^\circ\) rays are 7.76342 and −10.85203 respectively. The disk series gives 7.75439 and −10.82877 at radius 4,194,304. The signs agree at each of nine radii. [Reproducible disk check](152-current-check.py)

## Consequences for actual pairs

* **A strict nested or detached pair.** Its discrepancy supports a real two-plane of Dirichlet modes spanned by the two native quadratures. Test a proposed plane in the eigenspace by using any real basis \(p,q\) and computing (1) for \(p+iq\). A constant invertible basis change sends \(h\) to \((\det M)h+\mathrm{const}\), \(\theta\) to a reparametrization of \(\theta\) alone, and \(H\) to \(H|M(\cos\theta,\sin\theta)^t|^4\). Multiplication by this nonzero function and the coordinate changes give invertible triangular row and column transformations in (1). Thus vanishing on a patch excludes the plane independently of its basis. At an exact Dirichlet doublet this rules out the original fixed pair, at any amplitude, if the determinant vanishes identically on even one regular interior ball. At higher multiplicity all eligible planes must be excluded. A second exclusion is a different real Helmholtz two-plane on that ball with parallel currents. This second plane need not be Dirichlet or extend out of the ball.
* **Two crossing completions.** In the last-chamber configuration of [111](111-crossing-determinations.md), a pocket with different physical determinations has quadrature planes spanning at least three dimensions, by its two native exits. Its two current directions must therefore be nonparallel on an open dense subset of the pocket. To test proposed branches it suffices to compare their line-direction germs, e.g. two projective slope charts. If they agree on a ball of every possible common-fluid pocket, the fields agree on all their overlaps in that configuration. A separate enclosure constraint demanding a mismatched pocket then excludes the two completions. This conclusion uses the exit condition from 111; current-direction agreement alone gives a constant real basis change on an arbitrary bounded overlap.
* **Counting branches.** Among full pressure determinations from the single far germ, equality of real phase planes is exactly equality of the unoriented current-direction germs: one implication is multiplication by a determinant, and the other is the local theorem. An analytic or meromorphic direction germ can be recorded even at an isolated zero by the quotient of two current components, wherever the chosen denominator is not identically zero. A count using every meromorphic continuation of the slope, including continuations not established to lift to pressure, gives an upper bound on the number of possible phase planes. It can be used in the existing [chamber-count estimates](../counting-one-wave-obstacles-from-overlapping-continuations.md).

An annular separated mode \(R(r)e^{im\varphi}\) illustrates the doublet obstruction: on a regular box \(h\) and \(H\) both depend on \(r\) alone, so (1) vanishes. The previous algebraic-slope test already handles that particular annulus. The criterion here concerns the amplitude in its own phase and stream coordinates, and requires no algebraic relation among spatial coordinates. We have not deduced determinant vanishing from general strict nesting, and a crossing need not have any trapped common-fluid pocket. These tests give conditional exclusions of the last pair.

## A true wall cannot hide its nonanalyticity in the real stream

At any point \(p\) of a native \(C^2\) Dirichlet wall, **real analytic extension of the single scalar stream from the fluid side through \(p\) is equivalent to local real analyticity of the wall, and to extension of the full pressure there**. The same equivalence holds for extension of the two current components. This includes a zero of the full conormal and requires no order bound.

Suppose \(\widetilde h\) is such a stream extension, and let \(c\) be its wall level. Its gradient and Hessian vanish along the wall in its ball. In fact at any wall point \(z\), the fluid expansions are \(U(x)=q(z)\nu(z)\cdot(x-z)+o(|x-z|)\) and \(\nabla U(x)=q(z)\nu(z)+o(1)\). The leading term in \(\overline U\nabla U\) is real. Thus \(J=o(|x-z|)\) on the fluid side and the derivative of the analytically extended \(J\) vanishes in all directions by testing an open cone.

Choose Cartesian tangent and inward-fluid normal coordinates \(x,y\) at \(p=0\). Take a real basis of the two pressure phases with distinct boundary vanishing orders \(s<t\). The leading Dirichlet harmonics on the tangent half-plane are nonzero multiples of \(r^s\sin(s\alpha)\) and \(r^t\sin(t\alpha)\). Integration of the radial stream derivative on fixed interior rays gives the first nonzero term of degree \(m=s+t\), up to a nonzero constant, with angular factor
\[
       s\cos(s\alpha)\sin(t\alpha)-t\sin(s\alpha)\cos(t\alpha).
\]
These one-sided expansions also follow in a conformal half-disk chart; the derivative of its coordinate map at the boundary point is an invertible similarity, which gives the same leading Taylor polynomial for the assumed analytic extension in the Euclidean chart. Testing all interior rays identifies its homogeneous polynomial \(P_m\) and rules out lower terms. [One-sided expansions, choice of the two orders and radial integral](../wall-phase-turning-and-isolated-shell-vortices.md)

At \(\alpha=0\) the angular factor starts with \(st(t^2-s^2)\alpha^3/3\). Thus \(P_m(1,v)\) has a root of exactly order three at zero. Put \(A=\partial_y^2\widetilde h\); it vanishes on the wall. Its term of degree \(m-2\) has a simple tangent root, since \((\partial_y^2P_m)(1,v)=(d^2/dv^2)P_m(1,v)\). The function \(x^{-(m-2)}A(x,xv)\) extends analytically to \(x=0\) with nonzero \(v\)-derivative at \((0,0)\). Its unique small zero branch is \(v=v(x)\) real analytic. The actual \(C^2\) wall graph has \(y/x\to0\) and satisfies \(A=0\), so it is \(y=xv(x)\) on both sides of \(p\). This proves wall analyticity.

An analytic Dirichlet wall gives a native pressure extension by analytic boundary regularity. A full pressure extension gives analytic divergence-free current, and a local primitive of its rotated one-form extends \(h\) after fixing its additive constant. An analytic current extension alone also satisfies the divergence identity by continuation. These observations prove the equivalences. [Analytic boundary extension](128-wall-clearance.md)

## How many singular points do crossing walls require?

Suppose the far germ of the **unoriented current direction alone** has a single-valued continuation as a nonsingular real analytic line field \(\ell\) throughout \(\mathbb R^2\setminus S\), where \(S\) is finite. No continuation of pressure across \(S\), meromorphic growth there, or restriction on boundary curvature is assumed. A real slope represented by a quotient need only be regular as a projective direction off \(S\); a vertical direction is ordinary.

1. Every material component of every candidate contains a point of \(S\). With \(|S|=1\) an attainable datum has exactly one candidate, even allowing arrays. With \(|S|=0\) the data are unattainable.
2. Two incomparable **connected** candidates require at least four distinct points of \(S\). In fact add the number of distinct marks on both walls, the number of connected components of each of the two open private material differences, and the number of bounded common-fluid pockets. This sum is at most \(|S|\), and the first term is at least two. Thus \(|S|\le3\) makes the full connected list a strictly nested chain. No assumption on connectedness of the common exterior is needed.

**Tangency and one marked point.** The projected native current agrees with \(\ell\) everywhere in the fluid off \(S\) where it is nonzero, by continuation of the collinearity identity in the connected punctured fluid. On a small ball avoiding \(S\) choose a nonvanishing generator \(X\) of \(\ell\). In the local fluid write \(J=fX\); \(f\) tends continuously to zero at a wall. The transport equation \(X\cdot\nabla f=-(\operatorname{div}X)f\) holds there. If \(X\) were transverse to the wall, the entering trajectories from a smaller wall patch and the zero initial value would make \(f\) vanish on an open fluid box, contrary to phase independence. Thus every wall away from marks follows the integral curves of \(\ell\), including at removable current zeros.

A whole filled Jordan component missing \(S\) would carry a continuous line field whose restriction to its wall is the tangent. That boundary map into \(\mathbb{RP}^1\simeq S^1\) has degree two in counterclockwise traversal, whereas a map extending over a disk has degree zero. This proves the component count. When \(S=\{p\}\), the degree on a large circle is zero since the physical current tends uniformly to \(kd\). The director degree is therefore zero on any Jordan wall strictly enclosing \(p\), by homotopy in the punctured plane. Such a wall cannot be tangent everywhere. Every candidate is consequently connected, with \(p\) **on** its wall.

For any two distinct connected candidates, a shared regular wall point puts both on the same maximal orbit in the complement of \(S\). A mark-free Jordan wall is a whole periodic orbit and fixes the other wall. Otherwise each open piece between consecutive marks on a wall is one complete orbit there, by local uniqueness and compactness. The endpoints of a shared piece are common marks. If both endpoints are one point, its closure is already a whole Jordan wall, again fixing the other wall. Consequently distinct walls with at most one common mark can meet only at that single mark. Two Jordan walls with just one common point \(p\) have connected punctured walls, so by Jordan separation their filled solids are nested or their interiors are disjoint. In the disjoint-interior case the two filled disks meet only at \(p\); their exterior union of fluid domains covers the punctured plane and their joint fluid is connected (the elementary planar separation theorem for two nonseparating compacta with connected intersection). The equal fields glue on the punctured plane. They are bounded near \(p\) by native boundary continuity, so the isolated Helmholtz singularity is removable. This gives the impossible entire outgoing correction. In the nested case the outer fluid is the unbounded common exterior all the way to the contact. The **nested single-point contact theorem** makes the entire connected walls coincide, including when the conormal vanishes. This is the theorem starting from one tangency, stronger than propagation starting from an open shared patch. This proves the single-mark result and the two-common-mark requirement for incomparable walls. [Nested single-point contact](../../finite-list/finite_list.tex#L3743) · [Same-side contact proof](../../Schiffer_Ansh/scratchpad/cusp.md)

**Private lobes and trapped pockets.** Let \(K_1,K_2\) be incomparable, with normalized native streams \(h_i\). The [common-height theorem](148-coherence.md) gives \(c(K_1)=c(K_2)=c\). The joined solid is connected. Each bounded component \(P\) of its complement has connected frontier, as does the unbounded component (each complementary domain of a planar continuum is simply connected on the sphere). Its frontier meets both walls: if it lay in one solid, a point in \(P\) could escape to infinity in the exterior of that solid without crossing the frontier. Each \(h_i\) is continuous up to both kinds of frontier points, extending constantly across its own solid. On \(P\) both native currents follow \(\ell\) away from \(S\). The local rigidity theorem and continuation on \(P\) give \(h_2=a h_1+b\) there, with real \(a\ne0\). On \(\partial P\), \(h_1\) thus has possible values \(c\) (its own wall) and \((c-b)/a\) (the other wall). Connectedness and contact with both force \(h_1=h_2=c\) on the whole frontier. The same boundary equality holds on the unbounded common-fluid frontier by the original calibration.

Every component \(Q\) of \(K_2^\circ\setminus K_1\) is native fluid for \(U_1\) and has \(h_1=c\) on its entire boundary. Indeed its boundary is in \(\partial K_1\cup\partial K_2\). At a point on \(\partial K_2\) free for \(K_1\), a graph box disjoint from \(K_1\) has its connected outer side in one common-fluid component, whose frontier has just been treated. The reverse private differences use \(h_2\). Each private component and each trapped pocket is bounded, with its native nonconstant stream equal to \(c\) on its boundary. Its closure therefore furnishes an interior local maximum above \(c\) or minimum below it.

Such a fluid extremum is strict. Order the leading harmonics of the independent real phases at the point by degrees \(m\le n\), canceling proportional leading terms first. If \(m<n\), their angular Wronskian is nonzero and mean-zero by orthogonality; radial integration therefore makes the first stream term change sign. If \(m=n\), independence of the leading harmonics gives \(m\ge1\) and a leading stream increment equal to a nonzero constant times \(r^{2m}\), uniformly in angle. Hence equality of the extremal value occurs only at the point locally. At a regular director an integral curve of \(X\) through the point would have constant stream, since \(X\cdot\nabla h=0\) even when \(J=0\). This contradicts strictness, so the actual open component contains a mark. The two private families, all trapped pockets, and the common wall marks are pairwise disjoint, proving the count without filling any loop in a private lobe. [Interior Helmholtz extremum classification](../two-disk-exterior-vortex-obstruction.md)

For a strictly nested chain, fix one stream value \(c\) occurring on \(s\ge2\) of its walls. Use the physical total of the smallest candidate in the chain. It agrees on the exterior of each larger candidate and hence takes those candidates' calibrated wall values there by continuity. The \(s-1\) open annuli between successive walls of this value have stream \(c\) on both boundaries, so their strict extrema require \(s-1\) distinct marks. The smallest selected filled solid contains another mark. There must be a further mark outside the *open* largest selected solid: if all marks were strictly inside it, its regular tangent director would have degree two on the wall, whereas the homotopic far circle has degree zero. Thus \(s+1\le|S|\). In particular with \(|S|\le2\) all connected candidates form a strictly nested chain with **pairwise distinct** stream values.

The one-point condition here is a conditional uniqueness test. No nonempty physical sound-soft example with this global one-puncture director continuation has been established here. The three-point conclusion still permits strictly nested connected obstacles; remaining regular periodic leaves may have the same director on a whole annulus.

A subsequent verification excludes the one-point hypothesis for every real-analytic wall, including the paper’s experimental obstacle, and for every fixed \(C^2\) obstacle at sufficiently low frequency. Any remaining example needs its single nonanalytic wall point to support an essential singularity of every real pressure quadrature when continued from inside the material. [Verification and outstanding case](153-one-point-verification.md)
