# At small positive frequency the total sound-soft field has no exterior point zeros

Fix a nonempty bounded sound-soft obstacle \(D\subset\mathbb R^n\), \(n\ge2\), with compact \(C^2\) wall and connected exterior \(E\). The solid may be disconnected. There is \(k_0(D)>0\) such that for **every** \(0<k<k_0(D)\) and every direction \(d\), the total field \(U=e^{ikd\cdot x}+U^s\) is nonzero at every point of \(E\) and has a single-valued continuous real argument there. The directions are handled uniformly. This concerns the complex field; its individual real phases may change sign.

## Experiment 1. The planar constant mode with all boundary components present

Write \(S_0\) for the logarithmic single layer with kernel \(-\log|x-y|/(2\pi)\) and \(S_k\) for the outgoing layer with kernel \(iH_0^{(1)}(k|x-y|)/4\). Denote by \(\mu\) the equilibrium charge on the whole solid, normalized to unit mass. Its potential has the *same* value \(c_D=-\log\operatorname{cap}(D)/(2\pi)\) on every component. The exterior logarithmic Green function in the normalization needed here is
\[
 H_D=c_D-S_0\mu.
\]
It vanishes on the walls, is strictly positive in \(E\), and grows as \(\log|x|/(2\pi)+O(1)\). Its conormal pointing into the fluid is strictly positive at every wall point by the Hopf lemma, with a uniform positive minimum by compactness.

Here are operator details permitting all components simultaneously and also \(\operatorname{cap}(D)=1\). On a compact \(C^2\) wall the augmented static layer
\[
             (\psi,c)\longmapsto(S_0\psi+c,\ \textstyle\int\psi)
\]
is an isomorphism \(L^2(\partial D)\times\mathbb C\to H^1(\partial D)\times\mathbb C\). For completeness the logarithmic kernel on each smooth periodic arclength component differs from \(-\log|2\sin(\pi(l-l')/|\Gamma|)|/(2\pi)\) by a kernel whose tangential derivative is continuous (bounded with vanishing diagonal singular remainder suffices), so the difference is compact \(L^2\to H^1\). The other components have smooth separated kernels. The periodic kernel is an order-minus-one Fourier multiplier on nonconstant modes and has only the scalar constant defect per component. Thus the augmented operator is Fredholm of index zero. A null pair has zero total mass so its real or complex potential tends to zero at infinity. With common constant boundary value, the bounded exterior Dirichlet solution is the same constant: subtract the constant and use removable harmonicity at the compactified two-dimensional infinity and maximum principle. The common value and potential are therefore zero. The interiors have zero potential, so the derivative jump gives \(\psi=0\), followed by \(c=0\). Applying the inverse with prescribed unit mass and boundary potential constant gives \(\mu,c_D\); the smoothness, sign and stated capacity normalization also follow by the Green function, Hopf and derivative jump. This uses only one augmented constant, independently of component count.

Let \(L=\log(1/k)\), \(b_k=(L+\log2-\gamma)/(2\pi)+i/4\), \(a_k=b_k+c_D\). On the fixed wall the expansion \(S_k=S_0+b_k\int+R_k\) gives \(\|R_k\|_{L^2\to H^1}\le Ck^2(1+L)\). This follows by differentiating the \(O(t^2(1+|\log t|))\) remainder in the small-argument Hankel expansion; the resulting kernels are uniformly integrable even on the diagonal. The inverse of \(S_0+b_k\int\) is bounded \(H^1\to L^2\) uniformly as \(k\downarrow0\). To see it, use the augmented inverse to write \(f=S_0\psi+c\) with \(\int\psi=0\); the desired density is \(\psi+(c/a_k)\mu\). A small operator perturbation proves the same uniform bound for \(S_k^{-1}\). The physical layer density with trace \(-e^{ikd\cdot x}\) consequently satisfies
\[
       U^s=S_k\varphi,\qquad
       \varphi=-a_k^{-1}\mu+\sigma_k,\qquad\|\sigma_k\|_{L^2(\partial D)}\le C k.       \tag{1}
\]
Indeed \(S_k\mu=a_k+R_k\mu\), and \(\|e^{ikd\cdot x}-1\|_{H^1(\partial D)}\le Ck\) uniformly in direction. The outgoing single layer satisfying the trace is the physical solution by exterior uniqueness.

**What worked.** Separating only the global logarithmic charge, rather than one unrelated leading constant per obstacle component, gives the coefficient \(1/a_k\) with the correct normalization. **Limit.** A bound of order \(1/L\) for the whole scattered density without its equilibrium coefficient would not by itself prove nonvanishing at moderately large distances.

## Experiment 2. Near, growing intermediate and far zones

On \(|x|\le 2k^{-1/2}\) outside \(D\), formula (1) gives uniformly
\[
                     a_k U(x)=H_D(x)+o(1).                              \tag{2}
\]
In detail the remainder \(a_k(e^{ikd\cdot x}-1)\) is \(O(L\sqrt{k})\), and \((S_k-S_0-b_k\int)\mu=O(k(1+L))\) since \(k|x-y|\le C\sqrt{k}\). The error \(a_k S_k\sigma_k\) is \(O(k(1+L)^2)\). For this last assertion the single-layer kernel has \(L^2(dS_y)\) norm \(O(1+L)\) uniformly on this entire growing region, including approaches to the wall. Near a wall point \(\log|x-y|\) has uniformly bounded squared integral on small arclength charts; away from the wall only \(\log^+|x-y|\le C(1+L)\) matters.

On every fixed compact exterior-plus-wall region (2) improves to \(C^1\) up to the wall. For example \(v_k=a_kU-H_D\) has zero boundary trace, tends uniformly to zero locally and satisfies \(\Delta v_k=-k^2(v_k+H_D)\). Local up-to-boundary \(W^{2,p}\) estimates for fixed \(p>2\), on smaller \(C^{1,1}\) charts, give uniformly vanishing first derivatives by Sobolev embedding. Interior estimates handle the other points. Thus \(\Re(a_k U)\) has strictly positive outward derivative throughout a fixed sufficiently thin exterior normal collar by the static Hopf margin, and is strictly positive there by its zero trace. Outside this collar \(H_D\) has a uniform positive lower bound, by compactness on bounded sets and its far growth. By (2), \(\Re(a_k U)>0\) everywhere out to radius \(2k^{-1/2}\).

For \(|x|\ge k^{-1/2}\), \(|x-y|\ge \tfrac12 k^{-1/2}\) on the fixed source wall for small \(k\). The outgoing kernel obeys
\[
 \sup_{|x|\ge k^{-1/2},y\in\partial D}
       |iH_0^{(1)}(k|x-y|)/4|\le L/(4\pi)+C .
\]
Use the exact \(-\log t/(2\pi)\) leading coefficient at \(t\downarrow0\), boundedness on \(t\ge1\) from continuity and the large-argument asymptotic, and \(t\ge\tfrac12\sqrt k\). Since \(\mu\) is positive of total mass one, (1) gives \(\sup|U^s|\le (L/(4\pi)+C)(|a_k|^{-1}+Ck)=1/2+o(1)\) there. The incident modulus is one. This excludes every point zero, including in the transition through \(k|x|\asymp1\) and beyond it.

The near argument may be taken from the right half-plane for \(a_kU\) with a fixed correction for \(\arg a_k\). On the far side use \(kd\cdot x+\arg(1+e^{-ikd\cdot x}U^s)\) with positive real part in the last argument. The two lifts differ by one constant multiple of \(2\pi\) on the connected overlap \(k^{-1/2}<|x|<2k^{-1/2}\); adjust that constant. This proves the global lift without any simple-connectivity assumption on \(E\).

**What worked.** At the scale \(k^{-1/2}\), both the near absolute error and a strict far relative margin are available. Positive static conormal converts the absolute approximation into nonvanishing all the way to the Dirichlet wall. **Limit.** \(U\) itself tends to zero on fixed planar compact sets; an unscaled positive constant lower bound on such a compact near the wall would be false.

## Experiment 3. Dimensions at least three and consequences for equality

For \(n\ge3\) the Newtonian single layer at zero frequency is invertible \(H^{-1/2}\to H^{1/2}\) on the whole boundary, by ellipticity, decay at infinity, continuity of the potential and its normal derivative jump. The small-frequency perturbation gives convergence of the physical total fields to the real capacitary exterior solution \(H_D\), here normalized by \(H_D\to1\) at infinity. For smooth walls one may also work with \(L^2\to H^1\) layer spaces giving bounded \(L^2\) norms of the densities. Alternatively use a fixed enclosing sphere: variational convergence on bounded exterior annuli follows from the zero-frequency outgoing Dirichlet-to-Neumann map, or the preceding static single layer. Interior estimates give convergence of both Cauchy traces on that fixed sphere and uniform boundedness there. On fixed closed wall charts \(U-H_D\to0\) in \(C^1\), by local Dirichlet regularity and bootstrap of the small zeroth-order term. Static positivity, the Hopf minimum and compact positivity away from the wall give \(\Re U>0\) inside each prescribed fixed enclosing ball for sufficiently small \(k\) uniformly in \(d\).

Outside a fixed distant sphere a layer bound independent of \(0<k\le1\) gives
\[
 |U^s(x)|\le C\bigl(|x|^{2-n}+|x|^{-(n-1)/2}\bigr).
\]
For \(k|x|\lesssim1\) the free kernel and its first source derivative are bounded at large distance by \(C|x|^{2-n}\); for \(k|x|\gtrsim1\) the outgoing bound is \(Ck^{(n-3)/2}|x|^{-(n-1)/2}\), also dominating the needed first derivative up to a fixed constant for \(k\le1\). Use the fixed-sphere representation with the uniformly bounded scattered Cauchy traces. Choose \(R\) so this is less than \(1/2\) on \(|x|\ge R\), and then \(k\) small enough for near positivity on \(|x|\le2R\). The same overlapping lift argument proves the claims in all these dimensions.

For any second admissible sound-soft realization \(K\), pointwise nonvanishing on the full \(E_D\) forces \(K\subset\bar D\) by the first exposed rival-wall patch. If \(K\ne D\), extend the actual \(U_K\) by zero inside \(K\) in \(D\). This belongs to \(H^1_0(D)\), since the outer true trace and inner soft traces vanish. Its positive-part or cutoff argument also applies at touching faces. Testing the Helmholtz equation in the gap gives Rayleigh quotient \(k^2\) for a nonzero real or imaginary part: both boundary terms vanish by Dirichlet trace. More directly its restriction to each open gap component has zero trace in \(H_0^1\) by continuous zero-boundary truncation, so the same identity follows there. This is impossible for \(k^2<\lambda_1(D)\). Thus every fixed true soft body has a direction-uniform low-frequency threshold for exact identification against all soft competitors.

For arbitrary componentwise mixed competitors the global lifted-phase current criterion gives \(K\subset\bar D\) for the same single column. On a nonanalytic \(C^2\) point of a true soft component, the nonzero true conormal supplies the further obstruction: if the rival were free there, its analytic field with a nonzero scalar normal derivative would put the true wall locally in a regular analytic level set and hence make the wall analytic. At a nested contact the normals have the same orientation, and a proposed hard component is impossible because the true conormal there is nonzero. Same-sided soft contact propagates equality on the entire connected component. Thus one nonanalytic \(C^2\) point on each true component ensures low-frequency uniqueness against arbitrary mixed rivals in every dimension \(n\ge2\), with the threshold uniform over incidence. For a wholly analytic true wall this last mixed-rival argument supplies nesting but still allows the possibility of a strictly buried hard component. [Phase current criterion](current-cuts-and-phase-lifts.md) · [Same-side soft contact](cusp.md)

**What worked.** Static positivity supplies literal absence of every complex exterior zero and a global argument. A small first eigenvalue comparison then treats all-soft interior holes without any bound on the original competitor's size or regularity beyond the problem hypotheses. **Limit.** The pure Dirichlet Rayleigh comparison does not apply to arbitrary mixed holes. The one-marker-per-component argument provides a separate sufficient condition in that setting.

An independent reviewer verified the augmented planar layer normalization for disconnected solids, the fixed wall \(C^1\) upgrade and the intermediate and far estimates. The pointwise zero-free interval is the seed for [discreteness of exterior nodal-wall frequencies](fixed-obstacle-discrete-wall-frequencies.md).
