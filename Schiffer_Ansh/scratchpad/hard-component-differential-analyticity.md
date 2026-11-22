# Which individual planar hard walls can be invisible to first order?

Fix one traveling plane wave at a prescribed \(k>0,d\in S^1\). Write \(f=U|_\Gamma\) on a true hard wall, \(l\) for arclength, \([a,b]=\Im(\bar a b)\), \(W=[f,f_l]\), and \(j=k^2 W-[f_l,f_{ll}]\). A smooth closed wall is called active here if a nonzero real normal velocity supported on it has zero far-field derivative. By the [componentwise kernel formula](hard-planar-one-wave-shape-differential.md), this is precisely \(W\ne0\) everywhere and \(j\equiv0\). The unique velocity up to scale is \(1/W\).

## Experiment 1. Analyticity of any active component

**Theorem.** An active \(C^\infty\) Jordan component of a planar scatterer is real analytic. Other disjoint components may be soft or hard. In particular, one nonanalytic point per hard component gives trivial kernel at every traveling wave simultaneously, even if there are arbitrarily many components. For smooth all-hard configurations the existing [kernel-to-local-injectivity argument](hard-planar-shape-kernel.md) gives pairwise identification of sufficiently close \(C^{3,\alpha}\) graph configurations at each prescribed wave.

In a one-sided physical collar let \(s=\arg U\), \(r=|U|\), and choose the conservative-current stream \(t\) from
\[
 \nabla t=r^2 J\nabla s,\qquad t|_\Gamma=0,
\]
where \(J\) is counterclockwise quarter-turn. Nonzero \(W\) gives \(r>0,\ \nabla s\ne0\), so \((s,t)\) is a smooth local coordinate system. No global phase lift is needed. Write its physical inverse in complex notation as \(z(s,t)\). Orthogonality and scale give \(z_t=i r^{-2}z_s\). Put \(z_s=e^{H+i\alpha}\) and define
\[
 L_r u=\partial_s(r^{-2}u_s)+\partial_t(r^2 u_t).
\]
The metric has diagonal entries \(e^{2H},e^{2H}r^{-4}\). The real part of the Helmholtz equation and the compatibility of the two physical derivatives of \(z\) give
\[
 L_r r+(k^2e^{2H}-1)/r=0,\qquad
 H_t=-r^{-2}\alpha_s,\quad \alpha_t=r^{-2}H_s-2r^{-3}r_s.
\]
Thus \(L_r H-2\partial_s(r^{-3}r_s)=0\). Substitute
\[
 H=\tfrac12\log\big((1-rL_r r)/k^2\big).
\]
The argument stays positive on the physical solution. This gives an analytic fourth-order scalar equation on the flat half-chart for \(r\). Its linearization has principal polynomial
\[
 -\frac{r}{2(1-rL_r r)}
       \big(r^{-2}\xi_s^2+r^2\xi_t^2\big)^2.
\]

The hard condition gives \(r_t=0\). In the \(s\)-orientation \(D_l=e^{-H}\partial_s\), so on \(t=0\),
\[
 [f,f_s]=r^2,\qquad [f_s,f_{ss}]=2r_s^2-rr_{ss}+r^2.
\]
The derivative of the arclength scale in the second determinant multiplies \([f_s,f_s]=0\). Consequently \(j=0\) is precisely \(k^2 e^{2H}r^2=2r_s^2-rr_{ss}+r^2\). Substituting the amplitude equation on \(t=0\) leaves \(r_{tt}=0\). The two flat boundary operators on \(r\) thus have orders one and two. For nonzero tangential Fourier variable \(\xi\) the decaying modes in \(t>0\) are \((A+Bt)e^{-\lambda t}\), \(\lambda=|\xi|r^{-2}\). First and second normal derivatives zero give \(B=\lambda A\), then \(A=0\). Reversing the half-space gives the same complementing condition. Proper ellipticity and analytic boundary regularity give analyticity of \(r\) up to \(t=0\). The displayed formulas recover analytic \(H,\alpha,z\), proving real analyticity of the true wall. The assumption of an initially smooth solution fulfills the input regularity of the nonlinear theorem. [Morrey, *Multiple Integrals in the Calculus of Variations*, §6.7, Theorem 6.7.6′](https://www.math.sci.hokudai.ac.jp/~jimbo/morrey.pdf)

**What worked.** The pressure phase fixes the tangential coordinate, the current fixes the normal coordinate, and the invisible-wall equation supplies the missing scalar boundary condition. The result is local on each active physical component. The calculation and elliptic complementing condition were checked independently by the hard-audit worktree. **Limit.** The proof uses a smooth wall. Starting only with \(C^2\), an initial regularity improvement for the coupled problem would be needed to apply this proof directly. A real-analytic wall with \(k\,\mathrm{length}(\Gamma)=2\pi m\) allows local collar Cauchy data \(f=e^{ikl},\ \partial_\nu U=0\), which satisfy the entire active-wall ODE. This illustrates the remaining role of global scattering.

## Experiment 2. The next normal derivative

Differentiate the amplitude equation in \(t\) using \(r_t=r_{tt}=0\) identically on the wall. It gives
\[
   r_{ttt}=-2k^2 e^{2H} H_t/r^3
           =2k^2e^{2H}\alpha_s/r^5 .
\]
Over a full circuit, \(\int r^5e^{-2H}r_{ttt}\,ds=\pm4\pi k^2\), since \(\alpha\) is the angle of the physical tangent. In particular \(r_t(s_0,t)\) has an isolated double zero at some \(s_0\). In the continued field's collar every nearby whole hard graph must be a constant-\(t\) leaf, since its normal current vanishes. The stream has zero period around this collar by the hard condition. Every such leaf meets the fixed short transverse line at \(s_0\), ruling out any second nearby hard wall of this fixed field there. The analytic extension across the original wall from Experiment 1 supplies the argument on both sides.

**What worked.** Curvature gives the first nonzero transverse coefficient somewhere even if the first-order shape derivative vanishes. **Limit.** Fixed-reference isolation is already known in a stronger topology for arbitrary planar mixed obstacles. This calculation identifies a mechanism inside the exceptional component, while two matching geometries with varying common column would require control of its varying quadratic coefficient. [Planar mixed Hausdorff isolation](planar-mixed-hausdorff-isolation.md)

## Experiment 3. A low-frequency test for every component separately

For a fixed finite all-hard \(C^2\) array, \(j\) is nonidentically zero on **every** component at all sufficiently small \(k>0\), uniformly over the incidence direction. For each fixed direction the same assertion holds at every positive frequency outside a locally finite set. At every frequency outside the locally finite set for any fixed test direction, all except finitely many directions have nonidentically zero \(j\) on every component.

Let \(g_d\) be the static real exterior potential with uniform far gradient \(d\) and zero Neumann trace. The complex potential differential of \(g_d\) extends across the boundary of the compactified exterior to the Schottky double of genus \(N-1\) for \(N\) components. It has double poles at the two infinities, so it has \(2N\) zeros with multiplicities. Each boundary restriction is nonconstant by the harmonic Cauchy principle, so has at least two distinct zeros of its tangential derivative. They exhaust the divisor and are all simple in the conformal wall parameter. A \(C^2\) Jordan wall gives regular \(C^{1,\alpha}\) boundary coordinates, \(0<\alpha<1\). [Static double calculation](hard-low-k-convex-cut-cycles.md)

The small-frequency expansion is \(U=1+ikg_d+o(k)\). For example represent the scatterer by a Helmholtz single layer and use the invertible static exterior Neumann normal-jump operator on the union of its boundaries. Its perturbation is \(O(k^2|\log k|)\) in operator norm and the incident load has an \(O(k^2)\) first-order Taylor remainder. The order-\(k\) density has zero total integral by static flux. The spatially constant logarithmic term of the layer therefore costs \(O(k^2|\log k|)\). In a local conformal boundary coordinate the reflected Neumann problem has the scalar coefficient \(k^2|\Phi'|^2\), which is Hölder up to the boundary after even reflection. Local Schauder estimates upgrade the expansion to two tangential derivatives there. All remainders are uniform over a compact set of directions.

Thus the wall phase divided by \(k\) converges in conformal \(C^2\) to \(g_d\), and has nondegenerate stationary points at small \(k\). At such a point \(\tau=0\) rotate \(f=A+iB\) so \(B=B'=0,\ A\ne0,\ B''\ne0\). In conformal coordinate \(\tau\) with physical scale \(\ell>0\), the stress times \(\ell^3\) is \(k^2\ell^2[f,f']-[f',f'']\). If it vanished identically, evaluation at zero would give \(A'=0\). Divide
\[
 A'(B''+k^2\ell^2 B)-B'(A''+k^2\ell^2 A)=0
\]
by \(\tau\) and let \(\tau\to0\). The surviving nonzero multiple of \(k^2\ell(0)^2A(0)B''(0)\) gives a contradiction. Uniformity over directions follows by compactness, since each limiting \(g_d\) has a simple extremum on each of finitely many components. Fix a low frequency and a witness point per component. The stress there is real analytic in positive \(k\) by analytic dependence of the exterior resolvent and reflected local regularity. The exceptional frequencies lie in a finite union of locally discrete zero sets. The same reasoning using analyticity in \(d\) proves the stated finite directional exclusion on each nonexceptional frequency.

**What worked.** Static critical-point multiplicity detects every component individually, including shielded ones. **Limit.** Analytic dependence supplies discrete possible exceptions. A locally finite set can contain the preassigned frequency, so the general all-frequency result for several arbitrarily placed analytic components remains stronger than this test.

## Experiment 4. Separated hard templates on any prescribed frequency band

Take finitely many fixed \(C^2\) hard pieces, independently translated or rotated. For every prescribed finite upper bound \(K\) sufficiently separated placements have injective real shape derivative at **all** \(0<k\le K\) and all incident directions.

On \([\epsilon,K]\) the isolated transverse flux from each template is strictly positive, continuously and uniformly over directions and rigid orientations. Between disjoint bounded template neighborhoods, the outgoing Helmholtz propagation operator from the boundary Cauchy data of an isolated scattered field to a distant collar and its fixed finite physical jets is \(O(L^{-1/2})\), uniformly on this band at mutual separation \(L\). The isolated scattering maps are bounded there by exterior uniqueness on the compact band. The finite coupled system for the individual incident/scattered fields thus converges by a Neumann series to independent scatterers as \(L\to\infty\). After the unitary center phase is removed, the total fields on each fixed collar converge to those isolated fields. Reflection in its conformal coordinates as in Experiment 3 gives convergence of the two tangential trace derivatives. Each component therefore retains its own positive transverse flux, excluding \(j\equiv0\) there.

For \(k\) near zero use the single layer at all components. Every diagonal Neumann normal-jump map has a uniformly bounded inverse by static invertibility. Far off-diagonal gradient kernels satisfy \(C(L^{-1}+\sqrt{k/L})\) for all \(0<k\le\epsilon\), independently of \(kL\), from the small- and large-argument bounds for \(k H_1^{(1)}(k|x-y|)\). Thus the coupled density is \(O(k)\) in \(L^2\) for sufficiently large \(L\), uniformly in placements and directions. The local logarithmic kernel has uniformly \(O(1+|\log k|)\) trace norm from \(L^2\) to \(L^\infty\). The same bound holds between sites of separation at least one since \(H_0^{(1)}\) is bounded beyond argument one. Each wall trace is within \(O(k(1+|\log k|))\) of its center's unit incident phase. It therefore has a lift to a single real-valued phase around each full circle, incompatible with nowhere-zero \(W\).

**What worked.** Compact-band decoupling gives a strictly positive margin, and the low-frequency winding estimate is uniform when \(kL\) crosses one. **Limit.** A sum of positive radiation intensities for arbitrary distances is not available. The derivative of the effective incident field from the other components carries an interaction term of indefinite sign.
