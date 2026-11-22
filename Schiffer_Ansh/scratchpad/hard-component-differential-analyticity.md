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

## Experiment 5. A quadratic obstruction that survives all accelerations

There is a short arclength derivation of the observable behind Experiment 2. Orient the tangent \(\tau\), take \(n=J\tau\), and define signed curvature by \(\tau_l=\kappa n\). Put \(x(l,y)=\gamma(l)+y n(l)\), \(P(U)=\det(\nabla\Re U,\nabla\Im U)\), and use subscripts for coordinate derivatives. Then
\[
 P=(1-\kappa y)^{-1}[U_l,U_y],\qquad P_y|_0=j.
\]
Since \(U_y=U_{ly}=0\) on \(y=0\), the Helmholtz equation there and its first normal derivative give
\[
 U_{yy}=-f_{ll}-k^2 f,\qquad U_{yyy}=\kappa U_{yy}-2\kappa f_{ll}-\kappa_l f_l.
\]
It follows that \(P_{yy}=5\kappa j-2k^2\kappa W\). In particular at an active wall,
\[
                  P=\nabla P=0,\qquad P_{nn}=-2k^2\kappa W.                 \tag{1}
\]
Define \(L_p(V)=\det(\nabla\Re V,\nabla\Im U)+\det(\nabla\Re U,\nabla\Im V)\) at a wall point. For *every* real shape speed and its Eulerian physical derivative \(V\), differentiating the wall identity \(P(U_a)(p_a)=0\) gives \(L_p(V)=0\) at each point of every active component. These evaluations are defined for exact smooth outgoing variations continued up to the known physical wall; no stability in a far-field norm is used.

For any twice differentiable shape motion with a nonzero invisible velocity \(h\,n\), the Eulerian first derivative vanishes by radiation uniqueness. Write \(V_2\) for the Eulerian second derivative. Differentiating again gives on that component
\[
                  L_p(V_2)=2k^2\kappa(p)W(p)h(p)^2.                        \tag{2}
\]
The terms containing the acceleration vanish by \(\nabla P=0\). The normal-graph computation uses ordinary one-sided physical jets: equivalently differentiate in material coordinates and apply the chain rule to the pulled-back gradient. Choose one point of nonzero curvature on each active component. Then the quadratic response in the quotient by the full first-order range has independent readouts on these components, each a known nonzero constant times the square of that component's kernel coefficient. Every regular one-parameter shape motion with invisible velocity and two derivatives has a nonzero quadratic far-field signal, whatever its acceleration.

Here is a further test for an analytic one-parameter family with graph heights \(a h+a^2 b/2+\cdots\). A repeated exact column at distinct parameters accumulating to zero implies, after a real-analytic reparametrization, an even vector-valued column. Indeed choose a real scalar far evaluation nonzero on \(V_2\) and use the scalar analytic Morse lemma. On its two branches, zeros of the difference of each evaluation along an accumulating sequence force equality throughout. In the original parameter it follows in particular that \(V_3=qV_2\) for one real constant \(q\). Taking the third derivative of \(P(U_a)(p_a)=0\), using (1) and (2), yields the necessary pointwise identity
\[
 q=\frac{3h\,\partial_n L_p(V_2)+h^3P_{nnn}+3hbP_{nn}}{h^2P_{nn}},
                       \qquad \kappa(p) h(p)\ne0.                         \tag{3}
\]
Here \(\partial_n L_p\) differentiates the full base-field/variation expression through the physical side. Failure of the right side to take the same real value at two eligible points of any components excludes a local fold for this given analytic family. The test uses a second-order outgoing problem and boundary jets of the original plane-wave field.

**What worked.** (2) gives exact second-order identification of the magnitudes of all first-order invisible motions, independently of their signs and of path acceleration. (3) supplies a genuine obstruction to a fold in a specified family. **Limit.** The usual one-wave momentum does not see the first candidate odd coefficient on an active wall. Since \(Wh\) is constant and \(\int_\Gamma (e\cdot n)(e\cdot\tau)\kappa\,dl=0\) (integrate the angular derivative of \((e\cdot\tau)^2/2\)), its first-order signed contribution integrates to zero for every constant transverse probe. Even branches exist for *local* Helmholtz collars: take radial order \(m\ne0\), \(x_0=k r_0=|m|\), choose a real Bessel pair with \(Y'_m(x_0)\ne0\) (or change basis), and let \(C(x)=J'_m(x)/Y'_m(x)\). Its derivative is a nonzero smooth factor times \(1-m^2/x^2\), hence \(C\) has a nondegenerate extremum at \(x_0\). The collar wave \((J_m(kr)-C(x)Y_m(kr))e^{im\theta}\) has zero conormal on both nearby circles paired by this fold. Its incident part is a cylindrical mode. It does not realize the prescribed traveling plane wave.

## Experiment 6. Independent centers and radii of hard disks

**Theorem.** A hard circle cannot carry an invisible combination of infinitesimal translation and radius change at any prescribed traveling wave, irrespective of all surrounding wall geometries and labels. Thus the full, independently variable centers and radii of a finite array of disjoint disks with componentwise prescribed labels have injective real differential. The map is locally injective in these finite-dimensional parameters, up to the discrete permutation of identical labels. No separation scale beyond disjointness is required.

Write \(h=A+B\cos\theta\) after rotating the circle parameter. An active speed must have \(|A|>|B|\). Its two real pressure phases are independent periodic solutions of \((h f')'+\lambda h f=0\), \(\lambda=(kR)^2\). For \(B\ne0\) the Fourier coefficients obey
\[
 A(\lambda-n^2)c_n+
 \tfrac B2(\lambda-n(n-1))c_{n-1}
 +\tfrac B2(\lambda-n(n+1))c_{n+1}=0.
\]
If \(\lambda\ne m(m+1)\) for every nonnegative integer \(m\), this symmetric tridiagonal recurrence has at most one linearly independent rapidly decreasing solution on the full integer line. The discrete Wronskian of two solutions is constant, vanishes at positive infinity by rapid decay even after multiplication by the quadratic edge coefficient, and then vanishes everywhere. No edge coefficient is zero. If \(\lambda=m(m+1)\), two edges are cut. On each exterior tail the absolute row sum divided by its diagonal is \(|B/A|<1\), since both off-diagonal factors have the same weak sign and their sum before multiplication is \(2(\lambda-n^2)\). The maximum principle at a coefficient of largest modulus makes both decaying tails zero. The middle finite tridiagonal system is irreducible and has nullity at most one by forward recurrence. Both cases contradict the two independent real solutions.

For \(B=0\), a periodic solution requires \(kR\) integral and its trace contains only the angular degrees \(\pm kR\). Solve the ordinary Bessel radial Cauchy problem in those degrees at \(R\) with derivative zero. This finite sum gives a Helmholtz solution everywhere on the punctured plane. By Cauchy uniqueness and exterior continuation it is the physical total field outside the array, but every term is \(O(r^{-1/2})\) at real infinity, incompatible with its prescribed traveling plane. Soft components have no nontrivial invisible speed by their ordinary Cauchy argument.

**What worked.** Fourier simplicity eliminates every displaced scaling, and the far-plane asymptotic handles the remaining centered scalings. This removes any first-order fold in the separately variable disk family. **Limit.** A general circle deformation can carry higher Fourier degrees, which give a different boundary recurrence.

The same proof rules out every independent *centered* infinitesimal affine strain of a disk, which has speed \(A+B\cos(2\theta-\phi)\). Separate the Fourier indices by parity and replace \(n(n\pm1)\) by \(n(n\pm2)\). Cut-edge strict diagonal dominance on the two tails and irreducibility of the remaining segment apply exactly as before on the affected lattice. A second unaffected parity lattice cannot supply another independent solution at the same parameter: the monodromy over the coefficient period \(\pi\) has determinant one and therefore cannot have simultaneously \(+1\) and \(-1\) as eigenvalues. This argument establishes the centered strains and, separately, the translations combined with isotropic scaling above.

On a noncircular ellipse \(\gamma=(a\cos\theta,b\sin\theta)\) put \(\ell^2=a^2\sin^2\theta+b^2\cos^2\theta\). The normal speed for a centered homothety is \(ab/\ell\); the confocal family changing the squared semiaxes at equal rate has \(h=\ell/(2ab)\). In the latter case the active equation becomes \(f''+k^2\ell^2 f=0\). In the former \(g=f'/\ell^2\) solves \(g''+k^2\ell^2g=0\), with \(f=-g'/k^2\). This nonconstant Mathieu equation has at most one linearly independent periodic solution: the constant-off-diagonal symmetric Fourier recurrence is simple on each parity lattice by its decaying Wronskian, and half-period monodromy of determinant one forbids both parities at once. Thus each one-parameter motion is always detected, even in the presence of unrelated nearby components.

## Experiment 7. Independent translations and radii of hard spheres in every dimension

**Theorem.** Let \(n\ge3\), and let one hard component be an ordinary sphere of radius \(R\) and center \(c\). For any \(k>0\) and traveling wave direction, an invisible real deformation of an arbitrary surrounding mixed configuration cannot have a nonzero normal speed \(h=A+B\,\omega\cdot e\) on that sphere, where \(x=c+R\omega\) and \(e\) is any unit vector. Consequently all independent centers and radii in a finite disjoint \(n\)-ball array, with arbitrary fixed component labels, have injective differential and are locally identifiable from one prescribed wave.

Scale the boundary to the unit sphere and put \(\lambda=(kR)^2\). Rellich uniqueness and the hard shape derivative imply
\[
          \mathrm{div}_{S^{n-1}}(h\nabla_{S^{n-1}} f)+\lambda h f=0.
\]
Use polar angle \(\theta\) from \(e\), and \(S^{n-2}\) transverse harmonics at fixed \(\theta\). This equation commutes with their orthogonal projectors. For one projected mode of degree \(m\), integrate against its conjugate separately over each region where \(h\) has a fixed sign. The internal latitude boundary term vanishes because \(h=0\) there. In each nonempty such region the result, for its smooth coefficient \(u(\theta)\), is
\[
 \int |h|\sin^{n-2}\theta\,
 \left[|u'|^2+
 \big\{m(m+n-3)/\sin^2\theta-\lambda\big\}|u|^2\right]\,d\theta=0 .
\]
A polar endpoint is an ordinary smooth pole of the sphere; it contributes no boundary flux. Equivalently one can integrate directly over the spherical cap. Hence every degree with \(m(m+n-3)>\lambda\) vanishes on all open nonzero-sign regions, and continuity covers the zero latitudes.

Choose Cartesian coordinates \(y=x-c\) with last axis \(e\). The physical operator
\[
 C=-\!\!\sum_{1\le i<j\le n-1}(y_i\partial_j-y_j\partial_i)^2
\]
commutes with Helmholtz and with \(\partial_{|y|}\), and on transverse spherical harmonics equals \(m(m+n-3)\). Let \(p\) be the product of \(t-m(m+n-3)\) over the finitely many allowed degrees. The field \(p(C)U\) has zero Cauchy data on the sphere. It vanishes throughout the original connected physical exterior. Every such finite polynomial of fixed-center rotation generators applied to an outgoing field is still outgoing and \(O(|y|^{-(n-1)/2})\) there, by rotation of the compact-source representation or differentiated far expansions about \(c\). If \(d_\perp\ne0\), the highest homogeneous term of \(p(C)e^{ikd\cdot x}/e^{ikd\cdot x}\) is a nonzero constant multiple of
\[
    \big(|y_\perp|^2|d_\perp|^2-(y_\perp\cdot d_\perp)^2\big)^{\deg p}.
\]
It grows on some ray since the transverse dimension is at least two. This contradicts \(p(C)U=0\).

If \(d\parallel e\), take instead the real interpolation polynomial \(\Pi\) equal to one at degree zero and zero at the other allowed eigenvalues. The field \(V=\Pi(C)U\) is a single incident traveling plane plus outgoing, and its wall trace is the zonal projection \(u_0(\theta)\) with zero radial derivative. Near at least one pole \(h\ne0\). In terms of angle from that pole the regular zonal equation is
\[
 (h\sin^{n-2}\theta\,u_0')'
            =-\lambda h\sin^{n-2}\theta\,u_0 .
\]
Regularity gives zero integration constant at the pole, and integration twice gives uniqueness from the single complex value \(u_0(0)\): the difference with zero initial value has sup at most \(C\theta^2\) times its own sup. Real coefficients thus give a real linear combination of the two phases with zero trace and normal derivative on that cap. Unique continuation would force it to vanish globally, which a single traveling plane plus a decaying outgoing field forbids. This also covers a hypothetical vanishing degree-zero trace.

**What worked.** The weight can change sign or touch zero. Transverse harmonic truncation uses only its invariance under rotations about the velocity axis and the vanishing of weighted flux at a zero latitude. A differential rotation operator carries the boundary consequence to infinity without any symmetry of the surrounding obstacles or any overlap assumption on their rotated exteriors. **Limit.** This is a derivative and local finite-parameter statement. It does not compare arbitrary distant full-dimensional arrays at one frequency.
