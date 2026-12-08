# A signed far-field reading distinguishes openings at a cavity resonance

Let \(\Gamma=\partial O\) be a compact real-analytic Jordan curve in the plane. Fix \(k>0\), a unit incident traveling plane \(e^{ikd\cdot x}\), and any nonempty open receiver arc \(J\). Write \(F_0\) for the filled obstacle's complex far field and \(q=\partial_\nu U_0\) for its total exterior conormal, using the normal out of \(O\). The real Dirichlet eigenspace of \(O\) at \(k^2\) has dimension \(m\), possibly zero. Select two distinct points \(p_1,p_2\) on \(\Gamma\). Let \(F_i\) denote the physical far field when an open arclength interval of half-width \(\epsilon_i\) centered at \(p_i\) is removed from the otherwise sound-soft screen \(\Gamma\).

Except for finitely many choices of centers, there are constants \(c,C>0\) such that for all sufficiently small positive widths,
\[
 c(\epsilon_1^{\,2m+2}+\epsilon_2^{\,2m+2})
 \ \le\ \|F_1-F_2\|_{L^2(J)}
 \ \le\ C(\epsilon_1^{\,2m+2}+\epsilon_2^{\,2m+2}).                     \tag{1}
\]
No relative-width bound is needed. At the first disk dipole resonance this is sixth order. A **single fixed real linear reading** of the complex pattern on \(J\) gives the lower bound. Relative to \(F_0\), its sign identifies which of the two sites was opened. The reading and the constants may depend on the closed cavity, sites, plane and receiver arc. Neither the reading nor (1) requires any additional physical illumination.

Even at exceptional sites a finite-power lower bound holds. In the more general construction below either candidate can have finitely many shrinking gates at arbitrary fixed distinct sites, with the two sets of sites disjoint. The cavity can be arbitrarily large. For all these statements the far-field contrast persists for sufficiently thin smooth sound-soft solids approximating the two screens. The required thickness is chosen after the widths.

## The term of the prescribed plane that the cavity modes cannot match

Let \(E\) be the real span on \(\Gamma\) of the outward conormals of its Dirichlet modes at \(k^2\). The conormals are analytic and independent on every boundary interval by boundary Cauchy uniqueness. Moreover \(q\notin E_\mathbb C\) even locally. Otherwise analytic continuation on the connected curve gives a complex interior Dirichlet mode with the exterior total conormal on the whole curve. Gluing to the exterior gives an entire Helmholtz solution with that incident plane and outgoing correction. The entire outgoing correction vanishes, whereas the plane cannot vanish on the curve. This last step fixes the actual incident normalization.

At a site \(p\), choose a basis \(e_a\) of \(E\) with distinct leading tangential orders \(\nu_a\), normalized to leading coefficient one in signed arclength \(s\). Cancel the coefficients of \(q\) at these orders successively using this basis. The residual has the form \(r_p(s)=c_p s^{l_p}+O(s^{l_p+1})\), \(c_p\ne0\), with \(l_p\notin\{\nu_a\}\). This elimination is finite, and the residual has finite order by analyticity. Outside a finite set, \(\nu_a=0,\ldots,m-1\) and \(l_p=m\). Indeed both the basis Wronskian and the Wronskian with \(q\) appended are nonidentically zero analytic functions of periodic arclength. Nonvanishing somewhere follows by choosing a basis with distinct vanishing orders and taking the leading Vandermonde term. For \(m=0\) use the vanishing order of \(q\).

## The work done by the two conormals at the openings

Let \(I\) denote one owner's set of open intervals and \(e=\max_{p\in I_{\rm sites}}\epsilon_p\). Let \(V\) be the closure of smooth traces compactly supported in \(I\) in \(H^{1/2}(\Gamma)\), subject to the \(m\) compatibility conditions \(\int_\Gamma e_a g=0\). The same space results by imposing the conditions after taking the closure, using a finite-dimensional correction by smooth traces. The total trace \(g\), zero elsewhere, belongs to \(V\). For convenience let sesquilinear scalar products be linear in the first slot. The reduced interior Poisson map at \(k^2\) and the outgoing exterior Poisson map give the transmission equation
\[
     a(g,v)+(Bg,v)=(q,v),\qquad v\in V,\qquad
     a(g,v)=2(|D_s|g,v).
\]
Here \(D_s\) is the arclength Fourier derivative and \(B\) is bounded on \(L^2(\Gamma)\), independently of the windows. The exceptional interior modes add only their conormals to the full equation, eliminated by the constraints on \(v\). The two principal Dirichlet-to-Neumann symbols have opposite signs in the common normal. This is the same calibrated transmission equation used for a single opening. [Aperture equation](../../Schiffer_Ansh/scratchpad/soft-single-aperture-resonant-jets.md) · [Helmholtz Dirichlet-to-Neumann principal symbol](https://doi.org/10.4171/jst/399)

The fractional-energy integral between each interval and a neighboring interval of equal size outside the windows gives \(\|v\|_2^2\le C e\,a(v,v)\). The fixed sites are separated. Let
\[
       W(I)=\sup_{0\ne v\in V}\frac{|(q,v)|^2}{a(v,v)} .
\]
In the \(a\) inner product the perturbation \(B\) has norm \(O(e)\). A Neumann series thus gives
\[
   \Re(g,q)=(1+O(e)) W(I),\qquad
   \|g\|_2\le C\sqrt{eW(I)}\le C e^{3/2}.                               \tag{2}
\]
The last inequality uses \(\|q\|_{L^2(I)}=O(\sqrt e)\). At a single ordinary site, cancellation to order \(m\) improves the two upper estimates to \(W(I)\le C\epsilon^{2m+2}\) and \(\|g\|_2\le C\epsilon^{m+3/2}\).

At **each** site included in \(I\) there is the lower bound \(W(I)\ge c\epsilon_p^{2l_p+2}\). To see this, restrict the dual-energy test to its one interval. In \(y=s/\epsilon_p\), choose a smooth nonnegative bump \(\chi\) supported in \((-1,1)\), positive on a subinterval. In \(L^2(\chi\,dy)\) subtract from \(y^{l_p}\) its projection on the functions \(e_a(\epsilon_p y)/\epsilon_p^{\nu_a}\). Call the residual \(b_\epsilon\). The Gram matrices converge to those of the independent monomials \(y^{\nu_a}\), and the residual tends smoothly to a nonzero polynomial since \(l_p\) is distinct. The rescaled test \(\chi b_\epsilon\) satisfies the original constraints exactly, has bounded half-order energy by one-dimensional scaling, and its pairing with \(q\) has modulus at least \(c\epsilon_p^{l_p+1}\) by the leading residual coefficient. This proves the bound, also in the presence of the owner's other gates.

## One receiver reading prevents cancellation between the two candidates

For each \(h\in L^2(J)\), integrating the exterior outgoing far-field kernel against \(h\) gives a smooth boundary function \(b_h\) such that the synthesized reading of \(F_i-F_0\) is \(\int_\Gamma b_h g_i\). This convention absorbs the fixed nonzero far-field normalization and any conjugation into the weight. At finitely many distinct sites the finite tangential jets of \(b_h\) can be prescribed independently, to any fixed order.

Here is an argument for the jet assertion. The far kernel is the far pattern of the exterior Dirichlet Green Poisson kernel \(\partial_{\nu_y}G^+(x,y)\), up to a fixed sign. A jet functional annihilating all the readings therefore gives, on applying it in \(y\) to this kernel, an outgoing solution whose far field is zero on \(J\). Analyticity and Rellich make it zero throughout the exterior. To test the purported functional against arbitrary boundary jets, choose a trigonometric polynomial in arclength with those jets, using ordinary finite Hermite interpolation on the circle. On the analytic wall solve the local analytic Cauchy problem with zero value and this polynomial as conormal. Uniqueness patches the local solutions in a collar. Cut it off to zero before leaving the collar. The resulting exterior Dirichlet solution is outgoing with smooth compact forcing supported away from the wall. Its conormal is the specified polynomial and is represented by integrating the Green Poisson kernel against that forcing, using symmetry of the outgoing Green kernel. The functional must annihilate the polynomial as well. This proves surjectivity on the finite-dimensional jet space.

Take \(L=\max_p l_p\) over both sets of sites, and prescribe \(b_h\) to match the jets of \(\overline q\) at *all* first-owner sites and of \(-\overline q\) at *all* second-owner sites through order \(N=2L+1\). For an owner with maximum width \(e_i\), the Taylor mismatch integrates against \(g_i\) to \(O(e_i^{N+3})\) by (2) and Cauchy–Schwarz. Its \(W(I_i)\) is at least \(c e_i^{2L+2}\) by testing at its widest interval. Consequently the real part of this single reading of \(F_1-F_2\) is bounded below by
\[
       c\,[W(I_1)+W(I_2)]\ \ge\
       c'\left[\max_{p\in I_{1,\rm sites}}\epsilon_p^{\,2l_p+2}
              +\max_{p\in I_{2,\rm sites}}\epsilon_p^{\,2l_p+2}\right].
\]
The individual readings relative to \(F_0\) have opposite strict signs. At a single ordinary site the receiver kernel for each observation direction can itself be matched through order \(m-1\) by a combination of \(E\), with uniformly bounded coefficients over the observation circle. Compatibility removes these terms. Its integral against \(g_i\) is \(O(\epsilon_i^{m+1/2}\|g_i\|_2)=O(\epsilon_i^{2m+2})\) uniformly, including \(m=0\) with no subtraction. Together with the lower estimate this proves (1).

For each fixed pair of gate sets with positive widths, thicken the remaining arcs to smooth solids with connected exterior. Their fields converge to the two screen fields as thickness goes to zero by Dirichlet-space convergence, connected-exterior uniqueness and the exact outer-circle variational problem. Hence sufficiently thin solids retain both signs and, by choosing the errors smaller than a fixed fraction of the lower bound in (1), the same two-sided comparison. With one gate each these solids can be connected C-shapes. The argument also gives two disjoint neighborhoods of the two fixed screens in a fixed-guard Dirichlet-space topology distinguished by the same reading. Widths tending to zero require correspondingly chosen neighborhoods; this proof supplies no universal thickness rate or assertion about all geometries approaching a closed cavity. [Variational screen approximation](337-pocket.md#no-absolute-angular-threshold-even-for-well-conditioned-physical-quadratures)

## Locating one unknown opening on the wall

At a single ordinary site \(p\), let \(\rho_p(f)\) be the coefficient of \(s^m\) left after removing the first \(m\) jets of \(f\) using the cavity conormal space \(E\). Write \(K(\theta,y)\) for the filled obstacle's boundary-to-far kernel in the physical normalization above, and put
\[
        T(p)(\theta)=\rho_p\big(K(\theta,\cdot)\big),\qquad \theta\in J .
\]
The pattern for a gate centered at \(p\) obeys
\[
     F_p-F_0 = W(I)\,\frac{T(p)}{\overline{\rho_p(q)}}+
                        O_{L^2(J)}\big(\epsilon W(I)\big).               \tag{3}
\]
Indeed for any uniformly smooth wall test \(b\), compatibility gives
\(\int b g=\rho_p(b)\int s^m g+O(\epsilon^{2m+3})\). Taking \(b=\overline q\) and using the complex Neumann-series estimate \((g,q)=W(I)+O(\epsilon W(I))\) fixes this moment. Now use \(b=K(\theta,\cdot)\). The constants are uniform on compact sets of ordinary sites: the inverse matrices for the first \(m\) jets are bounded there, \(|\rho_p(q)|\) has a positive lower bound, and the rescaled Gram estimates and Taylor bounds used above are uniform.

In complex projective \(L^2(J)\), the curve \(p\mapsto[T(p)]\) is injective and has nonzero derivative. Distinct sites give independent functionals \(\rho_p,\rho_{p'}\) on receiver-synthesized boundary tests by jet interpolation. The derivative of \(\rho_p(b)\) has a nonzero coefficient of \(b^{(m+1)}(p)\), whereas \(\rho_p(b)\) uses jets only through order \(m\). The same interpolation at this one site makes \(T'(p)\) independent of \(T(p)\). Equip the projective space with the distance between the corresponding orthogonal line projections in operator norm. On every compact set of ordinary sites this curve has a Lipschitz inverse: the uniform derivative lower bound for the smooth line projections gives a local lower bound by Taylor expansion, and compactness separates the remaining pairs. Consequently a nearest projective pattern to \([F_p-F_0]\) on such a known compact set locates the center within \(O(\epsilon)\) in arclength. This conclusion presumes the wall and filled reference pattern are known. A thickening or measurement error of \(O(\epsilon W(I))\) in the observed difference preserves the stated location accuracy.

## Exact recovery without a width assumption on a known analytic carrier

For a finite union of nondegenerate closed arcs of the known analytic Jordan curve \(\Gamma\), with at least one nonempty open gate and disjoint nondegenerate material and gate interiors alternating around the curve, every gate is detected by the exterior trace of the actual total field. More precisely the support of that trace as a function on \(\Gamma\) is the closure of the union of the gates. The measured far field fixes the exterior solution outside \(\overline O\) by Rellich and unique continuation, and hence fixes this trace. Taking the relative interior of its support recovers the gates. The incident direction, frequency, number of arcs and widths are arbitrary. This assertion assumes a known carrier. A general single-wave inverse problem with unknown screen geometry is discussed by Blåsten, Ola and Päivärinta. [Inverse Problems for Screens, §2](https://arxiv.org/html/2409.02591v1#S2)

Indeed the total field solves Helmholtz through each open gate, so its trace there is analytic. If a trace vanished on an open subarc it would vanish on the whole gate. Consider that gate and the next material arc. The inner and outer solutions have zero Dirichlet trace on their combined relative interior, including the shared tip in the trace sense. Both solutions are therefore analytic up to the wall there by analytic Dirichlet boundary regularity on the fixed domain and its exterior. Their conormals coincide on the gate, hence on this whole connected interval. At the other tip of the material arc the field now solves Helmholtz across the material on one side, by the equal traces and conormals, and across the next open gate on the other. It solves across the tip as well because the field is locally \(H^1\) and a point in the plane has zero \(H^1\) capacity. Analyticity of the resulting field and of \(\Gamma\) continues its zero trace into the next gate. Going around the finite cycle would make both the trace and the conormal jump zero on the entire curve, giving an entire radiating correction and forcing the incident plane to vanish on \(\Gamma\). This contradiction proves the support assertion. It also shows that the conormal jump is nontrivial on every open material arc: if a jump vanished on a whole such arc, the very same removable-tip argument would force a zero trace into its adjacent gate.

In every \(n\ge2\) a simpler version holds for **one relatively open connected gate** in a known compact connected analytic boundary, with material the complementary relatively regular closed subset. A vanishing trace on an open piece of the gate would vanish throughout the gate, hence would give zero Dirichlet data on the whole carrier. The inside solution would be a Dirichlet eigenfunction or zero. Its analytic conormal agrees with the analytic exterior conormal on the gate. They would agree on the connected boundary and permit the same impossible entire gluing. No regularity of the edge is required for this argument with the variational soft condition and a relatively regular gate (the interior of its closure).

For two fixed distinct finite planar arc configurations, their far-field distance on any fixed open receiver arc has a positive minimum over all incident directions and each compact band of positive frequencies. This follows from the support result, angular analyticity, continuity of the direct problem and compactness. The same strictly positive separation, reduced by a fixed factor if necessary, holds in two sufficiently small fixed-guard Dirichlet-space neighborhoods of the respective screens, uniformly over the band and directions. Otherwise take convergent wave parameters and use the outgoing variational compactness argument at the two connected-exterior limits. These neighborhoods concern two distinct fixed open screens. When both sequences instead tend to the same fully closed carrier, this compactness argument alone gives no lower separation.
