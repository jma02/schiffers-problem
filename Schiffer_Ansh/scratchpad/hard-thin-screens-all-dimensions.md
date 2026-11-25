# One-wave hard-obstacle uniqueness for thin rods and plates

Fix \(N\ge2\), a compact positive band \(0<k_-\le k\le k_+<\infty\), and a compact set \(K\). Suppose either

* \(K\) has zero \(H^1\) capacity and connected complement, with any incident unit direction \(d\); or
* \(K\) lies in a hyperplane with normal \(n\), with any incident unit direction satisfying \(d\cdot n=0\).

Let the smooth filled hard obstacle \(\bar D\) have interval sections along every coordinate direction of *some* orthonormal basis. Thus on each corresponding coordinate line the whole filled solid cuts out an interval, a point or the empty set. The basis may vary with \(D\), and convex solids always qualify. Suppose \(\bar D\) lies in the \(\delta\)-neighborhood of \(K\). Then as \(\delta\downarrow0\), uniformly over all such shapes, wavenumbers and allowed directions, the actual outgoing correction satisfies
\[
           \sup_{\overline E_D}|U(x)-e^{ikd\cdot x}|\longrightarrow0 .
\]
There is no assumed uniform slope, curvature or aspect-ratio bound. For \(N\ge3\) any compact subset of an affine \((N-2)\)-plane has zero \(H^1\) capacity. In particular a finite rod of any length can be illuminated from *any* direction in dimension three or higher. A flat plate of any bounded footprint and any dimension \(N\ge2\) permits all directions parallel to the plane. There is no smallness condition on the in-plane wavelength count; the tube thickness threshold can depend on \(K\) and the band.

For sufficiently small \(\delta\), every equal-data smooth rival is contained in \(\bar D\), even with unknown mixed boundary types on separate components. The same single datum uniquely identifies \(D\) among all coordinatewise-convex hard obstacles in the stated sense, without requiring an initial width, location, basis or size for the rival. If the true wall contains no nonconstant analytic arc on any relatively open patch, this identifies \(D\) against *all* smooth rivals. Concrete uniformly convex smooth examples exist in every dimension, with arbitrarily large in-plane diameters and prescribed band.

## Experiment 1. A Sobolev inequality independent of exterior-wall charts

Put \(E=\mathbb R^N\setminus\bar D\), rotate to its section basis, and let \(f\) be compactly supported, smooth up to the wall from outside. Every \(x\in E\) can reach infinity along each coordinate line in at least one of its two directions without meeting the solid. Hence
\[
 |f(x)|\le h_i(\hat x_i),\qquad
 h_i(\hat x_i)=\int_{\{s:(\hat x_i,s)\in E\}}|\partial_i f(\hat x_i,s)|\,ds .
\]
The notation inserts \(s\) in the omitted \(i\)-th coordinate. Multiply these \(N\) inequalities to power \(1/(N-1)\), integrate over \(E\), then enlarge the nonnegative upper integral to the full space. The functional projection inequality gives
\[
  \int_E |f|^{N/(N-1)}
  \le \int_{\mathbb R^N}\prod_i h_i(\hat x_i)^{1/(N-1)}
  \le \prod_i\left(\int_{\mathbb R^{N-1}}h_i\right)^{1/(N-1)} .
\]
For the second inequality, integrate the last coordinate and apply Hölder to the \(N-1\) factors depending on it. Apply Hölder to separate the remaining \(h_N^{1/(N-1)}\) with exponents \(N-1,(N-1)/(N-2)\); the remaining integral is the same inequality in \(N-1\) coordinates using the \(x_N\)-integrals of the \(h_i\). The \(N=2\) base is Fubini. This gives the shape-independent \(W^{1,1}\) Sobolev inequality. [Geometric projection inequality of Loomis and Whitney](https://doi.org/10.1090/S0002-9904-1949-09320-5)

For \(N>2\), apply it to \(|g|^{2(N-1)/(N-2)}\) and use Cauchy–Schwarz to obtain \(\|g\|_{2N/(N-2)}\le C_N\|\nabla g\|_2\). For \(N=2\), apply it to \(|g|^2\), giving \(\|g\|_4^2\le C\|g\|_2\|\nabla g\|_2\). Density for each individual smooth exterior extends these inequalities to all compactly supported \(H^1\) functions, including those with nonzero wall trace. They are invariant under translating and rescaling the solid in the corresponding scaled variables.

**What worked.** Testing all the basis directions gives higher integrability in the varying exterior even at its wall. **Where it stops.** A closed loop of wall surrounding an almost isolated exterior chamber can destroy the uniform estimate. The [closing-door counterexample](hard-closing-door-vortices.md) has this geometry.

## Experiment 2. The incident wave is asymptotically a variational solution

Choose a fixed ball \(B_R\) with \(K\Subset B_R\) and a positive-width obstacle-free outer collar. In the plane case of the theorem choose the center of the ball on the specified hyperplane. Consider any shrinking sequence, with \(k_j\to k\), \(d_j\to d\) on subsequences and \(I_j=e^{ik_jd_j\cdot x}\). Let \(\Omega_j=B_R\setminus\bar D_j\). The dual norm on \(H^1(\Omega_j)\) of the residual
\[
 {\cal R}_j(v)=\int_{\partial B_R}\partial_\nu I_j\,\bar v-
          \int_{\Omega_j}(\nabla I_j\cdot\nabla\bar v-k_j^2 I_j\bar v)
\]
tends to zero. Indeed any unit-norm sequence \(v_j\) has a subsequential finite-energy weak limit \(v\) on \(B_R\setminus K\) by compact exhaustions, including a fixed outer collar. Both types of \(K\) have Lebesgue measure zero. The integral of the bounded smooth incident gradient against \(\nabla v_j\) on an \(\eta\)-neighborhood of \(K\) is bounded by \(C|\{ \operatorname{dist}(\cdot,K)<\eta\}|^{1/2}\), and likewise for the potential term. Passing first to the sequence limit away from the set and then taking \(\eta\to0\) gives the full integral on \(B_R\setminus K\).

If \(K\) has zero capacity, \(v\) extends as an \(H^1(B_R)\) function: insert compact cutoffs equal to one near \(K\) with \(H^1\) norm tending to zero in the distributional integration-by-parts formula, then let their norm tend to zero. This identifies the distributional derivatives of the almost-everywhere extension with the \(L^2\) derivatives already present. Integrating the incident equation on \(B_R\) gives zero limiting residual. In the hyperplane case take the two half-balls separately. \(v\) restricted to each belongs to \(H^1\) there, so standard integration by parts applies. No requirement on the difference of the two traces on the plane is needed because \(\partial_n I=0\) on that plane. The limiting residual is zero again. This proves dual norm convergence by contradiction. It is essential to take the supremum over bounded-energy varying tests, since an unknown actual boundary slope gives no pointwise smallness of \(\partial_\nu I_j\).

A compact subset of an affine \((N-2)\)-plane has zero \(H^1\) capacity by multiplying a fixed smooth cutoff in the \(N-2\) tangential coordinates by a transverse two-dimensional radial cutoff equal to one on \(r<\eta^2\), zero on \(r>\eta\), and logarithmic in between. Its gradient energy is \(O(1/|\log\eta|)\) and its \(L^2\) norm vanishes; smooth slightly with the inner plateau retained. Its complement is connected. Any compact subset of a hyperplane also has connected complement, because paths can pass around a ball containing the set. For endpoints or footprints no regularity of \(K\) is assumed.

**What worked.** Only the residual of the prescribed incident field must vanish. The plate proof permits arbitrary footprints and different traces in the upper and lower half-spaces. General stability results for sound-hard screens use Mosco convergence of the energy spaces; the transparent incident wave here makes a full characterization of those spaces unnecessary. [Menegatti and Rondi](https://doi.org/10.3934/ipi.2013.7.1307) · [Fornoni and Rondi](https://doi.org/10.1007/s00526-022-02357-7)

## Experiment 3. Uniform convergence in energy

Let \(w_j=U_j-I_j\). Its outgoing truncated weak form with the free exterior Dirichlet-to-Neumann operator \(T_{k_j,R}\) on \(\partial B_R\) has right side \({\cal R}_j\). Then
\[
                         \|w_j\|_{H^1(\Omega_j)}\longrightarrow0 .
\]
Otherwise divide along a subsequence by these norms bounded below, writing \(z_j\) for the unit-normalized outgoing fields. Their truncated right sides tend to zero in the \(H^1\) dual norm. Extract an interior limit \(z\) solving the homogeneous Helmholtz equation on \(B_R\setminus K\). On a fixed sphere \(\partial B_{R'}\) in the outer collar, local elliptic regularity gives smooth subsequential convergence of the Cauchy data. The outgoing Green formula there extends the limit as a radiating Helmholtz field and gives convergence, also of first derivatives, uniformly beyond any larger fixed sphere. The imaginary part of the weak form tested with \(z_j\) shows the normal imaginary flux on \(\partial B_R\) tends to zero. By flux conservation on the fixed annulus it equals the flux on \(\partial B_{R'}\). Passing to the limit gives zero radiated flux of \(z\). Rellich's lemma and connectedness of the complement of \(K\) give \(z=0\) everywhere on \(B_R\setminus K\).

The normalized mass cannot concentrate near \(K\). Apply Experiment 1 to \(z_j\) times a fixed smooth cutoff equal to one on a neighborhood of \(K\). Its \(L^p\) norm is uniformly bounded for some \(p>2\). On an \(\eta\)-neighborhood of \(K\) the \(L^2\) mass is bounded by a constant times its volume to the power \(1-2/p\), which tends to zero. Local compactness away from \(K\) (and the fixed outer collar) now yields \(\|z_j\|_{L^2(\Omega_j)}\to0\). Testing the real part of the weak identity with \(z_j\), the outer term tends to zero because the field and its gradient on \(\partial B_R\) converge uniformly to zero by the outgoing representation from the strictly interior circle or sphere of radius \(R'\). The dual forcing tends to zero as well, so \(\|\nabla z_j\|_2\to0\), contradicting unit normalization. This proves the stated energy convergence.

**What worked.** Imaginary flux is taken before domain convergence; a putative hidden limiting Neumann spectrum is irrelevant because the limiting open exterior is connected and the limiting mass cannot concentrate on the zero-volume screen.

## Experiment 4. Pointwise control right up to the hard wall

Fix \(x_0\) in a large fixed ball containing all obstacles and work on \(B_{2r}(x_0)\) inside the energy ball, with \(r\) small fixed. For either real component let \(v\) be that component of \(U_j-I_j(x_0)\). Subtracting a *constant* retains the homogeneous Neumann condition on the actual wall. The equation is \(-\Delta v=k_j^2(v+a)\) with constant \(|a|\le1\). In the scaled variables \((x-x_0)/r\), \(h=|v|+k_+^2 r^2\) is a nonnegative weak subsolution of \(-\Delta h\le(1+k_+^2r^2)h\) up to the wall; the absolute-value inequality follows by smooth convex approximation or Kato's inequality. For a cutoff \(\eta\) in the scaled ball, test with \(\eta^2 h^{p-1}\) for \(p\ge2\) to get
\[
 \int |\nabla(\eta h^{p/2})|^2
        \le C p^2(\|\nabla\eta\|_\infty^2+1)\int_{\operatorname{supp}\eta}h^p
\]
for \(k_+r\le1\) and \(0\le\eta\le1\). Use truncation first if necessary. The shape-independent Sobolev inequality of Experiment 1 iterates this bound for radii \(1+2^{-l}\) and exponents \(2(N/(N-2))^l\) in \(N>2\) or \(2\cdot 2^l\) in \(N=2\). The products of \((C\,4^l p^2)^{1/p}\) converge. In \(N=2\) the local \(L^4\) estimate uses \(\|g\|_4^2\le C(\|g\|_2^2+\|\nabla g\|_2^2)\) on the scaled box. Returning to physical variables gives
\[
 \sup_{B_r(x_0)\cap E_j}|v|
       \le C r^{-N/2}\|v\|_{L^2(B_{2r}(x_0)\cap E_j)}+C k_+^2r^2.
\]
All constants are independent of the particular solid and of \(x_0\). The right-hand norm is bounded by \(\|w_j\|_{L^2(\Omega_j)}+C k_+r^{1+N/2}\), since \(|I_j(x)-I_j(x_0)|\le 2k_+r\) there. Fix \(r\), take \(j\to\infty\), then \(r\downarrow0\). This gives \(\sup|U_j-I_j|\to0\) on the varying portion of the closed exterior, including its wall by continuity. The outgoing representation on a fixed annulus gives the same conclusion in the remaining unbounded exterior.

**What worked.** The comparison with a constant converts an unknown hard-wall flux into a bounded volume forcing. The uniform Sobolev inequality makes the local sup estimate independent of shrinking boundary-chart scales. Local convergence away from the set alone would miss this step.

## Experiment 5. The inverse conclusion and examples

The uniform \(<1\) outgoing correction supplies a global exterior phase. The [phase-flux comparison](smooth-convex-no-analytic-arcs.md) then forces every equal-data rival into \(\bar D\). If a rival is also a hard obstacle with interval sections in some orthonormal basis, it is in the same \(\delta\)-neighborhood of \(K\) after this first comparison. Apply the uniform estimate in reverse to conclude equality. If the true wall has no analytic arc on any open patch, an exposed true patch would have to carry an analytic integral curve of the continued gradient of a real phase. This excludes a rival failing to contain \(D\) and gives unrestricted uniqueness by the two inclusions. These comparisons allow disconnected rivals and soft components.

For an explicit family apply a nonsingular affine squeeze to the [smooth strongly convex body without analytic boundary arcs](smooth-convex-no-analytic-arcs.md). An affine inverse carries a hypothetical analytic arc to one on the original body. Scaling one or more transverse dimensions puts the entire obstacle in the thin neighborhoods of the chosen flat disk or long segment, while the tangential dimensions can be selected arbitrarily in advance. Convexity supplies the section property in any basis. Thus large in-plane size in wavelength units is compatible with all-rival single-wave uniqueness. For a long rod and arbitrary incidence this uses \(N\ge3\). For plates the qualifying incidence is parallel to their limiting plane.

**Where it stops.** Without sufficient geometric control on true exterior energy concentrations the small-width conclusion fails, as shown by the physical C-shaped examples. For general entirely analytic true walls the unrestricted comparison gives inclusion. Reverse inclusion follows here either from the rival's section geometry or the true wall's absence of analytic arcs.

## Experiment 6. A projection criterion including curved wires and ruled screens

More generally, it suffices that the orthogonal projection of \(K\) onto \(d^\perp\) have zero \((N-1)\)-dimensional Lebesgue measure. This includes **any** compact \(K\) with \(\mathcal H^{N-1}(K)=0\) for *all* directions, even when \(K\) has positive Newtonian capacity. Examples include any bounded finite family of smooth curved wires in \(\mathbb R^3\). It also includes a bounded ruled screen with generators parallel to \(d\) whenever its transverse image has measure zero. For a general fixed \(K\) the conclusion is uniform over any compact direction family on which every such projection is null.

There is a direct bound for the residual in Experiment 2. For a solid in \(B_{R/2}\) write \(P=\pi_{d^\perp}\bar D\). On each line parallel to \(d\) parametrized by \(y\in d^\perp\setminus P\), the whole chord of \(B_R\) is in the exterior. One-dimensional integration by parts on that chord gives exact cancellation of the incident volume terms with the two outer endpoint fluxes, since \(\nabla I=ikdI\) and \(\partial_d^2 I=-k^2I\). Under projection of the two spherical caps the normal factor in \(\partial_\nu I\) gives precisely the projected measure and correct endpoint signs. The remaining volume integrals are over a cylinder of volume at most \(2R|P|\); their absolute values are bounded by \(C(R,k_+)|P|^{1/2}\|v\|_{H^1(\Omega)}\). The two remaining outer caps have total surface measure at most \(C|P|\), since \(P\subset B_{R/2}\cap d^\perp\) stays away from the projection equator. The outer trace norm is bounded by the \(H^1\) norm on the fixed obstacle-free collar. We obtain
\[
           \|{\cal R}_D\|_{H^1(B_R\setminus\bar D)^*}\le C(R,k_+)\,
                   |\pi_{d^\perp}\bar D|^{1/2}.
\]
Fubini or density for the individual smooth domain justifies the one-dimensional calculation. It imposes no interval-section assumption for the incident direction.

If \(D_j\) lies in shrinking neighborhoods of such a \(K\) and \(d_j\to d\), rotate the varying projection hyperplanes to \(d^\perp\) by rotations tending to the identity. Their projected solids lie in neighborhoods of \(\pi_{d^\perp}K\) with radii tending to zero. Continuity from above of bounded measure gives \(|P_j|\to0\). The set \(K\) itself has zero volume by Fubini, and its complement is path connected: any point in its complement has a small free ball containing a point on an entire \(d\)-line missing \(K\), and that line reaches infinity. Thus the residual, mass and connectedness inputs of Experiments 2 and 3 hold exactly as before. The local Moser argument is unchanged.

For convex solids there is also a formulation with no specified \(K\). In a fixed enclosing ball and fixed compact positive band, \(\sup|U-I|\to0\) uniformly as the \((N-1)\)-volume of the incident projection tends to zero. Indeed any countersequence has a Hausdorff limit \(K\) of the convex solids after passing to a subsequence and \(d_j\to d\); \(K\) is convex, and the rotated convex projections converge in Hausdorff distance to \(\pi_{d^\perp}K\). A full-dimensional convex projection would contain a nondegenerate simplex in its interior and the approximating projections would contain simplices of uniformly positive volume by convexity. Hence the limiting projection is null, and the theorem applies. In particular there is a small-shadow threshold depending on enclosing radius and band, with no orientation or aspect-ratio restrictions on the original solid beyond convexity. Once a general rival is known to lie inside that true solid, its projected measure can only decrease. This gives uniqueness among convex hard rivals, and unrestricted uniqueness for an arc-free true wall.

**What worked.** The incident plane wave differentiates only along its propagation direction. Estimating just the rays on which the incident Green identity can fail removes the Newtonian-capacity restriction. **Where it stops.** Small projection by itself does not supply the shape-independent Sobolev inequality or the connected, zero-volume Hausdorff limit for an arbitrary varying/nonconvex class.

## Experiment 7. A power bound in the small projected measure

For convex hard solids in the fixed enclosing ball, write \(A=|\pi_{d^\perp}\bar D|\). There exist \(A_*>0,C<\infty\), depending on the enclosing radius, positive band and dimension, such that
\[
 \|U-I\|_{H^1(B_R\setminus\bar D)}\le C A^{1/2}\qquad (A<A_*) .
\]
Otherwise take \(A_j\to0\) with the left side divided by \(A_j^{1/2}\) tending to infinity. The normalization in Experiment 3 now has right-side dual norm at most \(C A_j^{1/2}/\|w_j\|_{H^1}\to0\), even when the unnormalized norm itself tends to zero. Convex compactness in Experiment 6 provides a zero-shadow Hausdorff limit, and the same unit-norm contradiction applies. The same energy estimate holds for the general section class in sufficiently shrinking neighborhoods of a fixed zero-shadow \(K\), with constants also allowed to depend on \(K\) and the compact direction family.

Apply the local Sobolev bound to \(w=U-I\) times a fixed cutoff equal to one on the ball containing the varying obstacles. Its \(L^p\) norm there is \(O(A^{1/2})\), with \(p=2N/(N-2)\) in \(N\ge3\), or \(p=4\) in \(N=2\). The local estimate of Experiment 4 and Hölder on the integration ball bound the physical sup error there by
\[
              C\left(r^{-N/p}A^{1/2}+r+r^2\right).
\]
In \(N\ge3\), choose \(r=A^{1/N}\) once \(A\) is sufficiently small, giving \(\|U-I\|_{L^\infty(\overline E_D)}\le C A^{1/N}\). In \(N=2\) choose \(r=A^{1/3}\) to obtain \(C A^{1/3}\). The part far from the obstacles has the stronger \(O(A^{1/2})\) bound by local elliptic regularity and the outgoing Green representation. Length units are fixed; the constants change with the enclosing radius and the band. No explicit numerical value of \(C\) or \(A_*\) is asserted.

**What worked.** Normalizing by the energy-to-residual ratio turns the qualitative contradiction into uniform linear control in the residual. Optimizing the local comparison radius then yields a positive power of projected area even at the physical boundary.
