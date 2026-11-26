# An enclosing wall sees one sign from a planar pocket doublet

Let a connected planar sound-soft solid almost surround a fluid pocket. There can be several small openings around the pocket and the two pocket eigenvalues can move together as the openings shrink. A sign test on the actual exterior conormal rules out equality of one plane-wave far field even if those two levels coincide exactly in the discrepancy chamber. For a fixed smooth positively curved enclosing shape, the sign test holds for every direction at all sufficiently large frequencies.

## Geometry and conclusion

Let \(D_j\) be bounded \(C^2\) Jordan domains and \(K_j\Subset D_j\) closed Jordan solids with \(C^2\) boundary. Write \(L_j=D_j\setminus K_j\). Let \(P_j\subset L_j\) be smooth Jordan pockets with \(\overline P_j\Subset D_j\), obtained from a fixed smooth Jordan pocket \(P\) by diffeomorphisms converging to the identity in \(C^3\) in boundary charts and on the closure. The exposed parts \(\partial P_j\setminus K_j\) are contained in shrinking neighborhoods of finitely many distinct points of \(\partial P\), using these identifications. Each such neighborhood may contain arbitrarily many open intervals. Suppose that, for \(O_j=L_j\setminus\overline P_j\),

\[
     \int_{O_j}|\nabla w|^2\ge\mu\int_{O_j}|w|^2
          \qquad(w\in H^1_0(L_j)),\qquad k_j^2\to\lambda<\mu .
\tag{1}
\]

Let \(q_j=\partial_{\nu}U_{D_j}(k_j,d_j)\) denote the native total conormal, with normal pointing into the exterior. Assume that for every sufficiently large \(j\) **every** real projection \(\Re(e^{i\alpha}q_j)\) takes both signs. For example, this holds if the filled outer walls converge in Hausdorff distance to a fixed smooth Jordan solid \(\overline D\), \(k_j\to k>0\), \(d_j\to d\), and every real projection of \(q_D(k,d)\) takes both signs.

**Theorem.** In a sequence of single traveling-wave matches of \(K_j\) and \(\overline D_j\), some limiting mouth center \(p\) must satisfy

\[
   \dim_{\mathbb R}\{ f\in E_\lambda(P):
                         \partial_\nu f(p)=0\}\ge2 .
\tag{2}
\]

Here \(E_\lambda(P)\) is the real Dirichlet eigenspace, zero off the spectrum. In particular a double eigenvalue with at least one nonzero conormal at every possible outlet is excluded. For a circular reference pocket this excludes **every** level. The nonradial levels have the sine/cosine pair and at least one nonzero normal derivative at every point. Radial levels are simple, and distinct integer angular orders have no common positive Bessel zero. Thus the theorem covers moving near-circular pockets even at the angles where the leading opening-induced eigenvalue shifts can cancel a pre-existing gap. It puts no symmetry constraint on the moving pockets or the inner solids. [Bessel zeros and Bourget's theorem](https://dlmf.nist.gov/10.21.i) · [The moving-doublet splitting criterion](moving-pocket-doublets-and-the-direction-of-an-opening.md)

## Which opening reaches the enclosing wall?

Fix one member and omit subscripts. All of a sufficiently thin inner collar of \(\partial D\) belongs to one component \(O_{\rm out}\) of \(O\), since both \(K\) and \(\overline P\) are strictly buried. Each interval of \(\partial P\setminus K\) borders exactly one component of \(O\) on its outside, by local connectedness. Conversely a component can border at most one interval. Otherwise take points \(a,b\) in two distinct intervals bordering it, join them with a simple arc whose interior lies in this component, and close the arc with a simple chord whose interior lies in \(P\). The arcs can start in opposite transverse normal directions at their two endpoints. The resulting Jordan curve crosses \(\partial P\) just at \(a,b\), so the two components of \(\partial P\setminus\{a,b\}\) lie on opposite sides. Each contains a point of \(K\), whereas the entire Jordan curve avoids the connected \(K\). This is impossible. A path in \(L\) from the outside collar to \(P\) proves that \(O_{\rm out}\) borders a gap. All remaining gaps open into different components isolated from the outer wall by \(K\cup\overline P\). After subselection the unique gap bordering \(O_{j,\rm out}\) lies near one center \(p\).

## The two physical modes in the pocket

At a match Rellich uniqueness identifies the exterior total fields. The inner total \(U_{K_j}\) is smooth through \(\partial D_j\) and vanishes on both walls of \(L_j\). Its real and imaginary parts are independent real shell eigenfunctions. Indeed a real phase vanishing on the shell would vanish to infinity by unique continuation, contradicting its incident cosine along a sequence tending to infinity and decay of the scattered field. Take two real combinations orthonormal in \(L^2(L_j)\). Each is a positive multiple of a quadrature \(\Re(e^{i\alpha_j}U_{K_j})\), including when the two physical quadratures have different sizes.

For any such unit shell mode \(v_j\), the total Dirichlet energy is \(k_j^2\). Pull back its restriction to \(P_j\). On a subsequence it converges weakly in \(H^1(P)\) and strongly in \(L^2(P)\) to \(f\). Its trace vanishes off the finitely many limiting centers and so vanishes as an \(L^2(\partial P)\) trace. Testing on compact interior sets gives \(-\Delta f=\lambda f\). Let \(a=\|f\|_2^2\). Lower semicontinuity on the pocket and (1) outside give

\[
       \lambda\ge \int_P|\nabla f|^2+\mu(1-a)
                     =\lambda a+\mu(1-a).
\]

Consequently \(a=1\). The two orthonormal combinations have orthonormal limits along a common subsequence. All vectors of the resulting real two-plane are limits of actual shell quadratures by taking constant real combinations of the chosen normalized basis. This step does not require the physical two-plane to span a higher-multiplicity cluster.

## A signed crosscut and the maximum principle

Suppose one such limit \(f\) has nonzero conormal at \(p\). Reverse its sign so its inward derivative there is positive. In a sufficiently small boundary normal chart \((s,t)\) with \(t>0\) inside, \(f=t h\) with \(h>c>0\). Take the pocket cap \(s^2+t^2<r^2,\ t>0\) for a fixed small \(r\), so its closure avoids all other centers. Let \(C_j\) be the image in \(P_j\) of its semicircular crosscut. Its endpoints have intact pocket wall on fixed surrounding arcs for all large \(j\). Along its interior the normalized modes converge locally in \(C^1\) by interior regularity. Up to the two endpoint arcs they converge in \(C^1\) from the pocket side by local homogeneous Dirichlet estimates in the uniformly \(C^3\) charts. These estimates involve only the restrictions to \(P_j\). Thus the inward derivative of the pulled-back mode is positive in neighborhoods of both endpoints, and its trace vanishes there on the wall. Together with positivity on the remaining compact middle of the crosscut, this proves \(v_j>0\) on all of \(C_j^\circ\).

Delete the closed pocket bulk opposite the cap from \(L_j\), including the crosscut, and let \(G_j\) be the remaining component containing the outside collar. Its only artificial *fluid* boundary is \(C_j\). Indeed its exterior part consists of \(O_{j,\rm out}\) and the components bordering gaps along the cap base, which are joined through the cap. No such component can also border a gap on the deleted bulk. On the rest of the original walls \(v_j=0\), including the entire enclosing wall. This description uses the exact interval conclusion above, even when other centers contain blind bays that perturb the pocket eigenvalues.

For \(w\in H^1_0(G_j)\), extend by zero to \(L_j\). On the outside part its energy is at least \(\mu\) times its squared norm by (1). On the cap the free-base half-disk inequality with Dirichlet trace on the semicircle gives at least \(c_0 r^{-2}\) times its squared norm, uniformly in the charts, by rescaling a fixed half-disk. Therefore

\[
              \lambda_1(G_j)\ge\min(\mu,c_0r^{-2})> k_j^2
\]

after choosing \(r\) small. The negative part of \(v_j\) on \(G_j\) is an admissible zero-boundary test. This can also be seen by first cutting along the smooth crosscut transverse to the intact Dirichlet wall, then restricting the zero extension to the component. Testing gives \(v_j\ge0\) throughout \(G_j\). It is strictly positive there by the strong maximum principle for the nonnegative solution of \(-\Delta v_j=k_j^2v_j\). Hopf's lemma in the free collar gives \(\partial_\nu v_j<0\) along **all** of \(\partial D_j\). The physical continuation across that wall identifies its derivative with a positive multiple of \(\Re(e^{i\alpha_j}q_j)\). This contradicts the two-sign hypothesis and proves (2).

## Checking the exterior test

For filled-Hausdorff convergence of Jordan solids to \(\overline D\), the zero-extended exterior fields converge weakly in \(H^1\) on fixed truncations at converging positive frequencies and directions, by planar Dirichlet-space convergence and exterior uniqueness. For any real smooth compactly supported test \(\psi\), integration by parts then gives convergence of the complex wall fluxes \(\int_{\partial D_j}q_j\psi\,ds\) to \(\int_{\partial D}q_D\psi\,ds\). If there were phases with everywhere nonnegative conormal along a subsequence, extract a limiting phase. Its projected conormal is nonnegative as a distribution by these tests. The same applies to nonpositive conormals by reversal of phase. Thus two opposite signs for every limiting phase give the stated hypothesis on the actual walls, with no uniform curvature bound on those walls. [Planar exterior convergence for filled obstacles](../Schiffer_Ansh/scratchpad/hausdorff-near-ellipse.md)

For a fixed \(C^\infty\) strictly positively curved Jordan domain \(D\), the corrected Kirchhoff estimate on compact illuminated arcs gives

\[
      k^{-1}e^{-ikd\cdot x}q_D(x;k,d)=2i\,d\cdot\nu_D(x)+O_D(k^{-1/3}).
\]

The error is uniform in incidence. To obtain an arc of uniform size take the outward normal at angles between \(\pi/4\) and \(\pi/3\) from \(-d\) on a chosen side. There \(-d\cdot\nu\ge1/2\) and \(|d\cdot x'(s)|\ge1/\sqrt2\) for arclength \(s\), with fixed derivative sign. Its arclength is at least \((\pi/12)/\max\kappa_D\). Hence the phase \(kd\cdot x\) sweeps a whole period for all sufficiently large \(k\), uniformly in \(d\). For each real projection choose two sites on that arc where the leading projected terms have opposite signs and magnitudes at least one in this normalization. The remainder preserves the two strict signs. This proves applicability throughout every compact band \([k_0(D),k_+]\), with the admissible opening sizes and pocket perturbations allowed to depend on the band and (1). [Taylor, corrected Kirchhoff estimate, equations (5.4)–(5.6)](https://mtaylor.web.unc.edu/wp-content/uploads/sites/16915/2018/04/diffscat.pdf#page=17)

The geometry also permits a compact set of limiting mouths of arclength zero in place of a finite set, provided the component reaching the outer collar shrinks to a point \(p\). The trace argument still works because the exceptional boundary set is null. Choose arbitrarily short chart intervals about \(p\) whose two endpoints lie outside this compact set, using a translated and rescaled half-disk on each such interval. For each chosen interval the endpoints have fixed intact neighborhoods eventually if all the windows approach the compact set uniformly in distance. Extra blind gaps anywhere in the cap have already been included in \(G_j\). In fact the outer gap automatically shrinks under this uniform-distance condition: any nonshrinking subsequence contains an arc of positive limiting length in the compact null set. This covers unbounded numbers of separated small openings whose limiting positions form a compact null set. Openings with a dense set of limiting positions require a different trace and crosscut argument.
