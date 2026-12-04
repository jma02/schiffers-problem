# A measured scalar extremum can rule out every strictly buried generator

Fix \(k>0\), one incident unit direction \(d\) and a bounded open guard \(G\). The measurement is the far column \(f(\omega)=F(\omega,d)\) of a sound-soft obstacle, or a stated scalar formed from a receiver aperture. Suppose an upper bound \(M\) for that scalar applies to **every** admissible compact solid contained in \(\overline G\). It suffices to have any candidate class for which all small rigid motions of each strictly buried member are admissible. The datum need not specify the position or orientation of the generator.

If the measured reading attains \(M\), its restriction to every measurable rigid-motion orbit of a strictly buried generator must have a local maximum at the identity. The following tests make this necessary condition computable from the *same prescribed plane*. An observed violation excludes every strictly buried matching generator simultaneously, independent of its shape, clearance and number of components. Changing the sign of a real reading gives the corresponding minimum test.

## Complex aperture readings and a sharp clearance estimate

Let \(L(f)=\operatorname{Re}\int_V f(\omega)\,d\lambda(\omega)\) with any fixed finite complex receiver measure on an aperture \(V\), including point samples. For a strictly buried \(K\), every sufficiently small translation remains inside \(G\). Its measured column changes by exactly \(f_z=e^{ik(d-\omega)\cdot z}f\). At a saturated upper bound the following real vector and matrices therefore obey
\[
  -k\int_V (d-\omega)\operatorname{Im}(f\,d\lambda)=0,\qquad
  -k^2\int_V (d-\omega)(d-\omega)^T\operatorname{Re}(f\,d\lambda)\preceq0.
\]
Either a nonzero first vector or a positive direction of the second matrix rules out strict burial. More generally any \(z\) for which \(L(f_z)>M\) proves that no matching candidate and its translate by \(z\) can both fit in the guard. This exact finite-displacement test applies even away from saturation.

For one off-forward receiver put \(\alpha=c f(\omega)\), \(A=|\alpha|>0\), and \(\beta=|\arg\alpha|\in[0,\pi]\). If \(\operatorname{Re}\alpha\le M<A\), then every matching \(K\subset\overline G\) has
\[
 \operatorname{dist}(K,\mathbb R^n\setminus G)
      \ \le\ \frac{\beta-\arccos(M/A)}{k|d-\omega|}.
\]
Indeed if the clearance is \(\delta>0\) every shift \(|z|<\delta\) is feasible, producing all phases in the open arc of angular radius \(k|d-\omega|\delta\) around \(\arg\alpha\). Its supremum real part is \(A\cos((\beta-k|d-\omega|\delta)_+)\). The displayed inequality follows. At saturation \(M=\operatorname{Re}\alpha<A\) the clearance is zero, including a measurement on the negative real axis where its translation gradient vanishes. At \(M=A\) the orbit itself already has its maximum; that measurement does not constrain clearance.

## Intensity extrema, including a reciprocal backscatter test

Let \(I(\omega)=|F(\omega,d)|^2\). For a real smooth mask \(W\) compactly supported in the open receiver aperture write \(M_W(I)=\int W I\,d\omega\), with rotationally invariant angular measure. Rotations \(R\) fixing \(d\) turn the measured intensity into \(I(R^T\omega)\). Hence at a saturated maximum with a strictly buried generator, for every skew matrix \(X\) with \(Xd=0\),
\[
        \int (X_\omega W) I\,d\omega=0,\qquad
        \int (X_\omega^2 W)I\,d\omega\le0,\qquad
        X_\omega W=(X\omega)\cdot\nabla_S W.
\]
These tests use only the actual aperture intensities. Rotate about the origin or any other fixed point, since a translation has no effect on intensity. For point receivers the same assertion applies via angular derivatives of the measured intensity. The stabilizer has no continuous rotation in dimension two.

At backscatter there is a distinct test in **every dimension \(n\ge2\)**. Suppose a guard bound for the single number \(|F(-d,d)|^2\) is attained. A strictly buried generator would necessarily have
\[
                           \nabla_\omega I(-d)=0.
\]
In fact let \(\mathcal I(\omega,e)=|F(\omega,e)|^2\). Soft reciprocity gives \(\mathcal I(\omega,e)=\mathcal I(-e,-\omega)\). At \((-d,d)\) differentiation yields \(\partial_e\mathcal I[v]=-\partial_\omega\mathcal I[v]\) for all \(v\perp d\). The derivative at \(e=d\) of its backscatter profile \(\mathcal I(-e,e)\) thus equals \(-2\partial_\omega\mathcal I[v]\). All these directions are tested by small rotations of a strictly buried solid, since their one-wave readings are exactly \(\mathcal I(-R^T d,R^T d)\). A maximum requires each derivative to vanish. The observed receiver germ near \(-d\) suffices. There is no extra incident wave and no need for complex phases. An open aperture away from \(-d\) determines this germ by exact real-analytic continuation of \(I\), with no stability bound asserted. The second derivative of the diagonal backscatter profile also contains mixed incident/receiver derivatives; the receiver Hessian alone need not give it.

## Nested real-analytic obstacles

Suppose the true solid is \(\overline G\), its boundary is a connected compact real-analytic hypersurface and its exterior is connected. A bounded admissible rival \(K\subset\overline G\) with real-analytic boundary and the same complete complex far column is either strictly buried or equal to \(\overline G\). Here is the contact argument in any dimension. If its wall touches the true wall, both smooth graphs have the same tangent plane. The total for the rival is real analytic across its analytic wall by analytic elliptic boundary regularity for zero Dirichlet values. On the exterior of the true solid it agrees with the true total, hence also vanishes on the local true wall by continuity. Select a nontrivial real quadrature germ, translate the contact point to the origin, and write the two analytic graph equations as \(x_n-\phi_i(x')\). If their germs differ, dividing the quadrature by the first graph equation gives an analytic quotient; on the nonempty open part of the second graph where the factors differ the quotient vanishes. The analytic identity theorem on the second graph then implies that its equation also divides that quotient. The leading homogeneous term of the nonzero quadrature would therefore be divisible by \(x_n^2\). It is harmonic by the Helmholtz equation, so this is impossible: both its Cauchy data on \(x_n=0\) would vanish.

The two local wall germs consequently agree. Connected embedded compact analytic hypersurfaces coinciding on an open germ coincide componentwise by analytic continuation in overlapping graph charts and closedness. The rival occupies the same local side by nesting. Its connected exterior prevents a further cavity hidden behind that entire enclosing component, giving \(K=\overline G\). Thus a saturated scalar with any of the preceding strict-burial obstructions excludes **all proper nested analytic rivals**. Equality of complex columns on any nonempty open aperture already gives the complete-column equality used in the contact step. For a purely phaseless comparison with no complex equality the pose obstructions still exclude strictly buried matches; the wall-contact argument specifically uses equality of the fields.

## Every attained boundary value of the complex backscatter range

There is a stronger shape test valid at **every** \(k,d\). Suppose \(G\) is bounded and connected with admissible closed solid \(\overline G\). Let \(\mathcal B_G\subset\mathbb C\) consist of the backscatter values \(b(K)=F_K(-d,d)\) of all nonempty admissible \(C^2\) solids \(K\subset\overline G\). Then every proper such \(K\) gives an **interior** point of \(\mathcal B_G\). In particular every actually attained boundary value of this planar range identifies \(\overline G\) among its subsets. Any attained maximum or minimum of any nonconstant real linear backscatter quadrature gives such a value. The same holds for an attained positive maximum or positive minimum of the backscatter magnitude. No directional derivative or analyticity test is needed. The hypothesis concerns an attained extremum over the full stated class, not an extremum along one scale path.

Indeed, a proper nonempty \(K\) must have a nonempty relatively open boundary patch strictly inside \(G\). Otherwise \(K\cap G\) would be clopen in \(G\), hence could only be empty or all of \(G\); regular closedness excludes the former for a nonempty solid and makes the latter \(K=\overline G\). Compactly supported small ambient deformations in this patch preserve admissibility and containment. The Hadamard formula for any real normal velocity \(h\) gives
\[
                  b'(K)[h]=C_{n,k}\int_{\partial K}h\,q_d^2\,dS,
                  \qquad q_d=\partial_\nu U_K^d,\quad C_{n,k}\ne0 .
\]
This is the derivative with Dirichlet datum \(-h q_d\), paired with the physical reciprocal pressure at incidence \(-(-d)=d\). It uses the bilinear reciprocal pairing. On any open patch, the values of \(q_d^2\) span the full complex plane over \(\mathbb R\). Otherwise \(q_d^2\) lies in one real line there. The conormal is continuous and cannot vanish identically on that patch by Cauchy uniqueness. On a small connected subpatch of nonzero conormal, \(q_d\) would then have a fixed phase. A real quadrature of the total would have zero Dirichlet and Neumann values there. Extension by zero and unique continuation would annihilate that quadrature throughout the connected exterior, incompatible with the traveling plane and its decaying scattered correction.

Select two noncollinear values of \(q_d^2\) and two narrow nonnegative real ambient bump velocities supported at the corresponding points of the free patch, with vector directions having positive dot product with the wall normals. Their two derivatives are real-linearly independent by continuity. The two-parameter family of ambient diffeomorphisms gives a \(C^1\) complex backscatter map, by fixed-domain exterior pullback and the Dirichlet solution operator; the inverse function theorem puts a whole complex neighborhood of \(b(K)\) in \(\mathcal B_G\). This argument covers proper nested candidates touching the guard, even at a nonanalytic wall, because it needs only two movable parts in one free patch. It applies also within the class of convex solids if that free patch has positive principal curvatures, so both signs of the local shape controls remain convex. [Bilinear backscatter wall derivative](https://github.com/jma02/schiffers-problem/blob/main/Schiffer_Ansh/scratchpad/nested-contact-and-pressure.md)

## A phaseless extremum actually attained on every sufficiently small guard

There exists \(\epsilon_n>0\) such that at \(kR\le\epsilon_n\), for **every** proper pair \(K\subsetneq D\subset\overline B_R(c)\) of admissible \(C^2\) solids with connected exteriors in \(\mathbb R^n,\ n\ge2\), and every individually prescribed \(d,\omega\),
\[
                        |F_K(\omega,d)|<|F_D(\omega,d)|.
\]
Thus among the subsets of any given such guard solid \(D\), its single far-field **magnitude** at any selected receiver is the strict maximum, attained only by \(D\). No alignment of a complex measurement phase is required; independent translations of the two measured bodies do not change their magnitudes. Any nonzero nonnegative aperture integral of the intensities preserves the strict inequality.

Scale to \(k=1\) and translate the enclosing ball to the origin; this multiplies the far fields by the same known phase and positive scaling factor. Take a reporting sphere \(S_\rho\) of fixed small radius, for example \(\rho=1/16\). All fields \(U_J^e\), for \(J\subset B_\epsilon\) and real unit incidences \(e\), converge there uniformly to \(e^{ie\cdot x}\) as \(\epsilon\downarrow0\). To see uniformity, otherwise take a countersequence with \(e_j\to e\). On a fixed large truncation ball the zero-Dirichlet spaces on the shrinking solids Mosco-converge to the whole-ball space: recovery uses cutoffs at the center of vanishing \(H^1\) energy, logarithmic in dimension two. Weak limits are unrestricted. With the exact outgoing DtN on the fixed exterior sphere, the usual compactness, Gårding bound and empty-obstacle outgoing uniqueness give local convergence of the totals; interior regularity on a free annulus makes it uniform on \(S_\rho\). This needs no uniform smoothness or component count for \(J\). [Small-set variational convergence](https://github.com/jma02/schiffers-problem/blob/main/Schiffer_Ansh/scratchpad2/all-size-one-wave-near-ellipsoids.md)

Choose \(\epsilon_n\) small enough that all these traces on \(S_\rho\) are nonzero in the sector \(|\arg z|<\alpha\) for a fixed \(\rho<\alpha<\pi/8\), say \(\alpha=\pi/16\). The first Dirichlet eigenvalue of \(B_\rho\) is greater than one. Apply the Dirichlet maximum principle to the two real supporting linear functionals of this sector on \(B_\rho\setminus J\). Each projection solves \((-\Delta-1)v=0\) with zero values on \(J\) and positive outer values. The cut domain is connected: any free point has a path to \(S_\rho\) in the connected exterior, and a common free annulus connects all such paths. The strong maximum principle and Hopf's lemma place both \(U_J^e\) in the fluid and its outward-into-fluid conormal \(q_J^e\) on the wall in the same open sector.

Write \(g_{n,k}\ne0\) for the far coefficient of the free outgoing point source for \(-\Delta-k^2\). The Dirichlet boundary representation gives the exact two formulas
\[
  -\frac{F_D-F_K}{g_{n,k}}=\int_{\partial D}U_K^d\,q_D^{-\omega}\,dS,\qquad
  -\frac{F_K}{g_{n,k}}=\int_{\partial K}e^{ikd\cdot x}q_K^{-\omega}\,dS.
\]
The first uses the outgoing difference's datum \(-U_K^d\) on \(\partial D\); setting the smaller body empty gives the second with identical sign. The first integrand vanishes at shared wall points and is in \(|\arg z|<2\alpha\) elsewhere. Some relatively open \(\partial D\) patch is outside \(K\): otherwise the bounded fluid \(D\setminus K\), which is nonempty for a proper inclusion, could not escape through \(\partial D\subset K\) to the connected exterior. The second integral also lies strictly in this cone, since \(k|x|<\alpha\) after normalization. Thus both \(F_K\) and \(F_D-F_K\), up to the same nonzero factor, lie in a cone of width \(4\alpha<\pi/2\). Their real inner product is positive, proving strict magnitude ordering. This proof complements the existing complex signed or phase-aligned comparisons. [Newtonian-dimensional capacity-gap estimate](https://github.com/jma02/schiffers-problem/blob/main/Schiffer_Ansh/scratchpad/one-angle-ordered-capacity-all-dimensions.md) · [Planar relative-gap estimate](https://github.com/jma02/schiffers-problem/blob/main/Schiffer_Ansh/scratchpad/planar-ordered-point-capacity-gap.md)

In dimension at least three the phaseless ordering conclusion already appears in the [Newtonian phaseless capacity-gap theorem](https://github.com/jma02/schiffers-problem/blob/main/Schiffer_Ansh/scratchpad/one-phaseless-capacity-gap-and-forward-phase.md), including stronger explicit three-dimensional bounds. In the plane the small-guard argument above gives the order qualitatively. The existing complex relative-gap inequality gives the following quantitative planar extension. Set \(c_J=\operatorname{cap}_{\log}(J)\), \(C_J=\log(2/(kc_J))-\gamma+i\pi/2\), \(t=kR\), \(L=\log(1/t)\), and \(a_k=e^{i\pi/4}/\sqrt{8\pi k}\) in the convention \(u^s\sim e^{ikr}F/\sqrt r\). Then
\[
    \frac{|F_D(\omega,d)|-|F_K(\omega,d)|}{2\pi|a_k|}
     =\left(\frac1{|C_D|}-\frac1{|C_K|}\right)\big(1+O(tL)\big).
\]
This estimate is relative to the displayed magnitude difference even for arbitrarily small positive gaps and arbitrarily different inner/outer capacities. To prove it put \(A_J=-e^{-ik(d-\omega)\cdot c} F_J/(2\pi a_k)\), \(a=C_K^{-1}\), and \(b=C_D^{-1}-C_K^{-1}=\log(c_D/c_K)/(C_DC_K)\). The earlier [planar complex inequality including the empty-body case](https://github.com/jma02/schiffers-problem/blob/main/Schiffer_Ansh/scratchpad/planar-ordered-point-capacity-gap.md) gives \(A_K=a(1+O(tL))\) and \(\Delta=A_D-A_K=b(1+O(tL))\). Here \(c_K<c_D\le R\); the phases of \(a,b\) lie in a common fixed cone of width less than \(\pi/3\) for all sufficiently small \(t\). For each \(0\le s\le1\) their sum obeys \(|a+s b|\ge c_0(|a|+s|b|)\) for an absolute \(c_0>0\). Therefore the unit vectors in the directions of \(A_K+s\Delta\) and \(a+sb\) differ by \(O(tL)\) uniformly, with no division by a capacity gap. Differentiating their moduli in \(s\) and integrating gives
\[
 (|A_D|-|A_K|)-(|a+b|-|a|)=O(tL)|b|.
\]
The model increment \(|a+b|-|a|\ge|b|\cos(\arg b-\arg a)\) is bounded below by \(|b|/2\). This proves the claimed uniform relative estimate.

**Experiment outcome.** Translation gives an exact clearance bound from one complex aperture sample, and the first-derivative reciprocity identity gives a necessary pose condition from a backscatter intensity germ. More strongly, the two independent wall controls imply that an actually attained extremum of a complex backscatter quadrature excludes every proper subset at arbitrary \(k\). At small electrical size the exact nested Green identity proves the strict extremum for the magnitude itself, at any selected receiver. The aperture might be away from the reciprocal receiver; in that case the local backscatter submersion addresses a different scalar than the off-forward aperture test. The results concern rivals inside the stated guard.
