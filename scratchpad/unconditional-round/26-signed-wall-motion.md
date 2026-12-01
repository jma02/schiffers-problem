# A lower bound for moving two walls at a possible one-plane match

Fix \(k>0\) and two families \(D_i(t)\) of bounded sound-soft solids in \(\mathbb R^n\), \(n\ge2\), with one-sided \(C^2\) walls and connected exteriors. Each family is the image of its reference solid under ambient diffeomorphisms depending \(C^1\) on \(t\) in the \(C^2\) topology. The two families can move independently. Let \(h_i\) be the outward normal velocities at \(t=0\). Assume \(h_1\ge0,\ h_2\le0\), and that at least one inequality is strict on an open patch. Either solid may be fixed. The moving patch may be on any component, including a buried one.

Let \(A_t=S_1(t)-S_2(t)\), where \(S_i=I+F_i\) is the unitary scattering matrix and \(F_i\delta_e\) is the normalized complex far field of the plane at \(e\). For distinct reference solids, every nonempty open receiver aperture \(B\) contains a **finite** set \(P\) such that for some \(c,\tau>0\),
\[
  \max_{\omega\in P}|(A_t\delta_e)(\omega)|
     \ \ge\ c\bigl(|t|+\|A_0\delta_e\|_\infty\bigr)
 \quad\text{for every real direction }e,\quad |t|<\tau .
 \tag{1}
\]
The constants and receivers depend on the two families and the aperture. In particular, a possible match breaks at least linearly in the wall displacement even when the incident direction is freely retuned. A bound of the same form holds in \(L^2(B)\). No prior nesting or regularity of the wall intersections is required.

## The outgoing data give a transverse linear functional

Suppose \(A_0\delta_d=0\) at an incident direction \(d\). Put \(\psi=S_1(0)\delta_d=S_2(0)\delta_d=\delta_d+f\). On continuous receiver functions define the linear functional \(\ell(v)=v(d)+\int\bar f v\,d\sigma\), with probability angular measure. Since \(S_i^*\psi=\delta_d\), \(\ell(A_0g)=0\) for every angular input \(g\), including angular derivatives of point masses. The scattering matrices and their adjoints act as the identity plus a smooth kernel on distributions. Equivalently the identity for smooth inputs gives an identically zero smooth adjoint kernel row.

Write \(q_i=\partial_{\nu_i} U_i(\cdot,d)\) for the two physical wall conormals. The shape derivative \(b_d=\dot A_0\delta_d\) obeys
\[
  -\Im\ell(b_d)=c_{n,k}
    \left(\int_{\partial D_1} h_1|q_1|^2\,dS
                -\int_{\partial D_2} h_2|q_2|^2\,dS\right)>0
 \tag{2}
\]
for a positive constant fixed by the normalization. The Eulerian derivative of a total field is outgoing and has boundary value \(-h_iq_i\). Apply Green's identity to the total and its derivative on a truncated exterior. The wall contributes \(h_i|q_i|^2\) with the normal into the fluid in the wall Wronskian \(\bar U_i\partial_{\nu_i}\dot U_i-\dot U_i\partial_{\nu_i}\bar U_i\). Its integral equals the flux on the reporting sphere. At infinity the incoming part paired with an outgoing field cancels from the Wronskian. The outgoing part contributes \(2ik\) times the pairing of the two outgoing amplitudes, with a common positive normalization factor. This proves (2) first for smooth angular inputs, then for the plane by approximate point masses. Cauchy uniqueness and the nonzero incident plane prevent \(q_i\) vanishing identically on any open native patch. Pullback to bounded truncated native exteriors with an exact outgoing boundary operator gives the differentiability used here, uniformly in the incident direction and in the receiver uniform norm. Differentiating the plane boundary data in \(e\) preserves these estimates. [Kirsch's shape derivative](https://people.math.ethz.ch/~hiptmair/Seminars/SHAPECALC/Papers/KIR93.pdf) · [Shape flux and scattering normalization](../../Schiffer_Ansh/scratchpad/monotone-scattering-path.md)

The annihilation of the *entire baseline range* is important. One-sided motion on opposite solids gives a component outside that range in the receiver uniform norm, even if the plane points in a different direction at each \(t\).

## Finitely many receivers still see a linear change

In local analytic coordinates \(\xi\) at a matching direction \(d\), put \(X(\xi)=A_0\delta_{e(\xi)}\). This is analytic with values in continuous receiver functions. The real analytic scalar \(\int |X(\xi)|^2\,d\sigma\) has an isolated zero, since each fixed pair of distinct obstacles matches at only finitely many directions. The real analytic distance inequality yields an integer \(m\ge1\) with \(\|X(\xi)\|_\infty\ge c_0|\xi|^m\) near zero. One may instead use the finite receiver bound in the complex collision ideal calculation, which gives \(m\) at most half the Dirichlet multiplicity on any discrepancy chamber. [Distance inequality, Theorem 6.4](https://www.numdam.org/item/10.1007/BF02699126/) · [Fixed-pair multiplicity proof](../complex-incidence-collision-ideal.md)

Let \(p(\xi)\) be the degree-\(m\) Taylor polynomial of \(X\) and \(Y\) the complex span of its coefficients. The uniform remainder is \(O(|\xi|^{m+1})=o(\|X(\xi)\|_\infty)\). The functional \(\ell\) kills \(Y\), while (2) separates \(b_d\) from \(Y\). Consequently on \(Y+\mathbb C b_d\) the uniform norm controls \(\|y\|_\infty+|s|\) for \(y+s b_d\). All functions in this finite-dimensional space are real analytic in the receiver. Point evaluations on any open \(B\) separate them by analytic continuation, so finitely many evaluations from \(B\) give an equivalent norm. The \(L^2(B)\) norm does too.

Near \((0,d)\) expand
\[
 A_t\delta_{e(\xi)}=p(\xi)+t b_d+o\bigl(\|X(\xi)\|_\infty+|t|\bigr)
\]
in the receiver uniform norm. This follows from the Taylor estimate and the uniform first shape derivative, continuous in incidence. Norm equivalence on the finite main term and absorption of the remainder prove (1) in this neighborhood. Take the union of the receiver sets at the finitely many matching directions. Off their neighborhoods, \(A_0\delta_e\) is nonzero and analytic in the receiver. A compactness argument gives finitely many more points in \(B\) with a uniform positive lower bound there. The same proof on the aperture gives the \(L^2(B)\) assertion. If the reference solids coincide, \(A_0=0\); (2) directly gives \(b_e\ne0\) at every direction, and compactness supplies the corresponding estimate without an isolated-zero argument.

As a consequence, along a compact parameter interval on which the stated velocity sign and strictness hold at every parameter, **only finitely many parameter values can give an exact match at any real incident direction**. A limit of matching parameters has a matching direction by compactness and continuity. Estimate (1) isolates that parameter. The conclusion also holds at interval endpoints with one-sided derivatives. Unlike a common ambient deformation of both walls, independent motions here can change the topology of their intersection. No observation at a second frequency enters. [Earlier moving-chamber test and the exposed analytic patch argument](09-deformation.md)

## What cannot be concluded from this derivative

At an actual doublet match the uniform-norm witness in (2) involves a point evaluation. More precisely, if \(\ker_{L^2} A_0=0\), then \(\operatorname{Ran}_{L^2} A_0\) is dense. Indeed \(A_0^* S_1=-S_2^* A_0\), so the adjoint kernel is zero as well. At a chamber of multiplicity two the returning atom and its time reverse already exhaust the common space and force this hypothesis. [Reversal and the rank bound](22-relative-angular-cost.md)

In this case there exist common angular corrections \(h_t\to0\) in \(L^2\) for which \(\|A_t(\delta_d+h_t)\|_2=o(|t|)\). Choose \(g_j\) with \(A_0g_j\to-b_d\) in \(L^2\). Set \(h_t=tg_{j(t)}\) with \(j(t)\to\infty\) slowly enough that \(t\|g_{j(t)}\|_2\to0\). Shape differentiability in operator norm gives \((A_t-A_0)g_{j(t)}=o(1)\), proving the assertion. Uniform differentiability of the angular kernels also gives \(\|A_t-A_0\|_{L^2\to C^0}=O(|t|)\), so \(\ell(A_t(\delta_d+h_t))=t\ell(b_d)+o(|t|)\). This explains why passing from the flux identity to the \(L^2\) or finite receiver bound for an unmodified plane required the finite-dimensional analytic incidence family.

The result constrains the original prescribed-wave problem at every possible collision and gives an isolation test along genuine wall motions. It still allows an isolated collision at \(t=0\). Varying a wall is an auxiliary comparison, and neither wall has to admit another matching position.
