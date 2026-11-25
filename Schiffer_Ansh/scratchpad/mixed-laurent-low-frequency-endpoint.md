# The lower endpoint of the finite-Laurent mixed construction

The compact positive band in [the finite-Laurent all-rival result](finite-laurent-mixed-all-rivals.md) can be replaced by \(0<k\le k_2\). This applies to one fixed geometry of perturbed Laurent components, every true componentwise labeling, every incident direction, and arbitrary admissible mixed rivals. The only changes are a low-frequency containment and a normalization of the two real phases in the short critical collars. The original physical measurement at each \(k>0\) remains one complex plane-wave far-field column.

Throughout, the family of physical walls stays in a sufficiently small smooth neighborhood of one fixed collection of regular Jordan curves, with their mutual separation bounded below. The constants in the low-frequency estimates are uniform over the compact sequence of shape approximants, their limiting shape, the incident directions and the finitely many labelings. An enclosing reporting circle of radius \(R\) centered at zero stays a fixed distance from all walls. We take the fundamental solution \(iH^{(1)}_0(k|x-y|)/4\).

## 1. At least one true soft component

On the reporting circle the outgoing DtN map has constant-mode eigenvalue
\[
 \tau=\frac{kH_0^{(1)\prime}(kR)}{H_0^{(1)}(kR)}
       \sim\frac{1}{R\log k},\qquad
 \operatorname{Im}\tau=O(|\log k|^{-2}).
\]
Let \(P_0\) take circular means. If \(T_0\) has eigenvalues \(-|n|/R\), including zero at the constant, then
\[
      T_k=T_0+\tau P_0+O(k^2|\log k|).
\]
For degree \(n\ge1\) the difference is \(kH_{n-1}^{(1)}(kR)/H_n^{(1)}(kR)\). Log-convexity of \(|H_\nu^{(1)}(x)|\) in its order bounds this ratio by \(k|H_0(kR)/H_1(kR)|=O(k^2|\log k|)\), uniformly in the index. The log-convexity follows by Hölder in Nicholson's integral with the positive \(\cosh(2\nu t)\) factor. The same integral gives monotonic decrease of \(|H_n(x)|\) in positive real \(x\), used below. All remainder multiplier bounds therefore hold on fixed-order Sobolev spaces. [Nicholson integral](https://dlmf.nist.gov/10.9.E30)

Use the static truncated form \(L_0\) on the fluid in \(B_R\): its value is the Dirichlet energy minus the \(T_0\) boundary form, with zero Dirichlet trace on the soft components and free tests on the hard ones. It is uniformly coercive by the soft anchor, connectedness and the fixed-domain Poincaré inequality after pulling back nearby walls. Write
\[
 G=L_0^{-1}(1\text{ on }\partial B_R),\qquad
 P=L_0^{-1}(2d\cdot\nu\text{ on }\partial B_R),
 \quad a=\operatorname{avg}_{\partial B_R}G,\quad b=\operatorname{avg}_{\partial B_R}P .
\]
These real harmonic solutions obey the true homogeneous labels. Their exterior continuations have \(G=R\log|x|+O(1)\) and \(P=d\cdot x+O(1)\), including the free constant in each native mean. This follows from the static boundary sources and the explicit circular harmonics: the logarithm contributes normal derivative 1 at radius \(R\), and the linear field contributes \(2d\cdot\nu\) to \(\partial_\nu-T_0\).

The traveling incidence supplies \((\partial_\nu-T_k)I=-\tau+ik\,2d\cdot\nu+O(k^2|\log k|)\). The perturbed variational operator is \(L_0-\tau P_0+O(k^2|\log k|)\), where the rank-one term acts on the boundary trace. Solving this rank-one change exactly gives
\[
 U=c_kG+ikP+O(k^2|\log k|),\qquad
 c_k=\frac{-\tau(1-ikb)}{1-\tau a},\qquad
 \operatorname{Re}c_k\sim\frac1{R|\log k|},\quad
 \frac{\operatorname{Im}c_k}{\operatorname{Re}c_k}\longrightarrow0.       \tag{1}
\]
Indeed the static solution with these two source terms has the form \(A G+ikP\), with \(A-\tau(Aa+ikb)=-\tau\). Coercivity and the resolvent identity control the remainder in \(H^1\). On compact true collars the residual has homogeneous physical boundary conditions and forcing \(k^2(c_kG+ikP)\), so local elliptic estimates give the remainder in \(C^4\) there. All estimates hold also on the artificial circle, either by using a larger reporting radius for interior estimates or the smooth spherical Fourier equation. The norms required in the critical-collar proof are uniformly bounded. Thus the real physical quadratures
\[
 V_1=\frac{\operatorname{Re}U}{\operatorname{Re}c_k},\qquad
 V_2=\frac{\operatorname{Im}U-(\operatorname{Im}c_k/\operatorname{Re}c_k)\operatorname{Re}U}{k}
\]
extend continuously on collars to \(G,P\) respectively at \(k=0\). They satisfy the original homogeneous Helmholtz equation and true soft/hard labels for every \(k>0\).

On a hard wall the determinant of the static tangential trace derivatives and second normal derivatives is, up to a nonzero conformal factor and sign, the Wronskian of \(G',P'\) in physical arclength. It cannot vanish on an entire wall arc: \(G'\) cannot vanish identically there, by its Neumann trace and nonconstant logarithmic behavior. Vanishing of the Wronskian would give \(P=\alpha G+\beta\) on a nonempty smaller arc and equality of normal derivatives, hence the same relation in the physical exterior. This contradicts linear versus logarithmic growth. On a soft wall the Wronskian of the two conormals cannot vanish identically for the same Cauchy reason. The conormal of \(G\) cannot vanish on an open arc. In fact \(G>0\) in fluid: compare in a sufficiently large bounded truncation with positive outer trace from its logarithmic growth, use the harmonic mixed maximum principle, then apply the boundary point lemma at each regular soft point. On hard components \(G>0\) up to the wall by the same lemma and the zero normal derivative. This also supplies a nonvanishing phase value at every chosen hard-wall mark.

For these true labelings there is a single-valued physical phase throughout their fluid for \(k\) small. On \(r\ge L=k^{-1/2}\) the degree-zero scattered mode has modulus at most
\[
 |\operatorname{avg}_{\partial B_R}U-J_0(kR)|
 \frac{|H_0^{(1)}(kL)|}{|H_0^{(1)}(kR)|}=\tfrac12+o(1).
\]
The absolute sum of all nonzero scattered coefficients on the reporting circle is \(O(1/|\log k|+k)\) by (1) and the smooth circle traces. Multiplication by \(H_n(kr)/H_n(kR)\) does not increase the terms for \(r\ge R\). Hence the far field relative to the incident wave lies in a strict open disk of radius less than one about 1 for \(r\ge L\), and \(\operatorname{Re}U>0\) on \(r=L\) because \(kL=\sqrt k\to0\).

Inside \(B_L\), the first eigenvalue with Dirichlet data on its outer circle and the prescribed inner mixed labels is at least \(c/L^2\), uniformly over nearby shapes. One can extend any test function across each fixed smooth hole with \(\|\nabla Ev\|_2\le C\|\nabla v\|_2\): use a bounded \(H^1\) extension on a fixed connected outer collar after subtracting its average, control the difference by local Poincaré, and add the average inside. Local changes of coordinates keep the constants uniform and the extension is unchanged by the remote radius \(L\). The ball Dirichlet Poincaré inequality gives the claim. Testing with the negative part of \(\operatorname{Re}U\) now proves nonnegativity, because \(k^2<c/L^2\); strict interior positivity follows by the strong minimum principle. Its phase is in \((-\pi/2,\pi/2)\) there. It joins the exterior lifted phase on the connected reporting circle \(r=L\), after one constant multiple of \(2\pi\). This establishes the physical global phase with bounded phase on each compact set up to any soft zero wall, using the interior branch.

The usual current identity then puts every mixed equal-data rival inside the true filled obstacle. With \({\cal J}=\operatorname{Im}(\bar U\nabla U)\) and lifted phase \(\varphi\), \(\operatorname{div}(\varphi{\cal J})=|{\cal J}|^2/|U|^2\) in true fluid. Subtract its integral in the unbounded common exterior from the full true exterior, using the same outer cutoff. Current normal flux vanishes on both soft and hard exposed boundaries. At a soft component the bounded phase and \({\cal J}=O(\operatorname{dist})\) make the cutoff flux tend to zero, and \(|{\cal J}|^2/|U|^2\le|\nabla U|^2\). The same distance-cutoff proof applies to touching boundaries without assuming a Lipschitz shell. Any true exterior open set missed by common exterior would have constant physical phase, impossible by continuation and the traveling incidence. [Mixed-wall current proof](weak-hard-against-soft.md)

## 2. All true components hard

The Neumann single-layer representation on a compact smooth family of fixed separated walls gives the physical collar expansions
\[
    U=1+ik\phi+k^2\{\psi+C(k)\}+O(k^3(1+|\log k|)^2)
\]
with real \(\phi,\psi\), a spatially constant complex \(C(k)=O(1+|\log k|)\), \(\Delta\phi=0,\ \Delta\psi=-1\), and homogeneous Neumann data on every wall. Here \(\phi=d\cdot x+O(1/|x|)\) at infinity. To verify, the exterior single-layer normal operator at zero is an invertible compact perturbation of a half-identity. Null data give zero total logarithmic charge by the outer flux, hence a decaying static exterior potential, zero by Neumann uniqueness; interior Dirichlet uniqueness and the derivative jump kill the density. Its small-\(k\) operator error is \(O(k^2(1+|\log k|))\) from the small-argument Hankel expansion. Its real static inverse on the real coefficients of \(-\partial_\nu I\) gives the density \(ik\mu_1+k^2\mu_2+O(k^3(1+|\log k|))\) with \(\mu_i\) real. The first static dipole density has zero total charge, since its prescribed normal derivative \(-d\cdot\nu\) has total integral zero. The kernel \(S_k=S_0+\gamma(k)\mathbf1+O(k^2(1+|\log k|))\) on compacts supplies the expansion, with \(\gamma(k)\) the constant logarithmic and imaginary correction. Uniform \(C^4\) collar remainders follow from local boundary estimates with the displayed approximate polynomial fields and Neumann data. This also implies the elementary global bound \(\sup|U-I|\to0\): the layer with density \(O(k)\) costs at most \(C(1+|\log k|)\) uniformly over the exterior, by the local integrable logarithm and the far real-argument Hankel bound. Thus the physical phase relative to \(I\) lifts everywhere; the same current containment applies.

Fix a reporting point \(p_0\) in free fluid and put \(c=\operatorname{Re}U(p_0)\). Use the two bounded phases
\[
       V_1=\operatorname{Im}U/k,\qquad
       V_2=(\operatorname{Re}U-c)/k^2 .
\]
They tend in physical collar \(C^4\) to \(\phi,\psi-\psi(p_0)\). Neumann data are unaffected by the subtraction. In log coordinates the second equation has potential source \(|tf'_m|^2(k^2 V_2+c)\); the first retains the original \(k^2|tf'_m|^2V_1\). In particular \(c\to1\). On a hard candidate the normalized gradients are tangent just as the original ones. For ruling out a soft first hit use \(\operatorname{Re}U=c+k^2V_2>0\) throughout a sufficiently short critical collar at small \(k\), by the uniform boundedness obtained below.

The limiting hard-wall determinant in physical arclength is, up to sign,
\[
       j=\phi'+\phi'\psi''-\psi'\phi'' .
\]
It is not identically zero on **any** component, regardless of the direction. To see this, double the analytic compactified exterior across its \(N\) Jordan walls. This compact Riemann surface has genus \(N-1\) by doubling the Euler characteristic. The holomorphic differential \(2\partial\phi\) takes real values on wall tangents by the Neumann condition. Schwarz reflection in analytic wall charts extends it to a meromorphic differential on the double. Its only poles are two double poles, one at each copy of infinity, because of the nonconstant incident linear term and the decaying static perturbation. Its total zero multiplicity is therefore \(2(N-1)-2+4=2N\), by the degree of the canonical divisor. Every wall trace of \(\phi\) is nonconstant by Neumann Cauchy uniqueness. Its periodic maximum and minimum supply two distinct stationary points of that trace, which are zeros of this differential since the normal derivative also vanishes. The count leaves exactly two simple zeros on every wall. At such a point, an identically vanishing \(j\) would force \(\psi'=0\). On a punctured arclength interval next to it the same equation gives \((\psi'/\phi')'=-1/\phi'\). The left-hand side remains bounded at the simple zero because the numerator also vanishes there and both traces are smooth. The right-hand side has a pole. This contradiction proves the required mark.

## 3. Incorporating zero into the normalized collar estimates

For labelings with a soft component, apply the hard or soft Fourier collar proof separately to \(V_1,V_2\) from Section 1. These have the homogeneous physical data, uniform \(C^4\) compact convergence, and two independent static profiles just proved. On inward soft paths their vector of values is nonzero by the conormal test. On hard paths its value can be kept nonzero near the mark by positivity of \(G\). All bounded old-parameter estimates and the single surviving oscillatory cross term apply with the normalized phase in place of the original phase. At \(k=0\) the metric potential vanishes, and the nonzero static Wronskians give the rank test. For the all-hard system of Section 2 the bounded inhomogeneity \(c|tf_m'|^2\) is estimated by exactly the same weighted potential majorants. In the expression for the second normalized \(Y_u/u\), the formerly multiplicative factor \(k^2 b_2\) becomes \(k^2 b_2+c\), where \(b_2\) is the wall trace of \(V_2\). The hard graph test samples a longitude with \(\operatorname{Re}(\bar A e^{-im\theta})=0\), so also this full forcing gives precisely the usual second normal derivative there at \(k=0\). For sign and scale, the static determinant in the variable \(\theta\) is \(|A|^3 j\), up to reversing the order of the two quadratures. In both cases the normalizing real transformations of the two gradients are invertible at every \(k>0\).

The proofs of the fixed-strip Fourier estimates need uniform weighted control of the *base* traces in a sufficiently short fixed angular strip at each Laurent base. This follows from the reflected Green argument also at \(k=0\); in the pure-hard case the additional fixed finite-band source has all the required weights. The physical expansions give unweighted \(C^4\) convergence to these profiles including the shape parameters, and Fourier tail and low-mode arguments are then uniform on compact \([0,k_*]\times S^1\) for the normalized fields. For each fixed base truncate the original analytic reference sufficiently accurately, then choose the high order sufficiently large by the same diagonal construction as in the positive-band proof. Static marks exist for the analytic limiting reference in every direction, persist under its approximations, and a finite parameter cover gives uniform local margins for sufficiently small \(k\). Positive frequencies in the remaining compact band use the physical exterior tests and satellite argument of the preceding note. For all sufficiently small \(k\) the current argument here puts the whole rival inside, so that no separate uniform control of its far orbit or unattached satellites as \(k\downarrow0\) is needed. The analytic local contact test remains valid at every actual \(k>0\).

**Outcome.** Low-frequency two-dimensional logarithms require a rank-one subtraction when any soft component is present. The pure Neumann case instead keeps the real second static corrector and its inhomogeneous constant source. These normalizations ensure the inward critical-wall tests still distinguish every positive frequency up to the prescribed cutoff. The constants controlling the final degrees and the cutoff-dependent approximation remain existential.
