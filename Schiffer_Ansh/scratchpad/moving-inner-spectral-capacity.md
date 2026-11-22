# Finite frequency increments of a moving inner soft rival

Fix a bounded true soft solid (D) with smooth boundary and one traveling incidence (d). A strict inner rival (K\Subset D^\circ) at (k) gives a shell (\Omega_K=D^\circ\setminus K) with Dirichlet eigenvalue (k^2) of multiplicity at least two. The real and imaginary physical fields supply two independent shell eigenfunctions. An analytic branch of inner rivals is a family of actual equal-column generators at the corresponding individual frequencies. Earlier work supplies the signed infinitesimal Hadamard matrix and a convex Hausdorff modulus. The following finite comparison needs neither convexity nor a differentiable branch. [Signed shell matrix](analytic-collision-paths.md) and [convex frequency estimate](nested-frequency-core-interpolation.md)

## Experiment 1. Two independent positive capacities in a finite frequency step

Let (K,L\Subset D^\circ) be actual inner rivals at (k_1<k_2), without assuming either material inclusion. In the fixed Hilbert space (H^1_0(D^\circ)), use the real energy inner product (E(u,v)=\int\nabla u\cdot\nabla v). Let (V_K,V_L,V_{K\cup L}) be the zero-extended Dirichlet form spaces of the three shells, and (P) the energy projection onto (V_{K\cup L}\subset V_K). Let (H\subset V_K) be the span of *all* its shell modes up to and including (k_1^2). On an energy-orthonormal basis (\phi_i) of (H), form the positive matrix
\[
     C_{ij}=E((1-P)\phi_i,(1-P)\phi_j).
\]
The projected difference is the minimum-energy function in (V_K) matching (\phi_i) quasi-everywhere on the newly occupied (L\setminus K); it is harmonic on the remaining shell. Old material released by (L) makes no contribution to this matrix. The observation being used is still one column at each individual frequency, and the static projection is a necessary audit of a proposed branch.

Set (m=\dim H=N_{\Omega_K}^{\le}(k_1^2)), (r=N_{\Omega_L}^{<}(k_2^2)). Then at least (m-r) eigenvalues of (C), whenever this number is positive, satisfy
\[
                            \lambda(C)\ge 1-(k_1/k_2)^2.
\]
Indeed let (H'\subset H) be the spectral subspace of (C) with eigenvalues strictly below (\eta=1-(k_1/k_2)^2). Every singular value of (P|_{H'}:H'\to PH') is greater than (\sqrt{1-\eta}). Its adjoint, the energy projection from (PH') back onto (H'), has the same smallest singular value. Thus for any (v\in PH'\setminus\{0\}), its energy projection (Q_Hv) onto all low modes has (\|Q_H v\|_E^2>(1-\eta)\|v\|_E^2). Expansion of (v\in V_K) in the energy-normalized Dirichlet basis gives
\[
             \|v\|_2^2\ge \|Q_H v\|_E^2/k_1^2
                             >\|v\|_E^2/k_2^2 .
\]
As (PH'\subset V_L), the strict min–max principle gives (\dim H'=\dim PH'\le r). This proves the claimed rank bound, including at eigenvalue crossings.

In particular, at any two points of a physical branch with the same number of lower shell eigenvalues there are at least **two** independent positive capacities of this explicit minimum size. On a bounded band there are finitely many possible counts, uniformly in the rival, by enclosing-domain min–max. This conclusion is stronger than a qualitative nonzero shape velocity and works at separated frequencies, for rough candidate shapes with meaningful variational Dirichlet spaces and under arbitrary simultaneous loss of old material.

At a smooth (C^1)-in-parameter graph increment with signed normal height (t h+o(t)) in (C^1), the capacity matrix at its initial material has first variation
\[
           C_{ij}=t\int_{\partial K} h_+\,\partial_\nu\phi_i\,
                                 \partial_\nu\phi_j\,dS+o(t).
\]
On the added thin layer the minimizing function is (\phi_i), giving that contribution by tubular coordinates. An explicit admissible extension from the outer layer surface has energy (O(t^2)) away from it: hold (\phi_i(p+s_+(p)\nu)) constant along the remaining short normal fibers, times a fixed smooth cutoff, where (s_+) is the positive part of the actual graph height. That boundary trace and its weak tangential derivatives are (O(t)), since (\phi_i=0) at the original wall and (s_+=O(t)) in Lipschitz norm. Polarization proves the matrix expansion. The finite theorem uses no infinitesimal asymptotic premise.

**What worked.** Principal angles compare the initial low eigenspace to the new static Dirichlet constraint with exact dimensionless threshold. Simultaneous removals cannot substitute for the required positive additions. **Where it stops.** Positive capacitary motion is consistent with an inner obstacle expanding as frequency increases; these inequalities alone do not exclude an uninterrupted branch in that direction.

## Experiment 2. Bound outward speed using the local width of a normal collar

For a smooth current inner material (K) set (s(p)=\operatorname{dist}(p,\overline{\operatorname{Med}(\partial K)}\cup\partial D)) on its wall. Use both sides of the full boundary in defining the medial axis (points with multiple nearest wall points) and its closure. Thus the local feature size is capped by the clearance to the outer true wall. It is positive and 1-Lipschitz on the compact embedded smooth wall. Principal curvatures at (p) have absolute value at most (1/s(p)) and the normal segment of length strictly below (s(p)) has nearest point (p).

There is a compactly supported global Lipschitz vector field (X) vanishing around \(\partial D\), equal to \(s\nu_K\) on the inner wall, with \(\|DX\|_{\mathrm{op},\infty}\le8\). In the normal chart (x=p+t\nu(p)) use
\[
             X(x)=s(p)(1-4|t|/s(p))_+\,\nu(p),
\]
setting it to zero away from the chart. On its support the projection derivative has norm at most (4/3) by the ordinary tubular formula, and (\|D(\nu\circ\pi)\|\le4/(3s(p))). The scalar factor is simply ((s(p)-4|t|)_+); the product rule bounds the derivative by (4/3+4+4/3<8). There is no mismatch at the edge of the tube, and the support stays a positive distance from the outer wall by compactness and the clearance cap. Smooth approximation or direct Lipschitz integration gives the same multiplier identity.

For any real shell Dirichlet eigenfunction (u) of frequency (k), the Rellich identity with this multiplier yields
\[
          \int_{\partial K}s|\partial_\nu u|^2
                 \le 16(n+1) k^2\int_{\Omega_K}|u|^2 .
\]
Indeed the interior terms are bounded by (2\|DX\|\int|\nabla u|^2+\|\operatorname{div}X\|(\int|\nabla u|^2+k^2\int u^2)), with (|\operatorname{div}X|\le8n). The outer boundary contribution is zero and the sign from the inner shell normal is immaterial after absolute values. On an increasing-frequency analytic branch, the physical shell Hadamard identity has (\int_{\partial K} h(\partial_\nu u)^2=2k\int_{\Omega_K}u^2) for each physical real quadrature (u), where (h) is the actual velocity along the *outward material* normal. Consequently
\[
        \max_{p\in\partial K}\frac{h_+(p)}{s(p)}
                 \ge\frac{1}{8(n+1)k}.
\]
Integrating over any compact increasing-frequency segment gives the lower bound (\log(k_2/k_1)/(8(n+1))) for the corresponding integral of that maximum. A sharper constant in this estimate is possible. Unlike a single global reach, (s(p)) is evaluated at each actual site of possible outward movement; a remote thin neck cannot shrink all the weights.

There is a direct finite version. For (0<\alpha<1/8), (I+\alpha X) is a global bi-Lipschitz diffeomorphism in the Lipschitz sense, fixing the outer wall. Its image (K^+\) is exactly (K) with the added normal layer (0\le t\le\alpha s(p)): normal fibers remain on the same line and the scalar fiber map is strictly increasing. If all newly occupied (L\setminus K) lies in this layer, (\Omega_{K^+}\subseteq\Omega_L). The singular values of the map lie in ([1-8\alpha,1+8\alpha]). Under pullback the gradient form is at most ((1+8\alpha)^{n-1}/(1-8\alpha)) times its original value (multiply the other (n-1) singular values and divide by the chosen one), while the mass form is at least ((1-8\alpha)^n) times its original value. Therefore for every index (j),
\[
 \lambda_j(\Omega_L)\le\frac{(1+8\alpha)^{n-1}}{(1-8\alpha)^{n+1}}\,
                              \lambda_j(\Omega_K).
\]
Whenever (N_{\Omega_K}^{\le}(k_1^2)>N_{\Omega_L}^{<}(k_2^2)), this forces the same upper bound for ((k_2/k_1)^2). The later material can have arbitrary topology and need not be a graph over the earlier one. A finite-band geometric exclusion follows by computing the right side at the trial positive excursion.

**What worked.** Either some material advances by a definite fraction of its local collar width, or the shell loses enough spectral indices to account for the frequency step. The estimate does not require an outer star-shaped reference or uniform curvature across the branch. **Where it stops.** An inner neck can shrink and permit small absolute travel. The local scaling displays, rather than excludes, that possibility.

## Experiment 3. A moving translation frame and an observable global drift bound

Now use information specific to the fixed traveling incident wave. With solid-outward normals put
\[
 P_D(k)=\int_{\partial D}\nu_D|\partial_{\nu_D}U_D(k)|^2\,dS .
\]
At a nested collision this equals the same integral on (\partial K(k)), by the translational flux identity in the shell. It is obtained from the true outer Cauchy data; its component along (d) is strictly negative by the plane-wave momentum identity. For a fixed analytic true (D) and compact positive frequency band choose a uniformly cleared inner collar (T\subset D^\circ) for every strict rival, in the joint analytic continuation region of (U_D(k)). Then
\[
         m_D(k)=\int_T |U_D(k)|^2>0
\]
is continuous and known from the true continuation. The shell mass (M(k)=\int_{\Omega_{K(k)}}|U|^2) is at least (m_D(k)) because physical continuation agrees in that collar. [Momentum and stress](stress.md) and [uniform clearance](nested-frequency-core-interpolation.md)

Suppose (K(k)-c(k)) is nonincreasing by inclusion in a translating frame with differentiable (c(k)). Its physical normal velocity obeys (h\le c'\cdot\nu). Hence the exact Hadamard identity summed for the two physical phases gives
\[
                         2k m_D(k)\le 2k M(k)\le c'(k)\cdot P_D(k).
\]
In particular a shrinking shape in any forward-moving frame (c'=v d, v\ge0), cannot be a branch even locally. The statement allows arbitrary unrelated inward motions of its different material patches. If (c'=v d) with any sign, (v<0) throughout and the width of (D) gives the necessary finite-interval inequality
\[
       \int_a^b \frac{2k m_D(k)}{-d\cdot P_D(k)}\,dk\le
                                     h_D(d)+h_D(-d).
\]
Indeed a point of the last comoving solid is in every earlier one, so its translated trajectory stays in (D) and its axial travel is bounded by the width.

Even without prescribing any path or direction for (c), write (n(k)=P_D(k)/|P_D(k)|) and choose one terminal comoving point (y_*) as above. Then (y(k)=y_*+c(k)\in D) on ([a,b]). Divide the pressure inequality by (|P_D|), integrate and differentiate (y\cdot n) to obtain the observable necessary condition
\[
 \mathcal E_{ab}:=\int_a^b \frac{2k m_D(k)}{|P_D(k)|}\,dk
 \ \le\ h_D(n(b))+h_D(-n(a))+\int_a^b h_D(-n'(k))\,dk=:\mathcal W_{ab}.
\]
The right side is translation invariant because the three vector increments sum to zero. If (D) fits in a radius-(R) ball it is at most (R(2+\operatorname{TV}n)). When the force direction is fixed the sharper bound is exactly the width in that direction. Multiplication by an arbitrary positive (C^1) weight before integration also holds; here the weight (1/|P_D|) eliminates amplitude variation.

There is an unconditional version quantifying genuine expansion after arbitrary translation. For any differentiable frame (c), let
\[
 \varepsilon=\sup_{a\le k\le b,\,p\in\partial K(k)}
          \frac{k(h(k,p)-c'(k)\cdot\nu)_+}{s(p)} .
\]
The weighted Rellich estimate in Experiment 2 gives
\[
 c'\cdot P_D\ge 2k M(k)[1-8(n_{\rm dim}+1)\varepsilon],
\]
where (n_{\rm dim}) denotes spatial dimension here to distinguish it from the unit force direction (n(k)). If (8(n_{\rm dim}+1)\varepsilon<1), replace (M\) by (m_D). The maximal positive normal speed in the comoving frame is at most (\operatorname{diam}(D)\varepsilon/k). Over a time interval a compact smoothly moving solid can enlarge only by the outer parallel offset of the integral of its maximal positive normal speed. One elementary justification compares the signed-distance functions near their zero sets with the outward offsets of the earlier solid, or bounds the upper Dini derivative of the distance of the later set from the earlier one at an exterior maximizing support ball. Equivalently the space-time region is a subsolution for outward Eikonal propagation at this uniform speed. Thus each terminal comoving point, translated back to any earlier time (k), lies within (\operatorname{diam}(D)\varepsilon\log(b/a)) of (D). Repeating the integration argument gives
\[
 (1-8(n_{\rm dim}+1)\varepsilon)\mathcal E_{ab}
 \le \mathcal W_{ab}+\operatorname{diam}(D)\varepsilon\log(b/a)
                                     (2+\operatorname{TV}n).
\]
In particular if (\mathcal E_{ab}>\mathcal W_{ab}), every translating frame incurs a scale-normalized positive expansion of at least their difference divided by (8(n_{\rm dim}+1)\mathcal E_{ab}+\operatorname{diam}(D)\log(b/a)(2+\operatorname{TV}n)). This last bound remains true when the preliminary smallness assumption fails, since the displayed ratio is smaller than (1/[8(n_{\rm dim}+1)]).

**What worked.** Single-plane-wave drag fixes a sign and a direction, so the physical eigenvalue increase cannot be paid for by a forward translation or by unlimited drift in a bounded true obstacle. **Where it stops.** A wave can exert nonzero transverse force, and the data inequality need not fail on a proposed interval. Geometry-free positivity of unweighted volume growth does not follow.

## Experiment 4. Rotations cannot run into a zero of the measured torque

Let (g_s) be a fixed one-parameter group of Euclidean isometries, with Killing field (X). Suppose (g_{-\theta(k)}K(k)) is nonincreasing by inclusion as (k) increases. This allows arbitrary comoving shrinkage. The shell flux for the Killing field gives the same measured scalar work on either wall,
\[
 W_D(k)=\int_{\partial D}X\cdot\nu_D |\partial_\nu U_D(k)|^2\,dS.
\]
It is real analytic in (k>0), by ordinary exterior parameter dependence on the fixed wall. The velocity bound (h\le\theta'X\cdot\nu_K) and the physical Hadamard formula give
\[
                  2k m_D(k)\le\theta'(k)W_D(k).
\]
Thus (W_D) is nonzero, has fixed sign on a connected branch interval, and the group parameter is strictly monotone. On ([a,b]) it must travel at least (\int_a^b2k m_D/|W_D|\,dk).

If the Killing field has a translation component along the kernel of its skew linear part, each tracked terminal material point travels at constant axial distance per unit group parameter. Its axial travel cannot exceed the corresponding width of (D). This bounds the full change in (	heta) independently of the deformation or of the unknown tracked point. For a periodic rotation of period (T), at each complete turn the physical material is again a subset of the prior material at the same pose. For increasing frequencies (k_0<\cdots<k_j) at these repeated poses, (N^<_{\Omega_{K(k_{i+1})}}(k_{i+1}^2)\ge N^{\le}_{\Omega_{K(k_i)}}(k_i^2)\ge N^<_{\Omega_{K(k_i)}}(k_i^2)+2). The initial shell has at least one lower eigenvalue. Consequently
\[
  |\theta(b)-\theta(a)|<
    T\left[1+\left\lfloor\frac{N_{D^\circ}^{\le}(b^2)-3}{2}\right\rfloor\right]
\]
on any such physical branch. In dimension two every nontranslational Killing field is a rotation about a fixed center. In dimension three the alternatives are rotation, translation and rotation with nonzero axial drift.

These estimates exclude even a *one-sided approach* to a positive finite zero (k_*) of the measured work by such a branch. The known collar supplies (m_D(k)\ge m_0>0) on the closed band. The integral of (1/|W_D|) diverges at any positive zero of an analytic nonidentically-zero (W_D). The width or full-turn index budget stays finite. If (W_D\equiv0), the branch is already impossible at every parameter. For example any reflection-symmetric planar true obstacle illuminated along its symmetry line has zero torque about each center on that line by reflection; this excludes the indicated rotating-and-shrinking branches even when the true geometry has no continuous rotational symmetry.

The endpoint exclusion also covers irrational higher-dimensional compact rotations without a finite period. Otherwise (|\theta(k)|\to\infty) as (k\uparrow k_*). Fix any earlier (k_0). By recurrence of a one-parameter subgroup of a compact orthogonal group choose (k_j\uparrow k_*) with (g_{\theta(k_j)}g_{-\theta(k_0)}\to I). For example approximate multiples of the finitely many angular speeds simultaneously modulo (2\pi) by the pigeonhole principle. Monotonicity in the moving frame gives (K(k_j)\subseteq g_{\theta(k_j)}g_{-\theta(k_0)}K(k_0)). A near-identity rigid motion of this fixed material extends by a cutoff to a bi-Lipschitz map fixing the outer wall and tending to the identity in (W^{1,\infty}). The shell eigenvalues of the latter enclosing material tend to those at (k_0), so for all large (j) the strict lower index of the actual shell increases by at least two, since (k_*^2>k_0^2). Repeat from such a later (k_j) a finite number of times to contradict the finite upper index (N_{D^\circ}^{\le}(k_*^2)). For a lower-end approach take a sequence of earlier parameters with the same near-return relative to a fixed later one; the same index comparison, or the finite backward recursion decreasing the strict index by at least two at each step, gives the contradiction. No regular material limit is used.

There is a related endpoint constraint for an arbitrary continuous rigid pose (g(k)) in a compact set, assuming only (g(k)^{-1}K(k)) nonincreasing. At an upper endpoint (b), put (r_*=\liminf_{k\uparrow b}N^<_{\Omega_{K(k)}}(k^2)) and let (G_*) be the cluster poses along that minimal index. For all sufficiently late (k), the strict index at (k) is at least (r_*). Fix (g_*\in G_*), and compare to (K(k_j)\subseteq g(k_j)g(k)^{-1}K(k)) at such a subsequence. When the poses are close, a near-identity rigid cutoff has derivative distortion (O(\|g(k_j)-g(k)\|)) with a common constant: a fixed cutoff can be taken identically one on the common cleared inner region and zero outside (D). Min–max at index (r_*+1) gives (b^2\le (1+C\|g_*-g(k)\|)k^2). On a compact set poses that are not close already have a fixed positive separation. Thus (\operatorname{dist}(g(k),G_*)\ge c(b-k)) for late (k), without any uniform reach or curvature of the inner body.

**What worked.** The signed work supplies a required elapsed rigid parameter, whereas bounded translation travel or repeated spectral-index losses supply an independent budget. Their incompatibility gives a finite-end obstruction under a measurable condition. **Where it stops.** A general deforming analytic branch need not be decreasing in any rigidly moving frame. That is a substantive hypothesis, not a consequence of the eigenvalue identity.

## Experiment 5. The frequency as a function of position

Take a jointly analytic continuation of the true field (U(k,x)) in real space and positive frequency on a fixed sheet. Suppose a moving common zero wall sweeps out an open spatial set, initially with nonzero normal speed and nonzero complex conormal. Write (k=\kappa(x)) for its passage frequency. The inverse function theorem gives a real analytic function locally, and (U(\kappa(x),x)=0). The conclusions below also hold across any point where this graph continues analytically with (B=U_k(\kappa(x),x)\ne0). Such a continuation is locally unique by applying the implicit function theorem to a real quadrature with nonzero frequency derivative. Vanishing of the other quadrature persists on its connected real analytic graph.

All partial derivatives of (U) in the following equations precede substitution of the graph. At the graph, (\Delta_x U=-\kappa^2 U=0), so differentiating the identity twice gives
\[
 B\Delta\kappa+2\nabla_x U_k\cdot\nabla\kappa+U_{kk}|\nabla\kappa|^2=0.
\]
Taking the real part after multiplying by (\bar B/|B|^2) writes this as (\Delta\kappa+b(x)\cdot\nabla\kappa=0) with analytic real drift. In particular there are no nonconstant interior extrema. At a critical point the lowest nonconstant Taylor term is homogeneous harmonic. In the plane it has degree (m\ge2) and is a rotated multiple of (\mathop{\rm Re}(x_1+ix_2)^m). The gradient has no other local zeros and has index (1-m), by comparison on a small circle with this leading gradient.

There is a finite global index budget on a single-valued sheet. Let (A) be a compact connected planar region with (h) holes on which the frequency graph is analytic, (B\ne0), each boundary component is a constant level, and its gradient is nonzero there. The outer oriented boundary degree of the gradient is (+1), and each inner contribution is (-1). The gradient is normal with constant sign on each component, which does not change its turning number. Therefore
\[
                \sum_{p\in A^\circ\,:\,\nabla\kappa(p)=0}(m_p-1)=h-1.
\]
The sum is finite by compactness and isolatedness. There is no such nonconstant filled sheet with (h=0). An annular sheet has no critical level at all. On a region with (h\ge2), every simple level-set pinch consumes one unit of the budget. The boundary-gradient condition follows from the Hopf lemma if every boundary component carries either the global minimum or the global maximum of the nonconstant graph. More generally, the maximum principle already excludes a single closed level enclosing a domain on which the same scalar graph extends continuously to the boundary with nonvanishing frequency derivative throughout its interior.

For a practical sufficient test it suffices to select one real quadrature (f) on the filled trial region (J). If for every (x\in\bar J) its two endpoint values at (a<b) have opposite signs with common orientation, and (f_k) has a fixed strict sign on ([a,b]\times\bar J), its unique root (\kappa(x)) is an elliptic graph there. Any zero boundary at one (k_0\in(a,b)) forces (\kappa\equiv k_0) inside by the maximum principle, and hence (f(k_0,\cdot)=0) on an open set, contradicting spatial unique continuation for a physical plane-wave quadrature on the continued sheet. This uses a specified true obstacle's frequency family. A single measured frequency alone does not provide the required frequency derivatives. Locally, if closed levels shrink to a point and the field family continues jointly across that space–frequency endpoint, necessarily **both real components of (U_k) vanish there**: a quadrature with nonzero derivative otherwise supplies a full scalar-root ball by the implicit function theorem, and a sufficiently small closed level bounds a region in this ball.

The equation also gives an exact quantitative law. Write (U_{kk}=C) on the graph. Since (\nabla B=\nabla_x U_k+C\nabla\kappa),
\[
       \operatorname{div}(|B|^2\nabla\kappa)
                  =\mathop{\rm Re}(\bar B C)|\nabla\kappa|^2 .
\]
Take a smooth compact slab swept exactly once by the entire boundary of a monotonically expanding material (K(k)), with positive normal speed (h) throughout. If (q) denotes the conormal taken outward from the material, (B=-h q) and (|\nabla\kappa|=1/h). The level flux
\[
 \Phi(k)=\int_{\kappa=k}|B|^2|\nabla\kappa|\,dS
        =\int_{\partial K(k)}h|q|^2\,dS=2kM(k),
 \qquad M(k)=\int_{D^\circ\setminus K(k)}|U(k)|^2 .
\]
Therefore the divergence theorem and coarea yield
\[
  (\log(2kM(k)))'=
    \frac{1}{\Phi(k)}\int_{\kappa=k}
          \mathop{\rm Re}(C/B)\,|B|^2|\nabla\kappa|\,dS .
\]
The quotient formulation assumes (B\ne0); the undivided flux identity is regular at conormal zeros whenever the geometry of the frequency graph remains regular. The logarithmic mass change over any interval lies between the integrals of the minimum and maximum of (\mathop{\rm Re}(U_{kk}/U_k)) on the passing walls. In particular a finite-band divergence of the physical shell mass requires a nonintegrable positive supremum. The imaginary equation independently gives (d\arg B/dk=\tfrac12\mathop{\rm Im}(C/B)) along the gradient trajectories (x'(k)=\nabla\kappa/|\nabla\kappa|^2). The signed real flux derivative can also be checked directly from the Wronskian with (U_{kk}). The differentiated Helmholtz equation has source (-4kU_k-2U), the outer wall has (U_{kk}=0), and differentiation of the shell mass has no boundary term. This gives ((2kM)'=-\mathop{\rm Re}\int_{\partial K}\bar q U_{kk}), including when (h) changes sign.

**What worked.** A compact wall requires a defect of the scalar frequency root in its filled interior, and a finite planar region where the root is regular admits only the specified number of saddle pinches. The mass transport law gives the precise wall-weighted second frequency derivative. **Where it stops.** Multiple passage frequencies, zeros of (U_k), and an uncontinued inner field can all prevent global filling. A general competitor branch can have zero or sign-changing normal speed, so a global single-valued passage graph need not even exist on the swept set.

## Experiment 6. A radial doublet can end at a regular limiting field

Let (D) be a planar disk of radius (R) and take the local Helmholtz family on (0<r\le R)
\[
 U(k,r,\theta)=e^{im\theta}[J_m(kr)Y_m(kR)-Y_m(kr)J_m(kR)],\qquad m\ge1 .
\]
Both phases are independent and the outer trace vanishes for every (k). Let (k_*R) be a positive zero of (J_m). Near (r=0), (J_m(kr)/Y_m(kr)=-c(k)r^{2m}(1+o(1))), (c(k)>0); the same ratio at (r=R) has derivative (-2/(\pi kY_m(kR)^2)<0). It follows by monotonicity in the radius before the first zero of (Y_m) and continuity that the equation of ratios has, for (k>k_*) just above (k_*), a unique small-radius root
\[
                r(k)\sim C_*(k-k_*)^{1/(2m)},\qquad C_*>0 .
\]
At each positive (r(k)) the radial root is simple, hence gives an analytic strictly expanding inner branch locally. Its strict velocity sign also follows from the Wronskian formula or the positive shell Hadamard identity. It collapses at finite (k_*), with limiting field proportional to (e^{im\theta}J_m(k_*r)), regular even at the center. The joint family still carries (Y_m(kr)) with a nonzero coefficient at neighboring frequencies, so joint continuation through the endpoint fails, and the physical form (U_k) there is singular. The exterior extension of this separated standing-wave model has no prescribed incoming traveling plane. It shows why the moving-shell equation, both real phases, the Hadamard balance, and regularity of the **one limiting field** cannot exclude a collapse by themselves.

**Independent check.** The two-space min–max argument in Experiment 1 and both one-sided spectral recursions in Experiment 4 were reviewed independently by the finite-to-one agent.

## Experiment 7. No extrema of a frequency graph, including degenerate roots

Fix a nontrivial real quadrature $f(k,x)$ of the physical field on a joint analytic continuation chart. At each frequency in question, its spatial germ is nontrivial. On a joint analytic passage graph $f(\kappa(x),x)=0$, analytic division by the monic linear frequency factor gives $f(s,x)=(s-\kappa(x))A(s,x)$. At $p$ put $t=\kappa(p)$. If $\kappa$ is nonconstant, its leading nonconstant homogeneous term $P_m$ at $p$ divides the leading spatial homogeneous term $H_N$ of $f(t,\cdot)$. The latter is harmonic by Helmholtz. A homogeneous harmonic polynomial of degree $N$ cannot have a nonconstant real divisor of one sign: writing $H_N=P_m Q$, spherical-harmonic orthogonality gives $\int_{S^{n-1}} H_N Q=0$ since $Q$ has degree $N-m<N$, whereas $\int P_mQ^2$ would have a strict sign. Therefore $\kappa-t$ has both signs near $p$, including when its implicit frequency derivative vanishes.

In two dimensions $H_N$ is a product of $N$ distinct equally spaced real lines. Its divisor $P_m$ is the product of $m$ distinct lines chosen from these. Thus $|\nabla\kappa(x)|$ is comparable to $|x-p|^{m-1}$ near $p$ and its index is $1-m$. Indeed on the unit circle the gradient of the homogeneous term is $e^{i\theta}(mP+iP')$, in complex-vector notation with $P=P_m(\cos\theta,\sin\theta)$. The second factor passes through the positive imaginary ray exactly $m$ times, each with a negative angular derivative at a simple root of $P$. This removes the assumption $B\ne0$ from the entire planar index budget of Experiment 5. For two independent real quadratures every selected line must divide both leading harmonics. If one phase is chosen to annihilate the leading angular coefficient of the other, giving distinct orders $N,L$, there are at most $\gcd(N,L)$ common unoriented tangent lines. Two independent leading harmonics of the same order have no common line. Thus a pinch requires a suitable multiple spatial zero on that actual field sheet.

Even a **merely continuous** frequency selection satisfies the weak maximum and minimum principles in all dimensions. Suppose on a bounded domain $A$ compactly contained in the chart its interior maximum $t$ exceeds the boundary maximum. For $s<t$ close to $t$, the open nonempty set $E_s=\{\kappa>s\}$ is relatively compact inside $A$, with $f(s)=0$ on its boundary. The restriction of $f(s)$ to each component is a nonzero Dirichlet eigenfunction of eigenvalue $s^2$. Zero boundary values suffice for $H^1_0$ membership even for a rough component: the positive and negative parts truncated by a positive threshold are compactly supported inside, then let the threshold decrease to zero. The Faber–Krahn inequality gives a fixed positive volume lower bound. For the two physical phases the eigenspace has dimension at least two on each component by spatial unique continuation. The two-domain bound follows by choosing a sign-changing eigenfunction and applying Faber–Krahn to both signs. Yet $|E_s|\to|\{\kappa=t\}|=0$ since the latter set lies in the zero set of the nontrivial real analytic $f(t,\cdot)$. Minimum levels are treated by reversing the inequalities. Joint continuity near the graph and spatial Helmholtz regularity suffice here; the field does not have to be defined on the entire frequency cylinder if its chart contains a neighborhood of the graph.

## Experiment 8. Quantitative strong maximum principle for continuous selections

For a *jointly analytic* Helmholtz family in every dimension there are no local extrema, including a nonisolated ridge at which the weak principle alone does not rule out an extremum. There is a quantitative estimate. Put $t=\kappa(p)$, and let $m\ge1$ be the spatial vanishing order of one real quadrature $f(t,\cdot)$ at $p$. For each sufficiently small $r$, both one-sided finite oscillations of $\kappa$ in $\bar B_r(p)$ are at least
$$
                 c_p r^m/|\log r|^{mn}.
$$
The constants refer to the given local analytic family and spatial point. The graph need only be single-valued and continuous. Take a fixed compact product chart about $(t,p)$ and shrink the ball as necessary.

Here are the estimates for the upward oscillation. Assume $\max_{B_r}\kappa\le t+\delta$, take $s=t-\delta$, and write $E=\{x\in B_r:\kappa(x)>s\}$. For $x\in E$, the mean value theorem in frequency gives $|f(t,x)|\le C\delta$. Choose a direction $v$ with $|\partial_v^m f(t,x)|\ge c>0$ on a fixed ball. A one-dimensional function with its $m$th derivative bounded away from zero has sublevel measure $|\{|g|\le C\delta\}|\le C'\delta^{1/m}$. For instance choose $m+1$ sublevel points separated by at least a fixed fraction of the sublevel measure divided by $m+1$, and apply the divided-difference mean value theorem. Slicing the ball by lines gives
$$
                    \mu=|E|\le C r^{n-1}\delta^{1/m}.
$$
The phase $v_s=f(s,\cdot)$ restricted to $E$ has zero trace on the relative boundary in $B_r$. For cutoffs compactly supported in $B_r$, the zero extension satisfies the exact energy identity
$$
 \int|\nabla(\eta v_s)|^2=s^2\int|\eta v_s|^2+\int|\nabla\eta|^2 |v_s|^2 ,
$$
where integrals are over $E$. This follows by testing the equation with $\eta^2 v_s$ using the same truncation argument as in Experiment 7. Faber–Krahn for $\eta v_s$ bounds its mass by $C\mu^{2/n}$ times its gradient energy. Taking an annular cutoff of width $L=C_1\mu^{1/n}$ with large fixed $C_1$ halves the mass at each step inward. Starting at (say) radius $3r/4$ and ending at radius $r/2$, the uniform bound on the native fields gives
$$
 \int_{E\cap B_{r/2}}v_s^2\le C r^n\exp[-c r/\mu^{1/n}]
     \le C r^n\exp[-c(r/\delta^{1/m})^{1/n}].
$$
This estimate is used when $\mu^{1/n}\ll r$.

There is an independent polynomial lower bound. Choose the lowest spatial Taylor degree $\ell$ at $p$ at which some coefficient of $f(s,p+\cdot)$ is not identically zero as a function of $s$. It exists by spatial nontriviality at $t$. All lower degrees vanish identically, while the degree-$\ell$ polynomial is $\delta^J(P+O(\delta))$ for some integer $J\ge0$ and nonzero polynomial $P$ on the unit sphere, by analytic frequency dependence and the finite dimension of that degree. On a fixed open cone $|P|\ge c$, the uniform Taylor remainder implies
$$
 |f(s,p+\rho e)|\ge c'\delta^J\rho^\ell
        \quad (0<\rho<c_2\delta^{J+1}).
$$
All radial segments in this cone stay in $E$ as long as they stay in $B_r$: $p$ belongs to its open interior and leaving it would give a zero of $f(s)$ along the segment. For $\delta^{J+1}\ll r$, integration gives a lower bound $c_3\delta^{2J+(J+1)(2\ell+n)}$ on the central mass. Now choose $\delta=c_4 r^m/|\log r|^{mn}$. For sufficiently small $c_4$ the exponential upper bound contradicts this polynomial lower bound at all small $r$. Replacing $t-\delta$ by $t+\delta$ proves the downward estimate. This proves the strong principle even if every frequency trace at $p$ itself vanishes.

In the real analytic setting the logarithmic loss can also be removed by local subanalyticity. On a compact frequency and position box in the joint chart, the zero set is restricted analytic. Cylindrical cell decomposition over position splits its dense open base into finitely many connected cells carrying finitely many distinct continuous definable root graphs: the base of identically zero vertical fibers lies in the spatial zero set of $f(t)$ and has empty interior. Any continuous selection equals one fixed ordered root on each open cell. The closure of the selected finite union determines its entire graph locally by continuity. The extrema on closed spatial balls are then one-variable globally subanalytic functions of $r$ and have a nonzero Puiseux leading power once the preceding bound is available. The power cannot exceed $m$. Hence both oscillations are at least $c'_p r^m$ after decreasing $r$. For an analytic graph this also follows immediately from the sign-changing spatial leading divisor. A basic local model $f(s,x)=\operatorname{Re}[(x_1+ix_2)^m]+(s-t)+\cdots$ has order-$m$ passage when the spatial and frequency jets have these orders; an exact Helmholtz model uses the regular order-$m$ Bessel mode plus $(s-t)J_0(s|x|)$ near the origin in dimension two.

**What worked.** Spatial Helmholtz structure bounds the size of a level room and forces a single-valued passage to depart on both sides of every frequency, even at a degenerate implicit root and without smoothness of the selection. Analyticity makes both departures at least as large as the actual spatial vanishing order permits. **Where it stops.** A physical branch can fold under projection to space, select different frequency sheets on different spatial sectors, or fail to continue into the presumed filled region. The standing-wave doublet in Experiment 6 exhibits a singular endpoint compatible with the differential identities.

## Experiment 9. A pinch budget without differentiability of the passage

Assume now that position is planar. On a bounded compact planar domain $A$ with $h$ holes, take a continuous frequency passage as in Experiment 8. Suppose its boundary is a union of regular closed curves, each carrying either its minimum $a$ or maximum $b$, with $a<b$. The analytic field chart is defined near the compact graph. The boundary curves can be taken subanalytic. This already follows from constant boundary level for smooth Jordan curves: each is locally made of finitely many arcs of the actual spatial Helmholtz nodal graph on its fixed level. At the two endpoint frequencies the level consists only of the indicated boundary circles, by the strong principle.

For an interior point $p$ of a level $L_s$, the phase $f(s)$ has finitely many smooth nodal half-arcs issuing at equal successive angles in a small disk, and no critical zero on the punctured arcs. Since $L_s\subset\{f(s)=0\}$, the level at a regular point of $f(s)=0$ coincides locally with its whole nodal arc. Indeed both signs of $\kappa-s$ occur in every small neighborhood by Experiment 8. They have to occupy the two sides of the arc with opposite signs, since each open side is connected and cannot meet the level. Any omitted point of the arc would join those sides in the complement of the level. Consequently at $p$ every ambient punctured half-arc is either entirely selected or omitted, by relative closedness and the preceding openness. Each selected ray switches sign, so a cycle around $p$ encounters exactly $2j_p$ selected rays with $1\le j_p\le \operatorname{ord}_p f(s)$. When two real phases are used, only their common half-rays may be selected. In particular, a topological pinch $j_p>1$ requires at least two distinct common tangent lines; the number of distinct common unoriented lines bounds $j_p$. Opposite rays need not both be selected, as the passage graph is merely continuous.

Only finitely many points on $A$ have $j_p>1$. Indeed the graph is subanalytic by Experiment 8, and the proper compact map $\kappa$ is topologically trivial over finitely many complementary open intervals by subanalytic triviality. A fiber there cannot have a vertex of degree greater than two. Otherwise its product with an interval would give a neighborhood in the surface homeomorphic to a star of degree $2j>2$ times an open interval, whose local second homology has rank $2j-1$, unlike a planar surface. Each remaining fiber is a compact finite graph with only finitely many vertices of degree greater than two. Both the level graph description and subanalytic triviality are used in this argument. [De Pauw and Hardt, subanalytic triviality, Theorem 3.5](https://journalofsingularities.org/volume24/de_pauw-hardt.pdf)

All regular interval fibers are unions of circles. Additivity of compactly supported Euler characteristic over the critical fibers and the complementary open cylinders gives
$$
                    \sum_{p\in A^\circ}(j_p-1)=h-1 .
$$
Indeed $\chi(A)=1-h$. The open cylinders and the endpoint boundary circles have Euler characteristic zero, and a finite level graph with degrees $2j_p$ has Euler characteristic $-\sum(j_p-1)$. Thus an annular continuous passage allows no interior topological pinch of its passing walls. In a region with $h$ holes every topological split or merge costs one of the $h-1$ available units. The conclusion applies at arbitrary conormal zeros and on spatial graphs with vertical tangencies in the full position–frequency space.

**What worked.** The actual fixed-frequency nodal germs determine all allowed local configurations of rays, and the finite budget survives a loss of differentiability. **Where it stops.** The annulus still permits a genuinely regular family of nested walls surrounding a common obstruction to inward continuation. This argument supplies a constraint for such a family rather than ruling it out.

## Experiment 10. A common analytic divisor cannot disappear in a regular annular corridor

Let $I=[a,b]\subset(0,\infty)$ and let $A$ be a fixed bounded planar annulus with smooth subanalytic boundary whose closure lies in the interior of the true material. Assume the native true family continues jointly and single-valuedly analytically to a neighborhood of $I\times\bar A$. Put $f=\Re U$, $g=\Im U$ there; phase normalization is immaterial. The actual traveling plane implies real-linear independence of these spatial germs at every positive frequency. Both may have spatial critical zeros. Let $Z$ be the real zero support of the joint common analytic divisor of $f,g$ in this neighborhood, and assume it misses $I\times\partial A$. For example, this follows from $U\ne0$ there. Isolated zeros of $U$ on these barriers do not in themselves matter.

Locally take a greatest common divisor $H$ of the two analytic germs. Its zero support glues independently of local associates. To spell out the sheaf issue, remove all common irreducible factors in the complexifications. Conjugate factors occur together and the real common divisorial factor can be chosen real up to a unit (equivalently factor directly in the real convergent analytic local ring). The remaining complex common zero set has local complex codimension at least two, so in a sufficiently small neighborhood no residual common analytic hypersurface can appear. The residual real common zero set has dimension at most one here: a real analytic stratum of dimension two would complexify to dimension two in the complex threefold. This describes one closed divisorial support and a locally subanalytic residual of dimension at most one.

The frequency projection of $Z$ is **open** at every real point $(s_0,p)$ of it, including singular points of the divisor. In fact the specialization $H(s_0,\cdot)$ divides the nontrivial spatial phase $f(s_0,\cdot)$ and cannot vanish identically. Its leading nonconstant homogeneous polynomial is sign-changing by Experiment 7. There are therefore points of opposite sign arbitrarily near $p$; for fixed such points both signs persist at all nearby frequencies. In two dimensions the specialization is locally a reduced union of complete analytic nodal branches. Its finite spatial tangent cone divides a harmonic homogeneous polynomial whose real linear factors are all distinct. In polar blowup, each simple angular zero gives a smooth analytic zero arc on both sides through $p$ by the analytic implicit function theorem. The other angles are nonzero by compactness. In particular each vertex has even degree, and every real divisor zero lies on genuine common wall patches at its frequency. These are statements about the full divisor and require no passage selection in space. Since the divisor misses the barriers, $Z\cap(I\times\bar A)$ is compact. Its projection onto the connected interval $I$ is both relatively open and closed. It is either empty or all of $I$.

For each $s$ with nonempty fiber, $Z_s$ inside $A$ is a compact finite graph of even degrees at least two. If it has $c$ components and local degrees $2j_p$, the complementary faces on the two-sphere number
$$
       1+c+\sum_p(j_p-1).
$$
At most two faces meet the two complementary components of the annulus. Each face wholly trapped inside the annulus supports both real phases as Dirichlet eigenfunctions with eigenvalue $s^2$. The first eigenvalue is simple on each connected open face, so at least three eigenfunctions there have eigenvalue $\le s^2$. Extending these by zero across distinct disjoint faces and using min–max gives
$$
                 3\left[c-1+\sum_p(j_p-1)\right]\le N_A^{<}(s^2).
$$
The strict spectral count is valid: the finite union of trapped faces leaves an open collar unused in the connected annulus. Domain comparison at every finite Dirichlet index is strict by unique continuation (if equality held, take a vector in the smaller low spectral subspace perpendicular to the strictly lower ambient modes; it becomes an ambient eigenfunction vanishing on the unused open set). This estimate remains valid if there is just one complementary face meeting both exterior components, in which case one more face is trapped than counted above.

In particular if $\lambda_3(A)\ge b^2$ then every nonempty fiber is **exactly one embedded analytic essential Jordan curve**. A contractible curve has a trapped face and hence already forces $N_A^{<}(s^2)\ge3$, even though the displayed coarser count allows one component. Every local divisorial defining function now has spatial order exactly one, since order at least two would have at least two distinct tangent lines. Consequently the entire family projects submersively and has analytic normal-graph charts all along the compact interval, even where the two physical conormals themselves vanish. If the true native field was continued on the entire exterior side of this annulus as well, filling the inside of each curve defines a genuine smaller equal-data obstacle at every frequency. A finite analytic branch cannot terminate inside the corridor.

Conversely **one witness frequency** with any crosscut joining the two boundary circles on which the true total field has no zero rules out the whole divisorial alternative on $I$. In that case there are only finitely many frequencies in $I$ admitting an arbitrary smooth smaller rival with its wall contained in $A$ on the continued true sheet. Indeed residues of joint dimension at most one have one-dimensional fibers at only finitely many parameter values on a compact band, by a finite subanalytic stratification (or cell decomposition). Cover the compact graph neighborhood by finitely many such residual charts. A smooth Jordan zero curve in their union has a one-dimensional piece in one of them. This conclusion permits unrelated trial rivals at the individual frequencies. With full native exterior-side continuation, a single independently certified no-rival frequency in $I$ supplies the same witness in place of the crosscut.

**What worked.** Ellipticity forces a common divisor to survive at every neighboring frequency. The strict Dirichlet counting bound turns that local persistence into persistence of an entire embedded closed rival even at a potential branch endpoint. One witness then yields finitely many exceptional frequencies throughout a connected compact band. **Where it stops.** An arbitrary smaller wall need not stay in a fixed continuation annulus bounded by two barriers. Further trapped nodal rooms can also change embedded topology once their spectral cost fits inside the corridor.

## Experiment 11. One witness for an arbitrarily high band and finitely many holes

For the finite-exception conclusion, the preceding spectral bound is needed **only at the witness frequency**. Let $A$ now be any bounded compact planar region with finitely many smooth subanalytic boundary curves, including one outer curve, and let the native field continue jointly on its closure over the entire band $I$. Assume the joint divisorial support misses the boundary throughout $I$. At one $s_*\in I$ connect all the components of $S^2\setminus A^\circ$ by a finite network $T$ whose portion in $\bar A$ avoids zeros of $U(s_*)$. It suffices that every cell of $A^\circ\setminus T$ have third Dirichlet eigenvalue at least $s_*^2$. This permits arbitrary spectral counts elsewhere in $I$. In an annulus one crosscut and $\lambda_3(A^\circ)\ge s_*^2$ suffice; the estimate is automatic for a fixed bounded corridor at sufficiently small positive $s_*$.

Indeed any nonempty divisor fiber at $s_*$ is a finite even graph without leaves and has at least two complementary faces on the sphere. Every complementary component of $A^\circ$ belongs to one face because they are connected by $T$. A different face is wholly contained in a cell of $A^\circ\setminus T$, and supports the two independent physical phases. It is a proper subdomain of that cell leaving a nonempty open sector (at its ambient nodal sides), so the third eigenvalue of the cell is strictly less than $s_*^2$. This contradicts the witness. A direct alternative is to impose a tiny diameter or Faber–Krahn volume bound on every witness cell instead of computing its spectrum. The compact/divisorial projection argument then excludes $Z$ everywhere in the band, and positive-dimensional fibers of the residual common zero set occur at finitely many frequencies. This covers any collection of candidate wall components in the chart and does not ask them to depend analytically on frequency.

A fixed known true wall can be included in the chart by first removing its *fixed* reduced local analytic defining factor from both quadratures, whenever globally considering the residual divisor. The local quotients transform by common analytic units. Their residual codimension-one support is well defined; it always divides the physical phases, so the spatial sign-change and even-degree claims still hold. A second moving divisor may cross the true wall, but then its own spatial local factors remain squarefree. The witness network only needs to avoid this residual divisor, and can be allowed to meet a fixed known wall at points where the residual divisor is certified absent. For a trapped face the strong independence test still uses the full native physical phases, since they vanish on every edge of this residual graph.

**What worked.** Low-frequency spectral clearance, or a sufficiently fine nonzero witness network, controls real divisor branches throughout any connected compact band on which the same spatial barriers and continuation remain valid. **Where it stops.** Each proposed true obstacle still needs the joint continuation, barrier check and one witness. A core surrounded by unavoidable nodal sheets over all trial barriers is outside this criterion.

**Independent checks.** The finite-to-one agent independently checked the subanalytic closure and Puiseux improvement in Experiment 8 and the finite annular graph/spectral argument in Experiment 10.

**Comparison with earlier interior continuation results.** The analytic greatest common divisor, its sign-changing spatial leading term, and the open/closed frequency projection are already in the [fixed-obstacle exterior theorem](fixed-obstacle-discrete-wall-frequencies.md). The [earlier inner-core criterion, Experiment 3](analytic-inner-frequency-clearance.md) already transfers a low-frequency witness past finitely many guarded cores and proves clearance from the true wall. Its tree may just join the inner cores because $\partial D$ itself supplies a zero boundary on the other side of any lobe. The extra results here are the exact spectral face budget, the cellwise third-eigenvalue witness including threshold equality, and persistence of the whole regular embedded candidate throughout a subcritical annulus. In the earlier geometry, an opposite-sign component separated from all inner guards also carries both physical Dirichlet phases using the true wall. Looking inside each connected witness cell therefore raises the earlier first-eigenvalue exclusion to the third-eigenvalue threshold by the same strict inclusion argument. Experiments 5–9 give separate spatial constraints on a single-valued passage frequency.
