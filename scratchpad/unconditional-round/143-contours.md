# A pointwise test for all buried obstacles inside one contour

Let \(Q\) be a bounded smooth planar Jordan domain. On its rim \(\Gamma\) suppose the measured total for the prescribed traveling wave has a single continued determination with Cauchy data \(F,G=\partial_{n_Q}F\). Test for an arbitrary nonempty sound-soft solid \(K\Subset Q\) whose native field agrees on that collar. For the buried-pair problem one takes the determination from the verified outer host and first confines all its strict rivals inside the guard. For example, the first-contour tests supply this confinement; a small outward enlargement within the legitimate collar handles containment in the *closed* guard. The test below does not require an extra positive clearance common to the possible solids. [Confinement by successive contours](139-annulus.md)

Fix a rotation \(a=\Re(e^{-i\alpha}F),\ g=\Re(e^{-i\alpha}G)\). Suppose \(a\) has finitely many zeros and both signs on the rim. The ports are its maximal strict-sign arcs. For any proposed group \(B\) of like-sign ports, let \(s_B\) be their common sign and let
\[
       h_B=|a|\mathbf1_{\cup B}\quad\hbox{on }\Gamma.
\]
Initially assume \(t=k^2<\lambda_1^D(Q)\). Write \(P h\) for the regular Helmholtz solution on the empty \(Q\) with trace \(h\), and \(\Lambda h=\partial_{n_Q}P h\). The traces just defined are Lipschitz and smooth locally on open ports.

**For any physical filling, the ports admit a noncrossing partition into like-sign groups for which**
\[
                   s_B g(x)> (\Lambda h_B)(x)
                   \qquad(x\text{ in any port of }B).               \tag{1}
\]
The same partition must satisfy (1) at all the tested wall positions. One violating point discards the entire group. If every partition loses a group, all the strictly enclosed candidates are excluded. This addresses a last buried rival of arbitrary shape and with arbitrarily many components. If the known exterior also excludes protruding candidates, it certifies uniqueness of the original host.

Indeed each port adjoins one connected sign domain of the physical real field in \(Q\setminus K\). Ports adjoining the same domain form a block. Two disjoint sign domains cannot connect alternating rim pairs: the two access paths, shortened and completed to their port endpoints, would cross in a disk. Holes in the physical fluid cannot create an exception. Let \(D\) be the sign domain for a true block. On \(D\), compare the positive field \(s_B u\) to \(P h_B\), which is strictly positive throughout \(Q\) by the subground maximum principle. On the boundary of \(D\) in \(Q\) the physical field vanishes, and along the rim the difference is nonnegative. The difference is nonnegative throughout \(D\): its negative part extended by zero is in \(H^1_0(Q)\) and would otherwise have Rayleigh quotient \(t\). Equivalently, apply the maximum principle by negative-level truncations. The difference is strictly positive in \(D\), since \(D\) has a relative frontier in \(Q\) (the nonempty open solid is missing) and there the regular lift is positive. At a point inside a port the two fields agree on a smooth boundary neighborhood. Hopf's lemma gives (1) with the indicated outward-normal sign. The proof uses no regularity of the intervening interior nodal lines.

Adding another same-sign port strictly decreases the right side of (1) on the original open port: the extra nonnegative trace has a positive regular lift with strictly negative outward derivative there. Thus a local measurement can *force* two ports into one group. Forced connections for opposite signs can be incompatible even when every point passes the test made with its entire sign. For four alternating ports this requires at most four single-port solves and checks of the two possible same-sign mergers. The earlier port-energy test uses the same planar partitions and a matrix of **integrals**; a full-sign kernel comparison also exists when one supplies an inner containing shape. Condition (1) keeps pointwise derivatives for a common partition and uses just the guard. [Integrated port matrices](../../Schiffer_Ansh/scratchpad/soft-nodal-port-index.md) · [Existing core comparison](../../Schiffer_Ansh/scratchpad/one-room-source-and-core-defect.md)

### Above the first eigenvalue of the guard

A different known domain can serve each proposed block. For example, remove finitely many disjoint compact smooth test solids strictly inside \(Q\), each certified to be in fluid of the opposite strict sign, and take the connected remaining domain \(L_B\). Such sign certificates can follow paths of nonzero continuation from the guard, with their continued sign verified on the test solids. A physical wall cannot interrupt a nonzero path at a first contact. The whole native sign domain for \(B\) is contained in \(L_B\), and \(L_B\) still contains the unknown material. Give the free lift zero trace on the additional boundaries. If \(\lambda_1^D(L_B)>t\), the same proof gives (1) with \(\Lambda_{L_B}\). One may also certify that the removed solids belong to distinct, inaccessible-to-\(B\) sign domains conditional on the proposed partition. Positivity of the free lift and the relative frontier inside \(L_B\) still provide strictness. This version imposes no threshold on the full outer host or even on \(Q\), provided the smaller comparison domains for the rejected blocks pass their own checks.

### A positive clearance gives a quantitative gap

Suppose all tested material is confined to a known compact \(Q_0\Subset Q\) and \(t<\lambda_1^D(Q)\). For example, when \(F\) never vanishes on \(\Gamma\), its continued nonzero collar excludes all first wall contacts there for candidates already enclosed in \(Q\). Put \(m_B=\min_{Q_0}Ph_B>0\) and \(p(x)=\min_{y\in Q_0}P_0^Q(y,x)>0\), where \(P_0^Q\) is the ordinary Laplace Poisson kernel. With Dirichlet condenser capacity normalized as the total equilibrium flux, every actual block satisfies
\[
        s_Bg(x)-\Lambda h_B(x)\ge
                 m_B\,p(x)\,\operatorname{cap}_Q(K).
                                                               \tag{2}
\]
Indeed let \(H^K\) solve the same positive-trace problem as \(Ph_B\) with zero data on the actual solid. Comparison on \(D\) gives \(H^K\ge s_B u\) and hence \(s_Bg\ge\partial_{n_Q}H^K\) on the port. The difference \(Ph_B-H^K\) is zero on \(\Gamma\), is at least \(m_B\) on \(K\), and dominates \(m_B v_K\), where \(v_K\) is the harmonic equilibrium potential of \(K\) relative to \(Q\). For this last comparison use \((-\Delta-t)v_K=-t v_K\le0\) and the positive Dirichlet inverse in the perforated domain. At the outer rim, \(-\partial_{n_Q}v_K(x)\) integrates \(P_0^Q(y,x)\) against a positive measure of mass \(\operatorname{cap}_Q(K)\); comparing outward derivatives proves (2).

One can therefore reject a partition even when all of (1) are strict. Each port sample supplies an upper bound on the *same* capacity via (2). A fixed nonzero measured far field requires \(\operatorname{cap}_Q(K)\ge c_F>0\): enclose \(Q\) in a fixed reporting ball, use the uniform small-capacity upper bound for its far-field norm, and use domain monotonicity of condenser capacity. If every partition forces a smaller capacity, there is no buried completion. Using a numerical value of \(c_F\) requires a validated constant in that far-field bound or another independent capacity lower bound. [Small-capacity far-field estimate](../../Schiffer_Ansh/scratchpad/capacitary-far-pattern.md)

### Strict improvement over the integrated and whole-sign tests

Here is an exact analytic local control, including comparisons at *all* phase rotations. It serves to distinguish the tests; no scattering host with the following traces is asserted. Let \(Q\) be the unit disk, \(0<t<\lambda_1^D(Q)\), and write \(\theta\) for polar angle. Take \(F=e^{2i\theta}\). Rotation symmetry gives \(\Lambda F=d_2 F\) with real \(d_2\). Use \(a_0=\cos(2\theta)\), and define at the port center \(x_0\) with \(\theta=0\)
\[
 H=(\Lambda(a_0)_+)(x_0),\qquad
 T=(\Lambda(a_0\mathbf1_{(-\pi/4,\pi/4)}))(x_0).
\]
Here \((a_0)_+=\max(a_0,0)\). The positive part has one further port across the disk, so \(T>H\). Also \(H<d_2\), since \((a_0)_+=a_0+(a_0)_-\) and the second term has a nontrivial nonnegative trace supported away from \(x_0\). Choose any \(\epsilon>0\), and
\[
       H<c_*<\min(T,d_2+\epsilon),\qquad
       G_m=\big[d_2+\epsilon-(d_2+\epsilon-c_*)\cos^{2m}(2\theta)\big] F.
                                                               \tag{3}
\]
At the four centers of the ports of \(a_0\) the signed physical derivative proposed in (3) equals \(c_*<T\). By disk rotation every singleton fails (1). The two positive ports would have to join, as would the two negative ports; these two pairs interlace. Hence no smooth nonempty solid inside this disk can realize (3), for any positive integer \(m\).

Nevertheless, write \(b=\pm\Re(e^{-i\alpha}F)\) with \(b(x)>0\). Every such phase at every such point satisfies
\[
                (\Lambda b_+)(x)/b(x)\le H<c_* .
\]
To see this rotate \(x\) to angle zero. The normalized trace is \(b(\theta)/b(0)=\cos(2\theta)+v\sin(2\theta)\) for some real \(v\). Its negative part vanishes in a neighborhood of zero. The functional \(-\Lambda\) at zero is positive on all nonnegative traces supported away from zero, by the maximum principle and Hopf. Applied to \((-\cos(2\theta)-v\sin(2\theta))_+\) it gives a convex function of \(v\): compare any three finite parameters on a common neighborhood where their negative parts vanish. It is even by reflection, and thus minimized at zero. Adding back the original normalized trace, whose DtN value is \(d_2\), gives the displayed bound. The real multiplier in (3) is at least \(c_*\). All whole-positive and whole-negative pointwise tests pass, including at every angle of phase rotation. In particular no inability to rotate into a favorable quadrature accounts for the rejection.

For all sufficiently large \(m\), the earlier integrated port matrices also pass at **every** phase rotation. For the unperturbed choice \(G=(d_2+\epsilon)F\) the matrix for the four singleton ports is the nonnegative free cut-field defect plus \(\epsilon\) times the \(L^2(\Gamma)\) Gram of the four signed port traces. Indeed the free solution for \(\cos(2\theta-\alpha)\) has precisely its four radial sign sectors: its radial factor \(J_2(kr)/J_2(k)\) is positive for \(0<r\le1\), since a zero would produce a Dirichlet eigenfunction on a subdisk with eigenvalue \(t<\lambda_1^D(Q)\). Truncation on the four sectors therefore proves nonnegativity by the lift identity. One may include the uncut complementary sine quadrature in this calculation. Its trace is independent of the four truncated cosines (their ratio to the sine is nonconstant on each port), so the enlarged trace Gram is positive definite as well. All these unperturbed Gram matrices are rotations of the same matrix, giving a uniform positive margin. The measured entries change by at most a fixed constant times \(\int_0^{2\pi}\cos^{2m}(2\theta)\,d\theta\to0\), uniformly in the rotation. Symmetry is preserved because (3) has the same real multiplier on both quadratures. Every coarser port partition inherits positivity by compression. The usual whole-rim two-phase energy test is included. Both traces in (3) are finite trigonometric polynomials, and solving the finitely many radial Helmholtz Cauchy ODEs at \(r=1\) supplies an actual homogeneous complex Helmholtz field on a collar.

The four strict singleton violations persist under sufficiently small \(C^2\) perturbations of the rim Cauchy data. The simple rim zeros persist and label the same ports. Each truncated trace converges uniformly on the whole rim and in \(C^2\) near its chosen center, which stays strictly inside its port. The positive Poisson solution of boundary value one controls the uniform lift error by comparison; a local boundary gradient estimate then gives convergence of its conormal at that center. Thus the rejection holds on a relatively open set of collar data. For a general physical host, existence of a legitimate guard which furnishes any of these rejections remains open.
