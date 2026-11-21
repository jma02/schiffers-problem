# Near-disk Laurent levels without a degree bound

In the plane fix a disk size \(A>0\), and let \(k\) range in any specified compact interval of positive frequencies and \(d\) range over all incident directions. Use a single plane wave at each test. Let \(f(t)=a_0+at+\sum_{j\ge1}b_jt^{-j}\), \(a>0\), be a finite Laurent exterior map, univalent and regular on the closed exterior of the unit circle. An admissible second level \(R\) means that \(f\) is univalent and regular on \(|t|\ge R\). A disk has no second level with identical data.

**Theorem.** For either fixed boundary condition, there is no equal-data level \(R\ne1\) if \(|a-A|+\sum_j|b_j|\) is sufficiently small, uniformly in the Laurent degrees, under either of these hypotheses:

1. The number of nonzero negative Laurent coefficients is bounded by a fixed \(M\). The degrees, phases and gaps between exponents are arbitrary.
2. The coefficients are all nonnegative real after a rotation of physical coordinates and of the parameter restoring \(a>0\). Their number and degrees are arbitrary.

The neighborhood depends on the frequency band, \(A\), and in the first case \(M\). If finite critical points of the exterior maps are simple with distinct images, the [one-wave covering theorem](algebraic.md) makes equality with *any* other member of that Laurent class imply a second level of the same map. Thus the result then identifies the true shape in the full simple-branch Laurent class, with no sparsity, phase, or degree hypothesis initially imposed on the rival. Without that covering hypothesis the arguments below still distinguish the actual radii of a prescribed map.

## 1. An exterior derivative bound at every admissible level

Translate \(a_0\) to zero. For \(g_R(\xi)=f(R\xi)/(aR)=\xi+\sum_j c_j\xi^{-j}\), put \(B_R=\sum_j j|c_j|\). In the sparse case the normalised derivative polynomial \(Q(\zeta)=1-\sum_j j c_j\zeta^{j+1}\) is zero-free in the closed unit disk, since \(g'_R\ne0\) on \(|\xi|\ge1\). By Jensen's formula its multiplicative Mahler measure is \(|Q(0)|=1\). If it has \(m+1\) nonzero coefficients in increasing exponent order, Akhtari and Vaaler's sparse coefficient bound gives \(|Q_i|\le\binom mi\) at position \(i\). Thus \(B_R\le 2^M-1\), independent of all the degrees and even of the admissible radius. In the nonnegative case \(g'_R(r)=1-\sum_j j c_j r^{-j-1}\) is positive on \(r\ge1\), since it has no zeros and tends to 1. Hence \(B_R<1\). [Akhtari and Vaaler, Theorem 1.1](https://arxiv.org/pdf/1810.12413#page=2)

The rest of this proof applies to any family of maps having one such bound \(B_R\le C\) at both candidate levels under consideration, without prescribing a number of terms. It gives \(|g'_R|\le1+C\) everywhere outside its unit circle, though the Jacobian may approach zero at the wall. The coefficients also give \(|g_R(\xi)-\xi|\le C/|\xi|\) and \(|g_R'(\xi)-1|\le C/|\xi|^2\).

**What worked.** Regular univalence controls the Mahler measure of a sparse derivative even if tiny high-degree terms would grow very rapidly at a smaller level. The common-phase case gives a bound for an arbitrary number of terms.

**Where it stops.** An unrestricted dense Laurent polynomial with arbitrary coefficient phases has no such uniform coefficient estimate from Mahler measure alone.

## 2. Ordinary and collapsing radius limits with bounded normalized derivatives

For contradiction take a sequence of equal-data pairs with normalized reference maps approaching the disk as in the theorem, and with bounded \(B_1,B_R\). Translate away the constant terms. Pass to a convergent frequency and incidence subsequence, \(k_i\to k>0,\ d_i\to d\).

At any levels with \(R_i\to R_*>0\) finite, the normalized \(g_i=f_i(R_i\,\cdot)/(a_i R_i)\) tend smoothly to the identity on compact subsets of \(|\xi|>1\). Indeed each fixed negative Laurent coefficient tends to zero and the tails on each \(|\xi|\ge1+\delta\) decay geometrically by the coefficient bound. Moreover \(g'_i\) stay uniformly bounded down to the unit circle. The same assertions hold on the reference levels \(R_i=1\).

The physical exterior solutions, pulled back to these normalized parameter domains, converge to those for disks. This includes convergence in \(L^2(d\theta)\) of the total boundary trace on \(|\xi|=1\). Here are details for the possible nonuniformity of the boundary derivatives. Use the coordinate map \(g_i\) on \(1\le|\xi|\le2\). Interpolate to the identity by \(\xi+\chi(|\xi|)(g_i(\xi)-\xi)\) across \(2<|\xi|<3\), taking a fixed smooth cutoff. This is a diffeomorphism onto the normalized physical exterior: it is a proper local diffeomorphism in the exterior, conformal on its inner part and \(C^1\)-close to identity on the transition, agreeing with identity near infinity and with the regular Jordan parametrization at the inner wall. Equivalently its topological degree is one. In the truncated variational formulation the inner conformal part has exactly the fixed flat Dirichlet energy for either boundary condition. Its mass coefficient \(|g_i'|^2\) is bounded, tends to 1 a.e. and converges to 1 in \(L^2\) on this fixed annulus. In dimension two the \(H^1\to L^4\) embedding makes the mass-form error tend to zero in operator norm. The transition-region coefficients converge uniformly. On a fixed outer circle use the exact outgoing DtN condition at normalized wavenumber \(k_i a_i R_i\), which converges to \(k A R_*>0\). This operator is norm-continuous locally at positive arguments by the circular Hankel multipliers and their uniform large-order expansions. The total incident forcing on that circle converges as well. Invertibility for the reference disk gives convergence in \(H^1\), including the claimed trace and the exterior far field via Green representation on a fixed outer circle. No uniform inverse derivative at the moving inner wall is needed in this change of variables.

The reference fields consequently have uniformly decaying scattered fields and gradients outside a common large ball, by a fixed outer-sphere representation. If \(R_i\to\infty\), every point of the other physical circle image leaves that ball by the original small coefficient sum. A farthest boundary point contradicts the unit incident modulus for Dirichlet; for Neumann use a point of maximal projection in the incident direction, whose normal is \(d_i\). The exterior ray puts it in the exposed part of the rival wall. If \(R_i\to R_*>0\) finite with \(R_*\ne1\), the preceding convergence would give equal patterns for two different concentric disks, which is impossible at every \(k,d\). For example choose an angular order above \(k\) times the larger radius and integrate the radial Bessel equation with two homogeneous endpoint conditions. The entire angular component would be zero by the positive energy identity and ODE uniqueness, contrary to its nonzero incoming plane-wave coefficient.

If \(R_i\to0\), scale the rival by \(\epsilon_i=a_iR_i\) and put \(s_i=k_i\epsilon_i\). The bounds in experiment 1 give a common radius \(L\) such that the normalized region between the obstacle and the circle \(|x|=L\) in physical space is a radial parameter annulus \(1<|\xi|<h_i(\theta)\), \(L/2<h_i<2L\), with bounded \(h_i'\) and uniformly controlled outer physical arclength density. This follows from \(|g_i(\xi)-\xi|\le C/|\xi|\), \(|g'_i(\xi)-1|\le C/|\xi|^2\) at large radii; take \(L\) large compared to \(C+1\). The inner derivative upper bound and radial integration give
\[
 \|v\|_{L^2}^2\le C_L(\|\nabla v\|_2^2+\|v\|^2_{L^2(\partial B_L)}).
\]
Indeed the volume Jacobian is bounded by \((1+C)^2\) and the energy is conformally invariant. The small-\(s\) circular outgoing DtN satisfies \(-\Re\langle T_s v,v\rangle\ge c_L(1+|\log s|)^{-1}\|v\|^2_{L^2(\partial B_L)}\). For nonzero angular indices this follows from the radial Hankel recurrence and monotonicity of the Hankel modulus in the absolute order; at order zero it follows from the logarithmic expansion. Comparing the total field to a cutoff times the incident wave that vanishes on a uniform neighborhood of every normalized obstacle gives an outgoing trace bound \(O(1+|\log s_i|)\) on this circle by testing the coercive real variational form. The constants used in the [detailed small-radius estimate](near-circle-levels.md) thus depend only on \(C,L\), without any degree cutoff. For every fixed \(n\ne0\), the physical outgoing coefficient of \(H_{|n|}^{(1)}(k_i r)e^{in\theta}\) is consequently bounded by \(C(1+|\log s_i|)/|H_{|n|}^{(1)}(s_iL)|\to0\). This disagrees with the limiting true disk's nonzero far coefficient in every sufficiently high fixed angular order, for either boundary condition.

**What worked.** On a positive-radius limit it suffices for the conformal Jacobians to be uniformly bounded and to converge off the wall. At a collapsing endpoint a bounded normalized derivative gives the uniform physical trace estimate even when the curvature diverges.

**Where it stops.** The argument leaves the coalescing level \(R_i\to1\), where the two limiting disks agree and forward continuity alone supplies no contradiction.

## 3. Coalescing Neumann levels would require a one-dimensional real equation for the disk trace

Let \(h_i=|\log R_i|\to0\). Parametrize the separating conformal strip by \((\xi,\theta)\in(0,1)\times S^1\), with log radius running linearly between its endpoints. The normalized energy identity for the common physical field in the shell is
\[
 \int (h_i^{-2}|(U_i)_\xi|^2+|(U_i)_\theta|^2)
   = k_i^2\int V_i|U_i|^2,\qquad V_i=|t f'_i(t)|^2 .
\]
Both actual shell walls satisfy the same homogeneous boundary condition. The \(V_i\) are bounded by a single constant: throughout the intermediate annulus use the coefficient bound at its smaller endpoint, whose radius tends to 1. Dirichlet radial Poincaré immediately contradicts the identity for \(i\) large.

For Neumann let \(T_i\) be the value at the true level. By experiment 2 it converges in \(L^2(S^1)\) to the boundary trace \(T\) of the true disk under the selected limiting \(k,d\). By radial integration,
\[
 \|U_i-T_i\|_{L^2((0,1)\times S^1)}
 \le \|(U_i)_\xi\|_2\le C h_i\|U_i\|_2 .
\]
This first bounds \(\|U_i\|_2\) uniformly and then gives strong convergence to the \(\xi\)-independent \(T\). The angular derivatives are bounded by the energy identity. The \(\xi\)-averaged \(V_i\) have a weak-* subsequential limit \(W(\theta)\in L^\infty(S^1;\mathbb R)\). Testing the shell weak equation with functions of \(\theta\) alone gives
\[
 -T''=k^2 W(\theta)T
\]
in distributions. The replacement of \(U_i\) by \(T\) on the right follows from strong \(L^2\) convergence and bounded \(V_i\).

A complex solution of this equation has constant current \(\Im(\bar T T')\), by differentiation and the reality of \(W\). The actual disk boundary trace is smooth and even about the incidence axis by uniqueness and reflection of the physical disk solution. Thus the constant current is zero. There is an open interval with \(T\ne0\), since a zero boundary trace everywhere together with the physical hard condition would give the zero exterior field. On that interval \(T\) has constant complex phase. A nontrivial real projection of the disk field therefore has zero Dirichlet and Neumann Cauchy data on the interval. It vanishes throughout the exterior by unique continuation, contrary to the traveling plane wave plus decaying scattered field along its incidence ray. This excludes the last radius and completes the theorem.

The argument also gives a fixed-shape criterion. For a regular shape and a conformal angular parametrization, suppose the physical hard trace \(T\) has nonconstant current \(\Im(\bar T T')\). Sequences of nested coalescing equal-data levels converging to that shape with uniformly bounded conformal metrics and converging physical wall traces are impossible. The disk satisfies it at every \(k,d\), since constant current was just ruled out. This criterion does not assume the metrics converge pointwise on the shrinking shell.

**What worked.** The two real parts of one plane wave must solve the same limiting equation, whose real coefficient conserves their Wronskian. The disk's reflection symmetry and exterior radiation contradict that conservation.

**Where it stops.** If the conformal metric can concentrate without bound on the shrinking strip, the strong convergence estimate used above is no longer available.

## 4. Arbitrarily many unrelated phases in a degree-free analytic neighborhood for Dirichlet

There is a radius \(0<\rho<1\), depending only on \(A\) and the compact frequency band, such that the soft conclusion holds for *all* finite Laurent maps with
\[
 |a-A|+\sum_{j\ge1}|b_j|\rho^{-j}<\delta
\]
for sufficiently small \(\delta>0\), with no phase, sparsity or degree restriction. The class extends to nonpolynomial univalent exterior maps analytic with this Laurent norm when comparing two levels of the same single-valued map. Only levels to which that map actually extends regularly and univalently are compared; no classification of general competitors' conformal maps is assumed.

First, every normalized univalent exterior map \(g(\xi)=\xi+\sum c_j\xi^{-j}\) at an admissible level satisfies \(\sum j|c_j|^2\le1\), by the area theorem (equivalently by integrating enclosed areas of its exterior level curves). Consequently on \(|\xi|=2\),
\[
 |g(\xi)-\xi|\le\Big(\sum_{j\ge1} 4^{-j}/j\Big)^{1/2}<1.
\]
The enclosed physical obstacle is therefore inside the disk of radius \(3aR\) about \(a_0\), since it is inside that Jordan level. Choose \(\rho\) so small that every \(R\le2\rho\), for \(a\) near \(A\) and \(k\) in the band, gives \(3kaR<\epsilon_2\), where \(\epsilon_2>0\) is the planar [one-sided small-obstacle constant](one_sided_small.md). This rival would be determined against every obstacle by its own one-wave field, excluding an equal-data distinct true level.

For any remaining admissible \(R\ge2\rho\), the weighted coefficient norm bounds \(\sum j|b_j|R^{-j-1}/a\) uniformly, including \(R=1\) upon taking \(\rho<1/2\). Indeed \(j(\rho/R)^j\le\sup j2^{-j}\) and \(1/R\le1/(2\rho)\). The ordinary-radius convergence and coalescence estimates above now apply, with the small-radius case already eliminated. This proves the degree-free statement in this norm. It applies, for instance, to a whole sequence of densely supported complex Laurent perturbations converging on every compact subannulus of \(\mathbb C^*\) to the circle map, however rapidly degrees increase.

**What worked.** A fixed analytic collar is enough. Uniform capacity-based size control eliminates everything below it by the one-sided sound-soft theorem, while the collar bounds possible metric concentration on every remaining rival level.

**Where it stops.** Mere uniform convergence at the physical boundary implies no control on this inner analytic collar. The collapse step does not assert uniform small-obstacle uniqueness for arbitrary Neumann geometry.

## 5. A curvature obstruction for all degrees and both conditions

There is a degree-free geometric alternative in the ordinary near-circle topology. Fix any \(\eta>0\). If the **smaller** physical level of a proposed pair has total negative curvature
\[
 \int_{\partial D_{\rm in}}\max(-\kappa,0)\,ds\ \le\ \frac{\pi}{2}-\eta ,
\]
the same near-circle conclusion holds for either boundary condition, without any coefficient count, phase or analytic collar restriction. Here curvature is signed for the counterclockwise boundary orientation. In particular, convex true obstacles tending to the disk cannot have an equal-data **larger** coordinate level for any sufficiently close member, and a smaller rival would need substantial concavity. Convexity of the smaller obstacle alone suffices at this step. The argument also applies to single-valued analytic exterior maps with infinitely many Laurent coefficients when their two proposed levels are regular Jordan parametrizations. Only kernel convergence of the true exterior maps to the centered disk map and convergence of the scale \(a\) are required; the stated coefficient smallness is sufficient.

For proof, normalize the map \(g\) of that smaller exterior to have leading coefficient one and constant coefficient zero. Orient its boundary by \(g(e^{i\theta})\) and define \(F(\zeta)=g'(1/\zeta)\), holomorphic and zero-free on the disk with \(F(0)=1,F'(0)=0\). The analytic function
\[
 H=1-\zeta F'/F,\qquad H(0)=1
\]
has real boundary values in its real part equal to the angle derivative of the tangent of \(g(e^{i\theta})\), after reversing the angular argument \(\arg\zeta=-\theta\). Thus the signed measure \(\mu(d\phi)=\Re H(e^{i\phi})d\phi/(2\pi)\) has total mass 1 and negative mass at most \(m=(\pi/2-\eta)/(2\pi)<1/4\). The Poisson representation of \(\Re H\), its harmonic conjugate fixed at zero, and integration of the geometric series give
\[
 H(\zeta)=\int\frac{1+\zeta e^{-i\phi}}{1-\zeta e^{-i\phi}}\,d\mu(\phi),
 \qquad \log F(\zeta)=2\int\log(1-\zeta e^{-i\phi})\,d\mu(\phi).
\]
For \(m>0\) choose \(q>1\) with \(4qm<1\). The positive measure part bounds its contribution to \(|F|^{2q}\) by \(2^{4q(1+m)}\). Write \(b=\mu_-(S^1)\le m\); if \(b>0\), Jensen applied to \(\mu_-/b\) bounds the remaining factor by the average of \(|1-\zeta e^{-i\phi}|^{-4qb}\). Its angular \(L^1\) norm is bounded uniformly on all circles \(|\zeta|<1\), since \(4qb\le4qm<1\) and the circle integral of the power singularity is then uniformly finite. If \(b=0\) that factor is one. Consequently \(\sup_{r\ge1}\int |g'(re^{i\theta})|^{2q}\,d\theta\) is uniformly bounded. In the convex case \(\mu\ge0\) and \(\int e^{-i\phi}d\mu=0\) by \(F'(0)=0\). Concavity of the logarithm applied to the last formula gives \(|F(\zeta)|\le\int |1-\zeta e^{-i\phi}|^2\,d\mu=1+|\zeta|^2\le2\). The slit limit \(g(\xi)=\xi+\xi^{-1}\) shows why the constant two is sharp as a supremum.

Every larger normalized level of this same map is \(g(r\xi)/r\) for some \(r\ge1\). Its derivative therefore has the same angular \(L^{2q}\) bound. This controls both members of the pair, whichever one was called true, and the intervening shell levels.

Here are the changes to the compactness proof. For any normalized univalent exterior map, the area bound gives locally uniform control, with all derivatives, on \(|\xi|\ge1+\delta\); it gives a common \(O(|\xi|^{-1})\) remainder in \(g-\xi\) and \(O(|\xi|^{-2})\) in \(g'-1\) at large radius by Cauchy–Schwarz on the Laurent series. For \(R_i\to R_*>0\), fixed-index coefficients of the normalized maps tend to zero just as in experiment 2. The Jacobians now converge in \(L^{q_0}\) on fixed annuli for each \(1<q_0<q\), by their uniform \(L^q\) bounds and local convergence away from the boundary. The variational mass-form convergence follows from \(H^1\hookrightarrow L^{2q_0/(q_0-1)}\) in two dimensions. In the collapse estimate the uniformly Lipschitz parameter annuli \(1<r<h_i(\theta)\) have uniformly bounded Sobolev and trace-Poincaré constants, by the radial bi-Lipschitz map \(r\mapsto 1+(r-1)(h_i(\theta)-1)/(L-1)\) from a fixed annulus. Hölder bounds the weighted physical mass by \(C\|v\circ g_i\|^2_{L^{2q/(q-1)}}\) and hence by the same Dirichlet energy plus outer trace term as before. No positive lower bound for \(g'_i\) near the inner boundary is used.

Finally on the fixed rescaled thin shell the \(V_i\) have uniformly bounded \(L^q\) norms by the angular estimates above. Compact embedding on this fixed cylinder gives for every \(\epsilon>0\)
\[
 \int V_i |v|^2\le \epsilon\|\nabla v\|_2^2+C_\epsilon\|v\|_2^2.
\]
Indeed combine Hölder with the standard interpolation consequence of the compact embedding of \(H^1\) into \(L^{2q/(q-1)}\). For \(h_i<1\) ordinary energy is bounded above by the rescaled energy. Absorption in the exact shell identity recovers \(E_i\le C\|U_i\|_2^2\) and the radial \(O(h_i)\) derivative estimate used in experiment 3. In the Neumann case \(U_i\) is then bounded in \(H^1\) and tends strongly to \(T\) in \(L^{q/(q-1)}\) by compactness and its already proved strong \(L^2\) limit. The averaged \(V_i\) converge weakly along a subsequence in \(L^q(S^1)\), and the same real trace ODE follows. This proves the criterion.

**What worked.** A geometric bound on concavity prevents concentration of the conformal Jacobians in the norm needed for the Neumann shell limit. It handles unbounded degree and arbitrarily many unrelated coefficient phases for both boundary conditions. A sequence of hypothetical collisions tending to the disk must have \(\liminf\int\kappa_-ds\ge\pi/2\) on its smaller levels.

**Where it stops.** The power-integrability argument no longer yields a uniform angular exponent \(q>1\) at negative turning \(\pi/2\). This identifies a limitation of the estimate, without asserting that a collision occurs there.

## 6. A quantitative test on one actual hard wall

For any two homogeneous walls of the same type in conformal strip coordinates, Dirichlet or Neumann, the flux-current identity gives
\[
 J=\int_0^1 \Im(\bar U U_\theta)\,d\xi
\]
independent of \(\theta\), with normalized log coordinate \(\xi\) as in experiment 3. This follows by integrating \(\partial_\theta\Im(\bar U U_\theta)=-h^{-2}\partial_\xi\Im(\bar U U_\xi)\) and using the endpoint conditions. In Fourier coefficients \(a_n(\xi)\) of \(U\), it says for every nonzero integer \(m\) that
\[
 \sum_n (2n+m)\int_0^1 a_{n+m}(\xi)\overline{a_n(\xi)}\,d\xi=0 .
\]
This is an exact boundary-to-boundary constraint at the prescribed frequency. Smoothness on the compact regular shell here justifies the Fourier products.

For the hard problem let \(T\) be the actual total trace on one wall and let \(M=\sup_{\rm shell}|tf'(t)|\). Put \(\beta=h k M<1\) and \(b=\|T\|_2/(1-\beta)\). Any proposed second hard wall at this level must satisfy, for every smooth real mean-zero angular test \(\psi\),
\[
 \left|\int_{S^1}\psi\,\Im(\bar T T')\,d\theta\right|
 \le \beta b\left(\|\psi\|_\infty kMb
              +\|\psi'\|_\infty\|T\|_2+\|\psi\|_\infty\|T'\|_2\right).
\]
Indeed the shell energy bounds \(\|U_\theta\|_2\le kMb\) and \(\|U-T\|_2\le\beta b\). Subtract the constant current under the integral. Split \(\bar T T'-\bar U U_\theta=(\bar T-\bar U)U_\theta+\bar T(T-U)_\theta\), integrate the last term by parts against \(\psi\), and use Cauchy–Schwarz. This proves the inequality using the actual unscaled true-wave trace. For a wall symmetric along the incident axis the trace in a symmetry-aligned conformal coordinate is even; the zero-current and Cauchy argument in experiment 3 shows that \(\Im(\bar T T')\) cannot be constant. Taking \(\psi\) equal to that current minus its mean gives a positive left side at any \(k\). Thus the inequality certifies a forbidden log-radius interval using only the actual true trace and the metric bound on a proposed annulus.

For the uniform neighborhood theorems, one can also replace the full unweighted coefficient closeness by closeness of a sufficiently large *finite* initial list of coefficients. Otherwise a sequence of violations with convergent leading coefficient and increasingly many increasingly small low coefficients would contradict the proofs above: the area theorem gives uniform compact convergence of exterior Laurent tails away from the unit circle, which is all experiment 2 uses before applying the stated Jacobian control. For large outer radii the same area bound gives the needed uniform large-radius estimate. This observation applies to the sparse, common-phase and curvature-bound variants; the fixed inner analytic collar condition in experiment 4 remains a separate assumption.

**What worked.** The conserved average current gives a finite-width exclusion at a prescribed true shape, even if its angular Fourier modes interact and the shell has no separation of variables.

**Where it stops.** A hard trace can have nonzero winding. The current test needs a quantitative variation of its current or a separate symmetry argument that forces such variation.
