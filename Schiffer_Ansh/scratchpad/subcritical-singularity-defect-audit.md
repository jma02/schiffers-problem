# Energy defect of a single continued wave around a compact carrier

Let \(Q\subset\mathbb R^n\), \(n\ge2\), be a bounded smooth connected test domain with \(k^2<\lambda_1(Q)\). Let \(S\Subset Q\) be compact and let a selected complex Helmholtz field \(U\) be smooth up to the outer boundary and throughout \(Q\setminus S\). Let \(H_j\Subset Q\) be decreasing smooth neighborhoods of \(S\) with \(\bigcap_j\bar H_j=S\). In the interior Dirichlet-to-Neumann map \(\Lambda_H\) and the observed \(\partial_\nu U\) on \(\partial H\), use the normal **outward from \(H\)**. Define
\[
  a_V(f,g)=\int_V(\nabla f\cdot\nabla\bar g-k^2f\bar g),\qquad
  E(H)=\Re\int_{\partial H}(\partial_\nu U-\Lambda_H(U|_{\partial H}))\bar U .
\]
All pairings can equivalently be in trace duality. In particular \(\Lambda_H\) is the interior empty-domain operator. Subcriticality on \(Q\) makes the empty solve unique on every \(H\subseteq Q\), including disconnected ones.

## 1. Exact nested-minimum identity

Let \(u_0\) be the regular solution on \(Q\) with trace \(U|_{\partial Q}\). For a test \(H\), let \(v_H\) equal \(U\) on \(Q\setminus H\) and its regular Dirichlet extension inside \(H\). The glued function lies in \(H^1(Q)\). Green's identity outside \(H\), and then inside with the regular lift, gives
\[
 E(H)=\Re\int_{\partial Q}\partial_\nu U\,\bar U-a_Q(v_H,v_H)
      =E(Q)-a_Q(v_H-u_0,v_H-u_0).
\]
The second term is the squared distance from zero to
\[
 \mathcal A_H=\{w\in H^1_0(Q):w=U-u_0\text{ a.e. on }Q\setminus H\}
\]
in the Hilbert norm induced by \(a_Q\). Indeed the minimizer is \(w=v_H-u_0\) by its weak interior equation against zero-extended \(H^1_0(H)\) tests. Its norm is equivalent to the usual Dirichlet norm, with square lower bound \(\alpha\|\nabla w\|_2^2\), \(\alpha=1-k^2/\lambda_1(Q)>0\).

The affine spaces are nested and closed. For \(H'\subset H\) the two minimizers satisfy the exact Pythagorean difference identity
\[
 E(H)-E(H')=a_Q(v_{H'}-v_H,v_{H'}-v_H)\ \ge0 .
\]
If the energies are bounded below, the minimizers are Cauchy by this identity and converge strongly in \(H^1\) to \(v_*-u_0\) in every \(\mathcal A_{H_j}\). This gives \(v_*=U\) a.e. on \(Q\setminus S\). Conversely every such \(H^1\) extension is an admissible upper bound on the minimizers' energies by subtraction of \(u_0\). Thus \(E(H_j)\downarrow-\infty\) if and only if **no \(H^1(Q)\) extension of \(U\) exists**. The criterion is independent of the chosen smooth exhaustion. In the finite case \(v_*\) uniquely minimizes the energy over the affine space of all such extensions, which allows \(S\) of positive volume.

If \(S\) has zero relative \(H^1\) capacity, this is also equivalent to failure of homogeneous Helmholtz continuation. A finite-energy extension is weakly homogeneous throughout \(Q\): approximate a compact smooth test by ones vanishing in neighborhoods of \(S\), using capacity cutoffs tending to zero in \(H^1\). Elliptic regularity then applies. A removable \(U\) has \(E(H)=0\) on every test. In particular a single strictly negative test about a polar carrier already proves nonremovability, and some strictly negative test is necessary for nonremovability.

**What worked.** The exact difference formula gives strong convergence and the all-dimensional equivalence without a trace-compactness assumption on moving boundaries. **Limit.** Subcriticality is needed for the equivalence between the variational energy and an \(H^1\) norm on the test space.

## 2. What a negative defect proves about an actual obstacle

Let \(K\) be an admissible sound-soft solid, with connected exterior \(E_K\), whose physical field \(U_K\) agrees with \(U\) and its conormal on those test-boundary pieces lying in \(E_K\). The use of this assumption is by contradiction: if \(K\cap\partial H=\varnothing\), matching is needed on all of \(\partial H\). Then \(U_K\) zero-extended into \(K\) belongs to \(H^1(H)\) and has the measured outer trace. Its quadratic energy equals the real outer flux because its internal Dirichlet trace vanishes. Minimizing on the empty \(H\) gives \(E(H)\ge0\). Thus **\(E(H)<0\) forces the closed solid \(K\) to intersect \(\partial H\)**. Its own wall need not intersect \(\partial H\) if it covers that entire test boundary.

The two real quadratures improve this. Define the symmetric real matrix \(M_H\) by applying the scalar real defect form to \(\alpha\Re U+\beta\Im U\) and polarizing on \((\alpha,\beta)\). Its trace is \(E(H)\); the matrices decrease in Loewner order under the same nested exhaustion. If a compatible \(K\) misses \(\partial H\) but some material lies inside **connected** \(H\), \(M_H\) is positive definite. Equality in a real direction would make the zero extension in that direction the empty regular lift in all of \(H\), where it vanishes on an open material set. Unique continuation would make that real phase vanish in the outer collar and hence in the entire connected fluid of \(K\), which is impossible for a nonzero real combination of the phases of an incident traveling plane plus its decaying scattered field. If \(K\) misses the closure of \(H\) instead, its measured conormal residual \(\delta_H=\partial_\nu U-\Lambda_H(U|_{\partial H})\) vanishes identically. It follows that **\(\delta_H\ne0\) and any nonpositive eigenvalue of \(M_H\)** already force intersection with \(\partial H\). Components can be tested separately when \(H\) is disconnected.

If the selected native wave is globally single-valued on \(\mathbb R^n\setminus S\), agrees near infinity with the measured solution, and \(S\) is polar, then \(E_K\setminus S\) is connected. Here a direct proof uses smooth cutoffs at least one near the carrier with arbitrarily small \(H^1\) norm. On a fixed bounded radial annulus about a free point, integrate the one-dimensional \(H^1\)-to-sup bound on the cutoff along rays. The measure of directions hitting the carrier there tends to zero. In a ball, from either of two prescribed free points the bad directions hitting the set have surface measure zero, by countable union over those annuli. A two-segment path through almost every intermediate point in the ball avoids the set. Cover an existing physical fluid path by a finite chain of such balls. Ordinary continuation now gives the matching requirement wherever both fields are defined. For positive-capacity \(S\) the *same geometric argument* applies whenever \(S\) has zero \(\mathcal H^{n-1}\) measure, by Lipschitz radial projection on annuli. This includes some nonpolar carriers of Hausdorff dimension strictly between \(n-2\) and \(n-1\). More generally it suffices that every tested boundary collar is in the unbounded component of \(E_K\setminus S\). Connectivity of \(\mathbb R^n\setminus S\) alone need not imply this after deleting \(K\).

There is a direct obstruction to replacing soft by hard. For a physical 3D sound-hard ball of radius \(a\), \(x=ka\ll1\), the constant trace coefficient at \(r=a\) is \(1+O(x^2)\) and its degree-one term is \((3i/2)x\cos\theta+O(x^3)\). These follow from the usual angular expansion with radial trace \(i/(x^2 h_\ell^{(1)\prime}(x))\). For the regular empty ball, the DtN degree-zero multiplier is \(-kx/3+O(kx^3)\), its degree-one multiplier is \(1/a+O(kx)\), and all higher sectors have nonnegative quadratic energy by their spherical angular gap. Therefore the empty trace energy is at least \((5/4+o(1))k^2|B_a|>0\). The observed derivative on the actual sphere is zero, so the defect is strictly negative and stays so on slightly larger enclosing spheres. The actual hard ball misses those larger test surfaces.

**What worked.** One negative scalar phase, and even a null phase together with a nonzero full conormal residual, are individually checkable from one complex measured wave. **Limit.** For obstacles with hard components, zero extension does not give the Dirichlet competitor used in this proof.

## 3. Positive capacity, conormal jumps and a false converse

Put \(T=(-\Delta-k^2)v_*\) for the minimum-energy extension whenever the limit is finite; \(T\) is an \(H^{-1}\) distribution supported on \(S\). A cutoff equal to one near \(S\) defines its action on \(v_*\), which agrees with \(U\) near \(\partial Q\). Green's identity in weak form gives
\[
                    \lim_j E(H_j)=-\Re\langle T,\bar v_*\rangle
\]
with the pairing written bilinearly. Across a hypersurface a nonzero jump of the normal derivative with continuous Lipschitz-side values is consistent with one global \(H^1\) function and nonzero \(T\). A jump of values on a positive-area smooth wall patch precludes an \(H^1\) extension. Even when \(S\) is nonpolar, if \(Q\setminus S\) is connected and the outer conormal residual \(\delta_Q\) vanishes identically, equality of Cauchy data with \(u_0\) near \(\partial Q\) propagates to the whole complement, giving an actual Helmholtz extension. This uses the full conormal; zero scalar energy alone does not suffice.

For an explicit countertest take a compact smooth open screen (with its rim included), a smooth density \(\sigma\) supported inside one face, and \(W=G_k*\sigma\) for the outgoing free-space kernel with \((-\Delta-k^2)G_k=\delta\). Write \(I=e^{ikd\cdot x}\), choose \(\sigma\) with \(L=\int\sigma\bar I\ne0\), and take \(U=I+sW\). The continuous jump-potential \(U\) is locally \(H^1\) and \(T=s\sigma\ne0\) for \(s\ne0\). Its limiting energy is
\[
        -\Re(sL)-|s|^2\Re\int\sigma\bar W .
\]
At any sufficiently small fixed \(|s|>0\), the phase of \(s\) can give either sign **or exactly zero**, while retaining the same traveling incidence and a nonzero conormal jump. A connected slit exterior allows the full conormal measurement to distinguish these nonremovable fields. The example represents a surface source, with no assertion of realizability by a passive impenetrable obstacle.

## 4. Quantitative rates and multiple carriers

The general measurable bound
\[
        E(H)\le E(Q)-\alpha\int_{Q\setminus H}|\nabla(U-u_0)|^2
\]
uses only the continued field outside the test surface and a bounded-domain calculation. A finite annular energy exceeding \(E(Q)/\alpha\) certifies strict negativity without knowing \(U\) closer to \(S\).

At an isolated point with largest multipole of degree \(\ell\), suppose \(U(\rho,\omega)=\rho^{-(n-2+\ell)} A_\ell(\omega)\) to leading order, with the usual smaller differentiated spherical modes, where \(A_\ell\) is a nonzero degree-\(\ell\) spherical harmonic. For \(2\ell+n-2>0\),
\[
 E(B_\rho)\sim -(2\ell+n-2)\|A_\ell\|^2_{L^2(S^{n-1})}
                       \rho^{-(2\ell+n-2)}.
\]
The observed normal derivative contributes \(-(\ell+n-2)/\rho\) to the leading mode, and its regular empty DtN eigenvalue is \(\ell/\rho+O(\rho)\). For the exceptional two-dimensional monopole \(U=a\log\rho+O(1)\) with the corresponding regular-singular derivative, \(E(B_\rho)=2\pi |a|^2\log\rho+O(1)\). These finite-order examples give explicit exponents. Essential point singularities need no such asymptotic for the monotonicity proof.

Across a smooth compact closed hypersurface with jump \(J=U_+-U_-\) in its values and bounded \(C^1\) one-sided traces, for the full normal tube \(H_\epsilon\) of half-thickness \(\epsilon\),
\[
                 E(H_\epsilon)=-\frac1{2\epsilon}\int_S|J|^2\,dS+O(1).
\]
The exterior flux on both lips is bounded. For the minimum interior energy, Cauchy–Schwarz in each normal fiber gives a lower bound \(|U(+\epsilon)-U(-\epsilon)|^2/(\int_{-\epsilon}^{\epsilon} J_{\rm geom}^{-1}\,dt)\) for its normal gradient energy in tubular volume. The volume Jacobian is \(1+O(\epsilon)\). The negative mass term costs at most \(Ck^2\epsilon+Ck^2\epsilon^2\|\nabla v\|_2^2\) by the elementary one-dimensional inequality from one bounded lip. Linear interpolation between the lip traces supplies the matching upper bound, with bounded tangential derivatives. An interior patch of an open crack gives a lower divergence rate using the same fiber inequality and global coercivity; the full leading coefficient for a screen with a singular rim requires bounds at that rim.

For finitely many disjoint neighborhoods \(H^{(i)}\), the scalar energy and quadrature matrices on their union are sums of the component contributions, since the empty interior solves separately on each. A union test can hide a negative component through cancellation; separate tests avoid this. A separated singular subcarrier with a polar neighborhood remainder can be tested locally using its own \(Q_i\), subcriticality and matching in the surrounding fluid. A nonremovable point on a globally polar carrier belongs to every compatible material solid, since a free ball at that point would provide the physical continuation. Testing the negative defect on a boundary around that point additionally forces material to reach that boundary. Several disjoint test boundaries require a hit on each, but they alone do not establish how many connected components of \(K\) realize those hits.

**What worked.** Pole order and transverse value jumps give computable power or logarithmic divergence laws; the full conormal handles finite-energy source layers that scalar defects miss. **Limit.** Components of a connected polar filament need not be isolatable by independent closed surfaces avoiding the filament, and a nonpolar screen can split the common fluid after a candidate is removed.
