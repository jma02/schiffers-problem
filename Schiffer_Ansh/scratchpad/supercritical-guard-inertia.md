# Supercritical one-wave guards, measured compression, and physical sharpness

Take a smooth bounded connected test region \(Q\), a positive \(k\), and the real energy form \(a_Q(u,v)=\int_Q \nabla u\cdot\nabla v-k^2uv\). Initially assume \(k^2\) is outside the Dirichlet spectrum of \(Q\), and denote by \(N_Q\) its count of Dirichlet eigenvalues **strictly below** \(k^2\). Let \(u_1,u_2\) be the real and imaginary parts of a single physical traveling-wave total field. Use their Cauchy data on \(\partial Q\) and their regular empty interior Dirichlet lifts \(u^0_\alpha\). Polarize the boundary defect in the [subcritical note](subcritical-singularity-defect-audit.md) to obtain the real symmetric matrix \(M\). The tests below concern a compatible solid missing \(\partial Q\), with at least one material component inside \(Q\). Its physical Cauchy data must agree with the measured continuation on the whole test boundary. Nonoccupancy gives identically zero full conormal residual.

## 1. Soft holes and the one remaining positive phase

Extend each \(u_\alpha\) by zero into the sound-soft material in \(Q\). The differences \(v_\alpha=\tilde u_\alpha-u^0_\alpha\in H^1_0(Q)\) have
\[
                        M_{\alpha\beta}=a_Q(v_\alpha,v_\beta).
\]
The map from the two real phase coefficients to \(W=\operatorname{span}\{v_1,v_2\}\) is injective. If \(v=0\), its regular lift vanishes on open material and hence throughout \(Q\), while its actual real physical phase vanishes on an open fluid subset, contradicting the traveling incidence by continuation. The spectral form on \(H^1_0(Q)\) is nondegenerate with negative index \(N_Q\); its maximum dimension of a nonpositive subspace is also \(N_Q\), by injective projection onto the strictly negative eigenspace. Therefore
\[
                         n_+(M)\ \ge\ 2-N_Q .
\]
In particular \(\lambda_{\max}(M)>0\) whenever \(N_Q=1\), including when the other eigenvalue vanishes. An occupied guard with one negative slot cannot have a negative semidefinite two-phase defect.

For a compactly contained certified open fluid region \(T\), \(W\) is energy-orthogonal to \(H^1_0(T)\). One can adjoin its entire nonpositive spectral subspace to any nonpositive subspace of \(W\) with zero intersection: a field \(v\in W\) supported in \(\bar T\) vanishes in the open material, giving \(u^0=0\) everywhere, and then the actual physical real phase vanishes on an open fluid collar. For disjoint such control domains,
\[
                n_+(M)\ \ge\ 2-N_Q+\sum_i N_{\le}(T_i).
\]
Every one of these lower control counts includes eigenvalues exactly at \(k^2\). With one negative slot a single free control with Rayleigh quotient at most \(k^2\) already forces positive definiteness.

If the full fluid shell \(\Omega=Q\setminus K\) is used instead, the intersection \(W\cap H^1_0(\Omega)\) consists exactly of the actual phases whose measured outer Dirichlet trace is zero. All of them are in the radical of the shell form. Indeed zero trace makes the empty regular lift identically zero, and conversely agreement with an element of \(H^1_0(\Omega)\) forces the lift to vanish on open material. If \(r\) is the real rank of the two measured traces on \(\partial Q\), this gives the sharper necessary inequality
\[
                n_+(M)\ \ge\ r+N_\le(\Omega)-N_Q .
\]
It follows by adjoining all nonpositive shell modes and subtracting the maximum overlap \(2-r\). A measured trace of rank less than two therefore requires genuine shell eigenmodes.

Every zero-trace phase in that overlap lies in the kernel of \(M\), since \(W\) is orthogonal to the whole shell test space. In a one-slot guard, measured real trace rank one consequently forces the **exact** signature \((0,+)\) whenever the guard is occupied by soft material.

**What worked.** Unique continuation makes the two measured phases independent as interior energy corrections. Their signed energies consume a finite number of actual negative slots. **Limit.** A negative individual phase is compatible with an enclosed soft solid when the regular guard has crossed its first Dirichlet pole.

## 2. Measured Schur compression using an empty-domain source solve

Let \(T\subset Q\) be a known common-fluid open region on which the selected native field agrees with the putative physical solution. Choose independent real \(f_i\in C_c^\infty(T)\), solve the regular zero-outer-trace controls
\[
            (-\Delta-k^2)\psi_i=f_i\quad\text{in }Q,\qquad \psi_i|_{\partial Q}=0 ,
\]
and form the finite real blocks
\[
        B_{\alpha i}=\int_T(u_\alpha-u^0_\alpha)f_i,\qquad
        C_{ij}=\int_T f_i\psi_j .
\]
The entries are measured or determined by the known empty region. The controls can extend into the unknown material. Their Gram entries with \(v_\alpha\) are still exactly \(B_{\alpha i}\) by the weak inhomogeneous equation and zero outer trace. The span of the controls and \(W\) is a direct sum: any vector in the intersection is homogeneous on \(T\), so all its source coefficients vanish there.

If \(C\) is nonsingular, congruence reduction of the block Gram on this actual interior subspace gives
\[
         n_{\le0}\big(M-BC^{-1}B^{\mathsf T}\big)
                        \ \le\ N_Q-n_-(C).
\]
Here \(n_{\le0}\) counts zero eigenvalues of the displayed finite matrix as well. In particular, with one negative guard slot and one certified \(c=C_{11}<0\), the explicit matrix
\[
                              M+\frac{bb^{\mathsf T}}{|c|}
\]
must be **strictly positive definite**. On the phase line orthogonal to the measured column \(b\), the original energy is itself strictly positive. Positive controls can also be retained; their Schur contributions subtract known squares and give stronger failure tests. Failure forces the proposed solid to intersect \(\partial Q\) or the supposedly free support region, assuming its required boundary/volume data agree there.

Negative controls need not be Dirichlet modes of \(T\). For example let \(T=Q\setminus\bar H\) be a known free outer collar with smooth interior \(H\) whose spectrum avoids \(k^2\). In the Hilbert topology of \(H^1_0(Q)\), take the closed span \(L\) of the resolvent controls with sources in \(T\). Its energy-orthogonal complement is \(H^1_0(H)\) zero-extended to \(Q\), because orthogonality to all those controls is exactly vanishing in \(T\). The form on \(H^1_0(H)\) is boundedly invertible in the Dirichlet norm by its spectral decomposition. Consequently \(H^1_0(Q)=L\oplus_a H^1_0(H)\): for any outer vector solve the induced functional on \(H^1_0(H)\) and subtract its representative. The double orthogonal complement recovers the closed \(L\) since the full form is also invertible. The negative index of \(L\) is exactly \(N_Q-N_H\). Finite source combinations in \(T\) can approximate a basis for that many strictly negative directions while preserving negativity. Thus \(N_Q\) negative controls exist whenever the complementary uncertainty region \(H\) is subcritical, even if the collar \(T\) itself has very high first Dirichlet eigenvalue. Controls drawn from any dense real test-function list suffice to find a strictly negative nonsingular minor by finite search. An arbitrarily narrow unspecified free collar does not automatically meet this index condition.

This collar calculation gives completeness of the source controls. Glue each observed phase on \(T\) to its regular empty \(H\)-extension to form \(s_\alpha\). Then \(z_\alpha=s_\alpha-u_\alpha^0\) belongs to \(L\) by its homogeneous interior equation, and agrees with the unknown \(v_\alpha\) on \(T\). Its energy pairings with all controls are therefore exactly the measured values \(B\). Shell integration gives \(M_Q-\operatorname{Gram}_a(z)=M_H\), even for merely native data on \(T\). Start a finite source hierarchy with all \(N_Q-N_H\) negative directions in \(L\), then add a dense list of independent sources. The energy-orthogonal complement of this fixed maximal negative subspace inside \(L\) is positive with norm equivalent to \(H^1\), since the split forms are boundedly invertible and only finitely many negative directions occur. All later orthogonalized additions are positive. The measured Schur complements decrease in Loewner order to \(M_H\): their error is precisely the positive Gram matrix of the unresolved \(z_\alpha\) tails, bounded in matrix norm by a constant times the sum of squared \(H^1\)-approximation errors. Thus a strictly negative inner-guard phase is detected by finitely many outer source controls, and the limiting test requires no direct measurement of an interior conormal.

When \(k^2\) is a Dirichlet eigenvalue of \(Q\), restrict the measured real phases to the subspace \(A\) whose boundary traces \(f_\alpha\) satisfy \(\int_{\partial Q} f_\alpha\partial_\nu\phi=0\) for each resonant Dirichlet mode \(\phi\). Choose regular lifts orthogonal in \(L^2\) to that kernel and controls with sources orthogonal to it. The polarized variational defect on \(A\) is independent of adding kernel modes to compatible lifts; the cross terms on such boundary data vanish by the same compatibility conditions. In the quotient of \(H^1_0(Q)\) by the kernel, the measured corrections and source controls are still independent. Indeed a linear combination which is a global homogeneous kernel mode first has zero source on \(T\). If a remaining \(v_\alpha\) equals a kernel mode \(\phi\), the open material has \(\phi=-u^0_\alpha\); analytic continuation gives this equality on \(Q\) and hence vanishing of the actual extended real field. This is impossible for a nonzero real phase. The block inertia bound on \(A\) therefore uses the same \(N_Q\) **strictly below** \(k^2\), with the ambient phase dimension replaced by \(\dim A\). At exact simple first resonance at least one measured real phase is compatible.

**What worked.** Finite source controls measure cross terms through the continued wave, even when the controls themselves pass through the hidden region. At one negative slot a single well-chosen empty-domain solve restores strict two-phase positivity after a known rank-one correction. **Limit.** A collar can reveal fewer negative modes than the full guard if those modes persist in the complementary uncertainty region.

## 3. Hard components and spectra of the two pieces

For a purely hard enclosed material \(K\) put \(\Omega=Q\setminus K\). For each phase define \(w_\alpha=u_\alpha-u^0_\alpha\) on the fluid. This has zero outer trace. The physical hard solution is energy-orthogonal on \(\Omega\) to every zero-outer-trace test, since its conormal vanishes on the inner walls. Expansion gives the opposite signed exact identity
\[
        M_{\alpha\beta}=-a_\Omega(w_\alpha,w_\beta)
                         -a_K(u^0_\alpha,u^0_\beta).
\]
The two vectors \((w_\alpha,u^0_\alpha|_K)\) in \(H^1_{\partial Q}(\Omega)\oplus H^1(K)\) are independent: vanishing of the second component implies vanishing of the regular lift by continuation, then vanishing of the first forces vanishing of that actual physical real phase. Counting the full nonpositive dimensions of the two forms therefore gives
\[
       n_-(M)\ge 2-N_\le^{D,N}(\Omega)-N_\le^{N}(K).
\]
The first problem is Dirichlet on \(\partial Q\), Neumann on \(\partial K\); the second is pure Neumann, with the constant counted separately on every connected component. In particular one connected hard component with just its constant at or below \(k^2\) and a strictly subcritical mixed exterior forces a strictly negative measured quadrature. This bound depends on the geometry and label. The following physical examples exclude a universal same-sign conclusion across all labels.

One can always subtract the original nonpositive guard slots from the cost. Use \(Z_\alpha=(w_\alpha,-u^0_\alpha|_K)\), which has the same Gram. The entire conforming subspace \(JH^1_0(Q)\), \(J\psi=(\psi|_\Omega,\psi|_K)\), is orthogonal to \(Z\) because \(a_\Omega(u_\alpha,\psi)=a_Q(u^0_\alpha,\psi)=0\). It meets \(Z\) trivially. A conforming \(Z_\alpha\) would have matching interface traces, forcing \(u_\alpha=0\) on the hard wall, alongside its zero normal derivative; uniqueness for zero Cauchy data violates traveling incidence for that real phase. Adjoining the nonpositive conforming modes therefore yields the spectral-shift bound
\[
        n_-(M)\ \ge\
          2-\big[N_\le^{D,N}(\Omega)+N_\le^N(K)-N_\le^D(Q)\big].
\]
Only the number of new nonpositive slots caused by cutting along the hard walls enters. At exact guard resonance apply the compatible-phase reduction of Section 2 with \(\dim A\) in place of two. Resonances of either broken piece are allowed in the displayed count.

## 4. Sharp physical spheres with one negative slot

Scale \(k=1\), use a concentric true sphere \(B_a\) in three dimensions, and a test sphere \(Q=B_R\), \(R=\pi+\epsilon\), with \(0<\epsilon\ll1\). The empty \(Q\) has precisely one negative Dirichlet slot; its first nonradial eigenfrequency is strictly above \(\pi/R\). Let \(j_\ell,y_\ell\) be the real spherical Bessel functions. In the usual plane-wave normalization the total radial factor in sector \(\ell\) is
\[
  i^\ell(2\ell+1)e^{i\delta_\ell}
  h_\ell(r),\qquad h_\ell=j_\ell\cos\delta_\ell-y_\ell\sin\delta_\ell ,
\]
times \(P_\ell(d\cdot\omega)\). Here \(\tan\delta_\ell=j_\ell(a)/y_\ell(a)\) for a soft true sphere and \(\tan\delta_\ell=j'_\ell(a)/y'_\ell(a)\) for a hard one. These choices impose the boundary condition and leave an outgoing scattered part. The Wronskian \(j_\ell y'_\ell-j'_\ell y_\ell=r^{-2}\) gives the exact matrix
\[
    M=-4\pi\sum_{\ell\ge0}(2\ell+1)\sin\delta_\ell
               \frac{h_\ell(R)}{j_\ell(R)}\,e_\ell e_\ell^{\mathsf T},\qquad
    e_\ell=\big(\cos(\ell\pi/2+\delta_\ell),\ \sin(\ell\pi/2+\delta_\ell)\big).
\]

For either label choose small fixed \(a>0\) with \(\sin\delta_0\ne0\). Since \(j_0(\pi+\epsilon)=-\epsilon/\pi+O(\epsilon^2)\), \(y_0(\pi)=1/\pi\), its rank-one coefficient tends to \(-\infty\). All other mode contributions remain bounded continuously at \(R=\pi\). For the soft sphere one eigenvalue is therefore strictly negative for sufficiently small \(\epsilon\) and Section 1 forces the other to be strictly positive. This attains the one-slot lower bound.

For the hard sphere use the phase unit vector \(e_0^\perp\), which kills the entire radial sector at every radius. For all sufficiently small \(a\), its energy at \(R=\pi\) is strictly negative. Indeed \(\delta_1=a^3/6+O(a^5)>0\), \(h_1(\pi)/j_1(\pi)=1+O(a^3)\), and \(|e_1\cdot e_0^\perp|=1+O(a^6)\). The higher sectors cannot reverse its sign: all sufficiently high \(\ell\) have \(j_\ell(\pi)>0,\ y_\ell(\pi)<0,\ j'_\ell(a)>0,\ y'_\ell(a)>0\), by the fixed-argument, large-order series uniformly for \(0<a\le a_0\). Hence their summands are nonpositive. For the finitely many other \(\ell\ge1\), \(j_\ell(\pi)\ne0\), \(h_\ell(\pi)/j_\ell(\pi)\to1\), and the small-argument leading coefficients have \(\tan\delta_\ell>0\). Standard large-order bounds also give normal convergence near \(R=\pi\) after omitting \(\ell=0\). Thus the \(e_0^\perp\) energy remains strictly negative nearby, and its off-diagonal pairing with \(e_0\) remains bounded. The diverging negative radial term makes **both** eigenvalues negative. [NIST Bessel definitions and relations](https://dlmf.nist.gov/10.47) · [Large-order expansions](https://dlmf.nist.gov/10.19)

For any fixed test radius \(\pi<R<4\), a sufficiently tiny soft radius \(0<b<R-\pi\) instead gives a **positive definite** defect. The exterior concentric shell has its radial first Dirichlet eigenvalue \(\pi^2/(R-b)^2<1\); shrinking the shell slightly away from both walls retains this strict inequality and provides the unused control of Section 1. This establishes all three signatures using the same guard and moving only known physical sphere parameters and labels.

For an independent scale check the [runnable partial-wave calculation](check-supercritical-sphere-inertia.js) at \(R=\pi+10^{-6}\) gave the following matrix eigenvalues with sectors \(0,\dots,10\).

| True condition | Radius | Smaller eigenvalue | Larger eigenvalue |
| --- | ---: | ---: | ---: |
| Soft | 0.2 | \(-4.95986\,10^5\) | \(0.0945047\) |
| Hard | 0.2 | \(-85.2064\) | \(-0.0496327\) |
| Soft | \(10^{-7}\) | \(1.25664\,10^{-20}\) | \(1.13097\,10^{-6}\) |

These finite truncations illustrate the rigorous signs from the parameter choices above. The exact \(\epsilon\)-asymptotic proofs do not require a numerical tail bound at the displayed settings.

The strict positive and negative signatures also occur for **genuinely mixed** generators with one soft and one hard component in this same guard. Start with either strict-sign example and add a separated vanishing-radius sphere of the opposite label in its free interior. The physical Cauchy data on the fixed enclosing sphere converge in \(C^1\) to those without the new sphere. One justification truncates outside a fixed larger sphere and uses the outgoing DtN. Fill a shrinking soft hole by zero, or fill a shrinking hard hole by rescaling a fixed annular \(H^1\) extension to the ball, subtracting its annular mean before extension so the gradient bound is scale independent. Local \(L^2\) compactness and removability of the point pass the equation to the fixed domain; test first away from the point. If the original exterior \(H^1\) norms were unbounded, normalize them to one: the homogeneous outgoing limit is zero by uniqueness, strong \(L^2\) and the real energy identity on the actual variable fluid then make its gradients tend to zero. At the outer sphere one can take a slightly larger truncation and use interior elliptic estimates in the free collar for convergence of its Cauchy data, or use the outgoing DtN's nonpositive principal part for the same energy argument. This contradiction proves the uniform bounds. The physical limit is the original solution and smooth convergence in the measuring collar follows. The matrix varies continuously since the empty guard stays nonresonant. Thus fixed-label counts alone, even one of each, cannot force either sign in a one-slot supercritical guard.

**What worked.** The actual sphere's monopole couples to the pole of the empty Dirichlet map, while the orthogonal physical phase keeps a finite, label-sensitive dipole response. **Limit.** A sign test cannot distinguish the sound condition of an arbitrary occupied mixed guard by eigenvalue counts of \(Q\) alone.

## 5. Two genuinely occupied negative slots can consume both soft phases

The threshold \(N_Q\le1\) for a necessarily positive extreme eigenvalue is also sharp among **purely soft** physical examples in a connected smooth three-dimensional guard. Take \(k=1\), two fixed equal small sound-soft spheres centered at \(c_1,c_2\), separated by a large distance \(L\) with \(d\cdot(c_2-c_1)=2\pi m+\pi/2\). Their local incident fields, meaning the applied plane plus the scattering from the other sphere, have respective monopole coefficients \(p_i=e^{id\cdot c_i}+O(L^{-1})\) in the regular expansion about \(c_i\). Indeed the fixed one-sphere solution operator is bounded on its trace space, its outgoing kernel and derivatives at the distant sphere are \(O(L^{-1})\), and the two cross-operators solve by a norm-convergent reflection series for large \(L\). A regular incident expansion's monopole equals its center value.

On \(r=|x-c_i|=\pi\) the true total spherical mean is \(p_i e^{i\delta_0}h_0(\pi)\), using the same isolated-sphere response from Section 4, since separation acts on the *local incident* harmonics. The common factor is nonzero. Consequently the real and imaginary vectors of these two means are independent in the real phase plane for large fixed separation. For the two initially disjoint ball guards \(Q_i=B_{\pi+\epsilon}(c_i)\) the measured defects add. The rank-one negative divergences of their empty monopole DtN multipliers now give a **negative definite** leading term of order \(1/\epsilon\), while the total flux and all nonradial empty contributions stay bounded. At a sufficiently small fixed \(\epsilon>0\) the combined \(M\) is strictly negative definite, with exactly two unoccupied-domain Dirichlet eigenvalues below \(k^2\).

Join the two guard balls by a smooth neck of thickness tending to zero along a fixed segment. Take domains containing the two open balls and differing from them only in a shrinking neighborhood of the segment and lip junctions. Their Dirichlet spaces converge in the Mosco sense to \(H^1_0(Q_1\cup Q_2)\) in a common fixed containing ball. Recovery follows from compact smooth tests in the two balls. A weak Sobolev limit of zero extensions vanishes a.e. off the two closed balls, because the connecting segment has zero volume; the two smooth separated ball boundaries give the limiting zero traces. Compact \(L^2\) embedding and min-max then give eigenvalue convergence, and the resolvents at \(k^2=1\), away from the limit spectrum, converge strongly from a fixed \(L^2\) source into \(H^1_0\) after zero extension. For the latter, compactness and normalization bound the inverses, weak variational convergence identifies the limit, and the energy identity promotes the convergence to the Dirichlet norm.

To see convergence of the measured matrices without variable boundary derivatives, choose a fixed cutoff of each actual real field \(g=\chi u\), zero in a neighborhood of both material spheres and equal to \(u\) outside compact subballs of the original guards. Extend it smoothly through the material by zero. The fixed \(L=(-\Delta-k^2)g\) and \(\tilde u-g\) are supported in those subballs. For each connected guard the soft correction is exactly
\[
                      v_Q=\tilde u-g+(-\Delta_Q^D-k^2)^{-1}L.
\]
It converges strongly in \(H^1\) under the preceding neck limit, so the defect Gram converges. The strict negative signature and precise count of two negative guard modes persist for all sufficiently thin positive necks.

If a connected true solid is required, fix such a guard and connect the two small true spheres by a much thinner smooth solid tube lying inside it. In three dimensions the limiting new line segment has zero \(H^1\) capacity; a logarithmic cylindrical cutoff, smoothed near its two tips, verifies this. The exterior Dirichlet spaces in a fixed truncated ball then converge by cutting compact smooth recovery tests off the polar segment while retaining zero trace on the two true spheres. The outer outgoing problem and its Cauchy data on the fixed guard converge by the usual compactness-normalization argument. Strict negative definiteness persists. This example has one connected smooth soft true solid, one connected smooth test guard and a single fixed incident wave.

**What worked.** Two negative empty-domain slots responding to two distinct physical incident phases exhaust the two-dimensional real measurement space. **Limit.** The construction uses the order of limits \(L\) large, then \(\epsilon\) small, then the guard and material necks small. It supplies an existence counterexample to a universal sign assertion, without a numerical lower bound on admissible neck width.
