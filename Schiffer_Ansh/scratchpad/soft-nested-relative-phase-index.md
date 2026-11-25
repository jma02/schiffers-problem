# The Dirichlet shell counting function from the relative scattering phases of two nested soft solids

For strictly nested nonempty bounded admissible sound-soft solids \(K\Subset D\) let \(A=D\setminus\bar K\), let \(S_K,S_D\) be their unitary scattering matrices at the prescribed \(k>0\) in a free-identity angular convention, and set \(V=S_K^*S_D\). For either obstacle choose \(\Phi(k)=\arg\det S(k)\) continuously from zero frequency. Define \(N_A^{\le}(k^2)\) as the number of bounded shell Dirichlet eigenvalues at most \(k^2\), counting multiplicity. If \(\lambda\ne1\) is an eigenvalue of \(V\), write \(\beta(\lambda)\in(0,2\pi)\) for its clockwise angle from 1. Then
\[
 \Phi_K(k)-\Phi_D(k)=2\pi N_A^{\le}(k^2)+\sum_{\lambda\ne1}\beta(\lambda).
 \tag{1}
\]
The series counts multiplicity and converges. Hence
\[
 \Phi_K-\Phi_D\ \ge\ 2\pi N_A^{\le}(k^2)+\|S_D-S_K\|_1
      \ >\ 2\pi N_A^{\le}(k^2).
 \tag{2}
\]
A one-plane-wave collision requires two independent real physical shell eigenfunctions at \(k^2\) on each connected shell room, as well as each room's strictly lower first eigenvalue. For \(p\) connected shell rooms it thus requires **\(\Phi_K-\Phi_D>6\pi p\)**. Formula (1) also recovers the entire shell count, including the multiplicity at a resonance by a one-sided frequency limit. These multistatic phases and operators can be computed for proposed candidates. The original measured column alone supplies neither scattering operator. [Earlier positive-barrier path and returning-input count](nested-one-wave-finite-jet-and-phase.md)

## 1. Independent check of the sealed resonance obstruction

In the [separated wall form limit](filled-wall-limit-resonant-band.md), fix a sealed interior eigenfrequency \(k_*\) of multiplicity \(m\), and a unit cut \(z\) outside \(\sigma(S_D(k_*))\). Necessarily \(z\ne1\). On a large sphere impose jointly the radial standing functions \(r^{-\alpha}(H^{(2)}_{l+\alpha}+zH^{(1)}_{l+\alpha})(kr)\), with arguments understood on the Hankel factors, \(\alpha=(n-2)/2\). A constant complex phase makes each standing function real. A generic radius avoids its countably many scalar zeros, and the large-order singular Hankel term gives real DtN symbol \(-(l+n-2)/R+O(1/l)\) uniformly on a neighborhood of \(k_*\). Under the separated space limit this fixed-cut form is uniformly lower semi-bounded, with a nonnegative leading boundary operator and a compact trace remainder. Finite-dimensional trial recovery, weak lower compactness and strong \(L^2\) compactness ensure convergence of its negative index at every nearby nonresonant endpoint. The limiting form index splits into the exterior index, constant here, plus the interior Dirichlet count.

For each sufficiently small fixed frequency interval surrounding just \(k_*\), the finite-stage negative index changes by exactly \(m\) between the endpoints for all sufficiently late stages. The cut form is continuous (in fact real-analytic here) and has compact resolvent, so the total crossing multiplicity is at least \(m\); it need not occur at a single frequency or in \(m\) independent incident channels at the same frequency. Its zero modes are exactly scattering eigenchannels at \(z\): dividing their traces by the standing radial coefficients produces factorially decaying incoming amplitudes, and zero outer trace would give zero Cauchy data in the connected exterior. Thus the original operator-norm gap bound and the diagonal \(k_j\to k_*\) hold as stated. This proof uses the two form convergence properties, not just geometrical wall Hausdorff convergence.

At a witnessing frequency the Hilbert–Schmidt difference is at least the operator difference; the maximum incoming-column \(L^2\) discrepancy is at least the latter divided by the square root of the sphere's area, up to the fixed scattering normalization. This permits a varying direction. No derivative bound uniform over the shrinking resonant walls is implicit. With independently established equicontinuity of those columns in the incoming direction, a convergent subsequence of the maximizing directions would witness a fixed direction as well. The reflection counterexample in the source is physical: smooth symmetric roundings of a box with a unique longest side preserve the odd, simple, isolated second Dirichlet mode by variational convergence in each symmetry sector. The perpendicular incident plane wave lies entirely in the even sector. The even sector has a uniformly invertible limiting problem on the interval in question, and symmetrizing the recovery tests preserves form convergence. That column converges uniformly through the odd sealed resonance despite the full-operator obstruction.

## 2. Compare negative indices at one prescribed real energy

Use the proof interpolation from the earlier note, on the physical exterior of \(K\), adding \(t1_A\), \(0\le t<\infty\), and writing \(S(t)\) for its scattering matrix. The obstacle \(D\) is the endpoint at infinity. The angular kernels converge smoothly there; the positive energy estimate and uniqueness justify the endpoint even when \(k^2\) is a Dirichlet eigenvalue in \(A\). Its lifted clockwise phase is \(\Phi_K-\Phi_D\). The finite positive generator follows by differentiating with respect to \(t\). These facts were established in §7 of the earlier note. We now use the endpoint index of a selfadjoint standing form.

For the simpler scalar standing boundary cut \(z\) of §1, choose it outside both endpoint spectra; almost every \(z\) qualifies. On the truncated exterior of \(K\) the forms are
\[
 a_t(v)=\int (|\nabla v|^2-k^2|v|^2)+t\int_A|v|^2
           -\langle L\gamma_Rv,\gamma_Rv\rangle.
\]
Their finite negative index decreases exactly by the sum of the crossing multiplicities as \(t\) increases. Indeed the derivative \(\int_A|v|^2\) is strictly positive on each nonzero kernel vector by unique continuation, and the endpoint limit is the same form on the exterior of \(D\) by the positive penalty. Uniform Gårding control, strong bounded-ball \(L^2\) compactness and weak limits vanishing on \(A\) show that the index eventually equals the end index if that end has zero kernel. At \(t=0\) the subspace obtained by imposing zero trace on \(\partial D\) splits into the exterior of \(D\) plus \(H^1_0(A)\). Thus
\[
       \operatorname{ind}_-(a_0)-\operatorname{ind}_-(a_\infty)
                      \ge N_A^{<}(k^2).
 \tag{3}
\]
If \(k^2\) itself is a shell eigenvalue, raise \(k\) slightly and then let it decrease to the target. The endpoint indices are constant near the target whenever the standing cut and its graph are regular, by their operator-norm continuity in the real energy. The right side becomes \(N_A^{\le}(k^2)\). Averaging these absolute scattering cut crossings already gives the weaker bound \(\Phi_K-\Phi_D\ge2\pi N_A^{\le}\). In the Birman–Krein description, imposing the additional wall in the exterior of \(K\) gives the direct sum of the exterior of \(D\) with the bounded shell; the latter count must be subtracted from the lifted exterior scattering phase in any spectral-shift comparison. Using a principal argument of the determinant at a single frequency would drop these full turns.

## 3. Relative standing channels give the trace-norm remainder

Fix a truncation radius \(R\) large enough to enclose \(D\). Choose \(z=e^{i\vartheta}\ne1\) away from the countably many exceptional cuts below. In incoming/outgoing Hankel channels impose the relation \(b=zS_K a\) at this frequency. Write \(H_\pm\) for the diagonal outgoing/incoming Hankel traces at \(R\), including the radial power, and primes for their radial derivatives. With \(H_+\) outgoing use \(T_0=H_-+zH_+\). Exclude the countable scalar comparison cuts for which a diagonal entry of \(T_0\) vanishes. Its inverse maps Sobolev trace distributions to factorially decaying angular coefficients. The scalar standing DtN \(L_0=T_0'T_0^{-1}\) is first order, with the symbol in §1. For the relative condition the trace map on a tentative scalar trace \(g\) is
\[
        g\longmapsto (I+M)g,\qquad
        M=zH_+(S_K-I)T_0^{-1}.
\]
Here \(H_+(S_K-I)\) acting on any \(L^2\) incoming channel is the physical scattered trace of \(K\), smooth on the fixed enclosing sphere. The same holds with \(H_+'\) for its normal derivative, uniformly on compact frequency intervals. These facts follow from the fixed smooth outgoing problem and the bounded entire incident Herglotz map. Thus \(M\) and \(M'=zH_+'(S_K-I)T_0^{-1}\) are smoothing operators on the sphere; the prime on \(M'\) here differentiates the outgoing radial factor only.

The Fredholm operator \(I+M\) is invertible unless \(z\in\sigma(S_K^*S_{B_R})\): a kernel would have zero physical outer trace for a nontrivial incoming field with outgoing amplitudes \(zS_K a\), which is precisely scattering by the soft comparison sphere. Conversely each such eigenchannel has the stated representation in the tentative trace space: its outgoing identity implies \(T_0 a=-zH_+(S_K-I)a\), a smooth trace. Discard those countably many comparison cuts. The resulting relative DtN
\[
                  L=(L_0+M')(I+M)^{-1}
\]
differs from \(L_0\) by a smoothing operator. Its boundary pairing is symmetric on smooth data by the Hankel Wronskian: for any two trace-channel pairs the difference of conjugate fluxes is a nonzero imaginary constant times \(\langle b_1,b_2\rangle-\langle a_1,a_2\rangle=0\), since \(zS_K\) is unitary. With real symmetric scalar \(L_0\) and bounded symmetric smoothing remainder this gives the selfadjoint trace form required in (3). The operators remain continuous locally in \(k\); the fixed sphere relation is graph-invertible in a neighborhood of the tested frequency. Also exclude the eigenvalues of \(V=S_K^*S_D\). Now the initial, final and comparison endpoint operators have no cut kernel, and all arguments of §2 apply. At each finite \(t\) the kernel is exactly the \(z\) eigenspace of \(V(t)=S_K^*S(t)\). Reconstruction of an incoming channel from a truncated trace uses \(T_0^{-1}(I+M)^{-1}\), and the outgoing extension is the sum of the scalar standing solution and the radiated field of \(K\), so it does not require separately continuing a growing high-degree outgoing series inward.

Let \(J_z\) be the total clockwise cut count. It is the negative index loss and satisfies \(J_z\ge N_A^{\le}(k^2)\). For the branch \(\operatorname{Arg}_z\in(\vartheta-2\pi,\vartheta)\) normalized at 1,
\[
      2\pi J_z=\Phi_K-\Phi_D+
                  \operatorname{tr}\operatorname{Arg}_z(V).
 \tag{4}
\]
This is scalar argument lifting: the phase decreases, and the principal sum jumps upward by \(2\pi\) at each clockwise crossing. The trace exists at fixed cuts because \(V-I\) is smoothing. As \(\vartheta\downarrow0\), the argument of each nonunit endpoint eigenvalue decreases to \(-\beta(\lambda)\). Differences from any fixed initial cut are nonpositive. Monotone convergence, using the lower bound in (4) and finiteness of the previous principal sum, gives convergence of the limiting series. In particular only finitely many endpoint eigenvalues can approach 1 from the counterclockwise side. The nonincreasing integer \(J_z\) stabilizes along regular small cuts. The following argument computes that integer. Since \(|1-e^{-i\beta}|\le\beta\), the trace-norm term in (2) follows. It is strictly positive for distinct obstacles by full-incidence uniqueness.

### 3a. Compute the stabilized index, including the resonant endpoint

Write \(G_K^+\) and \(G_K^-=\overline{G_K^+}\) for the outgoing and incoming Green kernels of \(-\Delta-k^2\) in the exterior of \(K\), both zero on its wall. At cut \(z=e^{i\vartheta}\) the Green kernel for the relative standing boundary in §3 is
\[
 G_{K,z}=\frac{zG_K^+-G_K^-}{z-1}
         =\Re G_K^+ +\cot(\vartheta/2)\Im G_K^+ .
\]
Indeed their difference is a homogeneous solution with zero physical wall trace. If \(w\) is the outgoing coefficient of \(G_K^+\) for a point source and \(v\) the incoming coefficient of \(G_K^-\), then \(w=S_K(-v)\). The displayed affine combination preserves the point source and has outgoing amplitude equal to \(zS_K\) times its incoming amplitude. Uniqueness of the invertible standing form at the initial obstacle gives the identity, first for interior point sources and then for surface densities by integration.

Let \(X=\{v\in H^1(B_R\setminus\bar K):v|_{\partial K}=0\}\), \(B:X\to Y=H^{1/2}(\partial D)\) the surjective trace map, and \(\mathcal A:X\to X^*\) the invertible selfadjoint operator of the initial form. Then \(M_z=B\mathcal A^{-1}B^*:Y^*\to Y\) is the trace on \(\partial D\) of the standing single layer. Write \(M_z=R+cI\), \(c=\cot(\vartheta/2)\), where \(R,I\) are the real and imaginary Green kernel single-layer traces, respectively. The real part obeys \(R\ge c_0\|\cdot\|_{H^{-1/2}}^2-\text{compact form}\) for some \(c_0>0\). To see this without any global smooth-kernel assumption, the native Green correction to the free outgoing kernel is smooth near \(\partial D\times\partial D\) by positive separation. The real free Helmholtz and positive Yukawa single-layer traces have the same principal elliptic singularity, hence their difference is compact \(H^{-1/2}\to H^{1/2}\). The positive Yukawa trace is coercive by the whole-space energy and the bounded right inverse of the trace. This argument also applies on a compact \(C^2\) wall using a cutoff resolvent identity: the difference of the free kernels restricted to a neighborhood of the wall acts on a surface source by first solving in \(H^1_{\rm loc}\), then solving once more with an \(L^2_{\rm loc}\) right-hand side and smooth off-diagonal errors. Its trace consequently gains compactness.

The radiated flux identity gives \(\langle I\rho,\rho\rangle=C_k\|u_\rho^\infty\|^2\ge0\), where \(u_\rho\) is the native outgoing single layer and \(C_k>0\). Its nullspace \(E\) consists precisely of the conormal jumps on \(\partial D\) of the \(k^2\) Dirichlet shell eigenfunctions. In one direction Rellich uniqueness gives \(u_\rho=0\) in the entire connected exterior of \(D\); the trace on \(\partial D\) vanishes, so the field remaining in \(A\) is a shell eigenfunction. Conversely extending a shell eigenfunction by zero in the exterior of \(D\) gives a native outgoing solution with its jump as the source and zero far field. Unique continuation or the layer jump makes this correspondence injective. Thus \(\dim E=m=\dim\ker(-\Delta_A^{\rm Dir}-k^2)\), and \(R\rho=0\) for \(\rho\in E\) since the full outgoing trace and \(I\rho\) both vanish.

Using Hilbert Riesz identifications on \(Y^*\), \(M_z\) vanishes on \(E\) and is coercive on \(E^\perp\) for every sufficiently large \(c\). Otherwise there are unit vectors \(\rho_j\in E^\perp\) with \(c_j\to+\infty\) and \(\langle(R+c_jI)\rho_j,\rho_j\rangle<c_0/2\). Boundedness of \(R\) implies \(\|I^{1/2}\rho_j\|\to0\). Every weak accumulation point belongs to \(E\cap E^\perp=0\), so the compact error in the Gårding bound vanishes and \(\liminf\langle R\rho_j,\rho_j\rangle\ge c_0\), a contradiction.

For completeness, write \(P=\mathcal A^{-1}B^*\), \(X_0=\ker B\), \(a=a_0\). Then \(P(Y^*)=X_0^{\perp_a}\), since every continuous functional vanishing on \(X_0\) factors through the surjective trace. The nullspace of \(a|_{X_0}\) is \(PE\), because \(BP=M_z\). Its Hilbert complement \(H\) in \(X_0\) is nondegenerate with bounded inverse on \(H\) by the Fredholm property of this restricted form; it has its full negative index. The subspace \(P(E^\perp)\) is closed, uniformly positive and \(a\)-orthogonal to \(H\). Split off both subspaces orthogonally for \(a\). The finite-dimensional nondegenerate remainder has dimension \(2m\): \(X_0/H\) has dimension \(m\), and \(X/(X_0+P(E^\perp))\) has dimension \(m\) since \(BP(E^\perp)=\operatorname{range}M_z\) has codimension \(m\) in \(Y\). The remainder contains the \(m\)-dimensional totally isotropic subspace \(PE\), so has exactly \(m\) positive and \(m\) negative directions. Therefore
\[
 \operatorname{ind}_-(a_0)=\operatorname{ind}_-(a_0|_{X_0})+m
   =\operatorname{ind}_-(a_\infty)+N_A^<(k^2)+m.
\]
For every sufficiently small **regular** \(\vartheta>0\) this proves \(J_z=N_A^{\le}(k^2)\) directly at the prescribed energy, including a resonant one. Passing to the cut limit in (4) proves (1). The classical free-interior planar phase-count formulas provide useful comparison with this relative two-obstacle derivation. [Eckmann and Pillet, spectral duality](https://www.numdam.org/item/AIHPA_1995__62_4_383_0.pdf)

### 3b. Multiplicity test for a single returning plane wave

On each connected shell room, the two real quadratures of the physical one-wave total must be linearly independent. A real dependence on an open room would extend through the connected exterior of \(K\), contradicting the incoming traveling-wave asymptotic. The room therefore contributes multiplicity at least two at the precise frequency, and has a lower ground state since its first Dirichlet eigenvalue is simple. Thus the right-continuous count in (1) must jump there by at least \(2p\). In particular there is also a test using only candidate multistatic data on arbitrarily short left neighborhoods of \(k\). Put \(B(k)=\sum_{\lambda\ne1}\beta(\lambda)\) for \(V(k)\). Continuity of the lifted determinant and (1) give
\[
   \lim_{s\uparrow k}B(s)-B(k)=2\pi\dim\ker(-\Delta_A^{\rm Dir}-k^2).
\]
A single-wave collision therefore requires a downward jump of at least \(4\pi p\) in this angular phase sum, with no determinant branch to unwrap.

If both obstacles are invariant under a finite group of rigid motions with linear parts \(G\), let \(q=|Gd\cup(-Gd)|\). A returned wave in direction \(d\) gives returned waves for every \(e\in Gd\) by symmetry, up to harmless translation phases, and their complex conjugates have incoming atoms in the directions \(-e\). More precisely the incoming amplitude of a time-reversed returned total in the free-identity convention has the unique nonzero delta atom in direction \(-e\) and a smooth remainder because \(S_K-I\) is smoothing. Choose one such total for each of the \(q\) distinct atoms. They are complex-linearly independent by their incoming singular parts. The map taking their span to the \(k^2\)-eigenspace of each individual shell room is injective by unique continuation in the connected exterior of \(K\). Hence the shell count jump is at least \(pq\), and (2) implies \(\Phi_K-\Phi_D>2\pi p(q+1)\). In particular a continuously rotating orbit of infinitely many incident directions excludes the original collision by finite multiplicity. These rank conclusions are the single-column input to the multistatic identity.

## 4. Endpoint checks in concentric three-dimensional balls

At \(k=1\) write \(a<b\) for the radii. In spherical degree \(l\), the ratio scattering eigenvalue is \(e^{-2i\theta_l}\), where
\[
 \theta_l=\int_a^b p_l(x)\,dx,\qquad
 p_l(x)=\frac1{x^2|h_l^{(1)}(x)|^2}.
\]
The Dirichlet shell count in that angular sector is \(\lfloor\theta_l/\pi\rfloor\). One way to see this is to start the real radial solution with a Dirichlet zero at \(a\). Its successive zeros occur when the strictly increasing Hankel argument has advanced by a positive integer times \(\pi\), and Sturm oscillation counts Dirichlet levels at most the tested energy, including a zero at \(b\). With multiplicity \(2l+1\), this gives **equality** \(J=N_A^{\le}\) in (1) for these pairs; the positive remainder is exactly \(2\pi\sum_l(2l+1)\{\theta_l/\pi\}\). On the other hand the actual normalized plane column has squared difference
\[
   \|(S_{B_b}-S_{B_a})\delta_d\|^2
        =\frac1{4\pi}\sum_l(2l+1)4\sin^2\theta_l ,
\]
by the spherical harmonic addition theorem, independently of \(d\).

The identity \(p_l^{-1}=\sum_{m=0}^l c_{lm}x^{-2m}\) has positive coefficients, \(c_{l0}=1\), and
\[
 c_{l,m+1}=\frac{2m+1}{2(m+1)}[l(l+1)-m(m+1)]c_{lm}.
\]
Indeed \(v=xh_l^{(1)}\) solves \(v''+[1-l(l+1)/x^2]v=0\). Its squared modulus is a finite even polynomial in \(x^{-1}\) by the elementary spherical Hankel recurrence and normalization at infinity. Substituting into \(P'''+4(1-l(l+1)/x^2)P'+4l(l+1)P/x^3=0\) gives the stated coefficients.

For \(a=1,b=5/2\) an exact rational computation proves
\[
            2.6555< (\Phi_K-\Phi_D)/(2\pi)<2.7572 .
\]
The endpoint-only necessary threshold of \(6\pi\) distinguishes the columns where the previous total-phase-only threshold of \(4\pi\) did not. The geometry test and the earlier cut-by-cut criterion already distinguish these balls. The shell has no eigenmode at 1 since every \(\theta_l\le b-a<\pi\). The computation brackets the monotone speeds by left and right Riemann sums of rational values, up to degree 24 with 128 cells. For the tail use \(c_{l2}=3(l-1)l(l+1)(l+2)/8\) and the telescoping identity \((2l+1)/[(l-1)l(l+1)(l+2)]=1/[(l-1)(l+1)]-1/[l(l+2)]\). [Rational phase calculation](soft_nested_phase_endpoint_check.py)

At an exact shell resonance take \(b=a+\pi\). The monopole returns exactly, \(\theta_0=\pi\), but \(\theta_l<\pi\) for every \(l\ge1\) since \(p_l<1\). The endpoint shell count jumps by exactly one, the amount excluded by the single-wave rank test. More quantitatively, \(p_1(x)=x^2/(1+x^2)\) yields the explicit positive bound
\[
 \|(S_{B_b}-S_{B_a})\delta_d\|\ \ge\
   \sqrt{3/\pi}\sin(\arctan b-\arctan a),\qquad d\in S^2 .
\]
Thus one exact returning \(L^2\) eigenchannel at this prescribed resonance coexists with a proven gap for every traveling plane wave. The total phase budget grows without bound as \(a\to\infty\): throughout the radius interval at least \(O(a^2)\) modes have speed at least \(1/2\), by the following low-degree estimate.

For a countertest with no upper prior on the true size, take \(a=x,b=x+x^{-3/2}\) and let \(x\to\infty\), keeping the original wave number fixed. The recurrence gives \(c_{lm}\le[l(l+1)]^m\), so \(p_l(y)\ge1/2\) for \(l\le x/2\), \(x\) sufficiently large and \(x\le y\le b\). The same positive second coefficient gives \(p_l(y)\le\min(1,C(y/l)^4)\) for \(l\ge2\). Consequently \(\sum_l(2l+1)p_l(y)\asymp x^2\) and \(\sum_l(2l+1)p_l(y)^2\le Cx^2\) uniformly on the little radius interval. The unwrapped phase difference grows like \(\sqrt x\), while the actual far-column \(L^2\) difference is \(O(x^{-1/2})\) for every single traveling direction; the full Hilbert–Schmidt difference is also \(O(x^{-1/2})\). The shell count remains zero. Many individually small physical modal motions accumulate substantial determinant phase with little scattering-column separation.

**What worked.** The separated wall limit rigorously detects a true frequency crossing for a possibly varying angular eigenchannel. The relative standing Green kernel gives the exact interior count with its full endpoint multiplicity. The resonant ball example separates a returning eigenchannel from a prescribed plane column by a strictly positive explicit bound. **Where it stops.** A full-operator crossing or a large determinant phase alone gives no positive uniform lower bound for a preassigned angular column. The determinant lift requires the frequency branch or an equivalent candidate computation.
