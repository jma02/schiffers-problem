# A measured spectral-index test and its exceptional entire quadrature

Fix one traveling incident plane wave \(I=e^{ikd\cdot x}\), \(k>0\), in \(\mathbb R^N,\ N\ge2\). All obstacles are bounded admissible sound-soft obstacles, with arbitrary component count. Use the outgoing fundamental solution of \(-\Delta-k^2\), and normalize the measured column by its known dimension-dependent nonzero factor and sign so that
\[
 F(\omega)=\int_{\partial K} e^{-ik\omega\cdot y}q_K(y)\,ds_y,\quad
 q_K=\partial_{\nu_K}u_K,\quad u_K=I-Sq_K
\]
for every candidate \(K\). Here \(\nu_K\) points out of the solid. Set \(N_\le(G)=\#\{\lambda^D_j(G)\le k^2\}\), with multiplicity, and use \(N_<\) for strict inequality.

## Experiment 1. A two-by-two single-column matrix for the coupled room

Take a smooth bounded test domain \(B\) enclosing the possible \(K\), with \(k^2\) outside its Dirichlet spectrum and with the measured total field \(u\) known on a collar of \(\partial B\). A sufficiently large test sphere always has this collar by exterior continuation. Let \(f_1,f_2\) and \(g_1,g_2\) be the real and imaginary parts of \(u,\partial_{\nu_B}u\) there. Denote the real interior Dirichlet-to-Neumann operator of \(B\) by \(\Lambda_B\). Compute
\[
 M_{ij}=\int_{\partial B}f_i(g_j-\Lambda_B f_j),\qquad
 N_\le(K)+N_\le(B\setminus\overline K)+n_-(M)\ \le\ N_<(B). \tag{1}
\]
The matrix is real symmetric. The data determine it without knowing \(K\). Its negative inertia \(n_-(M)\) is zero, one, or two. In particular, two negative eigenvalues disqualify every trial class for which every \(K\) satisfies \(N_\le(K)+N_\le(B\setminus\overline K)\ge N_<(B)-1\). Room eigenvalues exactly at the illumination frequency count.

To prove this, extend the two physical phases \(v_i\) by zero into \(K\). Subtract the regular Helmholtz solution \(p_i\) in \(B\) with trace \(f_i\). Then \(w_i=v_i-p_i\in H^1_0(B)\), and Green's formula for the real energy \(Q(v,w)=\int_B(\nabla v\cdot\nabla w-k^2vw)\) gives \(Q(w_i,w_j)=M_{ij}\). Each \(w_i\) is \(Q\)-orthogonal to \(H^1_0(K)\oplus H^1_0(B\setminus\overline K)\), by the PDE in each open piece. Every negative subspace of \(M\) maps injectively to the span of the \(w_i\). Its image has trivial intersection with the sum of the nonpositive Dirichlet spectral spaces of the two open pieces, by orthogonality and strict negativity on that image. Their direct sum is nonpositive for \(Q\). Min–max and the nonresonance of \(B\) prove (1).

**What worked.** Keeping the count of the entire coupled exterior room \(B\setminus\overline K\) allows a strict measured test even if a proposed inner topology supports cavity eigenstates.

**What failed.** For a nested pair \(K\Subset D\), replacing the coupled room count by the sum of the counts of \(D\setminus\overline K\) and \(B\setminus\overline D\) loses the new information. Applying (1) to the actual \(D\) already gives \(N_<(B)-N_\le(B\setminus\overline D)-n_-(M)\ge N_\le(D)\), whereas ordinary Dirichlet bracketing bounds the two internal counts by \(N_\le(D)\).

## Experiment 2. Arrange strict negative rank from a single far field

Define \(H(c)=\int_{S^{N-1}}e^{ik\omega\cdot c}F(\omega)\,d\omega\). Either there is a constant phase \(\gamma\) for which
\[
                        F(-\omega)=e^{i\gamma}\overline{F(\omega)}, \tag{2}
\]
or the real and imaginary parts of \(\nabla H(c)\) are linearly independent on an open dense set of real centers \(c\).

Indeed write \(H=a+ib\) and \(J=a\nabla b-b\nabla a\). The current is divergence free by the Helmholtz equation. If the two gradients were dependent everywhere, every component of the exterior derivative of its associated one-form would also vanish. The identity \(\Delta J_i=\partial_i\operatorname{div}J+\sum_j\partial_j(\partial_jJ_i-\partial_iJ_j)\) makes every component harmonic. The smooth angular density gives uniform decay of \(H,\nabla H\) at infinity by stationary phase, so \(J=0\) by Liouville. On a ball where \(H\ne0\) it has constant phase, and that real linear relation extends everywhere by analyticity. Injectivity of the Fourier transform of the measure on the frequency sphere gives (2). Conversely (2) makes \(H\) have constant phase. If the gradients are independent somewhere, a nonzero real-analytic minor gives openness and density.

At any center with this rank property choose a ball \(B_R(c)\) of test radius just above a root \(kR_*=j_{N/2,p}\), with the measured field defined in a collar and all candidate supports inside. Roots of arbitrarily large index are available. Then for every sufficiently close \(R>R_*\) the matrix \(M(R)\) is strictly negative definite.

In fact the regular interior DtN eigenvalue of angular degree \(\ell\) is \(-(N/2-1)/R+kJ_{\ell+N/2-1}'(kR)/J_{\ell+N/2-1}(kR)\). At a zero in that degree its singular part is \(1/(R-R_*)\), by simplicity of the zero. On the nonresonant angular complement the DtN is uniformly bounded \(H^{1/2}\to H^{-1/2}\) near the radius, using smooth radius pullback of the Dirichlet resolvent on the spectral complement. All the boundary data vary smoothly. Thus
\[
             M(R)=-\frac{1}{R-R_*}\operatorname{Gram}
             \big(\Pi_* f_1(R_*),\Pi_* f_2(R_*)\big)+O(1), \tag{3}
\]
with the physical surface measure at \(R_*\). Here \(\Pi_*\) is the orthogonal angular projection onto all degrees resonant there. Possible accidental coincidences merely add positive semidefinite Gram terms. In particular no version of Bourget's hypothesis is needed.

The incident degree-one boundary coefficient vanishes at \(R_*\) by the regular radial factor. The centered scattered angular degree-one far coefficient vector is a fixed nonzero complex scalar times \(\int \omega e^{ik\omega\cdot c}F(\omega)d\omega=\nabla H(c)/(ik)\). In any real orthonormal basis of degree one the corresponding boundary vector is obtained by multiplying by one common nonzero outgoing Hankel factor. A real-linear change through a nonzero complex scalar preserves the real rank. This proves positive definiteness of the residue in (3). The normalization uses only angular degree orthogonality and the outgoing Hankel far asymptotic. [Bessel zero simplicity](https://dlmf.nist.gov/10.21) and [Hankel asymptotics](https://dlmf.nist.gov/10.17).

**What worked.** Varying the radius of the mathematical test domain exposes an observed rank-two pole while the physical frequency and incident direction remain fixed. The Gram eigenvalues give the leading strength of the test.

**Where it stops.** A vanishingly narrow interval above a test resonance need not exclude a preassigned fixed obstacle. For the actual candidate its own split spectrum always obeys (1). The remaining margin can be small when the measured minor is small.

## Experiment 3. A positive-capacity slit test using just the first dipole pole

In dimension two let \(R_*=j_{1,1}/k\). Suppose the true obstacle is compactly inside \(B_{R_*}(c)\) and the measured dipole at \(c\) has rank two as above. Choose any \(R>R_*\) close enough that \(M(R)<0\) and the full disk has exactly three Dirichlet eigenvalues below \(k^2\), one ground state and the first angular pair. Such an interval exists by the separated radial ODE, ordering in angular order, and interlacing \(j_{0,1}<j_{1,1}<j_{0,2}\). Every candidate in \(B_R(c)\) must violate
\[
          K\subset\{x: |(x-c)\cdot n|\le h\},\qquad h<R-R_*,
\]
for every unit \(n\). This applies to every buried rival of the given true obstacle. The two half-disks of radius \(R-h\), centered at \(c+hn,c-hn\) and pointing respectively towards \(+n,-n\), fit disjointly in \(B_R(c)\setminus\overline K\). Their first Dirichlet eigenvalue is \(j_{1,1}^2/(R-h)^2<k^2\), obtained from the positive degree-one radial-sine eigenfunction. Thus \(N_\le(B_R(c)\setminus\overline K)\ge2\); (1) would require at least four slots in a disk with three. The length, number of pieces, oscillation and inner spectrum of a candidate in the slab play no role.

**What worked.** A planar segment as long as the measuring diameter has positive logarithmic capacity. Its two side rooms provide the two explicit trial states that conflict with the observed negative rank. If the disk-center containment condition is strict, its feasible centers form an open set and include a rank-two center whenever (2) fails.

**Where it stops.** The incidence-independent radius of the first dipole pole is part of this particular half-disk construction. The slit test is tied to diameters through an observed full-rank center. The companion [thin-carrier test](thin-carrier-data.md) works at arbitrary enclosing radii from a different datum.

## Experiment 4. Recover a global real quadrature in the exceptional class

If (2) holds, choose a unit scalar \(c_0\) making \(c_0F\) real under antipodal conjugation. Decompose \(c_0q=q_1+iq_2\) into real densities on the wall of any candidate. The restriction of the Fourier transform of each \(q_i\,ds\) has this real symmetry. Subtracting the antipodal conjugate therefore gives \(\widehat{q_2\,ds}(k\omega)=0\), so \(Sq_2\) vanishes throughout the connected exterior by Rellich. Since \(Sq_1\) has real source, its imaginary part is the layer with the smooth entire real kernel \(\Im\Phi_k\). In the resolvent convention used above
\[
 \Im\Phi_k(x-y)=a_{N,k}\int_{S^{N-1}}e^{ik\omega\cdot(x-y)}\,d\omega,\qquad
 a_{N,k}=\frac{\pi k^{N-2}}{2(2\pi)^N}.
\]
This follows by taking the imaginary part of \((|\xi|^2-k^2-i0)^{-1}\) in the inverse Fourier integral and integrating the resulting surface delta. Thus the **same data-only entire real field**
\[
 V(x)=\Im(c_0I(x))-a_{N,k}\int_{S^{N-1}}e^{ik\omega\cdot x} c_0F(\omega)\,d\omega
\]
equals \(\Im(c_0u_K)\) in every candidate exterior. The Herglotz term decays uniformly, so \(V\) is nonzero. Every candidate wall is contained in \(\{V=0\}\). Each candidate's interior therefore supports the nonzero Dirichlet eigenfunction \(V\) at \(k^2\); every component does by unique continuation. Thus no true obstacle nonresonant for its filled Dirichlet interior can give exceptional data.

The data specify a finite list of candidate solids by taking unions of the closures of the bounded sign domains of this explicit \(V\) inside a common enclosing ball and retaining the admissible interiors. Indeed \(\partial K\subset\{V=0\}\) implies that each connected sign domain is wholly inside or wholly outside \(K\), and their union is dense in each candidate's interior. Smooth solids equal the interior of their closure. A common radius follows from the measured exterior continuation where \(|u-I|<1\); a distant extreme point of any candidate would have a nonzero exterior trace. Equivalently, any far exterior zero of \(V\) has nonzero axial derivative of fixed sign in its thin slab between adjacent antinodes of \(\Im(c_0I)\), since the Herglotz term and its derivative decay uniformly. On the exterior of a sufficiently large ball those nodal sheets can have no closed component contained there. Each sign domain contained in the common ball costs at least \(\omega_N(j_{N/2-1,1}/k)^N\) volume by Faber–Krahn applied to \(V\) with zero trace on that domain. Membership in \(H_0^1\) follows by truncating \((|V|-\epsilon)_+\) on its one sign domain and letting \(\epsilon\downarrow0\). Only finitely many unions result. If exactly one union is admissible, the single column identifies it. Full forward comparison on the list can remove further unions. The earlier general [finite-fiber theorem](finitely-many.md) gives abstract finiteness for all columns; here the nodal partition itself is fixed explicitly by the measured data.

**What worked.** Antipodal conjugation detects precisely when the smooth spherical transform has constant phase. The corresponding regular quadrature gives a nodal candidate list without a known reference obstacle.

**Where it stops.** This implication does not establish realizability of exceptional data for a smooth sound-soft obstacle with a single traveling incident wave. Nor does an arbitrary standing wave with bounded nodal domains automatically give such a measured column.
