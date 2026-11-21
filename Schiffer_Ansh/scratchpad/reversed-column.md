# What time reversal actually adds to one column

Use the circle with normalized angular measure. In the incoming plane-wave convention the free scattering matrix is \(I\). Define \(Jf(\omega)=\overline{f(-\omega)}\) and \(A^\top=JA^*J\). A real reciprocal scattering matrix is unitary and satisfies \(S=S^\top\). For two matrices with analytic scattering kernels \(S_j-I\), use
\[
V=\{g\in{\cal D}'(S^1):(S_1-S_2)g=0\}.
\]
The kernels act on arbitrary distributions. The identity parts cancel. Conjugating a scattering solution exchanges the incoming and outgoing data with \(J\).

## Experiment 1. Close the measured incidence under time reversal

If \(g\in V\), then \(JS_1g=JS_2g\) also belongs to \(V\), because \(S_j J S_j=J\). This identity extends to distributions since all the nonidentity parts have smooth kernels. The antilinear map \(g\mapsto JS_1g\) squares to the identity. Thus the immediate time-reversal closure of \(\delta_d\) is exactly the two-dimensional complex space
\[
\operatorname{span}\{\delta_d,\ \delta_{-d}+J(S_1-I)\delta_d\}.
\]
The vectors have atoms at different points. For actual nonempty obstacles the smooth tail is nonzero, since a nonzero plane wave cannot already meet either boundary condition on the whole of a compact smooth obstacle.

For two *different physical sound-soft obstacles*, \(V\) is finite dimensional. Restrict the physical total field for \(g\) to any one fixed sound-soft discrepancy component where the field of the chosen obstacle exists. The restriction is a Dirichlet eigenfunction, by the usual boundary argument. This map is injective. A zero restriction would give zero total field throughout the connected exterior by continuation. Its incident Herglotz wave, which is entire even for a distribution on the frequency circle, would agree with an outgoing wave outside a ball and would thus vanish identically. Injectivity of the Fourier transform of the angular distribution then gives \(g=0\). This argument also applies in higher dimensions. For hard obstacles the same proof is available for a smooth nested shell.

**What worked.** Two distinct singular incoming data are forced for a single physical measurement. The second has a calculable analytic tail. **Where it stops.** Iterating the antilinear map returns the original input on the very next step. Removing the smooth tail requires a further independent identity.

## Experiment 2. Can finite dimensionality force the tail to separate?

There exist unitary reciprocal matrices \(S_1,S_2\) with jointly analytic kernels for \(S_j-I\) such that \(S_1\) is the **actual scattering matrix of a centered sound-soft disk**, and \(V\) is exactly the two-dimensional span above. In particular the individual columns agree at \(d\) and differ at every other incidence, including \(-d\). The second matrix here is an abstract operator.

Take \(d=(1,0)\), with angular argument \(0\). For the disk of radius \(a\), separation of variables gives eigenvalues
\[
s_n=-H^{(2)}_{|n|}(ka)/H^{(1)}_{|n|}(ka),\qquad n\in\mathbb Z
\]
on the Fourier modes. This follows by imposing zero boundary trace on the combination of incoming and outgoing radial Hankel waves. The free regular mode has equal incoming and outgoing coefficients. Thus \(S_1\) is unitary, \(s_{-n}=s_n\), and \(s_n-1=-2J_{|n|}(ka)/H^{(1)}_{|n|}(ka)\) decreases superexponentially for large \(|n|\). It is nonzero for all sufficiently large \(|n|\). [NIST fixed-argument large-order formulas](https://dlmf.nist.gov/10.19)

Let \(U\) be the Fourier multiplier with entries the square roots of \(s_n\), chosen even in \(n\) and approaching 1. Thus \(U^\top=U\), \(U\) is unitary, \(S_1=U^2\), and \(U-I\) has a jointly analytic kernel. Set \(h=U\delta_d-\delta_d\). We construct an analytic smoothing shear \(L-I\) with \(L\delta_d=U\delta_d\), \(L\delta_{-d}=JU\delta_d\), and \(LJ=JL\).

Choose a complex-linear functional \(\ell\) on distributions given by evaluation against a trigonometric polynomial such that
\[
\ell(\delta_d)=1,\quad\ell(\delta_{-d})=0,\quad\ell(h)=\ell(Jh)=0 .
\]
Existence follows by finite-dimensional duality. On the span of the displayed four distributions the trigonometric test functionals separate points, by uniqueness of Fourier coefficients, and hence span its dual. The two point masses are independent modulo the smooth distributions, so the requested values are consistent. Put \(\ell^J(f)=\overline{\ell(Jf)}\) and \(Bf=h\,\ell(f)+(Jh)\ell^J(f)\). Then \(BJ=JB\), \(B^2=0\), and \(L=I+B\) has the desired properties. Its inverse \(T=I-B\) also commutes with \(J\).

Write \(M\) for multiplication by \(\sin\theta\). Let \(K\) be the heat operator with Fourier multipliers \(e^{-n^2}\). Define
\[
H_0=MKM,\qquad H=\gamma T^*H_0T,\qquad S_2=U e^{iH}U ,
\]
where \(\gamma>0\) is small enough that \(\|H\|_{L^2\to L^2}<1\). The operator \(H\) is nonnegative, selfadjoint, commutes with \(J\) (the two signs from \(JMJ=-M\) cancel), and has a jointly analytic kernel. Therefore \(S_2\) is unitary and reciprocal. In particular transpose reverses products and fixes \(U\) and \(e^{iH}\).

The analytic-kernel claim survives exponentiation. Write \(e^{iH}-I=iH+H Q H\) with \(Q\) a bounded function of \(H\) on \(L^2\). In both exterior variables the kernel of \(H\) extends holomorphically to a fixed complex neighborhood of the real circle, uniformly in the other real variable. Pairing those extensions through \(Q\) gives the jointly analytic kernel for the second term. The same reasoning applies to compositions with \(U-I\).

On distributions \(\ker H_0=\operatorname{span}\{\delta_d,\delta_{-d}\}\). Indeed \(H_0g=0\) forces the smooth function \(KMg\) to vanish off the two zeros of \(\sin\theta\), hence everywhere. Since all heat multipliers are nonzero we obtain \(Mg=0\). A distribution annihilated by a function with a simple zero is a multiple of the point mass locally, as can be seen by dividing test functions that vanish at the zero by that function. Thus \(\ker H=L\ker H_0\). Also
\(\ker_{{\cal D}'}(e^{iH}-I)=\ker_{{\cal D}'}H\). For a distribution \(g\), \(Hg\) is smooth, and
\((e^{iH}-I)g=q(H)Hg\) with \(q(\lambda)=(e^{i\lambda}-1)/\lambda\), \(q(0)=i\). On the indicated spectral interval \(q(H)\) has a bounded inverse on \(L^2\).

It follows that
\[
\ker(S_2-S_1)=U^*L\operatorname{span}\{\delta_d,\delta_{-d}\}
=\operatorname{span}\{\delta_d,\ JS_1\delta_d\},
\]
since \(U^*J=JU\). The smooth tail \(J(S_1-I)\delta_d\) is nonzero by the large-order coefficients. Distinct atoms are linearly independent modulo smooth functions. Therefore this kernel contains no smooth nonzero input and no other individual incidence \(\delta_e\).

**What worked.** The difference has exactly a finite, physical-sized input space, contains the prescribed pure direction and its actual reversed data, and has all the usual symmetry, unitarity, and analytic-kernel properties. This rules out a purely operator-theoretic inference of further pure directions from those hypotheses, even with the entire first scatterer fixed to a disk. **Where it stops.** The construction does not realize \(S_2\) as a local sound-soft or sound-hard obstacle. It tests the inference about these constraints, not uniqueness of obstacles themselves.

A [16-direction matrix test](reversal_check.py) with synthetic even phases checks the transpose, shear and conjugation conventions independently. Its unitarity and reciprocity residuals were \(9.8\times10^{-15}\) and \(4.8\times10^{-15}\). Both asserted kernel directions had residuals below \(10^{-15}\). The smallest other individual-column residual was \(0.04478\), and the smallest nonzero singular value of the difference was \(0.02578\). The continuum kernel statement uses the proof above.

## Experiment 3. An extra identity that would suffice for a disk

Suppose the first obstacle is the disk and the second is another sound-soft obstacle generating the same column at \(d\). If \(JV=V\) also holds, then \(S_1V\subset V\) by Experiment 1. Since \(V\) is finite dimensional, there is a nonzero polynomial \(p\) with \(p(S_1)\delta_d=0\). Every Fourier coefficient of \(\delta_d\) is nonzero, so \(p(s_n)=0\) for all \(n\). A sequence converging to 1 and different from 1 for all sufficiently large orders takes infinitely many distinct values. This contradicts polynomial finiteness. The argument also works for a centered ball using its nonzero zonal projection in each angular degree.

In particular a disk cannot share a column with a different soft obstacle whose scattering matrix commutes with the disk scattering matrix. Commutation here passes to distributions by their smooth kernels. It gives \(S_1V\subset V\) directly. Another sufficient condition is that the difference \(A=S_1-S_2\) is a normal operator on \(L^2\). Its transpose equals itself, so \(\ker_{{\cal D}'}A^*=J V\). To see that these two distributional kernels agree under normality, \(Af=0\) implies \(AA^*f=A^*Af=0\). The smooth-kernel identity holds on distributions by approximation. Hence \(A^*f\), a smooth \(L^2\) vector, belongs to \(\ker_{L^2} A\). It is also orthogonal to that space, since \(\langle A^*f,v\rangle=\langle f,Av\rangle=0\) for \(v\in\ker_{L^2} A\). This pairing extends from smooth tests to \(L^2\) since \(A:L^2\to C^\infty\) is continuous. Thus \(A^*f=0\), and the reverse implication follows by exchanging adjoints.

**What worked.** The angular spectrum of the *physical disk* forces infinite multiplicity if the obstruction space is preserved by its scattering matrix. Thus any distinct equal-column physical rival would have to give a nonnormal difference operator. **Where it stops.** Each scattering matrix is unitary, but their difference can be nonnormal. No commutation or \(J\)-invariance of \(V\) has been established for a general rival. Experiment 2 exhibits the failure of closure under \(J\) alone.

## Experiment 4. Count the lost directions in the solid obstacle

**Theorem.** Fix any \(m\) distinct incident directions, including any combination of antipodal pairs. For two sound-soft obstacles with equal columns in those directions, let a known bounded open container \(\Omega\) contain the two obstacles and their filled union (a common ball suffices). If \(\lambda_{2m+1}(\Omega)>k^2\), the two obstacles are equal. In particular a single prescribed measurement gives the same conclusion for two candidates sharing a common symmetry group whose orbit of that direction has \(m\) distinct members. This includes every even finite planar rotation group, with no restriction on cavity eigenvalues of the solid obstacle.

Suppose the two distinct obstacles have the stated equal columns. Fix a nonempty connected soft discrepancy \(C\subset E\) in the exterior of one candidate \(D\), as in [the component construction](phase.md). For this candidate, define the real-linear map
\[
L:\mathbb C^m\longrightarrow E_C(k^2),\qquad
A\longmapsto \Re\sum_{j=1}^m A_j u_{d_j}\bigm|_C ,
\]
where \(E_C\) denotes the real Dirichlet eigenspace. Zero traces and membership in \(H^1_0(C)\) follow by truncating the positive and negative parts, even for a nonsmooth discrepancy. If \(LA=0\), its defining real field vanishes first in \(C\) and then in \(E\) by unique continuation. Write \(p_A=\sum A_j e^{ikx\cdot d_j}\) and \(w_A=\sum A_j w_{d_j}\). Since \(w_A\to0\) uniformly at infinity, the real trigonometric polynomial \(\Re p_A\) also tends uniformly to zero there. Its mean squared modulus on expanding balls tends to the sum of squared coefficient moduli after combining equal frequencies, so \(\Re p_A\equiv0\). Now \(w_A\) is purely imaginary and outgoing, hence zero by the Sommerfeld condition and Rellich. The incident field \(p_A\) satisfies the Dirichlet condition on \(\partial D\) by itself.

Consequently \(A\mapsto\Im p_A|_D\) maps \(\ker L\) into the real Dirichlet eigenspace \(E_D(k^2)\). It is injective: a zero there implies that the entire purely imaginary \(p_A\) vanishes on a ball, hence everywhere, and the distinct plane waves are complex-linearly independent. Rank-nullity gives
\[
\dim E_C(k^2)+\dim E_D(k^2)\ \ge\ 2m .
\]
Also \(C\) has \(\lambda_1(C)<k^2\). Its first eigenvalue is simple, and even one incident wave has two independent real field components on \(C\), by continuation and the plane-wave asymptotics. Choose the eigenvectors counted on both domains (or just the images of \(L\) and \(\ker L\)) and a first eigenfunction on \(C\). Extend all these functions by zero to \(\Omega\). The open sets \(D,C\) are disjoint. Their extensions have disjoint supports almost everywhere, also for their gradients, and so all Rayleigh quotients in their direct sum are at most \(k^2\). The min–max principle thus gives \(\lambda_{2m+1}(\Omega)\le k^2\), a contradiction.

**What worked.** A cancellation in the exterior map produces an actual interior eigenfunction in a second disjoint region. This pays exactly for the rank lost to invisible standing waves, including wave combinations with many antipodal frequencies. The quarter-turn and reversal results in [the first note](time-reversal.md) additionally establish full rank on the discrepancy *alone*. **Where it stops.** An unbounded family of potential containers supplies no spectral cutoff at a given \(k\). Neumann eigenfunctions in \(D\) and \(C\) generally have nonzero traces, so their zero extensions need not belong to \(H^1(\Omega)\).
