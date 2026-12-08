# A neutral measured angular combination can exclude a crossing pair

Fix one traveling plane and its full complex far field. Suppose a known sound-soft guard \(Q\) contains the compared solids and the discrepancy regions being counted. Use the standing-cut comparison of 319, in particular for a disk guard. There is no upper bound on the radius of the guard. Write \(S=I+F\) in the free-identity unitary normalization, \(Jg(\omega)=\overline{g(-\omega)}\), and \(p=F\delta_d\). One measurement determines both columns of \(G\) and \(H=FG\):
\[
 G=(\delta_d,\ \delta_{-d}+Jp),\qquad H=(p,-Jp).
\]
For \(0<\alpha<2\pi\), put \(z=e^{-i\alpha}\), \(c=\cot(\alpha/2)\),
\[
 B=\Im S-c\Re(S-I),\qquad M=G^*BG,\qquad
 m=N_Q^{\rm abs}(\alpha)-n_+(M),\qquad Z=\ker M .
\]
The two-by-two matrix \(M\) is known since its entries use only \(G,H\) and their adjoints. The guard count includes full clockwise turns and principal endpoint angles **strictly** past the cut. Throughout, \(n_+\) counts strictly positive eigenvalues. [Standing-cut count and common input conventions](319-angular-cut.md)

**If \(m=3\) and \(H|_Z\ne0\), two nonnested solids inside this guard cannot produce the measured pattern.** This applies at arbitrary size. Each of the two sides must have a nonempty geometric discrepancy in the guard. This holds when the guard contains both solids and its exterior is connected, as for a disk. For a nested pair at \(m=3\), the inner solid must have its whole boundary in the simultaneous zero set of the following explicit entire incident waves:
\[
 \Phi_u(x)=\int e^{ik\omega\cdot x}\,d\big(Gu-(z-1)^{-1}Hu\big)(\omega),
 \qquad u\in Z.                                                        \tag{1}
\]
In particular, one nonzero \(u\in Z\) for which no component of \(\{\Phi_u\ne0\}\) fits inside the allowed inner-material enclosure excludes the nested pair as well. If \(Z\ne0\), a known nonresonant component of the inner material also excludes that pair. When \(M=0\), a bounded native material is already impossible at this budget if it has a discrepancy: take \(Gu=\delta_d\) in (1). The analytic zero set of a traveling atom plus an integrable density cannot contain its entire boundary. Indeed the projection of that zero set on \(d^\perp\) has no real open set, whereas the wall projects onto the projection of any interior material ball. [Traveling-atom zero-set proof](../traveling-atom-range.md)

## How the full operator acts on a neutral vector

For a given candidate \(K\), let \(B_K\) be its actual operator and write
\[
 Z_K=\{u\in Z:B_KGu=0\}.
\]
There is a stronger form of the measured phase count,
\[
 n_+(B_K)\ \ge\ n_+(M)+\dim Z-\dim Z_K.                              \tag{2}
\]
To prove it, take a positive subspace of the measured form and a complement to \(Z_K\) in \(Z\). For a basis \(u_j\) of the complement the smooth functions \(B_KGu_j\) are linearly independent. Choose smooth angular densities \(w_i\) dual to them in the Hilbert pairing. The form on \(Gu_j+\epsilon w_j\) has matrix \(2\epsilon I+O(\epsilon^2)\). The mixed block with the original positive subspace is \(O(\epsilon)\), since every \(u_j\) belongs to the radical of the measured compression. Its Schur complement stays positive for small \(\epsilon>0\). Smoothly approximate this finite set of distributions. The scattering kernel is smooth, so the full form matrices converge entrywise, retaining strict positivity and proving (2).

With \(b=(-i-c)/2\) one has the factorization
\[
 S B_K=b(S-zI)(S-I),\qquad \bar b/b=z.
\]
Hence \(u\in Z_K\) exactly when \((S-zI)Hu=0\), equivalently \(F(Gu-(z-1)^{-1}Hu)=0\). The wave (1) then scatters nothing. Rellich's lemma identifies it with the total throughout the native exterior. Its boundary values vanish, including for a regular closed variational solid: on a ball where \(\Phi_u\ne0\), divide the zero-extended total by \(\Phi_u\) to get an \(H^1\) characteristic of the exterior. That characteristic is constant almost everywhere, whereas a ball centered on the boundary meets open material and open fluid. For \(u\ne0\), the atoms make (1) a nonzero entire field. On any material component it gives a nonzero Dirichlet eigenfunction, by continuity, zero boundary values and truncation of its quadratures. Equivalently a nonzero interior point belongs to a whole component of \(\{\Phi_u\ne0\}\) trapped in the material. Conversely for a smooth wall, vanishing of (1) on the wall suffices for transparency by uniqueness of the exterior problem. This makes (2) computable for a proposed candidate from its boundary and the measured column. Testing known wall points alone can lower-bound \(\dim Z-\dim Z_K\) by the rank of their evaluation matrix in (1).

For (2) at a cut shared with the guard, use the standing inequality
\[
 N_{Q\setminus K}^{\le}(k^2)\le N_Q^{\rm abs}(\alpha)-n_+(B_K).
\]
All strictly positive native eigenvalues remain positive after a sufficiently small increase to a regular cut. Their number is finite by the standing index. The strictly-past guard count remains the same. The original comparison at the regular cut therefore gives this endpoint version. If \(K\) has a chamber, its two physical quadratures and lower ground state give at least three modes. When \(m=3\), (2) therefore forces \(Z_K=Z\) and exact multiplicity two on every geometric discrepancy on this side.

For a crossing pair this applies to both candidates. Indeed each has an open material difference in the other exterior behind their unbounded common exterior. The geometric discrepancy restriction injects their common space of angular distributions into the Dirichlet eigenspace on each such component, also for regular closed walls. Choose \(u\in Z\) with \(Hu\ne0\). Both candidates scatter (1) to zero and give the same output on \(Gu\). Subtraction shows that both act identically on the **smooth** incident density \(Hu\). It is independent of the two original common inputs in \(G\), whose atoms occur at opposite points. These three independent distributions contradict multiplicity two. For a strict nesting only the inner side is guaranteed a discrepancy, giving its wall condition (1). [Distributional restriction and the two atomic inputs](320-agreement-jet.md)

The same reasoning gives a pair test without specifying any spatial guard. Let \(h\) be the multiplicity on any one geometric discrepancy, and let \(\ell_i=n_+(B_i)-n_+(M)\) for the two proposed scattering operators. Then
\[
               \operatorname{rank}(H|_Z)\le \ell_1+\ell_2+h-2.           \tag{3}
\]
Indeed \(Z_1\cap Z_2\) has codimension at most \(\ell_1+\ell_2\) in \(Z\), by (2). Its image under \(H\) consists of smooth common incident densities by subtracting the two transparent fields from the measured channels as above. That smooth common space has dimension at most \(h-2\) because the two distinct atomic inputs already occupy two dimensions modulo smooth densities. Thus fixed-frequency endpoint spectra can exclude a proposed doublet pair even without a separate material nonresonance hypothesis or a frequency derivative. The positive indices in (3) refer to the candidate operators; only the matrix \(M\) and the rank on the left are available from the one measured column.

## A test on the angular amplitudes alone

When \(Z\ne0\), it contains a nonzero vector \(u=(a,\bar a)\). Indeed the antiunitary \(JS\) commutes with \(B\) and exchanges the two channels in \(G\), so the measured nullspace is invariant under \((u_1,u_2)\mapsto(\bar u_2,\bar u_1)\). Taking a real or imaginary part in this involution gives the required vector. For it \(JSGu=Gu\). The density in (1) is invariant under \(J\), since \(JGu=Gu+Hu\), \(JHu=-Hu\), and \((z-1)^{-1}+(\bar z-1)^{-1}=-1\). Write its real Herglotz wave as
\[
    \Phi_u(x)=A\cos(kd\cdot x+\arg a)+w(x),\qquad
    A=2|a|,\quad w=\mathcal H\gamma,\quad
    \gamma=(\bar a zJp-a p)/(z-1).
\]
Thus an entirely measured sufficient condition to rule out **every** discrepancy at \(m=3\) is
\[
               \|\bar a zJp-a p\|_{L^1}<2|a|\,|z-1|.                 \tag{4}
\]
The simpler condition \(\|p\|_{L^1}<|z-1|\) implies (4), with the same sphere measure used in the scattering normalization.

To see this, put \(t=d\cdot x\). At any point the real vector \((w,k^{-1}\partial_t w)\) is an integral of \((\Re v,-(\omega\cdot d)\Im v)\) with \(v=e^{ik\omega\cdot x}\gamma(\omega)\). Its norm is bounded by \(\|\gamma\|_1<A\). On each plane of extrema of the cosine the total therefore has the cosine's strict sign. On each line parallel to \(d\) and between two consecutive such planes, at every zero the same vector bound gives \(|\partial_t w|<kA|\sin(kt+\arg a)|\). Consequently all zeros in that interval are simple and cross in the same direction. There is exactly one. Every nonzero point can follow the line to a same-sign extremum plane and then reach infinity along that plane, since \(n\ge2\). No nonzero component fits in any bounded solid. The necessary wall condition (1) is impossible.

Even if (4) fails, (1) gives a finite family of materials to test on the side carrying the chamber. Choose \(R\) so that \(\|(w,k^{-1}\partial_t w)\|_{\mathbb R^2}<A/2\) for \(|x|>R\). Such an \(R\) exists by spherical Fourier decay of the known smooth density and its first derivative. If \(|x-td|>R\), the preceding argument applies along the entire line and one can escape along a transverse ray on an extremum plane while increasing transverse radius. If \(|t|>R+\pi/k\), it applies on the full interval between the two adjacent extrema, with a transverse escape along a plane whose longitudinal coordinate has modulus greater than \(R\). Thus every bounded nodal domain of (1) lies in the cylinder \(|x-td|\le R, |t|\le R+\pi/k\). Its first Dirichlet eigenvalue is \(k^2\), by the sign and the zero-trace truncation of the entire field. Faber–Krahn bounds its volume below by \(\omega_n(j_{n/2-1,1}/k)^n\). If the known cylinder accommodates at most \(J\) such volumes it contains at most \(J\) bounded nodal domains. A regular closed solid with (1) as a transparent incidence is the closure of a union of these domains: each component of the nonzero set meeting its material interior is trapped there, and the analytic zero set has empty interior. There are at most \(2^J-1\) nonempty possible materials, before imposing their required connected exterior or testing the original measured plane. This enumeration uses the measured virtual wave and makes no smooth-wall counting assumption. The many unbounded sign strips of a standing plane never enter it.

For measured rank two the neutral cuts themselves are found from a two-dimensional Hermitian pencil. In fact \(M=\Im(G^*FG)+(c/2)H^*H\), by unitarity. Off a guard endpoint a slight decrease in \(\alpha\) then already charges a neutral direction in the optimized strict test. At a guard endpoint that perturbation also increases the guard budget; the following example exhibits exactly this loss.

## A physical endpoint where optimizing the strict test loses an integer

Keep the single fixed planar guard \(Q=B_{241/100}\) and \(k=1\) of 319. Its largest principal endpoint phase \(\beta\) is the dipole, of multiplicity two, and \(N_Q^{\rm abs}(\beta)=1\). That note constructs finite arrays of disjoint sound-soft disks strictly inside \(Q\) whose measured matrix has a strictly positive eigenvalue even at a cut \(\alpha_0>\beta\). Fix one such array \(K\) with all component radii below \(j_{0,1}\), possible in the perforated construction, and consider \(tK\), \(0<t\le1\). All these material components remain nonresonant. The measured matrices depend continuously on \(t>0\) by the homothety identity and frequency continuity for a fixed smooth array. For each fixed array the matrix is nonincreasing in the angle by \(-\Re(S-I)=F^*F/2\).

For small \(t\) the guard \(tQ\) has zero absolute count at \(\beta\): it has no full turns and all the positive principal clockwise angles are below \(\pi<\beta\). Indeed \(J_m>0\) and \(Y_m<0\) for all orders at sufficiently small argument, by the Bessel series and the upward recurrence for \(Y_m\). The standing inequality gives \(n_+(B_{tK})=0\), and (2) together with material nonresonance forces \(M_\beta(tK)\) negative definite. At \(t=1\) its largest eigenvalue is positive by the strict test at \(\alpha_0\) and monotonicity. At an intermediate \(t_*\) the largest eigenvalue is zero. The entire positive contribution of (2) there comes from its kernel. Thus the corrected upper bound on \(N_{Q\setminus t_*K}^{\le}(1)\) is zero. Its neutral dimension is exactly one, since two would contradict the nonnegativity of that mode count.

For the same physical array the old strictly positive two-input bound is at least one **at every angle**. At or above \(\beta\) its measured matrix has no positive eigenvalue. Below \(\beta\) the guard counts both dipoles as well as its full turn, and the measured matrix has at most two positive eigenvalues. The example improves the optimized raw spectral budget from one to zero. Both budgets already exclude a three-mode chamber. The size-free crossing criterion above concerns the different budget of three; an attainable example separating the optimized chamber counts is not supplied here. The full uniform one-wave uniqueness question remains open. [Certified guard and physical arrays](319-angular-cut.md) · [Fixed-geometry interval checker](319-angular-cut.py)
