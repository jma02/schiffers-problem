# How closely two native phases can agree in a trapped pocket

Fix a prescribed traveling plane at \(k>0\), \(t=k^2\), in dimension \(n\ge2\). Suppose two compact regular-closed sound-soft solids with connected exteriors match. In a bounded common-fluid component \(P\), take real quadratures \(u,v\) of the respective native fields, allowing independent real coefficients. Let \(Q_i\supset P\) be bounded connected discrepancies on which the respective quadratures are Dirichlet eigenfunctions at \(t\). Use their zero extensions. The necessary estimates below hold on the *actual pocket*, before any limit and at arbitrary multiplicity. The bounds apply as well to any real modes on these rooms with the respective wall conditions.

## A uniform discrepancy on the pocket from the pressure outside it

For the first owner set \(A=Q_1\setminus P\) and
\[
 Z=\{z\in H^1_0(Q_1):z=0\text{ a.e. on }P\},\qquad
 \lambda=\inf_{z\in Z\setminus0}\|\nabla z\|_2^2/\|z\|_2^2 .
\]
If \(\lambda>t\) and \(|A|>0\), then
\[
 \boxed{\quad \|u-v\|_{L^\infty(P)}
       \ \ge\ (1-t/\lambda)\frac{\|u\|_{L^2(A)}}{\sqrt{|A|}}. \quad}   \tag{1}
\]
The opposite owner's bound holds with the same left side. In particular the right side is strictly positive whenever \(A\) contains a protruding material ball and \(u\) is nonzero. For an \(L^2(Q_1)\)-orthonormal basis of the two native phases, the least eigenvalue of their Gram matrix on \(A\) is positive by unique continuation. Its square root supplies the numerator uniformly over all unit phase vectors, irrespective of the other owner's chosen amplitude and phase. The Faber–Krahn bound on functions supported on \(A\) gives the sufficient condition \(|A|<\omega_n(j_{n/2-1,1}/k)^n\). More generally \(\lambda\) tends to infinity if \(P,Q_1\) both tend to the same room in Dirichlet space in a fixed ball. A bounded-energy normalized sequence in \(Z\) would have a unit strong \(L^2\) limit in the limiting Dirichlet space, orthogonal to that entire space by recovery of its tests in \(P\). [Single-cavity geometry](335-screen-list.md)

To prove (1) put \(\epsilon=\|u-v\|_{L^\infty(P)}\). The restriction of \((u-\epsilon)_+\) to \(P\) equals the minimum of \((u-\epsilon)_+\) and \(v_+\) there. The global minimum vanishes quasi-everywhere on both solids. It lies in the zero-Dirichlet space of their common fluid in an enclosing ball, and its component projection onto \(P\) is in \(H^1_0(P)\). This also holds for \(-u,-v\). Subtract the projected truncations from their respective zero-extended native truncations. The signed result \(h=\operatorname{sgn}(u)(|u|-\epsilon)_+\mathbf1_A\) belongs to \(Z\). Testing the native eigenfunction equation gives exactly
\[
       (\lambda-t)\|h\|_2^2\le t\epsilon\int_A |h|.
\]
Indeed \(\nabla u\cdot\nabla h=|\nabla h|^2\) almost everywhere. Cauchy–Schwarz and \(|u|\le |h|+\epsilon\) on \(A\) give (1). This proof uses no regularity of the entrances or traces there. [Variational component projection](312-rough-recovery.md)

## An interior \(L^2\) angle test on rough pockets

Here is a lower bound using only the \(L^2(P)\) difference of the physical phases. Choose \(\kappa>0\), let \(R=(-\Delta^D_P+\kappa^2)^{-1}\), and define \(b(w,w)=\|\nabla w\|_2^2+\kappa^2\|w\|_2^2\) on \(P\). Let \(X\) be any selected Dirichlet spectral subspace in \(P\), and set
\[
 \rho=\inf_{\lambda_\ell(P)\ {\rm outside}\ X}
           \frac{|\lambda_\ell(P)-t|}{\lambda_\ell(P)+\kappa^2}.
\]
Here eigenvectors are counted separately. Write \(u_\perp\) for the component of \(u|_P\) orthogonal to \(X\). Set \(E=\sqrt{t+\kappa^2}(\|u\|_{L^2(Q_1)}+\|v\|_{L^2(Q_2)})\) and \(M=(et/(2\pi n))^{n/4}\|u\|_{L^2(Q_1)}\), the Dirichlet heat bound on \(\|u\|_\infty\). For **every** \(\psi\in C_c^\infty(P)\),
\[
 \rho^2\|u_\perp\|_{L^2(P)}^2
 \le M\left(\|1-(-\Delta+\kappa^2)\psi\|_2\,\|u-v\|_{L^2(P)}
                 + E\|R1-\psi\|_b\right).                            \tag{2}
\]
The final squared energy is exactly \(\int_P R1-2\int_P\psi+b(\psi,\psi)\). Thus a single screened torsion solve and smooth compact test functions give a positive lower bound when \(\rho\|u_\perp\|>0\), since the last error can be made arbitrarily small.

For the proof, write \(H z\) for the screened harmonic lift of \(z\in H^1(P)\), characterized by \(Hz-z\in H^1_0(P)\) and zero \(b\)-pairing with \(H^1_0(P)\). Then \(H u=u-(t+\kappa^2)Ru\), so \(\|H u\|_2\ge\rho\|u_\perp\|_2\). Moreover \(|H u|\le H|u-v|\) and \(\|H u\|_\infty\le M\) by comparison. For the first claim, the positive parts of \(\pm u-|u-v|\) on \(P\) belong to \(H^1_0(P)\): they are dominated by \(\min(|u|,|v|)\), whose restriction has already been shown to be in that space. Use its order-ideal property and then test the positive excess of the screened lifts. Consequently \(\|H u\|_2^2\le M\int_P H|u-v|\). For \(z=|u-v|\), testing the torsion equation against \(z-Hz\) gives \(\int_P Hz=\int_P z-b(R1,z)\). Insert \(\psi\), integrate its term by parts, and use \(\|z\|_b\le E\). This proves (2).

For example, take \(X=0\) if \(t\) is off the actual pocket spectrum, and use \(L^2(P)\)-normalized native phases on both sides. Their native room norms are bounded uniformly on these two-dimensional planes by the least eigenvalues of their respective pocket Gram matrices in room-orthonormal bases. Thus (2) bounds the smallest principal angle away from zero at this geometry. At resonance use \(X=\ker(-\Delta^D_P-t)\). If \(s>\dim X\) independent directions have close partners, one can choose a normalized combination orthogonal to \(X\) among the first \(s\) principal vectors. Its closest partner in the other plane has norm at most one and their difference has norm at most the sine of the \(s\)-th principal angle in increasing order. Equation (2) then gives a positive lower bound on that sine. The [earlier count](95-shared-pocket-modes.md) forces nearly coincident planes when the cluster is small; (1) and (2) bound the residual mismatch from below using the individual geometry.

## No absolute angular threshold, even for well-conditioned physical quadratures

At fixed \(k=j_{1,1}\) and one fixed incident plane in two dimensions, there are pairs of distinct smooth connected C-shaped solids with one bounded common-fluid pocket equal to the exact unit disk \(B\). On **all of \(B\)** both physical fields converge in \(H^1\) to the *same* complex disk dipole \(V\) with independent real and imaginary parts. Their phase Gram matrices stay positive definite, and yet at every finite stage the two real phase planes have no nonzero common germ on any open subset of \(B\). The far fields differ.

Indeed select a generic point \(p\) of the circle in the single-aperture jet theorem. At a nearby center \(a\) its limiting dipole \(V_a\) matches the value and first tangential derivative of the filled disk's exterior conormal there. The two-by-two real conormal interpolation matrix is invertible, the complex coefficients depend continuously on \(a\), and \(V_p\) has independent real phases. Choose distinct centers \(a_j^\pm\to p\). At fixed \(j\) shrink the two apertures sufficiently far, keeping their enlarged gate neighborhoods disjoint. The cited aperture calculation gives convergence on the whole disk: the trace \(g\) supported on an aperture of half-width \(\epsilon\) obeys \(\|g\|_2=O(\epsilon^{7/2})\) and \((2|D_s|+C)g=f\) in the compressed weak equation, with \(C\) bounded on \(L^2\) and \(f=O(\epsilon^2)\) on the aperture. Testing with \(g\) gives \(\|g\|_{H^{1/2}}=O(\epsilon^3)\). The regular Dirichlet Poisson lift, orthogonal to the disk dipoles, maps compatible \(H^{1/2}\) traces into \(H^1(B)\) by the trace extension theorem and the reduced Dirichlet resolvent. The dipole coefficients converge to those of \(V_{a_j^\pm}\). The widths can be chosen separately at each index, so constants need not be uniform in the centers. [Physical one-aperture jet theorem and trace bounds](../../Schiffer_Ansh/scratchpad/soft-single-aperture-resonant-jets.md)

For fixed widths thicken each residual circle arc outward in \(1\le r\le1+h\), rounding the four gate corners into the material within its own gate neighborhood. Away from these neighborhoods retain the full closed annulus. The union is exactly the annulus, each individual exterior is connected, and its joint bounded fluid is \(B\). Choose \(h\) small enough for both thickened native fields to differ from their respective fixed-aperture screen fields by \(o(1)\) in \(H^1(B)\). To justify this fixed-aperture passage, the zero-extended variational spaces converge to those of the residual arc: every compactly supported test avoiding it eventually misses the solid, while its open subarcs have zero limiting trace by the trace theorem on the covered circle; the two endpoints have zero \(H^1\) capacity. On a fixed outer circle the outgoing Dirichlet-to-Neumann variational equation, its Gårding inequality and connected-exterior uniqueness give strong \(H^1\) convergence by compactness and the real energy identity. Diagonal choice now gives the stated common limit.

If two real quadratures coincided on a nonempty open subset of \(B\), they would coincide on \(B\) and vanish on its boundary, which is covered by the two solids. Every Dirichlet mode there at \(k^2=j_{1,1}^2\) is an entire Bessel dipole decaying at infinity. Its equality with either native phase would extend throughout that connected exterior, contradicting the order-one oscillation of a nonzero real projection of the prescribed traveling plane. The two far fields also differ: if they agreed, each connected candidate would share an open outer wall arc with the other in their unbounded joint exterior and hence the whole material component by the shared-wall lemma. Their gates are disjoint. This example does not assert simultaneous exact native discrepancy resonances. It shows that an arbitrarily small pocket phase difference, even without any loss of physical amplitude, cannot by itself promote approximate continuation to equality. [Shared-wall lemma](../../finite_list_short.tex#L396)
