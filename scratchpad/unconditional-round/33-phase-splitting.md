# A weighted Poincaré test for a buried first doublet

Suppose a single prescribed traveling plane gives the same full complex far field for an inner and a strictly enclosing sound-soft candidate. Let \(C\) be their connected shell, \(t=k^2\), and \(U\) the inner candidate's total field. Its two real quadratures are independent Dirichlet eigenfunctions on \(C\) at \(t\). If \(t=\lambda_2(C)\), the phase current imposes a sharp spatial Poincaré inequality. Two observed current-bearing regions and the cost of a cutoff between them can violate it. A five-dimensional test detects the violation for physical disk data at exact first shell doublets. A separate additive count applies to several proposed source regions even without an enclosing nodal wall.

## Varying the two quadratures

Put \(z=(\Re U,\Im U)^T\), \(J=\Im(\overline U\nabla U)\), and choose any real positive definite \(2\times2\) matrix \(G\). Define

\[
 w=(z^TGz)^{1/2},\qquad d\mu=\frac{\det G}{w^2}|J|^2\,dx .
\]

Set the density to zero at the common zeros. If \(Z\) is the complex field with real coordinate vector \(G^{1/2}z\), then \(w=|Z|\) and its current is \((\det G)^{1/2}J\). The measure is finite since its density is bounded by \(|\nabla Z|^2\). It has positive mass on every nonempty open subset of \(C\). Otherwise \(Z\) has constant phase on a zero-free ball there, killing a real quadrature everywhere in the connected native exterior. Independence follows at infinity from the two incident plane quadratures and the decaying scattered field.

For bounded real Lipschitz spatial functions \(f,g\), the shell form \(a_t\) satisfies

\[
 a_t(wf,wg)=\int_C w^2\nabla f\cdot\nabla g-\int_C fg\,d\mu .       \tag{1}
\]

Indeed both sides have Dirichlet trial functions \(wf,wg\), since the modulus of a zero-trace vector has zero trace. Test the two component equations of \(Z\) against the corresponding components times \(fg\), and add. The cross terms containing \(\nabla(fg)\) cancel those in the expansion on the left. Almost everywhere \(|\nabla Z|^2-|\nabla w|^2\) is the density of \(\mu\), by polar differentiation off the analytic zero set. This also proves (1) for fields with interior vortices or common nodal sheets.

At a first shell doublet \(w\) has strictly negative form, and its form-orthogonal complement is nonnegative because \(N_C^<(t)=1\). Subtracting the \(\mu\)-mean of \(f\) therefore gives

\[
 \boxed{\quad
 \inf_{b\in\mathbb R}\int_C(f-b)^2\,d\mu
                  \ \le\ \int_C w^2|\nabla f|^2 .\quad}             \tag{2}
\]

At multiplicity exactly two, equality requires \(f=b+a\cdot G^{1/2}z/w\) on \(\{w>0\}\) for some \(a\in\mathbb R^2\), where \(b\) is the minimizing mean. To see this, a vector of zero form in the nonnegative orthogonal complement is form-orthogonal to that entire complement by polarization. It is also orthogonal to \(w\), so it belongs to the eigenspace. Conversely a function of the displayed form in the trial class gives equality by the eigenfunction equations. The constant one in (2) is sharp for the order-one first annular doublet \(U=R(r)e^{i\varphi}\), \(G=I\), with \(R>0\) inside its two consecutive zeros. The spatial function \(\cos\varphi\) realizes equality. Such annuli also carry exact matching smooth angular incidences. [Annular doublet](19-tail-range.md)

Even if the threshold multiplicity exceeds two, (2) is strict for any nonconstant \(f\) constant on a nonempty open patch. In the equality case \(w(f-b)\) would be an eigenfunction. If the patch value equals \(b\), unique continuation makes it zero everywhere. Otherwise \(w\) would solve Helmholtz on that patch. On its zero-free part the polar equation \((\Delta+t)w=|J_Z|^2/w^3\) contradicts positive current mass on every open subset.

The information available from the **full** spatial multiplier class has an exact description. Set \(C_*=C\setminus\{U=0\}\). The negative index of (1) over all bounded Lipschitz multipliers equals \(N_{C_*}^{<}(t)\), independently of \(G\). Indeed \(wf\in H^1_0(C_*)\): replace \(w\) by \((w-\epsilon)_+\), whose support stays away from the zero walls and interior joint zeros by continuity on the compact shell closure. The products converge in \(H^1\) by dominated convergence. Conversely each \(h\in C_c^\infty(C_*)\) equals \(wf\), since \(h/w\) extends by zero to a smooth bounded multiplier with compact support in \(C_*\). Density and the variational characterization of the strict index give the assertion. Since \(w\) is strictly negative, (2) for all these multipliers is equivalent to \(N_{C_*}^{<}(t)=1\). In particular the full family detects the ordinary shell index exactly if the interior joint zeros have zero Sobolev \(H^1\) capacity. Changing \(G\) can improve a finite set of measured trials; the complete index is intrinsic to the same cut domain.

For example let \(f=0,1\) on two open sets with measured \(\mu\)-masses \(m_0,m_1>0\), respectively. Its gradient may be supported in any part of the shell where the field is known. A first doublet requires

\[
             \int_C w^2|\nabla f|^2>\frac{m_0m_1}{m_0+m_1}.          \tag{3}
\]

Minimizing \(m_0b^2+m_1(1-b)^2\) gives the lower bound. No information on \(\mu\) between the two sets is used. The strict inequality in (3) holds for each such cutoff, with no claim of a uniform strict gap after optimizing. The earlier first-doublet tests use angular functions of phase and a known Dirichlet trial on a local cell. The cutoff in (3) may take distinct constants on whole unobserved parts of the shell. [Angular phase form and local-cell tests](../../Schiffer_Ansh/scratchpad/nested-first-doublet-phase-flux.md)

More generally choose \(f_1,\ldots,f_h\) with all their gradients supported in the known shell region and any known measurable subset \(A\subset C\). Each positive eigenvalue of the real matrix

\[
 M_{ij}=\int_A f_i f_j\,d\mu-\int_C w^2\nabla f_i\cdot\nabla f_j     \tag{4}
\]

forces one eigenvalue of the shell strictly below \(t\). Indeed (1) makes the full negative of the trial form dominate \(M\); positive definiteness on a subspace also proves trial independence there. Thus \(r\) positive directions require \(r\) modes strictly below the prescribed frequency squared as well as the two independent modes at it. All measured integrals use the same continued branch in the claimed free part of the shell.

## Five strictly lower directions on a proposed resonant annulus

Take \(k=1\), an actual inner disk of small radius \(a\), and tune the enclosing radius \(b\) so the annular shell satisfies \(\lambda_1<\lambda_2=\lambda_3=1<\lambda_4\). Such pairs have \(a\downarrow0\) and \(b\to R=j_{1,1}>\sqrt{12}\). To obtain them, take a punctured unit disk with shrinking inner radius, then dilate by the square root of its second eigenvalue. Logarithmic cutoffs at the puncture and zero extension give convergence to the disk spectrum. Rotational separation identifies the first angular-order-one doublet converging to the isolated second disk eigenvalue. [Annulus construction](19-tail-range.md) · [Bound \(j_{1,1}>3.75\)](29-guard-example.md)

Use the actual inner disk's plane total as input to (4) with \(G=I\). On each compact annulus away from the origin this total converges in \(C^1\) to the free plane. For instance in the angular expansion the scattered coefficient has magnitude \(|J_m(a)/H_m^{(1)}(a)|\). The constant term is \(O(1/|\log a|)\). To dominate all other terms on a compact annulus, fix \(a_0\) smaller than its inner radius. The power series bound \(|J_m(a)|\le (a/2)^m/m!\) and monotonic decrease of \(|H_m^{(1)}(a)|\) in \(a\) bound the coefficients by \((a_0/2)^m/(m!|H_m^{(1)}(a_0)|)\). Large-order asymptotics on the compact annulus and the derivative recurrence give summable majorants for all the series and their first derivatives. Each fixed coefficient tends to zero. [Bessel limits](https://dlmf.nist.gov/10.7) · [Large-order asymptotics](https://dlmf.nist.gov/10.19) · [Hankel modulus monotonicity](29-guard-example.md)

Start on \(B_R\) with the constant and the real and imaginary parts of \((x_1+ix_2)^m\), \(m=1,2\). For the free plane \(w=1,\ d\mu=dx\). The matrix (4) on the whole disk is diagonal by angular orthogonality. For either degree-\(m\) harmonic \(p\),

\[
    \frac{\int_{B_R}|\nabla p|^2}{\int_{B_R}p^2}=\frac{2m(m+1)}{R^2}<1 .
\]

This follows by radial integration, or from \(\int|\nabla p|^2=(m/R)\int_{\partial B_R}p^2\). The constant has zero gradient. All five signs are strict.

To use only observed quantities, take \(A=\{\eta<r<b\}\). Leave the constant trial equal to one and multiply the four other polynomials by a radial cutoff that is zero for \(r\le\eta\) and one for \(r\ge2\eta\), with gradient \(O(1/\eta)\). Their gradients are now supported in known fluid up to the boundary. In the free-plane limit the matrices converge to the five-dimensional disk matrix as \(\eta\downarrow0\); for degree \(m\) the gradient change has squared integral \(O(\eta^{2m})\). Fix \(\eta\) small enough to keep all five positive eigenvalues. Then take \(a<\eta\) small. Uniform convergence of \(U,\nabla U\) on this annulus and \(b\to R\) preserve all five positive eigenvalues for genuine nonempty-obstacle data. A match would force five shell eigenvalues strictly below one. The actual shell has one. This is a one-column check at exact multiplicity two; the disk pair can also be distinguished directly.

## Counting separate source regions in a spectral window

There is a local obstruction to using a third nonlinear phase trial in the \(L^2\)-residual test. Suppose a cutoff equals one at a simple complex zero, where the differential of \((\Re U,\Im U)\) has real rank two. For real \(h\in C^2(S^1)\), the trial \(\rho h(\theta)\), with \(\rho=|U|,\theta=\arg U\), has locally square-integrable Helmholtz residual there **only if** \(h=a\cos\theta+b\sin\theta\). Indeed off the zero set direct differentiation and the amplitude and current equations give

\[
   (\Delta+t)(\rho h(\theta))=\rho|\nabla\theta|^2(h''+h)(\theta).
\]

Use \((\Re U,\Im U)\) as two local coordinates and complete them to a smooth chart. On a smaller chart its volume Jacobian is bounded above and below. The two singular values of the rank-two differential stay bounded below, so \(|\nabla\theta|\ge c/\rho\). If \(h''+h\) is nonzero on an angular subinterval, the squared residual integral already dominates a positive multiple of \(\int_0^\epsilon dr/r\) off the zero set. A smooth cutoff nonzero at that point adds only bounded commutator terms. Conversely the displayed first harmonics are the two native Helmholtz solutions. The positive and negative parts of a single real phase likewise have a surface measure in their residual on its regular interior zero sheet. Those Lipschitz trials are legitimate for energy tests, including (1), but this singularity precludes inserting them directly in the bounded-guard residual estimate. A simple complex zero is an extra condition, not a general feature of an annular doublet.

In the [bounded-guard test](29-source-spectrum.md) a third mode can instead be forced from several spatially separate linear trials. Let proposed unknown material be contained in finitely many disjoint \(\overline Q_i\) compactly inside a reporting domain \(\Omega\). Assume the measured total \(U\) continues throughout the intervening fluid including each separating collar. Choose cutoffs \(\psi_i,\chi_i\) as in that test, with mutually disjoint compact supports for the \(\chi_i\). They equal one near their respective \(\overline Q_i\). A known background may lie outside \(\overline\Omega\).

Obtain the local real source moments from a smooth surface \(\Sigma_i\) surrounding just \(\overline Q_i\) in the known collar. For every entire real receiver wave \(p\) and \(u_\alpha=\Re(e^{i\alpha}U)\) the moment is

\[
       \int_{\Sigma_i}(u_\alpha\,\partial_\nu p-p\,\partial_\nu u_\alpha).
\]

Indeed Green's identity equates this to the pairing with \((-\Delta-t)u_\alpha^0\) inside \(\Sigma_i\), where zero extension applies inside the hypothetical material. Hence the formula isolates that site's wall charge even though the other sites and their scattered fields are unknown. Either sign of a real receiver wave, with absolute value at most one on \(\overline Q_i\), bounds the local total variation from below. Complex receiver tests work by the same bilinear identity and absolute values. [Related partial-pattern identity](../anisotropy-and-signed-conormal-mass-of-partial-fillings.md)

Apply the local mass and residual bounds of the guard test separately. Suppose site \(i\) has a real subspace of incident quadrature coefficients of dimension \(r_i\in\{0,1,2\}\) on which \(\delta^2\|\chi_i u_\alpha\|_2^2>\|(-\Delta-t)(\chi_i u_\alpha)\|_2^2\) is certified for every nonzero combination, using native Dirichlet operators for the residual. Then at least \(\sum_i r_i\) eigenvalues of \(-\Delta^D_{\Omega\setminus K}\) lie in \((t-\delta,t+\delta)\). The functions and their residuals are supported in the disjoint cutoff regions. The squared-norm difference is strictly positive on their direct sum, so projection onto the window has trivial kernel on a space of the stated dimension. Two certified phases at one site and one at another already require three modes. No strict local wall-source lower bound follows solely from the number of proposed support regions. In the single-shell problem an exact first doublet by itself imposes (2), and does not ensure (3) or (4) is violated.
