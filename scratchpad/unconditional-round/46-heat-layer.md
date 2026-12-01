# A heat-kernel test on an enclosing collar, at every spectral index

Fix the measured full complex far field of a single traveling plane at wavenumber \(k>0\) for an ordinary homogeneous sound-soft obstacle. Let \(C\subset K\subset L\) be a proposed family of fillings in a bounded reporting domain \(H\), with \(L\Subset H\). The lower reference \(C\) may be empty. Only the two endpoint Dirichlet **heat** kernels and the measured field on a free collar are needed in the test below. It applies even if an endpoint or the unknown filling is exactly at a reporting Dirichlet resonance. The heat evolution is a computation on the candidate regions. The physical measurement stays at its original frequency and incidence.

If the fixed reference \(C\) has a different far field from the measurement, some finite version of the test rejects \(C\) and every filling within the resulting positive error tolerance on the heat kernels. This assertion holds at arbitrarily high spectral index and in all dimensions \(n\ge2\). A *single* real quadrature of the measured field suffices for that rejection. The test uses its spatial cutoffs and the common low eigenspace of a possible filling. In particular the number of detectable independent columns of the comparison matrix has no two-quadrature ceiling.

## The finite test

Use a ball or a smooth bounded \(H\) with connected \(H\setminus C\) and an unobstructed outer collar. Its boundary and the collars used here can always be chosen outside the actual obstacle when testing a fixed pair. For an unknown support search, the following observations require the stated determination of the measured total \(U\) on the cutoff transition sets. For example they may all be reached from the exterior avoiding the entire trial enclosure \(L\). Choose real smooth cutoffs \(\chi_j\) vanishing near \(\partial H\), constant near \(L\), with derivatives supported in this known fluid. They may equal one or zero near \(L\). Take any real quadrature \(u_j\) of the fixed measured total, with the same quadrature permitted for every cutoff. Compute the compact volume functions

\[
   f_j=-(\Delta\chi_j)u_j-2\nabla\chi_j\cdot\nabla u_j .
\]

Choose real tests \(h_i\in C_c^\infty(Y)\) on an outer fluid collar \(Y\) where all cutoffs vanish. At a match the true cutoff fields \(p_j=\chi_j u_{K,j}\) satisfy

\[
     (A_K-k^2)p_j=f_j,\qquad p_j|_Y=0,
     \qquad A_K=-\Delta^D_{H\setminus K} .                              \tag{1}
\]

Indeed they vanish on both Dirichlet boundaries and the commutator on their transitions is known. The domain assertion follows from the variational characterization of the Dirichlet Laplacian since the commutator is in \(L^2\).

Take \(m\) with \(\delta=\lambda_{m+1}(A_C)-k^2>0\). The choice \(m=N_{A_C}^{\le}(k^2)\) is allowed. Regard all heat operators as acting by zero extension in \(L^2(H)\), and put

\[
       M_D(T)=\int_0^T e^{k^2s}e^{-sA_D}\,ds .
\]

At every finite \(T>0\) the kernels of \(M_C(T),M_K(T),M_L(T)\) are nonnegative, symmetric, and ordered pointwise in that order, largest first. The parabolic comparison principle gives this ordering at each positive time by applying the two heat evolutions to nonnegative initial data. The smaller fluid imposes zero additional boundary values while the comparison has nonnegative values there. Time integration preserves the inequalities. Only pairs of points in the common clear fluid are required. The cutoff transitions may be separated from the readout collar, avoiding the diagonal singularity of the integrated kernel.

Allow a different heat time \(T_j>0\) in each column. Define \(B_j=M_C(T_j)-M_L(T_j)\), and the real matrices

\[
 \begin{split}
 Z_{ij}&=\left\langle h_i,\tfrac12[M_C(T_j)+M_L(T_j)] f_j\right\rangle,\\
 E_{ij}&=\tfrac12\left\langle |h_i|,B_j |f_j|\right\rangle.
 \end{split}
\]

Let \(Jz=(\langle h_i,z\rangle)_i\), with \(\|J\|^2\) equal to the largest eigenvalue of the readout Gram matrix. Every matching intermediate filling must obey

\[
 \boxed{\quad
 \sigma_{m+1}(Z)\ \le\ \|E\|_{\rm op}+
       \frac{\|J\|}{\delta}
          \left(\sum_j e^{-2\delta T_j}\|f_j\|_2^2\right)^{1/2} .\quad}                \tag{2}
\]

Indeed spectral calculus in (1), including the value at \(\lambda=k^2\), gives \(M_K(T_j)f_j=p_j-e^{-T_j(A_K-k^2)}p_j\). By eigenvalue monotonicity the subspace above the first \(m\) modes of \(A_K\) has energy at least \(k^2+\delta\). The corresponding projection of \(p_j\) has norm at most \(\|f_j\|_2/\delta\). After testing on \(Y\), each column \(JM_K(T_j)f_j\) is consequently within \(\|J\|e^{-\delta T_j}\|f_j\|_2/\delta\) of the image of **the same first \(m\) eigenfunctions of \(A_K\)**. The column error bound in Euclidean norm gives the second term of (2) by the Frobenius bound. The known midpoint differs entrywise from the unknown matrix by at most \(E\), hence in operator norm by at most \(\|E\|_{\rm op}\), by testing unit vectors and taking entrywise absolute values. The distance to matrices of rank at most \(m\) is \(\sigma_{m+1}\), proving (2). Large eigenfunction coefficients at a buried pole do not enter the right side.

Reciprocity can tighten scalar versions of this bound if the sources and readouts overlap or are pooled. For any finite real signed linear combination of the entries sharing a single time, write its kernel test as \(W(x,y)=\sum t_{ij}h_i(x)f_j(y)\) and use \(W_{\rm sym}=(W(x,y)+W(y,x))/2\). The midpoint error for this signed combination is bounded by \(\frac12\iint B(x,y)|W_{\rm sym}(x,y)|\,dxdy\). This follows by using symmetry before taking absolute values. It is the exact supremum over symmetric measurable kernels between the two endpoint kernels, with either sign of the extremal error attained by choosing the appropriate endpoint on the positive and negative parts of the test. Actual obstacle heat kernels obey additional conditions.

## Every distinct reference pattern admits a finite witness

Fix a regular closed reference \(C\), possibly empty, with connected exterior. Choose \(H\) large enough that the measured native field of some actual generator and the reference exterior are both free throughout a common outer annulus. Choose a cutoff \(\chi=1\) on a ball containing that generator and \(C\), zero on a collar \(Y\) of the outer boundary. Choose an intervening free open patch \(W\) where the cutoff can vary. All the field evaluations below are outside that ball. The following proof needs no spectral simplicity and includes the case \(k^2\in\sigma(A_C)\).

Write \(A=A_C\), let \(S\) be its real eigenspace sum at eigenvalues at most \(k^2\), and put \(m=\dim S\). Denote by \(P\) its orthogonal projection and by \(G_>=(A-k^2)^{-1}(I-P)\) the inverse on its high complement, defined as zero on \(S\). Restriction to any nonempty open patch of \(H\setminus C\) is injective on \(S\). To see this, a finite sum of eigenfunctions is real analytic on the connected fluid, so vanishing on that patch makes its sum zero throughout. Orthogonality of the distinct eigenspaces then recovers its coefficients.

If the reference pattern differs from the measured pattern, for at least one of its two measured real quadratures, with commutator \(f\) built from \(\chi\), the function

\[
                      (G_> f)|_Y\ \notin S|_Y .                       \tag{3}
\]

Otherwise, for each quadrature choose \(z\in S\) such that \(v=G_>f-z\) vanishes on \(Y\). Its equation is \((A-k^2)v=f-Pf-(A-k^2)z\). On \(Y\) both \(v\) and \(f\) vanish. The element \(Pf+(A-k^2)z\) of \(S\) vanishes there and hence everywhere by restriction injectivity. Thus \((A-k^2)v=f\), including compatibility at any exact pole. Add \((1-\chi)u\) to \(v\) in the reporting fluid, taking this term as zero near the enclosed solids where \(\chi=1\). The added commutator cancels \(f\). The sum has zero trace on \(C\) and equals the measured quadrature on the full outer collar. Combining the two real constructions and attaching the measured total outside \(H\) gives the genuine scattering solution for \(C\) with the measured plane and pattern, a contradiction. For an empty reference this would give an entire outgoing scattered wave, which is zero; every nonempty sound-soft obstacle has nonzero scattering for a traveling plane.

Use just the real quadrature \(u\) satisfying (3). Take an orthonormal basis \(\phi_i\) of slow eigenfunctions, with eigenvalues \(\lambda_i\). Select \(m\) spatial bumps \(\eta_j\in C_c^\infty(W)\) so the real matrix

\[
        D_{ij}=\langle \phi_i, w_j\rangle,\qquad w_j=\eta_j u,
\]

is invertible. A linear combination of the rows annihilating every such bump would make a slow function vanish where \(u\ne0\) in \(W\). This is an open nonempty set by analyticity and the nonzero incoming standing wave. Restriction injectivity proves surjectivity of this finite-dimensional moment map. Use these \(m\) bumps as cutoffs supported wholly in known fluid and \(\chi\) as the final cutoff. Their commutators are \(f_j=(A-k^2)w_j\) and \(f\), respectively. Choose \(m+1\) smooth readouts on \(Y\) dual to the independent real restrictions \(\phi_1,\ldots,\phi_m,G_>f\), possible because test functions separate their finite-dimensional span.

Set the same \(T\) for all columns. For the empty *bracket width* \(L=C\), the first \(m\) observed columns of \(Z=JM_C(T)[f_1,\dots,f_m,f]\) are exactly \(-Je^{-T(A-k^2)}w_j\) since \(w_j=0\) on \(Y\). Put \(\gamma_i=k^2-\lambda_i\ge0\), \(D_T=\operatorname{diag}(e^{\gamma_iT})\), and \(z_{T,i}=\langle\phi_i,f\rangle\int_0^T e^{\gamma_i s}ds\). With the chosen readout coordinates the resulting matrix is

\[
              Z=\begin{pmatrix}-D_TD&z_T\\0&1\end{pmatrix}
                       +O(e^{-\delta T}) .                            \tag{4}
\]

In the last column the high part of \(M_C(T)f\) is \(G_>f-e^{-T(A-k^2)}G_>f\). The inverse of the displayed block matrix has norm at most \(c(1+T)\): \(D_T^{-1}\) has norm at most one, and each component of \(D_T^{-1}z_T\) is bounded for \(\gamma_i>0\) and grows at most linearly when \(\gamma_i=0\). Thus \(\sigma_{m+1}(Z)\ge c'/(1+T)\) at large \(T\). The right side of (2) is exponentially small at \(L=C\). One finite time therefore gives a strict violation. If \(m=0\), (3) simply gives one nonzero high inverse column and the same conclusion.

Freeze that finite time, the cutoffs and the readouts. For any larger trial enclosure \(L\) on whose exterior they remain accessible, the matrix midpoint moves from the baseline matrix by at most \(\|E\|_{\rm op}\). Thus a baseline singular-value excess greater than \(2\|E\|_{\rm op}\) over the exponential term rejects all fillings from \(C\) to \(L\). This version uses only finite heat integrals of known functions, without solving the positive-frequency scattering problem on any intermediate solid. At a fixed reference, having no violation in the complete family of these tests is equivalent to equal data. The construction establishing existence of the witness can use the known reference spectrum, while checking a proposed witness uses (2).

## Buried physical examples with arbitrarily many lower modes

At any prescribed \(k,d\), choose a true Dirichlet ball \(D\) and an empty lower reference \(C\). Take \(H\) to be a larger ball. The two patterns differ by nontransparency, so (3) and (4) supply a finite witness from a single actual quadrature. Choose the prospective upper enclosure \(L_\epsilon\) to be the closed concentric ball of radius \(\epsilon\) strictly inside \(D\). Each endpoint pairing defining \(E\) tends to zero as \(\epsilon\downarrow0\). Indeed a point has zero \(H^1\) capacity in \(n\ge2\), using a logarithmic cutoff in dimension two and a radial cutoff of energy \(O(\epsilon^{n-2})\) in higher dimensions. Thus the union of the increasing zero-extended form spaces \(H^1_0(H\setminus L_\epsilon)\) is dense in \(H^1_0(H)\). Coercive resolvent minimization gives strong convergence of the resolvents at negative energy, hence of the bounded continuous spectral multipliers \(e^{-sA_{L_\epsilon}}\) at \(s>0\) by polynomial approximation in that resolvent. Dominated convergence under the finite integral gives the claimed pairings. Inequality (2) now excludes *every* sound-soft solid in the small central ball, with no regularity constant or component count for the filling. Dilation of both fixed balls makes the number of eigenvalues below \(k^2\) in the reporting ball and in the actual annular fluid between the true wall and the trial enclosure arbitrarily large. One may choose the reporting radius at a Dirichlet eigenfrequency as well. Calibration and evaluation use a single physical wave throughout.

The one-time residual count for two physical phases and the indefinite static Dirichlet-to-Neumann guard treat the same inverse problem by other tests. Here arbitrarily many cutoffs of **one** measured quadrature use a common unknown low eigenspace. Domain ordering of the heat kernel controls the resulting observation columns even when the static Green function changes sign or has a pole. The error in (2) can grow with heat time for a wide geometric bracket. The theorem distinguishes a fixed reference whose physical pattern is different and provides its finite certificate; it does not force distinct physical references to have different patterns. [Cutoff residual count](29-source-spectrum.md) · [Static bracketing at poles](../../Schiffer_Ansh/scratchpad/buried-soft-operator-guards.md) · [Earlier subcritical positive transfer](../../Schiffer_Ansh/scratchpad/buried-wall-positive-angular-transfer.md)
