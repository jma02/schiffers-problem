# Which individual plane waves can excite a resonant shell?

Fix \(k>0\), either homogeneous boundary condition, and two admissible \(C^2\) obstacles with \(\overline{D_-}\subset D_+\). Assume \(D_+\) is connected. Let \(C=D_+\setminus\overline{D_-}\), let \(\Gamma=\partial D_+\), and orient \(\nu\) on \(\Gamma\) towards infinity. The eigenspace \(E_C(k^2)\) for the chosen boundary condition on *both* parts of \(\partial C\) is finite dimensional. Its elements may be complex. Choose any open ball \(B\) with \(\overline B\subset D_+\).

The constructions below use exact shell eigenfunctions, a free outgoing fundamental solution, and integrals on \(B\). They characterize all incident directions of coincidence for this particular pair, even if either solid separately has an interior resonance. The eigenfunctions and the geometry of the proposed pair are inputs. The construction does not generate unknown competitors from a measured far field.

## Experiment 1. Turn shell eigenfunctions into candidate incident fields

Let \(Sg(x)=\int_\Gamma\Phi_k(x,y)g(y)\,ds_y\) and \(Dg(x)=\int_\Gamma\partial_{\nu_y}\Phi_k(x,y)g(y)\,ds_y\), where \(-(\Delta+k^2)\Phi_k=\delta\) and \(\Phi_k\) is outgoing. For \(v\in E_C(k^2)\) define an analytic field in \(D_+\) by
\[
 P_v(x)=
 \begin{cases}
 S(\partial_\nu v)(x) &\text{for Dirichlet},\\
 -D(v|_\Gamma)(x) &\text{for Neumann}.
 \end{cases}
\]
Then the two obstacles have the same far field for \(I=e^{ikx\cdot d}\) **if and only if** \(I|_B=P_v|_B\) for some shell eigenfunction \(v\).

For necessity take the smaller obstacle's total field on \(C\). Equality of the far fields identifies it with the larger obstacle's total field in the larger obstacle's connected exterior, so both homogeneous traces on the two shell walls have the correct type. In particular \(v\) is a shell eigenfunction. Define \(U\) as the larger obstacle's total field on its exterior and zero throughout \(D_+\). The radiating piecewise field \(U-I\) equals \(-P_v\) on both sides of \(\Gamma\). For Dirichlet their traces agree across \(\Gamma\), and both have outer-minus-inner normal derivative jump \(\partial_\nu v\). For Neumann their normal derivatives agree across \(\Gamma\), and both have value jump \(v|_\Gamma\). These statements use the jumps \(\partial_\nu^+ S-\partial_\nu^- S=-\mathrm{Id}\) and \(\gamma^+D-\gamma^-D=\mathrm{Id}\). The difference has zero jumps, hence is an entire outgoing Helmholtz solution and vanishes. The interior identity is \(I=P_v\).

Conversely an equality on \(B\) continues throughout the connected \(D_+\). In the outer exterior take \(u=I-P_v\) with the same layer integral evaluated there. Its exterior Cauchy data are \((0,\partial_\nu v)\) in the soft case and \((v,0)\) in the hard case. Thus it is the physical total field of \(D_+\). Joining it to \(v\) across \(\Gamma\) gives a weak Helmholtz solution throughout the exterior of \(D_-\) with the prescribed boundary condition and radiation behavior there. Exterior uniqueness proves equality of both far fields.

**What worked.** Retaining both Cauchy traces and the layer jumps identifies the *particular* entire incident field. Solving an interior Dirichlet or Neumann problem on \(D_+\) is unnecessary, so an eigenvalue of the solid creates no exception.

**Where it stops.** A nonzero shell eigenfunction produces an interior incident-field candidate \(P_v\). Entire extension, and in particular extension as a travelling plane wave, imposes additional conditions.

## Experiment 2. Recover all directions by finite linear algebra

Start with the span \(V_0=\{P_v|_B:v\in E_C(k^2)\}\) as a space of analytic functions on the ball. Form the decreasing sequence
\[
 V_{n+1}=\{f\in V_n:\partial_j f\in V_n\ \text{for every }1\le j\le N\}.
\]
After at most \(\dim V_0\) strict drops, the stabilized space \(W\) is invariant under every coordinate derivative. Any pure exponential in \(V_0\) belongs to every \(V_n\), since each of its derivatives is its own constant multiple. Conversely, the restricted derivatives on \(W\) are commuting finite matrices. Any simultaneous eigenvector with \(\partial_j f=\zeta_j f\) satisfies \(f(x)=c\exp(\zeta\cdot x)\) on \(B\), by differentiating \(e^{-\zeta\cdot x}f\). Here \(c\ne0\), and the PDE gives \(\sum_j\zeta_j^2=-k^2\). This obtains exactly all exponentials in \(V_0\). The joint eigenvalues with \(\zeta\in i\mathbb R^N\) give precisely the directions \(d=\zeta/(ik)\) that share a column for the two physical obstacles. Rescale \(v\) to fix the incident amplitude and phase. Generalized eigenvectors are unnecessary.

Each reduction can use exact integrals and positive semidefinite matrices. For a basis \(f_1,\ldots,f_s\) of \(V_n\), form the \(L^2(B)\) orthogonal projection \(\Pi_n\) onto that span through its Gram matrix. Compute the Hermitian Gram matrix of the vector-valued functions
\[
 \big((1-\Pi_n)\partial_1f_i,\ldots,(1-\Pi_n)\partial_Nf_i\big),\quad 1\le i\le s.
\]
Its nullspace gives the next span. Equality in \(L^2(B)\) is equality of the analytic germs. In particular a **positive definite first defect matrix rules out coincidence for every single plane-wave direction**, at a shell eigenvalue of any multiplicity. When \(W\ne0\), inspecting its joint eigenvalues can still exclude all physical directions. This characterization assumes exact values of the integrals and an exact basis of the shell eigenspace.

An alternative one-step test uses the modulus of \(P_v\) in \(B\). A complex Helmholtz solution whose modulus is identically one there is a plane wave. Its phase \(\phi\) on the ball satisfies \(\Delta\phi=0\) and \(|\nabla\phi|^2=k^2\). The identity \(\Delta|\nabla\phi|^2=2|\nabla^2\phi|^2\) then makes the phase affine. For a basis \(P_1,\ldots,P_s\), the condition \(|\sum c_jP_j|^2=1\) is a linear identity in the entries of a positive semidefinite rank-one Hermitian matrix \(cc^*\). The real functions appearing in this identity together with \(1\) have span of dimension at most \(s^2+1\). That many suitably chosen point evaluations anywhere in \(B\) suffice to check the identity: choose points successively that reduce the common evaluation kernel until it is zero. The derivative test avoids the rank constraint.

**What worked.** Requiring the incident field to be a pure plane wave can be expressed by a finite procedure on the eigenspace. A rank computation tests a stronger requirement than a lower bound on eigenvalue multiplicity.

**Where it stops.** Positivity of the defect quadratic form follows automatically. *Strict* positivity or absence of imaginary joint eigenvalues requires geometry, and neither follows from its algebraic construction. Approximate nullspaces at a resonance require separate error control.

## Experiment 3. Test a resonant shell with many available modes

Take a concentric circular annulus \(a<r<b\). Angular mode \(n\) of a shell eigenfunction must obey \(|n|\le kb\) by the radial energy identity, for either boundary condition. Since the exterior circle is rotation-invariant, both layers preserve angular order. Thus every element of \(V_0\) has angular spectrum in a single finite band on each circle of radius \(0<r<b\), after continuing from \(B\) to the full outer disk.

Here \(W=0\) even when the shell eigenvalue has high multiplicity. Otherwise its commuting complex derivative matrices have a common eigenvector. Its exponential on a circle would have the form \(\exp(r(Ae^{i\theta}+Be^{-i\theta}))\) with \(4AB=-k^2\). This function has an essential singularity at zero in the complex variable \(e^{i\theta}\). A finite trigonometric polynomial is a Laurent polynomial and cannot have that singularity. This also excludes evanescent incident exponentials with complex propagation vector. For a concrete soft resonance of multiplicity at least two, take \(k=1\) and let \(a,b\) be consecutive positive roots of \(J_1\). Then \(J_1(r)e^{\pm i\theta}\) are shell eigenfunctions. The corresponding regular angular-order-one functions can excite both walls as entire incident fields; the derivative criterion still excludes every pure plane wave. In this example the outer solid has a Dirichlet eigenvalue at the very same frequency.

**What worked.** The shell eigenspace is genuinely nontrivial at this frequency, yet its induced incident fields contain no individual plane direction. The test survives the simultaneous outer-solid resonance.

**Where it stops.** A nonconcentric shell generally produces infinite angular spectra in its interior layer fields. The same spectral cutoff cannot be assumed for nested analytic ovals.
