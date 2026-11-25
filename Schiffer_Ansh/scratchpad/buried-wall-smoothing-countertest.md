# An exactly matching buried nonlocal wall with only two real input phases

Let a true compact smooth real-analytic wall \(\Gamma=\partial D\) have uniform sound-soft or sound-hard boundary type. Fix any \(k>0\) and any one plane wave. Strict convexity and symmetry play no role; in particular the result applies to every strictly convex nonsymmetric analytic example. On every sufficiently shallow strictly interior parallel wall \(\Sigma_t\), the same full one-wave far-field column can be realized by a real symmetric finite-rank smoothing perturbation of the hard boundary condition. For a true soft wall a rank-two positive-semidefinite perturbation suffices. For a true hard wall the perturbation can have operator norm \(O(t)\). This compares one exact column and its entire high-angular tail at all orders. The new boundary condition couples different surface points and is outside the geometric class in Problem 1.

## Cauchy data at the buried surface

Use the normal \(\nu\) pointing from the enclosed material toward the fluid. Analytic boundary regularity for the homogeneous boundary problem and analytic Cauchy continuation give a single common collar of \(\Gamma\) in which the native field is analytic, at this fixed \(k\). Let
\[
 f_1+i f_2=U|_{\Sigma_t},\qquad g_1+i g_2=\partial_\nu U|_{\Sigma_t}.
\]
The exact real flux identity gives \(\langle f_i,g_j\rangle=\langle f_j,g_i\rangle\) on the real \(L^2(\Sigma_t)\) space. Indeed Green's identity on the collar has a zero skew boundary term on the true wall for either homogeneous boundary condition. At a soft wall let \(q_1+iq_2=\partial_\nu U|_{\Gamma}\). The \(q_i\) are real-linearly independent: a vanishing combination, together with the zero value on the wall, would force that phase projection of the physical field to vanish throughout the exterior. A real projection of the incident traveling plane wave cannot tend to zero at infinity, while the scattered projection does. At a hard wall the two real *values* are independent by the same Cauchy and traveling-wave argument, since both conormals vanish there.

## Soft true wall and an exact rank-two operator

Under normal projection to the original wall, \(f_i=-tq_i+O(t^2)\) and \(g_i=q_i+O(t)\) in every fixed smooth norm. The area form changes by a relative \(1+O(t)\). Consequently the symmetric matrix \(M_{ij}=-\langle f_i,g_j\rangle=t\langle q_i,q_j\rangle_\Gamma+O(t^2)\) is positive definite at every sufficiently small \(t\). Define
\[
 B_t h=\sum_{i,j=1}^2 g_i (M^{-1})_{ij}\langle g_j,h\rangle.
\]
Complexify this real operator linearly when imposing the time-harmonic problem. It has a smooth real symmetric kernel, rank exactly two and positive semidefinite quadratic form. By the symmetry of \(M\), \(B_t f_i=-g_i\); hence
\[
 \partial_\nu U+B_t U=0\quad\hbox{on }\Sigma_t.
\]
The measured continuation is the physical scattering solution of this alternate boundary problem. The exterior outgoing problem is Fredholm by finite-rank perturbation of Neumann, and the homogeneous problem has zero radiating flux by self-adjointness, hence vanishes by Rellich. This operator is reciprocal and lossless at the stated frequency. Positivity above uses the explicitly chosen solid-outward normal in the displayed boundary law. No time-domain stability of an arbitrary nonlocal material model is implied. No real linear operator of rank one on this surface can produce both prescribed conormals, since \(g_1,g_2\) remain independent. Its cost is finite for each \(t>0\), of order \(1/t\) in operator norm as \(t\to0\).

## Hard true wall and a vanishing perturbation

Here \(f_1,f_2\) converge smoothly to two independent wall traces, and \(g_i=O(t)\). Let \(P\) be the orthogonal projection onto \(V=\operatorname{span}\{f_1,f_2\}\). Define \(A\) by \(A f_i=-g_i\) on \(V\), extending as zero on \(V^\perp\). Then \(A=AP\) and \(PA P\) is self-adjoint by the flux identity. The real self-adjoint operator
\[
 B_t=A+A^*-P A P
\]
agrees with \(A\) on \(V\): \(A^*P=PAP\) since \(A=AP\) and the compression is symmetric. Its range is contained in \(V+\operatorname{span}\{g_1,g_2\}\), its kernel is smooth, and its real \(L^2\) norm is \(O(t)\) by the uniformly nonsingular Gram matrix of the \(f_i\). The buried hard wall with this perturbation reproduces the original exact column. At any single fixed interior report on which the native field continues and the two traces are independent the same rank-at-most-four construction works, without a small-norm assertion.

## What the angular symbol misses

The perturbations have zero pseudodifferential symbol to every finite order. For example if \(P_L\) projects onto all surface Laplace eigenfunctions with eigenvalue at most \(L^2\), then at each fixed \(t\), for every integer \(M\), \(\|(1-P_L)B_t\|+\|B_t(1-P_L)\|=O_{M,t}((1+L)^{-M})\). This follows directly by applying powers of the surface Laplacian to the finitely many smooth input and output functions. Yet the single matched column has exactly the same coefficients at **all** angular orders, not merely identical asymptotic bounds. Reciprocity and conservation of radiating energy are also retained by the entire scattering law at this frequency.

**What worked.** The two known real Cauchy traces satisfy exactly the one compatibility condition for interpolation by a real symmetric boundary operator. In the soft case the thin inward gap makes the interpolating Gram matrix positive definite. In the hard case it makes the required operator arbitrarily small.

**What failed.** These finite-rank boundary laws are nonlocal. The construction does not produce a buried Dirichlet or Neumann solid with the same data. Thus angular symbol estimates, reciprocity and losslessness by themselves cannot rule out all buried alternatives, while an argument using the literal local wall condition can do so. The [positive angular transfer test](buried-wall-positive-angular-transfer.md) gives one such local-wall exclusion.
