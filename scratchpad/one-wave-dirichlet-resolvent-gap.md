# A signed Dirichlet resolvent gap for an exact sound-soft collision

Let two distinct admissible closed sound-soft solids \(D,K\) lie strictly inside a ball \(B=B_R\subset\mathbb R^n\), \(n\ge2\). Assume their complete complex far fields agree at \(k>0\) for a list of traveling plane waves whose directions represent \(p\ge1\) distinct unoriented axes. One prescribed wave gives \(p=1\). For any closed \(J\subset B\), let \(R_J(s)\) be the Dirichlet inverse of \(-\Delta+s\) on \(B\setminus J\), extended by zero to \(L^2(B)\), with zero outer trace and \(s\ge0\). These compact self-adjoint operators depend only on candidate geometry.

Let \(G\) be the unbounded component of the common exterior, \(M=\mathbb R^n\setminus G\), and \(P\) the union of the bounded components of the common exterior. Suppose \(K\) has material outside \(D\). With \(m=2p+1\), at least \(m\) eigenvalues of \(R_D(s)-R_M(s)\) are at least \(1/(s+k^2)\). If \(P\) is empty this holds for \(R_D(s)-R_K(s)\) as well. In particular it holds for **every strictly nested collision**, with the smaller solid first. For a crossing pair with connected common exterior the difference has at least \(m\) eigenvalues of each sign of absolute value at least \(1/(s+k^2)\).

More generally write \(b_s(P)=\|{\bf1}_P R_\varnothing(s){\bf1}_P\|_{2\to2}\). The same count for \(R_D(s)-R_K(s)\) holds at the lower threshold
\[
 h=\frac1{s+k^2}- b_s(P)\min\{1,k^2 b_0(P)\}                       \tag{1}
\]
whenever \(h>0\). The signs interchange when \(D\) has material outside \(K\). This is a necessary separation of the two geometry-dependent operators under an exact far-field collision. It also supplies an injectivity test from finitely many entries of those operators.

## The discrepancy subspace

Let \(C\) be a connected component of \((\mathbb R^n\setminus D)\setminus\overline G\) containing an interior point of \(K\). Such a point and component exist by regularity of the solids and protrusion. On \(C\) the total field of \(D\) for each incident wave solves Helmholtz and vanishes on the entire frontier. On \(\partial D\) this is its physical trace. Every remaining frontier point lies in the fluid of \(D\), on \(\partial G\cap\partial K\), where equality from \(G\) gives the trace of the other field. For each real quadrature the positive and negative parts truncated at a positive level have compact support in \(C\) and converge to their respective parts in \(H^1(C)\). Hence the restricted quadratures lie in \(H^1_0(C)\) even for irregular \(C\).

Choose one direction per axis. The resulting \(2p\) real fields are independent on \(C\). A real dependence continues to the connected exterior of \(D\), so a real linear combination of the incident quadratures tends to zero at infinity. Along a ray with all \(2p\) signed projected wave vectors distinct, the long mean squared modulus of this finite exponential sum equals the sum of the squared coefficient moduli. Thus all coefficients vanish. Each quadrature solves the weak Dirichlet eigenfunction equation at \(k^2\) on \(C\). The first eigenvalue of this bounded connected open set is simple, so it is strictly below \(k^2\). Adjoining its ground state and taking the complex span gives an \(m\)-dimensional space \(L\subset H^1_0(C)\) on which
\[
                       \|\nabla w\|_2^2\le k^2\|w\|_2^2 .
\]
The same proof uses any improved quadrature rank established for the prescribed list in place of \(2p\). [Rank for prescribed illuminations](finite-waves.md)

Extend \(w\in L\) by zero. It belongs to \(H^1_0(B\setminus D)\), has support in \(M\), and is orthogonal to the input space on which \(R_M\) acts. In the quadratic variational formula for \(R_D\) take the test \(v=w/(s+k^2)\). This gives
\[
  (w,R_D(s)w)\ \ge\ 2\Re(w,v)-\|\nabla v\|_2^2-s\|v\|_2^2
          \ \ge\ (s+k^2)^{-1}\|w\|_2^2 .
\]
Here and below the inner product in a quadratic expression is real. The min–max principle proves the claim about \(M\). The only part of the input seen by \(R_K\) is \({\bf1}_P w\), up to the physical boundaries of measure zero. Domain inclusion and the variational formula imply \(0\le R_K(s)\le R_\varnothing(s)\). Thus \((w,R_K(s)w)\le b_s(P)\|{\bf1}_P w\|_2^2\). The norm squared of the restriction map \(H^1_0(B)\to L^2(P)\), with energy norm \(\|\nabla w\|_2\), is \(b_0(P)\), as follows by composing the restriction with its energy-space adjoint. This bounds \(\|{\bf1}_P w\|_2^2\) by \(\min\{1,k^2 b_0(P)\}\|w\|_2^2\) on \(L\), proving (1).

There is a version retaining the local spectrum of the pockets. Let \(\mu_1\ge\mu_2\ge\cdots\ge0\) be the eigenvalues of \({\bf1}_P R_\varnothing(s){\bf1}_P\), with zero padding. Impose on \(L\) orthogonality of \({\bf1}_P w\) to its first \(r<m\) eigenvectors. On the resulting space of dimension at least \(m-r\), (1) holds with \(\mu_{r+1}\) in place of \(b_s(P)\). Thus a small number of large pocket responses can use up only that many of the counted directions.

In the plane one may use \(m=3p\) in every conclusion. Apply the planar eigenvalue count to the list with one representative per axis. At least \(p\) eigenvalues on \(C\) lie strictly below \(k^2\), in addition to the \(2p\) independent modes at \(k^2\). More generally take the entire spectral subspace up to \(k^2\) on \(C\). [Planar discrepancy eigenvalue count](planar-prescribed-wave-index.md)

## A positive bound for general pockets

Put \(a_0=(s+k^2)^{-1}\), \(b=b_s(P)\), and \(J=C\cap K^\circ\). Let \(\theta\) be the smallest eigenvalue of the \(L^2(J)\) Gram matrix of an \(L^2(C)\)-orthonormal basis of \(L\). This number is positive. The chosen \(J\) contains an open ball and every element of \(L\) is real analytic in connected \(C\), being a finite sum of interior Laplace eigenfunctions. Then
\[
  \lambda_m^+\big(R_D(s)-R_K(s)\big)\ \ge\
  \frac{a_0-b+\sqrt{(a_0-b)^2+4a_0b\theta}}{2}>0 .
\]
Indeed on \(L^2(C)\) the form compression of the resolvent difference is at least \(a_0\Pi_L-b{\bf1}_{P\cap C}\). The first term follows by testing with \(a_0\Pi_L f\) for arbitrary \(f\in L^2(C)\). For the second term use the preceding restriction bound. Up to null sets \(C\) splits into \(J\) and \(P\cap C\). Choose an orthonormal basis \(w_i\) of \(L\) diagonalizing the material Gram matrix, with eigenvalues \(t_i\). The pairs \({\bf1}_Jw_i,{\bf1}_{P\cap C}w_i\) span mutually orthogonal spaces. On the normalized pair for \(0<t_i<1\) the lower comparison operator has matrix
\[
 \begin{pmatrix}
 a_0t_i & a_0\sqrt{t_i(1-t_i)}\\
 a_0\sqrt{t_i(1-t_i)} & a_0(1-t_i)-b
 \end{pmatrix}.
\]
Its larger eigenvalue is the stated expression with \(t_i\) replacing \(\theta\), and increases with \(t_i\). For \(t_i=1\) the one material vector gives \(a_0\). These \(m\) orthogonal tests prove the claim. The positive bound can degenerate when bounded-energy eigenmodes concentrate in a joint pocket. All its inputs refer to the candidate domains and their non-scattering Dirichlet spectra.

## Volume and fixed finite-dimensional tests

For \(V=|P|>0\), put \(a=(V/\omega_n)^{1/n}\), where \(\omega_n\) is the unit ball volume. Every \(b_s(P)\), including \(b_0(P)\), is bounded above by
\[
 b(V)=
 \begin{cases}
 a^2/[2(n-2)], & n\ge3,\\
 \tfrac12a^2\log(2R/a)+\tfrac14a^2, & n=2 .
 \end{cases}
\]
Set \(b(0)=0\). For \(n\ge3\) the free-ball Dirichlet Green kernel at zero mass is majorized by the Newton kernel. In dimension two the maximum principle bounds it by \((2\pi)^{-1}\log(2R/|x-y|)\). Each majorant is radial decreasing as a function of \(x-y\) and nonnegative for \(x,y\in B\). For fixed \(x\) its integral over \(P\) is at most its integral over the radius-\(a\) ball centered at \(x\). Radial integration gives the display, and Schur's test gives the norm bound at zero mass. Resolvent monotonicity in \(s\) completes the estimate.

Let \(\lambda_B=\lambda_1^D(B)\) and \(\Pi_\Lambda\) be the orthogonal projection onto the ordinary Dirichlet ball modes of eigenvalue at most \(\Lambda>0\). For all admissible \(J\),
\[
  \|(1-\Pi_\Lambda)R_J(s)\|\le [\Lambda(\lambda_B+s)]^{-1/2}.
\]
Indeed the energy identity for \(u=R_J(s)f\) gives \(\|\nabla u\|_2\le\|f\|_2/\sqrt{\lambda_B+s}\), and zero extension and the spectral tail estimate give the result. With \(A=R_D(s)-R_K(s)\), the triangle inequality and adjoints yield
\[
                   \|A-\Pi_\Lambda A\Pi_\Lambda\|
                      \le 4[\Lambda(\lambda_B+s)]^{-1/2}.
\]
If \(h>0\) and this error is smaller than \(h/2\), the finite matrix \(\Pi_\Lambda A\Pi_\Lambda\) must exhibit at least the stated number of eigenvalues of the indicated sign and absolute value at least \(h/2\). For nested candidates, one may take \(h=(s+k_+^2)^{-1}\) simultaneously for \(0<k\le k_+\). The matrix entries are Poisson or screened Dirichlet solves on the candidate geometries. The only scattering measurements in the uniqueness assertion are the far fields of the originally prescribed illuminations.

For general pairs with large common-fluid pockets, the filled comparison with \(R_M\) still holds. Geometric assumptions alone do not force the pocket contribution in (1) to be small. For example two copies of a thick annulus opened by thin radial doors at opposite angles have a joint trapped central disk, and the sole discrepancy chamber on either side contains that disk. [Joint local injectivity near a fixed reference](mosco-stability-of-nonzero-chambers.md)
