# Measured normal-trace moments at the third eigenvalue of an arbitrary enclosure

Let \(\Omega\) be a fixed connected smooth enclosure with connected exterior. All candidate soft obstacles are strictly contained in it. The prescribed plane wave and its single far column determine the total Dirichlet and outward Neumann traces \(f,p\) on the enclosure wall. Set \(\lambda=\lambda_3^D(\Omega)\), \(\lambda_+\) its next strictly larger eigenvalue, \(b=\#\{\lambda_j^D(\Omega)<\lambda\}\) and \(r=3-b\). Let \(P\) be the real eigenspace at \(\lambda\), with volume \(L^2\) norm, and use \(p_g=\partial_\nu g\) for \(g\in P\). These normal traces span the range of the pole residue of the *interior* Dirichlet-to-Neumann map at \(\lambda\). Only the scattered trace at the physical frequency \(k\) is measured.

## 1. All the moment tests must share the same small singular directions

Suppose two distinct candidates give the measured data, \(\lambda\le k^2<\lambda_+\). Write \(\eta=(k^2-\lambda)/(\lambda_+-k^2)\). For the unbounded joint exterior \(G\) set \(Q=G\cap\Omega\), \(L=\|U\|_{L^2(Q)}\), \(E=\|\nabla U\|^2_{L^2(Q)}\). There exists one real \(r\)-dimensional subspace \(V\subset P\) such that, for **every** unit \(g\in V\) and smooth complex weight \(a\) on the enclosure,
\[
 \left|\int_{\partial\Omega} f a\,p_g\,dS\right|
 \le \sqrt{\eta}\left[
  (\sqrt{\lambda_+}\|a\|_\infty+\|\nabla a\|_\infty)\sqrt E+
                    \|(\Delta+\lambda)a\|_\infty L\right].                 \tag{1}
\]
The weight is a calculation from the enclosure and the measured column. It does not change the illuminating wave.

Indeed an omitted bounded nonzero chamber in \(\Omega\setminus Q\) supplies a three-dimensional real Dirichlet subspace with Rayleigh quotients at most \(k^2\). Intersect with the orthogonal complement of the lower enclosure spectrum and project into \(P\). The projection is injective on this intersection since every higher mode costs at least \(\lambda_+\). For each unit vector \(g\) in an \(r\)-dimensional projected space, a preimage \(g+h\) in the chamber space has \(\|h\|^2\le\eta,\ \|\nabla h\|^2\le\lambda_+\eta\) by spectral orthogonality. Both \(g+h\) and its gradient vanish on \(Q\). The zero-extended joint-exterior field belongs to \(H^1(\Omega)\), by the soft trace and truncation. The divergence identity for \(U(a\nabla g-g\nabla a)\) on the whole enclosure gives (1). In particular the *same* unknown \(V\) works for any number of chosen weights. [Rough-trace and projection details](soft-ball-threshold-explicit.md)

For an entirely data-based right side, a volume bound \(m_*\ge |Q|\) is available from the enclosure eigenfunctions alone. Let \(g_1,\ldots,g_r\) be any orthonormal basis of a possible \(r\)-plane, and \(H_V=\sum|\nabla g_i|^2\). For example one may use
\[
 m_*=\sup_{V\in{\rm Gr}(r,P)}\inf_{t>0}
 \left[\int_\Omega(1-H_V/t)_+ +r\lambda_+\eta/t\right].
\]
Whenever \(\lambda_{\rm FK}(m_*)>k^2\), with \(\lambda_{\rm FK}(m)\) the first Dirichlet eigenvalue of an \(n\)-ball of volume \(m\), the positive-truncation bound and exact physical flux identity give
\[
 L\le {\|f\|_\infty\sqrt{m_*}\over1-k^2/\lambda_{\rm FK}(m_*)},
 \qquad E=k^2 L^2+\Re\int_{\partial\Omega}\bar f\,p .
\]
The volume bound tends to zero as \(\eta\to0\): the unit eigensphere and the Grassmannian are compact, and a nonconstant positive-frequency eigenfunction cannot have zero gradient on a set of positive interior measure by analyticity. Compactness makes the measure of the small sublevels uniformly small. Thus the volume formula eventually gives a usable denominator in all enclosures.

**Auxiliary plane-wave probes.** Put \(a(x)=e^{-i\sqrt\lambda\, \xi\cdot x}\) for \(\xi\in S^{n-1}\), giving the bound \((\sqrt{\lambda_+}+\sqrt\lambda)\sqrt{\eta E}\). Measured integration gives the real singular values of the operator
\[
 J_f(g)(\xi)=\int_{\partial\Omega}e^{-i\sqrt\lambda\,\xi\cdot x} f(x)p_g(x)\,dS .
\]
At least its \(r\) smallest singular values must be below the displayed bound when the angular \(L^2\) norm uses probability measure. Compute its real Gram matrix in any orthonormal real basis of \(P\), taking the real part of the complex angular inner products. Equivalently stack any finitely many such probes with normalized weights to compute a lower bound. The vanishing kernel has exact physical meaning: \(J_f(g)=0\) iff \(fp_g\) belongs to the complexified span of the \(p_h\), \(h\in P\). Indeed \(J_f\) is, up to a nonzero constant, the far field of a single layer at \(\sqrt\lambda\) with density \(fp_g\). Rellich kills the layer in the connected exterior; continuity makes it a zero-trace interior eigenfunction, and its normal jump is the density. The converse is Green's representation for an interior eigenfunction extended by zero. [Single-layer far field and traces](https://library.slmath.org/books/Book47/files/colton.pdf)

In particular all auxiliary plane-wave moments miss constant \(f\). If \(\lambda\) is simple, they miss no other continuous \(f\). Indeed \(fp_g=c p_g\) and a nonzero eigenfunction cannot have vanishing normal trace on any open wall patch by Cauchy uniqueness. If \(J_f=0\) on the full eigenspace of any multiplicity, multiplication by \(f\) maps its complex normal-trace space into itself. Take an eigenvector of that finite-dimensional complex operator; its normal trace is nonzero on a dense wall subset, so \(f\) equals the corresponding constant throughout. These statements hold also if the enclosing wall has multiple components but the interior is connected.

**Harmonic weights adapted to the measured trace.** There is a test measuring *all* directions, including constant traces, using just \(\dim P\) scalar harmonic solves at zero frequency. For an orthonormal real basis \(\phi_i\) of \(P\), let \(a_i\) be the ordinary harmonic extension of \(\bar f p_{\phi_i}\). In the chosen smooth strict enclosure these have bounded first derivatives. Write \(C_0,C_1\) for uniform bounds on \(\|a_g\|_\infty,\|\nabla a_g\|_\infty\) over unit real combinations \(a_g\). One can bound these by the pointwise Euclidean/Frobenius norms of the computed list. Form the real symmetric measured matrix
\[
 W(f)_{ij}=\int_{\partial\Omega}|f|^2p_{\phi_i}p_{\phi_j}.
\]
Its \(r\)-th smallest eigenvalue must satisfy
\[
 \lambda_r(W(f))\le\sqrt\eta[
 (C_1+\sqrt{\lambda_+}C_0)\sqrt E+\lambda C_0L].                     \tag{2}
\]
Apply (1) with \(a=a_g\) to each unit \(g\in V\), then use min–max. \(W(f)\) is positive definite if \(f\) is nonzero at even one wall point, by continuity and Cauchy uniqueness. The phase and norms in (2) involve only calculated harmonic solves and actual data. This is a near-threshold quantitative condition; rapid variation of \(f\) can make its gradient constant expensive.

## 2. A nonspherical enclosure with an explicit opposite-face measurement

Take the planar rectangle \(\Omega=(0,\pi)\times(0,H)\), \(H=\pi/\sqrt{10}\). Its Dirichlet spectrum is \(a^2+10b^2\) for positive integers \(a,b\); \(\lambda_3=19\) is simple and \(\lambda_4=26\). Although the enclosure has corners, rectangular separation supplies smooth eigenfunctions on its closure and the Lipschitz divergence theorem gives (1). Denote by \(F_R,F_L\) the averages of the total trace on its right and left face weighted with \(2\sin^2(\sqrt{10}y)/H\) (unit total weight). If the enclosure is certified, then
\[
 k^2\le19.0001,\quad
 \|f\|_\infty\le2,\quad
 \Re\int_{\partial\Omega}\bar f p\le10,\quad
 |F_R-F_L|\ge0.32
\]
guarantee uniqueness against every admissible soft rival. The last three are exact measured inequalities. One can certify the enclosure itself from a nonzero continuation region connected to infinity that contains the rectangle exterior, or supply it independently. No analytic rectangular-wall reflections of a true obstacle are involved.

Frequencies \(k^2<19\) follow from the ordinary discrepancy count. For \(19\le k^2\le19.0001\) use \(g=2\sin(3x)\sin(\sqrt{10}y)/\sqrt{|\Omega|}\) and \(\eta<0.00001429\). Put \(s=1/8\). The part of the rectangle where either sine factor has modulus below \(s\) occupies at most a fraction \(4\arcsin(s)/\pi\). Elsewhere \(g^2\ge4s^4/|\Omega|\), hence \(\int_Qg^2\le\eta\) gives
\[
 |Q|\le|\Omega|\left({4\arcsin(s)\over\pi}+{\eta\over4s^4}\right)<0.55.
\]
The two-dimensional Faber–Krahn value at \(0.55\) is \(\pi j_{0,1}^2/0.55>33\). Thus \(L<3.51,\ E<245\) by the inequalities above. Now \(a=\cos(3x)\sin(\sqrt{10}y)\) is an exact interior solution at eigenvalue \(19\), with \(\|a\|_\infty\le1,\ \|\nabla a\|_\infty\le\sqrt{10}\). Its pairing vanishes on the horizontal sides and equals \(3H(F_R-F_L)/\sqrt{|\Omega|}\) on the wall integral. The absolute value is at least \(0.53\) by the measured condition; (1) bounds it by \(\sqrt{0.00001429}(\sqrt{26}+\sqrt{10})\sqrt{245}<0.50\), a contradiction.

The tests are consistent with physical columns. For incidence along the long axis, the empty-background field \(e^{ikx}\) has boundary supremum one, real energy flux zero, and \(|F_R-F_L|=|e^{ik\pi}-1|>1\) near this frequency. A sufficiently small smooth sound-soft disk strictly in the rectangle produces a column and exterior Cauchy traces tending to those of the empty background: its partial waves are \(-i^{|m|}J_{|m|}(ka)/H_{|m|}^{(1)}(ka)\) for radius \(a\), with the logarithmic monopole and higher factorially suppressed modes tending to zero uniformly with derivatives away from the center. The near field is uniformly small outside a fixed compact subdisk in the rectangle, certifying containment by the outer first-contact test. Stability of the exterior Dirichlet problem and of its wall-free Cauchy traces under a small smooth deformation preserves the three strict tests and this enclosure. In particular noncircular ellipses furnish nonempty, nonspherical physical examples. These small examples also have more restrictive radius-based uniqueness tests; they establish nonvacuity of the rectangular observable.

**What worked.** The rank deficiency must be shared by all chosen probe weights. Exact plane-wave weights reveal the interior eigenvalue residue, and adapted harmonic weights remove the otherwise undetectable constant-trace direction. Explicit separation of variables reduces the rectangular implementation to two measured face averages. **Limit.** These quantitative spectral concentration estimates require \(k^2<\lambda_+\) and usable upper bounds on physical exterior energy. The distinct all-frequency signed index argument uses the physical interior DtN rather than this eigenspace projection. [Measured index argument](collective-exterior-probe-index.md)
