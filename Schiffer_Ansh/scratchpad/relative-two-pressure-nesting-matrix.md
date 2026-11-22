# The two real pressure quadratures give a matrix test for nesting from one wave

Fix one positive frequency \(k\) and plane incidence \(d\) in 3D. For a proposed outer model \(D\) and a measured putative inner solid \(K\), let \(\Delta=F_D-F_K\) and \(\delta=\sigma_D-\sigma_K=u+iv\), the physical pressure measures, with \(u,v\) real. Use ordinary surface area on \(S^2\). All ingredients below are computed using the two native columns under the same incoming plane (the reference column is a forward calculation). Put
\[
 H=-4\pi\Delta(d)+2ik\int\Delta\overline{F_D},\qquad
 T=-4\pi\Delta(-d)-ik\int\Delta(\omega)\Delta(-\omega)\,d\omega,
\]
\[
 M=\tfrac12\begin{pmatrix}\Re H+\Re T&\Im T\\ \Im T&\Re H-\Re T\end{pmatrix}.
\]
For nested solids this is **exactly** the matrix with entries \(\int u A u,\int u A v,\int v A v\), where \(A(x,y)=\cos(k|x-y|)/(4\pi |x-y|)\). Thus whenever \(A\) is positive on the known support, **the single-column nesting test is \(\Re H\ge |T|\)**. In the small-capacity regime of the [pressure estimate](calibrated-capacity-pressure-difference.md) the stronger matrix inequality \(M\succeq(3e^{-ka}-2)M_N\) holds, where \(M_N\) is the Newton matrix of the same real pressures and \(a=\operatorname{cap}(D)/(4\pi)\). This separately controls the pressure difference of *every* real quadrature; at fixed \(d\) none of these angles requires another physical experiment.

## Derivation

Let \(S=A+iB\) be the outgoing Helmholtz kernel, with \(B\) the real sine kernel. For \(K\subset D\) the trace of \(S\delta\) vanishes on \(\partial K\) and equals \(U_K\) on \(\partial D\). The conjugated pairing is \(H=\int\bar\delta S\delta\), proved in the pressure note. The *bilinear* pairing is particularly simple. Symmetry of the kernel and \(S\sigma_D=I\) throughout \(D\) give
\[
 \int\delta S\delta=\int\sigma_D S\delta=\int\delta S\sigma_D=\int I\delta=-4\pi\Delta(-d).
\]
The radiation kernel satisfies \(B(x,y)=k(16\pi^2)^{-1}\int_{S^2}e^{ik\omega\cdot(x-y)}d\omega\), while \(\widehat\delta(k\omega)=-4\pi\Delta(\omega)\). Consequently \(\int\delta B\delta=k\int\Delta(\omega)\Delta(-\omega)d\omega\). Subtract \(i\) times this from the bilinear identity to obtain \(T=\int\delta A\delta\). Finally, \(\Re H=\int uAu+\int vAv\), while \(T=\int uAu-\int vAv+2i\int uAv\). These identities also hold for shared boundary by the interior trace formula.

The real matrix \(M_B\) for the sine kernel is known even without the nesting hypothesis. For example the Fourier transform of \(u\) restricted to \(|\xi|=k\) is \(-2\pi(\Delta(\omega)+\overline{\Delta(-\omega)})\) and that of \(v\) is \(-2\pi(\Delta(\omega)-\overline{\Delta(-\omega)})/i\). In particular \(M_B\succeq0\) is their measured radiated Gram matrix times \(k/(16\pi^2)\). If a real rotation \(A+tB\) is positive on the known outer support, the stronger-frequency necessary test is \(M+t M_B\succeq0\). An arbitrary signed lower form with negative index \(\kappa\) similarly implies \(n_-(M+tM_B)\le\kappa\) by restriction to the at-most-two-dimensional real pressure span.

## Physical comparison where the trace test passes and the matrix test fails

Fix any smooth reference with \(ka<\log(3/2)\). Its complex wall pressure \(q\) cannot lie globally on a real line through zero: otherwise a single real quadrature of the native solution would have vanishing Dirichlet and normal trace, hence would vanish in the entire exterior, which contradicts the traveling-wave asymptotics. Find two wall points where \((\Re q,\Im q)\) point in linearly independent directions, and take disjoint tiny positive smooth bumps there. Construct a signed normal speed \(h\) from the difference of the two bumps, normalizing the positive contribution to dominate the trace. For sufficiently small supports the real matrix
\[
 M'=\int_{\partial D}h\begin{pmatrix}(\Re q)^2&\Re q\Im q\\\Re q\Im q&(\Im q)^2\end{pmatrix}
\]
has strictly positive trace and strictly negative determinant. Indeed point-mass limits give two nonparallel rank-one matrices with coefficients of opposite signs; both strict properties persist for smooth bumps. Compare \(D\) to its actual normal perturbation \(K_t=D-th\nu\). By the flux Hadamard formula, \(\Re H'=\int h|q|^2\); by reciprocal backscatter shape differentiation, \(T'=\int hq^2\) (the quadratic angular term has zero derivative at \(t=0\)). Thus \(M(t)=tM'+o(t)\). At all sufficiently small positive \(t\) the scalar trace test passes, but the measured matrix has a negative eigenvalue and correctly rules out the proposed containment. These smooth obstacles cross precisely because the normal speed changes sign. The reference may have \(C^\infty\) wall; analytic perturbations follow by approximating the speed on an analytic reference without changing either strict inequality.

A concrete finite-frequency check uses a radius-.05 sphere at \(k=1\) and the same sphere shifted by \(sd\), \(s>0\). Now \(F_K=e^{is(1-\omega\cdot d)}F_D\). At zero shift the trace slope is \(2\int(1-\omega\cdot d)|F_D|^2\); the splitting of the two eigenvalue slopes is \(8\pi|F_D(-d)|\). Interval partial waves, including a positive-Hankel-polynomial tail bound, gave trace slope \(0.0626752521352\), but smaller eigenvalue slope \(-0.5951530909188\). The larger slope was \(0.6578283430540\). All three intervals have radius below \(10^{-12}\). Thus for every sufficiently small positive shift of this *actual sphere*, the trace accepts and the matrix rejects proposed containment. [Reproducible check](relative-pressure-translated-sphere.py)

**What worked.** Combining the forward optical scalar with exact backscatter recovers the whole two-quadrature energy matrix. The correction to the unconjugated backscatter uses the antipodal pair of the already measured outgoing angles and retains its complex phase. The local example gives a concrete separation between the trace and matrix tests.

**Where it stops.** Without positivity or an index bound for a known outer support, a measured negative direction may be allowed for a genuinely nested pair. Passing the matrix test alone does not imply that one obstacle contains the other.
