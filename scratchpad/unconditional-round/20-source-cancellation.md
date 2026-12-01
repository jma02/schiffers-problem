# Subtracting the wall sources for a single traveling plane

Fix \(k>0\), \(d\in S^{n-1}\), and \(I(x)=e^{ikd\cdot x}\). Let \(R^+,R^-\) be the outgoing and incoming free resolvents of \(L=-\Delta-k^2\). For a sound-soft obstacle \(D_j\), extend its total field by zero through the solid and call the extension \(T_j\). Its wall source \(q_j=LT_j\) has the sign determined by this definition. Then \(T_j=I+R^+q_j\) everywhere. This follows from the distributional equation and outgoing uniqueness for \(T_j-I\).

## The entire field supplied by the data

If two columns agree, \(V=T_1-T_2\) is compactly supported by Rellich's lemma. Consequently

\[
 R^+(q_1-q_2)=R^-(q_1-q_2)=V .
\]

Indeed \(LV=q_1-q_2\), and a compact field satisfies both radiation conditions. The same entire wave \(B=(R^+-R^-)q_j\) is therefore available from either wall. With probability surface measure \(d\sigma\) it has the form

\[
 B(x)=\int e^{ik\omega\cdot x} b(\omega)\,d\sigma(\omega),
 \qquad b(\omega)=c_{n,k}\widehat q_j(k\omega)
\]

for a fixed nonzero constant. This follows from the Fourier multiplier jump \(2\pi i\delta(|\xi|^2-k^2)\). The smooth angular density \(b\) is a known multiple of the measured far column. At every point of each solid, including its boundary, the exact identity is

\[
                    I+B=-R^-q_j.                                      \tag{1}
\]

It also holds on an exposed rival patch where \(T_j\) vanishes by continuation. Thus the reduction to an entire atom plus a smooth angular density leaves an incoming potential on the right. The entire-wave zero-set theorem shows that this incoming potential has a nonzero trace somewhere on **every** open patch of the native wall. Both the cancellation of the source difference and (1) hold for nested and crossing pairs. [Traveling-atom theorem](../traveling-atom-range.md)

## Arbitrarily accurate cancellation using one physical column

For every nonempty native soft obstacle, constant-coefficient derivatives of its own \(B\) approximate \(I\) on every bounded set. Put \(p=n-1\) and define

\[
 K_N(\omega)=c_N\big((1+\omega\cdot d)/2\big)^N,
 \quad \int K_N\,d\sigma=1,\qquad
 g_N(\omega)=K_N(\omega)b(\omega)/b(d).
\]

The physical optical theorem gives \(b(d)\ne0\). In the unitary normalization \(I+F\), twice the real part of \((F\delta_d)(d)\) is \(-\|F\delta_d\|_2^2<0\). An identically vanishing soft column would make the incident plane vanish on the native wall. [Kernel-diagonal optical identity](03-incoming.md)

Writing \(H_g(x)=\int e^{ik\omega\cdot x}g(\omega)\,d\sigma(\omega)\), the following estimates hold at fixed \(R,m\):

\[
 H_{g_N}=\frac{c_N}{b(d)}
     \left(\frac{1+d\cdot\nabla/(ik)}2\right)^N B,\qquad
 \|I-H_{g_N}\|_{C^m(B_R)}=O_{R,m}(N^{-1}),
 \quad \|g_N\|_1=1+O(N^{-1}),
 \quad \|g_N\|_2\asymp N^{p/4}.                              \tag{2}
\]

In fact \(s=(1-\omega\cdot d)/2\) under \(d\sigma\) has beta density proportional to \(s^{p/2-1}(1-s)^{p/2-1}\). Reweighting by \(K_N\) gives mean \(s=(p/2)/(N+p)\) and \(c_N\asymp N^{p/2}\). The tangential first moment vanishes by the orthogonal symmetries fixing \(d\). Taylor expansion of the smooth integrand near \(d\), uniformly through \(m\) spatial derivatives, gives (2). Apply the same expansion to \(|b|\) near \(d\) for the \(L^1\) estimate. The squared kernel has integral \(c_N^2/c_{2N}\asymp N^{p/2}\), and its normalized mass concentrates at \(d\), proving the \(L^2\) estimate.

There is a matching lower bound under the displayed \(L^1\) budget. Let \(\Gamma\) be a connected compact smooth wall, or a compact connected smooth patch of positive area whose affine span is \(\mathbb R^n\). Give it normalized area \(d\tau\) and set

\[
 h(\omega)=\int_\Gamma e^{ik(\omega-d)\cdot x}\,d\tau(x).
\]

Then \(1-|h(\omega)|\ge c_\Gamma|\omega-d|^2\). Equality \(|h|=1\) forces the phases to agree on the connected wall. Continuity makes \((\omega-d)\cdot x\) constant there and the affine span gives \(\omega=d\). Near \(d\), expand \(|h|^2\) using two independent area points. Its quadratic deficit is \(k^2(\omega-d)^T\operatorname{Cov}_\tau(x)(\omega-d)\), with positive definite covariance. Compactness gives the bound on the remaining directions. A connected closed hypersurface enclosing a nonempty bounded solid has the required affine span.

If \(\|I-H_g\|_{L^1(\Gamma,d\tau)}\le\epsilon\) and \(\|g\|_1\le1+\eta\), with \(\eta\ge0\), multiply the trace by \(\bar I\) and integrate. This gives \(\Re\int hg\,d\sigma\ge1-\epsilon\), hence

\[
 \int |\omega-d|^2 |g(\omega)|\,d\sigma\le C_\Gamma(\epsilon+\eta).
\]

For small \(\epsilon+\eta>0\), a cap of radius \(A\sqrt{\epsilon+\eta}\) contains \(|g|\,d\sigma\)-mass at least \(1/2\), by the last estimate and \(\|g\|_1\ge1-\epsilon\), with \(A\) sufficiently large. Cauchy–Schwarz there gives \(\|g\|_2\ge c(\epsilon+\eta)^{-p/4}\). Thus (2) attains the exponent with the actual measured column. Without a variation budget a bounded \(L^2\) sequence still cannot drive the trace error to zero on even one open wall patch. A weakly convergent subsequence would give pointwise convergence of the entire waves there. The limit would give an exact correction in \(L^2\subset L^1\), excluded by the traveling-atom theorem. An \(L^2\) bound for corrections deduced from the chamber would therefore suffice for a contradiction. Source subtraction alone permits (2) for every physical measurement.

## The first radial derivative of a chamber source

Let \(C\) be a bounded connected Lipschitz discrepancy chamber and \(v\in H^1_0(C)\) a Dirichlet mode at \(k^2\). Extend it by zero, writing \(\tilde v\) for the extension, and put \(\mu_v=L\tilde v\). On a smooth chamber this is the conormal wall charge \(\partial_\nu v\,dS\). Fourier transformation gives

\[
 \widehat\mu_v(\rho\omega)=(\rho^2-k^2)\widehat{\tilde v}(\rho\omega),
 \qquad \partial_\rho\widehat\mu_v(k\omega)=2k\widehat{\tilde v}(k\omega).        \tag{3}
\]

This differentiates the transform of a **fixed** source. A derivative in the physical experiment would also differentiate the wall charge. [Physical frequency derivative](../frequency-crossing.md)

If (3) vanishes in every direction, \(w=R^+\tilde v\) vanishes on the unbounded component of \(\mathbb R^n\setminus\bar C\) by Rellich. Its exterior-facing boundary trace is zero. Green's identity with any \(k^2\) Dirichlet mode \(z\) on \(C\) now gives

\[
 \langle \partial_\nu\bar z,\, w|_{\partial C}\rangle
       =\int_C v\bar z.                                                 \tag{4}
\]

The pairing is bilinear, and on a smooth shell only the inner wall contributes. Indeed \(Lw=v\) on \(C\), \(Lz=0\), and \(z\) has zero trace. Formula (4) holds in the weak conormal pairing for a Lipschitz chamber. If the complement of \(\bar C\) is connected, taking \(z=v\) proves that (3) detects every nonzero mode. Otherwise the traces on the walls facing bounded complementary components recover the whole \(L^2(C)\) Gram matrix on the subspace invisible to (3). These conclusions apply to each localized chamber charge. Summing charges across several rooms can change the derivative.

## Two genuine walls with zero derivative in every direction

At every \(k>0\) and in every \(n\ge2\), two strictly nested concentric balls support at least two independent real modes invisible to (3). Any chosen spherical harmonic degree \(m\ge1\) can occur. Write

\[
 j(r)=r^{-(n-2)/2}J_{m+(n-2)/2}(kr)
\]

for the regular radial solution. Let \(f_a\) solve that radial equation with \(f_a(a)=0,\ f_a'(a)=1\), and let \(b(a)>a\) be its first subsequent zero. Every nontrivial real radial solution oscillates at infinity, and its positive zeros are simple by ODE uniqueness. The first subsequent zero varies continuously by the implicit function theorem, continuous dependence between zeros and \(f_a'(a)=1\). [Bessel asymptotics](https://dlmf.nist.gov/10.17) · [Positive Bessel zeros](https://dlmf.nist.gov/10.21)

Consider \(M(a)=\int_a^{b(a)} f_a(r)j(r)r^{n-1}dr\). At each positive zero \(a_i\) of \(j\), \(f_{a_i}=j/j'(a_i)\), so \(M(a_i)\) has the sign of \(j'(a_i)\). Consecutive such signs are opposite. Hence some \(a\in(a_i,a_{i+1})\) has \(M(a)=0\). On \(a<r<b(a)\) take \(v=f_a(r)Y_m(\hat x)\) with any harmonic of degree \(m\). Angular integration of a plane wave against this harmonic gives a multiple of \(j(r)Y_m(\omega)\), by the spherical harmonic expansion of the plane wave. Consequently \(\widehat{\tilde v}(k\omega)=0\) in all directions.

The continued radial field on \(r>a\) supplies native fields for both balls because it already vanishes on the second sphere. Express \(f_a=A j+B y\) in real regular and singular Bessel modes. Here \(B\ne0\) because \(j(a)\ne0\). Its decomposition \(f_a=(A+iB)j-iB(j+i y)\) gives a smooth nonzero incident Herglotz density and a nonzero outgoing pattern. Choosing \(Y_m=Y_1+iY_2\) for two independent real harmonics of degree \(m\) gives independent physical quadratures with all the stated cancellations. Every single traveling plane distinguishes these balls since matching would confine its native total on the shell to finitely many angular orders, while its incident density has all degrees. For a homogeneous angular order whose total vanished in the shell, unique continuation in the radial equation would give zero total outside as well, which is incompatible with a nonzero incoming coefficient.

In three dimensions an elementary degree-zero check uses \(ka=\pi/2,\ kb=3\pi/2\) and \(f(r)=\cos(kr)/r\). The shell Fourier moment at \(k\) is proportional to \(\int_a^b\cos(kr)\sin(kr)dr=0\). The source transform is a nonzero constant times \([\sin(\rho a)+\sin(\rho b)]/\rho\), as the wall charges have strengths proportional to \(a,b\) with the same sign. Its second derivative at \(k\) is nonzero since \(a\ne b\).

For a crossing with a chamber of connected complement, (3) gives a definite off-sphere quantity which must differ from zero. For nesting, (4) locates where a zero derivative leaves the chamber mass. The measured single column supplies only the on-sphere charge transform. Deducing bounded-energy entire wall corrections from that measurement and the local wall conditions, or recovering the derivative and necessary inner traces, remains open.
