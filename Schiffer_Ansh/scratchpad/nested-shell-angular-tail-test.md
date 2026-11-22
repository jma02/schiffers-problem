# Finite angular tests for a prescribed or unknown incidence at a shell resonance

Let \(K\Subset D\) be smooth bounded sound-soft obstacles in \(\mathbb R^n\), \(n\ge2\), with connected exteriors and connected shell \(A=D\setminus\bar K\). Fix \(k>0\). All quantities below come from the two proposed walls and the Dirichlet eigenspace \(E\) of \(-\Delta_A\) at \(k^2\). The tests exclude a common physical far-field column for that pair. They apply to nonseparable walls and require no independent illumination data. They can be used even when the interior of either solid is resonant. Their use as a shape reconstruction would require access to the candidate geometry.

## Experiment 1. Separate the two angular atoms from the regular response

Give \(E\) its real \(L^2(A)\) norm, let \(e_j\) be an orthonormal basis, and write \(\Gamma=\partial D\) with outer normal \(\nu\). Set
\[
 P_e(x)=\int_\Gamma\Phi_k(x-y)\partial_\nu e(y)\,dS_y,\quad x\in D,\qquad
 C_E=\int_\Gamma\Big(\sum_j|\partial_\nu e_j|^2\Big)^{1/2}\,dS .
\]
The outgoing fundamental solution satisfies \(-(\Delta+k^2)\Phi_k=\delta\). For complex \(e\), \(\|\partial_\nu e\|_{L^1(\Gamma)}\le C_E\|e\|_{L^2(A)}\). If the two obstacles agree for the incident \(I_d=e^{ikd\cdot x}\), their common total field restricted to the shell is some \(U\in E_{\mathbb C}\), and \(P_U=I_d\) throughout \(D\). Conversely this layer identity suffices by the single-layer jump and uniqueness for the exterior radiation problem. In particular \(P:E_{\mathbb C}\longrightarrow L^2(B)\) is injective on every open ball \(B\Subset D\). Indeed \(P_e=0\) on \(B\) gives zero throughout \(D\); the field \(-P_e\) in the outer exterior joins to \(e\) in \(A\) with zero incoming wave, so exterior uniqueness forces \(e=0\). For \(E\ne0\),
\[
 T=\frac{|B|^{1/2}}{\sigma_{\min}(P:E_{\mathbb C}\to L^2(B))}
 \quad\hbox{satisfies}\quad \|U\|_{L^2(A)}\le T .
\]
The singular value is available from the positive definite Hermitian Gram matrix of the \(P_{e_j}\) on \(B\). [Full shell response and layer jumps](shell-response.md)

Conjugating the layer kernel rather than the radiation condition gives
\[
 P_{\bar U}=\overline{I_d}+2i\int_\Gamma\operatorname{Im}\Phi_k(x-y)
                       \,\overline{\partial_\nu U}(y)\,dS_y,\qquad
 \operatorname{Im}\Phi_k(x)=c_{n,k}\int_{S^{n-1}}e^{ik\omega\cdot x}\,d\omega,\quad
 c_{n,k}=\frac{k^{n-2}}{4(2\pi)^{n-1}}.
\]
The real span \(L=\{aU+\bar a\bar U:a\in\mathbb C\}\subset E\) is two-dimensional. A dependence would give a zero analytic field \(P_e\) whose entire incoming angular measure has nonzero atoms at \(d\) and \(-d\) plus an absolutely continuous density, violating uniqueness of the Fourier transform. For \(e=aU+\bar a\bar U\), the normalized angular coefficients at any center \(z\in D\) therefore consist of the two atoms with weights \(a_z=ae^{ikd\cdot z},\,\bar a_z\), and a smooth correction from the measured outgoing wave.

Here is an explicit normalization. Write \(s_n=|S^{n-1}|\), \(\nu_0=(n-2)/2\), let \(Y_{\ell q}\) be a real orthonormal basis of degree-\(\ell\) harmonics, let \(N_\ell\) be its dimension, and set \(Z_\ell(d)=(Y_{\ell q}(d))_q\). On a small sphere about \(z\), define the coefficient vector \(c_\ell(e;z)\) by dividing the degree-\(\ell\) coefficient vector of \(P_e(z+r\omega)\) by
\[
          (2\pi)^{n/2}i^\ell (kr)^{-\nu_0}J_{\ell+\nu_0}(kr).
\]
Use any sufficiently small positive \(r\) avoiding radial zeros. Separation of regular Helmholtz fields makes this independent of \(r\). This definition applies to every \(e\in E\), including germs with no entire extension. The spherical plane-wave expansion makes \(c_\ell\) the angular measure's harmonic coefficient vector whenever the response is a Herglotz wave of finite measure. The addition theorem gives \(\|Z_\ell(d)\|^2=N_\ell/s_n\).

Write \(\widehat c_\ell=\sqrt{s_n/N_\ell}\,c_\ell\) and \(\widehat Z_\ell=\sqrt{s_n/N_\ell}\,Z_\ell\), so \(\|\widehat Z_\ell\|=1\). If \(R_z=\max_{\Gamma}|y-z|\), define the completely explicit bound
\[
 H_\ell(R)=\frac{(2\pi)^{n/2}(kR)^\ell}
                 {2^{\ell+\nu_0}\Gamma(\ell+\nu_0+1)} .
\]
For \(e=aU+\bar a\bar U\),
\[
 \left\|\widehat c_\ell(e;z)
    -\big[a_z+(-1)^\ell\bar a_z\big]\widehat Z_\ell(d)\right\|
 \le 2 |a|\,c_{n,k}\,C_E\,\|U\|\, H_\ell(R_z).                    \tag{1}
\]
Indeed the coefficient of one phase \(e^{-ik\omega\cdot(y-z)}\) in the correction density has normalized norm \((2\pi)^{n/2}(k|y-z|)^{-\nu_0}|J_{\ell+\nu_0}(k|y-z|)|\). Poisson's integral gives \(|J_\alpha(t)|\le(t/2)^\alpha/\Gamma(\alpha+1)\) for real \(t\ge0,\alpha>-1/2\). Integrating over the compact wall gives (1); at \(t=0\) use continuity. This factorial estimate uses only real arguments. [Bessel integral representations](https://dlmf.nist.gov/10.9)

## Experiment 2. Exclude a single travelling plane at finite angular orders

Take an even degree \(p\) and an odd degree \(q\). They may be adjacent. Define the real nonnegative matrix \(G_\ell(z)\) by its quadratic form on \(E\),
\[
        e^\top G_\ell(z)e=\|\widehat c_\ell(e;z)\|^2 .
\]
On \(L\) the combined Euclidean norm of the two atomic vectors at \(p,q\) equals \(2|a|\). Since \(\|e\|\le2|a|\|U\|\), (1) gives on this two-dimensional real subspace
\[
 \left(e^\top [G_p(z)+G_q(z)]e\right)^{1/2}\ge
 \|e\|\left[T^{-1}-
 c_{n,k}C_E\sqrt{H_p(R_z)^2+H_q(R_z)^2}\right]                 \tag{2}
\]
whenever the bracket is positive. Thus **a second-largest eigenvalue of \(G_p+G_q\) strictly below the squared positive bracket excludes every incidence**. Dimension below two already excludes a collision. This is a finite criterion for any shell multiplicity. At multiplicity two a single unit \(e\) with sufficiently small values of these two coefficients suffices. In particular the finite-Herglotz state of the exact doublet of two asymmetric analytic ovals has \(\widehat c_\ell=0\) for every degree beyond its finite band when centered at the wave's original origin. The bracket becomes positive at some finite pair of degrees, since \(T<\infty\). The same argument applies to any unit \(e\) at a double resonance with \(\liminf_{\ell\to\infty}(\|\widehat c_{2\ell}\|+\|\widehat c_{2\ell+1}\|)=0\), even if the response is neither globally entire nor a known returning channel. [Exact asymmetric example](asymmetric-nodal-shell-exact-doublet.md)

For a prescribed \(d\), let \(Q_{\ell,d}\) be the orthogonal projection away from the complex line spanned by \(Z_\ell(d)\). Choose \(\theta\) maximizing \(M=\|\operatorname{Re}(e^{i\theta}U)\|\). Then \(\|U\|\le\sqrt2 M\). For the *same* unit state \(e=\operatorname{Re}(e^{i\theta}U)/M\), at any finite collection of degrees and centers indexed by \(j\),
\[
     \|Q_{\ell_j,d}\widehat c_{\ell_j}(e;z_j)\|
            \le \sqrt{2}\,c_{n,k}C_E H_{\ell_j}(R_{z_j}).          \tag{3}
\]
Given positive weights \(w_j\), the minimum over real unit \(e\in E\) of the sum of the squared left sides times \(w_j\) is a smallest eigenvalue of a real Gram matrix. If it exceeds \(2c_{n,k}^2 C_E^2\sum_jw_j H_{\ell_j}(R_{z_j})^2\), the prescribed plane is excluded. A uniform lower bound over the compact unit sphere of \(d\)'s excludes all planes. The matrices depend polynomially on \(d\) because \(\widehat Z_\ell(d)\) consists of normalized homogeneous harmonics. Inequality (3) omits the positive lower bound \(T^{-1}\) and can be used without computing the smallest singular value in (2).

### An explicit finite choice for the two asymmetric analytic ovals

In the [double-resonance construction](asymmetric-nodal-shell-exact-doublet.md) denote the reference radial zeros of \(J_1\) by \(a,b\). Choose \(B=B_a(0)\), which is compactly contained in the outer solid throughout the perturbation. At the undeformed annulus set
\[
 I_a=a^2J_0(a)^2/2,\quad I_{ab}=b^2J_0(b)^2/2-I_a .
\]
These are \(\int_0^a J_1(r)^2r\,dr\) and \(\int_a^b J_1(r)^2r\,dr\) by the elementary integral of the Bessel square. The responses of the two normalized eigenfunctions \(J_1(r)(\cos\theta,\sin\theta)/\sqrt{\pi I_{ab}}\) are those same entire waves, by Green's formula and their vanishing outer trace. It follows that \(T^2=\pi a^2 I_{ab}/I_a\) and \(C_E=2\pi b|J_0(b)|/\sqrt{\pi I_{ab}}\).

Take \(p=12,q=13\). At these orders the positive bracket in (2) is
\[
 T^{-1}-\tfrac14 C_E (b/2)^{12}\sqrt{1+(b/26)^2}/12!>0.08.
\]
The [exact rational check](check-asymmetric-shell-doublet.py) uses two consecutive Bessel partial sums, \(3.831<a<3.832,\ 7.015<b<7.016,\ |J_0'|\le1\), to obtain \(T<9,\ C_E<10\) and the displayed lower bound. The actual reference bracket is approximately \(0.1448237803\). At every sufficiently small deformation in the exact doublet construction \(T,C_E,R_0\) stay close to their reference values. This follows by smooth dependence of the full isolated spectral cluster after pullback, including its conormal by regular elliptic estimates, and continuity of the interior-layer Gram on the fixed ball. One nonzero eigenstate has an entire response of angular degree at most nine because all four saddle controls are explicit modes of degree at most five. Consequently \(G_{12}(0)+G_{13}(0)\) has a zero eigenvalue. These *same two finite orders*, independent of the small deformation and of the chosen plane, therefore distinguish the two asymmetric strictly convex ovals.

## Experiment 3. Recover a putative direction from translation of the angular tests

At exact shell multiplicity two \(E=L\) if a plane returns. Fix the real orthonormal basis \(e_j=a_jU+\bar a_j\bar U\), where the \(a_j\)'s are independent as real-linear coordinates in \(\mathbb C\). Equation (1) gives separate limits for \(G_{2m}\) and \(G_{2m+1}\), locally uniformly in \(z\). Their errors are bounded by \(C_K H_\ell(\sup_{z\in K}R_z)\) on every compact \(K\Subset D\) at large \(\ell\). The corresponding limiting quadratic forms have matrices
\[
 G^+_{ij}(z)=4\operatorname{Re}(a_i e^{ikd\cdot z})\operatorname{Re}(a_j e^{ikd\cdot z}),\qquad
 G^-_{ij}(z)=4\operatorname{Im}(a_i e^{ikd\cdot z})\operatorname{Im}(a_j e^{ikd\cdot z}).
\]
Each has rank one. Their sum \(4\operatorname{Re}(a_i\bar a_j)\) is constant and positive definite. Their difference has entries
\[
 D_{ij}(z)=4\operatorname{Re}(a_i a_j e^{2ikd\cdot z}),\qquad
       \partial_b\partial_c D_{ij}=-4k^2 d_b d_c\,D_{ij}.
\]
For any nonzero real basis state the diagonal entry is nonzero somewhere in each open subset. At such a point \(-\nabla^2 D_{ii}/(4k^2D_{ii})\) recovers \(dd^\top\). Failure of any of these properties excludes all returning planes for this shell; a different recovered unoriented line excludes the prescribed plane. At higher multiplicity the same assertions apply to the restrictions of the forms to a common two-dimensional real subspace. Two unrestricted shell germs growing at infinity can coexist with this returning plane on a different subspace, so the whole-space statement requires exact multiplicity two.

## Experiment 4. A sparse real-space test without any angular expansion

At double multiplicity take any nonzero real \(e\in E\). Under a returning plane, its germ has the entire continuation
\[
 P_e(x)=2\operatorname{Re}(ae^{ikd\cdot x})+
             2i\bar a\int_\Gamma\operatorname{Im}\Phi_k(x-y)
                        \,\overline{\partial_\nu U}(y)\,dS_y
       \qquad(x\in\mathbb R^n).
\]
The real-space remainder is bounded in modulus by \(2|a|C_ET\,m_C\) on a compact measurement set \(C\), where \(m_C=\sup_{x\in C,y\in\Gamma}|\operatorname{Im}\Phi_k(x-y)|\). It decays uniformly at real infinity, since the imaginary kernel decays as \(|x|^{-(n-1)/2}\) outside a ball. Under the hypothesis the formula must agree with any real analytic continuation of the interior germ to the measurement points. In a test one only needs continuation to those points. Substituting the *exterior value of the original single layer* without continuation of its interior germ would generally give the wrong result.

For known \(d\), take two points \(p,p+\pi d/(2k)\). At least one of their two ideal plane values has modulus at least \(\sqrt2|a|\). For unknown \(d\), take just \(n+1\) points
\[
 C=\{p\}\ \cup\ \{p+\pi v_j/(2k):1\le j\le n\},
\]
where \(v_j\) form any real orthonormal frame. Some \(|v_j\cdot d|\ge n^{-1/2}\). For any two phases separated by \(\delta\in[0,\pi/2]\), one of the absolute cosines is at least \(\sin(\delta/2)\), by their distance modulo \(\pi\) from the nearest cosine zeros. In both tests one obtains the finite lower bound
\[
   \max_{x\in C}|P_e(x)|\ \ge\
   \big(\eta/T-C_E m_C\big)\|e\|,\qquad
   \eta=1/\sqrt2\ \text{for known }d,\qquad
   \eta=\sin\big(\pi/(4\sqrt n)\big)\ \text{for unknown }d,            \tag{4}
\]
when the bracket is positive. Translating this fixed-sized sample far away makes \(m_C\) arbitrarily small. Thus a small continuation at a finite set of faraway points can rule out a return for every direction at exact double resonance. In dimension three \(m_C\le[4\pi\operatorname{dist}(C,\Gamma)]^{-1}\). For a connected compact curve \(C\) one may use \(\eta=\sin(\min\{\pi,k\,\operatorname{width}_d C\}/2)\) instead, or minimize this expression over \(d\) for an unknown direction.

There is also a test on just one real path to infinity. Along \(x(t)=z+(t,t^2,\ldots,t^n)\) in any orthonormal frame, each nonzero \(d\cdot x(t)\) is a nonconstant real polynomial unbounded in magnitude. Continuity and the decaying remainder give
\[
      \liminf_{t\to\infty}|P_e(x(t))|=0,\qquad
      \limsup_{t\to\infty}|P_e(x(t))|=2|a|\ge\|e\|/T.
\]
Failure of either condition, or an unbounded continued response, suffices for exclusion. More generally, if \(P_e\) tends to zero along any continuous proper path, a returning direction must have \(d\cdot x(t)\) tending to a finite limit: eventually \(kd\cdot x(t)+\arg a\) must stay in one shrinking neighborhood of a single cosine zero by continuity. The claim about an affine hyperplane is a necessary condition on the path only in this decaying-response case. For higher multiplicities (4) holds on the hypothetical common collision plane; finding a real subspace of codimension at most one where (4) fails for every nonzero state also excludes the pair.

**What worked.** A compact wall's outgoing conormal can only produce a factorial angular tail. After separating that correction, the two antipodal atomic signatures yield both a positive finite-order lower bound and a direction-dependent finite-order upper bound for a returning physical wave. Translating the center tests the phase of the atoms even when only quadratic coefficient energies are retained. The real-space version needs only a few separate continuation points for an exact doublet.

**What remains.** Neither finite test has been proved to succeed for every smooth shell. A candidate which passes the tests still needs its complete analytic response checked. The asymmetric examples exclude that particular pair at all single directions; these tests do not eliminate every possible buried rival for either wall.
