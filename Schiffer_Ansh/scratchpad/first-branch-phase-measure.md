# A phase-marked positive source on every proposed first chamber

Fix one traveling-wave soft column and a first regular crossing in the continuum chamber search. The conditional continuation determines a bounded connected open chamber \(A\), its single-valued complex Helmholtz field \(U\ne0\) there, and the measured analytic germ on the initial regular crossing arc \(\Gamma\). If the crossing belongs to a genuine candidate then both real phases of \(U\) are in \(H^1_0(A)\), the total is bounded with bounded gradient, and it tends continuously to zero on the entire boundary. These are necessary for each additional bounded nonzero chamber as well, in any dimension. The following tests use no shape, reach, symmetry or low-index restriction on the proposed unknown obstacle.

## 1. The required spectral doublet is one exact bottom eigenvalue

Write \(\rho=|U|\), \(e^{iP}=U/\rho\), and \(V=|\operatorname{Im}(\bar U\nabla U)|^2/\rho^4=|\nabla P|^2\), with local phase coordinates. These observables are single-valued. In \(A\) one has \((-\Delta+V)\rho=k^2\rho>0\). For real compact smooth \(\psi\) the ground-state identity is

\[
 \int_A[|\nabla\psi|^2+(V-k^2)|\psi|^2]
                 =\int_A\rho^2|\nabla(\psi/\rho)|^2.
\]

Use the Friedrichs closure of the nonnegative-potential Dirichlet form from compact smooth tests. Its domain embeds compactly into \(L^2(A)\), since zero extension gives the usual bounded-domain \(H^1\) compactness, and its spectrum starts at or above \(k^2\).

Equality of its first eigenvalue to \(k^2\) is equivalent to the two real physical fields of this nonzero germ providing Dirichlet eigenfunctions on \(A\). In one direction genuine Dirichlet phases give \(\rho\in H^1_0(A)\) and \(\int V\rho^2\le\int|\nabla U|^2<\infty\). For the physical chamber's continuous-zero trace, amplitude truncations \((\rho-\epsilon)_+\) are compactly supported in \(A\); their form-norm convergence follows by dominated convergence, followed by ordinary smoothing on compact subsets. More generally, Dirichlet phases in \(H^1_0\) suffice without this pointwise assumption: compact cutoff approximants \(0\le f_n\le\rho\) converging to \(\rho\) in \(H^1\) can be taken using positive parts and the lattice minimum with smooth compact approximants; dominated convergence with \(V\rho^2\) gives form convergence. The polar decomposition of the gradient and the two weak eigen-identities give the quotient \(k^2\).

Conversely take a real nonnegative normalized first eigenfunction at equality and approximate it by compact form tests \(\psi_j\). The displayed identity gives \(\rho\nabla(\psi_j/\rho)\to0\) in \(L^2\). On each compact ball the \(H^1\) convergence identifies the limit as \(\nabla(h/\rho)=0\). Connectedness gives \(h=c\rho\) with \(c>0\). Thus \(\rho\in H^1_0(A)\) and \(\rho^2V\) is integrable. The phase gradients give both quadratures in \(H^1(A)\), and their absolute values are bounded by the Dirichlet function \(\rho\). They are in \(H^1_0(A)\) by the lattice ideal property. Their Helmholtz equations and independence inherited by continuation give the doublet.

An equivalent capacity test uses any fixed closed interior seed ball \(S\). Equality holds exactly when \(\inf_\eta\int_A\rho^2|\nabla\eta|^2=0\), where \(\eta\) is compactly supported and equal to one near \(S\). Vanishing of this capacity, applied to \(\psi=\rho\eta\), gives the upper Rayleigh bound since the denominator includes \(\int_S\rho^2\). In reverse rescale the approximating \(\psi_j/\rho\) above to converge to one in \(H^1\) near \(S\), and interpolate to the constant one on a fixed smaller neighborhood of \(S\) with a compact cutoff. The energy remains vanishing. A single vector field \(X\) with \(\operatorname{div}X=f\), where \(f\ge0\) is supported in \(S\) with \(\int f=1\), and with \(\int_A |X|^2/\rho^2<\infty\), certifies positive capacity by Cauchy–Schwarz. Its reciprocal squared weighted norm bounds the capacity below. Conversely positive capacity makes \(\eta\mapsto\int f\eta\) bounded on compact tests in the weighted gradient norm: otherwise normalize its value to one and patch to one on \(S\) using ordinary local Poincaré control there. Riesz representation on the gradient closure then gives a finite-energy \(X\).

**What worked.** An arbitrarily high threshold in the bare Dirichlet spectrum is exactly the *lowest* possible eigenvalue of a measured scalar potential problem. **Limit.** Spectral compatibility of a chamber alone does not provide a globally admissible rival.

## 2. A single positive boundary measure for every nonlinear phase order

Put \(F=\rho V\) on \(A\). For a genuine chamber \(F\) is integrable and

\[
       \int_A F\le k^2\int_A\rho .
\]

Indeed \(\Delta\rho=F-k^2\rho\). For regular \(t>0\) integrate this over the compact smooth superlevel \(\rho>t\). Its outward normal derivative is \(-|\nabla\rho|\), giving the bound there and then on \(A\) by monotone convergence. Compactness follows from physical continuity and the zero boundary values.

There is a single finite positive measure \(\gamma\) on \(\partial A\times S^1\) such that for every smooth real angular function \(h\), and then by complex linearity for complex \(h\),

\[
 (\Delta+k^2)\bigl({\bf1}_A\rho h(P)\bigr)
   ={\bf1}_A(h+h'')(P)F\,dx+\int_{S^1}h(\alpha)\,d\gamma(x,\alpha).
\]

For the interior identity use \(\operatorname{div}(\rho^2\nabla P)=0\). Its cross derivative terms cancel upon differentiating \(\rho h(P)\). To see positivity of the boundary deficit for \(h>0\), put \(w=\rho h(P)>0\) in \(A\), extend it by zero, and write \(f=(h+h'')(P)F\in L^1(A)\). The function \(w\) is Lipschitz as a function of the two real values of \(U\), zero at their origin, and is in \(H^1_0(A)\). For any ambient nonnegative compact test \(\phi\), multiply the interior equation by \(\phi\eta_\epsilon(w)\), where the smooth nondecreasing cutoff vanishes below \(\epsilon\) and equals one above \(2\epsilon\). This has compact support in \(A\). Integrating by parts and taking limits shows

\[
 \langle(\Delta+k^2)w^0,\phi\rangle-\int_A f\phi
         =\lim_{\epsilon\downarrow0}\int_A\phi\eta'_\epsilon(w)|\nabla w|^2\ge0.
\]

Thus the boundary residual \(\nu_h\) is a positive Radon measure for every \(h>0\), and by adding a positive constant tending to zero also for \(h\ge0\). It is supported on the compact boundary. The linear order bound \(-\|h\|_\infty\nu_1\le\nu_h\le\|h\|_\infty\nu_1\) extends the map to continuous angular functions. Taking Radon–Nikodym derivatives with respect to \(\nu_1\) on a countable dense rational function system and removing one common null set gives at almost every \(x\) a positive normalized functional on \(C(S^1)\). Represent it by a probability measure and integrate against \(\nu_1\); this constructs \(\gamma\). Its total mass is

\[
             M=k^2\int_A\rho-\int_A F .
\]

On any regular one-sided zero-wall arc the boundary measure is explicitly \(|q|\,ds\,\delta_{\arg q}\) with \(q=\partial_{\nu_{\rm in}}U\). The interior first-order wall expansion gives this in a graph chart by integration on approaching surfaces. If both sides contribute, their positive measures add with their respective inward normals.

**What worked.** Positivity is needed for arbitrary nonnegative angular boundary functions even when \(h+h''\) changes sign; truncation after subtracting the known interior term gives it on a rough frontier. **Limit.** Values of \(U\) inside the proposed chamber are obtained by the analytic continuation being tested. The original receiver values alone give no direct numerical integral over that chamber without continuation.

## 3. Finite observation constraints, including a strict inequality on every first arc

For an integer \(m\) let \(\Gamma_m(dx)=\int e^{im\alpha}\,d\gamma(x,\alpha)\). The compactly supported fields in section 2 have zero Fourier moments of their Helmholtz images at all on-shell frequencies. Consequently

\[
 \begin{split}
    \widehat\Gamma_m(k\omega)&=(m^2-1)\int_A
               e^{-ik\omega\cdot x}e^{imP}F\,dx,\\
    \widehat\Gamma_m(0)&=k^2\int_A\rho e^{imP}
                        +(m^2-1)\int_Ae^{imP}F .
 \end{split}
\]

For any finite list of integer phase orders and receiver directions, the vector of these measured moments must belong to the positive moment cone from \(\partial A\times S^1\); after dividing by \(M>0\) it lies in the convex hull of the corresponding finite steering vectors evaluated there. Mass is included as a fixed zero-frequency, zero-order coordinate. Subtract all known regular-boundary contributions before forming the residual cone if desired. The cone test for every finite list is equivalent to existence of a single positive measure with *all* the stated moments, by weak-* compactness at fixed mass. A failure therefore always has a finite separating witness. In particular for every \(|m|\ge2\),

\[
       |\widehat{({\bf1}_Ae^{imP}F)}(k\omega)|\le M/(m^2-1).
\]

An explicit strict matrix test does not need the unseen boundary. For any distinct list \(m_1,\dots,m_s\) form the Hermitian Toeplitz minor \(T_{ij}=\widehat\Gamma_{m_i-m_j}(0)\) from the displayed volume integrals. Then

\[
      T\succeq \int_\Gamma |q|\,
             (e^{im_i\arg q})_i(e^{im_j\arg q})_j^*\,ds\ \succ0
\]

on every nonempty small regular crossing arc \(\Gamma\). A real projection of the traveling wave cannot vanish with its normal derivative on an open wall patch by Cauchy uniqueness and the far behavior. Hence the phase of the nonzero conormal is nonconstant on each open arc. Its continuous image contains an angular interval; a nonzero trigonometric polynomial cannot vanish there. This proves positive definiteness with a measured lower matrix. The same argument gives block PSD tests including spatial exponents whenever their differences are measured on-shell or zero (two such spatial modes always suffice). These nonlinear phase orders do not purport to add new physical incident illuminations by time reversal.

**What worked.** Inward chamber candidates must satisfy a whole hierarchy of joint, positive finite-moment tests with a strict contribution from the very arc used to enter them. **Limit.** Genuine chambers satisfy the inequalities. No argument here forces a violation on every distinct geometrically proposed branch of every datum.

In the plane the angular marginal of \(\gamma\) is absolutely continuous. The regular one-sided boundary arcs in the fluid are real analytic. On each such arc with nonzero conormal, its phase is analytic and is constant on no interval by Cauchy uniqueness; its critical points are locally discrete, so the weighted pushforward is absolutely continuous. On an actual \(C^2\) soft wall flatten conformally and odd-reflect the two real phases. Their normal derivatives in the flat chart are \(C^1\), and the real chart-to-wall scale does not affect their argument. At a point of nonzero conormal, rotate the two real phases so the first normal derivative is nonzero and the second vanishes there. The second phase has reflected leading term \(b r^m\sin(m\theta)\), \(m\ge2\). Scaled second-derivative convergence gives the derivative of the conormal quotient a nonzero leading multiple of \(s^{m-2}\) along the flattened wall parameter \(s\). In particular its derivative is nonzero on a smaller punctured wall segment. This includes a point of zero angular derivative, using the correct higher \(m\). Simultaneous wall conormal zeros are isolated by the individual scalar expansions and have zero \(|q|ds\) mass. Thus the phase pushforward from physical wall arcs also has an \(L^1\) density by local changes of variables off the isolated criticals. Both sides of a two-sided analytic zero slit can be included.

The remaining geometric points carry no \(\nu_1\) mass. The planar scalar nodal graph gives only finitely many vertices in the relevant compact charts and at most countably many further isolated simultaneous zeros along nonshared scalar branches; the latter can only accumulate at those charts' exceptional wall or scalar points. A countable set of planar points has zero \(H^1\) capacity. The positive measure \((\Delta+k^2)\rho^0\) is locally \(H^{-1}\) because \(\rho^0\in H^1\), and therefore does not charge such sets. Since \(\nu_1\) is a submeasure, neither does it. See the [physical frontier audit](planar-inward-search-audit.md). Consequently the weighted angular marginal of \(e^{-ik\omega\cdot x}\gamma\) is also absolutely continuous for each real receiver. Its Fourier coefficients tend to zero by Riemann–Lebesgue. The convergence is uniform in the receiver direction, since these angular measures vary continuously in total variation on the compact observation circle. Thus the corresponding volume integral in the large-\(m\) bound is actually \(o(m^{-2})\) uniformly. This extra claim is confined to planar \(C^2\) physical geometry.

## 4. High-index test of what the second phase order adds

As a deliberately invalid local chamber use a traveling wave \(U=e^{ikd\cdot x}\) observed on a disk of radius \(R=j_{1,l}/k\), where \(j_{1,l}\) is the \(l\)-th positive zero of \(J_1\). The bare Dirichlet problem has an exact doublet there and its strict lower index grows without bound. Here \(\rho=1,F=k^2,M=0\). The zero-order isotropic boundary-source moment test nevertheless passes: the Fourier transform of the disk indicator vanishes on \(kS^1\), so all its demanded zero-order on-shell moments vanish. The linear phase moments also vanish at zero and on shell.

For \(m=2\) choose one \(\omega\) with \(d\cdot\omega=1/4\), giving \(|2d-\omega|=2\). The demanded second-order moment is \(3k^2\,2\pi R J_1(2kR)/(2k)\), although the available mass is zero. It is nonzero for every sufficiently large \(l\): \(j_{1,l}=\pi(l+1/4)+O(l^{-1})\) and the leading cosine in \(J_1(2j_{1,l})\) tends to the nonzero value \(\cos(-\pi/4)\). This is a strict witness at one receiver. The local wave also obviously fails the actual wall trace; this example separates the orders of the finite-moment hierarchy, not existing geometric criteria. A genuine nonsymmetric soft scatterer translated far from this fixed test disk has physical total converging there to the plane wave in \(C^1\) by outgoing decay, so the strict \(m=2\) residual persists under actual physical data. The disk in that realization is a trial region, not an asserted true first branch.

As a positive control take the anisotropic interior doublet \(U=J_3(r)(\cos3\theta+0.41i\sin3\theta)\) at \(k=1\), up to its first positive radial zero \(R=6.380161895923985\), with the origin removed. The punctured disk is one complex nonzero chamber; its zero-capacity missing point contributes no boundary mass. For receiver angle \(0.31\) radians, 480 angular midpoints and 256 Simpson radial intervals, the independent boundary and interior evaluations of the formula for \(\widehat\Gamma_m(k\omega)\) agreed to \(4.4\times10^{-9}\) for \(m=0,2,4,6\). The approximate boundary values were \(2.3931251,\ 1.8913845-1.8752266i,\ 1.2333053-1.9191549i,\ 0.7245971-1.3906527i\), respectively. For reproducibility with \(p=\arg(\cos3\theta+0.41i\sin3\theta)\) and \(z=|\cos3\theta+0.41i\sin3\theta|\), the interior radial-angular density is \(9(0.41)^2 J_3(r)/(r z^3)\), and the outer angular density is \(R|J_3'(R)|z\) with boundary phase \(p\).
