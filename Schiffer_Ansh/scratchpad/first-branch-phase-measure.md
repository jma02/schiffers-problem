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

## 5. An exact synthetic-frequency test for a single bounded branch

Let \(A\subset\mathbb R^n\) be bounded, open and connected. Let \(U\ne0\) everywhere on \(A\) be a complex Helmholtz solution there with bounded \(U,\nabla U\). These bounds hold on bounded chambers of physical \(C^2\) soft exteriors. Assume that the pair is maximal under single-valued nonzero extension. Precisely, if an open connected \(\mathcal O\supset A\) admits a nowhere-zero Helmholtz solution restricting to \(U\), then \(\mathcal O=A\). This is the completeness requirement on a nonzero chamber of the proposed continuation. In particular it excludes arbitrary cuts drawn through an already regular nonzero field.

Put \(b=|U|^2U\), and form the complex scalar

\[
 D_A(\xi)=\int_A e^{-i\xi\cdot x}
 \left[2\overline U\,(\nabla U\cdot\nabla U)+4U|\nabla U|^2+
 (|\xi|^2-3k^2)|U|^2U\right]\,dx .
\]

For real \(\xi\) the square in the prefactor is its ordinary Euclidean norm squared. Its entire continuation uses \(\xi\cdot\xi\). The following are equivalent for every preassigned nonempty open frequency ball \(B\).

1. The real and imaginary parts of \(U\) belong to \(H^1_0(A)\).
2. \(D_A(\xi)=0\) for all \(\xi\in B\).
3. The finite nonnegative number \(\int_B |D_A(\xi)|^2d\xi\) is zero, for bounded \(B\).
4. \(U\) tends continuously to zero at every boundary point of \(A\).

The frequency variable is a synthetic integration weight applied to the single continued physical field. There is no change in physical illumination. In particular every failure of condition 1 has a single violated scalar probe at a rational \(\xi\) in any chosen open band. There is no assertion that a prescribed finite list of individual frequencies works uniformly for every branch.

**Necessity.** More generally, write \(u=(\Re U,\Im U)\) and let \(b_*(u)\) be a smooth real profile with vanishing value and first derivative at \(u=0\). Use the weak Dirichlet equations for \(u_i\) with tests \(\phi\,\partial_i b_*(u)\), for any compactly supported smooth ambient \(\phi\). Such tests are in \(H^1_0(A)\) by the Sobolev composition rule, since \(u\) is bounded and each composition vanishes at the target origin. The same holds for \(b_*(u)\). Adding and applying the weak chain rule gives

\[
 (\Delta+k^2)(\mathbf1_A b_*(u))
 =\mathbf1_A\left[\sum_{i,j}\partial_{ij}b_*(u)
          \nabla u_i\cdot\nabla u_j+k^2(b_*(u)-u\cdot Db_*(u))\right].
\]

No frontier measure or integration over a smooth wall was used. Apply this to the real and imaginary parts of \(b=U^2\overline U\). The right side is \(\mathbf1_A g\), where
\[
 g=2\overline U\,(\nabla U\cdot\nabla U)+4U|\nabla U|^2-2k^2 b .
\]
The Fourier transform of \(\mathbf1_Ag-(\Delta+k^2)(\mathbf1_Ab)\) is exactly \(D_A\). This proves the implication from condition 1 to condition 2. Equivalence of conditions 2 and 3 follows by continuity.

**Converse.** The defect is a compactly supported distribution, so its Fourier transform is real analytic on all of \(\mathbb R^n\). Vanishing on one ball implies the full distribution is zero. Write \(W=\mathbf1_A b\) in the ambient space. Since \(g\) and \(W\) are bounded, local elliptic regularity gives \(W\in W^{2,p}_{\rm loc}\) for every finite \(1<p<\infty\). Take its continuous representative. On \(A\), \(W=b\) pointwise. On \(\mathcal O=\{W\ne0\}\), set \(\widetilde U=W/|W|^{2/3}\). This is locally \(W^{2,p}\) for \(p>n\), by the Sobolev chain rule away from the origin. It agrees with \(U\) on \(A\). The set \(\mathcal O\setminus A\) has measure zero, since \(W=0\) almost everywhere outside \(A\). On \(\mathcal O\) the function \(\widetilde U\) therefore solves \((\Delta+k^2)\widetilde U=0\) almost everywhere and hence distributionally. It is an analytic, single-valued, nowhere-zero continuation. Every component of \(\mathcal O\) meets \(A\), for an open ball cannot be covered by \(\mathcal O\setminus A\). Since \(A\) is connected and contained in \(\mathcal O\), this proves \(\mathcal O\) connected. Maximality gives \(\mathcal O=A\). Thus the continuous extension of \(|U|^3=|W|\) vanishes at every boundary point, proving condition 4.

Finally, when \(U\to0\) at every boundary point, its bounded superlevel sets \(\{|U|\ge\epsilon\}\) are compact in \(A\). Multiplying \(U\) by smooth radial cutoffs that vanish at \(|U|\le\epsilon\) and equal one at \(|U|\ge2\epsilon\) gives compactly supported \(H^1(A)\) approximants. In their transition region the extra gradient is bounded by \(C|\nabla U|\). Dominated convergence, using \(U\ne0\) throughout \(A\), gives \(H^1_0(A)\) membership.

**Evaluation as one scalar.** In a fixed bounded ball \(B\), write \(a=g-k^2b\). If \(K_B(z)=\int_Be^{-i\xi\cdot z}\,d\xi\), then the finite norm in condition 3 is
\[
\int_{A\times A}\!
 a(x)\overline{a(y)}K_B(x-y)
 -[a(x)\overline{b(y)}+b(x)\overline{a(y)}]\Delta K_B(x-y)
 +b(x)\overline{b(y)}\Delta^2 K_B(x-y)\,dx\,dy .
\]
All spatial functions and kernels are bounded on the integration set. A positive value excludes the chamber at any Dirichlet eigenvalue index. A zero value decides the two-phase Dirichlet-trace condition. Distinct physical generators, if they exist, pass every such test on genuine chambers. For a single-valued partial state already known to be the exterior of an admissible solid, if all its boundary traces are thereby zero and its field agrees with the measured outgoing germ at infinity, uniqueness of the direct exterior problem also verifies that state without a separate forward solve.

**What worked.** The cubic target map is invertible off the origin and annihilates both the value and first derivative at the origin. These are the two different properties giving an exact converse and eliminating conormal terms. It gives a shape-independent yes/no test even on a rough frontier. **What failed.** Removing a smooth slit where a genuine nonzero local solution already continues can leave the volume integrals unchanged and destroy \(H^1_0\) membership. Maximality above is essential. Restricting synthetic frequencies to the sphere \(|\xi|=k\) also loses the frequency-space identity theorem; compactly supported nonradiating defects are invisible there. No finite-precision threshold or uniform lower bound for a nonzero defect follows.

**On-shell countertest and a strict first derivative.** For a plane wave \(U=e^{ikd\cdot x}\) on any bounded open test set of positive volume, the cubic is \(b=U\), its interior source vanishes, and the formula reduces to
\[
 D_A(\xi)=(|\xi|^2-k^2)\int_A e^{-i(\xi-kd)\cdot x}\,dx .
\]
Every on-shell cubic test passes identically although the trace does not vanish anywhere. The synthetic forward derivative \(\partial_d D_A(kd)=2k|A|\) is strictly positive. Since this derivative is directly an integral of the field, its first derivatives and a known linear spatial weight, it is itself just one scalar probe at the given physical wave number. A physical total field close enough to this plane wave in \(C^1(A)\) retains a nonzero derivative. In particular this applies to a fixed test region at large distance from a fixed nonsymmetric obstacle after translation and removal of the incident constant phase. Arbitrarily high-index test disks can again be used. They are trial sets and need not be maximal. The derivative gives a quantitative rejection of the trace condition even without maximality, by the necessity direction.

## 6. Radiation from thin field-amplitude bands recovers the whole boundary maximum

An ordinary inward crossing gives one extra fact about the otherwise arbitrary chamber \(A\) from section 5. On an open regular patch of its frontier the total field extends to the patch with zero trace, and the other side touches the unbounded component of \(\mathbb R^n\setminus\overline A\). Indeed the prior reached open region is connected, contains points at infinity, is disjoint from \(A\), and occupies this other side at the crossing. There may be any collection of bounded holes or less regular boundary points elsewhere.

Define the trial boundary amplitude by
\[
 L_A=\lim_{\delta\downarrow0}\sup\{|U(x)|:x\in A,\ {\rm dist}(x,\partial A)<\delta\}.
\]
For \(0<a<b\) choose any smooth radial multiplier \(P_{a,b}(z)=\chi_{a,b}(|z|)\,z\) with \(0\le\chi_{a,b}\le1\), identically zero through \(a\) and identically one from \(b\) onward. Apply \(\Delta+k^2\) *inside* \(A\) to \(P_{a,b}(U)\) and extend the resulting function by zero. Call it \(f_{a,b}\). By the interior chain rule of section 5 it is bounded, supported in the bounded closure of \(\{a\le |U|\le b\}\), and computable from \(U,\nabla U\). Its synthetic radiation at the original physical wavenumber is
\[
                \mathcal R_{a,b}(\omega)=
                \int_A f_{a,b}(x)e^{-ik\omega\cdot x}\,dx .
\]
There are no shape assumptions on the rest of \(\partial A\), no bound on the number of complementary regions, and no eigenvalue-index cutoff.

* If \(L_A<a\), then \(\mathcal R_{a,b}\) vanishes identically.
* If \(L_A>b\), then \(\mathcal R_{a,b}\) is nonzero at some receiver in every nonempty open angular patch.

For the first assertion \(P_{a,b}(U)\) has compact support in \(A\), so its zero extension has Helmholtz image \(f_{a,b}\). Fourier transformation proves silence. For the second assertion assume silence. Let \(G\) be the outgoing solution of \((\Delta+k^2)G=f_{a,b}\) on the whole space, with the constant sign of its fundamental solution chosen accordingly. It is \(W_{\rm loc}^{2,p}\) for finite \(p>1\), hence \(C^1\) by taking \(p>n\). Rellich's theorem gives \(G=0\) in the unbounded component of \(\mathbb R^n\setminus\overline A\). On a sufficiently small ball at the entry patch the amplitude is below \(a\) on its \(A\)-side and consequently \(f_{a,b}=0\) there and on the other side. Thus \(G\) is homogeneous throughout the ball and is zero on an open exterior piece; unique continuation makes it zero throughout the ball. Inside the connected \(A\), \(G-P_{a,b}(U)\) is homogeneous and is zero in this entry germ, and so vanishes everywhere.

If \(L_A>b\), choose a sequence in \(A\) approaching some boundary point \(p\) with limiting amplitude strictly above \(b\), using boundedness and compactness. Along it \(P_{a,b}(U)=U=G\), so continuity gives \(|G(p)|>b\). On a smaller ball about \(p\) retain \(|G|>b\). At every \(A\)-point there, \(|P_{a,b}(U)|\le|U|\) now implies \(|U|>b\), whence \(P_{a,b}(U)=U=G\). In this whole ball the extended \(f_{a,b}\) vanishes, even on a positive-measure trial boundary, because it was defined to be zero outside \(A\). The field \(G\) supplies a single-valued, nowhere-zero Helmholtz extension on the ball, agreeing on *all* of its overlap with \(A\). This contradicts maximality. Analyticity of the radiation pattern on the connected observation sphere gives detection in any open patch for \(n\ge2\).

In particular \(L_A\) is the supremum of the rational lower thresholds \(a\) for which some rational \(b>a\) gives nonzero radiation, with the convention that the empty supremum here is zero. It is also the infimum of the rational upper thresholds \(b\) for which some rational \(0<a<b\) gives silence. These identities follow by placing both endpoints strictly to either side of \(L_A\). They make no borderline assertion at \(L_A=a\) or \(L_A=b\). Thus every prescribed sequence \(0<a_j<b_j\to0\) has identically vanishing radiation for a complete physical Dirichlet chamber. Whenever the chamber has a bad trace, every sufficiently large \(j\) gives a nonzero pattern. This is a necessary and sufficient test for zero trace and hence, by section 5, for Dirichlet spectral membership.

**Simultaneous finite-list test.** The [finite reconstruction tree](soft-binary-reconstruction-tree.md) can first be built with its earlier geometry and packing filters. Consider its finite list of bounded, consistent, nonzero-maximal chamber transitions with bounded field and gradient. For every fixed such list, one sufficiently small pair \(a,b\) in the preassigned sequence distinguishes zero from nonzero boundary amplitude at *all* transitions: each failing transition radiates and every passing transition is silent. A single common receiver in any arbitrarily small open patch then detects every nonzero pattern on this finite list, since a finite product of nonzero real-analytic functions cannot vanish on an open set. No measure-theoretic statement is required. For a deterministic set of probe positions, enumerate any countable dense receiver set in the patch. For each sufficiently small fixed band at least one receiver from that set works simultaneously. The particular successful index and receiver can depend on the data. Classification by finitely many arbitrarily *preselected* silencings is not claimed.

**What worked.** An amplitude cutoff is exactly linear both at low amplitudes and at high amplitudes. Its compact source is recoverable on the measured branch even when that branch has hidden holes. If the radiation is silent, continuation from the entry patch reconstructs the cutoff field throughout that branch; its high-amplitude regions must then continue as the original Helmholtz wave. The threshold brackets recover a quantitative boundary observable using only on-shell synthetic sources. **What remains.** The criterion diagnoses completion and boundary trace of a supplied branch. It still uses that continued branch throughout the source integral, and does not imply all distinct physically completed branches coincide.

**Lower integrability and localization.** For the assertions comparing radiation to \(L_A\), it suffices that the extended source \(f_{a,b}\) belong to \(L^q\) for some \(q>\max(1,n/2)\). For the radial amplitude multiplier it is enough that \(\nabla U\) belong to \(L^p\) on its transition band for \(p>\max(n,2)\). This gives a continuous global volume potential by \(W^{2,q}_{\rm loc}\) regularity. Uniqueness at the entrance used a source-free open ball there and needs no derivative trace. No bound on \(U\) in the full chamber is needed for the threshold comparison: silence itself bounds every point where \(|U|>b\) by the maximum modulus of \(G\) on the compact search region.

One can restrict to any spatial neighborhood \(J\) and phase sector. Fix a nonnegative smooth weight \(w(x,\alpha)\) compactly supported in \(J\times S^1\), optionally supported in just that angular sector. Put \(H(x,z)=w(x,\arg z)|z|\) and \(H(x,0)=0\). Replace \(P_{a,b}\) by \(P(x,z)=\chi_{a,b}(H(x,z))z\). It is smooth also at \(z=0\), being identically zero in a neighborhood there. Its interior Helmholtz source uses only \(U,\nabla U\), the spatial and target derivatives of \(P\), and is supported in \(\overline{J\cap A\cap\{a\le H(x,U)\le b\}}\). With \(L_{A,w}\) the boundary limsup of \(H(x,U(x))\), the same two inequalities hold verbatim whenever that source belongs to \(L^q\) as above. In fact \(H(x,P(x,z))=\chi_{a,b}(H(x,z))H(x,z)\). Consequently if \(H(x,G(x))>b\) in a small ball then every point there in \(A\) is above threshold and coincides with the actual wave \(G=U\); all sources vanish there. Thus just the integral from \(A\cap J\) yields \(L_{A,w}\). For bounded \(U\), shrinking cutoffs equal to one near \((p,\alpha)\) recover the largest magnitude of any boundary cluster value at \(p\) of phase \(\alpha\), with zero if there are none. This follows from compactness of the boundary and target range and monotonicity under nested cutoff supports. Whenever the cluster value is single-valued this recovers its full complex value.

## 7. Local testing at any one prescribed receiver

Return to the bounded \(U,\nabla U\) assumptions of section 5. Fix *in advance* an arbitrary unit direction \(\omega\). No exposed entrance or exterior topology assumption is needed in this section. For any real \(\phi\in C_c^\infty(\mathbb R^n)\), form just one emission
\[
 C_\omega(\phi)=\int_A e^{-ik\omega\cdot x}
   [\,\phi g+2\nabla\phi\cdot\nabla b+b\Delta\phi\,]\,dx ,
 \qquad b=|U|^2U,\quad g=(\Delta+k^2)b\ \hbox{in } A .
\]
Every Dirichlet-trace branch has \(C_\omega(\phi)=0\) for every such spatial test, by the zero-jet chain rule in section 5 applied to the zero extension and multiplication by \(\phi\). Conversely, on an open neighborhood \(J\) suppose these emissions vanish for all tests supported there. Write \(W=\mathbf1_A b,\ J_b=\mathbf1_A\nabla b,\ g^0=\mathbf1_Ag\). Integrating by parts with respect to the *spatial test* gives on \(J\)
\[
 g^0-2\operatorname{div}J_b+\Delta W-k^2W
                 -2ik\omega\cdot(\nabla W-J_b)=0 .
\]
This distributional equation follows by dividing the tested distribution by the smooth nowhere-zero plane wave. It first expresses \(\Delta W\) as the divergence of bounded functions plus a bounded function there, since \(\omega\cdot\nabla W=\operatorname{div}(\omega W)\). Local elliptic regularity gives \(W\in W^{1,p}_{\rm loc}(J)\) for every finite \(1<p<\infty\). Now \(\nabla W=J_b\) almost everywhere: this holds inside \(A\), and outside \(A\) both real components of \(W\) are zero almost everywhere with weak gradients zero almost everywhere there by Sobolev locality. This includes arbitrary positive-measure frontier sets. The identity reduces to \((\Delta+k^2)W=g^0\) on \(J\), so \(W\in W^{2,p}_{\rm loc}(J)\).

If the branch is nonzero-maximal, \(|U|\) tends to zero at every point of \(\partial A\cap J\). Otherwise some such point has a nonzero limiting magnitude, \(W\ne0\) there by continuity, and \(W/|W|^{2/3}\) supplies a consistent nonzero Helmholtz continuation in a full ball about that point exactly as in section 5. In particular near **every** bad boundary point and at **any** prescribed receiver there is a spatial test supported in that neighborhood with nonzero emission. One can choose it real and nonnegative, since those tests span all real smooth compact tests by using a dominating bump. A fixed countable dense family of tests in compact subballs suffices by distributional continuity. For a finite list of failing branches a single linear combination of finitely many detecting tests can detect them all at the prescribed receiver, by avoidance of their finitely many proper real linear kernels. For a global test on the search ball this separates all trace failures from passes; its coefficients can depend on the list.

**What worked.** Spatial localization makes the first-order jump visible to the elliptic estimate even at a single receiver. The result is exact without a topological condition on the chamber boundary. **Limit.** The test functions act on interior continuations under study. The formula cannot be evaluated from a single value of the original scattering pattern alone.

In fact the support of the compact distribution \(\phi\mapsto C_\omega(\phi)\) is exactly the closure of the set of boundary points having a nonzero limiting amplitude. The local converse proves inclusion of that closed set in the support. On an open set where the boundary limit is always zero, use the small-amplitude cutoffs of section 5 multiplied by a spatial cutoff equal to one around the proposed test support. Compactness of that support makes its positive-amplitude superlevels stay away from the frontier. The local Dirichlet composition proof from section 5 then shows that all tests there vanish. This proves the reverse inclusion. One explicit detecting family consists of translates to rational centers of a fixed nonnegative smooth unit-ball mollifier at scales \(1/j\). If their values all vanished in some neighborhood at every sufficiently small scale, continuity in the center and distributional convergence of the mollifications would make the distribution zero there. Every neighborhood of a positive limiting amplitude thus has a detecting test from this fixed bank supported in that neighborhood. On the whole space even all translates at one fixed nonzero scale suffice to detect that the distribution is nonzero: convolution of a compact distribution with a nonzero compact bump is injective by the entire Fourier transforms. Localization of its support uses the smaller scales.

## 8. A slit test and a physical ellipse

For an explicit analytic sheet with a genuinely failing maximal first chamber take \(k=1,\ A=\{0<r<\pi,-\pi<\theta<\pi\}\) and \(U=j(r)e^{i\theta/2}\), \(j(r)=\sqrt{2/(\pi r)}\sin r\). This is a complex Helmholtz solution, nonzero throughout \(A\), zero on the outer circular entrance and with opposite nonzero limiting values across the open negative-axis slit. A larger nonzero extension cannot include the outer circle or origin, where the limiting modulus is zero; it cannot include any slit point either, by its two distinct agreeing-side limits. The gradient behaves as \(O(r^{-1/2})\) and is bounded on each positive amplitude band. In this local model \(L_A=\max j\). For \(b=P_{a,b}(U)\), apply Green's formula against \(e^{-ix_1}\) on the slit disk. The circular and puncture contributions vanish since the cutoff is zero near them. At both slit faces the normal derivative of \(e^{-ix_1}\) is zero. The normal derivatives of the cutoff field sum to \(-\chi_{a,b}(j(r))j(r)/r\). Thus
\[
 {\rm Im}\,\mathcal R_{a,b}(e_1)=
             -\int_0^\pi\frac{\sin r}{r}\chi_{a,b}(j(r))j(r)\,dr .
\]
For a cutoff positive immediately above \(a\), this is strictly negative whenever \(a<L_A\), and it is zero for \(a\ge L_A\). Here one preassigned receiver recovers the threshold exactly. The model is a local analytic continuation, with no claim of an outgoing traveling-wave realization.

As a numerical cross-check take \(a=0.15,\ b=0.45\) and \(\chi=10t^3-15t^4+6t^5\), with \(t\) the threshold coordinate clipped to \([0,1]\). This \(C^2\) cutoff is sufficient for the formula. Midpoint quadrature with 8,192 radii and 4,096 angles gave \(-0.81293966-0.92311450i\) for the full interior source integral, against \(-0.81293957-0.92311639i\) from the slit-flux integral. For \(\Phi(j)=\chi(j)j\), the volume integrand before the plane-wave factor was independently evaluated from \([\Phi''(j)(j')^2+(1-1/(4r^2))(\Phi(j)-j\Phi'(j))]e^{i\theta/2}\). The discrepancy in the complex number was \(1.9\times10^{-6}\), down from \(2.1\times10^{-5}\) with 2,048 radii and 1,024 angles.

There is also a physical test for any noncircular planar soft ellipse, at every \(k>0\) and incident direction. The [confocal radiation theorem](confocal-far-field-test.md) gives an analytic total field on the full real elliptic cylinder; the only complete real radial zero level is the true ellipse. Every nontrivial common zero arc is at a constant radius by the same theorem, so the inward positive-radius sheet with the focal segment removed has only locally isolated zero points in the open interior. Removing these leaves the connected complex-nonzero chamber adjacent to the true wall.

If both one-sided traces on the entire focal segment were zero, the whole angular level at elliptic radius zero would be a second zero level, contrary to the high-angular-mode coercivity argument of the confocal theorem. Thus some one-sided trace on its regular part is nonzero. No open subsegment can permit single-valued continuation agreeing with both sides: the lifted analytic field would there agree with its deck transform \((\mu,\theta)\mapsto(-\mu,-\theta)\), and hence agree on the entire connected elliptic cylinder. It would descend to a Helmholtz solution off the two foci, bounded at both by analyticity upstairs. Isolated bounded planar singularities are removable. Its scattered part would then be a global outgoing solution, hence zero, in contradiction to the boundary condition of the nonempty soft ellipse. A continuation neighborhood about a focus would also contain an open subsegment and is therefore impossible. The other discarded interior points and outer wall have zero wave value. Thus this slit-sheet chamber is nonzero-maximal with \(L_A>0\). At either focus the coordinate map has a simple branch point; bounded lifted derivatives give a planar gradient of order at most \({\rm dist}(x,\mathrm{focus})^{-1/2}\). This belongs to \(L^p\) for every \(p<4\), more than the threshold in section 6. Every sufficiently small cutoff band of this actual physical inward continuation therefore radiates, providing a finite receiver witness against opening it. Taking increasingly large ellipses allows arbitrarily high ordinary spectral indices of the enclosing room.

**What worked.** A genuine analytic two-sheet obstruction in the physical ellipse produces nonzero synthetic radiation, and the elementary Bessel slit permits an independent signed check at a known receiver. **Limit.** The ellipse example uses the existing confocal nodal theorem to identify its inward chamber. The abstract testing result applies to any chamber after its analytic continuation has been identified.

**A datum-only uniqueness condition.** Suppose the measured initial reached region \(T_0\) has compact one-sided \(C^2\) frontier. For each smooth bounded complementary room, use the one ordinary wall mark of the finite reconstruction theorem. A room can already be decided solid if its third Dirichlet eigenvalue exceeds \(k^2\). For each remaining room require that the proposed inward completion fails the continuation or physical boundedness tests, or that it emits at least one of the nonzero local signals of sections 6 or 7. Then the full complement of \(T_0\) is the unique generating soft solid. Indeed any generating fluid entering one of these rooms would have to leave its entire wall free by the established same-side contact dichotomy, and so must realize the same complete nonzero chamber through the marked arc. Each of the listed witnesses precludes that. For a physical datum there is at least one generator, and connectedness of its exterior now fixes it. The tests concern the measured continuation and its rooms only; competitors have arbitrary admissible component count, geometry and spectral scale. This sufficient condition is realized by the physical ellipse above. On the finite binary search with a singular frontier, the same local tests prune bad children individually; uniqueness follows when just one admissible terminal solid survives.
