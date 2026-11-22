# The renormalized capacity gap and its sharp logarithmic loss in all Newtonian dimensions

Let \(K\subsetneq D\subset\overline B_R(0)\) be sound-soft admissible solids in \(\mathbb R^n,\ n\ge3\). Put \(t=kR,\ C_J={\rm cap}(J),\ \delta=C_D-C_K,\ A_R={\rm cap}(B_R)\), in the convention \(A_R=(n-2)|S^{n-1}|R^{n-2}\). Let \(g_{n,k}\) be the far-field coefficient of the outgoing free fundamental solution for \(-\Delta-k^2\). For \(n=4\) set
\[
 c_J=\left[1+{k^2 C_J\over8\pi^2}\log(1/t)\right]^{-1};
 \qquad c_J=1\quad(n=3\text{ or }n\ge5).
\]
For \(0<t<t_n\), with constants depending only on \(n\), the two complex pressure readings for the **same fixed incident and receiver directions** obey
\[
 (1-C_nt^2)c_Kc_D\delta
 \ \le\ \Re[(F_K-F_D)/g_{n,k}]
 \ \le\ |(F_K-F_D)/g_{n,k}|
 \ \le\ c_Kc_D\delta
   \exp\{C_nt^2[1+\log(A_R/\delta)]^{\,1-2/n}\}.                   \tag{1}
\]
For a translated enclosure recenter the far difference by its usual unit phase in the signed comparison. If either obstacle is star-shaped, the last exponential can be replaced by \(1+C_nt^2\). In particular the four-dimensional logarithm has an explicit shape-dependent coefficient, and the unrestricted upper bound requires no positive \(t^2|\log t|\) error. The loss from a very small *gap* and the critical-dimensional dependence on the two *individual capacities* have different origins.

## The critical real monopole in dimension four

Use the fixed reporting sphere of radius \(s=4R\) and write \(\Pi\) for normalized averaging there. Let \(L=k^2s^2\log(1/t)/2\), \(b=(2/s)L/(1+L)\). Replace the static exterior Dirichlet-to-Neumann map by the real self-adjoint reference \(\Lambda_\sharp=\Lambda_0+b\Pi\), with reference bulk equation still Laplace. With incident static constant one the boundary forcing is \(2/s-b\). For \(h_J=1-p_J\) the average trace is
\[
 \Pi h_J=1-u_J,\qquad u_J=C_J/(4\pi^2s^2).
\]
Indeed a sphere source has constant Newton potential in the enclosed ball, or equivalently average the exterior multipole expansion. The reference variational form \(a_\sharp(v,w)=a_0(v,w)-b\int_{S_s}\Pi v\,\overline{\Pi w}\) is uniformly equivalent to static Dirichlet energy since \(b/(2/s)=L/(1+L)=o(1)\). Its exact solution is \(c_J h_J\), as
\[
 c_J={2/s-b\over 2/s-b(1-u_J)}
     ={1\over 1+L u_J}.
\]
The boundary operator perturbation relative to this reference is \(O(k^2s)\) in *all* real modes. In degree zero the exact difference from \(\Lambda_0\) is \(kH^{(1)}_0(ks)/H^{(1)}_1(ks)=k^2s\log(1/t)+O(k^2s)\). This follows from \(H_0(z)=1+(2i/\pi)(\log(z/2)+\gamma)+O(z^2|\log z|)\) and \(H_1(z)=-2i/(\pi z)+O(z|\log z|)\). Replacing the leading real coefficient by \(b\) costs \(O(k^4s^3\log^2(1/t))=O(k^2s)\). For higher modes the ordinary three-term Hankel recurrence gives \(O(k^2s)\), uniformly in degree. In all other Newtonian dimensions use \(a_\sharp=a_0\); their real perturbation is already \(O(k^2s)\), including the purely imaginary degree zero in dimension three. [Fixed-ball form and all mode estimates](one-angle-ordered-capacity-all-dimensions.md)

After scaling \(R=1\), the difference of the physical and reference forms is uniformly \(O(t)\) in the static energy operator norm, with real-kernel part \(O(t^2)\). The incident load difference also has real part \(O(t^2)\) and imaginary part \(O(t)\): expand \(e^{itd\cdot x}\), using the same corrected operator on its constant term. The uniformly bounded real reference solution \(c_J h_J\) has the same wall condition. Subtraction and uniform coercivity on the zero-extension space first bound \(\|U_J-c_Jh_J\|_{H^1}\le C_nt\), and then \(\|\Re U_J-c_Jh_J\|_{H^1}\le C_nt^2\), since the imaginary part of the form acts on an \(O(t)\) imaginary trace. On the fixed obstacle-free annulus containing \(S_{3R}\) local elliptic estimates upgrade this to a sup norm after scaling; the equation for the real difference has right side \(k^2\Re U_J\). Also \(h_J\ge1-3^{2-n}\) there and \(c_J\) is uniformly close to one. Thus on this sphere
\[
 |\Re U_J-c_Jh_J|\le C_nt^2 c_Jh_J,\qquad
 |\Im U_J|\le C_nt c_Jh_J.                                         \tag{2}
\]

Let \(P_J\) be its positive Helmholtz lift in \(B_{3R}\setminus J\) with outer data \(h_J\) and zero wall. The maximum principle transfers (2) there with \(P_J\) as the comparator in place of \(h_J\), also for the inner conormal. Since \(P_J\ge h_J\), taking the signed real part in the nested conormal identity gives the left side of (1).

## Physical upper in every dimension \(n\ge3\)

The [level-volume transfer proof](nested-capacity-stretched-log-upper.md), §1, bounds any positive Helmholtz lift \(P\) with \(0\le g\le1\) by its harmonic lift \(h\) times
\[
 \exp\{C_n t^2(1+\log(1/h))^{1-2/n}\}.
\]
The Newton potential of a set of volume \(v\) is bounded by \(C_nv^{2/n}\) by spherical rearrangement. In the level iteration Hölder gives
\(\sum_{i\le j}|A_i|^{2/n}\le|\Omega|^{2/n}(j+1)^{1-2/n}\), and the remaining lower levels can be turned on all at once at each target point. These arguments use the scalar low-frequency Dirichlet problem in the guard and are dimension-independent with the indicated exponents.

For the reverse conormal test let \(0\le f\le1\) on \(\partial J\), \(m=\int f\partial_\nu h_J\). The harmonic lift \(v\) equal to \(f\) on the inner wall and zero on the reporting sphere has total outward escape flux \(m_{\rm tot}\) with \(m\le m_{\rm tot}\le m/(1-3^{2-n})\), by Green symmetry and the range of \(h_J\) on the guard. The exterior radial mean at \(2R\) equals
\[
 {m_{\rm tot}[(2R)^{2-n}-(3R)^{2-n}]\over(n-2)|S^{n-1}|}.
\]
Harnack on the fixed free annulus thus shows \(v\ge c_n m/A_R\) everywhere on \(S_{2R}\). Apply the level estimate to its Helmholtz counterpart there. To compare the flux on \(S_{3R}\), use the reverse positive annular lift \(y\) with data \(h_J\) on the outer sphere and zero at \(2R\). On this fixed annulus the positive harmonic radial unit-data lift \(s_0\) has strictly positive inner derivative of order \(1/R\). The Helmholtz radial lift differs in \(C^1\) after rescaling by \(O_n(t^2)\), by ordinary radial ODE dependence on \(t^2\) at the nonresonant zero parameter. For the variable outer datum, positivity bounds \(0\le y_k-y_0\le s_k-s_0\) and \(y_0\ge(1-3^{2-n})s_0\). Normal difference quotients and Green symmetry therefore preserve the factor \(1+O_n(t^2)\). The normalized bound on the inner conormal paired against \(f\) is
\[
 \int f\,\partial_\nu P_J\le
 m\exp\{C_n t^2[1+\log(A_R/m)]^{1-2/n}\}.
\]
Here \(m\le A_R\). The case \(m=0\) follows by positivity or approximation.

For the physical comparison use \(\int_{\partial D}P_K\partial_\nu P_D\) and the exterior field bounds (2), costing \(c_Kc_D(1+O_n(t^2))\). The enclosing positive unit-data Helmholtz lift is at most \(A_t=1+O_n(t^2)\) by the radial ball solution. Apply the last inequality to \(f=P_K/A_t\) on \(\partial D\). Since \(P_K\ge h_K\), its static mass is \(m\ge\delta/A_t\). The corresponding upper bound on \(A_tm\) follows by Jensen using the static measure \((\partial_\nu h_D)dS/C_D\), whose mean against \(h_K\) equals \(\delta/C_D\). The majorant \(y\mapsto y\exp[a(B+\log(1/y))^{1-2/n}]\) is increasing and concave on \(0<y\le1\) for \(a=C_nt^2\) and sufficiently large fixed \(B\) (differentiate twice). This gives (1) exactly as for the three-dimensional annular argument. Replacing a numerical coefficient in the exponential only depends on \(n\).

The power \(1-2/n\) cannot be lowered. In the [folded one-mouth passage](capacity-gap-folded-passages.md) use \(M\asymp\epsilon^{-(n-1)}\) alternating lanes after scaling \(R=1\). On a ball of radius \(a\epsilon\) in the blind pocket, the ratio \(P_K/h_K\) is at least \(\exp[c t^2\epsilon^{2-n}]\), uniformly on the whole ball by one extra Harnack step in the static lower bound and the same separating gates. Adding that ball to the solid puts all the incremental static flux on it, where the dynamic trace has this enhancement. The second conormal factor is bounded below by the static one by (2) and the product cone. Indeed each \(\Re U\pm\Im U\) and its conormal is bounded below by a universal positive multiple of its corresponding lift. The static gap is between \(c_n\epsilon^{n-2}\exp[-C_n\epsilon^{-n}]\) and \(C_n\epsilon^{n-2}\): for the lower bound \(p_D-p_K=h_K\) on the ball, with \(h_K\ge \exp[-C_n\epsilon^{-n}]\), and use its variational capacity. The upper bound is subadditivity. Thus the normalized signed physical ratio grows at least as
\(\mathrm{const.}\exp[c_nt^2(\log(A_R/\delta))^{1-2/n}]\) along this sequence for each fixed small \(t>0\). Thin tethers and strict offsets preserve the inequalities with bounded constant losses.

## One star-shaped member and the four-dimensional ball check

For \(n\ge3\) star-shaped \(J\), \(h_J\) increases radially about its star center \(o\). The bound \(-\Delta[(16R^2-|x-o|^2)h_J]\ge2n h_J\) in the reporting ball gives \(P_J/h_J=1+O_n(t^2)\) uniformly, including normal slopes. This and (2) allow the [outer and inner single-star arguments](capacity-gap-one-star.md) in every dimension. Two points justify the critical-dimensional use of their real reference energy. First, modulus contraction holds for \(a_\sharp\): \(|v|\) lowers the static extension energy and *increases* \(|\Pi v|\), whose squared coefficient is subtracted. Second, \(w_\sharp=c_Kh_K-c_Dh_D\) is the exact reference difference with load \(c_D\partial_\nu h_D\), so its squared \(a_\sharp\)-energy is \(c_Kc_D\delta\). For the inner-star trial use \(w_\sharp+\chi[(h_K-h_D)/h_K]\,(U_K-c_Kh_K)\). This agrees with \(U_K\) on \(D\). The unmodified harmonic quotient still costs exactly \(\delta\) in its weighted gradient. In every \(n\ge3\), Sobolev and Hölder give \(\int_{B_{3R}}(h_K-h_D)^2\le C_nR^2\delta\). The real correction energy is \(O_n(t^4)\delta\), the imaginary correction energy \(O_n(t^2)\delta\). Static orthogonality with \(a_\sharp\) and the \(O_n(t^2)\) real, \(O_n(t)\) imaginary form perturbation finish as in dimension three. In particular for either single-star placement
\[
 \Re[(F_K-F_D)/g_{n,k}]=c_Kc_D\delta[1+O_n(t^2)],\qquad
 |(F_K-F_D)/g_{n,k}|=c_Kc_D\delta[1+O_n(t^2)] .
\]

For an independent physical control in \(n=4\), a ball of radius \(a\) has \(C_a=4\pi^2a^2\). Its incident angular mean is \(2J_1(z)/z,\ z=ka\); the outgoing fundamental solution is \(ik H_1^{(1)}(kr)/(8\pi r)\). Thus its complex monopole coefficient, divided by \(-g_{4,k} C_a\), equals
\[
           {4 J_1(z)\over i\pi z^2 H_1^{(1)}(z)}
             =1-\tfrac12 z^2\log(1/z)+O(z^2).
\]
The measured angular mean has no contamination from any higher degree. The spherical symmetry also makes the pointwise other modes \(O(z^2)\) relative to the monopole: in degree \(\ell\ge1\) the radial ratio is \(J_{\ell+1}(z)/H_{\ell+1}^{(1)}(z)=O(z^{2\ell+2})\), normally summable with the polynomial-dimensional zonal weights for small \(z\). For fixed \(b/a\in(0,1)\), the two spheres have normalized signed gap
\[
 1-\tfrac12 k^2(a^2+b^2)\log(1/(ka))+O((ka)^2).
\]
This verifies both the compulsory logarithmic correction for the unrenormalized lower bound and its complete leading dependence on the individual capacities.

The [480-bit spherical-mean checker](critical_dimension_four_ball.py) evaluated nine exact pairs with \(a=1\), \(b=1/2,1-10^{-16},10^{-8}\) and \(t=10^{-4},10^{-12},10^{-24}\). At \(10^{-24}\) the measured signed loss divided by \(t^2\log(1/t)\) was \(0.634271,1.011146,0.507835\), against the asymptotic \(0.625,1,0.5\), respectively. Across all nine pairs the complex error after dividing by \(c_Kc_D\) was below \(2t^2\), certified by interval arithmetic. These are exact angular means of full physical sphere columns, requiring no angular truncation.

**What worked.** A single real monopole added to the static reference sphere accounts for the entire marginal \(n=4\) term while preserving positivity for the conormal argument and coercivity for the energy argument. The absolute volume available for successively weaker harmonic levels determines the distinct exponent \(1-2/n\), attained by smooth nested bodies.

**What failed.** The ordinary degree-zero Laplace reference in dimension four leaves a genuine negative \(t^2\log(1/t)\) correction, already present in concentric balls. A quadratic two-sided approximation by the ordinary capacity gap cannot hold uniformly there.
