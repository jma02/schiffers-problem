# A measured far-field gap for an obstacle behind a transverse support plane

Let \(O\subset\mathbb R^n\), \(n\ge2\), be a fixed smooth convex body of positive principal curvatures. Use \(u^s(\rho\omega)=\rho^{-(n-1)/2}e^{ik\rho}(F(\omega,d)+o(1))\) and surface measure on the unit sphere. Suppose a bounded compact set \(H\) lies strictly below a support plane of \(O\) with normal \(e\perp d_0\), for some incident direction \(d_0\). In particular \(H\) may be any fixed compact subset of the interior of \(O\); in that case the hypothesis holds for every \(d_0\). Every unknown obstacle \(D\subset H\) below has the sound-soft condition and connected exterior and may trap rays or have several components.

There are a sphere \(S_r(z)\) enclosing \(H\), an open neighborhood of \(d_0\), and constants \(c,\delta,k_0>0\), all independent of \(D\), such that for every direction \(d\) in that neighborhood and every \(k\ge k_0\),
\[
 \|F_D(\cdot,d)-F_O(\cdot,d)\|_{L^2(S^{n-1})}\le\delta
 \quad\Longrightarrow\quad
 \|u_D^s(z+r\,\cdot,d)\|_{L^2(S^{n-1})}\ge e^{ck}.
 \tag{1}
\]
The sphere is a positive distance from \(H\). A finite collection of spheres suffices uniformly over the full incident sphere when \(H\Subset O^\circ\). The same estimate holds for the total after a reduction of \(c\). For any class of rivals with uniformly subexponential scattered fields on these spheres, the single-column error is bounded below by a fixed positive constant at every sufficiently high frequency. In particular this holds uniformly for all smooth star-shaped rivals in \(H\), including arbitrary variations in shape and star center, with no fixed inradius. Unlike a test using an exterior zero wall, (1) permits a fixed nonzero measurement error. It extends the [concentric-ball calculation](buried-rivals-ball-partial-wave-gap.md) to general positively curved reference shapes. The constants here need not reproduce the sharp projected mass calculated there.

A fixed positive error tolerance also suffices on a small observation aperture containing an escaping reflected ray. For \(m\) illuminations, fixed per-column errors suffice at angular separation \(\tau/k\). Exact matches at any \(m\) distinct directions force at least \(m\) exponentially close resonances of a fixed smooth rival. [Several incident directions](#several-incident-directions-at-one-frequency) · [Fixed observation aperture](#a-fixed-physical-observation-aperture)

## A specular ray whose whole line misses an enclosing ball

Write \(p\) for the unique support point with normal \(e\) and take \(\sigma=h_O(e)-h_H(e)>0\). For \(z=p-Te\) and \(T\) sufficiently large, \(H\subset B_b(z)\) with \(b=T-\sigma/2>0\). Indeed \(|y-z|^2\le T^2-2T\sigma+\max_{y\in H}|y-p|^2\). The tangent line \(p+\mathbb R d_0\) has distance \(T>b\) from \(z\). Choose an illuminated normal \(\nu\) close to \(e\) with \(\nu\cdot d_0<0\). At its support point \(p_\nu\) the reflected direction \(\omega=d_0-2(d_0\cdot\nu)\nu\) differs from \(d_0\), and the entire line \(p_\nu+\mathbb R\omega\) still has distance larger than \(b\) from \(z\). All inequalities persist on angular neighborhoods of \(d_0,\omega\).

On a closed observation patch inside that neighborhood the translated far field of \(O\), measured using origin \(z\), has the leading expansion
\[
 F_{O,z}(\omega',d)=e^{ik\psi_d(\omega')}(a_d(\omega')+O(k^{-1})),
 \qquad
 \psi_d(\omega')=(d-\omega')\cdot p_{\nu'}+\omega'\cdot z ,
 \qquad \nu'=(\omega'-d)/|\omega'-d|.
\]
Here the translated amplitude equals \(e^{ik\omega'\cdot z}F_O\) for a fixed physical incident field. The coefficient \(a_d\) is smooth and bounded away from zero. Indeed the single-layer expression has incident boundary phase \(d\cdot y\), with illuminated leading conormal \(2ik(d\cdot\nu')e^{ikd\cdot y}\). Of the two critical points of \((d-\omega')\cdot y\) the illuminated one is nondegenerate and the other lies in deep shadow. The latter and the nonstationary remainder contribute rapidly decreasing errors. Stationary phase cancels the \(k^{(n-1)/2}\) prefactor of the physical conormal and far kernel. This is the classical specular asymptotic. Its use here is on a fixed compact patch strictly off the forward direction and uniformly in nearby \(d\). On the full observation sphere the elementary layer and star-shaped multiplier bounds give \(\|F_{O,z}\|_2\le C(1+k)^{(n-1)/2}\). [Melrose and Taylor, corrected Kirchhoff approximation](https://doi.org/10.1016/0001-8708(85)90093-3) · [Boundary localization and stationary phase in every dimension](simplex-illuminations-for-a-positively-curved-wall.md)

By stationarity of the support point and tangency of its derivatives,
\[
       |\nabla_\omega\psi_d(\omega')|
          =|\Pi_{(\omega')^\perp}(p_{\nu'}-z)|
          =\operatorname{dist}(z,p_{\nu'}+\mathbb R\omega').
\]
Choose \(b<r<s<t\) so that this norm lies strictly between \(s\) and \(t\), with a positive margin on the patch and angular neighborhood. All these choices concern \(O,H,d_0\) only.

## A fixed amount of high angular momentum

Write \(\beta=(n-2)/2\), and let \(P_k\) be the spherical harmonic projection onto degrees \(\ell\) with \(s\le (\ell+\beta)/k\le t\). There is \(\eta>0\) such that \(\|P_k F_{O,z}\|_2\ge 2\eta\) at all sufficiently large \(k\). To see this, take a nonzero smooth nonnegative cutoff \(\chi\) supported inside the patch, and the test \(v=e^{ik\psi_d}\chi a_d\). Its norm is bounded and \(\langle F_{O,z},v\rangle=\int\chi|a_d|^2+O(k^{-1})\) is bounded away from zero.

Here \(\|(I-P_k)v\|_2=O(k^{-N})\) for every fixed \(N\). A verification uses only the sphere Laplacian. For \(\lambda_\ell=\ell(\ell+n-2)/k^2\) outside the selected degrees, \(\big||\nabla\psi_d|^2-\lambda_\ell\big|\ge c(1+\lambda_\ell)\) on the support for large \(k\). Conjugating \(-k^{-2}\Delta_S-\lambda_\ell\) by the phase gives this leading multiplier plus a first-order term with factor \(k^{-1}\) and a second-order term with factor \(k^{-2}\). Divide the compact amplitude by the leading multiplier and iterate on the residual. At any fixed order \(M\) the resulting test solves \((-k^{-2}\Delta_S-\lambda_\ell)w=v+R_{\ell,M}\) with \(\|R_{\ell,M}\|_2\le C_M k^{-M}(1+\lambda_\ell)^{-M}\). Projection to degree \(\ell\) eliminates the left side. Summing the squared remainder bounds over \(\ell\) costs at most \(O(k)\). This gives the asserted rapid decay and controls pairing against the polynomial global bound on \(F_{O,z}\).

When the far-field error is at most \(\eta\), translation merely multiplies it by a unit-modulus phase and \(\|P_kF_{D,z}\|_2\ge\eta\). Outside \(B_b(z)\) the outgoing expansion gives the exact identity for each degree,
\[
 \|\Pi_\ell u_D^s(z+r\,\cdot,d)\|_2
  =\sqrt{\pi k/2}\,r^{-\beta}
     |H^{(1)}_{\ell+\beta}(kr)|\,\|\Pi_\ell F_{D,z}\|_2 .
\]
For these degrees and fixed \(r<s\), the multiplier is bounded below by \(C\exp(k[s\,\operatorname{arcosh}(s/r)-\sqrt{s^2-r^2}])\), via the uniform large-order Debye expansion on a compact subinterval below the turning point. This proves (1), on decreasing the exponent slightly. The positive gaps hold on a fixed interval of nearby radii, so the same lower bound holds for local volume energy on a shell separated from \(H\). For star-shaped rivals the radial Dirichlet multiplier centered at an individual star center and a cutoff of the incident wave bound the field in this fixed volume shell uniformly in geometry and incidence. The enclosing radius can be chosen independent of the star center since it belongs to the bounded \(H\). Thus near equality would contradict the volume lower bound. [DLMF, large-order expansion (10.19.3)](https://dlmf.nist.gov/10.19#E3) · [Radial energy estimate with only an enclosing-radius constant](convex-silhouettes-without-curvature-bounds.md)

For a fixed smooth rival \(D\), a sufficiently small fixed error in this situation also requires an exterior Dirichlet resonance exponentially close to the real \(k\). In fact the local energy lower bound gives the same exponential lower bound, up to polynomial factors, on a cutoff resolvent. Subtract a cutoff of the incident wave to supply a polynomially bounded compact forcing, as in the [resolvent-to-pole argument](exponentially-close-resonances-for-nested-matches.md). Its one-pole conclusion applies without an exact far-field coincidence. The exponent and threshold for this last spectral assertion may depend on \(D\). As in (1), the positive measurement tolerance can be chosen independently of \(D\).

## Several incident directions at one frequency

Let \(A\subset S^{n-1}\) be compact. Suppose every \(d\in A\) has a transverse normal \(e\perp d\) with \(h_H(e)<h_O(e)\). One can take \(A=S^{n-1}\) when \(H\Subset O^\circ\). Fix an integer \(m\ge1\) and any \(\tau>0\). There are a bounded union \(W\) of finitely many open spherical shells at positive distance from \(H\), and constants \(\delta,c,k_0>0\), all independent of \(D\), with the following property. Suppose \(d_1,\ldots,d_m\in A\) and \(k\ge k_0\) obey
\[
  k|d_i-d_j|\ge\tau\quad(i\ne j),\qquad
  \max_j\|F_D(\cdot,d_j)-F_O(\cdot,d_j)\|_2\le\delta .
\]
Then every complex coefficient vector \(\alpha\in\mathbb C^m\) satisfies
\[
   \left\|\sum_{j=1}^m\alpha_j u_D^s(\cdot,d_j)\right\|_{L^2(W)}
           \ge e^{ck}\|\alpha\|_2 .                                      \tag{2}
\]
For a fixed smooth \(D\), there are consequently at least \(m\) outgoing Dirichlet resonances, counted with algebraic multiplicity, in \(|\lambda-k|<e^{-c'k}\) for all sufficiently large \(k\) meeting the hypotheses. Both conclusions allow antipodal incident directions. By acoustic reciprocity the measurement hypothesis can also be read from the full rows \(F(-d_j,\cdot)\), with the same \(L^2\) error.

Exact equality of all \(m\) columns gives the same resonance count for **any \(m\) distinct incident directions** in \(A\), with uniform high-frequency threshold and exponent for fixed \(D\), however close the directions are to each other. The natural norm for the resulting field estimate is \(\|I\|_{L^2(Q)}\), where \(I(x)=\sum_j\alpha_j e^{ikd_j\cdot x}\) and \(Q\) is a fixed ball containing the obstacles, shells and cutoff supports in its interior. More generally one can allow errors satisfying
\[
  \|(F_D-F_O)[I]\|_2\le\varepsilon\|I\|_{L^2(Q)}
     \quad\text{for every }I\text{ in the measured span}.                 \tag{3}
\]
Here \(F_O[I]=\sum_j\alpha_j F_O(\cdot,d_j)\), and a fixed \(\varepsilon>0\) suffices independently of angular separation and the rival. The \(m\) measured columns and the known Gram matrix of their incidents on \(Q\) determine the operator norm in (3).

### Uniform estimates on incident spans

For each reference tuple in \(A^m\), including tuples with repetitions, choose an escaping specular observation patch for each of its incident directions as above. The possible reflected directions include an open set arbitrarily close to that incidence, so choose each closed patch disjoint from *all* forward directions in the tuple. The patches, enclosing spheres, angular bands and strict margins remain valid on a neighborhood of the reference tuple. Use a finite subcover of \(A^m\) and take \(W\) to be the union of the corresponding shells. Index the bands and centers by \(q\), write \(P_{q,k}\) for their projections, and put \(T_{q,k}f(\omega)=e^{ik\omega\cdot z_q}f(\omega)\). We claim that for all sufficiently large \(k\), every tuple in \(A^m\) and every incident sum,
\[
       \max_q\|P_{q,k}T_{q,k}F_O[I]\|_2\ge \eta\|I\|_{L^2(Q)}            \tag{4}
\]
for a fixed \(\eta>0\).

Otherwise take a sequence \(k\to\infty\) with \(\|I\|_{L^2(Q)}=1\) and left side tending to zero. Pass to convergent directions and a subsequence on which every \(k|d_i-d_j|\) has a limit in \([0,\infty]\). Group the directions into equivalence classes under bounded \(k|d_i-d_j|\). For each class \(C\) choose a representative \(d_C\) and write its incident sum as \(e^{ikd_C\cdot x}B_{C,k}(x)\). The envelopes are exponential sums with at most \(m\) real frequencies \(k(d_j-d_C)\) in a bounded set. On every compact complex ball all their derivatives are bounded by constants times \(\|B_{C,k}\|_{L^2(Q)}\), even for unbounded individual coefficients. Indeed each coordinate satisfies the monic constant-coefficient ODE whose roots are the corresponding imaginary frequencies. The bounded companion matrices extend the finite rectangular jet at a fixed point to the entire envelope. The real-ball norm controls this jet by compactness and the identity theorem. [Companion-matrix proof](finite-waves-uniform-in-angular-collisions.md#uniformly-compact-limits-of-finite-incident-sums)

The largest class norm \(M_k=\max_C\|B_{C,k}\|_{L^2(Q)}\) is bounded above and below along this sequence. To see this divide by \(M_k\) and take limits of all normalized envelopes on compact sets. At least one has limiting norm one on \(Q\). Distinct carrier frequencies obey \(k|d_C-d_E|\to\infty\), so every cross term in the normalized incident norm on \(Q\) tends to zero by the Riemann–Lebesgue lemma. Thus \(M_k^{-2}\) tends to the sum of the squared limiting norms, between \(1\) and \(m\). We may now suppose the unscaled envelopes converge smoothly on compact sets to entire functions \(B_C\), and choose \(C\) with \(B_C\ne0\). The Helmholtz equation of the class incident gives \(2ikd_C\cdot\nabla B_{C,k}+\Delta B_{C,k}=0\). In the limit \(d_*=\lim d_C\) therefore satisfies \(d_*\cdot\nabla B_C=0\).

Use an escaping patch for \(C\) in a cover member containing the limiting tuple. Write \(p(\omega,d)\) for the specular point. On the patch \(\omega\mapsto\Pi_{d_*^\perp}p(\omega,d_*)\) is a local diffeomorphism. Indeed \(\omega\mapsto(\omega-d_*)/|\omega-d_*|\) inverts specular reflection on the illuminated hemisphere, the inverse Gauss map is regular by positive curvature, and projection along \(d_*\) is regular on the strictly illuminated wall. Since \(B_C\) is entire, nonzero and constant along \(d_*\), the function \(B_C(p(\omega,d_*))\) is nonzero on an open subset of this patch.

For each class \(E\), the translated reference field on this patch is
\[
   e^{ik\psi_{d_E}(\omega)}
     \big[a_{d_E}(\omega) B_{E,k}(p(\omega,d_E))+O(k^{-1})\big].           \tag{5}
\]
To obtain a remainder independent of the plane-wave coefficients, use reciprocity in the layer integral. Up to the usual dimensional far-field factor the *untranslated* amplitude for this class is
\[
  -\int_{\partial O} e^{ikd_E\cdot y}B_{E,k}(y)
                          \partial_\nu U_O(y;k,-\omega)\,dS_y .
\]
For each constituent plane wave this is the outgoing layer evaluated in its reciprocal pair. The reversed incident conormal has boundary phase \(-\omega\cdot y\). Its illuminated critical point for this phase pairing is \(p(\omega,d_E)\), since \((-\omega)\cdot\nu<0\) there. The other critical point is in deep shadow. Inserting the uniformly smooth amplitude \(B_{E,k}\) preserves the nonstationary microlocal estimates, and stationary phase multiplies the leading coefficient by its value at the critical point. This proves (5) with the same \(a_{d_E}\) as for a single plane wave. The reciprocal integral and the global polynomial conormal bound also give a polynomial bound on the full-sphere norm of the normalized reference sum. [Boundary localization including glancing](simplex-illuminations-for-a-positively-curved-wall.md#a-bound-uniform-to-spatial-infinity) · [Colton, Coyle and Monk, Theorem 4.2](https://www.math.ucdavis.edu/~saito/data/scattering/colton-coyle-monk-inv-acoust-scat.pdf#page=22)

After removal of \(e^{ik\psi_{d_C}}\), all other class contributions tend weakly to zero on the patch. For \(\lim d_E\ne d_*\), the limiting phase difference has nonzero observation gradient. Equality would put both specular points on the same oriented outgoing line. Each is the outgoing endpoint of its intersection with \(O\), hence the points coincide, and the reflection law there recovers the same incidence. For \(\lim d_E=d_*\), take a subsequence on which \((d_E-d_C)/|d_E-d_C|\to b\), with \(b\) a unit tangent vector at \(d_*\). The normalized phase difference converges smoothly to \(b\cdot p(\omega,d_*)\), since the derivative in the incident variable has this value by stationarity at \(p\). Its observation gradient never vanishes by the local diffeomorphism above. Integration by parts with parameter \(k|d_E-d_C|\to\infty\) gives the asserted decay.

Put \(B(\omega)=a_{d_*}(\omega)B_C(p(\omega,d_*))\). Choose a smooth nonnegative \(\chi\) inside the patch with \(\int\chi|B|^2>0\). Pair the full translated sum with \(e^{ik\psi_{d_C}}\chi B\). By (5) the pairing tends to \(\int\chi|B|^2\), and the part of the test outside the selected band is \(O(k^{-N})\) for every \(N\) by the sphere-Laplacian estimate. The polynomial bound on the normalized full-sphere far field now contradicts the supposed failure of (4).

### Near-field amplification, pole counts and angular measure

Take \(\varepsilon=\eta/2\) in (3). Estimate (4), the exact Hankel identity and integration in the selected shell give
\[
           \|u_D^s[I]\|_{L^2(W)}\ge e^{ck}\|I\|_{L^2(Q)}.                 \tag{6}
\]
When the scaled separation is at least \(\tau\), there is \(c_{Q,m,\tau}>0\) with \(\|I\|_{L^2(Q)}\ge c_{Q,m,\tau}\|\alpha\|_2\) for all sufficiently large \(k\). Otherwise repeat the class decomposition with unit vectors of coefficients converging to \(\alpha^*\). In a class containing a nonzero limiting coefficient, the limiting offsets \(b_j=\lim k(d_j-d_C)\) exist after extraction and are mutually \(\tau\)-separated. The limiting envelope \(\sum_{j\in C}\alpha_j^*e^{ib_j\cdot x}\) is nonzero by independence of distinct exponentials on \(Q\). Different classes are asymptotically orthogonal there. This contradicts a vanishing incident norm. An error at most \(\delta=\eta c_{Q,m,\tau}/(2\sqrt m)\) on each measured column implies (3) by Cauchy–Schwarz. Absorbing \(c_{Q,m,\tau}\) into the high-frequency threshold gives (2) with a slightly smaller exponent.

For a fixed smooth \(D\) write the outgoing resolvent problem with compact forcing as in the single-wave proof. In (6) the incident correction on \(W\) is bounded by \(\|I\|_{L^2(Q)}\), and the semiclassical \(L^2\) forcing is bounded by \(C k^{-1}\|I\|_{L^2(Q)}\). Indeed its cutoff is supported strictly inside \(Q\), where the interior Helmholtz energy estimate bounds \(\|k^{-1}\nabla I\|_2\) by the real-ball norm. The incident span has dimension \(m\) for distinct directions. Projecting away the ranges of the polar parts in a disk of smaller exponential radius would leave a nonzero input with the same growth if the disk contained fewer than \(m\) poles. The semiclassical maximum principle excludes this, as in the [pole-count proof](exponentially-close-resonances-for-nested-matches.md#from-conormal-growth-to-a-cluster-of-poles). [Lafontaine, Spence and Wunsch, Theorems 3.1 and 3.2](https://www.math.univ-toulouse.fr/~dlafonta/papers/CPAM_LSW20.pdf#page=17)

In particular, at a sufficiently large \(k\) where the disk contains at most \(m-1\) resonances, at most \(m-1\) directions in \(A\) give an exact match. All directions giving error at most \(\delta\) can be covered by at most \(m-1\) spherical caps of chordal radius \(\tau/k\), by taking a maximal separated subset. For \(A=S^{n-1}\) the surface measure of these directions is at most \(C_n(m-1)(\tau/k)^{n-1}\).

The same pole count holds for exact angular derivatives of the incident column through order \(m-1\) along a regular smooth spherical arc through one \(d\in A\). At each fixed \(k\) use finite differences at \(m\) points of the arc to approximate the derivatives of the incident and reference far fields in (4). The transverse support condition is open in \(d\), so the finite cover can first be constructed on a compact neighborhood of \(A\) where it still holds. Passing to the difference limit proves (4) on the derivative span with the same constants. The incident of derivative order \(j\) is \(e^{ikd\cdot x}\) times a polynomial whose leading homogeneous part is \((ikd'\cdot x)^j\). These give \(m\) independent incidents, and (3), (6) and the pole-count argument apply to their span. One may likewise distribute the \(m\) measurements among distinct directions using an initial segment of derivative orders at each. [Independence at distinct directions](finite-waves-uniform-in-angular-collisions.md#angular-derivatives-at-a-single-incidence)

## A fixed physical observation aperture

In (1) the error may be measured on any fixed open aperture \(\Gamma\subset S^{n-1}\) containing one of the escaping specular directions for \(d_0\). The same aperture and tolerance work on a neighborhood of \(d_0\), with constants allowed to depend on \(\Gamma\). More generally all the several-illumination conclusions hold with \(L^2(\Gamma)\) measurement error if, for each \(d\in A\), an open patch of its strictly reflected directions in \(\Gamma\) has outgoing lines missing a closed ball enclosing \(H\) in its interior. The ball can depend on \(d\). In particular an aperture containing \(d_0\) contains an admissible observation patch near \(d_0\) by the near-tangent construction. The proof uses the measured directions in their physical coordinates at infinity.

For each of the finitely many patches in the proof, place its test supports inside an open cap \(U_q\Subset V_q\Subset\Gamma\) whose closure remains in the admissible patch. Select a small fixed \(\epsilon>0\) and \(N=\lfloor\epsilon k\rfloor\). The spherical polynomial
\[
   g_{q,N}(\omega)=
     \frac{\displaystyle\int_{V_q} ((1+\omega\cdot\theta)/2)^N\,d\theta}
          {\displaystyle\int_{S^{n-1}} ((1+\omega\cdot\theta)/2)^N\,d\theta}
\]
has degree at most \(N\), since the denominator is constant by rotation invariance. It lies between zero and one. The denominator is at least \(c N^{-(n-1)/2}\) by integrating over angles of size \(N^{-1/2}\). Positive angular separation thus gives \(1-g_{q,N}=O(e^{-a k})\) on \(U_q\) and \(g_{q,N}=O(e^{-a k})\) on \(\Gamma^c\) for some \(a>0\). Define \(L_{q,k}f=P_{q,k}(g_{q,N} T_{q,k}f)\). In the proof of (4) the oscillatory test \(v\) supported in \(U_q\) satisfies \(\|g_{q,N}P_{q,k}v-v\|_2=O(k^{-M})\) for every \(M\), since \(P_{q,k}v-v\) does. The same pairing proves \(\max_q\|L_{q,k}F_O[I]\|_2\ge\eta_\Gamma\|I\|_{L^2(Q)}\) for some fixed \(\eta_\Gamma>0\). The one-column proof has just one test and one center.

Write \(\widetilde P_{q,k}\) for the band widened by \(N\) degrees at both ends. Multiplication by \(g_{q,N}\) couples degrees whose difference is at most \(N\). Indeed a product of a spherical harmonic of degree \(j\) and a polynomial of degree \(N\) is orthogonal to all harmonics above \(j+N\), and multiplication by this real polynomial is self-adjoint. Thus \(\|L_{q,k}f\|_2\le\|\widetilde P_{q,k}T_{q,k}f\|_2\). Choose \(\epsilon\) small enough that the widened band still has a fixed positive margin above \(kr\) on the whole corresponding shell. Write \(X_D(r)=\|u_D^s[I](z_q+r\,\cdot)\|_2\). On every such radius the exact outgoing expansion gives both estimates
\[
    \|\widetilde P_{q,k}T_{q,k}F_D[I]\|_2\le C e^{-b k}X_D(r),
    \qquad \|F_D[I]\|_2\le C X_D(r).
\]
The first is the evanescent Hankel bound. For the second, Nicholson's integral shows that \(|H_\nu^{(1)}(x)|\) increases with \(\nu\ge0\) for \(x>0\). The fixed-order asymptotic gives \(\sqrt k\,|H_0^{(1)}(kr)|\ge c>0\) uniformly on this radial interval. [DLMF, Nicholson's integral](https://dlmf.nist.gov/10.9.E30) · [DLMF, fixed-order Hankel expansion](https://dlmf.nist.gov/10.17.E5)

The full-sphere bound on \(F_O[I]\) is polynomial times \(\|I\|_{L^2(Q)}\) uniformly. This also follows directly from the reciprocal integral by interior Helmholtz estimates for \(I\) on \(\partial O\) and the polynomial conormal bound for the reversed plane waves. Choose \(q\) attaining the localized reference lower bound. Splitting the measured difference inside and outside \(\Gamma\), using the exponential tail of \(g_{q,N}\) on the complement, gives at this same radius
\[
  \eta_\Gamma\|I\|_{L^2(Q)}
  \le \|(F_O-F_D)[I]\|_{L^2(\Gamma)}
       + C e^{-a'k}\|I\|_{L^2(Q)}
       + C(e^{-ak}+e^{-bk})X_D(r)
\]
for some \(0<a'<a\). Here the unmeasured rival contribution is bounded by \(C e^{-ak}\|F_D[I]\|_2\le C e^{-ak}X_D(r)\) before any squaring or radial integration. A relative aperture error at most \(\eta_\Gamma/2\) therefore gives the exponential lower bound on every radius of the selected shell. Integration proves (6), and the separation estimate gives the fixed per-column tolerances in (1) and (2). For smooth star-shaped rivals in \(H\) this yields a fixed positive one-column gap measured on \(\Gamma\) itself.
