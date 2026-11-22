# One nonaxial wave identifies a three-dimensional body of revolution of unknown axis

**Theorem.** A bounded admissible \(C^2\) three-dimensional body of revolution with connected exterior and an axis nonparallel to the prescribed plane wave is identified among all admissible bodies of revolution from the full complex far pattern of that one wave at any positive frequency. The axis, meridian, topology and size of the competitor are unrestricted. Both homogeneous acoustical boundary conditions are covered, even if the type is unknown. A ball admits many axes and is identified as a solid.

Use [the axis position and puncture theorem](unknown-axis-one-wave.md): if two generating nonparallel nonaxial axes existed they would meet at a genuine single puncture \(c\). Center there, set \(k=1\), and denote the candidate axes by \(a,b\). Their linear meridional reflection planes through \(d\) preserve the centered total field. The known harmonic bound at this common center is \(\|\Pi_n F\|_2\le C^{n+1}/(n!)^{1+\delta}\) for some \(\delta\ge1/3\); the proof works even when the two axes and \(d\) do not lie in the same plane. Below we show that the \(b\)-generator must then be a centered ball. Parallel generating lines and an axial generator are treated at the end.

## Experiment 1. The extra azimuthal factorial of the first axis

In complex spherical-harmonic coordinates around \(a\), the centered measured coefficients obey the independent estimate
\[
       |F_{nm}|\le \frac{C^{n+1}}{n!\,|m|!},\qquad |m|\le n .
 \tag{1}
\]
Indeed the azimuth-\(m\) incident wave on a fixed ball containing the first generator has its \(C^1\) norm bounded by \(C_1^{|m|+1}/|m|!\). One proof uses the integral projecting the rotated incident plane wave onto character \(m\): write its transverse exponential as a product of two power series in \(e^{i\phi}\) and \(e^{-i\phi}\), with bounded arguments on compact sets. The Fourier condition requires a Taylor index at least \(|m|\); the linear normal-derivative factor, when needed, shifts the index by at most one, absorbed in the exponential constant. The outgoing exterior solution operator at this fixed body bounds the resulting Cauchy data on an enclosing sphere by the same quantity in any fixed trace norm there. Rotation invariance implies that this scattered solution has precisely azimuthal character \(m\). The physical Green formula for its far field has observation factors \(e^{-i\omega\cdot y}\) and that exponential times a linear form in \(\omega\). Their round degree-\(n\) projection norm is \(O(C_2^{n+1}/n!)\) uniformly on the compact enclosing source sphere (and after any finitely many needed source derivatives), by Taylor expansion and orthogonality against lower degrees. Multiplying these two estimates and using \(|m|\le n\) gives (1). It applies to both physical wall types.

Let \(R=|x|\) on the physical positive sheet and write \(x=r\omega\), \(r\in\mathbb C^*\), \(\omega\cdot\omega=1\), on its complexified cover. Write \(U_\sigma=e^{\sigma i r d\cdot\omega}+r^{-1}e^{\sigma ir}A_\sigma(r,\omega)\), \(\sigma=+1,-1\) for the physical total field and its real-slice conjugate. The earlier superfactorial \(1+\delta\) estimate, the elementary spherical-Hankel recurrence, and homogeneous harmonic polynomial continuation give holomorphy on \(\mathbb C^*\times\{\omega\cdot\omega=1\}\). On each compact radial set the amplitudes and their fixed angular/radial derivatives have logarithmic positive part \(O_K((1+|\omega|)^3)\), by summing the remaining factorial of power at least \(1/3\). This bound also holds uniformly on \(|r|\ge r_*\) for each sufficiently large fixed \(r_*\) for the normalized amplitudes and first derivatives. Explicitly the normalized Hankel \(i^{n+1}r e^{-ir}h_n^{(1)}(r)\) has modulus at most \(C_L(6/L)^n n!\) for \(|r|\ge L\), by its three-term recurrence and the product \(\prod_{j=1}^n[1+(2j+1)/L]\). The same is true for incoming modes and for normalized radial derivatives on \(|r|\ge2L\) by Cauchy. Angular homogeneous polynomial bounds cost \(C^n(1+|\omega|)^n\). These estimates also justify local normal convergence away from \(r=0\).

On the special angular domain \(|a\cdot\omega|\le1\) one has the stronger far estimate
\[
 |A_\sigma|+|(\partial_r A_\sigma)_\omega|+
      |\nabla_{\mathrm{ang}} A_\sigma|\le C e^{C(1+|\omega|)},\qquad |r|\ge r_*.
 \tag{2}
\]
Here any fixed tangential derivative whose coefficients grow polynomially in \(\omega\) is allowed. In the \(a\)-axis coordinates \(v=a\cdot\omega,\ w_\pm=\omega_1\pm i\omega_2\), the round mode is a constant times \(w_{\operatorname{sgn}m}^{|m|}P_n^{(|m|)}(v)\). The \(L^2\) normalization contains \(\sqrt{(n-|m|)!/(n+|m|)!}\), whose product with \(|m|!\) is at most one. The Cauchy estimate \(|P_n^{(|m|)}(v)|\le |m|!C^n\) on \(|v|\le2\) follows from the Legendre polynomial bound on \(|v|\le3\). Thus the ambient angular extension in these coordinates and its first derivatives are bounded by \(C^n(1+|\omega|)^{|m|}\). Combining (1) with the normalized Hankel estimate and taking \(L\) sufficiently large absorbs the \(n\)-exponential by a geometric sum, leaving the \(|m|!\) sum and proving (2). In particular the normalized Cartesian gradient error has size \(C|r|^{-1}e^{C(1+|\omega|)}\), allowing extra fixed angular polynomial factors. At bounded complex \(\omega\), the physical compact layer moreover gives a convergent expansion of the normalized outgoing/incoming amplitudes in \(1/r\), with all fixed derivatives and \(A_\sigma\to F_\sigma\). Indeed its source distance is \(r-\omega\cdot x'+O(1/r)\) with the remainder analytic in \(1/r\), uniformly for bounded \(\omega\) and compact real sources.

**What worked.** The first generator supplies an angular tube of linear exponential growth in the second generator's otherwise order-three continuation. No estimate on the unmeasured radial profile of either body is used.

## Experiment 2. The full orbit gives a meridian differential equation for every azimuth

Write \(\beta=b\cdot\omega,\ \tau=d\cdot\omega,\ z=r\beta\), and define
\[
 T_\sigma=\omega\cdot\nabla_xU_\sigma,\qquad B_\sigma=b\cdot\nabla_xU_\sigma .
\]
Both can be regarded as single-valued holomorphic functions of \((r,\beta,\tau)\) on \(\mathbb C^*\times\mathbb C^2\). Indeed \(b,d\) are independent, and projection of the complex quadric to their two linear coordinates is a finite quadratic map. Its two lifts differ by reflection in \(\mathrm{span}(b,d)\), preserving the physical \(b\)-obstacle, incidence and hence field. The projected scalar quantities are invariant under this reflection too. The even Taylor expansion in the remaining transverse variable gives a holomorphic descent across the branch conic; alternatively use the invariant part of the entire angular expansion in the two lifts. For fixed \(\tau\) both lifts satisfy \(|\omega|\le C_\tau(1+|\beta|)\), using their quadratic equation. Similar descent applies to \(U_\sigma\) alone.

Off the \(b\)-axis a physical meridian of the \(b\)-generator imposes on its full orbit the identity
\[
   B_\sigma(r,\beta,\tau)\,dr-T_\sigma(r,\beta,\tau)\,dz=0
   \quad\hbox{for all complex \(\tau\)}. \tag{3}
\]
On a regular profile parametrization this says \(\nabla U_\sigma\) is tangent to the wall graph in the two invariant coordinates \(r,z\). The azimuthal component of the gradient need not vanish. Real rotations of the wall first give (3) for every real orbital \(\tau\) in a nonempty interval; the identity theorem then gives every complex \(\tau\). The one-point continuation agrees with the physical generating field everywhere in its punctured connected exterior and up to ordinary wall patches. The soft analogue of (3) is simply \(U_\sigma=0\) for all orbital \(\tau\).

The physical hard subarc lies on a global analytic curve in \((r,\beta)\). Data giving such a divisor with a nonzero far anchor are as follows. Put \(\mu=b\cdot d\).

* If \(\mu\ne0\), choose distinct fixed nonzero \(\tau_j=1-ij\varepsilon,\ j=1,2,\ \varepsilon>0\). Use
\[
 P=e^{-ir(\tau_1+\tau_2)}
  \big[B_+(r,\beta,\tau_1)T_+(r,\beta,\tau_2)
       -B_+(r,\beta,\tau_2)T_+(r,\beta,\tau_1)\big].
\]
On the physical far sector \(|\arg r|\le\pi/3\), and bounded \(\beta\), both outgoing incident waves dominate exponentially since \(\Re[i r(\tau_j-1)]\ge j\varepsilon |r|/2\). Thus \(P\to-\mu(\tau_2-\tau_1)\ne0\).
* If \(\mu=0\), choose a real anchor \(\beta_0\ne0\) sufficiently close to zero and one fixed \(\tau=1-i\varepsilon\) sufficiently close to one. Both angular lifts near \((\beta_0,\tau)\) are close to the forward point when these constants are small, so \(F_-\ne0\) by the strict forward optical identity. Use \(P=r e^{-ir(\tau-1)}(B_+T_--B_-T_+)\) at that \(\tau\). At the anchor, the outgoing incident part dominates and the incoming scattered part dominates. Their leading determinant after normalization is a nonzero constant times \(\beta_0 \tau F_-(\beta_0,\tau)\). The incoming incident part has no \(b\) derivative. Thus again \(P(r,\beta_0)\) stays uniformly away from zero on the far sector.
* For a soft \(b\)-wall use \(P=e^{-ir\tau}U_+(r,\beta,\tau)\) at \(\tau=1-i\varepsilon\); the far anchor tends to one.

Each divisor has compact radial angular order at most three by Experiment 1 and far log upper bound \(C(|r|+(1+|\beta|)^3)\), including the normalizations. Pick any regular subarc of the reduced irreducible component \(C\) containing a real proposed hard wall. On the normalization of \(C\), (3) holds for every fixed \(\tau\) by analytic continuation of holomorphic one-forms from that real subarc. By analyticity in \(\tau\) it is also available when a holomorphic \(\tau(\beta)\) is selected pointwise. If \(T_\sigma\ne0\), the identity determines the regular ODE graph \(dz/dr=B_\sigma/T_\sigma\) even at a putative ramification point, by the usual holomorphic flow box. It stays on \(C\) under finite continuation with nonzero denominator in a compact chart, by uniqueness and closedness. We can omit constant-\(r\) components and constant-\(z\) components in the following analytic exclusion; they already give respectively a spherical and a planar physical patch. In the soft case only constant-\(r\) components need to be omitted.

**What worked.** The same profile slope must fit arbitrary complex observation azimuths on a full orbit. For nonzero axial incidence component, two choices already contradict all bounded angular limits at infinite radius.

## Experiment 3. Bounded angular limits at transverse incidence give only a plane

For \(\mu\ne0\) or soft walls Experiment 2 excludes all bounded \(\beta\) at \(|r|\to\infty,\ |\arg r|\le\pi/3\). For hard walls at \(\mu=0\), suppose a sequence on \(C\) has \(|\beta|\le K\) in that sector. Select any one sufficiently far starting point \((r_1,z_1)\). At \(\tau=1-i\varepsilon\) the incident \(b\)-derivative vanishes exactly and the \(T_+\) denominator is exponentially dominated by its nonzero incident derivative \(i\tau e^{ir\tau}\). Thus \(|dz/dr|\le Ce^{-c|r|}\) on the complex ray \(r=v r_1,\ v\ge1\), while \(|z/r|\le2(K+1)\). Integrating and using the ODE rule improves the impact bound and gives continuation over the entire ray, with \(z=Y+O(e^{-c'|r|})\) for a finite complex \(Y\), depending on the chosen initial point. No bound on \(Y\) uniform in the sequence is needed.

On that same ray use (3) for the incoming field at this fixed \(\tau\). Its normalized \(r e^{ir}T_-\) remains bounded owing to incoming scattered dominance. Hence \(r e^{ir}B_-(r,z/r,\tau)\) is exponentially small, as is \(r e^{ir}B_-(r,Y/r,\tau)\): replacing \(z\) by \(Y\) costs exponentially little by the compact-direction derivative bounds. The incident \(b\)-derivative vanishes exactly. The latter normalized quantity is holomorphic in \(1/r\) at zero by the convergent three-dimensional physical kernel at fixed \(Y,\tau\), so it vanishes identically near zero. For clarity the angular lift at \(\beta=0,\tau=1-i\varepsilon\) is regular since \(1-\tau^2\ne0\). Also \(r e^{ir}T_-\to -iF_-(0,\tau)\ne0\) there by the choice of \(\varepsilon\). The incoming profile ODE therefore has the exact constant solution \(z=Y\) throughout a tail of the ray. Its slope has \(z\)-derivative \(O(1/|r|)\) uniformly on a neighborhood of \(Y\): the normalized scattering amplitudes and angular derivatives are bounded, \(\partial_z=r^{-1}\partial_\beta\), and the normalized incoming incident factor in \(T_-\) is exponentially small and independent of \(z\) at fixed \(\tau\). For the difference \(z-Y\), the ODE is \((z-Y)'=O(1/|r|)(z-Y)\). Any nonzero solution on the ray has a polynomial lower bound in magnitude upon integrating its logarithmic derivative, contradicting the exponential closeness. Thus \(z\equiv Y\) on \(C\); the physical patch is a plane perpendicular to \(b\).

**What worked.** The convergent inverse-radius expansion turns exponential approach into an exact plane solution for the opposite slope. The opposite slope then has too small a derivative to support a distinct exponentially close trajectory. Only the nonzero forward value of the physical pattern is needed.

## Experiment 4. Transport large angular coordinates using the other axis

We have shown for each nonconstant, nonplanar meridian component under consideration that \(|\beta|\to\infty\) uniformly on its distant fibers in the tilted strip \(\pi/8<\arg r<\pi/4\). Choose coordinates around axis \(a\) with \(b=(h,0,t)\), \(h>0\). On the \(b\)-latitude choose the additional condition \(a\cdot\omega=0\), so that
\[
 \omega=(\beta/h,\ \pm i(\beta/h)\sqrt{1-h^2/\beta^2},\ 0),\qquad
 \tau(\beta)=d\cdot\omega=\lambda\beta+O(1/\beta),
\quad \tau'=\lambda+O(1/\beta^2).
\]
Keep one choice of the sign and the determination of the square root near infinity. The fixed \(\lambda=(d_1\pm i d_2)/h\ne0\) because incidence is nonaxial for \(a\). This chart has \(|\omega|\le C(1+|\beta|)\), and its special first-axis latitude gives (2). Write \(\zeta=r(\tau(\beta)-1)\). We claim uniformly along those far roots that
\[
             |\Im\zeta|\le M(1+|\beta|). \tag{4}
\]
For soft data both total fields vanish on this chosen lift, so \(e^{|\Im\zeta|}\le C|r|^{-1}\exp(C(1+|\beta|))\) proves it directly.

For hard data suppose the claim failed at arbitrarily far roots \((r_0,\beta_*)\) for a fixed sufficiently large \(M\). Choose \(\sigma\) with \(|e^{\sigma i\zeta}|=e^{|\Im\zeta|}\) initially. While \(\beta\) stays large and \(|\beta|\le C_0|\beta_*|\), moving \(\zeta\) horizontally keeps this exponential at its initial value, so (2) gives
\[
 e^{-\sigma i r\tau}T_\sigma=\sigma i\tau+O(|r|^{-1}e^{C(1+|\beta|)-|\Im\zeta|}),\qquad
 e^{-\sigma i r\tau}B_\sigma=\sigma i\mu+O(|r|^{-1}e^{C(1+|\beta|)-|\Im\zeta|}).
\]
In particular \(T_\sigma\ne0,\ dz/dr=O(1/|\beta|)\). Differentiating the **actual** phase along this meridian slope gives
\[
 \frac{d\zeta}{dr}
 =\tau-1+\tau'(dz/dr-\beta)
 =-1+O(1/|\beta|),
\]
since \(\tau-\beta\tau'=O(1/\beta)\). Thus \(dr/d\zeta=-1+O(1/|\beta|)\). There is no use of a physical tangent approximation off the meridian: the sampling lift moves in azimuth while the slope itself is determined only by \(r,z\) and (3).

Move \(\zeta=\zeta_0-v,\ 0\le v\le c_0|\zeta_0|\), with \(c_0\) small fixed. Bootstrap \(|r-r_0-v|\le v/4,\ |\arg r|\le\pi/3\); these imply \(|r|\asymp |r_0|+v\). The inverse of \(\tau(\beta)=1+\zeta/r\) on its large branch stays regular and ensures \(|\beta|\asymp |\zeta_0|/|r|\), between a large multiple of \(1\) (choose \(c_0\) small) and a fixed multiple of \(|\beta_*|\). Choosing \(M\) after these constants, the slope bound improves to \(|dr/dv-1|<1/5\), and keeps \(r\) strictly in the required sector. Both \(r,z\) stay in a compact chart on every finite part of the segment, with nonvanishing ODE denominator, proving continuation over the whole segment. At the endpoint \(|r|\asymp c_0|\zeta_0|\to\infty\) and \(\beta\) lies in a bounded annulus. Experiment 2 or 3 contradicts this for the chosen component. This proves (4).

**What worked.** Restricting a complex test orbit of the second candidate to a latitude of the first restores linear angular type. The order-one correction to \(\tau(\beta)-1\) then forces essentially unit meridian radial velocity as the horizontal phase varies.

## Experiment 5. Higher-order traces, curvature, and the unknown axis

Let \(\beta_0\) be the anchor of Experiment 2 and \(Z=\{r:P(r,\beta_0)=0\}\), a discrete subset of \(\mathbb C^*\), missing the far strip. A nonvertical irreducible meridian component has holomorphic traces \(S_p(r)=\sum_{\beta\in C_r}(\beta-\beta_0)^{-p}\) off \(Z\) for integers \(p>3\). The finite-order version of [the local angular trace argument](soft-disk-angular-fibers.md) applies: the angular count on a compact radial set is \(O_K(1+D^3)\) up to angular radius \(D\ge1\), by the normalized Jensen bound. Rescale \(\beta-\beta_0=Dv\). The mass of the divisor current in a compact radial chart times \(|v|\le2\) is \(O_K(D^3)\), by Poincaré–Lelong on the normalized holomorphic divisor \(P(r,\beta)/P(r,\beta_0)\), the local upper bound \(O_K(D^3)\) for its positive log and its normalization one at \(v=0\) (submean on a larger \(v\)-disk gives the same integrated negative-log bound). A smooth radial cutoff in \(|v|\le2\) thus costs \(O_K(D^{3-p})\) in the current integration-by-parts proof of holomorphy. The same dyadic angular count gives local uniform summability and continuity. Multiplicities are the positive analytic slice multiplicities.

On the tilted far strip, the anchor and order-three growth give the sharper count \(O(|r|+D^3)\) for roots in \(|\beta-\beta_0|\le D,\ D\ge1\). By uniform escape and (4), the arguments of the terms in
\[
 T(r)=(\lambda r)^{-6} S_6(r)=
          \sum_{\beta\in C_r} [\lambda r(\beta-\beta_0)]^{-6}
\]
are uniformly \(o(1)\) modulo \(2\pi\), since \(\zeta=r(\lambda\beta-1+O(1/\beta))\) and \(|\Im[\lambda r(\beta-\beta_0)]|/|\lambda r(\beta-\beta_0)|\le O(1/|r|)+o(1)\). The absolute sum is \(O(|r|^{-5})\) by the angular count and separation from the anchor. Unless \(T\equiv0\), positivity of its real part gives a holomorphic logarithm with \(\arg T=o(1)\). The fixed-disk harmonic gradient estimate in the log-radius strip then yields \(|d\log|T|/d\log|r||=o(1)\) on its midline, contrary to the power decay. Hence \(T=0\) and every far fiber is empty by strict positivity of any summand. All even traces of degree at least six then vanish on the connected complement of \(Z\). The meromorphic angular generator
\[
 \sum_{\beta\in C_r}
 \frac{(\beta-\beta_0)^{-6}}
 {1-v(\beta-\beta_0)^{-2}}
\]
has these traces as Taylor coefficients. All terms at any pole \(v=(\beta-\beta_0)^2\) have the same nonzero residue up to their positive multiplicities, so all fibers are empty off \(Z\). The open mapping theorem contradicts nonconstant radial projection. Every physical ordinary meridian arc of a hard \(b\)-generator is consequently locally on a centered sphere or on a plane perpendicular to \(b\); the soft case gives only centered spheres.

A physical spherical patch forces its homogeneous boundary condition on that entire sphere by angular analyticity. Two different radii are impossible for the same physical type: integrating each spherical radial ODE between the two homogeneous endpoints forces all sufficiently high modes to vanish, contrary to the nonzero regular high-degree incident plane-wave components and outgoing/regular Wronskian. Thus at most one spherical radius occurs. Every relatively open wall patch with nonzero second fundamental form contains a spherical subpatch: choose away from the puncture and axis, then use the locally finite regular curve charts of the nontrivial divisor above; a planar meridian only produces a flat wall. Hence by density every nonzero-curvature wall point lies on that one sphere and the walls coincide locally there. This part of each compact connected component is closed too, since the sphere's curvature has fixed positive norm. Each such component has a nonzero-curvature point, as a compact hypersurface cannot everywhere have zero second fundamental form. It follows that the \(b\)-generator is the whole centered solid ball. This includes arbitrary numbers of components at the outset.

Its column is zonal about the centered incidence axis. The [measured zonal symmetry theorem](zonal-data.md) therefore forces any other nonaxial generating body to be a ball too, because its infinitesimal rotations about the incidence direction and its own nonparallel direction generate all rotations about the body's centroid. The puncture fixes their common center. The [common-axis high azimuthal mode comparison](hard-nonaxial-common-axis.md) identifies their radius and homogeneous type by taking any common nonaxial axis. If the two original generating directions were parallel, [the measured offset theorem](unknown-axis-one-wave.md) first identifies the common affine axis and then the same common-axis result applies directly.

If a potential rival has only an axis parallel to \(d\), its translated measured column is zonal; the original nonaxial body is then also a ball by the same rotation-symmetry argument. For completeness the concentric-level conclusion of the three-dimensional ball angular proofs also compares an axial rival of *opposite* boundary type with a true ball. For a soft rival, apply the zero-curve part of [the soft ball angular trace proof](soft-disk-angular-fibers.md) to the true hard ball field. For a hard rival, apply the hard meridian slope and trace proof as in [the axial-spheroid argument, Experiments 2–3](hard-axial-spheroid-all-k.md) to the true soft ball field, with \(r=R\), hence the simpler large-angle slope of [the circular proof, Section 5](hard-even-angular-fibers.md). Neither argument up to the constant-radius conclusion uses the boundary type of the original ball. Their inputs are the zonal field, spherical outgoing partial waves of double-factorial degree decay, angular holomorphy and uniform normalized linear-exponential bounds, plus the nonzero forward amplitude for the soft test or its strictly nonreal value for hard forward exclusion in three dimensions. Both classical spherical scatterers have exactly those properties (replace the ratios of Bessel/Hankel derivatives by their value ratios for soft balls, or conversely; both decay as \(C^{n+1}/(n!)^2\)). The sphere proof's reduction from transverse meridians or radial extrema to full centered wall levels is likewise geometric. At any distinct two radii, a Dirichlet trace at one and Neumann trace at the other still kill both endpoint terms in the identical high-mode shell energy argument, contradicting the regular incident coefficients as before. At equal radii both traces would vanish, contradicting Cauchy uniqueness. Thus the opposite physical type cannot occur in the axial-only alternative either.

**What worked.** A finite global angular order suffices for analytic trace propagation; only the large-\(\beta\) special latitude needs the stronger linear type. The choice of a competing homogeneous type affects the local wall condition, while the actual known ball fields provide either set of analytic and far estimates in the axial exception.
