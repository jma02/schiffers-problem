# The complete one-wave column from Gaussian receivers on grazing lines

At one prescribed \(k>0\) and incident direction \(d\), take a bounded Lipschitz domain \(P\subset d^\perp\). Lines through \(y\in\partial P\) parallel to \(d\) form the measurement geometry. For \(P\) the transverse projection of a smooth strictly convex obstacle \(D\), they are exactly its grazing lines, and every one misses any strictly nested inner obstacle. Two equivalent arrangements recover the full measured angular pattern \(f\):

* Set the Gaussian angular center equal to \(d\), choose one waist \(y+z(y)d\) on each line, and vary its positive angular parameter \(\tau\) in any nonempty open interval. In particular every waist can be the actual point of tangency on the boundary.
* Fix **any one** \(\tau>0\), keep the same angular center, and slide the waist on each grazing line over any nonempty open depth interval. The intervals may depend on the line and can be arbitrarily short.

The receivers differ only in postprocessing the original measured far-field column. For two unequal columns, a single fixed grazing line separates them at all but a locally finite set of permitted widths in the first arrangement, or waist depths in the second. Conversely, if the physical columns match, every such reading agrees. This equivalence alone cannot establish that two a priori candidates have different columns. A fixed-frequency eccentric physical example in which the actual tangent reading does differ by a certified amount is given separately. [Triple-resonance tangent test](soft-gaussian-shell-angle-at-a-triple.md)

## 1. Proof by latitude and transverse Dirichlet uniqueness

Write the unnormalized Gaussian reading
\[
 {\cal J}_f(y,z,\tau)
 =\int_{S^{n-1}}f(\omega)
       \exp\{\tau d\cdot\omega+ik\omega\cdot(y+zd)\}\,dS_\omega.
\]
The positive normalization of the von Mises–Fisher angular density is independent of \(y,z\). For \(t\in(-1,1)\) set \(s=\sqrt{1-t^2}\) and define a transverse Herglotz field by
\[
 V_t(y)=\int_{S^{n-2}\subset d^\perp}f(td+su)e^{iksu\cdot y}\,dS(u).
\]
In dimension two the equatorial sphere consists of the two points with counting measure. Decomposing the sphere into latitudes gives
\[
 {\cal J}_f(y,z,\tau)=\int_{-1}^1 e^{(\tau+ikz)t}s^{\,n-3}V_t(y)\,dt .
\]
For \(f\in L^2(S^{n-1})\) the integrand before the exponential is in \(L^1(dt)\) for each \(y\), by Fubini and Cauchy–Schwarz. Its transform is entire in \(\tau+ikz\). Vanishing throughout either indicated interval forces this one-dimensional transform to vanish identically. Fourier uniqueness gives \(V_t(y)=0\) for almost every \(t\) at that \(y\). Taking a countable dense collection of \(y\in\partial P\) and using continuity in \(y\) gives this conclusion throughout \(\partial P\) for a common full-measure set of latitudes.

For almost every such \(t\), the transverse energy \(k^2(1-t^2)\) is not a Dirichlet eigenvalue of the bounded domain \(P\). The function \(V_t\) is entire in \(y\), satisfies \((\Delta_{d^\perp}+k^2(1-t^2))V_t=0\), and has zero trace on \(\partial P\). Dirichlet uniqueness gives \(V_t=0\) in \(P\), and continuation gives \(V_t=0\) in \(d^\perp\). Injectivity of the Fourier transform on finite measures on the equatorial sphere proves \(f(td+su)=0\) for almost every \(u\). Hence \(f=0\) almost everywhere. This proves the asserted equality test without analyticity of \(f\). With exact continuous data, recovery proceeds by the indicated transform inversion, transverse boundary solve, continuation, and Fourier inversion, in that order. [Herglotz solutions in acoustic scattering](https://library2.msri.org/books/Book47/files/colton.pdf)

If \(n\ge3\) and \(\partial P\) is a connected real-analytic hypersurface of \(d^\perp\), any nonempty relatively open observer patch on it suffices. At almost every latitude \(V_t\) is real analytic on this hypersurface, and its zero trace on the patch extends throughout it. No analyticity of the waist height \(z(y)\) is needed for this implication. In the plane one should use both endpoints of the transverse interval. For any nonzero \(f\), the proof gives a single \(y\) in the chosen aperture for which the entire depth/width transform is nonzero, and its zeros on each real parameter interval are isolated. The origin and the reference direction used to place the silhouette remain fixed during the scan.

For an explicit physical obstruction to checking just one line, take two identical Dirichlet balls tangent to the same line from opposite sides, with centers reflected through a hyperplane containing that line and \(d\). The actual incident wave is invariant under that reflection; the far patterns differ by the nonconstant translation phase transverse to \(d\). The centered ball has nonzero far amplitude on an open angular set, so their columns are distinct. Every width, every waist and both axial orientations on that line give equal readings by reflection. These two balls are not nested. They demonstrate that one arbitrarily prescribed tangent line can erase a genuine one-plane-wave difference.

## 2. Quantitative latitude estimate and a finite-width control

In \(n=3\), suppose \(P\) is a disk of radius \(R\). For \(y=R(\cos\beta,\sin\beta)\) and \(f(td+su(\varphi))=\sum_{m\in\mathbb Z}f_m(t)e^{im\varphi}\), the Jacobi–Anger expansion gives
\[
 V_t(y)=2\pi\sum_m i^m J_m(kRs)f_m(t)e^{im\beta}.
\]
At one fixed width, Plancherel in depth and Parseval in \(\beta\) give the exact identity
\[
 \int_{\mathbb R}\int_0^{2\pi}|{\cal J}_f(y,z,\tau)|^2
                 \frac{d\beta}{2\pi}\,dz
   =\frac{(2\pi)^3}{k}\int_{-1}^1e^{2\tau t}
       \sum_m |J_m(kR\sqrt{1-t^2})|^2|f_m(t)|^2\,dt .
\]
On any compact latitude range keeping the indicated Bessel factors nonzero for \(|m|\le L\), the minimum of \(e^{2\tau t}|J_m|^2\) quantitatively controls the energy in those transverse modes from below. For a nonzero fixed finite-dimensional pattern space, this positive observation form restricts to a positive-definite Gram matrix. Its least eigenvalue gives a directly testable spectral angle. For unrestricted normalized analytic patterns there is no positive uniform lower constant even when all depths and impact angles are observed: take a single transverse harmonic \(f_m(t)e^{im\varphi}\) proportional to \((\omega_1+i\omega_2)^m\). The power series bounds \(\sup_{|x|\le kR}|J_m(x)|\le (kR/2)^m e^{(kR)^2/4}/m!\). These general angular countertests are not asserted to be actual obstacle differences.

A finite list of widths and waist depths can miss a nonzero analytic angular pattern even while all tangent points on a spherical footprint are used. Choose \(z\) constant in each setting and take a zonal polynomial \(f(t)\). Rotational symmetry makes every reading independent of the impact angle \(\beta\), so finitely many complex linear equations on \(f\) have a nonzero polynomial solution. This is a receiver control, without a claim of physical plane-wave realizability.

## 3. A finite tangent design for shell eigenspaces

Let \(m\) independent shell-conormal angular patterns and the two real physical conormal patterns be independent as functions on \(S^{n-1}\). Real independence implies complex independence because each real density's pattern is fixed by \(f(\omega)\mapsto\overline{f(-\omega)}\). The preceding injectivity gives a family of evaluations on \((y,z)\) at any fixed width, or on \((y,\tau)\) at fixed waist placements, separating their span. At most \(m+2\) settings have a complex evaluation matrix of full column rank: keep adding a row outside the span of previous rows until complete. Using the receiver and its oppositely oriented partner on the **same grazing line and at the same waist** extracts the two real physical patterns from the one incident measurement. Indeed for the raw reading above one has \(\overline{{\cal J}_{f}(-d;p,\tau)}={\cal J}_{\overline{f(-\,\cdot)}}(d;p,\tau)\) with the physical point \(p\) fixed. The resulting real signature matrix has full column rank, so both physical quadratures have a positive spectral angle to every putative shell conormal. If some shell patterns vanish identically or are dependent, first use a basis of their angular image. The positive Gram matrix in the disk example gives another way to select well-conditioned finite designs. [Explicit physical shell at a triple](soft-gaussian-shell-angle-at-a-triple.md)

For jointly analytic finite-dimensional physical model families, the previous normalized-pattern compactification applies with this restricted instrument family. For example fix a known analytic transverse footprint, a compact analytic \(p\)-parameter rival family, one fixed reference and one fixed width. On any connected analytic open silhouette patch times a waist-depth interval (or both planar endpoints treated as available separately), grazing instruments distinguish every nonzero pattern by the argument above. In \(n\ge3\), \(p+1\) suitably selected such settings on a connected analytic patch compare the full \(L^2\) norm to the largest sampled reading with a positive uniform lower factor, by applying the earlier normalized-pattern/dimension proof to these analytic evaluations. The uniform lower constants depend on the model; the injectivity above applies also on all resolved limiting patterns. [Finite analytic receivers and norm comparison](one-wave-finite-receivers.md)

**What worked.** Width or depth variation on grazing lines resolves the longitudinal angular latitude by an exact transform. The remaining loss of information at an individual transverse Dirichlet eigenvalue is confined to finitely many latitudes at fixed \(k\). These measure-zero latitudes do not prevent exact reconstruction of a complete measured column.

**Where it stops.** The representation changes the geometry of the measurements; it supplies no separation when the physical columns themselves match. Recovery is ill-conditioned for high transverse harmonics, and finite unconditional sampling of arbitrary angular patterns fails.

## 4. One tangent line works at every sufficiently narrow angular width for analytic data

Actual compact-obstacle far patterns are real analytic in the observation angle. Let a nonzero difference \(f\) have angular vanishing order \(r\ge0\) at the forward observation \(d\). Set \(h=1-t\). Then
\[
 V_{1-h}(y)=\sum_{j\ge0}P_j(y)h^j
\]
near \(h=0\), with polynomial coefficients in the transverse impact point. Indeed write \(F(w)=f(\sqrt{1-|w|^2}d+w)\) in transverse Cartesian coordinates, with first nonzero homogeneous Taylor part \(H_r(w)\). Insert \(F(su)e^{iksu\cdot y}\) in the angular integral. Negating \(u\) removes every odd total degree in \(s\), and \(s^2=2h-h^2\). The first nonzero polynomial \(P_j\) satisfies \(\lceil r/2\rceil\le j\le r\). For the upper bound, the homogeneous \(y\)-degree \(r\) coefficient in \(P_r\) is
\[
  \frac{2^r(ik)^r}{r!}\int_{S^{n-2}}H_r(u)(u\cdot y)^r\,du.
\]
This polynomial is nonzero: the powers \((u\cdot y)^r\) span all homogeneous degree-\(r\) polynomials in \(u\), including the conjugate of \(H_r\). No term of the angular Taylor series of degree \(>r\) enters this \(y\)-degree at order \(h^r\), and lower Taylor terms vanish. The lower bound follows because the expansion starts with order at least \(s^r\).

The transverse Helmholtz equation yields
\[
 \Delta P_j=-2k^2P_{j-1}+k^2P_{j-2},\qquad P_{-1}=P_{-2}=0 .
\]
Thus the first nonzero \(P_j\) is harmonic. It cannot vanish on the whole boundary of the bounded footprint \(P\), by Dirichlet uniqueness at energy zero and analyticity of the polynomial. Choose any \(y\) with \(P_j(y)\ne0\) there, and place its waist at the desired tangency point \(y+zd\). After dividing the Gaussian reading by \(Z(\tau)=\int_{S^{n-1}}e^{\tau d\cdot\omega}dS_\omega\), the ordinary endpoint Laplace asymptotic at \(h=0\) gives
\[
 \frac{{\cal J}_f(y,z,\tau)}{Z(\tau)}
  = e^{ikz}\frac{\Gamma((n-1)/2+j)}
                  {|S^{n-2}|\Gamma((n-1)/2)}P_j(y)\,\tau^{-j}
        +O(\tau^{-j-1}),\qquad \tau\to+\infty .
\]
To check the constant, write \(s^{n-3}=h^{(n-3)/2}(2-h)^{(n-3)/2}\) and integrate the leading power against \(e^{-\tau h}\). The factors \(2^{(n-3)/2}\) and \(e^\tau\) cancel against \(Z\). The part with \(h\) bounded away from zero is exponentially smaller. Therefore **the same physical grazing line and waist separate the two columns for every sufficiently large \(\tau\)**, with a pair-dependent positive lower bound times \(\tau^{-j}\). On a connected analytic silhouette, an open patch contains such a \(y\). For \(r=0\) every line has the same leading \(f(d)\) up to the waist phase.

There is also finite-jet recovery. The first \(M+1\) inverse-width coefficients of the normalized grazing reading over \(\partial P\) determine the angular Taylor jet of \(f\) at \(d\) through order \(M\). At each waist the Laplace expansion is triangular with nonzero diagonal in \(P_0(y),\ldots,P_M(y)\) (the known factor \(e^{ikzt}\) and the geometric power of \(s\) give only lower-order corrections). Successive interior Poisson solves by the displayed recursion recover the polynomials on \(P\). At order \(m\), subtract the angular Taylor terms of degrees below \(m\), already determined. The degree-\(m\) impact coefficient of \(P_m\) now gives the invertible homogeneous moment pairing above, hence \(H_m\), regardless of all higher unknown angular jets. Any unbounded sequence of widths suffices for these exact asymptotic limits. The argument concerns narrowing the **angular** receiver at fixed \(k\); the physical transverse Gaussian waist broadens in this limit. It gives an angular-jet identity and supplies no new localization of a boundary current.
