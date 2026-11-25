# Two skew prolate frames retain every distinction of one physical column

In three dimensions fix the wavenumber \(k>0\) and one incident plane \(e^{ikd\cdot x}\). Each affine frame can be chosen after obtaining the complex outgoing column \(F(\omega,d)\). Its origin \(c\) multiplies this column by \(e^{ikc\cdot(\omega-d)}\). For each azimuthal order \(m\), all its prolate angular functions span the same \(m\)-sector as the round harmonics; the focal lengths may be any positive numbers and can differ between frames. For a given finite \(M\), delete **every** coefficient of order \(|m|\le M\), including all polar degrees \(n\) in each deleted sector. Denote the retained orthogonal projection in the original measurement space by \(H_i\) for frame \(i\).

Take two genuinely skew affine axes (nonparallel, positive separation). There is a constant \(c>0\), depending only on the axes, \(k\), and \(M\), such that
\[
 c\|f\|_{L^2(S^2)}^2\ \le\ \|H_1 f\|^2+\|H_2 f\|^2\ \le\ 2\|f\|^2 . \tag{1}
\]
For fixed nonparallel directions the axes may be separated far enough that \(c>1-\epsilon\) for any prescribed \(\epsilon>0\). This applies to *every* complex \(f\), including the actual difference of any two single-plane-wave columns and its measurement error. Equation (1) requires no obstacle size, symmetry, compactness or scattering bound. It also gives reconstruction by the bounded inverse of \(H_1+H_2\) applied to the sum of both back-transformed retained datasets. Omitting individual coefficients also from the retained sets would require a separate error assessment.

## 1. Two skew low-order sectors have zero intersection

Write \(P_a\) for the low-order projection about the first direction \(a\), \(P_b\) for the second at a common origin, \(\beta=a\cdot b\), \(s=\sqrt{1-\beta^2}>0\), \(n=(a\times b)/s\). Moving each origin along its own axis preserves its low and high subspaces since that modulation is constant on its latitudes. Take the origins at the feet of the common perpendicular. Up to its constant phase, the change of reference is \(M_\tau f=e^{i\tau n\cdot\omega}f\) with real nonzero \(\tau\). Change the orientation of \(n\) or interchange the two sheet signs below when necessary.

Suppose \(f=P_a f\) and \(g=M_\tau f=P_b g\). Use \(x=a\cdot\omega,\ y=b\cdot\omega,\ u=(y-\beta x)/s,\ z=n\cdot\omega\); the two sheets are \(z=\pm\sqrt{1-x^2-u^2}\). On each real \(x\)-latitude, \(f\) is a Laurent polynomial of degrees \(-M,\ldots,M\) in \(w=(u+iz)/\sqrt{1-x^2}\). On almost every fixed \(y\)-latitude, \(g\) is such a polynomial \(G_y\) in \(w_b=((x-\beta y)/s+iz)/\sqrt{1-y^2}\). Either transverse orientation suffices. The equations hold on both sheets almost everywhere by the change of variables, whose Jacobian is nonzero off the real meridional plane.

Fix a good \(y_0\in(-1,1)\), meaning both sheet identities hold for almost every real \(x\) on its permitted interval. Select \(2M+1\) distinct good ordinates \(y_j\), including \(y_0\), sufficiently close to share an open \(x\)-interval inside all their real projected ellipses. Interpolate the \(a\)-Laurent polynomial on one common sheet at these nodes from the values
\[
 e^{-i\tau z_j(x)}G_{y_j}(w_{b,j}(x)).
\]
For real \(x\) in the interval the nodes \(w_j(x)\) are distinct, since their real parts are distinct. Matrix inversion gives meromorphic coefficients in a complex \(x\)-continuation of the chosen square roots. For almost every real \(x\) in the interval the interpolation recovers the original coefficients. In particular evaluation at \(y_0\) on the *opposite* sheet satisfies the original \(g=M_\tau f\) identity there. Identity of these explicit analytic functions extends it. This only uses finitely many real \(y\)-latitudes, so no regularity assumption on \(f\) beyond \(L^2\) is being added.

Continue \(x\) through the upper half-plane to its boundary value at real \(X\gg1\). Each \(z_j^2=1-y_j^2-(x-\beta y_j)^2/s^2\) has its two distinct roots on the real axis. All the positive sheet roots continued from the common real interval have the same imaginary sign at \(X\), as do the negative ones, with
\[
 z_j(X)=\sigma i(X-\beta y_j)/s+O(X^{-1}),\qquad \sigma\in\{-1,1\}.
\]
Choose the starting sheet so that \(|e^{i\tau z_j(X)}|=\exp(|\tau|X/s+O(1))\). Branches of \(\sqrt{1-x^2}\) may be continued along the same path. Isolated interpolation determinant zeros do not prevent the meromorphic identity; for large \(X\) it is regular. In fact the unnormalized \(u_j+i z_j\) equals
\[
 -(\beta+\sigma)X/s+(1+\sigma\beta)y_j/s+O(X^{-1}).
\]
Consequently all the \(w_j\) approach a nonzero common limit, with pairwise separation comparable to \(|y_i-y_j|/X\). The Laurent Vandermonde inverse costs at most a fixed polynomial in \(X\), by its product determinant and bounded entries. In either \(b\)-sheet \(|w_{b,j}|\) and \(|w_{b,j}|^{-1}\) grow at most polynomially (their sheet product is one). Therefore all interpolated coefficients are bounded by a polynomial times \(e^{-|\tau|X/s}\). On the *opposite* sheet at \(y_0\), \(w\) remains bounded away from zero and infinity as \(\beta\ne\pm1\), while \(|e^{i\tau z}|\) now decays exponentially. The polynomial \(G_{y_0}\) must decay exponentially in \(X\) on this branch. Its argument is asymptotic to a nonzero constant times \(X\) or \(X^{-1}\), so a nonzero Laurent polynomial can have only power growth or decay there. Thus \(G_{y_0}=0\). The same holds for almost every \(y_0\), proving the zero intersection.

## 2. Uniform frame bound at fixed skew separation

For fixed \(M,N\) the product \(P_{a,M}P_{b,N}\) is compact. It is block diagonal on the round degree \(l\), with the bounded-size matrix of rotation entries \(d^l_{ij}(\arccos\beta)\) at fixed \(|i|\le M,|j|\le N\). Each is \(O_{i,j,\beta}(l^{-1/2})\): by the symmetries reduce the Wigner formula to a fixed-parameter Jacobi polynomial times fixed sine/cosine factors and a factorial ratio tending to one. Use the interior Jacobi asymptotic at the fixed angle in \((0,\pi)\). [Wigner–Jacobi formula, Appendix F](https://www.giss.nasa.gov/staff/mmishchenko/books/Book3.pdf) · [Jacobi asymptotics](https://dlmf.nist.gov/18.15)

Uniformly approximate \(e^{i\tau n\cdot\omega}\) by spherical polynomials. A polynomial multiplier of degree \(L\) shifts the \(a\)-azimuthal index by at most \(L\). Thus \(P_{a,M} M_p P_{b,M}=P_{a,M}M_p P_{a,M+L}P_{b,M}\) is compact. Norm limits give compactness of the translated low-projection product as well. Its norm \(\eta\) is strictly less than one: compact norm attainment at one for a product of two orthogonal projections would give a unit vector in their intersection. For any two orthogonal projections \(P,Q\), \(\|P+Q\|\le1+\|PQ\|\), by applying the block matrix \(AA^*\) for \(A h=(Ph,Qh)\) on the two projection ranges. This proves (1) with \(c=1-\eta\). The constant is sharp in this representation when both low ranges are nonempty: a top singular pair for their overlap produces the plus eigenvector, with the orthogonal-range case immediate.

## 3. Large skew separation makes the uniform bound approach one

In latitude coordinates finite azimuthal orders give a fixed matrix of cross projections \(P_b M_\tau P_a\). Each entry is a sum of two integral operators in \((x,y)\) over \(z^2>0\), with kernel \(C e^{\pm i\tau |z|}/(s|z|)\) times bounded azimuthal phase factors. Two cutoffs below justify discarding the edge without assumptions on the latitude profiles.

* First remove angular caps of radius \(\delta\) about both poles of either axis. For the \(a\)-caps a unit \(b\)-low function has squared norm there \(\le C_{M,s}\delta\): any \(b\)-latitude that enters is away from its own poles, and the cap subtends azimuthal length \(O_s(\delta)\); a trigonometric polynomial of degree \(M\) has pointwise squared modulus at most \((2M+1)\) times its azimuthal mean square. The same estimate on the input side removes the \(b\)-caps. Cauchy–Schwarz bounds each lost operator norm by \(O(\sqrt\delta)\), uniformly in \(\tau\).
* Outside the four caps, discard \(|z|<\epsilon\). Each remaining \(a\)- or \(b\)-latitude spends a fraction \(O(\epsilon/\sin\delta)\) of its azimuth there, since \(z=\sqrt{1-x^2}\sin\phi_a\) and analogously for \(b\). Schur's test in \(x,y\) gives the same bound on each matrix entry from its coarea kernel. Smooth cutoffs with slightly wider transition regions satisfy identical estimates.

On the remaining interior the kernel amplitude is smooth and bounded. For \(Z=|z|\),
\[
          \partial_x\partial_y Z=(\beta-xy)/(s^2 Z^3).
\]
Remove a small neighborhood of the zero set \(xy=\beta\) at arbitrarily small Hilbert–Schmidt cost. Partition the resulting compact support into finitely many rectangles with the mixed derivative bounded away from zero and of constant sign. For an amplitude supported in such a rectangle, \(TT^*\) has phase \(Z(x,y)-Z(x',y)\) with \(y\)-derivative bounded in magnitude below by \(c|x-x'|\). Twice integrating by parts when \(|\tau(x-x')|>1\) bounds its kernel by \(C(1+|\tau(x-x')|)^{-2}\). Schur then gives \(\|T\|\le C|\tau|^{-1/2}\) for these fixed cutoffs. First fix all discarded norms arbitrarily small, then send \(|\tau|\to\infty\). This proves \(\eta\to0\). At each fixed positive \(k\), the separation in physical length is \(|\tau|/k\). This proof gives no explicit optimized separation or universal rate after removing the cutoffs.

The geometric qualifications matter. Two intersecting axes miss every constant column in their common centered frame. For parallel transversely separated axes the two high-order sectors detect any nonzero \(L^2\) difference (on a nonpolar latitude, a nonconstant translation exponential times a nonzero Laurent polynomial cannot be Laurent polynomial). But concentration of a zonal input at a shared pole makes their combined tail norm arbitrarily small at each fixed separation. One frame alone has its entire low sector as a kernel. These sharpness examples concern the \(L^2\) frame, and need not themselves be physical obstacle differences.

## 4. A physical eccentric example witnessed at every discarded cutoff

Take incidence along the \(z\)-axis and the true outer sphere \(D=B_R(c)\) whose center has transverse displacement \(a>0\) from the test \(z\)-axis. An arbitrary candidate \(K\subset D\) invariant around the test axis has a zonal column and hence zero azimuthal coefficient of every nonzero order. This includes smooth eccentric nested examples of any topology allowed by exterior connectedness. If \(A(t)\) is the true sphere's centered column at \(t=d\cdot\omega\), translation and Jacobi–Anger give the true order-\(m\) latitude coefficient
\[
       F_{D,m}(t)=e^{ik c_z(1-t)}(-i)^m e^{-im\phi_c}
                     J_m(ka\sqrt{1-t^2})\,A(t),\qquad m\ge1 .
\]
In particular the finite angular jet \(\lim_{t\uparrow1}F_{D,m}(t)/(1-t^2)^{m/2}\) has magnitude \((ka/2)^m |F_D(d)|/m!\). It is nonzero by the optical theorem. For \(kR=(j+1/2)\pi\), including arbitrarily large \(j\), the monopole alone gives \(k\Im A(1)\ge1\) by the soft spherical partial-wave flux. For example \(kR=9\pi/2,\ ka=4,\ c_z=0\) gives a normalized order-\(m\) magnitude at least \(2^m/(k m!)\). Thus for *every* cutoff \(M\) a single azimuthal order \(m=M+1\) already excludes every soft rival of that symmetry, including all concentric test balls of radius \(r<R-a\); by completeness at least one finite prolate coefficient in that sector differs. The same qualitative jet formula holds for any nonempty known axially illuminated body of revolution centered on the displaced parallel axis, at arbitrary size.

For a noise-aware physical test at an ordinary real latitude, \(k,a,m\) and the measured latitude profile itself determine the finite coefficient directly. The jet normalization near the pole amplifies errors and the factorial factor decays for large fixed-center \(m\). A fixed finite-dimensional model of positive coating strengths and its derivatives can have the [previous single-channel aliases](prolate-single-channel-mismatched-coatings.md) even though the native two-frame tail measurement is stable. The uniform statement (1) measures native column discrepancies and cannot force one for an unknown unrestricted nested pair. An independently proved positive physical gap, a known candidate model, or a restriction such as the one in this example supplies that step.

## 5. Exclusion of nonsymmetric nested rivals from the equator

Continue with \(kR=9\pi/2,\ ka=4,\ c_z=0\). No symmetry of the rival is now assumed. At \(t=0\) a soft rival's native layer with total conormal \(q_K\) has azimuthal order bounded by
\[
 |F_{K,m}(0)|\le\frac{\|q_K\|_1}{4\pi}\frac{(kb/2)^m}{m!},
 \qquad b=\max_{\partial K}\sqrt{x_1^2+x_2^2}.
\]
Indeed the azimuthal coefficient of each outgoing plane kernel is a phase times \(J_m(k\rho)\), with \(|J_m(k\rho)|\le(k\rho/2)^m/m!\) by its Poisson integral. Every fixed regular wall has finite conormal mass. The computed true equatorial amplitude satisfies \(k|A(0)|>7.2267\), and \(J_m(4)\sim 2^m/m!\). Thus **every** smooth rival in a cylinder \(b<4/k\) is excluded by the equatorial orders alone, without controlling its wall, component count, axial length, conormal or exterior resolvent. Specifically all sufficiently large orders for that individual rival differ. More generally the single observed quantity \((2/k)\limsup_{m\to\infty}(m!|F_m(0)|)^{1/m}\) lower bounds the necessary transverse extent of any generator about the trial line. This is sensitive to the actual distribution of sources on the physical wall. It can understate the transverse extent of a generating solid.

One **finite** equatorial order suffices for a quantitative smooth class. For any sound-soft rival \(K\subset B_{2/k}(0)\), star-shaped about zero with support angle \((x/|x|)\cdot\nu\ge1/2\), we have
\[
 \frac{k\|q_K\|_1}{4\pi}\le16\sqrt{17}.
\]
Here is the constant. In spatial dimension three, the exterior Morawetz identity for the plane scattered by \(K\), with \(S=x\cdot\nu>0\), gives \(\int S|q|^2\le 2\Re\int\bar I[1+ik(|x|-d\cdot x)]q\). The omitted interior term is nonpositive. Use weighted Cauchy–Schwarz twice and \(dS_{\partial K}/S=r[(x/r)\cdot\nu]^{-2}d\omega\). For radius \(B\) and support angle \(\kappa\) this yields \(k\|q_K\|_1/(4\pi)\le 2 kB\kappa^{-2}\sqrt{1+4k^2 B^2}\). [Divergence and boundary signs](gaussian-beam-conormal-and-eccentric-ellipse.md)

Thus every such rival has \(k|F_{K,5}(0)|\le16\sqrt{17}/5!<0.550\), whereas the true order has \(k|F_{D,5}(0)|>0.95455\). This rules out every member of the nonsymmetric class using *one complex weighted equatorial reading of the given incident wave*, with a dimensionless modulus gap above \(0.4045\). All these rivals are strictly nested because \(2+4<9\pi/2\). The gap also persists on a \(C^2\) neighborhood of the translated sphere, admitting nonsymmetric true solids and the same whole rival class. A single equatorial order is a superposition of prolate polar degrees at one azimuthal order. It is accessible directly as a weighted integral over the equator of a continuous measured column.

The [640-bit interval calculation](prolate_skew_eccentric_sphere.py) sums the standard centered soft-sphere series through degree 40 at \(t=0\), using \(P_l(0)=0\) for odd \(l\), \(P_{2j}(0)=(-1)^j\binom{2j}{j}/4^j\), and \(kA(0)=i\sum (2l+1)P_l(0) j_l(kR)/h_l^{(1)}(kR)\). The spherical integral bound and the positive sum of squares give \(|j_l(x)|\le x^l/(2l+1)!!\) and \(|h_l^{(1)}(x)|\ge (2l-1)!!/x^{l+1}\). The rational upper bound at \(x<15\) for the omitted terms is below \(10^{-22}\): the consecutive ratio of the majorants \((2l+1)15^{2l+1}/[(2l+1)!!(2l-1)!!]\) is \(225/(2l+1)^2\). The script also checks the actual dimensionless orders 1, 2, 3, 4, 8, and 12, with respective lower bounds \(0.4772,2.6314,3.1087,2.0316,0.02911,0.00004527\). [Poisson integral](https://dlmf.nist.gov/10.54.E1) · [Sums of squares](https://dlmf.nist.gov/10.49.iv)

## 6. The finite equatorial witness admits every obstacle in the guard ball

The star-angle condition in the preceding finite test can be removed completely. Put \(B=2/k\); for any admissible soft \(K\) inside the ball of radius \(B\), extend its physical total \(U\) by zero on \(K\). Write \(u(\omega)=U(B\omega)\), \(g=(\partial_r-T)I\), where \(T\) is the exact outgoing Dirichlet-to-Neumann operator on that sphere. On the zero-trace-at-\(K\) space the physical form satisfies
\[
 a(U,U)=\int_{B_B}(|\nabla U|^2-k^2|U|^2)-\int_{\partial B_B}(Tu)\bar u
 =\int_{\partial B_B} g\bar u .
\]
If contact with the guard sphere is allowed, first use a slightly larger reporting radius and then decrease it to \(B\); all constants and the spectral estimates below are continuous there, or pass the uniform comparison by using nested enlarged guards with their corresponding constants. The positive ground-state transform for \(v(r)=j_0(kr)\) on the entire ball gives
\[
 \int_{B_B}(|\nabla U|^2-k^2|U|^2)
 =\int_{B_B}v^2|\nabla(U/v)|^2+[k\cot(kB)-B^{-1}]\int_{\partial B_B}|u|^2 .
\]
For the spherical outgoing multiplier \(T_l=k h_l'(kB)/h_l(kB)\) one has \(B(-\Re T_l+2\Im T_l)\ge3\) at \(kB=2\). To verify it let \(x=kB\), \(S_l=x^2|h_l|^2=\sum_{j=0}^l c_{lj}x^{-2j}\), all coefficients positive. The Wronskian gives \(B\Im T_l=x/S_l\), and \( -B\Re T_l=1+\sum j c_{lj}x^{-2j}/S_l\). From the sum-of-squares formula \(c_{l+1,j}/c_{lj}=(l+1+j)/(l+1-j)\). Reweighting by this increasing factor and adding the new largest index increases the weighted mean of \(j\). At \(l=3,\ x=2\), \(S_3=1+6/4+45/16+225/64\); the mean is larger than two. Thus \(-B\Re T_l>3\) for all \(l\ge3\). Direct substitution in \(S_0=1,\ S_1=1+x^{-2},\ S_2=1+3x^{-2}+9x^{-4}\) verifies the combined inequality for the three remaining degrees. These strict inequalities persist at nearby \(x\), uniformly by the same monotonicity. Since \(2\cot 2>-1\), this proves
\[
      B^{-1}\|u\|^2\le\Re a(U,U)-2\Im a(U,U)
                  \le\sqrt5\|g\|\|u\|
\]
with physical surface measure. Passing to sphere probability measure on the two boundary quantities hence gives \(\|u\|_{L^2(d\omega/4\pi)}\le\sqrt5 B\|g\|_{L^2(d\omega/4\pi)}\).

The zonal plane-wave coefficients and Wronskian give \(B^2\|g\|^2=\sum_l(2l+1)/(x^2|h_l(x)|^2)\). Consequently every such \(K\) has \(\|u\|<5.69054\). For every \(m\ge1\), the scattered trace equals the total trace in that sector, since \(I\) is zonal. Propagating its round expansion to the far field gives
\[
    k|F_{K,m}(0)|\le\|u\|
         \left(\sum_{l=m}^{\infty}
                  \frac{|Y_{lm}(\pi/2,0)|^2}{|h_l(2)|^2}\right)^{1/2},   \tag{2}
\]
where \(Y_{lm}\) is orthonormal for sphere probability measure. Its pointwise squared modulus is bounded by \(2l+1\); at the equator it vanishes for odd \(l-m\), and for even \(l-m\) equals \((2l+1)(l-m)![(l+m-1)!!/(l-m)!!]^2/(l+m)!\). Formula (2) only uses the measured output in the positive \(m\)-sector. The [same interval checker](prolate_skew_eccentric_sphere.py) bounds both new series through \(l=40\) with a tail less than \(10^{-74}\), using the positive sum of squares for \(|h_l|\). In dimensionless units the bounds are

| Equatorial \(m\) | Outer lower bound | Upper bound, every \(K\subseteq\overline B_{2/k}(0)\) | Modulus gap above |
| --- | ---: | ---: | ---: |
| 4 | 2.03164 | 2.00233 | .02931 |
| 5 | .954553 | .503744 | .45080 |
| 6 | .354742 | .099665 | .25507 |
| 7 | .109673 | .016349 | .09332 |
| 8 | .029114 | .002296 | .02681 |

Each row is a single equatorial reading of the same fixed incident plane. In particular an entire \(C^2\) neighborhood of genuinely nonspherical and asymmetric perturbations of the translated outer sphere has a fifth-order modulus gap above \(0.4/k\) against every solid in the closed guard ball. Continuity in the exterior Dirichlet problem gives this neighborhood while the positive clearance of the outer true wall preserves strict containment.

## 7. One explicit ellipsoid of feasible native guard data

There is a stronger universal single-order bound for *every* \(x=kB<\pi\). Keep the guard axis parallel to \(d\). Let \(L_l=k j_l'(x)/j_l(x)\) be the free interior Dirichlet-to-Neumann eigenvalue. Its denominator is positive: the lowest interior Dirichlet frequency of the ball is \(\pi/B\), and each \(j_l(x)\) is positive at sufficiently small positive \(x\). The real interior form of the zero-filled \(U\) is bounded below by the form of its free interior Helmholtz extension with the same boundary trace \(u\). Their difference lies in \(H^1_0(B_B)\) and has positive form there. For any real \(v>-\cot x\) define
\[
 D_l=B(L_l-\Re T_l+v\Im T_l)=\frac{v-y_l(x)/j_l(x)}{x|h_l(x)|^2}>0 .
\]
The Wronskian gives the formula, and the ratio \(y_l/j_l\) decreases strictly with \(l\), since consecutive ratios differ by \(1/[x^2 j_l j_{l+1}]\). In the normalized spherical coefficient basis the physical equation consequently requires
\[
        \sum D_l |u_{lm}|^2\le
               \Re\!\left[(1+iv)\sum B g_{lm}\bar u_{lm}\right].
\]
The left-hand side sums over all \(l,m\). Completing the square gives an ellipsoid whose center is zonal because \(g\) is zonal. Cauchy–Schwarz on that ellipsoid, propagating the scattered coefficients at a nonzero azimuthal order \(m\), proves at *any* observation colatitude \(\theta\)
\[
 k|F_{K,m}(\cos\theta)|\le \frac{\sqrt{1+v^2}}2
 \left[\sum_{l=0}^\infty \frac{2l+1}{v-y_l(x)/j_l(x)}\right]^{1/2}
 \left[\sum_{l=m}^\infty \frac{|Y_{lm}(\theta,0)|^2}{v-y_l(x)/j_l(x)}\right]^{1/2}. \tag{3}
\]
Indeed \(B^2|g_{l0}|^2/D_l=(2l+1)/(x[v-y_l/j_l])\) and \(1/(D_l|h_l|^2)=x/(v-y_l/j_l)\), so every factor from surface normalization and radial propagation cancels. For the equator of the same translated outer sphere the confirmed outcomes are

| Guard \(kB\) | Multiplier \(v\) | Native equatorial order | All-rival upper bound on \(k|F_{K,m}|\) | Certified modulus gap above |
| ---: | ---: | ---: | ---: | ---: |
| 2 | 1 | 3 | .458325 | **2.6504** |
| 3 | 12 | 8 | .014827 | **.01428** |
| 3.1 | 40 | 10 | .001210 | **.0002003** |

The script bounds the two omitted series by \(10^{-70}\). For \(l\ge41,\ x<4,\ v>0\) as in these checks, \(y_l/j_l<0\), and \(1/(v-y_l/j_l)\le |j_l/y_l|\le2|j_l/h_l|\) because the last ratio is very small by the positive Hankel sum. The same explicit majorant as above with 4 replacing 15 suffices. This argument uses an empty *test ball* with known spectrum as a form comparison; no rival spectrum, density, normal derivative, or synthetic inward illumination enters its bound.

**What worked.** A physical off-axis phase gives a measurable azimuthal tail whose decay rate exceeds every rate allowed by a smaller cylinder. Completing the exact guard inequality then supplies a single real-latitude reading with a quantitative gap against every object in a guard ball. In particular the third order separates an open class of asymmetric true obstacles from every rival in the \(kB=2\) guard by a dimensionless gap above \(2.6\). Two user-chosen skew axes protect arbitrary native differences against losing their low azimuthal sectors. **Where it stops.** Formula (3) uses \(kB<\pi\); positivity of the free interior comparison at and above its first Dirichlet threshold requires additional information. Neither the two-frame inequality nor off-axis visibility supplies a gap for arbitrary nested shapes of unknown transverse extent.

## 8. Beyond the first Dirichlet eigenvalue

For the same eccentric outer sphere, every comparison ball of dimensionless radius \(kb<4\), including \(kb=\pi\), admits one sufficiently high common equatorial Fourier order separating **all** smooth rivals in that ball. To see this, choose \(kb<s<4\) and enclose the ball in the reporting sphere of radius \(s/k\). Its fixed free collar and the rank-one removal of the positive interior ground state give a uniform \(H^{1/2}\) bound \(C_s\) for the physical trace on the reporting sphere. Here the constants can also depend on \(b,k\). The argument applies since \(s<4<4.4934\), the second Dirichlet threshold of the three-dimensional ball. [Uniform reporting trace, §§1–3](one-wave-second-guard-threshold.md)

For \(m>0\) its incident plane contributes zero to that sector. The outgoing estimate (2), the addition theorem and the positive spherical Hankel sum yield
\[
   k|F_{K,m}(0)|\le C_s
   \left[\sum_{l\ge m}(2l+1)s^{2l+2}/((2l-1)!!)^2\right]^{1/2}
   \le C'_s\sqrt{m}\,s^{m+1}/(2m-1)!!
\]
for all sufficiently large \(m\), uniformly over the candidates. The true order is asymptotic in modulus to \(k|A(0)|\,2^m/m!\). Since \((2m-1)!!=(2m)!/(2^m m!)\), the uniform rival/true ratio is \(O_s(m(s/4)^m)\) by Stirling. This gives strict uniform separation at every sufficiently high order even for supercritical \(kb\). Continuity preserves each resulting strict gap in a neighborhood of the true sphere. This proof supplies neither a numerical order nor an absolute noise tolerance beyond \(\pi\).

**Restart point for a numerical supercritical witness.** Fix \(kb=3.2\), \(s=3.6\). Use the fixed reporting collar to quantify the uniform lower radiation bound \(\Im\langle Pp,p\rangle\ge\eta\) for the negative, unit-mass normalized ground conormal \(p\) in the linked proof. Required outputs are explicit bounds on its low spherical harmonics, on the ground-orthogonal lift via the second spectral gap, and on the resulting reporting trace \(C_s\). Substituting these into the displayed outgoing tail and comparing to the certified \(7.2267|J_m(4)|\) gives a verifiable stopping order. The scalar formula (3) crosses a true free monopole pole at \(\pi\) and cannot be substituted there.
