# A holomorphic trace and constant-radius theorem for the soft sphere

This note verifies the analytic step for one prescribed plane wave against an arbitrary smooth rival in dimension three. The trace argument applies unchanged in all odd dimensions at least three after replacing the outgoing radial prefactor by its corresponding integer power. All radii and the incident phase below are nondimensionalized with \(k=1\).

## 1. An entire trace for a nonproper analytic curve

Let \(H(t,\mu)\) be entire on \(\mathbb C^2\), with \(H(0,\mu)=1\) and
\[
 \log^+|H(t,\mu)|\le c(1+|t|)(1+|\mu|).
\]
Let \(C\) be a closed reduced irreducible complex curve contained in its zero locus. Projection to \(\mu\) has no vertical fiber component, since the entire function \(H(\cdot,\mu)\) takes the value one at zero for every \(\mu\). There is a neighborhood of every \((0,\mu_0)\) missing the entire zero set. Thus a closed common-zero curve initially defined in \(\{t\ne0\}\) is also closed analytic in \(\mathbb C^2\) in this application. For any integer \(p\ge2\) the fiber sum
\[
 S_p(\mu)=\sum_{(t,\mu)\in C} t^{-p}
\]
is an **entire function**. Sum with complex intersection multiplicity against the fiber, equivalently the sum of local mapping degrees of the branches of the reduced curve.

Jensen's formula on a circle of radius \(2T\) bounds the total number of roots of \(H(\cdot,\mu)\) with \(|t|\le T\) by \(c'(1+T)(1+|\mu|)\), including multiplicity. One may take slightly larger radii if the circle contains roots. This also bounds the fiber count of \(C\) by local Weierstrass factorization. Dyadic annuli therefore give
\[
 \sum_{|t|>R,(t,\mu)\in C}|t|^{-p}\le C_p(1+|\mu|)R^{1-p}\qquad(R\ge1).
\]

Choose a smooth cutoff \(\chi\) on \(\mathbb C\) equal to one for \(|w|\le1\) and zero for \(|w|\ge2\). First form the generally nonholomorphic continuous sums \(S_{p,R}=\sum \chi(t/R)t^{-p}\). For their continuity at any fixed \(\mu_0\), select a radius strictly greater than \(2R\) with no \(H(\cdot,\mu_0)\)-root on its circle. For \(\mu\) close to \(\mu_0\) it still has no boundary root. The portion of the curve in this cylinder projects properly with finite fibers. Near every root of the central fiber its points are given by a local Weierstrass polynomial, so they depend continuously as a multiset, with mapping degrees at collisions. Continuous summands give continuous sums. The tail estimate makes \(S_{p,R}\to S_p\) uniformly on compact subsets of the \(\mu\)-plane.

It remains to control the antiholomorphic derivative of the truncations. Write \(H_R(w,\mu)=H(Rw,\mu)\), and \(C_R\) for the rescaled curve. Its ordinary complex area, with the Euclidean Kähler form \(\omega\), on every fixed compact bidisc is \(O(R)\) for \(R\ge1\). Indeed \(\log^+|H_R|=O(R)\) on any slightly larger fixed bidisc. Take the \(w\)-disk centered at zero. For each \(\mu\), the circular mean of \(\log|H_R|\) is nonnegative at every radius by subharmonicity and \(H_R(0,\mu)=1\). Integrating the means radially bounds the integral of its negative part by that of its positive part. Integrating in \(\mu\) yields an \(O(R)\) bound for the \(L^1\) norm of \(\log|H_R|\). For a smooth nonnegative cutoff \(\eta\) that is one on the desired smaller bidisc, the Poincaré–Lelong identity and integration by parts give
\[
 \int_{C_R}\eta\omega\ \le\ \int_{\mathrm{div}(H_R)}\eta\omega
   = c_0\int_{\mathbb C^2}\log|H_R|\,dd^c(\eta\omega)=O(R).
\]
Positivity gives the inequality; every component is counted at least once in the ambient zero divisor. The bounded coefficients of the compactly supported form suffice in the last integral. [Demailly, *Complex Analytic and Differential Geometry*, Chapter III](https://www-fourier.ujf-grenoble.fr/~demailly/source_files/analgeom/agbook.pdf)

For a compactly supported test \((1,0)\)-form \(\varphi(\mu)d\mu\), integrate on \(C_R\) and use closedness of the analytic integration current. Up to sign the pairing with \(\bar\partial S_{p,R}\) is
\[
 R^{-p}\int_{C_R}w^{-p}\,\bar\partial\chi(w)\wedge\varphi(\mu)d\mu.
\]
The identity follows by writing the slice sum as the pushforward of \(\chi(w)R^{-p}w^{-p}[C_R]\); the finite-map change of variables on regular branches proves that pushforward identity, with critical values locally negligible. For fixed \(R\) the test is locally supported away from any curve point at \(w=0\), and can be cut off there with no contribution. The remaining integrand is supported in \(1\le|w|\le2\) and has bounded comass apart from the factor \(R^{-p}\). The area bound gives \(O_\varphi(R^{1-p})\). Hence \(\bar\partial S_p=0\) distributionally and continuity identifies the entire representative at every fiber, including ramification values.

**What worked.** Rescaling the radial coordinate gives an \(O(R)\) area bound for the whole relevant analytic divisor, which controls the error introduced by the smooth cutoff. **What could go wrong.** A sharp radial cutoff need not be holomorphic as roots cross its boundary. Uniform smallness of its tails alone gives no fixed-neighborhood sequence of holomorphic truncations. The derivative estimate supplies the missing step.

## 2. Even moments make the radius constant

Suppose that on \(C\) one has for some integer \(b\ge1\)
\[
  e^{if}=-t^b A(t,\mu),\qquad e^{-if}=-t^b A^\#(t,\mu),\qquad
  f=(\mu-1)/t,
\]
where \(A^\#(t,\mu)=\overline{A(\bar t,\bar\mu)}\), and \(\log^+|A|\le c(1+|t|)(1+|\mu|)\). Multiplying gives the preceding divisor \(H=1-t^{2b}AA^\#\) of the required type. Let \(r=1/t\).

For \(|t|\le1\) taking moduli in both exponential identities shows \(|\Im f|\le c'(1+|\mu|)\). For \(|t|>1\) already \(|f|\le (1+|\mu|)/|t|\). For all \(m\ge1\), the entire function \(P_{2m}(\mu)=(\mu-1)^{2m}S_{2m}(\mu)\) satisfies
\[
  \Re P_{2m}(\mu)\ge -C_m(1+|\mu|)^{2m+1}.
\]
Indeed for \(|t|\le1\) use \(\Re z^{2m}\ge-c_m|\Im z|^{2m}\), which follows by minimizing the real part of \((x+i)^{2m}\) over real \(x\); its leading coefficient is positive. There are \(O(1+|\mu|)\) such roots. For \(|t|>1\) sum the absolute root estimates by the dyadic tail bound in Experiment 1.

Applying Borel–Carathéodory to \(-P_{2m}\) on disks of radii \(2R,R\) bounds its absolute value there by \(O_m((1+R)^{2m+1})\). Cauchy's estimates therefore give a polynomial of degree at most \(2m+1\). It vanishes to order at least \(2m\) at \(\mu=1\), since \(S_{2m}\) is entire. Division proves immediately that **every even trace \(S_{2m}\) is affine in \(\mu\)**.

For fixed \(\mu\) consider the function of a new complex variable \(z\)
\[
  G_\mu(z)=\sum_{(t,\mu)\in C}\frac{r^2}{1-zr^2}=\sum_{(t,\mu)\in C}\frac1{t^2-z}.
\]
The fiber has finitely many bounded roots, none zero, and \(\sum|t|^{-2}<\infty\). Consequently \(G_\mu\) is meromorphic on the plane, with simple poles precisely at the distinct \(t^2\); their residues are negative integers, including when both signs of \(t\) occur. Its Taylor coefficients at zero are \(S_{2j+2}(\mu)\). Their affineness gives the following as an identity of meromorphic functions of \(z\), first by comparison of germs at zero:
\[
 G_\mu=(1-\mu)G_0+\mu G_1.
\]
Every value of \(t^2\) on \(C\) is a pole on the left for that fiber. It therefore belongs to the fixed countable pole union of \(G_0,G_1\). The continuous image of the connected irreducible curve under \(t^2\) must then consist of one point. For instance, a connected set with two points has an uncountable image under distance from the first. Thus \(t\) itself is constant along \(C\).

**What worked.** Dividing the moment polynomial by its forced high-order zero at \(\mu=1\) makes the even traces affine without a bound on the individual roots. Poles for opposite square roots add with the same sign. **What could go wrong.** Bounds on complex power sums need not bound each summand in isolation. The meromorphic sum avoids that inference entirely.

## 3. Applying the lemma to the physical wall

In dimension three the sphere's outgoing solution is \(e^{ir\mu}+e^{ir}r^{-1}A(1/r,\mu)\). For a sphere of dimensionless radius \(a\) the \(n\)-th term of \(A\) combines the ratio \(j_n(a)/h_n^{(1)}(a)\), a scalar of polynomial growth times the Legendre polynomial \(P_n(\mu)\), and the finite spherical Hankel polynomial in \(t=1/r\). The fixed-argument Bessel ratio is bounded by \(C_a^{n+1}/(n!)^2\). The Hankel-polynomial coefficients have absolute values \((n+j)!/[2^j j!(n-j)!]\), \(0\le j\le n\); these are increasing up to equality of the last two, and their maximum is at most \(2^n n!\). The Legendre recurrence gives \(|P_n(\mu)|\le [C(1+|\mu|)]^n\). Summing the resulting exponential majorant proves the entire-type estimate used above, including local uniform convergence on \(\mathbb C^2\). For general odd \(N\ge3\), the cylindrical order is \(n+(N-2)/2\). The corresponding half-integral Hankel polynomial has degree \(n+(N-3)/2\), the prefactor becomes \(r^{-(N-1)/2}\), and Gegenbauer polynomials in place of Legendre have the same exponential bound up to dimension-dependent constants. Fixed shifts in factorial orders introduce only polynomial factors or a fixed power of \(1+|t|\), all absorbed by the exponential majorant.

For real \(t>0,\mu\), a zero of the physical sphere field gives both holomorphic equations of Experiment 2. Their common zero set is analytic in \(t\ne0\), and \(H(0,\mu)=1\) keeps it away from the missing axis locally. Near any point it has finitely many irreducible germs. Every curve germ belongs to a global irreducible one-dimensional component of this closed analytic set and therefore has constant \(t\); there is no two-dimensional component since \(H\) is not identically zero. The other local components are isolated. In particular, \(t\) is locally constant on the entire common zero set: all local branches through a point have the same constant \(t\) as that point.

Given any rival with the same far field, its total field agrees throughout its connected exterior with the punctured-space continuation of the sphere field, excluding the center. Indeed Rellich supplies agreement near infinity and removing a point from a connected open set preserves path connectedness in dimension at least two. By one-sided continuity all its boundary points away from the center give common zeros in \((t,\mu)\). The map from the wall to these two coordinates is continuous, including at the incidence axis. The radius is consequently locally constant there. In dimension at least three every connected component of the closed smooth wall remains connected after deleting at most its central point, so its radius is constant. A wall through the center is excluded by continuity since all its other radii are positive. Each connected wall component is therefore an entire concentric sphere by invariance of domain and compactness. With connected exterior the obstacle is just the ball inside the outermost sphere. Different positive radii \(a,b\) cannot both be zero spheres: equality in the angular modes would require the ratios \(J_{n+(N-2)/2}(a)/H_{n+(N-2)/2}^{(1)}(a)\) and the corresponding ones at \(b\) to agree for every \(n\), whereas the quotient of the ratios is asymptotic to \((a/b)^{2n+N-2}(1+O(1/n))\). This proves single-wave identification of the true sphere against arbitrary admissible sound-soft rivals in these dimensions. The center used in the proof belongs to the true sphere and need not be supplied to the measurement.

**What worked.** The two complexified equations constrain every real wall point through their common analytic locus. No symmetry or analyticity of the competing wall is required. **What remains.** The conclusion assumes a spherical true obstacle. Integer-order Hankel functions in even ambient dimension do not give the finite outgoing polynomial used to construct this entire amplitude.
