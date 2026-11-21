# Finitely many directions can admit an incorrect rigid placement of a fixed planar soft template

Fix a positive wave number and two bounded admissible planar sound-soft solids \(D,K\), with connected exteriors. Allow all Euclidean poses of \(K\), independently at each incidence. The set of directions \(d\) for which some \(RK+a\ne D\) has the same one-wave complex far field as \(D\) is **finite**. Translations and reflections are included. The proof gives neither a numerical bound on that set nor a way to rule out one specified exceptional direction.

This audits the disk characterization and differentiable-path argument of [the rigid-rival experiment](soft-rigid-rivals-varying-incidence.md) and removes the regularity assumption on the choices of poses. For the fixed-obstacle full-data uniqueness input see [Colton and Kress, Theorem 2.1](https://num.math.uni-goettingen.de/bibi/preprintserie/preprints/kress/colton-kress.pdf).

## 1. Constant-modulus angular fibers and their exceptional parameters

Write \(D(u)=((u+u^{-1})/2,(u-u^{-1})/(2i))\) for the complex unit-vector parametrization, and \(f(w,t)=F(D(wt),D(t))\) for the obstacle's full kernel. This is holomorphic on \((\mathbb C^*)^2\), and

\[
 \log^+ |f(w,t)|\le C\{1+(1+|w|)|t|+(1+|w|^{-1})|t|^{-1}\}.
\]

For example, a fixed invertible combined-field Dirichlet layer operator maps the incident trace to its density boundedly. Complexified incident traces, and observation kernels and their boundary derivatives, have exponential bounds on the bounded wall. Polynomial factors in the two direction norms are absorbed by increasing \(C\). The two parameter dependences are holomorphic as Banach-valued functions on compact parameter charts.

Suppose \(|f(w,t)|\) is independent of \(|t|=1\) for each \(|w|=1\). On any nonzero such fiber the holomorphic product \(f(w,t)\overline{f(w,1/\bar t)}\) is its positive constant modulus squared. Thus \(f\) has no zero on that fiber, and its log modulus is bounded in both signs by \(C_w(1+|t|+|t|^{-1})\). Write \(f=t^m e^g\) there with \(m\) the winding and \(g\) holomorphic on \(\mathbb C^*\). For \(g=\sum a_jt^j\) the \(j\)-th Fourier coefficient of \(\Re g(Re^{i\theta})\) is \((a_jR^j+\bar a_{-j}R^{-j})/2\). Taking \(R\to\infty\) and \(R\downarrow0\) kills all \(|j|\ge2\). At \(w=1\) the strict forward optical theorem places the forward amplitude in a single open half-plane after multiplication by a fixed phase. The column cannot vanish identically since the incident wave cannot satisfy the zero Dirichlet wall. Thus the forward winding is zero, and all neighboring unit-\(w\) fibers have winding zero by continuity.

Put \(\mathcal D=t\partial_t\), \(Q=\mathcal D f/f\). The identity \(\mathcal D^2 Q=Q\) for the neighboring unit-\(w\) fibers extends meromorphically to all of \((\mathbb C^*)^2\), by clearing denominators and the identity theorem. For *each* complex \(w\) at which \(f(w,\cdot)\not\equiv0\), the restricted identity holds. A zero at \(t_0\ne0\) would give \(Q\) a simple pole of nonzero residue and \(\mathcal D^2 Q\) a third-order pole. Hence this whole fiber is zero-free, and its Laurent series gives

\[
 Q=B(w)t-C(w)t^{-1},\qquad
 f(w,t)=A(w)\exp(B(w)t+C(w)t^{-1}).
\]

The exceptional set of identically zero fibers is discrete, being a subset of the zeros of \(w\mapsto f(w,1)\), which is nonzero at \(w=1\). Off it the Laurent coefficients of \(Q\) are holomorphic in \(w\). Choose the phase of \(t\) to maximize \(\Re(Bt)\) and send its modulus to infinity. The displayed joint growth bounds \(|B(w)|\le C(1+|w|)\) irrespective of the value of \(\log|A(w)|\). At zero the same argument gives \(|C(w)|\le C(1+|w|^{-1})\). Both coefficients extend through the exceptional fibers. At \(w=0,\infty\) these bounds give \(B=b_0+b_1w\), \(C=c_0+c_1/w\). On unit fibers, constancy of the modulus yields \(c_j=-\bar b_j\). On the real torus this is precisely

\[
 F(\omega,d)=A(w)\exp(ik(x\cdot d+y\cdot \omega)),\qquad x,y\in\mathbb R^2 .
\]

Use \(A(w)=f(w,1)\exp(-B-C)\) also at exceptional fibers. Reciprocity interchanges \(w\leftrightarrow w^{-1}\) and \((\omega,d)\leftrightarrow(-d,-\omega)\). For fixed \(w\) near one the phase \(\exp(ik(x+y)\cdot(d+\omega))\) must then be constant under all simultaneous rotations. This forces \(x+y=0\). After translation the complex kernel is invariant under all rotations, so the solid itself has every rotational symmetry by full-data uniqueness. Rotational invariance, regularity and connectedness of the exterior force a disk. In particular an annular missing center would disconnect the exterior.

**What worked.** The meromorphic differential identity eliminates all finite-\(t\) zeros on every nonzero complex fiber. The joint growth in the two angular variables controls the two Laurent coefficients even next to identically zero fibers. **Limit.** The modulus assumption uses every incidence and observation pair.

## 2. Audit of the differentiable pose argument

Work in one component of \(O(2)\), absorbing the fixed reflection into \(K\). Parameterize incidence by \(d_t=(\cos t,\sin t)\), set \(\gamma=\arg\omega-t\) and \(h(t)=t-\arg R(t)\). Write \(\rho(\gamma,t)\) for the squared far-field modulus. A match implies \(\rho_D(\gamma,t)=\rho_K(\gamma,h(t))\). Reciprocity around backscatter gives, for small \(\delta\) and the two incident angles in the matching interval,

\[
 \rho_K(-\pi+\delta,h(t))
     =\rho_K(-\pi+\delta,h(t+\delta)-\delta).
\]

If \(\rho_K\) is anisotropic, take the first Taylor coefficient \(b_m(t)\) in \(\delta\) that varies with \(t\). Such an order exists by real analyticity. Subtracting the two expansions, dividing by \(\delta^{m+1}\) and using \(C^1\) regularity gives \(b'_m(h(t))(h'(t)-1)=0\). On the open set where \(h'\ne1\), \(h\) is locally constant since the zeros of \(b'_m\) are discrete. Continuity of \(h'\) now forces \(h'\equiv0\) or \(h'\equiv1\). In the first case the intensity of \(D\) is isotropic by analytic continuation. If either intensity was isotropic, section 1 gives a disk; the [one-wave disk theorem](soft-disk-angular-fibers.md) then identifies the posed rival at each matching incidence.

In the remaining case \(R\) is constant. Absorb it and write \(a(t)\) for the translation. Reciprocity yields

\[
 (d_t+d_s)\cdot(a(t)-a(s))=0
\]

for \(s,t\) locally in a short interval. Indeed compare the original and reversed pairs \((\omega,d)=(-d_s,d_t)\). The translation factors agree first wherever the amplitude is nonzero and then everywhere by continuity and analyticity of the amplitude in \((s,t)\). Their exponents agree modulo \(2\pi\); near the diagonal continuity makes this integer zero. All chords \(a(t)-a(s)\) are therefore parallel to \(d_t-d_s\). Three distinct circle points are affinely independent, so the three proportionality constants agree by the triangle identity. Fixing two anchors yields \(a(t)=b+\lambda d_t\) on a subinterval with \(b\in\mathbb R^2,\lambda\in\mathbb R\).

Extend the full-kernel equality analytically in both real angles and remove the fixed translation. The residual factor is \(\exp(ik\lambda(1-\omega\cdot d))\). In the complex directions use the balanced slice \(t=\zeta^{-1}\), \(wt=\zeta\), so \(\omega\cdot d=(\zeta^2+\zeta^{-2})/2\). The two restricted kernels have \(\log^+ M(R)=O(R)\) for \(R=|\zeta|\ge1\), including the fixed translation if necessary. They do not vanish identically, by their real forward values at \(\zeta=1\). The circular average of their log modulus is finite and convex in \(\log R\) by subharmonicity. Its supporting secant on any two smaller radii gives a lower bound \(-C(1+\log R)\) for \(R\ge1\). Thus each negative log mean is \(O(R)\) as well. The quotient's positive log mean is consequently \(O(R)\), whereas its explicit exponential has positive log mean of order \(|\lambda|R^2\) if \(\lambda\ne0\). It follows that \(\lambda=0\). The constant pose equals \(D\) by full-data uniqueness. The same local reasoning at every point of the original interval shows that every pose in the path represents \(D\).

**What worked.** Balancing the observation and incidence complex angles makes the residual moving translation have strictly greater growth order than either physical kernel. **Limit.** Differentiating the angle relation requires regular choices; section 3 obtains regular choices from the data equations themselves.

## 3. Arbitrary poses and real-analytic selection

Define

\[
 H(d,R,a)=\int_{S^1}\left|F_D(\omega,d)-
 e^{ik(d-\omega)\cdot a}F_K(R^{-1}\omega,R^{-1}d)\right|^2\,d\omega,
 \qquad J(R,a)=\int_{S^1}H(d,R,a)\,dd .
\]

Both are real analytic in their real parameters: compactness of the integration circles gives uniform complex neighborhoods in every bounded parameter chart. A column match is \(H=0\), while \(J>0\) says the posed solid genuinely differs from \(D\), by full-data uniqueness. This extra inequality applies also when the templates are congruent and an exact placement matches every incidence.

Translations of matching poses are uniformly bounded. Differentiating in the observation angle and taking absolute values gives \(|k(a\cdot\omega^\perp)F_D(\omega,d)|\le C_{D,K}\) at every match. The matrix

\[
 T(d)=\int_{S^1}|F_D(\omega,d)|^2\omega^\perp\otimes\omega^\perp\,d\omega
\]

is positive definite for each \(d\) because the continuous far-field column is nonzero on an open arc. By compactness of \(S^1\) the smallest eigenvalue has a strictly positive uniform lower bound. Integrating the squared inequality bounds \(|a|\).

Now the bad-match locus \(H=0,\ J>0\) restricted to this bounding translation ball, the rotation group and the incidence circle is relatively compact semianalytic. Its projection to the circle is subanalytic. In one dimension such a set is a finite union of intervals and points on a compact circle. Equivalently one can take a finite real analytic stratification on this compact parameter neighborhood. If the projection were infinite a connected stratum would have nonconstant incidence. At a point where its incidence differential has rank one the analytic submersion theorem supplies a local analytic section of the projection. It is an interval of genuine wrong poses, contradicting section 2. [Bierstone and Milman, *Semianalytic and subanalytic sets*](https://pmihes.centre-mersenne.org/articles/10.1007/BF02699126/)

**What worked.** Translation compactness comes directly from a measured column derivative. An integrated analytic inequality eliminates all correct placements before selection, so spurious isolated placements are covered even for congruent obstacles. **Where it stops.** Finiteness concerns a fixed pair of templates. The proof supplies no uniform choice of one direction for an arbitrary family of templates.

## 4. A finite library in arbitrary unknown poses

For finitely many specified templates \(D_i\), form \(E_i=\bigcup_j E(D_i,D_j)\), the finite set of directions allowing some incorrect placement against the fixed unposed \(D_i\). Exclude the finite set of oriented angular differences \(\bigcup_i(E_i-E_i)\). For **every** pair of incident directions with a separation outside that set, and **every** unknown Euclidean placement of every template, at least one of the two directions individually identifies the true placed solid against all placements of all the templates. Indeed, undo the pose of the true solid in both exact-data comparisons; translations produce the same known factor on either side, while the rotation or reflection changes the two angles by a common shift and possibly a sign. If both had a genuinely wrong competitor, their pulled-back angles would both lie in the same \(E_i\). Their signed difference is impossible by construction (each difference set is symmetric under negation).

This is a deterministic two-incidence result uniform over an unbounded continuous set of Euclidean poses of a finite library of arbitrarily shaped templates. The two incorrect competitors could even be chosen independently. The proof does not provide the list of exceptional separations numerically.
