# What the angular triple products retain about the material

Use one fixed traveling plane wave. For a nonzero real-analytic complex far column \(F\) on \(S^{n-1}\), retain the **unaveraged** products
\[
 T_F(u,v)=F(u)F(v)\overline{F(u+v)},\qquad |u|=|v|=1,\quad u\cdot v=-1/2 .
\]
All three arguments are receiver directions for the same wave. The scalar in [the character test](disconnected-parity.md) averages these products over orientations; the theorem below uses their dependence on orientation.

**Result.** In every \(n\ge3\), \(T_G=T_F\) holds for two nonzero real-analytic columns precisely when \(G(\omega)=e^{ic\cdot\omega}F(\omega)\) for some real vector \(c\). Angular zeros are allowed. For physical soft obstacles, the products up to one common unit phase, together with the single complex forward reading \(F(d)\), are exactly equivalent to the full complex column up to **physical translation of the obstacle**. Thus these measurements retain material identifiability modulo translations whenever it holds for the full column.

## Experiment 1. An averaging operator singles out true translation phases

For \(s\in S^{n-1}\), let \(M h(s)\) be the uniform average of \(h(u)\) on the latitude \(L_s=\{u\cdot s=1/2\}\). For every \(u\in L_s\), the other parent \(v=s-u\) belongs to the same latitude. This operation preserves its measure.

The eigenvalue \(m_\ell\) of \(M\) on spherical harmonics of degree \(\ell\) has the elementary formula
\[
 m_\ell=\mathbb E(1/2+i\sqrt3\,X/2)^\ell ,
\]
where \(X\) is a coordinate of a uniformly integrated point on \(S^{n-2}\). This expectation denotes a deterministic surface integral. To verify the multiplier, first average any homogeneous harmonic polynomial about the axis through \(s=e_1\). An invariant homogeneous harmonic polynomial is determined by its value at \(e_1\): writing it as \(\sum_j c_jx_1^{\ell-2j}|x'|^{2j}\), the Laplace equation determines the later coefficients from \(c_0\). The averaging at latitude \(1/2\) is therefore a scalar times evaluation at \(e_1\). Rotation gives the assertion at every \(s\), and the test polynomial \((x_1+i x_2)^\ell\) gives the formula.

One has \(m_0=1,\ m_1=1/2\), and
\[
 |m_\ell|\le59/128<1/2\quad(\ell\ge2).
\]
Indeed with \(m=n-1\ge2\) the next two coefficients are \(1/4-3/(4m)\) and \(1/8-9/(8m)\). In degrees at least four, use \(|1/2+i\sqrt3 X/2|\le1\) and bound the integral by its fourth absolute moment \(1/16+3/(8m)+27/[16m(m+2)]\). The spherical moments used here are \(\int X^2=1/m\) and \(\int X^4=3/[m(m+2)]\), from rotational symmetry and \(\sum X_j^2=1\). The displayed upper bound is attained by the moment bound at \(m=2\).

Suppose first that \(q=G/F\) is continuous and nowhere zero and satisfies \(q(u)q(v)\overline{q(s)}=1\) on every triad. Write \(h=\log|q|\) and take a continuous real argument \(\phi\) for \(q/|q|\), which exists since \(S^{n-1}\) is simply connected. Averaging the logarithmic absolute values gives \((2M+I)h=0\). The multiplier bounds force \(h=0\). The real quantity \(\phi(u)+\phi(v)-\phi(s)\) is an integer multiple of \(2\pi\), constant over the connected triad manifold. For the last assertion one can complete the ordered pair to a frame and use the transitive action of the connected group \(SO(n)\) for \(n\ge3\). Changing the lift by a multiple of \(2\pi\) makes the constant zero. This gives \((2M-I)\phi=0\). The multiplier calculation leaves only degree-one harmonics, so \(\phi=c\cdot\omega\). Completeness of the spherical harmonics justifies these inferences in \(L^2\), and continuity makes the conclusions pointwise.

**What worked.** A translation changes phase by a degree-one angular function. The actual angular integration operator has exactly the needed degree-one eigenspace in all dimensions at least three.

**What fails on averaging the data too early.** Knowing only the single group average of \(T_F\) loses its latitude-by-latitude equations. The reconstruction theorem does not apply to that scalar.

## Experiment 2. Continue the ratio across angular zeros using two latitude steps

Let \(O=\{\omega:F(\omega)G(\omega)\ne0\}\), dense open for two nonzero analytic fields. The ratio \(q\) and its triad identity initially hold when all directions belong to \(O\).

Define the exceptional set \(E\) of anchors \(s\) for which \(F G\) vanishes everywhere on \(L_s\). It is a real-analytic zero set: average \(|FG|^2\) on \(L_s\). The resulting nonnegative function is real analytic in \(s\), as is seen by a local analytic choice of rotations carrying a fixed anchor to \(s\) and integration over its compact reference latitude. Real analyticity of the integrand supplies uniform local complex neighborhoods by compactness. The set \(E\) has no interior, for its defining average has positive integral over all anchors.

For \(s\notin E\) choose \(u,v=s-u\) on \(L_s\) with both in \(O\). Such a choice exists since \(L_s\) is a connected sphere of dimension \(n-2\ge1\), and the two forbidden sets there are proper real-analytic zero sets related by the interchange \(u\leftrightarrow v\). Extend \(q\) near \(s\) by the nonvanishing formula
\[
 q(s)=1/\overline{q(u)q(v)}.
\]
Vary the parents smoothly using small rotations of the triad. This definition agrees with the original on the dense open \(O\) where both are defined, so it gives one consistent extension throughout \(S^{n-1}\setminus E\).

No full latitude \(L_s\) can be contained in \(E\). Otherwise \(FG\) would vanish on the union of \(L_u\) for all \(u\in L_s\). This union has interior: for every \(w\) sufficiently near \(s\) with \(w\ne s\), the constraints \(u\cdot s=u\cdot w=1/2\) have a unit solution. Its projection onto \(\mathrm{span}\{s,w\}\) can be \((s+w)/(2(1+s\cdot w))\), of norm less than one, and a perpendicular component supplies the remaining norm. Analyticity would make \(FG\) identically zero. Since \(E\) is analytic, each \(s\in E\) therefore has parents \(u,v\notin E\), by the same connected-latitude argument.

Use the same ratio formula with these already extended parents to continue across \(E\). To justify consistency on overlap, the triad identity holds on every triad with all directions outside \(E\), by density from triads in \(O\). Each of the three coordinate projections of the triad manifold onto the sphere is an open submersion, so simultaneously requiring the three projected directions to belong to \(O\) indeed gives a dense open family. Thus the second extension agrees on the dense complement of \(E\) and gives a continuous nonvanishing ratio on the whole sphere. The identity extends to all triads by continuity. Since \(G=qF\) on a dense open set, it holds everywhere. Experiment 1 finishes the theorem.

**What worked.** Even if an entire latitude consists of original angular zeros, two successive steps reach nonzero directions. This excludes false phase freedom from disconnected nodal regions or vortices at isolated angular zeros.

**Quantitative zero-free version.** When both columns are zero-free and the ratios \(T_G/T_F\) satisfy \(|\log|T_G/T_F||\le\eta\) and \(|\arg(T_G/T_F)|\le\eta<\pi\) in principal argument on every triad, the same proof gives
\[
 \|\log|G/F|\|_2\le64\eta/5,\qquad
 \|\phi-c\cdot\omega\|_2\le64\eta/5
\]
with normalized sphere measure and a suitable continuous lift and real \(c\). Indeed the averaged right sides have norm \(\le\eta\); after fixing the lift using connectedness, invert \(I+2M\) on all harmonics and \(2M-I\) on the orthogonal complement of degree one. The \(5/64\) spectral gap suffices in both estimates. The stability estimate uses relative errors and does not extend directly to data with zeros.

## Experiment 3. Translate column equivalence into a material statement

Translating a physical obstacle by \(z\) multiplies its column by \(e^{ik(d-\omega)\cdot z}\). Its forward reading stays fixed and the whole cubic array acquires just one constant factor \(e^{ikd\cdot z}\). Conversely, suppose \(F_K(d)=F_D(d)\) and \(T_{F_K}=\lambda T_{F_D}\) for one \(|\lambda|=1\). Dividing \(F_K\) by \(\lambda\) and using the theorem gives \(F_K=\lambda e^{ic\cdot\omega}F_D\). The nonzero forward reading (optical theorem for a nonempty soft obstacle) yields \(\lambda=e^{-ic\cdot d}\). Hence \(F_K\) is exactly the column for \(D-c/k\), with the same prescribed incident direction. This proves both implications without a geometric symmetry assumption on either material.

For example, let \(D\) be one soft ellipsoid in \(n\ge3\), of any size or eccentricity, and let \(K\) be any smooth admissible soft obstacle of arbitrary size and component count. The one-plane-wave all-rival ellipsoid result in the scratchpad now implies that equality of the translation-invariant cubic data and the forward reading forces \(K\) to be a translate of that ellipsoid. In particular no strict buried competitor \(K\) can share these data, since a strict inclusion of the regular open solids makes its volume strictly smaller. The argument applies in the same way to any true shape already proved unique against arbitrary rivals at the given frequency. [All-rival ellipsoid proof](../scratchpad/soft-confocal-ellipsoid-all-k.md)

**What worked.** The forward sample fixes the residual constant phase, turning a mathematical linear angular phase into the precise physical translation law. This proves that dropping absolute spatial phase in this manner costs only the location in the established identifiable classes.

**What remains.** A symmetric column need not be produced by a symmetric obstacle by this argument alone. For a general pair the result reduces indistinguishability to the original one-wave inverse problem modulo translations; it does not rule out all physically distinct generators.

## Experiment 4. Why the planar latitude argument fails

In two dimensions the sample is \(T_F(\theta)=F(\theta-\pi/3)F(\theta+\pi/3)\overline{F(\theta)}\). For real phase differences the functional equation admits all harmonics \(m\equiv\pm1\bmod 6\), including \(5\). For instance \(F=1\) and \(G=e^{i\eta\cos(5\theta)}\), \(\eta\ne0\), have the same triple products with different angular phases.

Even far fields of *compact sources* admit this ambiguity. Put \(\zeta=e^{i\pi/3}\), choose real \(0<a<1\), set \(b(z)=(z-a)/(1-az)\), and define on the unit circle
\[
 q(z)=\prod_{j=0}^5 b(\zeta^j z)^{m_j},\qquad(m_0,\ldots,m_5)=(1,1,0,-1,-1,0).
\]
Then \(|q|=1\) and \(q(\zeta z)q(\zeta^{-1}z)=q(z)\) since \(m_{j-1}+m_{j+1}=m_j\) cyclically. Write this nonconstant rational function as \(G/F\) for ordinary polynomials with no unit-circle zeros. The two finite Fourier patterns yield identical cubic data. Their ratio has genuine finite poles off the unit circle, whereas the angular translation factor \(e^{ic\cdot\omega}\) extends holomorphically throughout the punctured \(z\)-plane, so it is not a translation phase. Both finite Fourier patterns can be generated by a smooth single-layer density on one circle: choose its radius so that the finitely many required \(J_m(kr)\) do not vanish and divide their angular coefficients by the corresponding nonzero far-field multipliers.

**What worked.** The failure survives the exponential-type constraints of compact acoustic sources. **Where it stops.** These are source patterns. No pair of soft material obstacles satisfying the required physical boundary condition was constructed.

## Experiment 5. A strict buried soft obstacle with the same nonzero averaged cubic

For every prescribed \(k>0,d\) in three dimensions there are two strictly nested smooth sound-soft ball arrays whose *single group-averaged* cubics \(B(F)=\int_{O(3)}T_F(Au,Av)\,dA\) agree exactly at a nonzero value. Their forward readings differ. Thus orientation averaging can genuinely erase the distinction between a generator and a buried candidate.

Take three centers \(c_j=L_j d\), with \(kL_j=2\pi(j-1)(N+1/3)\), \(j=1,2,3\), and \(N\) a large positive integer. Write \(p_j=e^{ikL_j}\), so the three values are the cube roots \(1,\zeta,\zeta^2\). Give the balls radii \(\epsilon a_j\) with \(a\) in a compact neighborhood of \(a^0=(1,1,2)\) in the positive octant. Keep \(N\) fixed when sending \(\epsilon\) to zero. Then
\[
 \epsilon^{-1} F_{\epsilon,a}(\omega)
 =P_a(\omega)+O_N(\epsilon),\qquad
 P_a(\omega)=-\sum_{j=1}^3 a_j p_j e^{-ik \omega\cdot c_j},
\]
in \(C^1\) in the three real \(a_j\), uniformly in \(\omega\). To verify the differentiated version of the [small-ball calculation](disconnected-parity.md), use single-layer potentials \(\epsilon a_j\int_{S^2}\Phi_k(x-c_j-\epsilon a_js)h_j(s)\,dS\). On the \(i\)th unit reporting sphere the diagonal rescaled kernel is \(e^{ik\epsilon a_i|t-s|}/(4\pi|t-s|)\). Its difference from the static layer and its \(a_i\)-derivative are \(O_N(\epsilon)\) in \(H^{-1/2}\to H^{1/2}\), by the weak-kernel bounds given there. Each off-diagonal kernel is smooth with its first parameter derivatives \(O_N(\epsilon)\). The right side \(-p(c_i+\epsilon a_it)\) is \(-p_i+O_N(\epsilon)\) in the same \(C^1\) sense. Inverting the uniformly small perturbation of the static sphere layers therefore gives \(h_j=-p_j+O_N(\epsilon)\) with first parameter derivatives \(O_N(\epsilon)\), and the smooth far-field test phases yield the asserted estimate. All arrays are full-dimensional smooth obstacles for \(\epsilon>0\).

For the leading column \(P_a\), a term with indices \(i,j,l\) in its cubic has angular multiplier
\[
 \int_{O(3)}e^{-ikd\cdot A[(L_i-L_l)u+(L_j-L_l)v]}\,dA
 = \operatorname{sinc}\!\big(k|(L_i-L_l)u+(L_j-L_l)v|\big).
\]
This is the spherical average of a plane wave, \(\operatorname{sinc}(r)=\sin(r)/r\) and \(\operatorname{sinc}(0)=1\). Unless all three indices coincide, the argument is at least \(2\pi(N+1/3)/\sqrt{2}\), because \(u\cdot v=-1/2\). All mixed terms and their first derivatives in \(a\) are therefore \(O(1/N)\). Only the diagonal terms persist:
\[
 \epsilon^{-3} B(F_{\epsilon,a})=-\sum_j a_j^3p_j+O(1/N)+O_N(\epsilon)
\]
in \(C^1\) on the same neighborhood. The leading scalar at \(a^0\) is \(-7\zeta^2\ne0\). Its real differential into \(\mathbb C\simeq\mathbb R^2\) has columns \(-3p_1,-3p_2,-12p_3\), so has rank two and kernel spanned by \((1,1,1/4)\). First choose \(N\) large and then \(\epsilon>0\) small. Rank two, a kernel with a strictly positive spanning vector, and the nonzero value persist for the *exact* physical cubic by continuity. The implicit function theorem now gives a smooth exact level curve through \(a^0\) whose derivative has all entries positive in one orientation. A short segment increases the three radii strictly. The inner solid is strictly buried in the outer one, component by component, while the cubic stays exactly the same.

The same \(C^1\) estimate at \(\omega=d\) gives \(\epsilon^{-1}F_{\epsilon,a}(d)=-\sum_j a_j+O_N(\epsilon)\). Its real derivative along the positive tangent is strictly negative after shrinking \(\epsilon\) if necessary. Taking a sufficiently short nonzero step makes the two forward readings different.

As a numerical check on the finite leading sum, taking \(N=12\) and \(a=a^0\) gives \(B(P_a)=3.5167634+6.0331428i\). Summing the 27 sinc terms and differentiating the cubic monomials gives kernel vector \((1,0.9957778,0.2499961)\), normalized at its first entry. The analytic two-limit argument establishes existence for positive ball radius; these numbers test the point-array calculation only.

**What worked.** Phase alignment at three physically separated centers makes the complex differential of the averaged cubic cancel in a strictly outward material direction. An exact level curve upgrades that differential cancellation to a pair of smooth obstacles with identical nonzero statistic. **Where it stops.** Only the one averaged cubic is fixed. The changed forward reading distinguishes the pair with the prescribed incident wave, so it supplies no counterexample to Problem 1.
