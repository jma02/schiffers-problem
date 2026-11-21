# Distinct compatible rotational axes in three dimensions must meet at one point

Fix \(k>0\), one incident traveling plane wave of direction \(d\), and a nonzero measured far field \(F\). Suppose \(F\) can be produced by bounded obstacles of revolution under a homogeneous soft or hard condition. Each axis belongs to an obstacle giving this same *single* datum. Two different compatible axes must intersect. About their intersection the translated far-field harmonic blocks satisfy \(C^{n+1}/(n!)^{3/2}\) bounds, and the outgoing scattered field has single-valued real-analytic continuation through \(\mathbb R^3\setminus\{o\}\). All compatible axes are concurrent if there are at least two different ones. The incident direction need not lie in a plane with the axes and the individual obstacle boundary types can be different.

## 1. Complex rotations bound a physical column

Place the origin on the geometric axis \(a\) of one realization, \(a\) a unit vector. Let \({\cal Q}=\{\zeta\in\mathbb C^3:\zeta\cdot\zeta=1\}\), using the bilinear dot. The two-direction kernel \(A(\zeta,\eta)\) is holomorphic on \({\cal Q}^2\) with
\[
               |A(\zeta,\eta)|\le C\exp\bigl(C(|\zeta|+|\eta|)\bigr).
\]
Indeed solve the physical fixed-obstacle exterior boundary problem with the traces of \(e^{ik\eta\cdot x}\). The bounded linear map from these data to physical Cauchy data on a fixed surrounding real sphere gives the stated exponential dependence on \(\eta\), uniformly in angle; normal derivatives produce only polynomial factors. Its far-field boundary integral against \(e^{-ik\zeta\cdot x}\) gives the bound in \(\zeta\) and joint holomorphy. This uses the actual other incidence columns to infer an a priori estimate for the measured column. Those other columns are not measurements. Real rotation invariance \(A(R\zeta,R\eta)=A(\zeta,\eta)\) about \(a\) extends first to \({\cal Q}^2\) by real uniqueness, then to all complex transverse rotations by the one-variable identity theorem.

Choose perpendicular orthonormal real coordinates and let \(u,v\) be the two transverse null coordinates of \(\zeta\), with \(uv=1-(a\cdot\zeta)^2\). A complex rotation replaces them by \(t u,t^{-1}v\). Apply the kernel bound at the rotated observation and rotated incident direction \(d\). For positive real \(t\), all terms except \(a\cdot\zeta\) cost at most an absolute constant times \(1+t(1+|u|)+t^{-1}(1+|v|)\). Optimizing and using \(|u|+|v|\le C|\zeta|\) yields
\[
     |F_a(\zeta)|\le C\exp\{C(1+|a\cdot\zeta|+\sqrt{|\zeta|})\}.           \tag{1}
\]
Here \(F_a\) denotes the measured field translated to the selected origin on the axis, up to an irrelevant constant incident phase. This estimate is uniform for the one fixed real \(d\), including axial and transverse incidence.

**What worked.** The complex rotation rotates the incident direction together with the observation direction in the actual kernel. Balancing the costs in both factors produces the square root in (1).

**Where it stops.** With only one axis, (1) does not remove its linear longitudinal cost.

## 2. Intersecting axes, with no assumption on their incidence plane

Take the common intersection as origin; \(a,b\) are nonparallel axis directions. Set \(z=a\cdot\zeta,\ w=b\cdot\zeta\), \(y=n\cdot\zeta\) with \(n\) the unit normal to their span. The quadric equation becomes
\[
              y^2=1-Q(z,w),
\]
where \(Q\) is positive definite on real argument, with both pure-square coefficients nonzero. In particular \(|\zeta|\le C(1+|z|+|w|)\). The reflection \(\sigma\) changes the sign of \(y\). Every holomorphic \(F\) on \({\cal Q}\) decomposes as
\[
           F(\zeta)=g(z,w)+y\,h(z,w)
\]
with \(g,h\) entire. Off the branch these are the sheet average and the divided sheet difference. At \(Q=1\) the branch is smooth; using \(y\) as the local transverse parameter the even Taylor series and the odd Taylor series divided by \(y\) both descend across it. This decomposition does not require reflection symmetry of \(F\).

For \(p+q=m\) choose Cauchy radii \((m^2,m)\) when \(p\ge q\), or \((m,m^2)\) otherwise. On either torus \(|y|\asymp m^2\) for large \(m\), since the quadratic term of the larger variable dominates uniformly. Either axis estimate (1) can be used, hence at each sheet \(F=O(e^{C m})\) on these tori. The same bound holds for \(g,h\). Thus their bivariate Taylor coefficients satisfy
\[
             |g_{pq}|+|h_{pq}|
                 \le C^{m+1}m^{-m-\max(p,q)}
                 \le C^{m+1}(m!)^{-3/2}.                           \tag{2}
\]
The degree-\(\ell\) spherical projection on the real sphere annihilates all coordinate polynomials of degree below \(\ell\). The surviving Taylor terms of \(g\) have \(m\ge\ell\), and those of \(yh\) have \(m\ge\ell-1\). Real \(|z|,|w|,|y|\le1\) and the polynomial number of terms per degree give \(\|\Pi_\ell F\|_2\le C^{\ell+1}/(\ell!)^{3/2}\). The physical radial outgoing Hankel factors on any closed interval of positive radii cost at most \(C_I^{\ell+1}\ell!\), including any fixed number of derivatives up to polynomial factors. The addition theorem bounds each fixed spherical derivative polynomially. Consequently the entire outgoing expansion and all its fixed real derivatives converge on compact subsets of punctured space. Its sum solves Helmholtz, is real analytic, and agrees with the exterior germ by radial separation and Rellich. The puncture is genuine: an everywhere regular outgoing solution vanishes, whereas a nonempty physical soft or hard obstacle cannot have zero far field for a traveling plane wave. [Fixed-argument Bessel asymptotics](https://dlmf.nist.gov/10.19)

**What worked.** On highly unequal Cauchy radii one axis has only linear cost \(O(m)\) and the other coordinate costs through a square root. Treating the odd part separately removes the shared-meridian restriction.

**Where it stops.** The exponent \(3/2\) leaves a half factorial after radial propagation. This alone does not imply the stronger two-factorial ball characterization.

## 3. Skew axes give an impossible translation phase

Let the origins on the two nonparallel axes be their closest points. Their difference is \(\delta n\) with real \(\delta\), where \(n\) is the above unit normal. With the first origin write the measured column \(F\); with the second it is \(e^{ik\delta y}F\), up to a constant unit phase. Consider the sheet product
\[
                  G(z,w)=F(\zeta)F(\sigma\zeta).
\]
It is an entire function of \(z,w\), by the even descent used above, and is not identically zero: \({\cal Q}\) is connected and the product of two nonzero holomorphic functions cannot vanish identically. The two translation factors cancel in this product. Applying (1) to both factors in the first frame gives the bound with \(|z|\), and in the second frame gives the bound with \(|w|\). The same Cauchy tori as experiment 2 prove (2) for \(G\), hence
\[
       \log^+ |G(z,w)|\le C(1+|z|+|w|)^{2/3}+C.                   \tag{3}
\]
For example sum the degree series from (2) with Stirling's formula.

In particular \(r^{-1}\log|G(rz,rw)|\to0\) in \(L^1_{\rm loc}(\mathbb C^2)\) as real \(r\to\infty\). Here is the subharmonic compactness justification. These plurisubharmonic functions are bounded above by \(o(1)\) on each fixed compact. A fixed nonzero value \(G(z_0,w_0)\) gives values tending to zero at points \((z_0,w_0)/r\to0\), so the alternative of uniform convergence to \(-\infty\) on compact sets is excluded. For each locally integrable subsequential limit its upper regularized representative is \(\le0\), and the submean/Hartogs upper bound at this converging sequence of points gives value \(\ge0\) at the origin. The strong maximum principle gives the zero limit. These are the usual compactness and upper-limit properties for locally upper-bounded plurisubharmonic functions; they can also be read from submean inequalities on balls and the distributional positivity of complex Laplacians.

Choose real orthonormal coordinates with last direction \(n\), and parametrize the homogeneous null cone by
\[
      U(p,q)=(p^2-q^2,\ i(p^2+q^2),\ 2pq),\qquad (p,q)\in\mathbb C^2.
\]
Write \(Y=2pq,\ Z=a\cdot U,\ W=b\cdot U\). Where \(pq\ne0\), \((Z,W)\) are local holomorphic coordinates since they are an invertible linear transform of \((p^2,q^2)\). On every compact subset there, for large \(r\), set
\[
       \zeta_r(p,q)=r\bigl(U_1,U_2,\,Y\sqrt{1+1/(r^2Y^2)}\bigr)
       \ \in{\cal Q},
\]
using the square root near one. These charts agree on overlaps and \(\zeta_r/r\to U\). Let \(H_r=r^{-1}\log|F(\zeta_r(p,q))|\). It is locally plurisubharmonic for sufficiently large \(r\) and has a uniform upper bound there. The exact identity
\[
      H_r(p,q)+H_r(p,-q)=r^{-1}\log|G(rZ,rW)|
\]
has right side converging to zero locally in \(L^1\), since \((Z,W)\) are local coordinates. Neither summand can escape to \(-\infty\) locally while the other is bounded above. A diagonal subsequence converges locally in \(L^1\) on \((\mathbb C^*)^2\) to a plurisubharmonic representative \(H\) satisfying \(H(p,q)+H(p,-q)=0\). Thus \(H\) is pluriharmonic, by distributional positivity of the complex Hessians of both summands. Estimate (1) and its reflected upper bound show \(|H|\le C(|p|^2+|q|^2)\). Both \(H\) and \(-H\) therefore admit their removable plurisubharmonic extensions through the coordinate axes, including the origin; their distributional sum is zero, so the extension is everywhere pluriharmonic.

An entire pluriharmonic function on \(\mathbb C^2\) with this two-sided quadratic bound is the real part of a homogeneous holomorphic quadratic. Indeed it has a global holomorphic primitive for its complex differential and, as an ordinary real harmonic function, is a polynomial of degree at most two by the interior derivative estimates on growing balls. The bound at the origin eliminates constant and linear terms. The change \(q\mapsto-q\) negates \(H\), leaving \(H=\Re(c\,2pq)=\Re(c Y)\) for a constant \(c\in\mathbb C\).

Passing the smooth upper bounds (1) to the limits in the two centered frames gives everywhere on the null cone
\[
        H(U)\le C|a\cdot U|,\qquad
        H(U)+\Re(ik\delta Y)\le C|b\cdot U|.
\]
They first hold almost everywhere by local \(L^1\) convergence and then everywhere by continuity of both sides. On the null complex line \(a\cdot U=0\), the normal coordinate \(Y\) takes every complex value: multiply any nonzero transverse null vector by a complex scalar. Therefore \(\Re(cY)\le0\) for all \(Y\), implying \(c=0\). The second inequality on the analogous line perpendicular to \(b\) now forces \(\delta=0\). This contradicts skewness. No assertion about arbitrary compact scattering carriers is used in this argument.

**What worked.** The sheet product cancels the affine translation phase. Its strict sublinear exponential growth forces the leading logarithmic growth of each individual sheet to be pluriharmonic on the null cone. Complex transverse directions for the two axes then fix the translation. For the local compactness, submean bounds, and removable extension used above, see [Demailly, Complex Analytic and Differential Geometry, Chapter I](https://www-fourier.ujf-grenoble.fr/~demailly/source_files/analgeom/agbook.pdf).

**Where it stops.** The scalar product alone does not imply sublinear growth of its individual factors; reciprocal exponential factors can cancel in a product. The two separate axis bounds are needed in the last step.

## 4. Parallel axes and concurrency

For parallel distinct axes choose closest points separated by \(h e_1,\ h\ne0\), with \(e_1\) transverse to the common direction \(a\), and complete with \(e_2\). Take a real latitude \(x\in(-1,1)\) on which \(F\) is not identically zero. Put
\[
 \zeta(t)=x a+\tfrac12(t+(1-x^2)/t)e_1+
                  \tfrac1{2i}(t-(1-x^2)/t)e_2,\quad t\in\mathbb C^*.
\]
For \(f(t)=F(\zeta(t))\), both \(f(t)\) and \(e^{ik h(t+(1-x^2)/t)/2}f(t)\) have \(\log^+\le C(1+\sqrt{|t|})\) for large \(|t|\) by (1), and \(f\) is not identically zero. On the fixed positive-angle sector where \(\Re(ikht/2)\ge c_0|t|\), this gives \(\log|f(t)|\le-c_0|t|+O(\sqrt{|t|})\); on the rest of the circle \(\log|f|\le O(\sqrt{|t|})\). The circle mean would consequently be \(\le-c_1|t|\) at all large radii. The circle mean of a nontrivial holomorphic function's logarithm on an annulus is convex in log radius by the annular Jensen formula, so at every large radius it is bounded below by a finite affine function of \(\log|t|\), a contradiction.

For any two distinct possible axes, experiments 3–4 leave only intersection, and experiment 2 gives a nonremovable point there. A second different intersection point is impossible. The two single-valued continuations would agree on the connected complement of the two points by real analytic uniqueness, and together would supply an entire outgoing extension. Thus, whenever there are at least two different compatible axes, all such axes contain the same data-determined point.

**What worked.** The complex latitude distinguishes translated parallel axes by elementary one-variable logarithmic convexity. Agreement of two punctured continuations then gives concurrency without any combinatorics of line intersections.

**Where it stops.** A point-supported continuation by itself does not identify which concurrent axes occur or the shape of an individual rival.

## 5. A data test for the axis in the nonpoint case

For any trial affine line \(\ell=o+\mathbb R a\), test (1) after multiplying \(F(\zeta)\) by \(e^{ik o\cdot\zeta}\). Changing \(o\) along \(\ell\) only changes the harmless linear longitudinal constant. The real measured column determines its entire continuation to \({\cal Q}\) by real analytic uniqueness. The test requires exact growth at arbitrarily high complex directions. Experiments 2–4 used only this bound for each trial line once it was obtained; hence they apply equally to all *passing lines*, whether or not individual trial obstacles are known. Whenever the outgoing germ has no continuation on punctured space about any center, at most one affine line passes. Under the promise of at least one body of revolution, its entire unknown axis is consequently identified by the one column in this case.

In the multiple-line case the common point \(o\) is computable from the translated spherical harmonic blocks. Write \(F_b=e^{ikb\cdot\omega}F\) and
\[
     R_F(b)=\frac2k\limsup_{\ell\to\infty}
             \bigl[\Gamma(\ell+1/2)\|\Pi_\ell F_b\|_2\bigr]^{1/\ell}.
\]
The fixed-argument Hankel test gives the infimum radius admitting single-valued exterior continuation about \(b\), as in [the focal-carrier calculation](focal-carrier.md). When there is a single genuine puncture \(o\), \(R_F(b)=|b-o|\): all larger closed balls contain \(o\), and an outgoing continuation outside a smaller ball would glue with the punctured continuation through \(o\) on their connected overlap. Thus \(o\) is the unique zero of this data-defined function.

**What worked.** The growth criterion is intrinsic to the measured column and can eliminate every incorrect trial axis when the data do not have a point carrier.

**Where it stops.** If there is a unique passing line, the growth test alone does not distinguish different obstacle profiles around that same line. A quantitative test with noisy measurements would also require estimates at finite angular order.

## 6. A nonanalytic generating curve gives a unique unknown axis

If a true \(C^2\) body of revolution had a second passing trial line, the genuine outgoing field would continue throughout space punctured at their intersection \(o\) on its true axis. In cylindrical coordinates \((z,\rho,\varphi)\) about this line, let \(W(z,\rho)\) be the azimuthal average of the continued *total* field. It is analytic away from the puncture in ordinary Cartesian coordinates, and real analytic in \((z,\rho)\) with
\[
     W_{zz}+W_{\rho\rho}+\rho^{-1}W_\rho+k^2W=0\qquad(\rho>0).
\]
Every azimuth over a given generating-curve point is on the physical wall. Thus the averaged field satisfies the true homogeneous boundary condition along each profile, since averaging preserves normals under rotation. The physical and continued fields agree in the exterior minus \(o\) by continuation from infinity.

The two real phases of \(W\) are independent. Normalize away the constant incident translation phase. Its incident term is \(e^{ik(d\cdot a)z}J_0(k|d_\perp|\rho)\), and the averaged scattered part is outgoing and decays at large real radius. If \(d\cdot a\ne0\), at large axial points \(\rho=0\) the rotating incident phase immediately gives independence. If \(d\cdot a=0\), the incident term is real, nonzero on the axis; a fixed-phase total field must then be real, making its scattered part an identically zero real outgoing field. The entire incident \(J_0(k\rho)\) cannot itself have either boundary condition on a nonempty bounded smooth solid of revolution. For Dirichlet the wall would have cylindrical radius in a discrete set, impossible for a compact embedded surface. For Neumann, on the open subset off the axis with nonzero radial normal component, \(J'_0(k\rho)=0\) forces a locally cylindrical wall with \(|\nu_\perp|=1\). Hence the continuous quantity \(|\nu_\perp|\) takes only the values zero and one everywhere (on the axis a smooth rotational wall has axial normal). It is constant on each connected component. The zero case gives a compact surface in a horizontal plane, and the unit case puts the axial direction tangent everywhere despite a maximum of the axial coordinate. Both are impossible.

At every profile point \(\rho>0\) the [planar wall-germ argument](planar-wall-germs.md) applies to \(W\). The analytic first-order term \(\rho^{-1}W_\rho\) leaves the harmonic leading homogeneous polynomial of a nontrivial phase vanishing at the point unchanged. That argument makes the entire \(C^2\) profile locally real analytic for either boundary condition, including its critical points.

At a pole on the axis different from \(o\), one may also check analyticity directly. Take signed \(\rho\) in a fixed plane and translate the pole to \(z=0\). A smooth rotational wall there has \(z=g(\rho)\), \(g(0)=g'(0)=0\), with \(g\) even. A nontrivial real phase vanishing at the pole has leading homogeneous term a nonzero axisymmetric solid harmonic \(P\) of degree \(m\ge1\), proportional to \(r^m P_m(z/r)\) with \(P_m\) the Legendre polynomial. For Dirichlet, the horizontal tangent forces \(P_m(0)=0\); this is a simple root, so the implicit-function argument in \(w=g(\rho)/\rho\) from the planar proof applies. For Neumann the tangent forces \(P_m'(0)=0\), hence \(P_m(0)\ne0\). Use \(v_z=g'v_\rho\) for this real phase and the same blowup. The ratio of the scaled leading derivatives \(F=v_z/v_\rho\) in coordinates \(z=\rho w\) is analytic near \((0,0)\), vanishes at the origin, and \(F_w(0,0)=-m\). Indeed \(P(\rho,0)=A\rho^m\) with \(A\ne0\), and the axisymmetric harmonic equation gives \(P_{zz}(\rho,0)=-m^2 A\rho^{m-2}\). The blown-up equation is \(\rho w'+(m+1)w=R(\rho,w)\), with \(R(0,0)=R_w(0,0)=0\); the contraction proof in the linked note gives the unique analytic profile. Its evenness makes its Cartesian rotational surface real analytic.

Thus a single nonanalytic off-axis generating germ, or two nonanalytic poles at distinct physical points, guarantees that the true affine axis is the **unique passing line** in experiment 5. If the only nonanalytic pole is a given point, any second passing line must pass through that pole and the outgoing germ has its genuine puncture there.

**What worked.** One azimuthal average has a genuinely complex pair of real phases even under transverse incidence. Its two-dimensional leading harmonic polynomial controls the complete generating curve, including near an axial pole after imposing rotational regularity.

**Where it stops.** A puncture exactly at one nonanalytic pole is not removable by this local argument.

## 7. Higher-dimensional axes

For genuine bodies invariant under all rotations transverse to their respective axes, the intersection, concurrence and harmonic-block conclusions extend to every \(N\ge3\). First, (1) holds on the \(N\)-dimensional complex direction quadric. The real and imaginary parts of the transverse observation vector span at most two real transverse dimensions, so perform the same complex rotation in a real transverse two-plane containing them; the other incident components stay fixed. If they span a line, complete it to a transverse two-plane.

For distinct nonparallel disjoint axes take \(W=\operatorname{span}(a,b,o_b-o_a)\) using closest points, a real three-plane. For separate parallel axes take \(W\) to contain their direction and displacement plus one additional transverse direction. Choose \(s\in W^\perp\), \(|s|<1\), for which the restriction of the physical column to the real section \(s+W\) of the unit sphere is nonzero: the union of these slices contains an open dense part of the real sphere. On the complexified section the \(W\) coordinates satisfy the same quadratic equation as before with positive right side \(1-|s|^2\); rescale them by this fixed radius if desired. The two axis bounds apply there and the translation phase involves only \(W\). Experiments 3–4 exclude both arrangements.

For intersecting axes at \(o\), assume \(N\ge4\) and put \(S=\operatorname{span}(a,b,d)\). At least one true body, about \(a\), is invariant under the orthogonal group on \(S^\perp\). Indeed real axial rotations make each transverse sphere an orbit, and so every transverse reflection preserves its solid as well. The group also fixes \(d\), hence preserves the centered measured column. Thus on the real sphere \(F\) is an entire function \(g\) of \(z=a\cdot\zeta,\ w=b\cdot\zeta\), and, if present, \(u\) along the third direction of \(S\). To see the entire descent restrict to \(S\) plus one transverse coordinate \(y\); its square equals one minus the quadratic form of the \(S\) coordinates. The reflection in that transverse coordinate makes the divided odd part identically zero, so the even descent from experiment 2 applies. Every real point is equivalent to a point on this section, and complex uniqueness then recovers the full physical kernel column. Representatives on the section have \(|\zeta|\le C(1+|z|+|w|+|u|)\).

For a Taylor term \(z^p w^q u^l\) of total degree \(m\), give the \(u\) radius \(m^2\), the larger \(z,w\) exponent radius \(m^2\), and the other radius \(m\). The bound for \(g\) on the torus is \(e^{Cm}\) using (1) for the longitudinal coordinate of smaller radius. Its Cauchy coefficient is at most \(C^{m+1}m^{-m-l-\max(p,q)}\le C^{m+1}(m!)^{-3/2}\). The case with \(u\) absent is identical. As in experiment 2 this gives punctured continuation in the full physical dimension. The concurrence argument does not change.

If \(a,b,d\) are linearly independent, both true bodies in dimensions \(N\ge4\) are in fact balls centered at the intersection. In \(d^\perp\) their measured-data stabilizers contain respectively the rotations fixing the transverse projections of \(a\) and \(b\). These two vectors are nonparallel, and their stabilizers generate all \(SO(d^\perp)\) since \(\dim d^\perp\ge3\). This follows by the two-stabilizer Lie-algebra computation in [the zonal data proof](zonal-data.md). That result then forces every realizing body to be rotational about \(d\) through \(o\). Each of the two bodies is now invariant under two nonparallel full axial rotation groups, hence is a centered ball; equal radii follow by the radial energy argument when boundary type is shared. A mixed soft/hard pair is excluded by the same high-mode energy calculation with different endpoint conditions as in [the ellipsoid proof](focal-carrier.md). This Lie-group reduction has no three-dimensional counterpart for arbitrary axes since then \(\dim d^\perp=2\).

**What worked.** A nonzero affine three-dimensional angular slice retains a genuine skew translation. For intersecting physical bodies, invariance in the unused real transverse coordinates lets the full harmonic estimates descend to at most three complex variables.

**Where it stops.** In dimensions at least four with \(a,b,d\) linearly dependent the stabilizer argument alone does not force balls. The common-puncture conclusion still applies.

## 8. Many axes in one plane improve the measured angular decay

In dimension three suppose there are \(M\ge2\) distinct passing lines in one plane through the common center. Then
\[
            \|\Pi_n F\|_2\le C_M^{n+1}/(n!)^{\,2-1/M}.            \tag{4}
\]
Use real orthonormal coordinates \((z,w)\) in their plane and the same \(g+yh\) sheet decomposition as in experiment 2. Write the longitudinal linear forms as \(\ell_i(z,w)\). Rotate the planar coordinate basis so that all \(M\) zeros \(\ell_i(1,\beta_i)=0\) occur at finite, distinct real \(\beta_i\). Let \(P_n(z,w)\) be the homogeneous Taylor polynomial of degree \(n\) of either \(g\) or \(h\). For \(|t|=n^2\), \(|s-\beta_i|\le 1/n\), at \((z,w)=t(1,s)\) the longitudinal cost of axis \(i\) is \(O(n)\). Also \(|y|\asymp n^2\), because \(1+\beta_i^2>0\) and \(y^2=1-t^2(1+s^2)\). Estimate (1) gives \(|g|+|h|\le e^{C_M n}\) there. Cauchy in \(t\) gives
\[
      |P_n(1,s)|\le C_M^{n+1}n^{-2n}
                    \quad (|s-\beta_i|\le 1/n).
\]
Distribute total multiplicity \(n+1\) among these \(M\) points as equally as possible, with multiplicities \(m_i\). The derivative of order \(j<m_i\), divided by \(j!\), costs at most \(n^j\) on the preceding bound. To see that Hermite interpolation loses only \(C_M^{n+1}\) in addition, divide \(P_n(1,s)\) by \(\prod_i(s-\beta_i)^{m_i}\) and expand in principal parts at the nodes. At node \(i\), Taylor coefficients through degree \(n\) of \(\prod_{j\ne i}(s-\beta_j)^{-m_j}\) are bounded by \(C_M^{n+1}\) by Cauchy on a fixed circle clear of all other nodes. Thus every principal-part coefficient is bounded by \(C_M^{n+1}n^{-2n+\max_i(m_i-1)}\). Evaluate on a fixed circle enclosing all nodes with a fixed margin, then multiply back their degree-\(n+1\) denominator. Cauchy on this last circle bounds every coefficient of \(P_n\) by \(C_M^{n+1}n^{-(2-1/M)n}\). Finitely many small degrees are covered by changing the constant. As in experiment 2, retaining only Taylor degrees that can contribute to a spherical block proves (4).

For actual candidates, if there are infinitely many different meridian planes through the incident line at the common center, their reflections preserve \(F\). Two reflections compose to a rotation about \(d\); the closed group they generate on the circle contains all rotations when it contains infinitely many distinct reflections. Hence \(F\) is zonal and the zonal-data theorem makes every actual candidate rotational about \(d\). Every candidate also possessing a distinct nonparallel axis is then a ball centered at the common point. In the nonzonal case there are only finitely many such meridian planes. Thus if
\[
       \liminf_{n\to\infty}
       \frac{-\log\|\Pi_n F\|_2}{n\log n}<2
\]
in common-center coordinates, the number of physically compatible axis directions is finite: (4) bounds the number in each meridian plane. The zonal multiple-axis case with an actual ball has two-factorial decay and cannot meet this strict inequality. Zero blocks in this expression have numerator \(+\infty\).

**What worked.** A whole angular interval of width \(1/n\) near each of the distinct transverse directions makes *derivative* interpolation available. A point value at each direction alone would not suffice.

**Where it stops.** Infinitely many distinct passing directions give (4) for every finite \(M\). The constants can depend on their separation and this argument does not give finite exponential type at the limiting exponent two.
