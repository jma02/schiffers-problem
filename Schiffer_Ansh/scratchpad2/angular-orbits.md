# Which rotated directions belong to the same obstacle pair?

All frequencies and incident directions below are prescribed, and all far fields are full complex columns. The last two experiments concern a proposed limiting screen and an abstract scattering operator, respectively. Their conclusions have different scopes.

## 1. Count the rival shapes separately from the directions

Let a finite group \(G\) of Euclidean isometries preserve a fixed sound-soft obstacle \(W\). Place the origin at a common fixed point, obtained by averaging any orbit. Suppose a different obstacle \(K\) matches \(W\) at \(d\). Write \(G_K,G_d\) for the two stabilizers, \(q=|Gd|\) and \(p=|GK|\). Then this **fixed pair** matches in at least

\[
r=[G_K:G_K\cap G_d]\ \ge\ \lceil q/p\rceil
\]

distinct directions. Indeed, covariance gives the pairs \((gK,gd)\) with host \(W\). There are \([G:G_K\cap G_d]=p r\) such pairs, covering all \(q\) directions. The entries with first coordinate equal to \(K\) are precisely a full \(G_K\)-orbit of directions. Other, accidental coincidences could increase the count.

In a nonempty Dirichlet discrepancy component for this fixed pair, the \(r\) incident traveling waves yield \(r\) linearly independent complex eigenfunctions. A combination vanishing on the component continues into the connected exterior of the corresponding candidate. Its finite sum of distinct incoming planes would decay at infinity, contradicted by its mean square on expanding balls. If none of these directions are antipodal, their \(2r\) real phases are independent by applying the same test to the signed directions. The simple ground state is below \(k^2\) for any such discrepancy: the two real phases of even one physical wave are independent. For example, if a bounded comparison region contains the discrepancy and has \(\lambda_{r+1}>k^2\), the posited coincidence is impossible. The conclusion also applies when only a bound \(p\le P\) on the number of possible symmetry-related footprints is known, using \(r\ge\lceil q/P\rceil\). Counting \(q\) directions as though they all illuminated a fixed rival would be incorrect when \(p>1\).

There is a separate inference from [John's angular threshold](https://github.com/jma02/schiffers-problem/blob/9d89b8e/scratchpad/unconditional-round/115-angular-threshold.md). Use its notation, with \(s\ge2\), \(\mu=\lambda_{3s}(W)\), and a strictly buried matching solid. At parameters in its one-sided threshold interval where its excessive-count alternative has been excluded, put \(M=2^{s-2}\). Then

\[
 [G_d:G_d\cap G_K]\le M .
\]

Every member of this orbit is an actual match at the **same** \(d\). In particular when \(s=2\) every buried match is fixed by all host symmetries fixing the illumination. If the host stabilizer contains a cyclic group of prime order greater than \(M\), its generator fixes each such rival individually. This inheritance uses no symmetry assumption on the unknown filling. A symmetry moving \(d\) sends the first datum to a different experiment. For the host alone, its unique exceptional direction, when present, is fixed by all host symmetries, as already proved in [the deficient-direction argument](https://github.com/jma02/schiffers-problem/blob/9d89b8e/scratchpad/unique-deficient-direction.md). Thus the threshold bound also gives \(\operatorname{dist}(d,\operatorname{Fix}G)^2\le C(k^2-\mu)\) for an excessive count; a zero fixed subspace precludes that count throughout a uniform interval.

**What worked.** The two stabilizer indices distinguish same-candidate directions from same-direction candidates. The non-antipodal phase count and spectral test are applications of [the existing time-reversal result](../scratchpad/time-reversal.md) and [the exact orbit Gram rank](../scratchpad/soft-fixed-core-shell-modes.md). **What failed.** A count at a single incident direction bounds the second index, not \(p\). A host symmetry moving the incident direction can move every member of the one-column candidate list with it.

## 2. Reflection determines the limiting source on the whole interface

Consider the planar simple-third, two-cell setting of [John's slit theorem](https://github.com/jma02/schiffers-problem/blob/9d89b8e/scratchpad/unconditional-round/131-native-pair.md). In particular the proposed limiting native field is the physical outgoing screen field for a finite union \(\Sigma\) of disjoint compact analytic slits in the regular interface \(S\). Its real rotation is \(f+ib\), with \(f\) entire. On the slit complement both are free Helmholtz fields, and the compact physical source \(\sigma=(-\Delta-k^2)b\) is supported on \(\Sigma\). Assume the known host is preserved by reflection \(R\) about a line parallel to \(d_*\), the exceptional incident direction in that theorem. Center on this line. The host exterior field is invariant by uniqueness of the direct problem. Thus \(f\) is even globally by analytic continuation, its two sign cells and \(S\) are separately preserved, and \(b\) is even outside a large ball. No symmetry of any member of the approximating sequence is assumed.

**The screen and its scalar source are both reflection invariant.** In fact \(v=b-b\circ R\in H^1_{\rm loc}(\mathbb R^2)\) vanishes outside a ball and solves the free equation off \(\Sigma\cup R\Sigma\). When \(S\) is an arc ending on the wall, the compact union of slits stays in the interior of a single closed embedded subarc of \(S\). That subarc has connected complement in the full plane, even if the two attachments of the whole interface coincide. Continuation shows \(v=0\) off this subarc, hence everywhere as an \(H^1\) function. When \(S\) is a simple closed curve, let \(O\) be its bounded interior. This is the enclosed nodal cell: the host is a Jordan domain and \(S\) is its whole regular interior interface. The same continuation gives zero on the unbounded side. Thus \(v|_O\in H^1_0(O)\) is a Dirichlet eigenfunction at \(k^2\), or zero. The nonzero sign-definite Dirichlet eigenfunction \(f|_O\) spans that eigenspace, by positivity and simplicity of the ground state. Hence \(v|_O=cf\). Since \(v\) is reflection odd, \(f\) even and \(O\) preserved, \(c=0\). This closes the case in which the union of the candidate and reflected slits might cover the entire loop and an unrestricted layer source on that loop would have a nontrivial nullspace. Now \(b=b\circ R\) everywhere and \(R_*\sigma=\sigma\). The source has full support on every slit: in its interior the analytic conormal jump has at most one zero, and the endpoints are in the closure. Thus \(R\Sigma=\Sigma\).

The reflection maps every slit to another slit and preserves each tip order. A slit \(I\) mapped to itself must exchange its endpoints. Otherwise its arclength restriction is the identity and an arc of \(S\) lies on the mirror. There both the entire even \(f\) and its normal derivative would vanish, contradicting Cauchy uniqueness. On such an \(I\) there are stronger restrictions than the tip dichotomy alone:

* **Both tips have order \(1/2\).** Their orders agree and at least one is \(1/2\) by 131. Their leading source coefficients agree in reflected distance-to-tip coordinates.
* **The source has a strict constant sign throughout the open slit.** Parametrize by signed arclength about the midpoint. The conormal ratios \(r_+,r_-\) of 131 are well-defined independently of the common normal orientation and are each even: reflection preserves the two \(f\)-sign cells separately. A zero of \(r_+-r_-\) away from the midpoint would have a second mirror zero. A midpoint zero would have zero slopes on both faces. Both alternatives contradict the ratio coincidence theorem of [126](https://github.com/jma02/schiffers-problem/blob/9d89b8e/scratchpad/unconditional-round/126-plateau.md).
* **Each face ratio is strictly monotone on either open half of the slit.** If one nonconstant analytic ratio were nonmonotone on a half it would attain some regular level twice there. Choose that level regular also for the other ratio, avoiding the isolated critical values. Reflection gives at least four crossings of this one face within a symmetric compact subinterval of \(I\), contradicting inequality (2) of 126. Each stationary point on an open interval is a nondegenerate extremum by 126, so these half-slit derivatives are in fact nowhere zero. The midpoint is the only stationary point of each face ratio. In particular the slit plateau cannot be an extremum of the interface stream, since 126 forbids a zero face derivative on an extremal plateau.

If there is just one slit it must be reflection invariant. The one-signed estimate in 131 therefore applies even though **both** tips have square-root singularities. For any receiving direction \(\theta\), with \(L_\theta\) the projected width of that slit and \(kL_\theta<\pi\), it gives

\[
   |F(\theta)|\ge \cos(kL_\theta/2)\max_{\omega}|F(\omega)|.
\]

More generally the number of \(3/2\) tips is even, since such tips can occur only on slits exchanged in distinct mirror pairs. These are tests of a proposed limit for the one fixed wave.

**What worked.** Odd parity of the difference removes the entire possible interior ground-state ambiguity on a closed interface. The known two-face crossing count then gives signed and monotonic constraints even for a double-square-root slit. **What failed.** Reflection covariance alone gives no symmetry of an individual moving buried solid. The argument uses the prescribed limiting free fields and the regular two-cell structure. A general passive limit may have additional sources on gaps. Finite-frequency subcritical or high-index collisions need not have a native slit description.

## 3. One physical, fully symmetric operator can agree with a reciprocal unitary at just one direction

Use the normalized convention \(S=I+F\), with \(S\) unitary and \(JSJ=S^*\), \((Jv)(\omega)=\overline{v(-\omega)}\). Take \(S_1\) to be the **physical** scattering matrix of a centered three-dimensional sound-soft ball of sufficiently small positive \(x=ka\). For every specified \(d\) there exists a unitary \(S_2=I+F_2\), with jointly real-analytic far kernel and the same reciprocity identity, such that the two complete scattered columns agree **exactly at \(d\)**. Even the antipodal columns differ. The difference of the two operators is injective on square-integrable incident densities. No realization of \(S_2\) by another obstacle is asserted.

The sphere has multiplier \(s_l=-\overline{h_l^{(1)}(x)}/h_l^{(1)}(x)=e^{2i\delta_l}\) in degree \(l\), by its Dirichlet partial waves. Choose real phases near zero. Then \(\delta_0=-x\), \(\delta_1=O(x^3)\), \(\delta_2=O(x^5)\) as \(x\downarrow0\), by the small-argument Bessel expansions. For each such fixed \(x\), \(\delta_l\to0\) as \(l\to\infty\) by the fixed-argument large-order expansions. [Partial-wave representation](../scratchpad/modes.md) · [Bessel large-order limits](https://dlmf.nist.gov/10.19)

The antiunitary involution \(T=JS_1\) fixes the vectors \(i^l e^{-i\delta_l}Y\) for any real spherical harmonic \(Y\) of degree \(l\). Set \(z=\omega\cdot d\) and take a \(T\)-fixed zonal polynomial

\[
h_0(z)=c_0+c_1z+c_2P_2(z),\qquad c_l=r_l i^l e^{-i\delta_l},\quad r_l\in\mathbb R.
\]

Fix \(r_1=1\) and choose \(r_0,r_2\) so that \(h_0(1)=0\). The degree zero and two coefficient lines are independent over \(\mathbb R\), since \(\delta_0-\delta_2=-x+O(x^5)\). Neither of them is collinear with the degree-one line, so \(c_2\ne0\) and \(c_1/c_2\notin\mathbb R\). Therefore

\[
 h_0(z)=(z-1)\big(c_1+\tfrac32 c_2(z+1)\big)
\]

has its sole real zero at 1. In particular the zero set on the sphere is exactly \(\{d\}\).

There is a sequence of \(T\)-fixed finite harmonic polynomials \(h_j\) all vanishing at \(d\) whose **complex** span is dense in \(L^2(S^2)\). First approximate a \(T\)-fixed vector by harmonic truncations, which remain \(T\)-fixed. Correct the value of any one such truncation at \(d\) using one high even and one high odd normalized real zonal harmonic about \(d\), each multiplied by its \(T\)-fixed phase. Their values there have moduli proportional to \(\sqrt{2l+1}\), with lines approaching the real and imaginary axes. Real correction coefficients of order \(O(l^{-1/2})\) thus cancel any fixed complex error. This gives density in the real fixed subspace, which complexifies to the whole space by the involution identity. Use separability to choose a sequence.

Take strictly positive weights \(a_j\), including for \(h_0\), so that

\[
B=\sum_{j\ge0}a_j h_j\langle h_j,\cdot\rangle
\]

has \(\|B\|<1\) and its kernel converges uniformly on a fixed relatively compact complex neighborhood of the product of the real spheres. For instance choose each \(a_j\) small compared to \(2^{-j}/(1+\sup|h_j|^2)\) on a conjugation-invariant neighborhood, then rescale the sum. Each polynomial and its conjugated real restriction extend holomorphically there. The resulting \(B\) is positive, injective by density, and commutes with \(T\). Let \(S_2=S_1e^{iB}\). Since \(T e^{iB}T=e^{-iB}\), \(J S_2 J=S_2^*\). Its far kernel is jointly real analytic: the power series for \(e^{iB}-I\) converges as an analytic kernel on a smaller complex neighborhood by repeated integration over real intermediate spheres, and composition with \(S_1=I+F_1\) preserves this property.

Write \(e^{iB}-I=b(B)B\); the smooth scalar factor \(b(s)=(e^{is}-1)/s\), continuously extended at zero, is nonvanishing on \([0,1]\). The formula still applies to a point input with \(B\delta_e\in L^2\), by direct kernel integration. At \(e=d\) this vector vanishes; at every \(e\ne d\) its value at \(e\) is \(\sum_j a_j|h_j(e)|^2\ge a_0|h_0(e)|^2>0\). Invertibility of \(b(B)\) proves the exact single-column claim. Injectivity on \(L^2\) follows from that of \(B\).

**What worked.** The reversal involution of a physical sphere has different phases in the even harmonic degrees 0 and 2. Those phases separate the two antipodal inputs in a reciprocal modification. This strengthens the [earlier structural example](../scratchpad/reciprocity-and-confinement.md) and the [infinite-rank construction](https://github.com/jma02/schiffers-problem/blob/9d89b8e/scratchpad/operator-control.md) by retaining an actual fully symmetric host and a single oriented coincidence with no square-integrable relative nullvector. **What failed.** Reciprocity determines a row at the reversed receiver. Converting it into any second column of the rival requires information beyond analyticity, unitarity, reciprocity and the host's physical symmetry. The example addresses these identities only. It supplies no counterexample to one-wave obstacle identification.

A separate agent checked the sphere multipliers, fixed-vector phases, density construction, reciprocity, analytic kernels and extension to Dirac columns. The [finite numerical check](angular_orbit_check.py) uses the rank-one modification formed from \(h_0\) at \(ka=0.01,0.04,0.08\). It gave \(|h_0(1)|<4\cdot10^{-15}\), \(|h_0(-1)|=2\) to displayed precision, nonreal second roots, and unitarity and reciprocity residuals below \(3\cdot10^{-16}\). This checks the isolated-zero and phase algebra. The infinite-dimensional injectivity uses the density argument above.

## 4. At any frequency a known analytic carrier reveals all of its occupied soft slits

Let \(\Gamma\) be a prescribed regular real-analytic embedded Jordan curve in the plane. Let \(\Sigma\) be a nonempty finite union of disjoint, nondegenerate, closed proper subarcs of \(\Gamma\) with an open gap. Illuminate the sound-soft screen \(\Sigma\) by one specified traveling plane at any \(k>0\). From the exact complex far field, continue its physical total field in the unbounded exterior of \(\Gamma\) and take the exterior trace \(U\) on the curve. Then

\[
\Sigma=\overline{\operatorname{int}_{\Gamma}\{x\in\Gamma:U(x)=0\}}.
\]

Here it suffices to use equality of traces almost everywhere on relatively open arcs. The finite-energy Dirichlet screen field is in \(H^1_{\rm loc}(\mathbb R^2)\) by matching its two homogeneous traces. At endpoints the usual local finite-energy condition fills in the point, which has zero \(H^1\) capacity. The field is free on the slit complement and is smooth up to each open slit face. Rellich and continuation give the exterior field from its measured column. A filled Jordan obstacle with outer wall \(\Gamma\) has identically zero exterior trace there, and is also distinguished from every such proper screen by the same test.

Indeed \(U=0\) on every slit interior. If it vanished on an open subarc of a free gap, it would vanish along that whole gap, since the gap is in the physical domain and the carrier is analytic. At an endpoint shared with the neighboring slit, the restriction of the field to the exterior side of \(\Gamma\) then has zero Dirichlet trace on an entire analytic boundary chart. By analytic Dirichlet boundary regularity it extends across the chart as a free Helmholtz solution. On the gap this extension equals the original physical field on both sides, so it equals the physical field on the entire interior half-chart by unique continuation. The conormal jump across the open slit vanishes on a neighborhood of that end. Each of its two face conormals is analytic along the open slit by the same boundary regularity. Their difference consequently vanishes everywhere on its interior.

The physical field therefore solves the free equation through that slit. At the far endpoint the only possible local source is the point itself, since the adjacent gap is free. A point-supported \(H^{-1}_{\rm loc}\) distribution in the plane is zero by zero capacity. Equivalently one can use the removable isolated singularity theorem for finite-energy Helmholtz fields. The trace now continues as zero into the next gap. Propagating around the finitely many arcs would remove every source, giving an entire outgoing scattered field, hence zero by Rellich. The remaining incident traveling plane is nowhere zero on the nonempty screen. This contradiction proves the formula. The same proof shows that the jump cannot vanish identically on the interior of any occupied component: such a component would be removable along its interior and at its two tips, propagating zero trace into a gap.

**What worked.** Analyticity of the known carrier prevents a silent gap next to an active slit. The argument shares the local transmission mechanism of [John's terminal-wall test](https://github.com/jma02/schiffers-problem/blob/9d89b8e/scratchpad/unconditional-round/122-terminal.md), and 119 already recovers the selected limiting screen from its trace in the two-cell setting. Here no limiting sequence, spectral threshold, entire real phase, tip-order assumption, nonresonance, shape symmetry or separate source inversion is needed. In particular, a reflected column invariant under an incident-preserving symmetry of the known carrier forces that actual screen to possess the symmetry. **Where it stops.** The carrier is specified in advance and the claim concerns screens of zero area. Inferring a general buried two-dimensional solid, or its unknown carrier, from the host column is a different problem. The displayed reconstruction uses exact continuation and gives no stability estimate.
