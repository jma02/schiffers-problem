# Relative capacity gaps at a fixed small positive frequency

Consider a sound-soft plane wave in three dimensions, with incident direction \(d\), receiver \(\omega\), and far field normalized by \(e^{ikr}/r\). Write \(\gamma=1/(4\pi)\), and use the energy normalization \({\rm cap}(B_s)=4\pi s\). Fix \(k,R>0\) with \(kR\le1/12\). Among smooth strictly nested pairs \(K\Subset D^\circ\subset B_R\), the ratio
\[
 { \Re[-(F_D(\omega,d)-F_K(\omega,d))/\gamma]\over
              {\rm cap}(D)-{\rm cap}(K)}
\]
is unbounded. One sequence works simultaneously for **all** \(d,\omega\). Both solids can be connected with connected exteriors. For star-shaped pairs a uniform upper bound exists and tends to one as \(kR\to0\). These results distinguish the shape dependence of the dynamic pressure from the [unrestricted positive lower bound](nested-gaussian-pressure.md), Experiment 6.

## Exponential separation of the positive elliptic lifts

Rescale the enclosing radius to one for the geometric argument. For \(E\subset B_1\), let \(h_t\) solve \(\Delta h_t=t h_t\) in \(B_4\setminus E\), equal to zero on \(E\) and one on the radius-four guard. Use \(t=-k^2,0,\lambda\), where \(\lambda>0\); here \(k\) is the rescaled frequency. All are strictly positive by the subcritical Dirichlet maximum principle. For \(\alpha=\lambda/(\lambda+k^2)\), the geometric mean \(w=h_{-k^2}^\alpha h_\lambda^{1-\alpha}\) extends continuously to the same boundary data. Its logarithmic derivative gives
\[
 {\Delta w\over w}
 =-\alpha(1-\alpha)|\nabla\log h_{-k^2}-\nabla\log h_\lambda|^2\le0 .
\]
Thus \(w\ge h_0\) and, at every fluid point,
\[
 \log{h_{-k^2}\over h_0}\ \ge\ {k^2\over\lambda}
                  \log{h_0\over h_\lambda}.                         \tag{1}
\]

For each small \(\epsilon\) make a passage of width comparable to \(\epsilon\) with a blind end and exactly one mouth to the open exterior. In a fixed interior rectangular box put \(M\asymp\epsilon^{-2}\) parallel straight lanes of length bounded above and below. Their transverse centers run through a rectangular lattice of spacing \(10\epsilon\), visited by a nearest-neighbor serpentine path row by row. Connect adjacent lane ends by semicircular bends alternately on the right and left. Bends on each face join disjoint nearest-neighbor lattice edges without intersections. Smooth each straight-to-bend join in an \(O(\epsilon)\) neighborhood. A tube of radius \(\epsilon/4\) around this curve, with a rounded cap at its blind end, stays embedded. At the other end continue it a bounded distance to a single mouth through the surrounding rounded box of solid material. One may extend the last lane along its own axis beyond the ends of all the other bends, then round the mouth. Keep all the material strictly within \(B_1\) and a fixed smooth major face around the outlet. The resulting solid \(E_\epsilon\) and its exterior are connected. Choose \(x_\epsilon\) at fixed multiples of \(\epsilon\) from the blind cap and its sides.

There are uniform \(C_0,b>0\) such that
\[
 h_0(x_\epsilon)\ \ge e^{-C_0 M/\epsilon},\qquad
 h_\lambda(x_\epsilon)\ \le [3/\cosh(b\sqrt{\lambda/3})]^{M-2}
 \quad\text{if the bracket is below }1 .                             \tag{2}
\]
For the lower bound, along the centerline and through the throat to a point at \(|x|=2\), one needs at most \(C M/\epsilon\) overlapping balls of radius \(c\epsilon\) whose doubled balls stay in the fluid. The exterior part is chosen straight with uniform clearance once beyond the box. At the final point \(h_0\ge1/2\) by comparison with the whole-space harmonic escape potential of \(B_1\). The interior harmonic Harnack inequality on each ball proves the first estimate.

For the second, put a separating cross-section through each U-bend. Consecutive separators lie on opposite end faces of the fixed lane box at distance \(>2b\). Up to the next separator, the maximum of \(h_\lambda\) is bounded by its supremum \(s\) on that separator, since all other walls of this prefix have zero values. Intersect the prefix with a radius-\(b\) ball centered at any point of the preceding separator. The new boundary on the sphere has values at most \(s\), and on material the value is zero. The positive whole-ball solution
\[
   v(y)=s\,{\sum_{i=1}^3\cosh(\sqrt\lambda(y_i-y_{0,i}))\over
                       \cosh(b\sqrt{\lambda/3})}
\]
has \(\Delta v=\lambda v\), and \(v\ge s\) on the sphere. It bounds \(h_\lambda\) in the intersection, even if that ball also meets neighboring turns of the passage. This proves the attenuation from one separator to the preceding one. Iterate and use the maximum principle in the blind-end prefix for (2).

Take \(\sqrt\lambda=A/\epsilon\), with \(A\) a sufficiently large fixed constant depending only on the geometric construction and \(C_0,b\). The two bounds yield \(\log(h_0/h_\lambda)(x_\epsilon)\ge cM/\epsilon\). Consequently (1) gives
\[
 {h_{-k^2}(x_\epsilon)\over h_0(x_\epsilon)}
             \ge \exp(c'k^2 M\epsilon)\ \longrightarrow\ \infty.      \tag{3}
\]
All comparisons are for classical elliptic equations. No frequency limit, random construction, or dependence on a conditional probability is involved.

## Reading the ratio on an actual scattering pair

For any incident direction \(e\), the guard inequality gives \(\Re U_E(e)\pm\Im U_E(e)\ge0.01\) on \(\partial B_4\). The same subcritical maximum principle inside gives
\[
 \Re U_E(e)\pm\Im U_E(e)\ \ge0.01\,h_{-k^2}.
\]
Let \(H_E=1-p_E\), the ordinary Newton escape potential with value one at infinity; on this guarded exterior \(H_E\le h_0\). For fixed \(\epsilon\) set \(x=x_\epsilon,\ E=E_\epsilon\), and add a physical ball \(B_r(x)\), with \(r\downarrow0\) after \(\epsilon\) is fixed. The two first variations are
\[
\begin{split}
 F_{E\cup B_r}(\omega,d)-F_E(\omega,d)
   &=-\gamma\,{\rm cap}(B_r) U_E(x,d)U_E(x,-\omega)
                                           +o({\rm cap}(B_r)),\\
 {\rm cap}(E\cup B_r)-{\rm cap}(E)
   &={\rm cap}(B_r) H_E(x)^2+o({\rm cap}(B_r)).
\end{split}
\]
For the first formula use the [scaled-layer insertion proof](soft-satellite-exterior-bridges.md), §1, and reciprocity of the exterior Dirichlet Green function. Its outgoing coefficient is \(\gamma U_E(x,-\omega)\). The error is uniform in both directions by compactness and smooth dependence on the direction parameters. For the static identity the same unit-sphere layer, using the zero-frequency Dirichlet Green function, gives the small-ball correction \(-{\rm cap}(B_r)H_E(x)G_0(y,x)+o({\rm cap}(B_r))\) to \(H_E(y)\), including its monopole coefficient at infinity. That Green coefficient is \(H_E(x)/(4\pi)\) by Green's formula with \(H_E\) on a large ball, proving the displayed identity.

For two complex values \(u,v\) with \(\Re u\pm\Im u,\Re v\pm\Im v\ge c\), one has \(\Re(uv)\ge c^2\) by taking half the sum of the two opposite-sign products. Equation (3) therefore gives an arbitrarily large positive signed pressure ratio for a sufficiently small physical ball, uniformly in the two directions. It also applies to each normalized nonnegative incoherent weighting of these signed complex readings (angular integration).

These preliminary solids may share some boundary, and the bigger one has a satellite. Fix a pair with strict slack in the desired inequality. Join the satellite to the nearest material by a smooth short wire along a radius inside the end pocket. In dimension three the wire has zero \(H^1\)-capacity. Take smooth positive-width outer neighborhoods of the connected union, tending to it, with \(E\) strictly inside each. They may be rounded inside the available clearance to \(B_1^c\), preserving an open path from every remaining point of the passage to its mouth. Static capacity converges by outer regularity and the wire's zero capacity. For the scattered waves, zero-extended exterior \(H^1\) spaces converge to those for \(E\cup\overline B_r\): smooth exterior test functions can be cut off in shrinking tubes around the wire with vanishing energy cost, and a weak limit vanishes on both original solids. In a common spherical truncation, Gårding's inequality, compact \(L^2\) embedding, the fixed outgoing outer DtN and uniqueness give convergence of physical solutions. The far integrals converge uniformly in directions. Thus strict burial and connectedness can both be imposed while retaining any prescribed strict ratio.

In dimension three both solids above can be smooth topological balls. Cutting the one-ended passage replaces one open boundary disk of the surrounding rounded box by another disk (the side of the tube and its rounded end). The enlarged solid adds one finger with a rounded bulb along a single attachment disk. Both smooth connected walls remain two-spheres. If desired, approximate both already strictly nested walls in \(C^2\) by analytic walls while retaining the strict signed margin, uniform in direction. For example smooth their signed defining functions on fixed compact tubular collars by Gaussian convolution after smooth extension, then use the close regular zero levels. Compactness of the original walls and their strict clearance preserve the topology and nesting; pullback to the original domains gives continuous scattering and capacities.

The same construction works in \(n\ge3\) whenever a common small-frequency positive guard margin holds. Pack \(M\asymp\epsilon^{-(n-1)}\) lanes in a transverse grid; the bracket in (2) becomes \(n/\cosh(b\sqrt{\lambda/n})\). The exponent in (3) grows like \(\epsilon^{2-n}\). A wire again has zero capacity. In the plane this packing gives bounded \(M\epsilon\), and indeed the planar Green inequality gives a uniform relative bound for the condenser. [Aikawa, Theorem A and its analytic proof](https://www.isc.chubu.ac.jp/aikawa/research/AikawaPapers/ubgp.pdf) · [The planar complex logarithmic-capacity gap](planar-ordered-point-capacity-gap.md)

## Uniform upper bound for star-shaped solids

In any dimension take a guard \(B_G(o)\) centered at a star center of \(E\); write \(h=h_0\). For \(t>1\) with \(|x-o|<G/t\), compare \(h(o+t(x-o))\) to \(h(x)\). The dilation of an exterior point remains outside \(E\) by star-shapedness. On the inner wall the first harmonic function is nonnegative and the second vanishes; on the radius-\(G/t\) sphere the first equals one. Thus \((x-o)\cdot\nabla h\ge0\). The Dirichlet Green operator \(\mathcal G\) in this guard satisfies
\[
 -\Delta[(G^2-|x-o|^2)h]=2n h+4(x-o)\cdot\nabla h\ge2n h,\qquad
                \mathcal G h\le {G^2\over2n}h .                       \tag{4}
\]
This compares the positive Helmholtz lift to \(h\) by \(P\le h/(1-k^2G^2/(2n))\) when the denominator is positive and \(k^2<\lambda_1(B_G)\): iterate the positive Green series for \(P=h+k^2\mathcal G P\), which converges since \(k^2<\lambda_1(B_G)\). If \(|U_E|\le M_G\) on the guard, testing every rotated real part gives \(|U_E|\le M_G P\), and likewise \(|\partial_\nu U_E|\le M_G\partial_\nu P\) on every wall. One-sided difference quotients also transfer the upper comparison from \(P\) to \(h\).

For nested star-shaped \(K,D\subset B_R(0)\) the centers may be chosen independently. Set \(L=2R\), \(G>L\), and suppose \(3kL<1\), \(k^2G^2<6\) in dimension three. Each solid lies in \(B_L\) about its own star center. Its ordinary escape \(H_E\) satisfies \(H_E\ge1-L/G\) on that guard, hence \(h\le H_E/(1-L/G)\). The pointwise Yukawa estimate \(|w_E|\le[p_E+b_E]/(1-3H_{\rm Y})\) with \(p_E\le L/G,\ b_E\le H_{\rm Y}\le kL\) there gives the common factor
\[
 C={1+(L/G+kL)/(1-3kL)\over (1-L/G)(1-k^2G^2/6)} .
\]
For \(x\in B_{G}(o_E)\setminus E\), \(|U_E(x)|\le C H_E(x)\), with the same constant for the normal derivatives at the wall. Choose \(G>L\) so \(\partial D\) lies inside the guard of \(K\); the common enclosure and choice \(L=2R\) ensure this. The exact nested identity and static Green identity yield
\[
 |F_D(\omega,d)-F_K(\omega,d)|
 \le |\gamma|\,C^2\int_{\partial D} H_K\partial_\nu H_D
 =|\gamma|\,C^2[{\rm cap}(D)-{\rm cap}(K)] .
\]
Choosing \(G=L/\sqrt{kL}\) gives \(C^2=1+O(\sqrt{kR})\) as \(kR\downarrow0\), with no limits on curvature, aspect ratio or choice of star center. More generally the same proof uses any uniform positive superharmonic comparison giving \(\mathcal G h\le A h\) with \(k^2A<1\).

**Quadratic refinement in three dimensions.** Put \(t=kR\le1/20\), and use the common guard \(\partial B_{3R}(0)\). The independent [phase-corrected equilibrium calculation](nested-capacity-relative-lower.md) gives \(|\Re U_E/H_E-1|\le20t^2,\ |\Im U_E|/H_E\le7.36t\) there, after centering the incident phase at the enclosing-ball center. For its upper real inequality, the signed cosine trial error on the guard lies between \(-9t^2/2\) and \(25p_Et^2/2\le25t^2/6\); the same real correction estimate applies in both directions. The global escape \(H_E\) also increases radially from its own star center \(o_E\) by dilation and harmonic comparison at infinity. Thus \((16R^2-|x-o_E|^2)H_E\) is nonnegative in the whole common guard, and its negative Laplacian is at least \(6H_E\). The positive lift with \(H_E\) as guard data is between \(H_E\) and \(H_E/(1-8t^2/3)\), with the same comparison for wall slopes. The upper modulus in the nested integral therefore satisfies
\[
 {4\pi|F_D-F_K|\over{\rm cap}(D)-{\rm cap}(K)}
 \le{(1+20t^2)^2+(7.36t)^2\over(1-8t^2/3)^2}
 \le 1+104t^2.
\]
The same independent signed lower bound is \(1-95t^2\). Thus for arbitrary independently star-shaped pairs the absolute magnitude ratio has two-sided \(1+O(t^2)\) accuracy, including gaps of arbitrarily small capacity.

Concentric spheres show that the quadratic order for **both sides of the modulus** is sharp. Writing \(b<a=R\) and \(u=d\cdot\omega\), their partial-wave expansion gives
\[
 {F_b-F_a\over a-b}
 = 1-ik(a+b)-k^2(2/3-u)(a^2+ab+b^2)+O((kR)^3).
\]
The remainder is uniform as \(b\uparrow a\) by differentiating the convergent series in radius. Taking the modulus gives the quadratic coefficient
\((a+b)^2/2-(2/3-u)(a^2+ab+b^2)\), which tends to \(3uR^2\) when \(b\uparrow a\). Forward and backward observations therefore supply opposite signs, with a limiting coefficient of magnitude three on each side.

**What worked.** The deep passage attenuates a strongly absorbed elliptic field more than its harmonic counterpart. Geometric interpolation converts this difference into an unbounded relative enhancement at the fixed physical frequency. A small ordinary ball reads that enhancement twice, once for the incident wave and once for the reciprocal receiver. For star-shaped solids a radial barrier instead controls the full relative enhancement.

**What failed.** Uniform absolute small-body estimates do not control a capacity difference supported at the end of a convoluted passage. This example has tiny absolute signals for both static and dynamic experiments; the contradiction is specifically to an upper bound by a uniform multiple of the static gap.
