# A single forced continuum extends the one-wave disk comparison band

All scattering statements here use one traveling plane wave and sound-soft data in the plane. Normalize the true solid \(D\subset B_1(0)\), and let \(j_{m,1}\) be the first positive zero of \(J_m\). The scale-invariant wave number after dilation by \(b\) is \(kb\).

## 1. An explicit third-eigenvalue gap for a continuum anchored at the disk center

Put \(a=j_{1,1}^2\), \(c=j_{2,1}^2\), \(t=\sqrt c\), and define
\[
 L=\frac{2\coth(\pi t)}{t},\qquad
 M(\rho)=\frac{\int_0^\rho J_1(j_{1,1}r)^2 r\,dr}
 {\pi\int_0^1 J_1(j_{1,1}r)^2 r\,dr},\qquad
 H(\rho)=a+\frac{M(\rho)(c-a)}{Lc+M(\rho)} .
\]
If a compact path-connected inner solid \(K\Subset D\) contains zero and reaches distance \(\rho\) from zero, then
\[
                   \lambda_3(D\setminus K)\ \ge H(\rho)>j_{1,1}^2 .
\]
Only the presence of an inner zero on each circle of radius \(0<r<\rho\) enters the proof. In particular it applies to other obstacles or closed zero sets with that property and continuous eigenfunctions. The bound also holds for a connected shell with both independent real physical phases at \(k^2\), since its positive ground state is independent of those two phases and \(\lambda_3\le k^2\).

Write \(\lambda=\lambda_3(D\setminus K)\). The assertion is immediate if \(\lambda\ge c\), so assume \(\lambda<c\). Extend the first three real shell eigenfunctions by zero to the unit disk. All Rayleigh quotients on their three-dimensional span are at most \(\lambda\). Take a two-dimensional subspace \(W\) orthogonal to the disk ground state. Projection of \(W\) on the double disk eigenspace at \(a\) is injective, since its kernel would have Rayleigh quotient at least the next disk eigenvalue \(c\). It is therefore onto. Choose the two lifts \(v_i=\psi_i+w_i\), where the normalized disk eigenfunctions \((\psi_1,\psi_2)=A J_1(j_{1,1}r)(\cos\vartheta,\sin\vartheta)\) have \(A^{-2}=\pi\int_0^1 J_1(j_{1,1}r)^2r\,dr\). The remainders are orthogonal to all first three disk modes. Spectral decomposition gives
\[
   \|\nabla w_i\|_2^2\le\frac{\lambda-a}{1-\lambda/c},\qquad
   \|w_i\|_2^2\le c^{-1}\|\nabla w_i\|_2^2.
\]
On each traversed circle both lifts vanish at the same point. The circle point-evaluation estimate for any \(t>0\) is
\[
 |w(\vartheta)|^2\le\frac{\coth(\pi t)}{2t}\int_0^{2\pi}(|\partial_\vartheta w|^2+t^2|w|^2)\,d\vartheta .
\]
This follows by Cauchy–Schwarz on the Fourier coefficients and \(\sum_{n\in\mathbb Z}(n^2+t^2)^{-1}=\pi\coth(\pi t)/t\), also obtained from the periodic Green kernel of \(-d^2/d\vartheta^2+t^2\). The zero-extended eigenfunctions are continuous on these smooth shell configurations, and their circle restrictions belong to \(H^1\) for almost every radius. Apply the inequality to each remainder at the common zero of the lifts and integrate against \(r\,dr\) up to \(\rho\). Since \(r\le1\), angular derivative energy is bounded by planar gradient energy. With \(t=\sqrt c\), this yields \(M(\rho)\le L(\lambda-a)/(1-\lambda/c)\). Rearrangement gives the claimed \(H\).

**What worked.** Tracking the two disk modes together avoids their individual nodal rays. The joint magnitude depends only on radius, so no radial straightness or angular regularity of the continuum is required.

The [deterministic numerical check](critical_arc_band_check.py) gives cutoffs \(\sqrt{H(\rho)}\) of \(3.84940450,3.87420800,3.87687914,3.87729779\) for \(\rho=0.5,0.8,0.9,1\), respectively. Changing from 500 to 2,000 midpoint samples changed each answer by less than \(4\cdot10^{-8}\).

**Where it stops.** A lone prescribed point at the origin can have zero planar Sobolev capacity. An actual connection out to a positive radius supplies the positive gap.

## 2. Critical access works for unbounded even polynomial degrees

Let \(f(z)=z e^{Q(z)}\), with \(Q\) a polynomial of positive even degree \(p\). Fix a bounded regular Jordan sublevel component \(D=\{|f|<R\}_0\) around its unique zero. Its physical inverse onto the disk \(|t|<R\) is conformal by the argument principle and extends across the boundary. Suppose a physical inverse starting at \(|t|=R\) follows an exterior access path to a simple critical point, interchanges the two local sheets there, and returns to a regular nonprincipal preimage of the starting value. The corresponding reflected physical access consists of the physical inverse of \(R^2/t\) for \(f^*\). Then any strictly smaller matching rival must intersect this access arc, provided the path travels in \(|t|>R\) after starting. The earlier radial paths and their small perturbations have all these properties. [Switching construction](exponential-oval.md)

Here is the even-degree extension of the escape argument. After switching a missed arc, move the target base slightly radially to a circle \(|t|=s>R\), where \(s\) avoids all critical-value moduli. It can be taken arbitrarily close to \(R\). The physical inverse extends throughout \(|t|\le s\); the moving reflected physical oval \(|f^*(w)|=R^2/s\) lies in the inner source-free collar by strict nesting. The switched inverse is still nonprincipal. Its regular level component is a proper arc. Indeed every compact regular level component would bound a sublevel region by the maximum principle and would enclose the unique zero by the minimum-modulus principle. The physical oval about zero already bounds precisely its conformal disk, and a second such closed component is impossible: between nested components at the same modulus, \(\log|f|\) would be harmonic with equal constant boundary traces. Every other component is a closed embedded line; outside a sufficiently large disk the level consists of exactly \(2p\) radial graphs tending to the distinct zeros of \(\Re(Q_{\rm lead}e^{ip\vartheta})\), by uniform angular \(C^1\) convergence after division by \(|z|^p\). Thus each proper arc has two distinct ends among those rays. Along the arc the unwrapped \(\arg f\) is strictly monotone because \(f'\ne0\), and on its two ends the leading term of \(\Im Q\) tends to infinities of opposite signs. Antipodal rays have the same sign when \(p\) is even. The two end directions are therefore noncollinear.

After repeated circle turns the physical \(w\)-coordinate returns to a fixed point. The two \(z\)-tails cover both ends, with \(|m|\asymp |z_m|^p\) after \(m\) turns by the unwrapped phase. At least one tail has \(|\Im(d_-z_m)|\gtrsim|z_m|\) for every real direction. As in the switching construction, one of the physical or conjugate-reflected incident fields grows exponentially in \(|z_m|\), while the actual continued scattered layers grow at most polynomially in \(|m|\) times \(e^{C\sqrt{|z_m|}}\). This excludes the missed arc. These growth and accessibility steps also hold for the hard trace, but the spectral band below uses Dirichlet conditions.

**What worked.** For even degree the asymptotic signs establish noncollinearity on every regular exterior level arc, so no uniform control of the leading coefficient, of all critical values, or of the degree is needed. Nearby local critical access persists under small holomorphic perturbations on a fixed compact neighborhood of the physical oval and the two finite access lifts. This follows from ordinary inverse convergence on the shortened access and its two sheets, and the local normal form at the simple critical point. One may perturb the terminal part of the access to reach the moved critical value.

**Where it stops.** For odd degree the two ends of a proper level arc can have antipodal directions. The sign argument then does not cover an illumination parallel to their line.

## 3. All rivals, including disconnected ones, throughout the explicit band

Suppose \(D\subset B_1\) is a true single-root oval as above and the reflected physical access has \(|w|\ge\rho>0\) throughout. A strictly smaller matching rival requires \(k^2\ge H(\rho)\). In fact if \(k^2<H(\rho)<c\) and \(k^2\) is an outer eigenvalue, domain monotonicity gives \(\lambda_4(D)\ge c\) and hence \(k^2\le\lambda_3(D)\). The connected shell of any strictly contained smooth rival has a simple ground state and two independent real physical eigenfunctions at \(k^2\), so \(\lambda_3(D\setminus\bar K)\le k^2\). Strict domain monotonicity of the Dirichlet eigenvalues contradicts this. Strictness follows from min–max and unique continuation on the connected larger domain.

If \(k^2\) is not an outer eigenvalue, the [root-count monodromy](exponential-oval.md) forces every root-free component's outgoing layer to vanish (its far column generates a homogeneous entire Herglotz trace, which is zero by nonresonance and Herglotz injectivity). Delete all these dark components. The sole remaining connected solid still scatters the same plane wave, contains zero by the root argument, and intersects the forced access arc by experiment 2. Its paths traverse every circle up to \(\rho\). Experiment 1 contradicts \(k^2<H(\rho)\).

For all-rival examples take the even \(q\) ovals \(z\exp(z^q)\) from the [explicit construction](exponential-oval.md), at \(R=(1-1/q)(qe)^{-1/q}\) for \(q\ge4\), and divide physical coordinates by their maximum radius \(b_q\). Both \(b_q\) and the minimum radius tend to 1. Indeed in the physical branch \(q r^q<1\) on each real direction and \(R=r\exp(r^q\cos(q\vartheta))\) gives \(|\log(r/R)|<1/q\). The same bound gives \(r_\#/b_q\to1\) on the radial critical-access arcs, since \(r_\# e^{-r_\#^q}=R^2/(qe)^{-1/q}\) and \(R/(qe)^{-1/q}\to1\). The ovals thus converge to the closed unit disk in solid Hausdorff distance, with forced \(\rho_q\to1\).

The disk has connected nonzero exterior for every \(k,d\); its [Hausdorff stability theorem](planar-hausdorff-nonzero.md) excludes every protruding competitor for connected true solids sufficiently near the disk, uniformly over a compact positive band and directions. For uniformity, pass to convergent wave parameters in the same Mosco/projection argument; the fixed-ball forms and far decay are continuous there. At arbitrarily small wave number use the [one-sided enclosing-disk bound](soft-enclosure-modes.md). Planar [contact propagation](contact-audit.md) eliminates proper nesting with boundary contact. Therefore, for any fixed
\[
        0<k_{\max}<\sqrt{H(1)}=3.87729779\ldots,
\]
all sufficiently large even \(q\) in the latter prescription are identified against every admissible rival, by every single traveling wave with \(0<k\le k_{\max}\). For example one can take \(k_{\max}=3.87\), above the simple disk comparison threshold \(j_{1,1}=3.83170597\ldots\). For each sufficiently large fixed \(q\) normalize the true body to maximum radius one and allow sufficiently small compact-local polynomial perturbations in \(Q\) of any positive even degree as in experiment 2. Hausdorff closeness, the local access arc and a strict radial margin persist. Thus the same all-rival conclusion applies, in particular to fixed nonsymmetric transcendental examples \(Q=z^q+\epsilon e^{i\beta}z\), \(\beta/\pi\) irrational. The extent of the perturbation neighborhood and the required lower bound on \(q\) are qualitative because the no-protrusion neighborhood is qualitative.

**What worked.** The only outer resonances in this band are already below the strict third-eigenvalue bound. Away from them single-root monodromy reduces even a disconnected rival to its connected physical support, giving the missing radial continuum. No fine area net is planted.

**Where it stops.** The band here is smaller than what polynomial root nets adapted to an arbitrary prescribed band can achieve. Its different benefit is one planted root, one accessible branch point, and allowance for perturbations of unlimited even degree controlled only on a physical compact set.

## 4. A global capacity condition for a connected rival at arbitrary frequency

Retain \(f(z)=z e^{Q(z)}\) of positive even degree as in experiment 2. Let \(K\) be a connected strictly nested rival of either type of wall condition, which necessarily contains zero in its closure. Set \(H=f(\bar K)\), \(H^*=\{\bar t:t\in H\}\), and let \(O\) be the image of \(\widehat{\mathbb C}\setminus H^*\) under the reciprocal map \(t\mapsto R^2/t\). It is a simply connected planar domain containing zero and the closed disk of radius \(R\). The physical inverse \(g=f^{-1}\) extends to an injective holomorphic function throughout \(O\).

To prove this, consider paths into \(O\) on which \(|t|>R\) after the start, avoiding all finitely many critical values of \(f\). Its inverse lifts along every such compact path by the finite-logarithmic-length estimate in [the root proof](exponential-oval.md). The reflected \(w\) varies along its physical inverse inside \(D^*\setminus\bar K^*\). No closed base loop there can switch the regular physical \(z\)-inverse to any nonprincipal branch: choose a basepoint on a regular circle \(|t|=s>R\) sufficiently close to the wall that the whole reflected circle clears \(K^*\), and apply the two-tail contradiction from experiment 2. The outer annular part of \(O\) corresponds to the connected physical shell. Thus the branch is single valued on its regular part, and it agrees with the physical inverse on the overlap with the slightly enlarged physical disk. At an avoided critical value in this region the branch has a finite radial limit by the same logarithmic path-length estimate; the local power-series normal form for \(f\) then either produces nontrivial monodromy or a regular holomorphic inverse. Only the regular case is possible. Gluing the physical disk completes the extension, and \(f(g(t))=t\) grants injectivity. This step also holds for disconnected rivals: \(O\) may be multiply connected but its outer annular part is still connected and every regular loop still fixes the physical branch.

**At least one exact reflected critical point is forced, for arbitrary rival component count.** Some critical value \(v\) must lie outside \(O\). Otherwise take the finite set of all critical values together with zero; it lies inside \(O\). A small tubular neighborhood of a finite embedded tree inside \(O\) joining all those points and the regular base point is a topological disk. The loops about the individual punctures defined using this tree generate the fundamental group of the punctured plane (equivalently use a surrounding round disk and the annulus between its boundary and the tree neighborhood). The inverse is holomorphic on \(O\), so all these loops fix the physical branch. On the entire punctured plane every compact path lifts, as above, giving a global single-valued inverse branch by this monodromy. It extends across every excluded value using its already established germs in \(O\). An entire injective function must be affine, contradicting \(f\circ g=\mathrm{id}\) for our transcendental \(f\). The excluded point \(v\) is nonzero and satisfies \(|v|>R\), and its exact reflected physical point
\[
               g_{\rm phys}(R^2/\bar v)\ \in \bar K .
\]
Consequently the minimum of \(|g_{\rm phys}(R^2/\bar v)|\) over the finite exterior critical values is a positive, explicitly determined radial lower bound for every nested rival of every such oval, without designated simple critical access. Use it after scaling by a containing radius in experiment 3. In odd degree the same proof applies for every incident direction which is not parallel to any of the finitely many asymptotic rays, since both escape tails are then nonparallel to the incidence line regardless of their pairing.

If \(p:\mathbb D\to O\), \(p(0)=0\), \(p'(0)=C>0\), then \(C=R^2/\operatorname{cap}(H)\). Indeed if the normalized exterior map of \(H^*\) has inverse \(h(Z)=\operatorname{cap}(H) Z+O(1)\), the corresponding disk map is \(p(s)=R^2/h(1/s)\). For the exact single-root example \(f=z\exp(z^q)\), \(q\) even, the two normalized univalent exterior maps
\[
        P(Z)=C/p(1/Z),\qquad G(Z)=C/g(p(1/Z))
\]
have leading term \(Z\) and their first differing Laurent coefficient occurs at \(Z^{1-q}\). The magnitude of this difference is \(C^q\), since \(g(t)=t-t^{q+1}+O(t^{2q+1})\). For any normalized univalent exterior map \(F(Z)=Z+b_0+\sum b_n Z^{-n}\), the area formula on \(|Z|=r>1\) gives its enclosed area \(\pi(r^2-\sum n|b_n|^2 r^{-2n})\). Nonnegativity and \(r\downarrow1\) give \(|b_{q-1}|\le 1/\sqrt{q-1}\). Thus every connected equal-data rival obeys
\[
           \operatorname{cap}(f(\bar K))\ \ge\ R^2\big(\sqrt{q-1}/2\big)^{1/q}.
\]
For the above sequence of near-critical ovals this lower bound divided by \(R\) tends to one. The argument applies without a frequency upper bound. The same proof for any \(Q\) with \(Q(0)=0\) having its first nonconstant term \(b z^m\), \(m\ge2\), gives \(\operatorname{cap}(H)\ge R^2(|b|\sqrt{m-1}/2)^{1/m}\), provided the full degree is even.

**What worked.** Distinct-return exclusion forces a global schlicht extension of the physical inverse. The exterior area coefficient bound retains information about logarithmic capacity of the actual conformal image of a candidate, beyond the convex-hull inequality.

**Where it stops.** A closed disk and its boundary circle have the same logarithmic capacity. Near-saturation of the estimate alone cannot guarantee material in the interior.

## 5. Dense outer access arcs still permit a spectral chamber of fixed size

There are smooth connected geometric candidates in the normalized symmetric ovals \(D_q\) of experiment 3 that contain the center and meet every required radial access segment, but satisfy
\[
        \limsup_{q\to\infty}\lambda_3(D_q\setminus\bar K_q)\le j_{3/2,1}^2=20.19\ldots .
\]
To construct them take a thin inner collar curve of \(\partial D_q\) obtained by a homothety about zero so close to one that the curve crosses each radial segment between its endpoints. Delete a tiny open arc lying strictly between two consecutive segment crossings. Attach a radial stem from the origin to a retained collar point on the positive real axis. The resulting compact embedded tree can be thickened inside \(D_q\) into a smooth Jordan solid with arbitrarily small thickness. Choose thickness tending to zero and preserve the crossing points. The compact solids converge in Hausdorff distance to the unit circumference together with the radial segment \([0,1]\): the original collar converges to the circumference, its missing arc can have vanishing diameter, and the stem length tends to one.

Every fixed smooth compactly supported test function in the disk slit along \([0,1]\) is therefore an admissible shell test eventually. The slit disk has three Dirichlet modes of wave numbers \(j_{1/2,1},j_{1,1},j_{3/2,1}\), by angular factors \(\sin(m\vartheta/2)\), \(1\le m\le3\), on \(0<\vartheta<2\pi\). Their singularities at the slit tip have finite Dirichlet energy and zero trace, and they can be approximated in \(H^1_0\) by compactly supported smooth tests (use a radial cutoff at the tip where each mode vanishes at least as \(r^{1/2}\)). Approximate their span and use min–max to get the displayed bound. The capacity constraint in experiment 4, at the level of its limiting ratio, is also compatible with these near-circumference continua.

**What worked.** The test isolates a quantitative limit of applying only a lower bound on the third shell eigenvalue derived from the critical-ray intersections. No matter how many sectors are forced, three bounded-energy tests can survive.

**Where it stops.** The constructed shells are geometric comparisons. A bounded third eigenvalue is insufficient to make the two prescribed physical scattering phases satisfy the wall conditions.
