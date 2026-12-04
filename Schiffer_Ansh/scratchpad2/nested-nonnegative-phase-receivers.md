# A bounded nonnegative receiver for eccentric nested obstacles

Use three-dimensional sound-soft scattering with \(u^s(r\omega)=e^{ikr}F(\omega,d)/r+O(r^{-2})\), one incident plane \(e^{ikd\cdot x}\), and sphere averages \(d\sigma=d\omega/(4\pi)\). Let \(K\subset D\subset\overline B_R(c)\) be any nested admissible solids with \(kR\le 1/100\). Their positions relative to one another inside the ball are arbitrary. Write \(\Delta F=F_K-F_D\) and \(\Delta C=\operatorname{cap}(D)-\operatorname{cap}(K)\), with \(\operatorname{cap}(B_R)=4\pi R\).

There is an explicit \(C^\infty\), real, nonnegative receiver \(w_c\) depending only on \(k,d,c\), bounded by one, for which

\[
 \Re\int_{S^2}w_c(\omega)\,\Delta F(\omega,d)\,d\sigma
 \ \ge\ \frac{\Delta C}{96\pi}.
 \tag{1}
\]

This holds at arbitrarily large \(k|c|\). In particular the receiver weights do not amplify an \(L^2(d\sigma)\) error beyond its norm. Knowledge of the ball center determines how finely the receiving angles have to be resolved. The result still applies to arbitrarily small positive material increments and to components with no a priori curvature bound.

When the outer host is star-shaped and the inner rival is strictly buried, the same bounded nonnegative reading controls both the maximum discrepancy and the full optical discriminator. Write \(T=\Re\int w_c\Delta F\,d\sigma\). Then

\[
  \|\Delta F\|_\infty\le25T,\qquad
  \|\Delta F\|_{L^2(d\omega)}^2
  =\frac{4\pi}{k}\Im\Delta F(d)
       -2\Re\int_{S^2}\Delta F\,\overline{F_D}\,d\omega
  \ \le\ 25\operatorname{cap}(D)\,T .
 \tag{1b}
\]

In particular \(\|\Delta F\|_{L^2(d\sigma)}^2\le25R\,T\). Indeed the one-star capacity estimate gives \(\|\Delta F\|_\infty\le(1+107(kR)^2)\Delta C/(4\pi)\). Combine it with (1), \(\Delta C\le\operatorname{cap}(D)\), and \(24(1+107/10000)^2<25\). The identity in (1b) is the lossless optical theorem for the two physical columns with \(\Delta F=F_K-F_D\). This supplies a fixed explicit positive receiver for every buried rival of the star-shaped host, without calculating an aperture inverse or knowing the actual capacity increment. [One-star relative upper bound](../scratchpad/capacity-gap-one-star.md) · [Optical identity and abstract receiver](one-real-aperture-reading.md)

## 1. Keep a fixed fraction of directions

Choose an explicit smooth \(2\pi\)-periodic cutoff \(\chi\) equal to one for angular distance at most \(\pi/6\) from \(2\pi\mathbb Z\), equal to zero for distance at least \(\pi/4\), and with \(0\le\chi\le1\). For example let \(b(s)=e^{-1/s}\) for \(s>0\), \(b(s)=0\) otherwise, and \(H(s)=b(s)/(b(s)+b(1-s))\). Use

\[
 \chi(\theta)=H\left(\frac{\cos\theta-\cos(\pi/4)}
                         {\cos(\pi/6)-\cos(\pi/4)}\right),\qquad
 w_c(\omega)=\chi\big(k(d-\omega)\cdot c\big).
\]

Set \(\theta=k(d-\omega)\cdot c\). The exact ordered-capacity estimate says that \(Z=4\pi e^{-i\theta}\Delta F\) has \(\Re Z\ge(1-E)^2\Delta C\) and \(|\arg Z|\le2\arcsin E\), where \(E=x[6+(1+3x)/(1-3x)]\) and \(x=kR\). It uses the two physical total fields on the nested wall, one at \(d\) and one at the reciprocal test direction \(-\omega\). At the present \(x\), \(E<.071\). Where \(w_c>0\),

\[
 \Re(4\pi\Delta F)
 \ge (1-E)^2\cos(\pi/4+2\arcsin E)\,\Delta C
 >\tfrac12\Delta C
\]

when \(\Delta C>0\). Indeed \(\cos(\pi/4+2\arcsin E)\ge .7(1-2E^2-2E)\). The argument needs no uniform *upper* bound for the far-field change relative to a very small capacity change. [One-angle ordered capacity theorem](../scratchpad/one-angle-ordered-capacity-gap.md)

For \(c\ne0\), \(\omega\cdot c/|c|\) has uniform density on \([-1,1]\) under \(d\sigma\). Hence \(\theta\) is uniform on an interval of length \(L=2k|c|\) containing zero. If \(L\le2\pi\), at least \(\min(L,\pi/6)\) of this interval lies in the central core. If \(L\ge2\pi\), integration over its first \(\lfloor L/(2\pi)\rfloor\) full periods gives at least \(L/12\) of core length. Thus \(\int w_c\,d\sigma\ge1/12\) at every displacement, including \(c=0\). This proves (1). Angular Lipschitz cost is at most \(\|\chi'\|_\infty k|c|\).

**Any aperture, with one selectable quadrature.** Let \(\nu\) be any specified probability measure on receiving directions. For example take normalized surface measure on any positive-measure aperture, including one disjoint from the forward direction. Use six phase bins centered at \(\alpha_j=j\pi/3,\ 0\le j<6\), each of radius \(\pi/6\). They cover the circle. From \(\nu,c,k,d\) alone choose a bin of mass at least \(1/6\), and write \(\alpha\) for its center. The multiplier \(w(\omega)=\chi(\theta-\alpha)\) is smooth, real and bounded by one. On its support \(\Re(e^{-i\alpha}4\pi\Delta F)\ge\Delta C/2\). Therefore this single complex receiver, with only its indicated real quadrature read, satisfies

\[
 T_\nu=\Re\left(e^{-i\alpha}\int w\Delta F\,d\nu\right)\ \ge\ \frac{\Delta C}{48\pi}.
\]

For a star-shaped outer host, \(\|\Delta F\|_\infty\le13 T_\nu\) and the full normalized optical work \(\|\Delta F\|_{L^2(d\sigma)}^2\le13R T_\nu\), since \(12(1+107/10000)^2<13\). This includes a prescribed nonnegative smooth base detector with any nonzero total mass after normalization. For restricted surface measure the multiplier is smooth before restricting to the actual detectors, even if the aperture has empty interior.

The angular resolution cost is necessary in order. Let \(G\) be the smooth discrepancy of any fixed pair before translation. For any complex Lipschitz receiver with \(\|w\|_\infty\le1\) and \(c\ne0\),

\[
 \left|\int w(\omega)G(\omega)e^{-ikc\cdot\omega}\,d\sigma\right|
 \le \frac{\|G\|_\infty+
  (\pi/2)(\|\nabla_S G\|_\infty+\|G\|_\infty\|\nabla_S w\|_\infty)}
              {k|c|}.
 \tag{1a}
\]

In latitude \(t=\omega\cdot c/|c|\), let \(B(t)\) be the mean of \(wG\) over longitude. Longitude points with coincident azimuth move at speed \(1/\sqrt{1-t^2}\) as \(t\) varies. Thus \(|B'|\le\|\nabla_S(wG)\|_\infty/\sqrt{1-t^2}\) almost everywhere, an integrable bound through the two poles. Integrating \(\tfrac12\int_{-1}^1e^{-ik|c|t}B(t)\,dt\) by parts gives (1a). The incident translation phase has modulus one. For a fixed pair with a strictly positive prescribed gap, every uniformly sup-bounded sequence of receivers retaining that gap must have angular Lipschitz constants growing at least linearly with \(k|c|\) as \(|c|\to\infty\). The gate above attains that order.

## 2. Exact cancellation for one receiver and a quantitative reading for another

At every fixed \(k>0\) and \(d\), set \(R=1/(100k)\) and take an outer triaxial ellipsoid of semiaxes \(R,R/2,R/3\) parallel to a fixed frame. The inner one is a \(1/20\) homothetic copy translated an eccentric distance in \([R/8,R/6]\) along \(d\). It lies strictly inside the outer ellipsoid because it lies in the ball of radius \(R/6+R/20<R/3\). Its axes need not coincide with the coordinate axes of the experiment.

Fix any one eccentric displacement \(b=td,\ R/8\le t\le R/6\), for example \(t=7R/48\), before choosing the receiver. For **every** prescribed smooth nowhere-zero weight \(w_0\) on the sphere, this same pair has arbitrarily large common translations \(c\) giving the **exact complex equality** \(\int w_0\Delta F\,d\sigma=0\). The ordered-capacity bound at the specified \(kR\) ensures that the discrepancy before translation is nonzero at every direction. Multiplication by \(w_0\) preserves nonvanishing. The entire Herglotz wave with this angular density has a complex zero on every sufficiently distant radial wavefront, by a stationary-phase and conserved-current argument. Translation of the scatterer samples these real spatial zeros up to the unit incident phase. All dimensions, shape ratios and the relative displacement of the three-dimensional example are fixed. [Exact translation-zero construction](nested-positive-receiver-translation-zeros.md)

In the homothetic example \(\Delta C=(19/20)\operatorname{cap}(D)\ge (19/20)(4\pi R/3)\), because the outer ellipsoid contains \(B_{R/3}\). At *these same* blind placements, (1) gives

\[
      \Re\int w_c\Delta F\,d\sigma\ \ge\ 19R/1440 .
\]

A receiver strictly positive in every direction, including for complex \(w_0\), is \(w^+=(w_c+1/100)/(1+1/100)\). The one-star upper bound and (1) give \(\Re\int w^+\Delta F\,d\sigma\ge \Delta C/(33\cdot4\pi)\) at **all** placements, since \((1/24-(1+107/10000)/100)/(1+1/100)>1/33\). Thus the explicit ellipsoids have a gap at least \(19R/1980\) even with the pointwise detector floor \(w^+\ge1/101\). The full-data discrepancy cannot approach zero there. Indeed the pointwise central sector estimate gives \(|\Delta F(\omega)|\ge(1-.071)^2\Delta C/(4\pi)\) at every observation direction, before or after any common translation. This example has genuine eccentricity and unequal axes independently of how many wavelengths the pair is translated.
\(w=(w_c+w_0/\|w_0\|_\infty)/2\). It still obeys \(0<w\le1\), and at the blind placements it retains a gap of at least \(19R/2880\). The full-data discrepancy cannot approach zero there. Indeed the pointwise central sector estimate gives \(|\Delta F(\omega)|\ge(1-.071)^2\Delta C/(4\pi)\) at every observation direction, before or after any common translation. This example has genuine eccentricity and unequal axes independently of how many wavelengths the pair is translated.

## 3. A shape extending across many wavelengths

The construction also controls **interference between different parts** of a nested array. Let \(K_i\subset D_i\subset B_{R_i}(c_i)\), \(i=1,\ldots,N\), and let \(K,D\) be their respective unions. Assume \(3B_{R_i}\) are pairwise disjoint (each ball expanded about its own center), and use the interaction parameter of the separated-cluster capacity theorem,

\[
 x=k\max R_i,\quad
 s=\max_j\sum_{i\ne j}\frac{2R_i}{(1-3x)(|c_i-c_j|-3R_j)},\quad
 e=x\left(6+\frac{1+3x}{1-3x}\right)
   +\frac32\left(1+\frac{1/3+x}{1-3x}\right)\frac{s}{1-s}.
\]

Require \(x<1/3,\ s<1,\ e\le.071\). If all \(\theta_i=k(d-\omega)\cdot c_i\) are within \(\pi/4\) of an integer multiple of \(2\pi\), the proof by factorization of the exact two-field boundary integral gives

\[
   \Re(4\pi\Delta F(\omega))\ \ge\
      \tfrac12\sum_i\left(\operatorname{cap}(D_i)-\operatorname{cap}(K_i)\right).
 \tag{2}
\]

Each local integrand is the product of two numbers in the unit-centered disk of radius \(e\), two positive weights, and \(e^{i\theta_i}\). The positive weights have product at least the one in the isolated static capacity identity. Thus all contributions have the required real sign on the chosen directions. Repeated scattering between all pairs has already been controlled by \(s\). [Exact separated-cluster estimates](../scratchpad/forward-capacity-order-separated-clusters.md)

For the explicit two-center example \(c_1=0,\ c_2=L e_1\), take \(kR_i\le1/200\) and \(kL\ge50\). The displayed formula gives \(s<.000204,\ e<.036\). The single filter \(w_{c_2}\) gives the same gap (1) with \(\Delta C\) replaced by the **sum** of the two local capacity increments. Each lobe can have the fixed triaxial, eccentric geometry above. The total support diameter can span arbitrarily many wavelengths even though the local lobes are small.

Connected strictly nested examples retain at least half that stated numerical gap. At any fixed \(L\), surround an embedded segment joining the two inner ellipsoid centers by material tubes of radius \(\epsilon/4\) for the inner solid and \(\epsilon\) for the outer. Choose matching principal orientations and offsets at the two lobes so the segment exits each once. Attach and round the tubes smoothly to the respective lobes, preserving inclusion of the original lobes and preserving strict nesting. For instance the rounded inner body may lie in the union of the inner lobes enlarged by \(\epsilon/3\) and the radius-\(\epsilon/3\) tube; the outer body can contain the original outer lobes and the radius-\(3\epsilon/4\) tube, staying within a \(2\epsilon\) neighborhood of the unrounded outer union. The positive original wall clearance inside each lobe supplies strict nesting at the attachments. Each smoothed dumbbell has connected exterior.

The limiting segment in three dimensions has zero local Sobolev \(2\)-capacity, by the logarithmic radial cutoff normal to a smooth curve, with point cutoffs at its ends. On a common reporting ball the Dirichlet spaces converge to those of the original pair of lobe arrays. Weak limits vanish on the original lobes by containment, and compactly supported smooth tests vanishing near both lobes and the polar segment are dense in the limiting space and eventually avoid the rounded solids. The limiting exterior is connected. The outgoing sphere Dirichlet-to-Neumann form, compact \(L^2\) embedding and uniqueness of the homogeneous limit therefore give bounded solutions and convergence for the fixed incident plane. Green representation on a free sphere gives uniform angular convergence. The fixed positive receiver consequently retains a gap of at least \(\sum_i\Delta C_i/(192\pi)\) for all sufficiently thin tubes, with the \(\Delta C_i\) still computed on the original lobes. This version gives genuine smooth connected, nonconvex walls of arbitrary electrical length. The allowable tube radius depends on the configuration and is not quantified.

For general collinear centers \(c_i=\ell_i u\) on a line through the coordinate origin, use \(w(\omega)=\prod_i\chi(k\ell_i(d-\omega)\cdot u)\). Its core still contains a fraction at least \(1/(4\cdot12^N)\) of all viewing directions. To see this, one side of the interval of \(t=(d-\omega)\cdot u\) starting at zero has length \(L_0\ge1\). By symmetry of the core assume this side is positive. Let \(p,q\) be integrations over \([0,L_0]\) with normalized Lebesgue measure. Partition the \(N\)-dimensional angular torus into \(12^N\) half-open cubes of side \(\pi/6\). The measure of pairs for which \((k\ell_i p)_i,(k\ell_i q)_i\) are in the same cube is at least \(12^{-N}\), by the sum-of-squares inequality. Their difference belongs to the common core. The density of \(|p-q|\) is at most \(2/L_0\), so the core occupies length at least \(L_0/(2\cdot12^N)\) on that side. Accounting for the sphere probability factor \(1/2\) gives the claim. With \(c_i=jL u,\ j=0,\ldots,N-1\), one periodic gate on \(kL(d-\omega)\cdot u\), supported in angular width \(\pi/[4(N-1)]\) on each side and equal to one through \(\pi/[6(N-1)]\), improves the retained directional fraction to \(1/[12(N-1)]\) for \(N\ge2\). Use the period argument in Section 1 and multiply each retained phase by \(j\).

## 4. Arbitrary placement of a fixed number of clusters

The same product receiver \(w=\prod_i\chi(k(d-\omega)\cdot c_i)\) retains a positive fraction of directions uniformly over **all** \(N\)-tuples of centers, without a line restriction. There is always a numerical three-dimensional bound using the overall extent \(C=\max_i|c_i|\). Set \(h=\min(2,\pi/(6kC))\), using \(h=2\) at \(C=0\). All phases belong to the core when \(|\omega-d|\le h\). This spherical cap has normalized area exactly \(h^2/4\), and (2) gives the gap \(h^2\sum_i\Delta C_i/(32\pi)\). The placement-independent fraction from compactness below depends only on \(N\) and the fixed cutoff. Section 3 gives explicit extent-independent numbers where the centers are collinear.

Here is the angular assertion in any dimension \(n\ge2\). Use normalized surface measure \(\sigma\). For every \(N\) there exists \(\beta_{n,N}>0\) such that for every \(d\in S^{n-1}\) and all \(a_1,\ldots,a_N\in\mathbb R^n\),

\[
  \int_{S^{n-1}}\prod_{i=1}^N\chi((d-\omega)\cdot a_i)\,d\sigma(\omega)
  \ge\beta_{n,N}.
\]

Suppose a sequence of integrals tends to zero. Pass to \(d_j\to d\) and push surface measure forward to the angular \(N\)-torus by these phases. For each integer vector \(m\), take diagonal subsequences so each \(v_{m,j}=\sum_i m_i a_{i,j}\) either converges in \(\mathbb R^n\) or tends to infinity in norm. The convergent combinations form a primitive subgroup \(\Lambda\subset\mathbb Z^N\). Indeed they form a subgroup by addition and \(qv_{m,j}\) converges if and only if \(v_{m,j}\) converges for a nonzero integer \(q\). The limits \(v_m\) on \(\Lambda\) are additive. The \(m\)-th Fourier coefficient of the pushforward tends to

\[
 \int_{S^{n-1}} e^{i(d-\omega)\cdot v_m}\,d\sigma(\omega)\quad(m\in\Lambda),
 \qquad 0\quad(m\notin\Lambda).
\]

The zero limit follows from the decay of the Fourier transform of surface measure in every direction, uniformly by rotation. Choose an integer basis \(g_1,\ldots,g_N\) of \(\mathbb Z^N\) whose first \(r\) vectors generate \(\Lambda\), possible because the subgroup is primitive. In these angular coordinates define the continuous map \(\Psi\) from the sphere by giving its first \(r\) coordinates \((d-\omega)\cdot v_{g_i}\) and the others zero, all angles taken modulo \(2\pi\). The limiting measure is the convolution of \(\Psi_\#\sigma\) with Haar probability on the subtorus annihilated by \(\Lambda\). This follows from the displayed Fourier coefficients and density of trigonometric polynomials.

The origin belongs to the support of each factor. For the first factor, \(\Psi(d)=0\) and every spherical neighborhood of \(d\) has positive measure. Thus their convolution gives positive measure to every neighborhood of the torus origin. The limiting integral of the continuous product of cutoffs, equal to one near the origin, is positive, a contradiction. Applied to (2) in dimension three, this gives a mean far-field gap \(\beta_{3,N}\sum_i\Delta C_i/(8\pi)\) for arbitrary placements satisfying the separated-cluster bounds. The modulation rate can grow when the centers separate.

**What worked.** An explicitly bounded positive angular weight keeps directions where the measured phases are aligned. It gives quantitative discrimination even at exact cancellation of a previously specified positive beam. The separated-array example permits large physical extent as well as local eccentricity.

The numerical inequalities in the one- and two-center examples can be rerun using standard-library rational arithmetic. [Exact scalar checks](nested_nonnegative_receiver_check.py)

**Limits.** The filter uses the locations of its enclosing balls, and its angular variation grows with their electrical distance from the coordinate origin. The gap is controlled by a local small-electrical-size estimate; the arbitrary-position single-cluster argument does not give the same quantitative constant for an electrically large solid.
