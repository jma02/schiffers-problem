# One-wave angular coefficient decay characterizes a ball in odd dimensions

Fix odd \(n\ge3\), a sound-soft obstacle with connected exterior and \(C^2\) boundary, and one incident traveling plane wave of wave number \(k>0\) and direction \(d\). Choose a center \(c\). Translate coordinates to center \(c\), scale to \(k=1\), and normalize the incident phase at the new origin. Equivalently, the far-field translation factor in original units is \(e^{ikc\cdot(\hat x-d)}\). Write its angular expansion in any orthonormal spherical harmonic basis as \(F=\sum_{\ell,m}F_{\ell m}Y_{\ell m}\).

**Theorem.** For a nonempty obstacle,

\[
 |F_{\ell m}|\le C^{\ell+1}/(\ell!)^2 \quad\text{for every }\ell,m
 \tag{1}
\]

holds for some finite \(C\) if and only if the obstacle is a ball centered at \(c\). Thus a single pattern can certify this shape without assuming a priori that the true obstacle or any competitor is a ball. A physical nonempty sound-soft obstacle cannot have a centered pattern consisting of finitely many spherical harmonics in these dimensions.

## Meridional continuation without assuming axial symmetry

Let \(q=(n-1)/2\), \(t=1/r\). The outgoing separated solutions are \(r^{-(n-2)/2}H_{\ell+(n-2)/2}^{(1)}(r)Y_{\ell m}(\omega)\). Their leading outgoing coefficients differ only by constant-modulus factors independent of \(\ell,m\). Since the Hankel orders are half-integral, the radial part equals a constant-modulus factor times \(e^{ir}t^q\) times a polynomial in \(t\) of degree \(\ell+q-1\). Up to fixed phase factors these are the reverse Bessel polynomials, whose degree-\(j\) term in the sequence is bounded by \(C^{j+1}j!(1+|t|)^j\) by induction in the Hankel three-term recurrence starting in order \(1/2\). [Hankel recurrences](https://dlmf.nist.gov/10.6) and [spherical Hankel formulas](https://dlmf.nist.gov/10.49).

Fix a meridian plane through \(c\) and \(d\) and a real unit transverse vector \(v\) in that plane. Parameterize directions by \(\omega=bd+uv,\ b^2+u^2=1\), and let \(\zeta=b+iu\). Each spherical harmonic restricted to real meridian directions is a trigonometric polynomial of degree at most \(\ell\), because it is a homogeneous polynomial in the Cartesian components of \(\omega\). The addition theorem bounds its real supremum by \((\dim{\cal H}_\ell/|S^{n-1}|)^{1/2}\), growing at most polynomially in \(\ell\). Its Laurent coefficients in \(\zeta\) have at most this size. On the complex conic \(b^2+u^2=1\), both \(|\zeta|,|\zeta|^{-1}\le2(1+|b|)\), from \(\zeta^2-2b\zeta+1=0\). Thus the complex angular bound is \(C^{\ell+1}(1+|b|)^\ell\) on **both** sheets, uniformly in the choice of real meridian.

Combining these bounds with (1), and absorbing the polynomial number of harmonics in each degree into \(C^{\ell+1}\), gives the representation on each meridian

\[
 U(r,\omega)=e^{irb}+e^{ir}t^q A(t,b,u),\qquad
 \log^+|A(t,b,u)|\le C(1+|t|)(1+|b|).
\tag{2}
\]

The series for \(A\) converges normally on the whole \(t\)-plane times the angular conic, because its majorant after the two factorials in (1) has one factorial in the denominator. Any fixed extra polynomial in \(t\) from \(q-1\) is absorbed in the logarithmic bound. For example the majorant is a fixed polynomial in \(1+|t|\) times \(\sum_{\ell\ge0}[C(1+|t|)(1+|b|)]^\ell/\ell!\). The same harmonic estimates on real angular derivatives (or uniform complex multi-coordinate patches by their Cartesian homogeneous polynomials) imply local smooth convergence on every real punctured annulus of the full spherical expansion. Alternatively the rotational angular derivatives of each degree are bounded by polynomial factors in \(\ell\) using Bernstein's inequality on real rotation circles. Termwise the expansion solves Helmholtz; by elliptic analyticity it gives a real analytic field throughout punctured space. Initially matching outside a large ball, it equals the physical total field everywhere in the obstacle exterior with \(c\) removed, which remains connected. Thus it vanishes along the entire true wall away from \(c\).

## Eliminate an arbitrary real meridian zero arc

Write \(A^\#(t,b,u)=\overline{A(\bar t,\bar b,\bar u)}\). On a real meridian arc where \(U=0\), the two exponential relations for \(e^{\pm i(b-1)/t}\) hold with a signed \(t^q A\) and \(t^q A^\#\), respectively. To make the analytic equations single-valued in independent variables \(t,b\), take the product of the first relation over its two angular sheets, and the product of the second relation over its two sheets separately. These give holomorphic functions on \(t\ne0,\ b\in\mathbb C\), including \(b=\pm1\), since the products are invariant under \(u\mapsto-u\). At *any* common complex zero, there is at least one sheet for each exponential relation, possibly different sheets. A single-valued entire equation containing all such zeros is consequently

\[
 H(t,b)=
 \prod_{\alpha,\beta\in\{-1,1\}}
   [1-t^{2q}A(t,b,\alpha u)A^\#(t,b,\beta u)]=0 .
\]

It is invariant under \(u\mapsto-u\), equals 1 at \(t=0\), and \(\log^+|H|\le C(1+|t|)(1+|b|)\). On each common-zero component, the separate exponential equations bound \(\exp(|\Im((b-1)/t)|)\) by \(|t|^q\exp(C(1+|t|)(1+|b|))\). These are precisely the hypotheses used in [the trace audit](sphere-trace-audit.md). Therefore every one-dimensional common-zero component has **constant \(t\)**. An analytic arc in the real punctured meridian avoiding its axis has locally invertible real coordinates \(t,b\) and complexifies into such a component. Its radius is constant.

More generally, on any \(C^2\) meridian zero arc disjoint from the axis, relatively open analytic subarcs are dense. Indeed \(H(t,b)\) restricts to a nontrivial real analytic scalar (on this real slice the \(\alpha,\beta\) factors group into real factors and conjugate pairs). Nontriviality also follows from \(H(0,b)=1\) and continuation. On each subarc choose the finite smallest order of vanishing. A derivative of order one less at a point of this smallest order gives a regular analytic level containing the smaller arc, since that derivative vanishes along the subarc. Equal dimension then makes a relatively open portion of the curve analytic. Each such real analytic arc is a constant-radius subarc by the previous paragraph.

## Recover all radii from the same physical axis

A constant-radius arc of physical zeros continues around its **entire real meridian circle** by real angular analyticity of (2). Hence its radius belongs to the same set for every meridian,

\[
 {\cal R}=\{r>0:U(c+r d)=0\}.
\]

Here \(r,c\) are understood in the centered, scaled coordinates. \({\cal R}\) is closed and discrete in \((0,\infty)\): the field on this ray is real analytic and for large \(r\) is the incident exponential plus a decaying scattered field.

We need true-wall points where a meridian plane cuts the wall transversely. They are dense off the axis. If on an open off-axis wall patch every such plane were tangent, the two smooth real vector fields \(d\) and \(v(x)=\big(x-c-((x-c)\cdot d)d\big)/\operatorname{dist}(x,c+\mathbb Rd)\) would both be tangent there. Their local flows preserve the wall and sweep out a two-dimensional open disk in the fixed meridian plane of each point. The restricted field would vanish on that disk, hence throughout the real punctured plane by analytic continuation, contradicting its incoming plane wave at infinity. At a transverse point the intersection is a \(C^2\) curve. Its densely occurring constant-radius subarcs have radii in \({\cal R}\), and closedness in \((0,\infty)\) places the original point's radius in \({\cal R}\) as well. Density and continuity do the same for every boundary point away from \(c\), including the axis. A one-sided \(C^2\) hypersurface in \(n\ge3\) cannot contain an open patch lying on the axis.

On a connected boundary component the continuous radius therefore has connected image in \({\cal R}\cup\{0\}\), a countable set. It is constant and positive because a hypersurface component cannot consist of a single point. Each component must be an entire sphere about \(c\) (equal-dimensional local charts, openness and compactness). With connected exterior and the ordinary one-sided boundary convention, nested concentric spherical boundaries are impossible; a nonempty obstacle with such boundaries is precisely one centered ball.

Conversely, separation on a centered ball of radius \(a\) gives the reflecting factor \(J_{\ell+(n-2)/2}(a)/H_{\ell+(n-2)/2}^{(1)}(a)\), whose fixed-argument large-degree asymptotics imply (1), up to powers of \(\ell\) that an exponential constant absorbs. The remaining degree factors from the plane wave addition formula grow only polynomially. The ratio is nonzero in all sufficiently high degrees, and the incident plane wave has a nonzero projection in each degree. Hence a nonempty ball cannot have a finite angular expansion either. [Large-order Bessel formulas](https://dlmf.nist.gov/10.19).

**What worked.** A meridian cut reduces the problem to a fixed finite angular cover even in the absence of any rotational symmetry. Continuation to the single shared incident axis forces the radii from different planes into one discrete set. Both steps act directly on the unchanged physical measurement.

**Where it stops.** The hypothesis is a uniform rate of harmonic decay stronger than the ordinary estimate for a general compact source. A generic centered far-field expansion need not have a second factorial. The half-integral radial Hankel formula is essential in the argument presented here.
