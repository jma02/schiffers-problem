# One real observation on a prescribed part of the observation sphere

Fix one plane wave at a prescribed wavenumber \(k>0\) and incidence \(d\) in dimension \(n\ge2\). Let \(f\) be the far field of a specified sound-soft obstacle \(D\). Let \(\mathcal K\) be a family of sound-soft competitors. Suppose the following two bounds hold.

1. For some \(\gamma>0\), every competitor satisfies \(\|F_K-f\|_{L^2(S^{n-1})}\ge\gamma\).
2. A common sphere \(\Sigma\) encloses \(D\) and every competitor in its interior. On that sphere the scattered fields \(u_K^s\) satisfy \(\sup_K\|u_K^s\|_{H^{1/2}(\Sigma)}<\infty\).

For every measurable receiver set \(E\subset S^{n-1}\) of positive surface measure there is a fixed weight \(w\in L^2(E;\mathbb C)\) such that every competitor satisfies
\[
        \operatorname{Re}\int_E (F_K-f)\overline{w}\,dS
                       \ \ge\ \gamma^2/2.
\]
The set can miss the forward direction and have empty interior. The observable is a single real linear combination of the measured complex amplitudes. It can be obtained by pairing with one Herglotz test wave using those angular weights, with the phase and sign convention of the far-field pairing. The weight can depend on the reference, the gap, the trace bound, and the chosen receiver set. The theorem tests this reference against the specified family.

## Proof

For the outgoing convention chosen in an experiment, denote by \(P_k\) the real-linear functional on \(\mathbb C\) in the optical theorem. Each physical column for this same plane wave obeys \(\|F\|_2^2=P_k(F(d))\). Define the real-linear functional on continuous patterns by
\[
     L(g)=P_k(g(d))-2\operatorname{Re}\int_{S^{n-1}}g\,\overline f\,dS.
\]
Expanding the square and applying the optical theorem to both obstacles gives \(L(F_K-f)=\|F_K-f\|_2^2\). This identity accounts for phase cancellation before choosing any receiver weights. [Forward normalization and flux identity](forward-reading-and-aperture-averages.md)

Let \(X=H^{1/2}(\Sigma;\mathbb C)\) with its real Hilbert structure. Given \(h\in X\), solve the uniquely solvable outgoing exterior Dirichlet problem outside \(\Sigma\), and let \(Ah\) be its far field. The map \(A:X\to C(S^{n-1})\) is bounded, and \(Ah\) is real analytic in direction for every \(h\). For instance, the surface representation uses \(h\) and its bounded exterior Dirichlet-to-Neumann image paired with the normal derivative and trace of a plane wave on the fixed sphere. It yields both conclusions. Hence \(L A\) is a bounded real-linear functional on \(X\).

Define \(S:X\to L^2(E;\mathbb C)\) by restricting \(Ah\) to \(E\), and use the real Hilbert structure on the latter space as well. If \(Sh=0\), the real and imaginary parts of \(Ah\) vanish almost everywhere on \(E\). A nonidentically zero real analytic function on the connected observation sphere has a zero set of surface measure zero. Thus \(Ah=0\) on the whole sphere and \((L A)h=0\). The Riesz vector of \(L A\) consequently belongs to \((\ker S)^\perp=\overline{\operatorname{ran} S^*}\).

Write \(h_K,h_D\) for the physical scattered traces and choose \(M>0\) larger than \(\sup_K\|h_K\|_X+\|h_D\|_X\). The closure just proved gives a single \(w\) such that, for all \(h\in X\),
\[
  \left|(L A)h-\operatorname{Re}\int_E (Ah)\overline w\,dS\right|
             \le \frac{\gamma^2}{2M}\|h\|_X.
\]
The common exterior representation gives \(A(h_K-h_D)=F_K-f\). Substitution proves the bound. For an open aperture one may take \(w\) smooth with compact support there, by density and leaving strict room in the approximation error. An \(L^2(E)\) measurement error of size less than \(\gamma^2/(4\|w\|_2)\) changes the resulting reading by less than \(\gamma^2/4\). The proof gives no universal upper bound for \(\|w\|_2\) as the aperture shrinks.

There is also a finite point version. Let \(U\) be any uniqueness set for the analytic patterns \(Ah\), meaning that a member vanishing at every point of \(U\) vanishes on the whole sphere. In \(X^*\) take the real linear span of all real and imaginary point evaluations of \(Ah\) on \(U\). Its annihilator lies in the kernel of \(L A\) by the same reasoning. Its norm closure contains \(L A\), by the Hilbert orthogonal complement identity. A finite linear combination therefore gives one scalar reading with the same uniform gap. In dimension two any infinite set of distinct observation directions is a uniqueness set by the one-variable identity theorem. In dimension three a circle of directions alone may be contained in the zeros of a nonzero spherical harmonic.

## Constructing the receiver

There is a second sufficient assumption when one has bounds directly on the angular patterns. Suppose they extend holomorphically and are uniformly bounded on a common complex neighborhood of the observation sphere. Take the real convex hull of the differences \(F_K-f\). Every member has \(L(g)\ge\gamma^2\), and its angular extension has the same common local bound. The closure of its restrictions in \(L^2(E)\) cannot contain zero. Otherwise a sequence tending to zero there would have, by normal-family compactness in local charts, a subsequence converging uniformly on the sphere to an analytic limit zero almost everywhere on \(E\). This gives a zero limit on the whole sphere, contradicting \(L(g)\ge\gamma^2\). The closest member of the closed convex hull of the restrictions to zero therefore defines a real separating functional on \(L^2(E)\), which can be scaled to give the displayed margin. This variant uses no information about the positions of the competitors once its common angular bound has been established.

For computation, if \(y\in X\) represents \(LA\), one choice is \(w_\alpha=S(S^*S+\alpha I)^{-1}y\). Its error in \(X^*\) is \(\|\alpha(S^*S+\alpha I)^{-1}y\|\), which tends to zero by the spectral theorem since \(y\perp\ker S\). The same proof applies to a lossless sound-hard reference and lossless rivals. It also applies to passive rivals of a lossless reference whenever \(P_k(F_K(d))\ge\|F_K\|_2^2\). In that case the full-sphere functional is at least the squared discrepancy.

## A nested example with a genuinely resonant core

At \(k=6.3\) the [asymmetric reference and disk core](buried-oscillation-data-gap.md) satisfy the first bound for every admissible compact rival in that core. The first eigenvalue in the core is below \(k^2\) and the second is above \(k^2\). The [fixed-collar estimate](nonround-second-guard-audit.md) gives a common bound for the full complex scattered trace on an enclosing reporting circle. Consequently one real weighted measurement on any positive-measure part of the observation circle distinguishes this reference from every such rival. This includes competitors approaching a closed wall around a resonant pocket. No minimum thickness or bound on the number of rival pieces enters this application.

One may take the common reporting circle sufficiently large to contain the reference and the entire core. Exterior propagation carries the uniform trace bound from the smaller free guard to this circle by a fixed bounded operator.

For this example the full-pattern gap exceeds 0.94 in the specified angular-mean normalization. For a receiver covering all but an interval of length 0.012 radians, a separate forward sample and an explicit tapered weight give a calibrated threshold of 0.10 and specified positive noise tolerances. For a general small arc, Laurent interpolation gives a single real reading with an aperture-dependent error estimate. [Constants, receiver weights and finite-error proofs](buried-aperture-noise.md)

**What worked.** Energy conservation makes one full-sphere linear functional uniformly positive on differences from the chosen reference. Analyticity on a common reporting sphere allows its uniform approximation on the bounded traces by a measurement supported on a prescribed receiver set. This removes the need to measure the forward direction separately.

**Where it stops.** A positive full-data gap is necessary for this argument, and enclosing the whole family in a common reporting sphere with uniformly bounded traces is substantive. For example a fixed extra component translated to infinity can retain a nonzero full-pattern discrepancy while its oscillatory contribution tends to zero against every fixed angular weight. [Escaping-component calculation](escaping-convex-pieces.md)
