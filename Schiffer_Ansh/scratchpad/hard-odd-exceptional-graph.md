# What remains at a real forward phase for a hard odd-dimensional ball

Consider an odd dimension \(N=2p+1\ge3\), and suppose the forward amplitude \(F(1)\ne0\) is real in the convention \(u^s=e^{ir}r^{-p}F+o(r^{-p})\). The previous odd-dimensional theorem already treats the nonreal forward phases. The angular-fiber method of [hard-even-angular-fibers.md](hard-even-angular-fibers.md) has no logarithmic jump at half-integer Hankel orders. It still severely restricts a putative equal-data closed wall.

**Result.** Any nonconstant-radius off-axis hard meridian component of the kind in that note is a single-valued meromorphic angular graph \(b=b(r)\) on \(\mathbb C^*\), with \(b\) holomorphic at \(r=\infty\), \(b(\infty)=1\), and

\[
 b(r)=1+C/r^2+O(r^{-3}),\qquad C\ne0 .
\]

This is a constraint, not an exclusion of all such meridians.

## Experiment 1. Separate the only bounded angular branch

Use the entire-in-angle hard determinant \(P(r,b)\) and gradient slope formulas (2)–(4) of the linked note. In odd dimensions the phase-normalized amplitudes \(A_\sigma(1/r,b)\) are entire in the reciprocal radius \(t=1/r\) as well as in \(b\), by the exact finite spherical Hankel polynomials. All other quantities are single valued over \(r\ne0\), so we work on the punctured radial plane rather than its log cover, using log coordinates only on a tilted far strip.

Section 2 of the linked proof rules out all finite nongrazing angular limits. Section 3 excludes backward grazing independently of parity. The first part of its Section 4 implies that every bounded angular limit on the strip is forward and satisfies \(\zeta=r(b-1)\to0\). The function \(P(t,1+t\zeta)\), with \(E=e^{i\zeta}\) substituted, is holomorphic through \(t=0\). Its restriction there is \(F(1)-\overline{F(1)}e^{2i\zeta}\), with nonzero \(\zeta\)-derivative at \(\zeta=0\). The implicit function theorem gives a unique holomorphic germ \(\zeta=g(t)\), \(g(0)=0\), accounting for all bounded angular roots of a hard component far out on this strip. If a component contains a point on this germ sufficiently far out, it contains the whole connected local graph on the tail by uniqueness of the regular determinant branch and the identity theorem. Otherwise its fibers have only the large angular branch regime. The latter regime lies uniformly outside every bounded angular disk after moving the strip far enough; this follows by subsequence contradiction from the already checked finite angular limits and local IFT uniqueness.

On every large angular root, the horizontal phase continuation in Section 5 of the same note remains valid: its terminal compact ring excludes both grazing directions, so the proof does not require eliminating an *independent* forward root in the same angular fiber. Thus those large roots satisfy \(|\Im(r(b-1))|\le M(1+|b|)\) and give a cone of aperture \(o(1)\) for all summands \([r(b-b_0)]^{-2}\), with \(b_0>1\) the same fixed Jensen anchor. Form the full holomorphic angular sum \(T\) there. If the bounded graph is present, subtract its single explicit holomorphic contribution \([r(1+r^{-1}g(1/r)-b_0)]^{-2}\), which has multiplicity one since the reduced determinant in \(\zeta\) is regular. The remainder is exactly the positive-cone sum over the large roots. Its absolute value is \(O(1/|r|)\) and its argument is \(o(1)\) unless it is zero. The harmonic gradient argument forces the remainder to vanish identically. Consequently every far-strip fiber is either empty throughout, which eliminates its component, or contains exactly the single root \(b_g=1+r^{-1}g(1/r)\).

**What worked.** One allowed grazing branch can be removed before summing over the otherwise uncontrolled large angular branches.

**Where it stops.** At real forward phase a genuine small-\(\zeta\) determinant root persists on the original sheet. An odd-dimensional Hankel function has no additive monodromy to replace this field by a second growing outgoing wave.

## Experiment 2. Propagate singleton angular fibers globally

For the surviving nonvertical component the angular traces \(S_q(r)=\sum (b-b_0)^{-q}\) are holomorphic off the discrete zero set \(Z\) of \(P(r,b_0)\) on \(\mathbb C^*\). We first work on this connected complement; extension across \(Z\) will follow from the closed graph itself.

On the far open strip, \(S_{2m}=S_2^m\) and \(S_3/S_2=(b_g-b_0)^{-1}\). The identities for all even moments continue through \(\mathbb C^*\setminus Z\). For any such \(r\) the angular-squared resolvent is \(S_2/(1-zS_2)\), by its Taylor coefficients; if \(S_2=0\) the fiber is empty. Every actual pole residue must be a negative integer counting the number of points with its square. This rational function has exactly one pole of residue \(-1\) when \(S_2\ne0\). Thus the angular fiber then consists of exactly one point of multiplicity one, whose value must be

\[
 b(r)=b_0+\frac{S_2(r)}{S_3(r)} .
\]

The right-hand side is initially meromorphic on \(\mathbb C^*\setminus Z\) and agrees with the far graph \(1+r^{-1}g(1/r)\). At an isolated \(r_0\in Z\) an essential singularity of this meromorphic function would have every finite angular value as a cluster value by the meromorphic Casorati–Weierstrass theorem. The sequences can be taken at ordinary graph points with \(S_2\ne0\) by continuity and local approximation away from the other isolated exceptions. Closedness would then put the entire vertical line \(\{r_0\}\times\mathbb C\) inside \(C\), impossible for an irreducible nonvertical complex curve of dimension one. Thus the graph extends meromorphically across \(Z\). If \(g\not\equiv0\), the slope formula for \(d\zeta/d\ell\) on the grazing branch reads \(d\log\zeta/d\ell=-1+o(1)\). Comparing with the finite order of its analytic zero at \(t=0\) gives \(g(t)=C t+O(t^2)\) with \(C\ne0\). If \(g=0\) the graph is \(b=1\) identically, which cannot contain the physical off-axis meridian. This proves the claimed forward expansion.

**What worked.** A single bounded meridian leaf at infinity forces a single meromorphic angular coordinate globally, even if other sheets were initially allowed in the continuation.

**Where it stops.** A meromorphic function on the punctured radial plane with this expansion at infinity can still have an essential singularity at zero. Meromorphic angular graphs with compact real plane meridians exist in the absence of the full Neumann identities. For example \(b(r)=(r-a)/h\) parametrizes the radial wall \(r=a+h\cos\theta\) when \(a>|h|>0\), so being a graph alone is not a topological contradiction.

**Restart note.** To improve the exceptional odd-dimensional case, the remaining analytic graph must satisfy both hard ODEs at every point where its coefficients are regular, not merely at infinity. The angular fibers and their multiplicities no longer need to be classified.
