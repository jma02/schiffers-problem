# Eliminating the real-forward exceptions for odd-dimensional hard balls

**Theorem.** The one-plane-wave identification of a true sound-hard ball against arbitrary admissible sound-hard rivals holds at every frequency in every odd \(N\ge3\). Combined with [the even-dimensional theorem](hard-even-angular-fibers.md), this covers every \(N\ge2\).

It remains to handle an odd dimension \(N=2p+1\equiv1\bmod 4\) and a real nonzero forward amplitude. Thus \(p\ge2\) is even and \(\alpha=(N-2)/2=p-1/2\ge1\). The preceding [meromorphic-graph result](hard-odd-exceptional-graph.md) shows that any surviving nonvertical physical meridian is the graph of a single meromorphic angular coordinate \(b(r)\) on \(\mathbb C^*\), holomorphic through infinity with \(b(r)=1+C/r^2+O(r^{-3})\), \(C\ne0\). The two continued hard conormal identities hold on this meromorphic graph everywhere off its poles, by the identity theorem. The true scaled radius is \(a>0\), the axial coordinate is \(s=rb\), and partial radial derivatives \(U_r\) below hold \(s\) fixed.

## Experiment 1. Derive the growing Kelvin exponential in a complex angular sector

Use the exact scattered series \(W=U_+-e^{is}\):

\[
 W=-2^\alpha\Gamma(\alpha)r^{-\alpha}
       \sum_{n\ge0}(n+\alpha)i^n q_n H_{n+\alpha}^{(1)}(r) C_n^\alpha(b),\qquad
 q_n=\frac{aJ'_{n+\alpha}(a)-\alpha J_{n+\alpha}(a)}
           {aH_{n+\alpha}^{(1)\prime}(a)-\alpha H_{n+\alpha}^{(1)}(a)}.
\]

Put \(w=b+\sqrt{b^2-1}\), choosing the branch \(w\sim2b\) at large angle, and \(Z=i a^2 w/(2r)\). For all \(0<|r|\le R_0\) on a bounded argument range, all sufficiently large \(|b|\), and \(\Re Z\ge\delta |Z|\) with fixed \(\delta>0\),

\[
 W=(a/r)^{2\alpha} e^Z
       \left[1+O_{\delta,a,R_0}(|Z|^{-1}+|w|^{-2})\right].
 \tag{1}
\]

There is also the global absolute bound \(|W|\le C |r|^{-2\alpha}e^{|Z|}\) for \(|w|\ge2\). Here are details accounting for the large angular indices and joint limits \(r\to0,\ |b|\to\infty\).

Normalize the radial coefficients by

\[
 D_n(r)=-\Gamma(n+\alpha+1) q_n H_{n+\alpha}^{(1)}(r)
               (2r/a^2)^{n+\alpha}.
\]

For any \(\phi<\pi/2\) these have holomorphic angular-index interpolants \(D_z(r)\) with \(D_z=1+O_{\phi,a,R_0}(|z|^{-1})\) for \(|\arg z|\le\phi,\ |z|\) sufficiently large, uniformly in the above \(r\)-range. All integer \(D_n\) are uniformly bounded there, including finitely many small indices. The angular-order argument of [soft-disk-winding-trace.md](soft-disk-winding-trace.md), Experiment 1, applies to the Bessel order \(z+\alpha\) and its two adjacent orders. Explicitly the normalized singular Hankel \(i\pi(r/2)^\nu H_\nu^{(1)}(r)/\Gamma(\nu)\) and the normalized regular Bessel \(\Gamma(\nu+1)(2/a)^\nu J_\nu(a)\) are both \(1+O(1/|\nu|)\) uniformly in those cones. Inserting \(aJ'_\nu-\alpha J_\nu=(\nu-\alpha)J_\nu-aJ_{\nu+1}\) and \(aH'_\nu-\alpha H_\nu=-(\nu+\alpha)H_\nu+aH_{\nu-1}\) gives \(q_z=-(z/(z+2\alpha))(J_{z+\alpha}/H_{z+\alpha})(1+O(|z|^{-2}))\) at the fixed positive \(a\). This proves the claimed uniform normalization and large-order absence of denominator zeros. The fixed-order small-\(r\) bounds follow directly from the half-integer Hankel formulas. The integer physical functions are single valued even when a local logarithm is used for the order interpolation.

For \(j\ge0\), let \(B_{j,r}(Y)=\sum_{m\ge0} D_{m+j}(r)Y^m/m!\). The contour saddle estimate in the same note gives

\[
 B_{0,r}(Z)=e^Z(1+O_\delta(|Z|^{-1})),\qquad
 |B_{j,r}(uZ)|\le C_\delta e^{u\Re Z}\quad(0\le u\le1)
\]

uniformly in \(j,r\). For the shifted estimate the identical proof uses \(D_{z+j}-1\): \(z+j\) stays in the same cone and \(|z+j|\ge c_\phi(|z|+j)\). Thus the initial radius of the contour and all estimates are independent of \(j\), while the finitely many low integer coefficients are bounded uniformly in \(j\). For bounded \(|uZ|\) use direct summation.

The Gegenbauer generating function factors as \((1-wt)^{-\alpha}(1-t/w)^{-\alpha}\). Hence, after extracting \((\alpha)_n w^n/n!\), its coefficient is

\[
 L_n(w)=\sum_{j=0}^n \frac{(\alpha)_j}{j!}\,w^{-2j}
                 \prod_{h=0}^{j-1}\frac{n-h}{n+\alpha-1-h}.
\]

The gamma factors cancel exactly to give \(W=(a/r)^{2\alpha}\sum D_n Z^n L_n(w)/n!\). Since \(\alpha\ge1\), the product in \(L_n\) is at most one, giving the global absolute bound. The \(j=0\) contribution is \(B_{0,r}(Z)\). For \(j\ge1\), put \(n=m+j\) and insert the beta integral for \(1/(m+\alpha)_j\). The \(j\)-term in the full sum is

\[
 \frac{(\alpha)_j}{j!}\frac{(Z/w^2)^j}{(j-1)!}
 \int_0^1 u^{\alpha-1}(1-u)^{j-1} B_{j,r}(uZ)\,du.
\]

Absolute convergence justifies rearranging at each fixed pair. In the indicated cone, \(u^{\alpha-1}\le1\) and the integral is at most \(C e^{\Re Z}(j-1)!/(\Re Z)^j\). Summing in \(j\ge1\) gives \(O_\delta(e^{\Re Z}|w|^{-2})\) since \((\alpha)_j/j!\) grows polynomially. This proves (1).

On relative polydisks \(|r'-r|\le c_\delta |r|,\ |b'-b|\le c_\delta |b|\), a slightly narrower cone preserves the preceding relative estimate and comparability of \(|Z|,|w|\). Cauchy estimates thus bound the logarithmic derivatives of its analytic error by its size times \(O(1/|r|)\) and \(O(1/|b|)\). In particular, in the same growing regime,

\[
 r W_r/W=-(2+o(1))Z,\qquad r b W_s/W=(1+o(1))Z .
 \tag{2}
\]

Here \(r(\partial_r Z)_s=-Z(1+b/\sqrt{b^2-1})\) and \(r b\,\partial_s Z=bZ/\sqrt{b^2-1}\); the derivative of \(r^{-2\alpha}\) contributes just a bounded log derivative. The estimates cover the bounded \(r\) and small \(r\) limits used below.

**What worked.** Complex-order interpolation keeps relative exponential errors small off the positive ray, and the exact Gegenbauer convolution handles the second angular root uniformly. An absolute estimate on all terms would lose the distinction of nearby exponents at \(r=\pm a\).

## Experiment 2. Locate every permitted finite pole of the meridian

For a meridian graph \(s=r b(r)\), tangency of \(\nabla U_+\) gives

\[
 \frac{ds}{dr}=\frac{b U_r+U_s}{U_r+b U_s}.
 \tag{3}
\]

When the Kelvin term dominates the incident wave, with a gap exceeding every fixed multiple of \(\log |b|\) in the finite-\(r\) comparisons below, (1)–(2) imply \(ds/dr=(2+o(1))b\). Thus \(r b'/b=1+o(1)\). When the incident wave dominates by such a gap and both terms have the derivative control in (2), or when the global absolute Kelvin bound leaves a fixed linear exponential margin, (3) instead gives \(ds/dr=(1+o(1))/b\) and \(r b'/b=-1+o(1)\). For the absolute-bound case, Cauchy bounds on sufficiently small fixed relative polydisks preserve the linear margin when estimating derivatives of \(W\) at the center; all polynomial factors are negligible.

At a finite pole \(r_0\ne0\) of \(b(r)\), \(r b'/b\) must diverge along every approach. If \(|r_0|>a\), choose an approach ray in \(r-r_0\) such that \(ir b\) is asymptotically positive real: the local pole of positive integer order supplies any desired phase for \(b\). Then \(\Re(i r b)>|Z|+c|b|\) as \(|r|\to |r_0|>a\), and incident domination contradicts the pole. If \(|r_0|<a\), choose the ray making \(Z\) asymptotically positive real; the Kelvin term beats the absolute incident bound by \(c|b|\). If \(|r_0|=a\) and \(r_0^2\ne a^2\), choose that same Kelvin direction. The incident real exponential rate relative to \(|Z|\) now tends to \(\Re(r_0^2/a^2)<1\), still giving a strict gap.

At \(r_0=\pm a\) suppose the pole has order \(m\ge2\). Choose a ray \(r-r_0\) for which \(Z\) stays in a strict growing cone, and

\[
 \big|\Re(i(r-a^2/r)b)\big|\ge c |r-r_0|^{1-m}.
\]

The first property is open and nonempty in the ray angle; the excluded directions for the second form a finite set by the nonzero leading Laurent term \(2(r-r_0)b\). The correction \(Z-ia^2 b/r=O(1/|b|)\) is negligible. One of the two exact exponentials now dominates the other by a gap growing faster than \(\log|b|\). The relative estimate (1) and its derivative give one of the two bounded slopes, again impossible. Therefore \(b\) has at most two finite poles outside the origin, both simple and located at \(\pm a\).

**What worked.** Angular continuation around a meromorphic pole allows a favorable probing phase. Even where incident and Kelvin phases first coincide at the true or signed true radius, any pole of order two or more separates their next phases.

**Where it stops by itself.** A simple pole at either of these two radii need not separate the incident and Kelvin exponentials.

## Experiment 3. Eliminate a transcendental singularity at the center

Put \(t=1/r\) and \(G(t)=(t^2-a^{-2})b(1/t)\). This is entire by the preceding pole exclusions, and by the analytic forward graph at \(t=0\). If \(G\) were transcendental, choose arbitrarily large Wiman–Valiron radii \(R\) outside the exceptional set of finite logarithmic measure. At a maximum modulus point \(t_R\), central index \(\nu_R\to\infty\), uniformly for \(|u|\le 2\pi\),

\[
 G(t_R e^{iu/\nu_R})=G(t_R)e^{iu}(1+o(1)),\qquad
 tG'(t)/G(t)=(1+o(1))\nu_R
\]

on those points. The derivative statement also follows by Cauchy estimates on a slightly larger disk in the rescaled \(u\)-coordinate of the local uniform monomial approximation. The standard theorem provides substantially larger disks \(R/\nu_R^\tau\) for fixed \(1/2<\tau<1\). [Wiman–Valiron maximum-point theorem, Bergweiler](https://arxiv.org/pdf/0901.2690)

The maximum modulus of a transcendental entire function exceeds every fixed power of \(R\) on sufficiently large radii. On this short arc the denominator \(t^2-a^{-2}\) changes by relative \(1+o(1)\). Choose \(u\) so that \(i a^2 t\, b(1/t)\) is asymptotically positive real, using the full turn \(e^{iu}\). Then \(|b|\to\infty,\ |r|\to0\) and \(Z\sim i a^2 t b\) lies in a strict growing cone. The exponent \(\Re Z\) exceeds \(|r b|\) by a fixed fraction of \(|Z|\), uniformly absorbing polynomial factors in \(r^{-1},b,Z\). The Kelvin slope in (3) gives \(r b'(r)/b(r)\to1\). But \(t\,d\log b(1/t)/dt=tG'/G-2t^2/(t^2-a^{-2})\) tends to infinity in modulus along the same points. Since the former is the negative of the latter, this is impossible. Hence \(G\) is a polynomial and \(b(r)\) is rational.

Nor can \(b\) have a pole of order \(m>0\) at \(r=0\). Its leading Laurent term allows a ray making \(Z\), of order \(r^{-(m+1)}\), asymptotically positive real. The Kelvin slope gives \(r b'/b\to1\) while the Laurent expansion gives \(-m\). Thus \(b\) is bounded at the center. Partial fractions now imply

\[
 b(r)=1+\frac{K}{r^2-a^2}
\]

for some \(K\ne0\): there are just the two possible simple poles, and the \(1/r\) term at infinity vanishes by the forward graph expansion. In particular the resulting graph is invariant under \(r\mapsto-r\) with \(b\) held fixed.

**What worked.** Maximum-point angular rotation tests a genuinely transcendental candidate without assuming a tract or any a priori bound on its order. Only a rational even graph survives.

## Experiment 4. The signed-radius symmetry gives an independent incoming wave

For odd \(N\), the normalized regular radial \(j_n(r)=r^{-\alpha}J_{n+\alpha}(r)\) has parity \((-1)^n\) and \(y_n(r)=r^{-\alpha}Y_{n+\alpha}(r)\) parity \((-1)^{n+1}\). The common real normalization can be used on \(r>0\) and followed analytically; these parities follow from the half-integer Bessel identities or the regular/irregular power series. Thus \(h_n^{(1)}(-r)=(-1)^n h_n^{(2)}(r)\) for the normalized radial Hankels. With the graph's evenness, both \(U_+(-r,b)\) and \(U_-(r,b)\) satisfy the meridional hard conormal on the very same graph. For the former the two independent old coordinates \((r,s)\) are simultaneously negated, preserving their metric and the conormal relation. Their identical incident terms \(e^{-is}\) cancel under subtraction. What remains is a pure incoming wave \(M=e^{-ir}r^{-p}A_M\), with degree coefficients proportional to \((-i)^n(q_n-\bar q_n)\) times the real angular normalization. Its amplitude \(G_M(b)=A_M(0,b)\) is nonzero as an analytic function: high-order \(q_n\) are asymptotic to a nonzero pure-imaginary multiple of positive \( (a/2)^{2(n+\alpha)}/[\Gamma(n+\alpha)\Gamma(n+\alpha+1)]\), up to a factor tending to one. At least one corresponding angular coefficient is nonzero; uniqueness of the angular expansion proves the assertion.

Along the surviving graph \(b=1+O(r^{-2})\) at real \(r\to+\infty\), put \(L=(U_+)_r/(U_+)_s=O(r^{-p})\). Tangency of the incoming difference gives exactly

\[
 c_M-Lr^{-1}\partial_b A_M=0,\qquad
 c_M=(-i-p/r)A_M+(\partial_r A_M)_b-(b/r)\partial_b A_M.
\]

Apply the positive-end finite scattering jet from Section 4 of [hard-even-angular-fibers.md](hard-even-angular-fibers.md) with sign \(\sigma=-1\). If \(m=\operatorname{ord}_1 G_M=0\), \(c_M\to-iG_M(1)\ne0\). For \(m>0\), \(r^m c_M\to-(1+p/m)C_{m-1}\ne0\). In either case \(\partial_b A_M=O(r^{\max(0,1-m)})\), and in the \(m>1\) case the sharper bound \(O(r^{1-m})\) from the jet applies. The second term is lower order than \(r^{-m}\). This is the final contradiction. It excludes every nonconstant-radius meridian in the previously exceptional odd-dimensional case. Constant radii and the physical obstacle follow by the high-mode Neumann radial energy, compactness, and connected exterior as in the preceding ball notes.

**What worked.** The signed-radius symmetry supplies a pure incoming field even though odd-dimensional Hankel functions have no additive logarithmic monodromy.

**Where it stops.** The angular-order estimates and signed-radius parities use the true ball's partial waves; this completes the ball cases without settling general smooth obstacles.

**Restart note.** The dependency chain is the even-note angular hard proof through the single remaining grazing root, [hard-odd-exceptional-graph.md](hard-odd-exceptional-graph.md) to obtain a meromorphic graph, the Poisson saddle estimate proved in [soft-disk-winding-trace.md](soft-disk-winding-trace.md), and the four experiments here. The new analytic steps to audit are the shifted Gegenbauer beta sum, differential estimates at coalescing phases \(r=\pm a\), the global meromorphic-to-entire step, and the parity subtraction.

## Experiment 5. Deterministic finite-mode check of the Kelvin coefficient and slope

The standard-library script [hard_odd_kelvin_check.py](hard_odd_kelvin_check.py) evaluates the normalized exact modal sum, using stable upward recurrences for the normalized singular Hankel factors and the scaled Gegenbauer polynomials. In dimensions five and nine it tests \(a=1.2,\ r=0.32+0.14i,\ \arg Z=0.25\) at \(|Z|=24,48,96,160\). Central differences in the independent \(r,s\) coordinates check the meridian slope in (3).

| \(N\) | amplitude ratio error, first → last | scaled slope error \(|(ds/dr)/b-2|\), first → last |
|---|---:|---:|
| 5 | 0.14519 → 0.022913 | 0.10522 → 0.018257 |
| 9 | 0.26265 → 0.046593 | 0.21977 → 0.041804 |

**What worked.** Both errors decrease at every tested doubling in both dimensions, verifying the normalization and the use of independent \(r,s\) derivatives in this numerical example.

**Where it stops.** This check samples a single tilted phase. It does not certify the continuous-sector asymptotic or the meromorphic-graph argument, for which Experiments 1–4 provide independent proofs.
