# A single soft-ball plane wave at every frequency, using angular fibers

**Theorem.** In every dimension \(N\ge2\), let the true sound-soft obstacle be a ball of unknown center and radius. One prescribed plane wave at any positive frequency and its full complex far field identify that ball among all bounded \(C^2\) sound-soft obstacles with connected exterior. The competing boundary may be disconnected and need not be analytic. In particular this gives the planar disk at every \(ka>0\).

Translate to the true center, remove the constant incident phase, and scale to \(k=1\). Write \(a>0\) for the radius, \(r>0\) for physical radius, \(\mu=d\cdot x/r\) for the angle cosine, \(p=(N-1)/2\), and \(\ell=\log r\). Allow independent complex \(\ell,\mu\), with \(r=e^\ell\). The outgoing continuation is \(U(\ell,\mu)\); set \(U^\#(\ell,\mu)=\overline{U(\bar\ell,\bar\mu)}\). Both are single-valued on this logarithmic cover. Define \(H=e^{-ir}U\).

## Experiment 1. Verify the angular growth and both radiation estimates

The spherical partial waves are \(r^{-\alpha}J_{\nu}(r)\) and \(r^{-\alpha}H_{\nu}^{(1)}(r)\), \(\alpha=(N-2)/2,\ \nu=n+\alpha\). The outgoing coefficient relative to the incoming regular wave of degree \(n\) is \(-J_\nu(a)/H_\nu^{(1)}(a)\). The angular factors are \(\varepsilon_n i^nT_n(\mu)\) in the plane (weights \(1,2,2,\ldots\)), or constant multiples of \((n+\alpha)i^n C_n^\alpha(\mu)\) in higher dimensions. The incident part sums to \(e^{ir\mu}\). For the incoming conjugate use the conjugate coefficients and \(H_\nu^{(2)}\). These formulas follow by imposing zero trace degree by degree. The denominator is nonzero by the real Wronskian.

The functions \(H,U,U^\#\) are entire in \((\ell,\mu)\), and on each compact \(\ell\)-set \(K\)

\[
 \log^+ |H(\ell,\mu)|\le C_{K,a,N}(1+|\mu|).
 \tag{1}
\]

For clarity, the angular polynomials have size at most \([C_N(1+|\mu|)]^n\) times a fixed polynomial in \(n+1\), by their recurrences. The degree ratios have size at most \(C_{a,N}^{n+1}(1+n)^b/(n!)^2\) by fixed-argument large-order Bessel estimates. On any compact logarithmic radial set, the two fixed-order Hankel functions \(H_\alpha^{(1)}(e^\ell),H_{\alpha+1}^{(1)}(e^\ell)\) are holomorphic and bounded; indeed the only singularity in the finite radial plane is at zero, and the log plane unfolds that singularity's monodromy. The recurrence \(H_{\nu+1}=2\nu H_\nu/r-H_{\nu-1}\), with \(1/|r|\) bounded there, gives \(|H_{n+\alpha}^{(1)}|\le C_K B_K^{n+1}n!\) by induction. Fixed powers of \(r\) pose no issue on the log plane. Summation of the resulting \(C^n(1+|\mu|)^n/n!\) upper bound gives locally normal convergence and (1). The same arguments give real-space analytic continuation away from the center. [Hankel recurrence](https://dlmf.nist.gov/10.6.E1)

Fix for example \(\beta=\pi/4\). On the far strip \(\ell=x+iy,\ x\ge1,\ |y|\le\beta\), one has

\[
 \begin{split}
   H(\ell,\mu)&=e^{i r(\mu-1)}+e^{-p\ell}A_+(\ell,\mu),\\
   e^{ir}U^\#(\ell,\mu)&=e^{-i r(\mu-1)}+e^{-p\ell}A_-(\ell,\mu),\\
   |A_+|+|A_-|&\le C\exp(C(1+|\mu|)).
 \end{split} \tag{2}
\]

For both fixed orders \(\alpha,\alpha+1\), the standard large-argument Hankel asymptotics bound the outgoing radial function by \(C |r|^{-1/2}e^{-\Im r}\) uniformly on this closed sector. Apply the same degree recurrence with \(|r|\ge1\); its common radial factor stays unchanged and it gives \(|H_{n+\alpha}^{(1)}|\le C B^{n+1}n! |r|^{-1/2}e^{-\Im r}\). The degree ratio leaves one factorial in the denominator as before, now uniformly at infinity. The conjugated incoming factor has the corresponding bound on the symmetric strip. This proof treats integer and half-integer orders together. [Fixed-order outgoing Hankel asymptotics](https://dlmf.nist.gov/10.17.E5)

**What worked.** Growth is uniform of finite exponential type in the angular variable, including complex angles of arbitrary magnitude. The far-angular estimate only needs a fixed strip of the physical logarithmic sheet. It avoids any holomorphy requirement at reciprocal radius zero.

**Where a radial argument failed.** The even-dimensional amplitude has radial logarithmic monodromy and its large-radius asymptotic need not converge as a series in \(1/r\). Radial moments then require conditions on winding; the angular variable is entire on every log sheet.

## Experiment 2. A common-zero curve has empty fibers on the far strip

Let \(C\) be a reduced irreducible one-dimensional component of the common zero locus \(U=U^\#=0\) in \(\mathbb C^2_{\ell,\mu}\), and suppose \(\ell\) is nonconstant on \(C\). Each fiber in \(\mu\) is discrete. Let

\[
 Z=\{\ell:H(\ell,1)=0\}.
\]

This is a closed discrete subset of the log plane: (2) gives \(H(\ell,1)=1+O(e^{-px})\) uniformly on the far strip. For every integer \(q\ge2\) define on \(\mathbb C\setminus Z\)

\[
 S_q(\ell)=\sum_{(\ell,\mu)\in C}(\mu-1)^{-q}.
 \tag{3}
\]

The sums use local intersection multiplicity. They are holomorphic there even if the angular fibers are infinite. This is the holomorphic trace lemma of [sphere-complex-trace.md](sphere-complex-trace.md), Experiment 1, applied locally with \(w=\mu-1\) as fiber, \(\ell\) as base, and ambient entire-in-\(w\) divisor \(H(\ell,1+w)/H(\ell,1)\). For each compact set of base values away from \(Z\) the denominator is bounded away from zero, the normalized value at \(w=0\) equals one and (1) bounds positive log growth by \(C_K(1+|w|)\). Jensen gives \(O_K(R)\) roots within \(|w|\le R,\ R\ge1\). The absence of roots near \(w=0\) is locally uniform. For completeness, after rescaling \(w=Rz\), positivity of the radial log means centered at zero bounds the local \(L^1\) norm of the divisor's log modulus by \(O_K(R)\) on each compact product. Poincaré–Lelong bounds the rescaled divisor area by \(O_K(R)\). A smooth angular-fiber cutoff at scale \(R\) gives distributional \(\bar\partial\) error \(O_K(R^{1-q})\) under projection, by closedness of the curve current. Dyadic summation ensures locally uniform convergence of the cutoff traces. Continuity at finite ramification follows from local Weierstrass polynomials. This proves (3) is holomorphic.

On the strip \(x>X,\ |y|<\beta\) take \(X\) large, fixed. At every common zero put \(F=r(\mu-1)\). Equation (2) yields

\[
 e^{|\Im F|}\le C e^{-px}\exp(C(1+|\mu|)).
\]

In particular \(|\mu|\ge c x\) and \(|\Im F|\le C(1+|\mu|)\). Since \(|F|=e^x|\mu-1|\), this implies

\[
 \frac{|\Im F|}{|F|}\le C e^{-x}.
 \tag{4}
\]

No angular restriction has been made in deducing (4). Jensen on the angular divisor normalized at \(\mu=1\), now using (2), gives

\[
 \#\{(\ell,\mu)\in C:|\mu-1|\le R\}\le C e^x R,\qquad R\ge1,
 \tag{5}
\]

uniformly on the far strip: \(|H(\ell,1)|\ge1/2\), and at \(|\mu-1|\le2R\) the incident exponential has log modulus at most \(2 e^xR\), while the normalized scattered amplitude has positive log at most \(C(1+R)\).

The trace \(T(\ell)=e^{-2\ell}S_2(\ell)=\sum F^{-2}\) is holomorphic on the far strip. By (4) every summand belongs to the same convex cone \(\{z:\Re z>0,\ |\Im z|\le C e^{-x}\Re z\}\). By (5) and the lower bound \(|\mu-1|\ge c' x\) every summand is from a large angular radius, and dyadic summation gives

\[
 |T(\ell)|\le C e^{-x}/x,\qquad
 |\Im T(\ell)|\le C e^{-x}\Re T(\ell).
 \tag{6}
\]

If \(T\) is not identically zero on the strip, then \(\Re T>0\) everywhere there (use the minimum principle and (6)). A branch of \(\log T\) has harmonic argument bounded in absolute value by \(C e^{-x}\). On a disk of fixed radius \(\beta/2\) centered at \(x\) on the real axis and still in the strip, the interior gradient estimate for a harmonic function gives

\[
 \left|\frac{d}{dx}\log |T(x)|\right|
 =|\partial_y\arg T(x)|\le C_\beta e^{-x}.
\]

Integration from a fixed large \(x_0\) then bounds \(\log|T(x)|\) below uniformly as \(x\to\infty\). This contradicts the decay in (6). Hence \(T=0\) on the entire open far strip. The strict positivity of the real part of each possible summand shows that **every angular fiber of \(C\) is empty there**.

**What worked.** Each reciprocal-squared phase lies near the positive real axis. Their holomorphic sum cannot tend to zero if its argument has an integrably small variation across a strip of fixed width. The Jensen bound gives precisely this decay, independently of how many sheets of the curve enter the angular fiber.

**Where a simpler argument failed.** A single-branch harmonic gradient argument would require an angular graph extending over the whole strip. The trace removes that global parametrization requirement.

## Experiment 3. Empty angular fibers propagate to all radii

All the holomorphic moments \(S_{2m}\) now vanish on the far strip. The complement of the discrete \(Z\) in the log plane is connected. By the identity theorem they vanish for every \(\ell\notin Z\).

At each such fixed \(\ell\) the meromorphic function

\[
 G_\ell(z)=\sum_{(\ell,\mu)\in C}\frac1{(\mu-1)^2-z}
\]

has Taylor coefficients \(S_{2m}\) at zero, starting with \(m=1\). This follows by local normal convergence using the angular Jensen bound and local separation from \(\mu=1\). Every distinct finite denominator zero is a genuine pole; its residue is a negative integer, even if two different angular values give the same square. Since the Taylor series vanishes, \(G_\ell=0\) identically and the fiber is empty. Thus the entire nonconstant holomorphic projection of \(C\) would have to lie in \(Z\). This contradicts the open mapping theorem on its normalization. Consequently every one-dimensional common-zero component has constant \(\ell\). Two-dimensional components are impossible since \(H\) is nontrivial. Local analytic sets have finitely many irreducible germs, each belonging to a global component of the closed common-zero set. It follows that \(\ell\) is locally constant on the entire common-zero set, including its isolated points.

The punctured true field is real analytic and agrees with any equal-data rival field on its entire exterior with the center deleted, by Rellich and unique continuation. A connected open set in dimension at least two remains connected upon deletion of a single point. On a rival wall away from the center, continuity and Dirichlet data give \(U=U^\#=0\) for its real coordinates \((\log r,\mu)\), including any incident-axis point. Therefore the radius is locally constant on the wall away from the center. Any connected compact smooth wall component remains connected on removing at most one point; for a one-dimensional wall it is a circle. Every such component has constant positive radius and cannot contain the center by continuity. A connected closed hypersurface contained in a sphere of the same dimension is the entire sphere, by invariance of domain and compactness. The connected rival exterior and its usual one-sided boundary regularity then give one ball.

Finally two positive radii \(a,b\) cannot be distinct common zero spheres. Every angular mode \(R_n(r)\) of the true total field would vanish at both. Between them the radial equation, multiplied by \(r^{N-1}\overline{R_n}\), gives

\[
 \int_{\min(a,b)}^{\max(a,b)}
 \left(r^{N-1}|R_n'|^2+r^{N-3}[n(n+N-2)-r^2]|R_n|^2\right)dr=0.
\]

For sufficiently large \(n\) the bracket is strictly positive on that interval, contradicting the nonzero regular-plus-outgoing mode and the regular/outgoing Wronskian. An empty rival is impossible since a plane wave has no zero Dirichlet trace. This proves the theorem.

**What worked.** The only excluded base values form a discrete set. Once one open set of angular fibers is empty, all even traces vanish across the connected complement, and their meromorphic generating function detects every fiber point without cancellation.

**Where it stops.** For a general true obstacle, one incident wave does not provide a single entire angular variable parametrizing arbitrary boundary points as in the spherical case. A hard wall supplies a normal-derivative condition rather than simultaneous scalar zeros of \(U,U^\#\).

**Restart note.** Experiments 1–3 constitute the positive even-dimensional result. The earlier file [soft-disk-winding-trace.md](soft-disk-winding-trace.md) records why an attempted radial-fiber trace treated only curves with nonzero winding. The angular-fiber argument here does not assume any radial winding and includes the true planar disk.

## Experiment 4. Read the planar radius from the centered Fourier data

The [two-sheet angular-decay characterization](angular-decay-all-dimensions.md) shows that the roundness hypothesis in the planar theorem can be tested on the measured far field. In two dimensions let \(b_n\) be the complex Fourier coefficients of that far field after rephasing it to a center \(c\). If \(|b_n|\le B C^{|n|}/(|n|!)^2\), every generating nonempty soft obstacle is a disk centered at \(c\). The positive-radius disk modes conversely obey this bound. The far field of the translated obstacle \(D-c\) is \(F_{D-c}(\hat x,d)=e^{-ik(d-\hat x)\cdot c}F_D(\hat x,d)\); a fixed nonzero far-field convention constant has no bearing on the following limit.

Once centered, the physical radius is explicitly

\[
 a_{\rm phys}=\frac2{e k}\lim_{n\to\infty} n\,|b_n|^{1/(2n)} .
\]

The outgoing-to-far Hankel phase cancels the plane-wave degree phase, leaving a fixed nonzero constant times \(e^{-in\alpha}J_n(k a_{\rm phys})/H_n^{(1)}(k a_{\rm phys})\) for positive \(n\). At fixed positive \(x=k a_{\rm phys}\), the magnitude of that ratio is asymptotic to \(\pi (x/2)^{2n}/[n!(n-1)!]\). Stirling gives the stated limit. In particular at most one rephasing center of a given physical nonzero column can have this decay, since the resulting one obstacle would have to be a disk about both centers.

**What worked.** The far field's high angular orders supply the radius without checking a finite number of potentially vanishing modes.

**Where it stops.** This exact-data limit is not a stability estimate; the high-order coefficients have squared-factorial decay.
