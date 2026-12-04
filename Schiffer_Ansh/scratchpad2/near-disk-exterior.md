# Full one-wave uniqueness for a planar near-disk class above its eighth eigenvalue

Fix \(k=129/20,\ \epsilon=10^{-10}\). Let \(D\) be any filled, sound-soft planar obstacle with \(C^2\) polar graph satisfying
\[
            1\le\rho(\theta)\le1+2\epsilon,\qquad |\rho'(\theta)|\le3\epsilon.
\]
For every prescribed single plane-wave direction, its full complex far field distinguishes \(D\) from every admissible sound-soft rival \(K\), with arbitrary sizes, wall positions and numbers of components. In particular this holds for the explicit asymmetric analytic convex wall
\[
 \rho^3=1+\epsilon(3+\cos2\theta+\cos3\theta+\sin3\theta).
\]
The frequency satisfies \(\lambda_8(D)<k^2<\lambda_9(D)\). Scaling gives an example at every prescribed positive frequency. The [conormal sign certificate](winding-example.md) proves the spectral assertion and excludes every proper contained rival. Here we show that equal far fields force containment.

## Experiment 1. Find barriers that a protruding obstacle cannot cross

Orient the polar axis along the given incident direction. Write \(U_0\) for the unit-disk total field, \(U_D\) for the physical total field of \(D\), and \(U_0^s\) for the scattered part of \(U_0\). Put
\[
        r_j=(6+2j)/5,\quad 0\le j\le24,\qquad R=r_{24}=54/5 .
\]
The following are uniform bounds for the unit disk.

| Set | Certified bound |
|---|---|
| Every entire circle \(r=r_j\) | \(\lvert U_0\rvert>0.002\) |
| Segment \(\theta=\pi/2,\ 6/5\le r\le R\) | \(\lvert U_0\rvert>0.1\) |
| Whole far region \(r\ge R\) | \(\lvert U_0^s\rvert<0.929\) |

The [Arb checker](near_disk_exterior_check.py) uses 160 bits of precision and runs with Python and python-flint. Its circle proof took 3,593 terminal intervals and at most twelve bisections in angle. The transverse proof used 1,024 equal radial intervals. The argument below proves that the checks cover the continua between all evaluated points.

Let \(H_n=H_n^{(1)}\), \(e_0=1,\ e_n=2\) for \(n\ge1\), and set \(c_n=e_ni^n J_n(k)/H_n(k)\). Separation of variables gives
\[
              U_0=e^{ikr\cos\theta}-\sum_{n\ge0} c_nH_n(kr)\cos n\theta .
\]
For \(r\ge1\) the uniform truncation error for \(n<30\) is at most
\[
       T=\frac{2(k/2)^{30}}{30!}\frac{1}{1-(k/2)/31}<2\cdot10^{-17}.
\]
Indeed \(|J_n(k)|\le(k/2)^n/n!\) by the integral representation of \(J_n\). Nicholson's integral implies that \(|H_n(t)|\) decreases in \(t>0\) for \(n\ge0\) and increases with \(n\) at fixed \(t\). [Bessel integral](https://dlmf.nist.gov/10.9.E4) · [Nicholson's integral](https://dlmf.nist.gov/10.9.E30)

At fixed \(r\), the angular derivative of the truncated total field \(P\) has modulus at most
\[
                 L_\theta=kr+\sum_{n<30}n|c_nH_n(kr)|.
\]
On a dyadic subinterval of \([0,\pi]\) of midpoint \(t\) and half-width \(h\), the verifier compares \(|P(r,t)|-hL_\theta-T\) to \(0.002\), subdividing until it certifies each part. The disk field is even in \(\theta\). This gives the first bound on each full circle. Along the transverse segment the incident wave equals one and the odd terms vanish. The radial derivative of \(P\) there has modulus at most
\[
   L_r=k|J_0(k)|\frac{|H_1(k)|}{|H_0(k)|}
               +2\sum_{\substack{2\le n<30\\n\ {\rm even}}}(k+n)|J_n(k)|<23.
\]
Use \(H'_0=-H_1\), \(H'_n=H_{n-1}-nH_n/t\) and the preceding monotonicities. Midpoint evaluations with error \(hL_r+T\) give the transverse bound. At \(R\), the sum \(\sum_{n<30}|c_nH_n(kR)|+T\) is less than \(0.928151\). Monotonicity in the argument gives the same far bound for every larger radius.

**What worked.** Circles spaced by \(2/5\) have a verifiable positive margin, and one straight segment connects them to infinity through a region where the field stays nonzero. An initial floating-point scan suggested the circles. The reported bounds use ball arithmetic, derivative estimates and a uniform series tail. **What failed.** The sum of absolute scattered mode amplitudes exceeds one on inner circles. Applying the far-region triangle estimate to the whole exterior loses the cancellation that the interval proof retains.

## Experiment 2. Transfer the barriers to the physical field

Since \(D\) contains the unit disk, \(w=U_D-U_0\) solves the outgoing exterior problem of the actual obstacle with trace \(g=-U_0|_{\partial D}\). The [wall-error bounds](winding-example.md) give
\[
   |\partial D|<7,\qquad \|g\|_\infty\le1600\epsilon,\qquad
   \|\partial_\nu w\|_{L^2(\partial D)}<500000\epsilon .
\]
For \(r=|x|\ge6/5,\ y\in\partial D\), the argument \(k|x-y|\ge k(6/5-1-2\epsilon)>1\). Arb verifies \(|H_0(1)|<1\) and \(|H_1(1)|<1\). Hence the outgoing fundamental solution \(\Phi=iH_0(k|x-y|)/4\) obeys \(|\Phi|\le1/4,\ |\partial_{\nu_y}\Phi|\le k/4\) in this region. The exterior Green representation and Cauchy–Schwarz now give
\[
 \sup_{|x|\ge6/5}|w(x)|
 \le \tfrac14\bigl(\sqrt7\,500000+k\,7\,1600\bigr)\epsilon
 <0.000035 .
\]
All three sets in the table are therefore free of zeros of \(U_D\), since \(|U_0|\ge 1-|U_0^s|\) in the far region. Their union \(A\) is path-connected and unbounded. Every point of \(A\) can be joined in \(A\) to any sufficiently distant circle. Rotation of the probe direction simply rotates the transverse segment.

**What worked.** Positive distance from the wall converts an integral estimate on its normal derivative to a uniform field bound. The constants apply to all allowed \(C^2\) graphs without a common curvature bound. **What failed.** The layer estimate deteriorates against the wall as the observation distance tends to zero. The first circle leaves that part of the exterior in a separate, thinner annulus.

## Experiment 3. From barriers to containment for an arbitrary rival

Treat obstacles as closed filled sets and write \(E_D=\mathbb R^2\setminus D\). Suppose \(K\) gives the same far field, and let \(G\) be the unbounded component of \(\mathbb R^2\setminus(D\cup K)\). Rellich's lemma and unique continuation identify the two total fields on \(G\). Every \(x\in A\) belongs to \(G\). To see this, take a path in \(A\) from beyond both obstacles to \(x\). At the first contact with \(K\) along it, the rival's continuous zero trace would force \(U_D=0\). The path is disjoint from \(D\), so up to any such contact it lies in \(G\). This contradicts the verified lower bounds.

If \(K\not\subset D\), the open set \(\operatorname{int}K\setminus D\) is nonempty because \(K\) is the closure of its interior and \(D\) is closed. Any one of its points is in a component \(\Omega\) of \(E_D\setminus\overline G\). This component avoids all complete circles in \(A\), the region \(r\ge R\), and the closed unit disk. Consequently it is contained in a single annulus \(a<r<b\), with \(a\ge1,\ b-a\le2/5\). The innermost annulus can be taken to be \(1<r<6/5\).

The total field \(U_D\) solves Helmholtz throughout \(\Omega\). At \(\partial\Omega\cap\partial D\) it vanishes by the true Dirichlet condition. Every other boundary point lies in \(\partial G\cap E_D\), hence on \(\partial K\). Indeed, a sufficiently small disk around a point of \(E_D\setminus K\) lies in the common exterior and is contained in \(G\) if it meets \(G\). Continuity from \(G\) thus gives the zero trace of \(U_D\) at all those points.

At least one of the real and imaginary parts \(u\) of \(U_D\) is nonzero on \(\Omega\) by unique continuation on the connected true exterior. It lies in \(H^1(\Omega)\) because \(U_D\) is locally \(H^1\) up to the \(C^2\) true wall. It lies in \(H^1_0(\Omega)\) even if the two walls have tangencies. Indeed \(u\) is continuous on \(\overline\Omega\) and vanishes on its boundary. The truncated functions \(\operatorname{sign}(u)(|u|-\delta)_+\) have compact support in \(\Omega\) and converge to \(u\) in \(H^1(\Omega)\) as \(\delta\downarrow0\). Testing the weak equation against \(u\) gives Rayleigh quotient \(k^2\).

For a Dirichlet function \(f\) in this annulus, set \(v=\sqrt r\,f\). Radial integration by parts and one-dimensional Dirichlet Poincaré give
\[
 \int_a^b|\partial_rf|^2r\,dr=
 \int_a^b\left(|\partial_rv|^2-\frac{|v|^2}{4r^2}\right)dr
 \ge\left(\frac{\pi^2}{(b-a)^2}-\frac1{4a^2}\right)\int_a^b |f|^2r\,dr .
\]
The identity is first obtained for smooth compactly supported functions, then extended by density after integration in \(\theta\). Extend \(u\) by zero into the annulus and add the nonnegative angular energy. Its Rayleigh quotient is at least \((5\pi/2)^2-1/4>61>k^2\), a contradiction. It follows that \(K\subset D\). The [fourteen-sign conormal argument](winding-example.md) excludes a proper contained rival, completing the proof.

**What worked.** The first-contact argument places each whole circle in the unbounded common exterior. Annular Dirichlet energy then excludes every protrusion, including ones that touch the true wall and ones belonging to disconnected rivals. **Scope.** The explicit constants apply at \(k=129/20\) and the stated normalized class, with translations, rotations and common scalings allowed. The angular bounds for an arbitrary true obstacle remain to be determined.
