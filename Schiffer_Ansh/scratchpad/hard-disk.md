# One-wave identification of a rigid disk for \(ka\le 1/4\)

**Proposition.** In dimension two let the true sound-hard obstacle be a disk of radius \(a\). For every incident direction and \(0<ka\le1/4\), its complex far field identifies it among all bounded \(C^2\) sound-hard obstacles with connected exterior, including disconnected obstacles of arbitrary initial size. The center can be unknown.

Translate the center to zero and remove the resulting constant incident phase. Use \(x=ka,\ y=k|p|\), polar angle \(\theta\) relative to the incident direction \(d\), and \(\epsilon_0=1,\ \epsilon_n=2\) for \(n\ge1\). Write \(H_n=J_n+iY_n\) for cylindrical Hankel functions. Primes denote argument derivatives.

## Experiment 1. A uniform bound in the entire physical exterior

We first collect bounds valid for \(0<t\le1/4\). Define \(B(t)=\pi tY'_0(t)/2\) and \(C(t)=\pi t^3Y'_2(t)/8\). We will use
\[
Y_0<0,\quad |Y_0|\le (2/\pi)\log(2/t),\quad
0.98\le B\le1.10,\quad 0.89\le C\le1.10.
\]
Indeed, with \(z=t^2/4\), \(L=\log(t/2)+\gamma\), and harmonic numbers \(h_p\), the series is \(\pi Y_0/2=LJ_0+S\), \(S=\sum_{p\ge1}(-1)^{p+1}h_p z^p/(p!)^2\). Alternating series bound \(0<S\le z\) and \(0<tS'\le2z\). The terms of the differentiated series decrease since their consecutive ratio is \(z h_{p+1}/[p(p+1)h_p]<1\). Also \(1-z\le J_0\le1\), \(J'_0=-J_1\), and \(0<J_1\le t/2\). As \(L<-1\), these imply the sign and size of \(Y_0\). Since \(t^2\log(2/t)<0.13\), \(B=J_0+tLJ'_0+tS'\) satisfies the bounds above. The recurrences give \(C=(1-t^2/4)B+(\pi t^2/4)Y_0\), yielding \(C\ge(1-1/64)0.98-0.065>0.89\) and \(C\le1.10\). [Bessel series](https://dlmf.nist.gov/10.8.E2) · [Recurrences](https://dlmf.nist.gov/10.6)

For \(n\ge1\), the alternating series for \(J_n\) and its derivative give \(0<J_n\le(t/2)^n/n!\) and \(0<J_n'\le n(t/2)^n/(tn!)\). The ratios of successive absolute derivative terms, starting at index \(m=0\), are
\[
\frac{t^2}{4(m+1)(n+m+1)}\frac{n+2m+2}{n+2m}<1.
\]
Put \(M_n=-Y_n\). Then \(M_1=Y'_0=2B/(\pi t)>0\). The ratio \(b_1=tM_0/M_1\) is at most \(0.13/0.98<0.14\). The recurrence \(M_{n+1}=(2n-b_n)M_n/t\) gives \(M_{n+1}>M_n>0\) and \(b_{n+1}=t^2/(2n-b_n)<0.14\) inductively. In particular
\[
Y'_n=(n-b_n)M_n/t>0,\quad
J_n/M_n\le(t/2)/M_1<0.051,\quad
|H_n|/|H'_n|\le1.01t/(n-0.14).
\]

The physical scattered field for \(y\ge x\) is
\[
w=-\sum_{n\ge0}\epsilon_n i^n\cos(n\theta)
             \frac{J'_n(x)}{H'_n(x)}H_n(y).
\]
Nicholson's integral expresses \(|H_n(y)|^2\) as a positive integral of \(K_0(2y\sinh v)\cosh(2nv)\). Since \(K_0\) is positive and decreasing on the positive axis, \(|H_n(y)|\le |H_n(x)|\). [Nicholson's formula](https://dlmf.nist.gov/10.9.E30) · [Integral for \(K_0\)](https://dlmf.nist.gov/10.32.E9)

For \(n\ge1\), summing the preceding bounds gives at most \(2(1.01/0.86)(e^{x/2}-1)<0.314\). The \(n=0\) term is at most
\[
\frac{x}{2}\frac{\pi x}{2(0.98)}
\left(1+\frac{2}{\pi}\log(2/x)\right)<0.117.
\]
Thus \(|w|<0.44\) on the entire closed exterior.

**What worked.** A monotone radial amplitude and a factorial bound aggregate every angular mode, including the logarithmic monopole. **Where it stops.** Increasing \(ka\) can make this sum of absolute values exceed one. It is a sufficient test for nonvanishing.

## Experiment 2. Eliminate rival protrusions with the phase flux

Write \(U=e^{ikp\cdot d}+w\) for the total field of the disk in its exterior \(E\). The bound above gives the single-valued smooth phase \(\phi=kp\cdot d+\arg(1+e^{-ikp\cdot d}w)\), using the principal argument. The current \(J=\Im(\bar U\nabla U)=|U|^2\nabla\phi\) has zero divergence. Thus \(Z=\phi J\) has divergence \(|U|^2|\nabla\phi|^2\ge0\).

Let \(D'\) be any equal-data candidate and \(G\) the unbounded common exterior. Rellich and unique continuation give equality of total fields in \(G\). Choose a centered ball strictly enclosing both obstacles. Integration of \(\operatorname{div} Z\) over its intersections with \(E\) and \(G\) gives the same outer flux. Each inner Neumann wall has zero normal current. To justify this for possibly irregular \(G\), test with a radial outer cutoff multiplied by a cutoff of the distance to the union of the two closed obstacles. The inner cutoff rises from zero to one between distances \(\varepsilon\) and \(2\varepsilon\). Its derivative in \(G\) follows the tubular normal of an individual closest obstacle almost everywhere, and its transition layer has area \(O(\varepsilon)\). In that layer the current is the current of the closest obstacle's physical field. Its normal component is \(o(1)\) uniformly by continuity of the individual gradients up to the smooth boundaries and the zero Neumann traces. The known disk phase stays bounded on the fixed enclosing ball. Thus the inner cutoff error tends to zero. The radial outer cutoff gives precisely the same boundary integral for \(E\) and \(G\).

It follows that \(|U|^2|\nabla\phi|^2\) integrates to zero on the bounded difference \(E\setminus G\). An open piece of \(D'\) protruding into \(E\) would therefore have constant phase. This would make a nontrivial real component \(\Re(\alpha U)\) zero on an open set for some nonzero constant \(\alpha\), impossible by continuation in \(E\) and the oscillating plane wave along its incidence ray at infinity. Hence \(D'\) is contained in the true disk by regular openness.

**What worked.** The phase flux uses boundary gradients only on the smooth individual obstacles. The radius of the artificial enclosing ball places no restriction on the proof. **Where it stops.** The phase estimate used the physical exterior of the true disk. A smaller rival requires information from continuation inside the disk.

## Experiment 3. Exclude the whole punctured transverse radius as a rival wall

The total disk field continues to every \(y>0\) with the expansion
\[
U=\sum_{n\ge0}\epsilon_n i^n\cos(n\theta)
       \frac{A_n(y)}{1-iq_n},\qquad
A_n(y)=J_n(y)-q_nY_n(y),\quad q_n=Q_n(x),\quad Q_n=J'_n/Y'_n.
\]
This rearranges the regular and outgoing parts above. The fixed-argument large-order bounds \(J_n(t)\sim(t/2)^n/n!\) and \(Y_n(t)\sim-(n-1)!(2/t)^n/\pi\), locally uniformly on compact positive radial intervals, give convergence with derivatives. Indeed \(q_n=O(\mathrm{const}^n/[n!(n-1)!])\) and any fixed number of derivatives costs polynomial factors. The continuation equals the rival's physical field on its entire exterior away from the center, since deleting one point from a connected planar open set preserves path connectedness. [Large-order asymptotics](https://dlmf.nist.gov/10.19)

For \(0<y<x\le1/4\), the Wronskian and Bessel's ODE give
\[
Q_n'(t)=\frac{2(n^2-t^2)}{\pi t^3Y_n'(t)^2},\qquad
A_n'(y)=Y_n'(y)[Q_n(y)-Q_n(x)].
\]
Thus \(A'_0>0\), \(q_0<0\), and \(A_n'<0,\ q_n>0,\ A_n>0\) for \(n\ge1\). Substitution of the bounds on \(B,C\) in the integral for \(Q_n(x)-Q_n(y)\) gives
\[
A'_0(y)\le\frac{1.10}{2(0.98)^2}\frac{x^2-y^2}{y},\qquad
|A_2'(y)|\ge\frac{0.89(4-1/16)}{16(1.10)^2}
                       \frac{x^4-y^4}{y^3}.
\]
Since \(q_2\le(t/4)(\pi t^3)/(8\cdot0.89)<0.01\) at \(t=x\), division gives
\[
\frac{2|A'_2(y)|/(1+q_2^2)}{A'_0(y)/(1+q_0^2)}
 \ \ge\ \frac{0.89(4-1/16)(0.98)^2}{4(1.10)^3(1+0.01^2)}
           \frac{x^2+y^2}{y^2} > 1.25 .
\]
This estimate remains strict all the way to the outer wall in the limiting sense. [Bessel Wronskian](https://dlmf.nist.gov/10.5.E2)

On the ray \(\theta=\pi/2\) write \(\rho\) for the transverse radial coordinate and \(z=p\cdot d\). In \(\partial_\rho U\) only even \(n\) contribute, with positive angular weights. Its real part is negative by quadrupole dominance and the signs for all other even \(n\ge2\). Its imaginary part is negative because \(q_n A_n'<0\) also for \(n=0\). In \(\partial_z U\) the nonzero angular weights are \(i\epsilon_n n/|p|\) for odd \(n\), because \(i^n\sin(n\pi/2)=i\) there. All their real parts are negative and all their imaginary parts positive after multiplication by \(A_n/(1-iq_n)\). Consequently \(\det(\nabla\Re U,\nabla\Im U)\ne0\) at every \(0<\rho<a\) on that ray. A Neumann wall through any such point would have to have a normal perpendicular to two independent planar gradients.

The connected ray segment lies wholly in \(D'\) or wholly in its exterior. The latter case contradicts boundedness of the rival field at or near the center. Along the ray the real part of every even term of degree at least 2 is positive, the quadrupole itself diverges like a positive constant times \(y^{-2}\), and the monopole is \(O(1+|\log y|)\). Hence the ray lies in \(D'\) and its endpoint is on \(\partial D'\) by the containment from Experiment 2.

At contact the two compact \(C^2\) walls have the same tangent and interior side because \(D'\) is nested. They cannot split there. To verify this directly for the continued disk field, choose a real phase component vanishing at the contact point and use coordinates \((s,t)\) tangent and normal to the circle. Its leading nonzero analytic Taylor polynomial is \(c\Re(s+it)^m,\ m\ge1,\ c\ne0\), by the Helmholtz equation and the circle Neumann condition. Such a finite order exists by the incident-wave independence used in Experiment 2. In any thin gap between the tangent wall graphs on \(s>0\), one has \(t=o(s)\). After selecting the sign, both the component and its \(s\) derivative are positive throughout the gap sufficiently close to the contact. Integrate its Helmholtz equation from a shrinking left gap endpoint to a vertical face \(s=b\) inside the gap. Zero Neumann flux on both walls makes the positive derivative flux on the right equal to minus \(k^2\) times the positive volume integral, an impossibility. The left face has length tending to zero. Reverse the tangent coordinate for the other side. The trace on the rival wall is legitimate because \(U\) continues regularly across it away from the center. This gives local agreement. The set of coincident circle germs is both open and closed on the true circle, using compactness and continuity of the boundary tangent at a limit point. Thus the entire circle is a rival boundary. A missed exterior point inside the disk would lie in a bounded component of the rival exterior. Connectedness and regular openness give \(D'=D\), also for initially disconnected rivals.

**What worked.** Integration of the derivative ratio preserves the cancellation at \(y=x\), while the even Fourier signs control the singular end \(y=0\). A single transverse contact then propagates to the whole circle. **Where it stops.** General shapes lack these separated modes. For a larger disk, low-degree derivatives can change sign, and a sign-free argument would have to replace the determinant estimate.

## Experiment 4. Check the margins and the first failing condition

The [deterministic test](hard_disk_test.py) uses the system Bessel functions. It evaluates the exterior-field majorant up through Fourier degree 24 and the minimum signed quadrupole-to-monopole radial ratio on the 99 radii \(y=jx/100,\ 1\le j\le99\).

| \(ka\) | Exterior majorant through degree 24 | Smallest sampled ratio |
|---:|---:|---:|
| 0.02 | 0.020993 | 2.021934 |
| 0.10 | 0.118742 | 2.044822 |
| 0.25 | 0.345621 | 2.117508 |
| 0.50 | 0.771662 | 2.258302 |
| 0.75 | 1.115298 | 2.388842 |
| 2.00 | 1.680013 | 0.106536 |

**What worked.** The degree-24 determinant is negative at every sampled radius in the table. The exact analytic bounds cover all degrees and radii in the proved range. **What failed.** By \(ka=0.75\) the sum of absolute scattered modal contributions exceeds one, and by \(ka=2\) quadrupole dominance fails at a sampled point. The first failure concerns a sufficient bound on the scattered field, so it does not demonstrate an actual zero of the total field. Truncation becomes inaccurate near the singular center and is only a check on the proof.
