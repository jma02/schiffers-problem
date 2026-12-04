# Both conormal signs on every semicircle at \(j_{1,2}\)

For the unit sound-soft disk, one prescribed incident plane wave of unit amplitude and any \(k\) with \(|k-j_{1,2}|\le10^{-6}\), let \(q\) be its physical exterior normal derivative. For **every** open boundary semicircle \(I\) and **every** unit complex number \(a\),
\[
               \sup_I\Re(aq)>0.38,\qquad \inf_I\Re(aq)<-0.38.
\]
There is no restriction on the orientation of the semicircle relative to the incident direction. The sign margin is expressed for the actual normal derivative with unit disk radius.

Measure \(\theta\) from the incident direction. The soft disk expansion and its Bessel Wronskian give
\[
 q(\theta)=(-2i/\pi) S(\theta),\qquad
 S(\theta)=\sum_{n\ge0}(2-\mathbf1_{n=0})
             \frac{i^n}{H_n^{(1)}(k)}\cos(n\theta).
\]
Write \([z,w]=\Re z\,\Im w-\Im z\,\Re w\). In the open first quarter choose angles \(\pi(7,9,11)/24\), and in the open second quarter choose \(\pi(15,17,22)/24\). For each triple write \(z_i=S(\theta_i)\) in the listed order, cyclically. The three verified determinants \([z_i,z_{i+1}]\) at \(k=j_{1,2}\) are as follows, rounded here.

| Angles in units of \(\pi/24\) | \([z_1,z_2]\) | \([z_2,z_3]\) | \([z_3,z_1]\) |
|---|---:|---:|---:|
| \(7,9,11\) | −2.29989 | −8.64443 | −5.54616 |
| \(15,17,22\) | −159.59340 | −164.76803 | −214.34341 |

The [interval verifier](endpoint_semicircle_check.py) proves the stronger inequalities
\[
        -[z_i,z_{i+1}]>(3/5)|z_{i+1}-z_i|
\]
on the full frequency band. The three strict negative determinants put the origin inside each clockwise triangle, and the displayed inequalities put its distance from every edge above \(3/5\). Thus the convex hull of the corresponding *physical* conormal values contains a centered disk of radius greater than \(6/(5\pi)>0.38\). Its projection onto any real target line gives both asserted strict signs among the three sampled points.

It remains to locate the samples on an arbitrary semicircle. The disk conormal is even and \(2\pi\)-periodic in \(\theta\), so one may fold angles by \(\theta\mapsto\arccos(\cos\theta)\). A semicircle starting at \(t\in[0,\pi]\) runs through \(\pi\) and its closed folded interval is \([\min(t,\pi-t),\pi]\), containing the second quarter. For a start \(t=\pi+v,\ 0\le v\le\pi\), the closed folded interval is \([0,\max(v,\pi-v)]\), containing the first quarter. In either case the three chosen sample angles are strictly inside the relevant folded interval, so each has an interior preimage on the original open semicircle. Changing the incidence rotates these sectors.

**Certification.** The ball-arithmetic calculation brackets \(j_{1,2}\) between \(7.015586669815\) and \(7.015586669816\). It checks a positive sign of \(J_1\) at the right endpoint, a negative sign at the left endpoint, and a negative sign at 4, while \(J_1\) is positive just to the right of zero. To identify the root number, \(v(x)=\sqrt{x}J_1(x)\) solves \(-v''+3v/(4x^2)=v\). Integrating against \(v\) and using interval Dirichlet Poincaré shows that every nodal interval, including the first starting at zero, has length strictly greater than \(\pi\). The singular endpoint is legitimate since \(v=O(x^{3/2})\) there. A third positive zero would exceed \(3\pi\), so the bracket contains the second.

The checker uses 160-bit Arb balls, sums the modes \(n<36\), and verifies \(Y_{36}<Y_{35}<0\), \(72/k-1>8\). The order recurrence gives \(|Y_{n+1}|\ge8|Y_n|\) for \(n\ge36\), hence the omitted absolute conormal-series tail is at most \(16/(7|Y_{36}|)<10^{-17}\). A complex interval containing this tail is added to every vertex before any determinant comparison. Thirty-two overlapping endpoint-inclusive interval evaluations cover the root bracket enlarged by \(10^{-6}\) on both sides. [Disk Wronskian calculation](winding-example.md)

## A stronger count for every real projection

For each unit scalar projection, there are at least six strict reversals of its sign on the open half-circle \(0<\theta<\pi\), and some projection has at least seven. This holds at every frequency in the same closed band. The additional check uses the sample angles \(j\pi/48\), \(1\le j\le47\), and all 48 closed target phase intervals \([\ell\pi/48,(\ell+1)\pi/48]\). Negating the scalar projection preserves its reversal count, so \([0,\pi]\) covers all possibilities. On each frequency box and phase box the program encloses \(\Re(e^{i\alpha}S(\theta_j))\). It retains a sample only if its whole enclosure is above \(0.02\) or below \(-0.02\). In angular order the retained signs change at least six times on every joint box. At least one phase box for each frequency box gives seven changes. Reflection duplicates all these changes on the other open half-circle. The conversion of physical conormals by \(-2i/\pi\) shifts the phase parameter and gives retained physical sample margins greater than \(0.0127\).

As a consequence the alternating-star count supplies at least seven scalar nodal domains **for every** real projection on a hypothetical adjacent Dirichlet chamber that shares the outer conormal, and at least eight for some projection. These are sign consequences for a two-wall chamber. The exterior disk itself is a scattering problem and is not asserted to have that many Dirichlet eigenfunction nodal domains. The strict sign margins allow transfer via fixed conormal-measure bumps after passage to a limiting projection. See [the endpoint compactness audit](endpoint-compactness-audit.md).

**What worked.** Six complex samples settle the two-sign semicircle condition with a physical positive margin. The second test certifies six reversals for every real phase without assuming monotonic winding. **Scope.** These are boundary sign conditions on the disk; their consequences for a limiting slit or a rival require the corresponding geometric or spectral argument.
