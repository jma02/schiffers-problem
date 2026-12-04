# Packing nine rim-attached sign domains with unequal inradii

Let \(W\) be a planar Jordan domain in \(B_{1.001}\), let \(K\Subset W\) be a sound-soft buried matching rival, and let \(k\in[7.274,7.275]\). If one real quadrature has sixteen cyclically alternating strict conormal samples on \(\partial W\), then
\[
           \frac{|W|}{\pi}>\frac{9j_{0,1}^2}{k^2}+3.49\,10^{-6}.
\]
The gain over the nine-cell Faber–Krahn bound uses the inradius stability estimate of Hansen and Nadirashvili. The unequal-radius packing estimate below uses only a finite integer-arithmetic calculation.

## Outer attachment survives filling holes

For \(2m\) alternating samples, follow short inner normal segments into sign domains of the real shell eigenfunction. Such segments exist because the rival is strictly buried and the sampled conormal is nonzero. Form the partition of the \(2m\) marks by the sign domain reached. Different blocks cannot interlace. Connecting two marks in each of two supposed interlacing blocks would produce two arcs with alternating boundary endpoints, disjoint through their sign-domain interiors, contradicting Jordan separation in \(W\). One can choose these arcs to be simple and meet the outer boundary only at their endpoints.

Place the marks on an abstract circle with the same cyclic order. In each block draw consecutive straight chords forming a spanning tree. The noninterlacing property makes all trees disjoint. For \(b\) blocks the \(2m-b\) chords divide the disk into \(2m-b+1\) faces. Each face has a rim edge, since the chords contain no cycle. Traversing a face boundary, every rim edge changes mark sign and every interior chord preserves it; hence there are at least two rim edges on each face. There are \(2m\) rim edges altogether, so \(b\ge m+1\). Every counted sign domain has a path to its marked rim point.

Choose any nine such distinct cells \(C_i\). Each has \(\lambda_1(C_i)\le k^2\), by the nonzero fixed-sign eigensolution with zero Dirichlet trace; truncation in value justifies the Rayleigh test without boundary regularity. For any \(\varepsilon>0\) choose a smooth connected subdomain \(A_i\Subset C_i\) with \(\lambda_1(A_i)\le k^2+\varepsilon\), by smooth compact exhaustion. Fill all holes of \(A_i\) to get the smooth Jordan domain \(J_i\). Its outer curve and filling lie in \(W\), since a Jordan domain contains the interiors of curves compactly inside it. For \(i\ne j\), each point of \(A_j\) can follow \(C_j\) to a rim mark and then escape to infinity avoiding \(\overline A_i\). The compact outer curves are disjoint, and neither can enclose the other's original domain. Their Jordan fillings are therefore disjoint. This argument is needed: filling arbitrary internal nodal domains could create nested or overlapping competitors for area.

Let \(\rho_i\) and \(r_i=\sqrt{|J_i|/\pi}\) be inradius and equal-area radius. The simply connected stability inequality gives
\[
   (k^2+\varepsilon)|J_i|
     \ge \lambda_1(J_i)|J_i|
     \ge \pi j_{0,1}^2
          \left[1+\frac{(1-\rho_i/r_i)^3}{250}\right] .
\]
This exponent and coefficient are stated in [Bourgain, equation (10)](https://arxiv.org/pdf/1308.4422#page=3). For \(\varepsilon\) small, \(r_i\ge j_{0,1}/\sqrt{k^2+\varepsilon}>a=.33055\), using \(j_{0,1}>2.4048\). Thus the stability deficit dominates \(d_i^3\), where \(d_i=1-\min(\rho_i,a)/a\).

## The angular cost of two unequal radii

The nine disjoint fillings contain nine disjoint open disks of radii \(a(1-d_i)\) in \(B_{1.001}\). If any \(d_i\ge.2\), their deficits satisfy \(\sum d_i^3\ge.008\). Otherwise all radii exceed \(s=.8a\). At most one center can be in \(B_s\), so choose eight centers at distances at least \(s\) from the origin. If chosen centers have deficits \(d,e\), their smaller central angle is strictly greater than
\[
                            1.029-1.21(d+e).
\]
The [integer checker](rim_packing_deficits_check.py) verifies it on the **whole** square \([0,.2]^2\). For clarity, a grid interval of width \(1/2500\) gives a lower bound \(u\) on radius \(a(1-d)\) from its right endpoint and similarly \(v\). The two center distances then belong to \([s,1.001-u]\) and \([s,1.001-v]\). Let \(t\) be the upper bound on the displayed angle from the two grid left endpoints. For an angle at most \(t\), squared distance is at most \(x^2+y^2-2xy\cos t\). This is convex separately in \(x,y\) so its maximum is at one of four corners. The script proves all four bounds strictly below \((u+v)^2\), by replacing \(\cos t\) with the lower polynomial \(1-t^2/2+t^4/24-t^6/720\). All 125,250 unordered grid pairs passed.

Order the eight centers cyclically. Each successive oriented angle, including the wrap, is at least the smaller angle just bounded. Summing yields
\(\sum_{i=1}^8 d_i>(8\cdot1.029-2\pi)/(2\cdot1.21)>.8\). Jensen gives \(\sum_{i=1}^8 d_i^3>.8^3/8^2=.008\). In either case the nine disjoint filled areas sum to at most \(|W|\). Letting \(\varepsilon\downarrow0\) proves a gain of at least \((j_{0,1}/k)^2(.008)/250>a^2(.008)/250=0.00000349642568\).

**What worked.** The rim partition keeps nine disjoint, simply connected test domains after filling holes, and every neighboring pair of packed disks contributes to one common angular budget. The two simpler equal-radius cutoffs .280 and .303 alone give a gain exceeding \(1.81\,10^{-6}\). **Where it stops.** This is a necessary area excess for a buried match, under the enclosing disk and sixteen-sign hypotheses. It does not identify a full-area analytic near-disk obstacle solely from the packing argument.
