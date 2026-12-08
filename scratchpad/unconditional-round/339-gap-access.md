# How much pressure a matching pair of thin walls would require

Fix a compact connected embedded \(C^2\) hypersurface bounding a solid in \(\mathbb R^n\), \(n\ge2\), and a compact positive frequency band. Consider obstacles lying in the \(\delta\)-tube about this hypersurface, with connected exteriors and one-sided \(C^{1,\mathrm{Dini}}\) walls. Suppose each obstacle has an outward-facing wall graph on the same fixed patch with uniformly bounded \(C^{1,\alpha}\) norm, \(0<\alpha<1\). Above each graph its owner's fluid reaches the common exterior through the top of the chart. Use incident planes of amplitude one. Lengths are measured in fixed units of the reference surface.

Suppose there are matching pairs as \(\delta_j\to0\) whose indicated material components differ. After passage to a subsequence and a smaller fixed patch, their graphs are strictly ordered. Write \(f_j<g_j\), let \(h_j=\max(g_j-f_j)\) on the patch, and call the lower owner's total field \(U_j\). Then on this patch, for some fixed \(c>0\) and all large \(j\),

\[
 \min_{|a|=1}\|\Re(aU_j)\|_{L^2(\{f_j<z<g_j\})}
       \ \ge\ \exp\!\big(\exp(c/h_j)\big).
\]

The fields must agree just above the gap, where the pressure stays bounded. This makes the geometry needed to excite such a gap restrictive. For example, suppose both connected candidates have a clear normal opening across the tube over a surface disk of radius \(g\), possibly on different parts of the reference surface. For a matching sequence the lower owner's opening satisfies \(g\le C\delta_j h_j\le C'\delta_j^2\). Thus openings with \(g/\delta_j^2\to\infty\) on both candidates exclude such a sequence. The constants depend on the fixed geometry, units, frequency band and chart bounds. The argument for the opening follows the original wave from the outside into the interior. [Propagation along a physical passage](339-gap.md)

## A short step from the measured side of the wall

The preceding patch result proves the ordering, a uniform bound for the common exterior field on smaller fixed boxes, and divergence of the gap norm over any smaller disk, uniformly in the phase \(a\). For clarity, the last fact comes from a nonzero vertical derivative at the upper wall for each unit phase. At least one of two fixed sample sites works uniformly in phase. The same lower-owner field vanishes at both ends of that vertical interval. Its derivative vanishes somewhere between them, so the boundary gradient estimate on the lower wall forces its local norm to grow as the gap collapses. The part of that norm above both walls stays bounded. Shrink and rotate the patch about the tangent of the reference graph so both graph Lipschitz constants are at most \(1/100\). Uniform \(C^1\) convergence on smaller patches permits this choice. The tube confinement then gives \(h_j\le C\delta_j\). [Ordering, exterior bound and initial growth](338-shared-arc.md)

Suppress the index and set \(u=\Re(aU_j)\). Its lift \(w(y,z,s)=e^{ks}u(y,z)\) is harmonic in the lower epigraph, with zero trace on its graph. Extend the lift by zero below that graph within the box. For any base point \(y\) in a smaller disk center a ball at

\[
 Y=(y,f(y)+4h,0).
\]

The ball of radius \(h\) lies above both walls. Throughout the ball of radius \(12h\), the outward normal to the lower epigraph has positive dot product with \(X-Y\) at the graph. Indeed its numerator, at base point \(y'\), is

\[
 4h+ f(y)-f(y')+(y'-y)\cdot\nabla f(y')
 \ \ge\ 4h-24h/100>0.
\]

For \(d=n+1\) put \(H(r)=r^{1-d}\int_{\partial B_r(Y)}w^2\) and \(K(r)=r^{-d}\int_{B_r(Y)}w^2\), using the zero extension. The harmonic Dirichlet frequency formula makes \(\log H\) convex as a function of \(\log r\) on \((0,12h]\). In detail, \(d\log H/d\log r\) is twice the frequency \(r\int_{B_r\cap E}|\nabla w|^2/\int_{\partial B_r}w^2\), where \(E\) is the epigraph. The frequency derivative consists of a nonnegative Cauchy–Schwarz term and a wall integral proportional to \(((X-Y)\cdot\nu)|\partial_\nu w|^2\) with positive factor. The displayed normal inequality supplies its sign. The formula only uses the lower graph as a Dirichlet wall. The upper graph is in the domain of the lower field. [Tolsa, Lemmas 2.1–2.3](https://arxiv.org/pdf/2004.10721#page=4)

Since \(K(r)=\int_0^1 t^{d-1}H(tr)\,dt\), Hölder's inequality gives the same logarithmic convexity for \(K\). In particular

\[
 K(6h)\le K(h)^\theta K(12h)^{1-\theta},
 \qquad \theta=\log 2/\log 12.
\]

Let \(M(r)\) be the supremum of \(|u|\) in the gap over the concentric base disk of radius \(r\), clipped below by one. Let \(B\ge1\) bound the physical exterior pressure on the fixed box. Then \(K(h)\le C B^2\), and for \(|y|\le r\) we have \(K(12h)\le C\max(B,M(r+12h))^2\). This uses the uniform bound on the lift factor over the ball. For every point of the gap above \(y\), the ball of radius \(h\) around that point on the slice \(s=0\) lies in \(B_{6h}(Y)\). The square of the zero-extended real lift is subharmonic since the lift has zero trace on the lower graph. The mean-value inequality at this point bounds \(|u|^2\) by \(C K(6h)\). Consequently there is one fixed \(C_0\ge1\), uniform in \(r,j,a\), such that

\[
              M(r)\le C_0 M(r+12h)^{1-\theta}.
\]

## Iterating over a fixed width

Choose three base disks with radii \(r_1<r_2<r_3\) a fixed positive distance apart inside the ordered patch. Write \(J(r)=\log M(r)-\log(C_0)/\theta\). The previous inequality gives \(J(r+12h)\ge J(r)/(1-\theta)\). The initial divergence on the first disk gives \(J(r_1)\ge1\) for every unit phase for sufficiently large \(j\). Taking \(\lfloor(r_2-r_1)/(12h)\rfloor\) steps gives \(\log M(r_2)\ge\exp(c_1/h)\) with fixed \(c_1>0\).

To recover the physical gap norm, take a point where \(|u|\ge M(r_2)/2\) and use the subharmonic mean-value inequality on its lifted ball of radius \(h\). Integration in \(s\) contributes at most \(Ch\). Below the lower graph the extension is zero, and above the upper graph the field is bounded. It follows that \(M(r_2)^2\le C B^2+C h^{-n}\|u\|_{L^2(\mathrm{gap\ over\ }r_3)}^2\). Lowering \(c_1\) absorbs all fixed and polynomial factors, giving the claimed estimate. The argument controls every unit real phase of the original traveling plane with the same constants.

For smooth obstacles this yields an additional spectral restriction. The cutoff of the two physical phases gives two independent near-eigenfunctions of the lower owner's outgoing problem. By the bounded-band pole estimate the disk \(|z-k_j|\le C\exp[-\exp(c/h_j)]\) must contain at least two scattering resonances counted with algebraic multiplicity. The result allows a single resonance of multiplicity two. [Cutoff and resolvent argument](339-return.md)

Arbitrary candidates need not concentrate near a common screen. Even in a shrinking tube, connected exterior alone gives no quantitative clearance along a path to the interior. Consequently neither the pressure estimate nor the opening test changes the unrestricted bound on list length.
