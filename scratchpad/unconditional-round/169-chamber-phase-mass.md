# A quarter of the chamber mass in each quadrature relative to the incident plane

Let a sound-soft obstacle have connected exterior and native total field \(U=p+w\) under the prescribed incident wave \(p(x)=e^{ikd\cdot x}\), in dimension \(n\ge2\). For \(0<\eta<1/2\) consider the open subset of its own exterior on which
\[
                      |\Im(\bar pU)|>\eta |U|.
\]
It is bounded since \(\bar pU\to1\) uniformly at infinity. Every bounded disagreement chamber carrying this native total consumes **strictly more** than
\[
             k^{-n}\left(\frac{2\pi n}{e}\right)^{n/2}
                     \frac{1/4-\eta^2}{1-\eta^2}                 \tag{1}
\]
of this set's volume. The threshold depends only on the angle, dimension and wavelength. In the plane, \(\eta=1/4\) gives \(4\pi/(5e k^2)\). All tests below also apply to each bounded connected component of the native nonzero set.

Thus a candidate whose entire exterior passes the upper bound (1) admits only rivals contained in that candidate. A matching pair of which neither contains the other must pay this cost in both native exteriors. For nested candidates the smaller one pays it. Disjoint chambers of one native field have additive costs. In particular one inclusion-minimal member of any full smooth list of size \(L\ge2\) pays it at least \(\lceil\log_2L\rceil\) times. The test is computable in the exterior of a specified candidate using only the relative phase of its single complex field. The complete far field determines the exterior total once a candidate is specified. [Disagreement and bounded chambers](../one-chamber-nested-reduction.md) · [One candidate carrying a whole comparison path](../one-candidate-carries-a-finite-list-path.md)

## A sharp mass inequality on the actual disagreement

For any bounded open \(C\), take a nonzero complex Dirichlet eigenfunction \(U\in H^1_0(C)\) at \(k^2\). Fix a unit vector \(d\) and \(\alpha\in\mathbb R\), and write \(A+iB=e^{i\alpha-ikd\cdot x}U\), \(M=\int_C|U|^2\). Then
\[
          \tfrac14 M < \int_C B^2 < \tfrac34 M,\qquad
          \left|\int_C e^{-2ikd\cdot x}U^2\right|<\tfrac12 M .   \tag{2}
\]
The second assertion is the first optimized in \(\alpha\). In particular even a real eigenfunction obeys (2). On a physical discrepancy one can use the full native complex function.

The current \(J=\Im(\bar U\nabla U)\) integrates to zero in each direction. Indeed test the weak Dirichlet equation with \((d\cdot x)U\) and take its imaginary part. Consequently \(\int_C|\nabla(A+iB)|^2=2k^2M\). The gauged weak equation is \(\Delta(A+iB)+2ik\partial_d(A+iB)=0\). Test its real and imaginary equations with \(A\) and \(B\), respectively, and integrate by parts to get
\[
         \|\nabla A\|_2^2=\|\nabla B\|_2^2
             =2k\int_C B\partial_d A=k^2M .                      \tag{3}
\]
Testing the real equation with \(B\) also gives \(\int_C\nabla A\cdot\nabla B=0\). These tests all use zero-trace functions and need no regularity of \(\partial C\). For the physical incident direction the gradients in (3) come entirely from \(\bar p w\).

The zero extension of \(A\) has a nonzero derivative in any fixed direction perpendicular to \(d\), since a nonzero compactly supported function cannot be invariant under translations in that direction. Thus \(\|\partial_d A\|_2<k\sqrt M\). Substituting in (3) yields \(\|B\|_2>\sqrt M/2\). Rotating the phase by \(\pi/2\) gives the other side of (2).

Let \(S\) denote the part of \(C\) where \(|B|>\eta |U|\). From (2),
\[
       \frac{1/4-\eta^2}{1-\eta^2}M<\int_S |U|^2.
\]
For every bounded open set, domination of its Dirichlet heat semigroup by the free Gaussian gives \(\|U\|_\infty\le e^{t k^2}(8\pi t)^{-n/4}\sqrt M\). Take \(t=n/(4k^2)\) and bound the right-hand integral by \(|S|\|U\|_\infty^2\) to prove (1). Any constant rotation with \(|\sin\alpha|<\eta\) gives a bounded exterior test with the same cost. Earlier opposite-sign and superunit-amplitude estimates test a different angular region. The shell operator for the gauged equation already identifies its positive and negative eigenspaces. Here the real derivative pairing in (3) bounds the spatial mass of each quadrature. [Heat estimate](../volume-above-a-scattered-amplitude-threshold.md) · [Opposite signs relative to the traveling wave](../opposed-phase-volume-at-unit-scattered-amplitude.md) · [Gauged shell operator](51-gauged-condenser.md)

There is a refinement for known transverse width. Suppose \(C\) fits in a slab of width \(h\) normal to a vector perpendicular to \(d\). Set \(t=\pi^2/(kh)^2\), necessarily less than one by one-dimensional Dirichlet Poincaré and nonzero energy in the other directions. Applying that Poincaré inequality to the zero extension of \(A\) gives \(\|\partial_d A\|_2^2\le k^2M-(\pi/h)^2\|A\|_2^2\). With \(x=\|B\|_2^2/M\), equation (3) now forces \(4x(1-t+tx)\ge1\). Consequently
\[
                x\ge\frac{1}{2(1-t+\sqrt{1-t+t^2})} .
\]
This replaces the quarter in the mass and volume bounds with a larger, non-strict bound, valid at the given width.

At \(\eta=1/2\) a volume ceiling suffices in place of a width. Let \(v_k\) be the volume of the ball with first Dirichlet eigenvalue \(k^2\), and set
\[
          \delta=(n-1)(2n)^{-n/(n-1)}(v_k/|C|)^{2/(n-1)}.
\]
Then the part of \(C\) where \(|B|>|U|/2\) has volume at least
\[
       k^{-n}\left(\frac{2\pi n}{e}\right)^{n/2}
                           \frac{\delta}{3(1-\delta)}.            \tag{4}
\]
To see this, first rotate so that \(\int B^2\) is minimal, giving \(\int A^2\ge M/2\). Write \(X=\|\partial_d A\|_2^2,\ Y=\|\nabla_{d^\perp} A\|_2^2\), with \(X+Y=k^2M\). Stretching the axial coordinate by \(s^{n-1}\) and the other coordinates by \(s^{-1}\) preserves volume. Applying Faber–Krahn in the stretched domain and minimizing \(s^{-2(n-1)}X+s^2Y\) gives
\[
      nX^{1/n}\big(Y/(n-1)\big)^{(n-1)/n}
                  \ge k^2(v_k/|C|)^{2/n}\|A\|_2^2.
\]
Using \(X\le k^2M\) gives \(Y\ge\delta k^2M\). Now (3) gives \(\|B\|_2^2/M\ge 1/[4(1-\delta)]\), valid in every rotation by minimality. Here \(v_k\le |C|\) and \(0<\delta<1\). Splitting the squared norm at \(|B|=|U|/2\) and applying the same heat bound yields (4). A ceiling for \(|C|\) lowers the right-hand side monotonically.

## What the quarter permits

The quarter in (2) cannot be increased using the local double-eigenfunction and connected nonzero-chamber hypotheses. At \(k=1\) take integers \(N\ge3\), \(b^2=3/(4N^2-1)\), \(a^2=1-b^2\), on \((0,2\pi/a)\times(0,\pi/b)\). The two Dirichlet modes \(f=\sin(ax)\sin(by)\) and \(g=\sin(ax/2)\sin(Nby)\) have eigenvalue one. Their common interior zeros are finite, so the nonzero chamber of \(U=f+i\epsilon g\) is connected for every \(\epsilon>0\). For fixed \(N\), let \(\epsilon\downarrow0\) and choose the rotation giving \(B=\Re(e^{-ix}U)\). With \(s=ax\), the limiting mass ratio is
\[
     \frac{\int_0^{2\pi}\cos^2(s/a)\sin^2 s\,ds}
          {\int_0^{2\pi}\sin^2 s\,ds}\longrightarrow\tfrac14
                   \qquad(N\to\infty).
\]
The width refinement is sharp to first order on the same example. Here \(t=b^2\) and \(a=\sqrt{1-t}\). Both the integral ratio and the lower bound expand as \(1/4+3t/16+O(t^2)\). For the ratio, differentiate its integrand at zero and integrate \(s(\sin^4s)'\) by parts. Since \(|C|\) is of order \(1/b\), the order \(|C|^{-2}\) in the planar improvement to the quarter mass bound is likewise sharp. The optimal volume constant in (1) is undetermined. These rectangular doublets also appear in the earlier [test of the opposed-phase volume](../opposed-phase-volume-at-unit-scattered-amplitude.md). They have no asserted realization as a physical matched pair. For unrestricted native data no upper bound below (1) has been proved for the relative-phase excursion volume. A second candidate at an arbitrary prescribed frequency therefore remains possible under this test.
