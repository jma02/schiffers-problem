# Necessary boundary orders for one singularity of the measured current direction

Consider a genuine planar sound-soft total \(U=e^{ikd\cdot x}+w\) for a nonempty \(C^2\) solid at \(k>0\). Suppose the unoriented direction of \(J=\Im(\bar U\nabla U)\), initially read in the far field, extends as a single-valued regular real analytic line field on \(\mathbb R^2\setminus\{p\}\). The singularity at \(p\) has no prescribed growth. [152](152-levels.md) shows that the candidate is connected and \(p\) is on its Jordan wall. The following conclusions concern existence of the datum.

* The full pressure continues single-valuedly on the punctured plane. Its only possible singularity is nonremovable, and **every nonzero real quadrature must have non-polynomial growth there**. The wall is analytic except at \(p\), where it must be nonanalytic.
* On the punctured wall the complex conormal is nonzero and its phase has a derivative of one strict sign in oriented arclength. At \(p\) the conormal vanishes. After choosing a real basis with distinct boundary vanishing orders \(m<n\), the only pairs allowed by the tests below are
  \[
                           (2,5),\qquad(3,6),\qquad(6,9).
  \]

In particular a simple-point director cannot occur for *any* analytic obstacle, or for a \(C^2\) solid having no complex conormal zero, more than one such zero, or a different pair of orders at its sole zero. Actual existence within the three remaining cases is unresolved here.

## Lifting a regular direction through a full rectangle

This step works for any number of excluded points. In a small curvilinear rectangle of the continued analytic line field take orthogonal analytic coordinates \(s,t\) with \(\nabla s\) along the line and \(\nabla t\) perpendicular to it. First integrals of the two nonvanishing transverse local vector fields supply these coordinates. On an open seed with nonzero current, \(\theta=\arg U=\Theta(s)\), \(h=H(t)\), where \(\nabla h=RJ\) and \(R\) is positive quarter-turn. Their gradient magnitudes give
\[
     (\Re U,\Im U)=G(s,t) B(t) (P_1(s),P_2(s)),\qquad
         G=\sqrt{|\nabla t|/|\nabla s|}.
\]
Here \(B=\sqrt{|H'|}\) and \(P_1+iP_2=e^{i\Theta}/\sqrt{|\Theta'|}\). On this seed \(B\ne0\), and \(P_1,P_2\) have nonzero Wronskian.

Fix \((s_0,t_0)\) in the seed, choosing \(P_1(s_0)\ne0\) after a real rotation. On \(t=t_0\), the Helmholtz equation for \(G B P_i\) gives the *same* homogeneous linear second order ODE in \(s\) for \(P_1,P_2\). Its coefficients depend on the known geometry and \(B'(t_0)/B(t_0),B''(t_0)/B(t_0)\). Its leading coefficient after division by \(GB(t_0)\) is \(|\nabla s|^2>0\). Likewise on \(s=s_0\) one gets a linear analytic ODE in \(t\) for \(B\), with parameters \(P'_1(s_0)/P_1(s_0),P''_1(s_0)/P_1(s_0)\) and nonzero leading coefficient \(|\nabla t|^2\). Both ordinary equations extend their solutions across the respective full coordinate intervals. Their product solves the two-dimensional Helmholtz equation on the rectangle by analytic identity from the seed. In particular zeros of \(B\) present no obstruction, and its zeros are simple. The Wronskian of the two \(P_i\) stays nonzero. Every continuation along regular direction rectangles can be propagated this way by starting in an open overlap; the seed current cannot vanish on the whole overlap.

With one puncture every loop is homotopic to a power of a large far circle. The far germ is already single-valued around that circle. The monodromy theorem thus supplies the full single-valued pressure on the punctured plane. In each rectangle its projective phase \(U/\bar U=(P_1+iP_2)/(P_1-iP_2)\) extends across its zeros, and has nonzero derivative in \(s\). These determinations glue. The far loop has zero phase winding because the field differs from a nowhere-zero incident plane by a uniformly small correction. Hence there is a global real lift \(\vartheta\) of the pressure phase modulo \(\pi\) on the punctured plane. The same conclusion holds after any invertible real change of quadrature basis.

If one real quadrature had at most polynomial growth at \(p\), its isolated Helmholtz singularity consists of a finite polar part and a possible logarithm, by the ordinary Fourier–Bessel expansion on a punctured disk (equivalently the point-supported distributional source). The highest nonzero polar term is a negative radial power times a nonzero circular harmonic. It cannot be bounded on an open physical sector. The logarithm cannot be bounded there either. Thus the phase extends through \(p\) and vanishes on the \(C^2\) wall. Its planar nodal star makes that wall analytic at \(p\); analytic Dirichlet regularity then extends the whole pressure. A native analytic wall at \(p\) would give the same extension directly. The puncture would be removable and \(w\) entire and outgoing, inconsistent with the Dirichlet wall. [Planar nodal stars and analytic boundary continuation](128-wall-clearance.md)

## The two sign domains and the gap of three

Away from \(p\) the wall is a regular leaf of the director by the transport proof in [152](152-levels.md). In a rectangle through the wall it is \(t=t_*\), and the factorization gives \(B(t_*)=0\), \(B'(t_*)\ne0\). Up to a nowhere-zero real factor the conormal there is \(P_1(s)+iP_2(s)\). Its phase derivative never vanishes by the Wronskian. Thus the projective conormal on the connected punctured wall has a strictly monotone real lift given by the restriction of \(\vartheta\).

Use the native physical coordinates in its exterior. Choose the two real quadratures \(f,g\) with different orders \(m<n\) at \(p\), rotating or recombining them first and choosing their leading coefficients positive. Their tangent-half-plane leading fields in a conformal wall chart are positive multiples of \(r^m\sin(m\alpha)\) and \(r^n\sin(n\alpha)\). Orient the chart so the fluid is above the real coordinate \(x\). With \(\ell=n-m\), their true conormal ratio on the punctured wall satisfies \(q_g/q_f=Cx^\ell(1+o(1))\), \(C>0\), as follows from the one-sided gradient expansions. The conformal metric factor cancels. Strict monotonicity of the projective conormal in the direction of increasing \(x\) forces \(\ell\) odd: an even power has opposite monotonic orientations on the two sides, as seen by comparing \(x\) with \(2x\). For odd \(\ell\) the monotonic orientation is increasing.

Use the stream for this new pair and call its wall value \(c\); changing the basis only scales the original stream and adds a constant. Both \(\{h>c\}\) and \(\{h<c\}\) are connected in the physical exterior. A bounded sign component would have a strict interior stream extremum by the local Helmholtz extremum theorem, impossible on a regular director. At infinity \(\nabla h\) tends to a nonzero multiple of \(Rd\). In orthonormal coordinates with \(y\) in that limiting direction, \(h=ay+o(r)\) uniformly, \(a>0\), and \(\partial_yh>a/2\) outside a sufficiently large disk. On each half-strip \(x>R\) or \(x<-R\) the superlevel is an epigraph joining the corresponding high-\(y\) part. The two sides connect across large positive \(y\), and similarly for the sublevel at large negative \(y\). All unbounded sign components therefore join. [Strict interior extrema of the physical stream](../two-disk-exterior-vortex-obstruction.md)

The angular factor of the first stream increment is proportional to \(m\cos(m\alpha)\sin(n\alpha)-n\sin(m\alpha)\cos(n\alpha)\). It supplies \(\ell\) successive inward rays with alternating strict signs, by evaluating at \(\alpha=j\pi/n\) in the successive sign intervals of \(\sin(\ell\alpha)\). Four alternating accesses to \(p\) would contradict the two sign sets being connected. Indeed connect the same-sign accesses in disjoint sign paths, trim their four spokes at a common sufficiently small semicircle below these compact connecting paths, and compactify the Jordan exterior by adjoining infinity. Removing the small half-disk attached to its boundary leaves a disk in which two disjoint paths cannot connect four alternating boundary endpoints. This permits at most three accesses and proves \(\ell\le3\). [Source of the one-sided expansions and alternating rays](../wall-phase-turning-and-isolated-shell-vortices.md)

## The half-circle phase count

On a small wall segment on either side of \(p\), the projective phase tends to the real axis since \(q_g/q_f\to0\). The actual real lift has finite limits there because it stays in a single small projective chart. Write \(A\) for the limit on \(x>0\) and \(B\) on \(x<0\). Traversing the long punctured wall from the positive side to the negative side moves in the increasing \(x\)-orientation near both endpoints. Strict increase gives \(B-A=N\pi\) with an integer \(N\ge1\).

On the fluid semicircle traversed with \(\alpha\) increasing from \(0\) to \(\pi\), the same global lift has endpoint increment tending to \(N\pi\). Hence its signed number of crossings of the imaginary projective axis is \(N\) for all sufficiently small radii. The scalar \(f\) has exactly \(m-1\) interior zeros there, one close to each \(j\pi/m\), all transverse. This follows from the \(C^1\) scaled boundary expansion on the closed half-circle, including the simple scalar zeros at the wall endpoints. At an interior root with \(\sin(\ell j\pi/m)\ne0\), \(g\ne0\), and the crossing sign of the projective phase is
\[
          \operatorname{sign}(-f_\alpha/g)
                     =-\operatorname{sign}\sin(\ell j\pi/m).
\]
At any remaining scalar root the contribution is at most \(+1\). Even if \(U=0\) there, the rectangle factorization shows that a simple scalar zero cannot simultaneously be a zero of \(B(t)\) and of \(P_1(s)\); a zero due solely to the amplitude gives no projective crossing. Consequently
\[
       1\le N\le
        -\!\!\sum_{\substack{1\le j<m\\\sin(\ell j\pi/m)\ne0}}
                \operatorname{sign}\sin(\ell j\pi/m)
        +\#\{1\le j<m:\sin(\ell j\pi/m)=0\}.
\]
For \(\ell=1\) the right side is \(-(m-1)\), ruling it out. For \(\ell=3\) and \(m=3a+1\) it is \(-a\); for \(m=3a+2\) it is \(1-a\); and for \(m=3a\) it is \(3-a\). These are direct counts on the three consecutive sign intervals. Thus \(m=2,3,6\) are all that remain, giving the announced pairs. In particular \(q(p)=0\).

This excludes the one-point hypothesis for wide classes of genuine plane-wave data. The local leading harmonics of orders \(2,5\) satisfy the surviving sign and winding counts. They supply no compact scattering example, and these counts do not establish that the remaining essential singularity can occur.
