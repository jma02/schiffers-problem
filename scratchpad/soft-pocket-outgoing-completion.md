# One real pocket mode can determine the missing outgoing quadrature

Only sound-soft obstacles and one traveling incident plane are considered.
Write \(E_D=\mathbb R^2\setminus\bar D\), with \(D\) bounded, \(C^2\),
and \(E_D\) connected. A detached pocket \(W\) is a bounded connected
smooth region compactly in \(E_D\) with the *complex* physical total
\(U=e^{ikd\cdot x}+U^s\) zero on its wall. If the exterior stays
connected, adding \(W\) would preserve the measured column.

The earlier [exact-doublet construction](../Schiffer_Ansh/scratchpad/soft-entire-chamber-doublet.md)
can exclude a pocket when one eigenmode is an entire decaying wave.
The following test instead allows exactly the **nondecaying standing
plane** that a physical real phase must have. It does not ask for the
analytic continuation of the second eigenfunction. Related work on
[a standing phase of the actual obstacle](../Schiffer_Ansh/scratchpad/soft-room-standing-phase-audit.md)
uses uniqueness of its outgoing completion; here the test is on a
*proposed discrepancy*, not on the physical generator. Ansh's
[finite-multipole obstruction, including its planar meridian proof](../Schiffer_Ansh/scratchpad/single-plane-finite-multipole-obstruction.md)
already treats single-center finite angular degree. No such assumption
is made in the optical test.

## 1. A necessary gain equality and a one-point rejection

Let \(k^2\) have real Dirichlet multiplicity **exactly two** on \(W\).
Suppose a nonzero real member \(v\) of its eigenspace is known on \(W\)
in the form
\[
 v(x)=\Re(c e^{ik e\cdot x})+H_g(x),\qquad
 H_g(x)=\int_{S^1}g(\omega)e^{ik\omega\cdot x}\,d\mu(\omega),
 \quad d\mu=d\theta/(2\pi).
 \tag{1}
\]
Here \(|e|=1,\ c\ne0,\ g\) is smooth, and
\(g(-\omega)=\overline{g(\omega)}\), so \(H_g\) is real. This is a
condition on one specific eigenfunction, not an implication of wall
analyticity. Define
\[
                  {\cal B}(c,e,g)=\|g\|_{L^2(d\mu)}^2+
                                      \Re(\bar c\,g(e)).
 \tag{2}
\]
If \(W\) is physical, \(d=e\) or \(-e\) and **\({\cal B}=0\)**.

Indeed \(\Re U,\Im U\) are independent on \(W\): a vanishing real
linear combination continues throughout \(E_D\) and the nondecaying
standing incident part cannot vanish there up to \(o(1)\) at infinity.
So \(v=\Re(b U)\) on \(W\) for some \(b\ne0\), and (1), an entire
function, agrees with this phase throughout \(E_D\). Matching the
nondecaying terms forces \((d,b)=(e,c)\) or \((-e,\bar c)\). For example
the mean square on large balls of any finite exponential sum tends to
the sum of squared coefficients after equal frequencies are combined;
the smooth Herglotz wave and scattered part tend to zero. Consider
the first orientation for now. The exterior equality is
\(\Re(cU^s)=H_g\).

Normalize incoming densities by plane-wave superposition (free
scattering matrix \(I\)). For smooth \(h\), the outgoing term of
\(H_h\) is \(e^{i(kr-\pi/4)}h(\hat x)/\sqrt{2\pi kr}\) and the
incoming term is \(e^{-i(kr-\pi/4)}h(-\hat x)/\sqrt{2\pi kr}\);
this is stationary phase. The outgoing coefficient of the *purely
outgoing* \(cU^s\) in this convention must therefore be **\(2g\)**.
Taking the real part halves its outgoing term and supplies the
conjugate incoming term. These two terms are distinguishable at each
angle by varying the radius. The lossless scattering matrix \(S=I+T\)
is unitary for \(d\mu\), and \(T\) has a smooth angular kernel. Thus
\(T(c\delta_e)=2g\), with delta of unit mass. For smooth \(h_j\)
approximating \(c\delta_e\) by a bounded-mass approximate identity,
unitarity gives \(2\Re\langle h_j,Th_j\rangle+\|Th_j\|^2=0\). Take
the limit, using smooth convergence \(Th_j\to2g\); this yields (2)
equal to zero. No \(L^2\) norm has been assigned to a point mass.
Conjugate symmetry of \(g\) gives the same test at \((-e,\bar c)\).
This uses conservation in the proof, not extra measured incidences.

There is a stricter test when \(g=\sum_\ell w_\ell e^{-ik\omega\cdot y_\ell}\)
for real weights and finitely many distinct real centers. Then
\[
 H_g(x)=\sum_\ell w_\ell J_0(k|x-y_\ell|),\qquad
 Q(x)=\sum_\ell w_\ell H^{(1)}_0(k|x-y_\ell|).
 \tag{3}
\]
The candidate scattered wave \(bU^s\) must be **exactly \(Q\)**:
they have the same outgoing pattern, so apply Rellich and continuation
on the connected physical exterior minus the finitely many points.
Equivalently an outgoing solution with zero real part has zero far
field. Each genuine logarithmic pole must lie inside the physical
solid, not on its smooth wall where the total field is bounded. In
particular at any regular mark \(p\in\partial W\), the complex test is
\[
      c e^{ik e\cdot p}+Q(p)=0
      \quad\hbox{or}\quad
      \bar c e^{-ik e\cdot p}+Q(p)=0                               \tag{4}
\]
for the respective possible orientations. The real part already
vanishes by (1); the imaginary part is new. A mark at which **both**
tests fail rules out all physical soft obstacles and incidences for
this pocket. Finite separated centers in (3) are not a finite angular
spectrum about one center. More generally (4) applies to any known
outgoing completion when it can actually be continued from infinity
to the mark in common fluid. Finite point removal guarantees that
access without requiring a clear straight ray.

These arguments also apply to a bounded discrepancy with zero
Dirichlet trace and exactly two modes if the same interior identities
hold and the wall limit at the marked point is zero from within that
component. They do not make a touching discrepancy a smooth detached
pocket, or produce such a mode in an arbitrary discrepancy.

## 2. Exact doublets which pass the optical test but fail at one point

At every prescribed \(k>0\) there are strictly convex, analytic,
noncircular planar pockets *proposed as geometries*, arbitrarily close
after scaling to a disk with its first dipole resonance, such that:

- \(k^2\) has multiplicity exactly two, with a real mode (1) having
  \(c\ne0\), genuine smooth nonzero \(g\), and \({\cal B}=0\) exactly.
- The predicted outgoing completion (3) has no singularity anywhere
  near the pocket and the corresponding full wave has precisely one
  incoming plane. Nevertheless (4) fails at a wall point for both
  orientations. Thus the proposed pocket cannot be physical.

Scale \(k=1\); write \(q=j_{1,1}\), and \((s,\theta)\) for polar
coordinates about zero. Start with the disk \(s<q\) and the known
mode \(J_1(s)\cos\theta\). Preserve oddness in \(x_1\) and evenness in
\(x_2\). First arrange that even the auxiliary outgoing poles are
*outside* the prospective pocket. Pick \(B>q+1\) with
\(J_1(B)J_3(B)\ne0\). Put real point sources on the uniform \(M\)-gon
\(y_j=B(\cos\alpha_j,\sin\alpha_j)\), \(\alpha_j=2\pi j/M\), \(4\mid M\).
For \(l=1,3\) use weights \(\cos(l\alpha_j)/(M J_l(B))\), and call
the resulting densities \(g_{l,M}\). As \(M\to\infty\),
\[
      g_{l,M}\longrightarrow (-i)^l\cos(l\theta),\qquad
      H_{g_{l,M}}\longrightarrow J_l(s)\cos(l\theta).
\]
This follows by angular integration of the exponential and Riemann
sums, with every fixed number of derivatives on compacts. Both fields
have the required parities, including at finite \(M\).

Look for a wall of the real mode
\[
 V=\epsilon\sin x_1+H_{g_{1,M}+\eta g_{3,M}}+H_{\beta h_T},\qquad
 c=-i\epsilon,\quad e=(1,0),\quad \epsilon>0 .
 \tag{5}
\]
The final steering density \(h_T\) will be made arbitrarily small in
its *local field* near the disk, not uniformly in angle. Here is why
one tuning parameter \(\eta\) suffices. Divide \(V\) by \(\cos\theta\)
on an annulus of \(s=q\); oddness in \(x_1\) makes the quotient analytic
through the two axis points. Division is continuous in any fixed
finite differentiability norm with one extra derivative. At the disk
the quotient has simple radial zero \(q\). Small changes in high
enough local norms give an analytic zero graph \(s=R(\theta)\), \(C^2\)
close to the circle and strictly convex. It already carries the
known eigenvalue one. The other disk dipole \(J_1(s)\sin\theta\) has
the opposite parities and its eigenvalue is simple in its parity
sector. The disk eigenspace at one consists of exactly those two
modes (separation and the distinct Bessel zeros). Thus the companion
remains isolated there and no third eigenvalue enters near one.

At the unperturbed disk the \(\eta\)-speed of the graph is
\(-\frac{J_3(q)}{J_1'(q)}(-1+2\cos2\theta)\), by dividing the boundary
equation. The ratio is nonzero: \(J_1'(q)=J_0(q)\ne0\),
\(J_3(q)=-4J_0(q)/q\). The companion's Hadamard derivative is a
nonzero multiple of \(\int_0^{2\pi}(-1+2\cos2\theta)\sin^2\theta
\,d\theta=-2\pi\). The implicit function theorem therefore keeps the
companion eigenvalue **exactly one** by a small \(\eta\) depending
continuously on small field perturbations and on the tuning field.
One may use \(C^m\) annular fields of the stated parities as parameters
with \(m\) large and take the graph in \(C^2\). Simple-sector spectral
dependence follows by pulling the Dirichlet form back under small
graph diffeomorphisms. Each final finite sum is real analytic. This
is the doublet-pinning mechanism of the earlier construction; it does
not rely on a small numerical gap being exact.

It remains to satisfy (2) *at the same time*. Use \(P\) pairs at
\(\pm t_j e\), \(t_j=2\pi Tj+\pi/2\), \(1\le j\le P\), with integer
\(T\). Give the positive sites weight \(1/P\) and the negative sites
\(-1/P\), producing \(h_T\). Three exact or limiting facts are
\[
 h_T(e)=-2i,\qquad
 \lim_{T\to\infty}\|h_T\|_2^2=2/P,\qquad
 H_{h_T}\longrightarrow0\ \text{in }C^m \text{ near the disk}.
\]
The middle assertion uses
\(\int e^{i\omega\cdot(y-y')}\,d\mu=J_0(|y-y'|)\): all off-diagonal
separations tend to infinity at fixed \(P\). The last assertion follows
from decay of \(J_0\) and its fixed-order derivatives at the remote sites.
The fields are again odd in \(x_1\), even in \(x_2\).

First take \(\epsilon<1/20\) sufficiently small, then \(M\) large.
Choose \(P\ge64/\epsilon^2\), then \(T\) sufficiently large that for
all \(-1/\epsilon\le\beta\le0\) the local field perturbations in (5)
stay in the doublet chart and \(\|\beta h_T\|_2<1/4\). The pinned
\(\eta(\beta)\) is uniformly small, so for \(g_0=g_{1,M}+\eta g_{3,M}\)
one has \(1/2<\|g_0\|_2<1\) and \(|g_0(e)|<2\) (the limiting norm is
\(1/\sqrt2\)). At \(\beta=0\), (2) is \(>1/4-2\epsilon>0\). At
\(\beta=-1/\epsilon\) it is at most
\((1+1/4)^2+2\epsilon-2<0\); the last term is
\(\Re(\bar c\beta h_T(e))=2\epsilon\beta\). By continuity some
\(\beta_*\) satisfies (2) exactly, without releasing the resonance.
Here \(g=g_0+\beta_*h_T\) is nonzero by the same norm bounds.

Take either intersection \(p\) of the wall with \(x_1=0\). All the
sources in (3) have opposite weights at reflected positions (any
fixed site on the axis has weight zero). Their outgoing completion
is therefore zero at \(p\), whereas the incident contribution is
\(-i\epsilon\) or \(i\epsilon\). This is an exact residual in (4);
there is no asserted physical scattering obstacle behind the source
array. The chamber is not any disk: an entire eigenfunction on a
disk at fixed energy has only finitely many regular angular orders
about its center, so it decays uniformly at real infinity, contrary
to (5). The shapes tend to the starting disk by making the successive
local perturbations tend to zero. Dilation gives the other \(k\)'s.

## 3. Removing the reflection that made the rejection point obvious

The obstruction in this example survives **without any Euclidean
symmetry of the pocket**. Here are details so the rejection is not
mistaken for a selection rule that only works on a symmetry axis.

In the preceding construction add to \(g\) the two real-source
controls \(b_+,b_-\) of unit weight at \((0,B'),(0,-B')\) respectively,
with \(B'>q+1\). At the starting disk the mode has two nondegenerate
saddles \(p_\pm=(0,\pm q)\) on its zero circle: the mixed radial-angular
derivative is nonzero, the two pure derivatives vanish. The \(2\times2\)
matrix of the control values at these saddles has diagonal
\(J_0(B'-q)\) and off-diagonal \(J_0(B'+q)\). Choose \(B'\) so it is
invertible, for example so \(J_0(B'-q)=0\ne J_0(B'+q)\). Such a choice
exists: take \(B'=q+j_{0,n}\) for large \(n\). Since \(2q\notin\pi
\mathbb Z\) (already \(3.83<q<3.84\)), the asymptotic
\(j_{0,n}=(n-1/4)\pi+O(1/n)\) excludes \(j_{0,n}+2q\) as another
zero for large \(n\).

For every sufficiently small unrestricted real analytic field
perturbation in local \(C^m\), first continue the two critical points by
the implicit function theorem, then tune \(b_\pm\) to make their critical
values exactly zero. The displayed evaluation matrix is the Jacobian
since the gradients vanish. There is still a closed analytic zero wall
near the circle: away from the saddles it is the ordinary implicit
graph. At each moved saddle use tangential and transverse local
coordinates \((s,t)\) centered at it and substitute \(t=s z\) in the
zero equation. Division by \(s^2\) extends analytically through zero;
at \(s=0\) the nearly tangential root in \(z\) is simple by the mixed
Hessian. Its unique graph joins the ordinary branch from either side.
This construction depends \(C^1\) on the parameters in the lower
graph norm needed for the spectral derivatives; Taylor's integral
remainder gives the same assertion after division with two derivative
losses. It is the [two-saddle construction, section 6](../Schiffer_Ansh/scratchpad/soft-entire-chamber-doublet.md).
The known eigenfunction still supplies one eigenvalue exactly. Use the
**trace of the two-dimensional isolated cluster minus two** to pin
the other to one; unlike a parity-sector eigenvalue, this quantity
remains smooth when the reflection is broken. On the even/odd base
family the unique \(b_\pm\) are zero, so its \(\eta\) derivative is
the nonzero companion derivative already computed. This pins \(\eta\)
also for the nonsymmetric family.

For concreteness force a limiting wall velocity
\[
                    h(\theta)=\cos3\theta+\sin3\theta+\cos4\theta+\cos6\theta .
\]
Use the finite regular Helmholtz sum \(L\) whose trace at \(q\) is
\(-J_1'(q)\cos\theta\,h(\theta)\): replace each term of angular degree
\(n\) by that harmonic times \(J_n(s)/J_n(q)\). The trace uses only
degrees \(2,3,4,5,7\); none is resonant. Adding \(\tau L\) to the base
mode has graph speed \(h\), by division off the saddles and continuity.
The derivatives of \(b_\pm\) at the disk are zero since \(L(p_\pm)=0\);
the companion tuning derivative \(\eta'(0)=0\) since \(h\) has no
degrees zero or two. Equivalently the derivative of the cluster trace
is zero: the two normalized disk dipole conormals have squares whose
sum is constant. In the actual finite array implement \(L\) by the same
regular-polygon sources used in section 2, including sine weights and
the appropriate nonzero \(J_n(B)\) denominators. Choose \(B\) avoiding
all those finitely many zeros. These fields and their densities converge
with derivatives to the desired ones.

To check that the choices can be met *simultaneously*, take small
\(\tau>0\), \(\epsilon=\tau^2\), and then \(M,P,T\) in the earlier order,
making all compact-field approximation errors \(O(\tau^2)\), uniformly
on the whole \(\beta\)-interval. The saddle corrections and \(\eta\)
are \(o(\tau)\) uniformly by the vanishing first derivatives along
\(L\). The graphs are \(q+\tau h+o(\tau)\) in \(C^2\), uniformly
including after optical tuning. The forward values and \(L^2\) norms
of all new base densities are bounded before their small multipliers,
so the strict endpoint signs still give a root \(\beta_*\). Every
isometry of a bounded figure fixes its area centroid, which moves by
\(o(\tau)\) since \(h\) has no first harmonic. After recentering, its
third and fourth Fourier coefficients are nonzero, excluding all
nonidentity rotations. A sequence of reflection symmetries as
\(\tau\downarrow0\) would have limiting axis a reflection of \(h\).
The fourth and sixth cosines force the axis angle to be a multiple
of \(\pi/2\), but neither coordinate reflection preserves the third
harmonic. Thus these chambers have trivial symmetry group.

A first-order computation keeps a strict rejection even without the
symmetry-axis mark. Graf's addition formula inside the source ring
shows that the **outgoing** completion of a regular ring mode of order
\(n\) tends on compacts there to
\((1+i\gamma_n)J_n(s)\cos n\theta\), or its sine variant, where
\(\gamma_n=Y_n(B)/J_n(B)\). This follows equally by integrating the
Graf series against the ring weights; the convergence is smooth since
the physical sites stay separated. Choose \(M\) so its local completion
errors are \(O(\tau^2)\) as well. Increase \(T\) so that *also*
\(\|\beta\sum_j w^{\rm steer}_jH_0^{(1)}(|\cdot-y_j|)\|_{C^2}=O(\tau^2)\)
near the disk, using large-argument Hankel decay and bounded total
variation of the unscaled steering weights. No increase in \(P\) is
needed for this last choice. The \(b_\pm,\eta\) completions have
uniformly bounded local fields before multiplication by \(o(\tau)\).

Write \(f(\theta)=\cos\theta\,h(\theta)\) and \(f_n\) for its harmonic
part of degree \(n\). At the final wall, uniformly in \(\theta,\beta\),
the imaginary part of *either* prescribed completion in (4) is
\[
   \tau J_1'(q)\sum_{n\in\{2,3,4,5,7\}}(\gamma_1-\gamma_n) f_n(\theta)
        +o(\tau).
\]
The first term before summation is the imaginary background dipole
evaluated at \(q+\tau h\), the second is the imaginary field of the
ring approximating \(L\) on the original circle. The incoming plane
has size only \(\epsilon=\tau^2\). Select the previously free radius
\(B\) also with \(\gamma_4\ne\gamma_1\), which is possible: \(Y_4J_1-
Y_1J_4\) is not identically zero by the small-positive-argument
Bessel asymptotics, hence has only isolated zeros on the positive
axis. The degree-four part \(f_4=(\cos4\theta+\sin4\theta)/2\) is
nonzero. Thus the displayed trigonometric polynomial is nonzero at a
fixed angle; the wall point at that angle violates (4) for all small
\(\tau>0\), regardless of which optical root is chosen. This argument
does not assume the symmetry-breaking perturbation is smaller than a
pre-existing rejection margin.

## Controls and scope

[The numerical control](soft_pocket_completion.py) checks the signs in
(2) independently on an actual displaced soft disk, using its diagonal
scattering matrix. The optical error was \(2.3\cdot10^{-16}\).
Extracting the zeroth incoming Hankel coefficient of its *scattered*
field from two small circles about another center gives magnitude 0.219,
although the same coefficient outside the disk is zero to
\(2.6\cdot10^{-16}\). Thus the incoming extraction must use an exterior
annulus enclosing the true sources or a justified continuation.

For the symmetric construction at \(k=1,\epsilon=0.06\), collocation on
the companion sine modes and the exact kernel-Gram formula for (2)
gave \(\eta=0.129312651,\ \beta=-6.895795261\). Enlarging the companion
basis from 7 to 12 dropped its held-out wall error from \(6.8\cdot10^{-7}\)
to \(2.0\cdot10^{-10}\); the optical defect was below \(2\cdot10^{-15}\)
but the missing imaginary value stayed 0.06. The displayed concrete
shape is a numerical check, not an interval proof of its eigenvalue.
The existence of the exact examples is perturbative. For the
nonsymmetric first variation at \(B=5.8,\theta=0\), direct evaluation
of the point array on its moving real zero gives imaginary slopes
\(-2.04668,-1.98936,-1.97557\) for \(\tau=0.01,0.0025,0.000625\);
the independent modal prediction is \(-1.97102\). This tests the
leading-order calculation, not the doublet of a finite unpinned array.

**Worked:** even a standing plane plus a smooth angular remainder,
with exact lossless optical balance and an exact double eigenvalue,
need not provide the physical traveling wave. The missing imaginary
trace can be tested at one point, with no access assumption about the
background obstacle's symmetry or shape.

**What failed / remains:** it is unsafe to infer the incoming spectrum
at infinity by decomposing a mode on an arbitrary circle just outside
the pocket: true sources may lie outside that circle. It is also unsafe
to suppose a general doublet contains a real mode of form (1).
At higher multiplicity a prescribed single mode may miss the physical
two-dimensional real space entirely. The construction is an exclusion
and a negative control for a proposed proof, not uniqueness for
unrestricted soft obstacles.
