# One generic plane wave detects the continuation barriers of a fixed obstacle

Fix **any** admissible \(C^2\) obstacle \(D\), \(k>0\) and either boundary
condition, in any \(N\ge2\). There is a conull, residual set of single
incident directions with both properties below.

1. Among the exterior germs of the fields \(u_D(\cdot,e)\) for **all**
   incidences \(e\), the chosen field has no accidental extra analytic
   continuation along finite paths, or accidental agreement of two
   continued branches. This concerns continuation of germs, not the
   values of the other measured patterns.
2. At **every** \(p\in\partial D\), this physical exterior field extends
   analytically through \(p\) if and only if the boundary is real analytic
   in a neighborhood of \(p\). In particular the closure of *every
   nested inward* matching rival contains *every nonanalytic boundary
   point* of \(D\), even an isolated one, even if the rival has a
   different boundary type. The distinction for a nonnested rival is
   given below.

The direction exceptions depend on \(D,k,B\). This is genericity in
incidence **for each fixed shape**, unlike [genericity in shape](single-hard-generic.md).
It does not say that measuring one pattern gives the other patterns.

## Angular continuation through one spatial ball

Parametrize the real direction sphere by the usual products of sines
and cosines of \(q=N-1\) angles \(\theta\). This is a periodic entire
map, still satisfying \(d(\theta)\cdot d(\theta)=1\) for complex angles
(bilinear dot product). On every compact physical exterior set the
total field is entire in these angles with bounds on **each** finite
polystrip \(|\Im\theta_j|\le S\). Indeed the plane wave and its boundary
forcing have that property and the bounded outgoing solution operator
is independent of incidence. The constants can grow extremely fast
with \(S\); there is no uniform strip bound as \(S\to\infty\).

Suppose this property already holds near a spatial center \(c\).
Lift the fields to harmonic functions \(W(x,t)=e^{kt}u(x)\) in
\(N+1\) real variables, and write \(P_n(X,\theta)\) for their
homogeneous Taylor polynomials of degree \(n\) at \((c,0)\)
(coordinates \(X\) measured from that center). For a sufficiently
small \(r_0>0\), on the real unit sphere in \(X\) one has
\[
 \|P_n\|_{S}\le C_S(1+n)^C r_0^{-n}
\]
on every angular polystrip. Indeed on the real sphere of radius \(r_0\)
the degree-\(n\) spherical harmonic projection is \(r_0^n P_n\).
The addition theorem bounds its sup norm by a polynomial in \(n\)
times the sup norm of \(W\). A real spatial Helmholtz extension to
\(B_R(c)\) lifts to the full real \((N+1)\)-ball of radius \(R\).
Conversely convergence of these harmonic polynomials on such a ball
gives an extension of \(u\) at \(t=0\); \(\partial_t W=kW\) propagates
from the original germ by analyticity.

If a positive-measure set of angles admits an extension to \(B_R(c)\),
fix \(r<R\). There is a positive-measure subset \(E\) and one bound
\(\sup_X|P_n(X,\theta)|\le M r^{-n}\) for **all** \(n,\theta\in E\).
Use the sphere estimate just given at some intermediate radius in
\((r,R)\) for each individual angle; the countable union of the closed
bound sets for integer \(M\) contains all extending angles.

We claim \(\limsup_n\|P_n\|_T^{1/n}\le 1/r\) on *every* angular
polystrip of fixed width \(T\). Truncate the angular Fourier series at
coordinate degrees \(m=\lfloor\delta n\rfloor\), holding \(X\) fixed.
Analyticity on the longer strip \(S>T+1\) bounds the discarded tail
there on the \(T\)-strip by
\(C_{S,T}(1+n)^C r_0^{-n}e^{-(S-T)m}\), uniformly in real unit \(X\).
This follows by contour shifting and summing a geometric series of
\(e^{-(S-T)|j|_1}\) outside the truncation cube.
For the truncated trigonometric polynomial \(Q\),
\[
 \sup_{\mathbb T^q}|Q|\le C_E^{m+1}\sup_E |Q|,
 \qquad
 \|Q\|_T\le (2m+1)^q e^{qTm}\sup_{\mathbb T^q}|Q|.
\]
The first is the [trigonometric Remez inequality](https://doi.org/10.1007/s00365-012-9172-0);
its one-variable bound for a given positive measure suffices. Indeed
by Fubini there is a positive-measure set of transverse variables whose
one-dimensional sections have length bounded below. Apply the interval
bound on each such section, then induct in the remaining variables.
For the second inequality bound each Fourier coefficient on the real
torus. Now choose \(\delta>0\) arbitrarily small. For this **fixed**
\(\delta,T,r\), take \(S\) large enough that the tail, even multiplied by
\((C_E e^{qT})^{m+1}\), has exponential rate below \(1/r\). The head's
remaining \(n\)-th root is at most \((C_Ee^{qT})^\delta/r\) in the
limit; let \(\delta\downarrow0\). This proves the claim. The polynomials
converge locally uniformly in space and on every angular strip inside
\(B_r(c)\). Let \(r\uparrow R\). The continuation on the **open** ball
is once again entire in the parameters with local compact-strip bounds.

If such joint continuation on \(B_R\) fails, it must fail on a smaller
\(B_{r_1}\), since compatible extensions on all smaller balls agree.
Choose \(r_1<r<R\). All angles admitting extension to \(B_R\) lie
in the countable union of the closed \(M r^{-n}\) bound sets. Each is
null (otherwise the preceding argument extends to \(B_r\)) and hence
nowhere dense. This proves the claimed exceptional-set strength; it
does not require that an arbitrary real-analytic parameter family on
one small complex strip have the same property.

## Paths, loops and a rival's hidden pockets

Use countably many finite chains of rational spatial balls, starting
in the physical exterior, with each new center in the preceding ball.
For any one chain the preceding alternative propagates by induction:
either all fields extend with the entire parameter bounds or the
successful real angles lie in a null meagre set. For two successful
chains with overlapping terminal balls, equality of their chosen
germs implies equality for all angles outside another null meagre
exception: unless they agree identically in angle, some rational
point of the overlap gives a nonidentically zero analytic difference.
Exclude the union over all chain pairs as well. Away from polar
coordinate degeneracies the angle map has countably many local
diffeomorphism charts; their null and meagre exceptions have null and
meagre images. Discard the lower-dimensional polar set separately.

Finite segments of any actual continuation path can be followed with
these chains by compactness, taking rational centers sufficiently close
and balls inside successive continuation neighborhoods. If extension to
a particular terminal neighborhood is required, it suffices to cover it
by smaller rational balls reached in that neighborhood. This is not a
claim about a chosen radius at a nonspecified singular endpoint.

In particular suppose a rival \(D'\) realizes the reference pattern at
one good direction. Start beyond *both* obstacles. Its **own** total
field for this direction is single-valued on its connected exterior;
hence along chains there every other reference field extends, and the
other continued germs agree on terminal overlaps for any two such
paths. This constructs single-valued Helmholtz fields on \(E_{D'}\)
for every incident reference germ. They need not be the physical
\(u_{D'}(\cdot,e)\) for those other directions: their boundary conditions
have not been tested. Even for the measured wave one must not compare
two arbitrary paths through the two obstacles without checking branches.

## All-angle boundary probes at a specified point

At each \(p\in\partial D\), some soft incidence has
\(\partial_\nu u_D(p,e)\ne0\). For hard data the real and imaginary
tangential gradients over all incidences span \(T_p\partial D\).
Here is a pointwise proof; density of boundary traces in \(L^2\) alone
would not imply either conclusion. Use \(L_p=\partial_\nu\) in the soft
case or differentiation in any **fixed nonzero** tangent direction in
the hard case. If \(L_p u_D(p,e)=0\) for all \(e\), take the outgoing
obstacle Green function \(G(z,x)\). As a function of the exterior
variable \(x\), \(L_{z=p}G(z,x)\) is outgoing with zero far field:
by [mixed reciprocity](outer-recovery.md) the far field is a nonzero
constant times \(L_p u_D(p,-\hat x)\). To pass to the wall, first use
the interior-point identity and symmetry \(G(x,z)=G(z,x)\). For \(x\)
on an enclosing sphere and \(z\) near \(p\), the kernel and its
\(x\)-derivatives on that sphere have local \(W^{2,s}\) regularity
in \(z\), for each finite \(s\), by elliptic regularity with homogeneous
boundary condition on a \(C^2\) wall and separated source. The far-field
representation over the sphere therefore commutes with \(L_p\) by
Sobolev embedding for \(s>N\). The same separation gives the homogeneous
equation in every interior \(x\)-ball. Rellich and continuation imply
\(L_{z=p}G(z,x)=0\) for all \(x\in E_D\).

It follows that \(L_p w=0\) for the homogeneous-boundary outgoing
volume-source solution of \((-\Delta-k^2)w=f\) whenever \(f\) is
smooth compactly supported **away** from the wall. For any fixed
enclosing support ball this persists for \(L^s\) forcing up to the wall,
by density and continuity into local \(W^{2,s}\): the truncated exterior
variational inverse bounds \(H^1\) by the source norm, and local
Dirichlet/Neumann \(W^{2,s}\) estimates and bootstrapping on a
\(C^{1,1}\) chart give the claimed bound. But one can take a compactly
supported \(w\in W^{2,s}(\overline E_D)\) satisfying the boundary
condition with \(L_p w\ne0\), and use its own \(f\). In the soft case
use a cut-off boundary defining function. In the hard case prescribe
a smooth graph-coordinate value \(\phi(y)\) with nonzero derivative
in the chosen tangential direction. In coordinates
\((y,f_0(y)+t)\) choose
\(\partial_t w|_0=\nabla f_0\cdot\nabla\phi/(1+|\nabla f_0|^2)\);
this is Lipschitz and makes \(\partial_\nu w=0\). These compactly
supported boundary jets have a \(W^{2,s}\) lifting: for instance
extend by \(\phi+t(\eta_t*\partial_t w|_0)\) near \(t=0\) with a
standard scaled mollifier, then cut off, keeping the boundary jets.
The Lipschitz bound controls the second derivatives of the lifting.
This proves the boundary-probe statements without using a Green
function with its source on the boundary.

## Precisely which wall points does the one-wave germ cross?

If the measured field extends through \(p\) **from its physical side**,
take a chain through \(E_D\) whose last small ball straddles \(p\) within
this extension. All incidences now have extensions matching their own
physical germs on the same local exterior side. In the soft case take
a real part, after a fixed phase rotation, with nonzero normal derivative
at \(p\) by the probe result. Its regular zero graph is analytic and
coincides locally with the wall. In the hard case choose \(N-1\)
independent extended real gradient fields at \(p\), using real/imaginary
parts. They are tangent along the wall throughout the patch. Successive
local flows give an analytic patch through \(p\) of full rank \(N-1\)
lying in the wall, hence open in it. No involutivity assumption in the
ambient space is needed. Conversely on an analytic wall patch, analytic
elliptic boundary regularity for the homogeneous Dirichlet or Neumann
problem gives a factorial Taylor estimate up to the patch and an
analytic extension near each point (see [analytic elliptic boundary
regularity](https://www.numdam.org/item/ASNSP_1961_3_15_4_355_0.pdf)).
The extended function solves Helmholtz by the identity theorem.

**Important qualification about the enclosure.** At a point of the
physical wall *exposed to the unbounded common exterior* and lying in
\(E_{D'}\), the rival gives precisely such an extension, so the point
is analytic. For a general, nonnested pair a point of \(\partial D\)
in \(E_{D'}\) can instead face a bounded common pocket. Continuation
on \(E_{D'}\) from infinity then gives some branch, not necessarily the
physical reference branch at this point. For **nested inward** rivals
there is no such problem: \(E_D\subset E_{D'}\), so *every* nonanalytic
boundary point of \(D\) belongs to \(\bar D'\). More generally the same
holds whenever the common exterior is connected. Without that
accessibility hypothesis only the exposed-point conclusion is proved.

**Controls.** `incidence_barriers.py` adds an outgoing monopole with fixed
pole and coefficient \(d_y\) to a genuine plane wave. Directions with
\(d_y=0\) cancel the continuation barrier; even a coefficient \(10^{-14}\)
recovers the same Taylor radius at large order. A different family moves
the pole to \((d_y,0,0)\): on the latitude \(d_x=0.6\) two angles give radii 1.2 and 2.8
about \((2,0,0)\), with intermediate radii on sets of positive measure.
This family is analytic for real angles near the center but its angular
complexification has singularities on finite strips. Both are source
controls, not sound-soft or sound-hard obstacle pairs.

**Worked:** the entire angular dependence allows genuine plane waves,
not superpositions, to test continuation and monodromy for a fixed
reference. **What failed:** this test does not impose the unmeasured
normal or value trace on a continued wall, and a loop reached through a
rival cannot automatically be substituted for a path in the physical
reference exterior. Neither single-wave uniqueness nor numerical
stability of the infinite-order continuation test follows.
