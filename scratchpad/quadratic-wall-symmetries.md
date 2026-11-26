# Can a second-order Helmholtz symmetry rule out every sound-soft pocket?

No unconditional uniqueness proof follows from this approach. There is a short
exclusion of confocal ellipsoidal pockets in every dimension. In the plane
there is also a barrier: on a hypothetical smooth pocket, **no nontrivial real
local differential symmetry of order at most two can take even the one
physical field to another field with zero boundary trace**. Merely testing the
corresponding integral identities, instead of requiring zero trace, is weaker
still.

Let \(U=e^{ikd\cdot x}+w\) in the connected exterior \(E_D\) of an admissible
sound-soft obstacle, with \(k>0\), real unit \(d\), and \(w\) outgoing. Equal
far fields for two different solids give equal totals in the unbounded common
exterior by Rellich and unique continuation. On at least one side a bounded
open discrepancy component \(W\subset E_D\) has \(U=0\) on its entire
boundary: on the original solid this is the physical condition; on the
remaining frontier it follows from agreement with the rival. See the
[discrepancy construction](one-wave-dirichlet-resolvent-gap.md). Below, \(W\)
is connected and has smooth boundary where the pocket theorems require it.
The zero trace puts \(U|_W\) in \(H^1_0(W)\); it is nonzero by unique
continuation to infinity. Thus \(k^2\) is a Dirichlet eigenvalue of \(W\).
The closure of \(W\) need not lie in \(E_D\): for smooth \(W\), regularity up
to the wall from **inside** follows from Dirichlet regularity on \(W\). No
regularity of a general discrepancy seam is inferred.

## The boundary calculation

Write \(Q=\operatorname{div}(K\nabla)\), with \(K(x)\) a real symmetric tensor.
We use tensors made from symmetric products of Euclidean translations and
rotations. Their operators commute with \(\Delta\), and
\((\partial_\nu K)(\nu,\nu)=0\) when the derivative is along a straight line
of unit direction \(\nu\). Indeed the component along \(\nu\) of a translation
or rotation vector is constant on such a line. On a smooth zero wall
\(\Gamma\), let \(\nu\) be its unit normal, \(q=\partial_\nu U\), and
\(T=K\nu-(\nu\cdot K\nu)\nu\). Then
\[
              (QU)|_\Gamma
              =2T\cdot\nabla_\Gamma q+(\operatorname{div}_\Gamma T)q.       \tag{1}
\]
To check this, extend \(\nu\) by signed distance. The tangential Hessian
block of \(U\) is \(qS\), where \(S=\nabla_\Gamma\nu\); the normal entry is
\(-q\operatorname{tr} S\) by Helmholtz and the zero trace. The mixed block is
\(\nabla_\Gamma q\). Inserting these in \(K:\nabla^2 U+(\operatorname{div}K)
\cdot\nabla U\) gives (1): the remaining scalar coefficient is
\(\operatorname{div}_\Gamma T+(\partial_\nu K)(\nu,\nu)\).

**Application in every \(N\ge2\).** No pocket, attached or disjoint, can be a
solid ellipsoid or the full shell between two confocal ellipsoids, for any
prescribed \(k,d\). Center the coordinates at the common center. With \(B\) a
constant real symmetric matrix, set
\[
 Q_B=\sum_{i<j}(x_i\partial_j-x_j\partial_i)^2+
          \sum_{ij}B_{ij}\partial_i\partial_j,\qquad
 K_B=|x|^2 I-xx^t+B .
\]
On \(x^t(B+sI)^{-1}x=1\), \(B+sI>0\), the unnormalized normal
\(n=(B+sI)^{-1}x\) satisfies \(K_B n=(|x|^2-s)n\). Thus \(T=0\) at
*every* wall point, simultaneously for all the confocal levels. By (1),
\(Q_B\) maps the finite-dimensional Dirichlet eigenspace at \(k^2\) on
\(W\) into itself. Its characteristic polynomial \(p\) gives \(p(Q_B)U=0\)
in \(W\), hence throughout \(E_D\) by unique continuation. This step does
not extend an eigenfunction through an obstacle, a hole, or a focal set.

Every fixed word in rotations and translations applied to \(w\) is
\(O(r^{-(N-1)/2})\), by the differentiated far-field expansion (rotations
are angular derivatives on centered spheres). On the incident plane the top
homogeneous term of \(e^{-ikd\cdot x}Q_B^j e^{ikd\cdot x}\) is
\((-k^2)^j(|x|^2-(x\cdot d)^2)^j\): only differentiating the exponential
twice with rotations raises polynomial degree by two. Thus the leading
term of \(p(Q_B)\) grows on any ray not parallel to \(d\), a contradiction.
This proves nonexistence of the **physical pocket**, not entire continuation
of every ellipsoidal eigenfunction. Compare the [separation argument](pocket-curves.md)
and the [planar web argument](../Schiffer_Ansh/scratchpad/free-chambers-separable-walls.md).

There is a useful converse for an unknown smooth **convex** wall bounding a
body. Put \(f=\nu\cdot B\nu-(x\cdot\nu)^2\). Tangential differentiation
gives \(\nabla_\Gamma f=2ST\) for \(K_B\). Hence (1) implies the exact identity
\[
 -\int_\Gamma f\,\Re(\bar q Q_B U)\,dS
       =2\int_\Gamma |q|^2\, T\cdot ST\,dS.                               \tag{2}
\]
If the left side vanishes, convexity gives \(ST=0\) everywhere: \(q\)
cannot vanish on an open patch by Cauchy uniqueness, and \(S\) is positive
semidefinite for the outward normal. Thus \(f\) is constant on the connected
wall. Its support function relative to the chosen origin satisfies
\(h(\nu)^2=\nu\cdot B\nu-f\) for all unit normals. Opposite supports have
equal squares and strictly positive sum (the width), so both are positive.
This is exactly the support function of the centered ellipsoid with matrix
\(B-fI>0\). In particular even zero *weighted real pairing* in (2) would
force confocal geometry. Ordinary Green orthogonality gives the **unweighted**
pairing; its real part integrates a surface divergence even for a solution
in just a collar. It does not give (2) with zero left side.

## Why choosing the symmetry after seeing a planar wall does not fix the proof

**Claim.** Let \(W\) be any bounded smooth planar pocket as above. Suppose a
real scalar differential operator \(L\) of order at most two maps all local
solutions of \((\Delta+k^2)v=0\) to solutions in \(W\). If \(LU\) also has
zero trace on \(\partial W\), then \(L\) acts as a real constant times the
identity on Helmholtz solutions in \(W\). The coefficients may be chosen
after \(W\) and \(U\) are known.

1. **All the local symmetries are accounted for.** Put \(z=x+iy\),
   \(\kappa=k^2/4\). Modulo a function times
   \(H=\partial_z\partial_{\bar z}+\kappa\), write
   \(L=a\partial_z^2+\bar a\partial_{\bar z}^2+
   b\partial_z+\bar b\partial_{\bar z}+c\), with \(c\) real. Testing \(HL\)
   on \(\exp(tz-\kappa\bar z/t)\) for all complex \(t\ne0\) and comparing
   Laurent coefficients gives \(a_{\bar z}=b_{\bar z}=0\),
   \(c_{\bar z}=\kappa a'\), and \(c_{z\bar z}=\kappa(b'+\overline{b'})\),
   with the conjugate equations. Thus \(a''\) is a real constant, and
   \(b'\) is constant with \(2\Re b'=a''\). The coefficient \(c\) is
   fixed up to a real constant. On solutions this leaves nine real
   dimensions. A basis consists of the identity; the two translations
   and \(R=x\partial_y-y\partial_x\); two trace-free constant Hessian
   operators; the two anticommutators of \(R\) with translations; and
   \(R^2\). Indeed all preserve solutions; the five pure
   \(\partial_z^2\) coefficients span \(1,i,z,iz,z^2\) over the reals,
   and the three first-order operators are independent. In particular
   \(L=Q+X+c_0\) on solutions, with \(Q\) real in divergence form as
   in (1), \(X\) a Euclidean Killing field, and \(c_0\) constant.

2. **One field suffices to force tangency.** With unit tangent \(t\),
   arclength \(s\), and \(\tau=t\cdot K\nu\), the trace equation is
   \(2\tau q_s+(\tau_s+X\cdot\nu)q=0\). Anywhere \(\tau\ne0\), this is
   a scalar ODE with *real* coefficients: on an arc, \(q\) lies on one
   real line in \(\mathbb C\). One real quadrature of \(U\) then has both
   Cauchy data zero there. Extending that quadrature by zero locally
   across the arc and using unique continuation makes it zero in \(W\),
   hence in \(E_D\). This contradicts the oscillation of the traveling
   wave along \(x=rd\), where \(w=o(1)\). Thus \(\tau=0\) everywhere,
   and \(X\cdot\nu=0\) since \(q\) does not vanish on any open arc.
   Now \(Q\) and \(X\) **separately** preserve the Dirichlet eigenspace
   \(V\) at \(k^2\), by (1), tangency and commutation.

3. **Infinity excludes every nontrivial quadratic part.** Write
   \(Q=aR^2+\{R,\partial_v\}+C:\nabla^2\), with real constants \(a,v,C\)
   and \(\{A,B\}=AB+BA\). Its restriction to \(V\) is Hermitian by
   integration by parts with zero Dirichlet traces. Thus its characteristic
   polynomial \(p\) has only real roots, and \(p(Q)U=0\) throughout \(E_D\).
   If \(a\ne0\), the quadratic growth on the incident plane beats all the
   other terms just as for \(Q_B\). If \(a=0\) and \(v\cdot d\ne0\), each
   action on the incident plane times a polynomial raises the leading
   degree by one with multiplier \(-2k^2(v\cdot d)(xd_y-yd_x)\); again a
   generic ray gives a contradiction. If \(a=0,\ v\ne0,\ v\cdot d=0\),
   the plane is an eigenfunction of \(Q\) with eigenvalue
   \(-k^2 d^tCd+ik(v_xd_y-v_yd_x)\), which is **not real**. It cannot
   be a root of \(p\), and \(p(Q)w=o(1)\) cannot cancel the incident part.
   Finally, for \(Q=C:\nabla^2\), the incident eigenvalue must be a root
   and \(p(Q)w=0\). On the far field this says
   \(p(-k^2\omega^t C\omega)w^\infty(\omega)=0\). Unless \(C\) is scalar
   the multiplier is nonzero on a dense open set, so Rellich gives \(w=0\),
   impossible on a zero wall. This leaves only a multiple of \(\Delta\).
   A nonzero tangent \(X\) is impossible too: \(X^2\) would be a preserving
   divergence-form quadratic with nonzero rank-one leading tensor wherever
   \(X\ne0\), not a scalar Laplacian.

Equivalently, the boundary traces on \(U\) of the eight nonconstant basis
operators in step 1 must be **real-linearly independent** on any such pocket.
This is a necessary condition, not a contradiction: the trace space on the
wall is infinite-dimensional. The argument uses a real operator, a smooth
whole pocket boundary, and a single traveling wave. It does not classify
operators constrained only to take this particular \(U\) to a solution,
as opposed to being symmetries of the equation.

**Exact check on the cubic from the continuation experiment.** Let
\(g(w)=w+(12+5i)w^2/100+(-4+6i)w^3/100\). It embeds the closed disk:
\(\sup|g'-1|<1\) there, so integrate \(g'-1\) along any chord. At \(|w|=1\)
use real two-vector notation \(x=g(w),\ n=wg'(w),\ t=in,\ r=ix\);
the normal and tangent need not be normalized. Put \(e_1,e_2\) for the
Cartesian basis. For the five tensors
\(\operatorname{diag}(1,-1),\ e_1e_2^t+e_2e_1^t,\ re_j^t+e_jr^t\)
(\(j=1,2\)), and \(rr^t\), form the row of \(t^t K n\). At
\(w=1,i,-1,-i,(3+4i)/5\) the rational matrix reduced modulo 101 is
\[
 \begin{pmatrix}
 91&44&87&10&90\\12&35&85&60&95\\87&93&49&73&62\\
 54&10&51&59&24\\59&29&82&67&78
 \end{pmatrix},\qquad \det=13\pmod{101}.
\]
Thus even the necessary normal-eigenvector condition fails for every
nontrivial quadratic part on this oval. This checks the proposed *method*;
it neither excludes the oval as a pocket nor estimates the growth of an
eigenfunction's complex continuation.

## A barrier for integral tests instead of zero trace

For **any** real-analytic positively curved planar oval and any \(k>0\),
there are analytic Cauchy data \(U=0,\ \partial_\nu U=q\) on it, with
\(|q|=1\) and nonconstant phase, passing every Green identity obtained by
pairing \(U,\bar U\) with \(LU,L\bar U\) for the order-two-or-lower local
symmetries above. These data give a genuine Helmholtz solution in a collar
by analytic Cauchy existence and uniqueness. No extension through the
bounded interior or to physical infinity is asserted.

Indeed the necessary Green tests are \(\int q\,LU\,ds=\int\bar q\,LU\,ds=0\)
and conjugates. For \(Q\), the first integral vanishes identically by (1);
the second reduces to \(\int\tau_K\Im(\bar q q_s)\,ds=0\). For \(X\) they
are \(\int(X\cdot\nu)q^2\,ds=\int(X\cdot\nu)|q|^2\,ds=0\); the latter is
automatic at unit modulus by the divergence theorem.

Parametrize by outward normal angle \(\theta\), put \(t=i\nu\), and let
\(h=x\cdot\nu\), so \(x=h\nu+h't\), \(ds=\rho\,d\theta\),
\(\rho=h+h''>0\). For the three kinds of tensor \(C,\ rv^t+vr^t,\ rr^t\)
with \(r=ix\), respectively,
\[
 \tau_K=\tfrac12(\nu^tC\nu)',\qquad -(h\,v\cdot t)',\qquad
                -\tfrac12(h^2)' ,
\]
with primes now in \(\theta\). In particular all these functions have
mean zero. Take \(q=\exp(i(m\theta+g(\theta)))\) with positive integer
\(m\). All quadratic tests hold when real periodic \(g\) is orthogonal
in \(L^2(d\theta)\) to the finite span of the \(\tau_K'\).

To enforce the remaining tests let \(f_j\) be a real basis of the span
of the \(\rho X\cdot\nu\). Let \(\Pi\) project orthogonally off the span
of the \(\tau_K'\). Use for \(g\) real linear combinations of
\(\Pi(f_j\cos 2m\theta),\Pi(f_j\sin 2m\theta)\). The desired complex
moments are \(M_\ell=\int f_\ell e^{2im\theta+2ig}\,d\theta=0\).
At zero coefficients they tend to zero. There the Jacobian blocks in
these two sets of real coefficients tend respectively to \(iG,-G\),
\(G_{\ell j}=\int f_\ell f_j\,d\theta\): use the double-angle formulas
and Riemann-Lebesgue, also for the finitely many subtracted projections.
The real Jacobian thus has uniformly bounded inverse for large \(m\).
The second derivatives are uniformly bounded since all the trial
functions are uniformly bounded. The iteration \(a\mapsto
a-DM(0)^{-1}M(a)\) in real coefficient coordinates is a contraction
on the ball of radius \(2\|DM(0)^{-1}M(0)\|\) for sufficiently large
\(m\) (if the radius is zero we are done). This gives analytic \(g\);
the winding is \(m\). Local analytic Cauchy germs glue around the oval
by uniqueness.

An exact low-winding example needs no iteration: take the nonelliptic
oval \(h=1+\epsilon\cos4\theta\), \(0<|\epsilon|<1/15\), and
\(q=e^{i\theta}\). Here \(\rho=1-15\epsilon\cos4\theta>0\). None of
\(\rho\cos\theta,\rho\sin\theta,-\rho h'\) has Fourier order two,
so the first-order tests hold as well. In contrast, the weighted
pairing in (2) for \(B=0\) is \(2\int_0^{2\pi}(hh')^2\,d\theta>0\).
These examples work even at a non-eigenfrequency of the interior:
integral tests of just these orders are no substitute for an actual
interior Dirichlet field.

## Two follow-up directions

**1. An exact doublet on the fourfold oval.** Take the same support function
\(h=1+\epsilon\cos4\theta\), with \(\epsilon\ne0\) sufficiently small. The
unit disk's first angular-order-one Dirichlet eigenvalue is isolated and
double. Under a smooth quarter-turn-equivariant pullback to the disk (use a
radial graph deformation cut off near the origin), the spectral projection
onto this cluster is continuous and retains real rank two. Projection of
the original doublet onto the new cluster is an isomorphism intertwining
the half-turn. Hence the half-turn still acts by \(-I\). Its square root,
the quarter-turn, preserves each real eigenspace and cannot act on a real
line with square \(-I\). The eigenvalue therefore stays exactly double,
without imposing any Cauchy data. Dilate the oval to put it at the
prescribed \(k^2\); call its interior \(W\).

If \(\bar W\subset E_D\) were a disjoint pocket, the physical field would
satisfy \(U(x)+U(-x)=0\) in \(W\). Continue this identity in the component
\(C\) of \(E_D\cap(-E_D)\) containing \(\bar W\). If \(C\) were unbounded it
would contain the exterior of a large ball. Along a ray perpendicular to
\(d\) the two incident terms sum to 2 and the scattered terms tend to zero.
Thus \(C\) is bounded. On \(\partial C\) the trace of \(U\) is zero: directly
on \(\partial D\), and by the continued oddness at points in \(E_D\) on
the reflected wall. Hence \(\bar W\subset C\) gives a **strictly larger
nodal pocket** for the same field. The open case is when \(D\) and its
half-turn together separate the oval from infinity; two pockets alone do
not contradict finite ambiguity.

**2. A weighted source on a convex wall.** Let \(V\ne0\) be a Dirichlet
eigenfunction at \(k^2\) in a bounded smooth convex body with wall
\(\Gamma\), put \(q=\partial_\nu V\), and fix a real symmetric \(B\) and the
coordinate origin. Set \(f_B=\nu^tB\nu-(x\cdot\nu)^2\). The outgoing single
layer of density \(f_Bq\) has identically zero far field **if and only if**
\(\Gamma\) is a level \(x^t(B+sI)^{-1}x=1\) with \(B+sI>0\).

Indeed, zero far field makes the layer zero in the connected exterior by
Rellich. Continuity and the normal derivative jump then give an interior
Dirichlet solution with conormal \(\pm f_Bq\). Testing this solution against
\(Q_B V\) by Green's identity gives \(\int_\Gamma f_B\bar q Q_B V\,dS=0\).
Equation (2) forces the asserted ellipsoid. Conversely on such a level
\(f_B=-s\) is constant, and \(q\) itself has zero far field by testing \(V\)
against every free plane wave. This is an auxiliary source, not a measured
column. The open step is to constrain its radiation using the true
obstacle and its outgoing field. The argument is for a filled convex
interior; Green's identity on a nested shell has an additional inner-wall
term.

**Remaining step.** Equality of the one measured column gives a physical
Dirichlet field on a discrepancy, not a second symmetry-preserved trace
there. The positive argument uses precisely that extra trace for confocal
walls. The integral tests above do not recover it. A general discrepancy
can also have a nonsmooth seam. Neither an arbitrary pocket nor an
equal-data pair has been constructed or ruled out.
