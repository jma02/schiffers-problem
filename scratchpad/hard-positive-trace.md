# Prescribed finite prefixes for Neumann walls: containment and exact separation

Fix \(k>0\), \(N\ge2\), and any incident directions \(d_1,d_2,\ldots\)
dense in a nonempty open aperture of the direction sphere. No randomness,
frequency sweep, shape derivative, or change of boundary condition is used.

1. At **every** fixed admissible hard obstacle \(D\), a finite prefix
   forces **every** matching hard rival to lie inside \(\bar D\).
   Each boundary component of \(D\) is either shared in full or globally
   analytic and separated from the rival by a reference-dependent positive
   distance. If every component has one nonanalytic point, the prefix
   identifies \(D\) among **all** hard obstacles.
2. At every admissible \(C^2\) hard obstacle, a finite prefix
   is injective on a whole \(C^2\) shape neighborhood: it separates
   **every pair** in that neighborhood, not merely \(D\) from nearby
   competitors. The reference need not be analytic.
3. On **any compact family** of such obstacles in the \(C^2\) shape
   topology, one finite prefix is exactly injective on the entire family.
   The prefix may depend on the family, \(k\), and the sequence.
4. In particular, take any fixed admissible hard reference. If distinct
   rivals agree with progressively longer prefixes, they escape every
   compact admissible \(C^2\) shape family. In fact they eventually have
   boundary reach less than any prescribed \(\rho>0\) (details below).
   Neither statement gives a uniform finite prefix for unrestricted
   rivals. In the plane any infinite sequence of distinct angles works:
   its accumulation point suffices in the analytic argument.

All obstacles here are bounded regular open solids with compact \(C^2\)
boundary and connected exterior. Disconnected solids and handles are
allowed, sealed exterior cavities are not. The rival has the same known
Neumann condition. No reach restriction enters the containment statement.
The [localized resolvent test](hard-inward-resolvent.md) also excludes
every distinct convex rival after a finite prefix, without a reach bound.

The proof is based on making the *total Neumann trace* approximately
constant using finitely many **separately measured** plane waves. Their
linear combination is just a test: equal data for the individual waves
imply equal data for this same combination. It is not a new measurement.

## 1. Synthesize a positive trace at any fixed frequency

Write \(\Gamma=\partial D\) and \(u_d\) for the physical total field. In
fact \(\{u_{d_j}|_\Gamma\}\) has complex linear span uniformly dense in
\(C(\Gamma)\). For the proof only approximation of the constant 1 is
needed. Here is a duality proof that works also at interior resonances.

Let \(\mu\) be a finite complex boundary measure annihilating these
traces, with bilinear integration. Its pairing against \(u_d\) is real
analytic in \(d\): solve the fixed exterior problem for the analytic
incident forcing and use local boundary \(W^{2,p}\) estimates with
finite \(p>N\). It vanishes on the open aperture and hence on the
connected sphere. In dimension two one instead uses the one-variable
identity theorem at an accumulation angle.

For the outgoing Neumann Green kernel form
\[
                   w(y)=\int_\Gamma G_D(x,y)\,d\mu(x),\quad y\in E_D .
\]
This is an outgoing Helmholtz field on the **open** exterior. On compact
sets of source points separated from the wall, \(G_D\) and its source
derivatives are continuous up to \(\Gamma\) in \(x\). By symmetry and
mixed reciprocity the far field of \(w\) is a nonzero dimensional
constant times \(\int_\Gamma u_{-\hat y}\,d\mu=0\). For the boundary
limit in this identity use a sphere enclosing \(D\): the smooth,
separated kernel and its sphere derivatives are uniformly continuous
in the target up to the wall, so its outgoing sphere representation
passes through the boundary integration. See the [boundary probe
proof](incidence-continuation.md). Rellich and connectedness give \(w=0\).
We have not asserted that a measure has an \(H^{-1/2}\) Neumann trace.

Consequently \(\mu\) annihilates the trace of the outgoing homogeneous-
Neumann solution of \((-\Delta-k^2)v=f\) for every smooth exterior
volume source compactly supported away from the wall: use the Green
representation, Fubini, and \(w=0\). This remains true for \(L^p\)
sources supported in a fixed enclosing ball, up to the wall. Indeed,
at the fixed geometry the outgoing variational inverse on a truncating
ball bounds the \(H^1\) norm; local homogeneous Neumann \(W^{2,p}\)
estimates and Sobolev bootstrapping bound the continuous trace by the
source \(L^p\) norm (choose \(p>\max(N,2)\)). Approximate the source
in \(L^p\) by smooth functions avoiding the wall. The norm here is for
fixed geometry, not uniform over all obstacles.

In particular take a compactly supported smooth \(v\) equal to 1 near
all of \(\bar D\), and put \(f=(-\Delta-k^2)v\) in \(E_D\). Direct
uniqueness makes \(v\) the outgoing solution with this forcing. Thus
\(\int_\Gamma1\,d\mu=0\). By Hahn-Banach and the Riesz representation
theorem, 1 belongs to the uniform closure of the span. For the full
density claim one may replace 1 by smooth graph-coordinate traces:
in a chart \(x_N=g(y)+t\) use a compactly supported graph datum \(\phi(y)\)
and prescribe the vertical derivative at zero as
\(\nabla g\cdot\nabla\phi/(1+|\nabla g|^2)\). Lifting this Lipschitz jet
as in the [same boundary probe](incidence-continuation.md) supplies a
compactly supported \(W^{2,p}\) test with zero Neumann trace and that
value. A partition of unity and uniform approximation give \(C(\Gamma)\).

Select a finite prefix and fixed complex weights with
\[
                U_D=\sum_{j\le m}c_j u_{d_j},\qquad
                \|U_D-1\|_{C(\Gamma)}<1/4.                       \tag{1}
\]
In particular its real part is positive throughout a closed exterior
collar of the true wall. Only this last strict sign is used below.

## 2. Bulk normal probes plus the positive collar exclude all protrusions

Choose \(\delta>0\) smaller than the reference tubular radius so that
\(\Re U_D>1/2\) in the whole outer \(\delta\)-collar. The exterior
of \(\bar D_\delta=\{x:\operatorname{dist}(x,\bar D)\le\delta\}\)
is connected: sliding the reference walls along their disjoint
normal tubes gives an ambient homeomorphism to the offset solid.
The [first column](hard-support.md) already bounds all competitors by
a common ball \(B_R\); choose it with clearance. On the compact set
\[
 \{(x,n):x\in\bar B_R,\ \operatorname{dist}(x,\bar D)\ge\delta,\ |n|=1\}
\]
each pair admits a sequence direction with \(n\cdot\nabla u_d(x)\ne0\).
Indeed this is the far field at \(-d\) of an exterior point dipole
(up to a nonzero constant), and cannot vanish identically by Rellich
and the dipole singularity. Directional analyticity applies as in
section 1. By continuity the inequality holds on a neighborhood of
the pair, so **finitely many directions from the prescribed sequence**
cover all the pairs. Enlarge the prefix to include them.

If a matching rival \(K\) extends beyond \(\bar D_\delta\), a path
from infinity in the connected complement of \(\bar D_\delta\) reaches
the interior of \(K\).
At first contact with \(\bar K\), the exterior side is accessible from
the unbounded common exterior \(G\), and the point is strictly outside
the offset. All measured normal derivatives there must vanish for the
rival's normal, contradicting the finite cover. Thus \(\bar K\subset
\bar D_\delta\), and the entire exterior of the offset is in \(G\).
Now the whole of \(E_D\setminus G\) is in the closed outer collar,
including hidden joint pockets. Importantly, a wall facing a hidden
pocket need not have zero flux for the reference field. Do **not**
integrate on \(K\setminus\bar D\). Instead let \(\eta\) be a compact
cutoff equal to one on a ball strictly enclosing both solids. On
\(E_D\), the usual weak identity with test \(\eta\) holds. On \(G\)
it holds as well: first cut off at distance \(\epsilon\) from the union
of the two closed solids. At almost every point of the transition layer,
the cutoff gradient is a scalar of order \(1/\epsilon\) times the normal
at a nearest point of **one of the two individual smooth walls**. In
\(G\) we can use that wall's *own* field for the normal derivative,
since the two fields and gradients agree there. Uniform continuity up
to its own wall and the zero Neumann trace bound the normal derivative
by \(o(1)\). The layer volume is \(O(\epsilon)\) from the two original
tubes, so the cutoff error vanishes. This establishes the identity on
\(G\) without any flux assertion at pocket-facing interfaces inside
\(E_D\setminus G\). Subtract the identities; the two outer cutoff
terms cancel, giving
\[
                           k^2\int_{E_D\setminus G} U_D=0.
\]
A protrusion would give this set positive volume, contrary to the
strict real sign everywhere in it. We obtain
\(\bar K\subset\bar D\), for every rival at this one finite prefix.
Either step alone would not suffice: a compact cover off the wall
misses thin protrusions; positivity near the wall misses distant ones.

## 3. Which components can actually change?

The [tangential boundary probe](incidence-continuation.md) says that
for every unit tangent \(v\) at every \(p\in\Gamma\), the function
\(d\mapsto v\cdot\nabla u_d(p)\) is analytic and nonidentically zero.
Compactness of the unit tangent bundle supplies finitely many more
prescribed directions whose real and imaginary gradients span the
tangent space **at every point**. For the nested rival the fields agree
in all of \(E_D\). A contact now propagates over the entire connected
reference component: the common tangent gradient flows preserve both
walls and span the larger one. The [contact proof and Osgood modulus
for \(C^2\) walls](hard-components.md) justify flow uniqueness; a
merely Hoelder modulus would not suffice. A component with no contact
is in the rival's open exterior. The same spanning gradients there
extend analytically and their successive local flows parametrize the
wall analytically near every point. Only globally analytic components
can therefore go unshared. If all are shared, the rival's connected
exterior cannot cross their union into \(D\), so \(K=D\).

There is also a **common inner clearance** for every replacement,
not just a positive distance individually. On a globally analytic
component \(\Sigma\), in a local tangent frame at \(p\) consider the
real jets
\[
          \big(\nabla_\Sigma v(p),\,\partial_\nu^2 v(p)\big),
          \qquad v=\Re u_{d_j}\ \hbox{or}\ \Im u_{d_j}.
\]
They span \(\mathbb R^N\). Otherwise a nonzero real linear functional
on these jets kills the complex jets for all incidences by analyticity.
Apply it in the wall variable of the outgoing Neumann Green function:
its far field vanishes, and hence it annihilates the same jet for every
solution with smooth volume forcing away from the wall, just as in
section 1. Second wall derivatives are legitimate here: the source is
separated and this patch is analytic. A local analytic Cauchy solution
at the noncharacteristic wall may be prescribed any analytic trace
\(\phi\) and normal derivative zero. Trace 1 gives tangential gradient
zero and \(\partial_\nu^2 v=-k^2\) by Helmholtz; local coordinate
traces supply a tangent basis. Cut off such a solution with a smooth
cutoff equal to one near \(p\), constant in the normal coordinate at
the wall and supported in the analytic chart. Its exterior forcing
vanishes on a ball about \(p\). Approximate this forcing in \(L^p\)
(here the Lebesgue exponent can be any finite number \(>N\)) by
smooth sources away from all walls, still zero in a smaller ball
about the marked point. Convergence of the fields in \(H^1\) and
homogeneous smooth-boundary estimates in that ball give convergence
also of the two-jets at the mark. The annihilating functional therefore
kills every prescribed test jet, a contradiction.

Select a basis in each of finitely many patches of the compact
\(\Sigma\), adding its directions to the prefix. Its fields extend to
a common analytic collar by homogeneous analytic boundary regularity.
At \(p+t\nu(p)\), write their gradient rows in the basis of tangents at
\(p\) and \(\nu(p)\), **dividing the last column by \(t\)**. At \(t=0\)
these rows extend continuously as the jets just proved to span. Thus
on a fixed two-sided collar the ordinary gradients span ambient space
whenever \(t\ne0\). If a rival does not share \(\Sigma\), start at it
in the rival fluid and follow an inward normal to any alleged point
of rival material within that collar. At the *first* hit the physical
rival fields are the indicated continuations along this very segment.
Full rank contradicts the common Neumann normal. Taking the minimum
over the finitely many analytic components, and shrinking the disjoint
tubes if necessary, gives a single clearance for all replacements.

Even deleting an entire filled component without replacing any of
it can be excluded with a further finite prefix. On its fixed bounded
side the fields of the rival would be genuine Neumann eigenfunctions
with eigenvalue \(k^2\), since the whole wall is exposed from the
reference exterior. Their complex restrictions are independent:
any linear dependence continues through the rival's connected
exterior, but at infinity distinct incident exponentials cannot sum
to a decaying function (average the squared sum along a ray with
distinct projected frequencies). Take more distinct directions than
the finite Neumann multiplicity on each fixed filled component, using
zero if it is not an eigenvalue. This counts modes in the *original
smooth component*, never on an irregular unknown shell.

## 4. Why the sign proves local *pairwise* injectivity

For shapes near \(D\), use a collar with a fixed smooth transverse
direction and \(C^2\) graph coordinates. Their exterior fields for the
fixed finite sum have \(\Re U>1/2\) in a common sufficiently narrow
collar, **on their own exterior sides**. One way to see this is to
extend the boundary displacements to small ambient diffeomorphisms
which are identity near an enclosing sphere. Pull back on the fixed
domain with the exact outgoing boundary operator there. Operator-norm
convergence of the variational problems and invertibility give \(H^1\)
convergence. On uniformly \(C^{1,1}\) boundary charts the homogeneous
Neumann estimates for the *physical total*, by finite \(W^{2,p}\)
bootstrap on successively smaller charts, give uniform local
\(C^{1,\alpha}\) bounds for some \(\alpha>0\). This gives uniform value
convergence to the reference after identification and proves the strict
sign. No continuation through a merely \(C^2\) wall is involved.

For two such graph obstacles \(D_1,D_2\), the exterior above their
componentwise maximum graph is connected: interpolation in collar
height takes the reference to that graph by a homeomorphism fixed at
the ends of the collar. It is exactly the unbounded common exterior
\(G\). Each difference strip is in the positive collar of the locally
smaller obstacle. If the two sets differ, at least one side contains
a nonempty bounded component \(\Omega\) of \(E_i\setminus\bar G\).
Equality of the measured patterns gives equality of \(U_1,U_2\) in
\(G\). The field \(U_i\) then has zero normal flux on both sides of
the strip, and testing Helmholtz with the constant gives
\[
                              k^2\int_\Omega U_i=0.
\]
Use the [wall-collar cutoff argument](angular-obstruction.md) at seams:
the nearest true-wall normal flux tends uniformly to zero and the
cutoff layer has volume \(O(\epsilon)\). The other wall is locally an
ordinary exposed patch away from the first one. No uniform lower bound
on the strip volume, cone angle or Neumann eigenvalue is used. The
positive real part throughout \(\Omega\) contradicts the identity.

For a compact family take finitely many such open shape neighborhoods;
use the largest prefix. Pairs not in a common neighborhood form a
compact subset of the square of the family **disjoint from the
diagonal**. For each such pair, some direction of the sequence
separates it, by the full-incidence inverse theorem and analyticity.
Continuity of the forward problem provides an open separating pair
neighborhood. A finite subcover gives the rest of the finite prefix.
Just covering separated pairs would not have handled the diagonal.
This is exact identifiability, not an explicit upper bound on \(m\) or
a noise estimate. Compare [finite-wave approximate Hausdorff uniqueness](https://doi.org/10.1137/S0036139996304573).

## 5. A geometric escape condition for unrestricted hard rivals

For every fixed admissible \(D\) and \(\rho>0\) some finite prefix
identifies it against **all admissible hard rivals whose boundary has
reach at least \(\rho\)**. Reach is the two-sided unique-nearest-point
radius of the complete boundary, not a curvature bound alone. No
diameter or component count is assumed for the rivals. The theorem
does not say that a reference needs that reach. Its own compact
embedded \(C^2\) wall has some positive, possibly smaller, reach.

Suppose otherwise and select distinct-from-\(D\) rivals \(D_n\) for
the first \(n\) waves. The [first-pattern support bound](hard-support.md)
confines all in one fixed ball, irrespective of reach. After reducing
the reach lower bound to include \(D\), the uniformly two-sided
rolling-ball geometry gives compactness in \(C^1\) graph charts, with
uniform \(C^{1,1}\) bounds and a \(C^{1,1}\) limit. Here are details of
the compactness being used. Extract uniformly convergent signed
distances on compact sets (negative inside) by equicontinuity. Their
zero sets converge in Hausdorff distance: limits of boundary points
have zero value and any zero of the uniform limit has distance tending
to zero from the boundaries. On the tube of radii \(<\rho/2\), the
signed distances have uniformly Lipschitz gradients, by normal
coordinates: the principal curvatures are bounded by \(1/\rho\),
and at signed height \(t\) the tangential Hessian eigenvalues are
\(\kappa_i/(1+t\kappa_i)\), up to orientation convention. In a small
ball at any limiting zero this gives local \(C^1\) convergence after
extraction, including \(|\nabla s|=1\) there. Finitely many such
balls cover the compact limiting wall. Thus zero is a regular level;
on a fixed transverse collar the eventually single graphs converge in
\(C^1\) with uniformly bounded Lipschitz first derivatives. Away from
it the signs stabilize. The collar height maps give ambient
homeomorphisms, so the limit has connected exterior. A nonempty
sequence cannot collapse to the empty set since its boundary points
have a convergent subsequence in the common ball.

Truncated variational convergence uses only the \(C^1\)-small
bi-Lipschitz identifications. The uniform boundary estimates used in
section 4 still hold, because the physical chart \(C^{1,1}\) constants
are bounded. Thus the limit has the same columns as \(D\) throughout
the sequence, hence for every incidence. Full-incidence Neumann
uniqueness holds also for this \(C^{1,1}\) limit. To recall the relevant
argument, the full plane-wave columns, Rellich, mixed reciprocity and
symmetry identify the two outgoing Green kernels on \(G\times G\).
A distinct solid has an exposed patch in the other's exterior. A fixed
pole anywhere in a small exterior half-ball at that patch gives zero
wall normal derivative there for the other kernel, by comparison from
\(G\). At a fixed point \(p\) on the patch let the pole tend to \(p\)
along the exterior normal. The other kernel's free normal derivative
diverges like distance to the power \(1-N\), whereas its reflected
part is smooth there since its own wall is separated. This contradicts
the zero derivative. At \(C^{1,1}\) regularity a separated-source
homogeneous-Neumann solution is \(W^{2,p}\) for finite \(p\), hence has
continuous first derivatives up to the wall.

The limit is therefore \(D\). Eventually both \(D_n\) and \(D\) are
close graphs in the *uniform* collar sense just proved, so (1) and
section 4 give exact equality, not just convergence. This final use
of the synthesized field is why compactness alone was insufficient.
Conversely, a sequence of distinct matching rivals for prefixes tending
to infinity must have reach tending to zero, not just a small liminf.

## Controls and limits

`hard_trace_control.py` compares a sum of individual physical disk
solutions with the rotational mode filter for the same sum. The positive
trace at a large electrical radius is not a low-frequency approximation.
At \(ka=12\) the discrete average of 16 incidences, normalized to have
wall mean 1, had minimum sampled real trace 0.93339. The direct sum and
the Wronskian mode filter agreed within \(9\cdot10^{-15}\). Dropping to
one of those columns with the same normalization gave negative values.
The divided gradient frames kept rank on all tested offsets on both sides;
the undivided normal derivatives vanish on the wall. The script also
checks \(ka=j'_{3,3}\), an interior Neumann resonance. These samples
illustrate, not certify, the analytic argument.

For the negative control take an annulus \((a,a+h)\), \(0<h<1\), at
\(k=1\) in angular order \(\ell=3\). Its lowest radial Neumann eigenvalue
is strictly between \(\ell^2/(a+h)^2\) and \(\ell^2/a^2\): use the
angular potential in the Rayleigh quotient for the lower bound and
the constant radial trial for the upper bound. It varies continuously
in \(a\) by scaling the radial interval to a fixed one. At \(a=\ell-h\)
it is above 1 and at \(a=\ell\) below 1. Thus arbitrarily thin annuli
have a real doublet at exactly 1. The script locates three by Bessel
derivatives and checks their endpoint Neumann traces by independently
integrating the radial ODE. These are not equal-data plane-wave rivals:
thinness alone does not prove the physical-field contradiction.

**Worked:** measure-duality gives uniform trace approximation at any
positive frequency, even an interior resonance. The positive test
persists for both members of a nearby pair; it does not require the rival
or the limiting shape to be analytic. **What failed:** an exterior
collar need not contain the fluid accessible inside a distant rival, and
uniform diameter does not imply uniform reach. The number of directions
may grow as the reach cutoff shrinks. The proof does not settle any
universally prescribed finite tuple or the one-wave problem.
