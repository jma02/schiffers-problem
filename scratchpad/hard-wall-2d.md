# One planar hard pattern: the only surviving outer layers wind

An attempted reduction from two initial incidences to one in
[the boundary-layer argument](three-hard-waves.md) leaves a concrete
necessary condition. Fix **any** planar sound-hard obstacle \(D\) in the
PDF, \(k>0\), and one plane-wave direction \(d\). A sequence of nearby
realizations of its pattern can protrude only on a whole component with
nonzero trace winding. This excludes localized protrusions but does not
give unconditional single-pattern countability.

**Follow-up:** [counting separately by extendibility marks](two-hard-waves-2d.md)
yields unconditional single-pattern countability *without* resolving whether
the winding alternative can occur.

## The problem with one wave

The single complex total field \(u\) has two independent real parts
\(\Re u,\Im u\): a real linear relation would make a nonzero fixed-phase
component of \(e^{ikx\cdot d}\) decay uniformly at infinity. This always
lets us select a nontrivial real combination \(v\) with \(v(p)=0\) at a
specified boundary point. Thus the small nonzero crossing-angle and
no-tangential-departure arguments in steps 1-2 of `three-hard-waves.md`
already apply to **one** incidence. Every protruding part of a sufficiently
nearby matching boundary would therefore have to wrap *strictly outside
an entire boundary component*, not just part of it.

The apparent obstacle is that imposing both \(v(p)=0\) and
\(\partial_\tau v(p)=0\) costs two real constraints. If the two trace
vectors span the plane at each point, there need not be a nontrivial
combination with both constraints at any prescribed \(p\). Instead,
use the limiting angular equation and examine two different level curves.

## 1. An outside graph either escapes a zero or has a positive density

Argue by contradiction with a sequence of arbitrarily \(C^1\)-close
realizations strictly outside a fixed component \(\Gamma\). The gap over
\(\Gamma\) is now **always** in the exterior of the fixed reference, so
we use only its two real fields. If the matrix of values and arclength
derivatives
\[
  \begin{pmatrix}
    \Re u & \Im u \\
    (\Re u)' & (\Im u)'
  \end{pmatrix}
\]
were singular at any point, there would be a nontrivial real combination
with both traces zero there. The parallel-line blow-up in step 2 of
`three-hard-waves.md` excludes this sequence. Hence this matrix has
nonzero determinant everywhere on that component.

Normalize the strictly positive heights by their total integral on
\(\Gamma\). Equation (1) of [the strip note](planar-strips.md), tested
using **only the fixed reference fields**, yields a probability \(\mu\)
and for each real trace \(V\) a flux \(p_V\) with
\[
 V'\mu=p_V\,ds,\qquad p_V'=-k^2 V\mu .
\]
Some derivative of the two traces is nonzero at **each** point because
the matrix is invertible. Locally divide by that derivative to get
\(\mu=\rho\,ds\): first the flux is \(BV\), then the second identity gives
an absolutely continuous flux, and the division gives a continuous
\(\rho\). These densities agree on overlaps; \(\rho\ge0\). Moreover
\((\rho V')'=-k^2\rho V\) for both real traces.
On such a local chart differentiating
\(\rho(V_1 V_2'-V_2 V_1')=V_1p_{V_2}-V_2p_{V_1}\) gives zero.
Thus this quantity is constant around the whole circle. The Wronskian
never vanishes and \(\rho\) has total mass one, so \(\rho>0\) everywhere.
In particular **each nontrivial real combination has simple, isolated
zeros**, by invertibility of the trace matrix. It takes both signs:
integrating its flux derivative gives \(\int_\Gamma \rho V\,ds=0\).

## 2. Testing the surviving alternative at a critical point

Pick any nontrivial real combination \(V\) on \(\Gamma\). It has an
extremum \(p\) with \(V(p)\ne0,\ V'(p)=0\) (for example a positive
maximum). For the *same combination* \(v\) in space, \(\nabla v(p)=0\)
by Neumann. The trace ODE and \(\rho(p)>0\) give nondegenerate extrema:
in a conformal chart \(z=x+iy\) with wall \(y=0\), \(v_{xx}(p)=-Q(p)v(p)\),
where \(Q=k^2|\Phi'|^2\) is the reflected potential. Indeed
\((\rho V')'=-k^2\rho V\) fixes the derivative of the flux, and at
\(V'=0\) dividing the linear increment by the continuous positive
\(\rho(p)\) gives \(dV'/ds=-k^2 V(p)\). Passing to the conformal
coordinate multiplies by \(|\Phi'(p)|^2\); no derivative of the
arclength factor is needed at a critical point. The PDE then gives
\(v_{yy}(p)=0\). This does **not** by itself forbid a second Neumann
curve: the leading harmonic-polynomial argument requires \(v(p)=0\),
not just a normal second derivative equal to zero.

There is also a **phase test**. If the Wronskian is nowhere zero on a component,
\(\Im(\bar u\,\partial_\tau u)\) has strict constant sign on it. Its
integral is a phase circulation: \(u\) is nowhere zero there and its
winding number about zero is nonzero. A complex Helmholtz solution
can indeed have such winding on a Neumann circle (e.g. a vortex
illumination). For a *plane wave* there is no immediate argument forcing
zero winding on every individual obstacle component: there can be
exterior zeros carrying the opposite degree. Thus the Wronskian
alternative has **not** been contradicted by either test.

## What is proved

For a single planar hard wave, a sequence of nearby matching obstacles
can protrude only via whole boundary components on which the reference
trace has a **nowhere-zero Wronskian, nonzero winding, and a positive
common trace weight** solving the two flux equations. In particular,
if each component either has a trace zero, a Wronskian zero, or
nowhere-zero trace with zero winding, then local outer exclusion follows
already for one wave. Winding can be checked from the reference total
field without finding any candidate rival. This criterion is not a general
one-pattern countability proof, since nothing here rules out a component
with nonzero winding and nowhere-vanishing Wronskian.

**Worked:** the parallel-line test and the limiting flux condition leave
only a winding alternative for a floating, strictly outer layer.
**What failed:** treating a critical point with \(v(p)\ne0\) as a nodal
point would wrongly remove that alternative. There is no unconditional
upgrade to two hard waves in this note.
