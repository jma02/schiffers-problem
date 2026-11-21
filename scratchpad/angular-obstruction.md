# A one-plane-wave obstruction, for either boundary condition

**Claim.** Two obstacles of the class in the PDF, invariant under rotations
about the **same** axis in 3D, are distinguished by one plane wave not parallel
to that axis, at any \(k>0\). There is no convexity, size or connected-obstacle
assumption. This is a statement *within the specified class*: the competing
obstacle is not allowed to have an arbitrary different axis.

In fact only a **component of the discrepancy** has to be rotationally
invariant. The proof below gives this stronger exclusion. The Dirichlet
common-axis result in 3D is already in Borges and Lai, Theorem 1,
[doi:10.1088/1361-6420/abac9b](https://doi.org/10.1088/1361-6420/abac9b).
The argument here uses angular energy and also works for Neumann. It does
not invoke finite multiplicity of a Neumann eigenvalue on a rough domain.

## 1. Where a discrepancy would live

Write \(E_j=\mathbb R^N\setminus\overline{D_j}\) and let \(G\) be the
**unbounded component** of \(E_1\cap E_2\), not necessarily the whole
intersection. Equality of the far fields for the one specified incidence
implies \(u_1=u_2\) on \(G\), by Rellich and unique continuation; here \(u_j\)
are the *total* fields. If the obstacles differ, after interchanging indices
there is a ball in \(D_1\setminus\overline{D_2}\) (the obstacles are regular
open). Let \(\Omega\) be a nonempty connected component of
\(E_2\setminus\overline G\). It is bounded and \(u=u_2\) is defined inside it.

Inside \(E_2\), every point of \(\partial\Omega\) lies on a smooth patch of
\(\partial D_1\) with \(G\) on the exterior side. Indeed a small boundary
chart avoiding \(\overline{D_2}\) has connected exterior half, and this half
meets \(G\), hence belongs to \(G\). The interior half belongs to \(\Omega\).
Thus \(u\) satisfies the homogeneous boundary condition there, by equality
with \(u_1\) from the \(G\) side. The rest of \(\partial\Omega\) is on
\(\partial D_2\). This description does **not** assert that the two kinds
of patches meet in a Lipschitz boundary.

## 2. The energy identity actually needed

Put
\[
 a(f,g)=\int_\Omega \nabla f\cdot\overline{\nabla g}-k^2 f\bar g .
\]
The exterior solution and its first derivatives are bounded and continuous
up to the obstacle on bounded sets (local elliptic boundary regularity on
the original \(C^2\) boundary).

- **Dirichlet:** \(u=0\) continuously on \(\partial\Omega\), so
  \(u\in H^1_0(\Omega)\). For instance, truncate the real and imaginary
  parts at height \(\delta\) towards zero: the truncated functions have
  compact support inside \(\Omega\) and converge in \(H^1\). The weak
  interior equation then gives \(a(u,v)=0\) for all \(v\in H^1_0(\Omega)\).
- **Neumann:** \(a(u,v)=0\) for bounded \(C^1\) tests with bounded gradient
  continuous up to the boundary from inside; this smaller test class suffices.
  To see this without a regularity assumption on the seam, first test with
  \(\chi_\epsilon v\), where \(\chi_\epsilon\) is zero within distance
  \(\epsilon\) of \(\overline{D_2}\), one beyond \(2\epsilon\), and a smooth
  function of the exterior normal distance \(t\) in between. Away from
  \(\overline{D_2}\) integration by parts is local on the smooth patches
  above and the normal term vanishes. The extra volume term is bounded by
  \[
   C\|v\|_\infty\,\epsilon^{-1}
      |\{0<t<2\epsilon\}|\,
      \sup_{0<t<2\epsilon}|\partial_t u|=o(1).
  \]
  Indeed the compact \(C^2\) boundary has a tubular collar of volume
  \(O(\epsilon)\), and \(\partial_tu\) tends uniformly to the zero Neumann
  trace there. Dominated convergence gives the identity. Only the original
  obstacle, not the discrepancy, needs a tubular collar.

## 3. A symmetric discrepancy cannot contain high angular modes

Suppose this \(\Omega\) is invariant under the full circle \(R_\alpha\)
rotating the first two coordinates about an origin on the axis, fixing the
other \(N-2\) coordinates. Write \(\rho=(x_1^2+x_2^2)^{1/2}\),
\(R=\sup_\Omega\rho<\infty\), and
\[
 T=-x_2\partial_{x_1}+x_1\partial_{x_2},\qquad
 v_n(x)=P_n u(x)=\frac1{2\pi}\int_0^{2\pi}e^{-in\alpha}u(R_\alpha x)\,d\alpha .
\]
Then \(v_n(R_\beta x)=e^{in\beta}v_n(x)\), so \(Tv_n=in v_n\).
The projections have bounded continuous first derivatives up to the boundary
from inside and in the Dirichlet case vanish on \(\partial\Omega\).
Consequently \(a(u,v_n)=0\) by step 2. Rotation invariance of the volume
and gradient forms gives \(a(P_n u,v_n)=a(u,v_n)\): change variables by
\(R_\alpha\) and use the character of \(v_n\) in the second argument. Hence
\[
  0=a(v_n,v_n)\ \ge\
       \big(n^2/R^2-k^2\big)\int_\Omega |v_n|^2 ,
\]
using \(|Tv_n|\le \rho|\nabla v_n|\). Every mode with \(|n|>kR\) is zero.
This is an **exact cutoff**, not the smallness of a Bessel tail in a numerical
expansion.

## 4. Export the local cutoff to infinity

There is a subtlety: \(E_2\) itself need not be rotation invariant. One
cannot just continue \(P_nu\) along an arbitrary path through \(E_2\).
Instead put \(M=\lfloor kR\rfloor\) and \(Q(s)=\prod_{n=-M}^{M}(s-in)\).
On every rotation orbit in \(\Omega\) the Fourier series of \(u\) has only
orders \(-M,\ldots,M\). Therefore **the local differential expression**
\(Q(T)u\) vanishes on \(\Omega\). It is real analytic on all of the connected
set \(E_2\), since \(u\) is analytic there and \(T\) has polynomial
coefficients. Thus \(Q(T)u=0\) on \(E_2\).

Outside a sufficiently large ball centred on the axis, full rotation orbits
are again in \(E_2\). There \(Q(in)P_nu=0\) by integration by parts around
the circle. For any \(n>M\) this gives \(P_n u^i=-P_n u^s\) outside the
ball. The left side is an **entire** Helmholtz solution, the right side is
**outgoing** (the uniform radiation condition is preserved by the rotation
average). An entire outgoing solution is zero: Green's identity on balls
gives zero imaginary boundary flux and hence zero far field, then Rellich
and unique continuation apply.

But \(P_n u^i\) is not zero. If \(d_\perp=(d_1,d_2)\ne0\), the azimuthal
dependence of the incident wave at fixed remaining coordinates is, up to
a nonzero constant and a shift of angle,
\(\exp(it\cos\theta)\), \(t=k\rho|d_\perp|\). Its \(n\)-th coefficient for
\(n\ge0\) starts with \((it/2)^n/n!+O(t^{n+2})\) near \(t=0\). This is the
contradiction. If \(d_\perp=0\), this last step genuinely fails.

In particular, when **both obstacles** have the specified symmetry, so do
\(G\) and \(E_2\setminus\overline G\); each of its components is invariant
because a rotation orbit is connected. Steps 1-4 prove the claim. The same
proof works in any \(N\ge2\) for this action by rotations in a two-plane.
It also rules out, for example, hiding a separate ball as an additional
component of an otherwise asymmetric configuration when the ball is itself
a discrepancy component.

**Unresolved step for Problem 1:** on a general discrepancy a rotation can
take \(x\) outside the discrepancy or even outside \(E_2\). Even when the
field is entire so that the average makes sense, it need not preserve the
boundary condition. There is then no reason for \(a(P_nu,P_nu)=0\).
Experiment 2 in the README exhibits this failure for arbitrarily small
smooth deformations of a sphere.
