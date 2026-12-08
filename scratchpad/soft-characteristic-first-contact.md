# Transfer a complex wall identity to an actual first contact

Fix a bounded planar \(C^2\) Dirichlet obstacle \(D\) with connected
exterior \(E\), one \(k>0\) and one traveling incident plane. Suppose
the total field vanishes on a regular real-analytic arc in \(E\).
Write \(z=x_1+ix_2,\ w=x_1-ix_2\) for the independent complex
characteristics. Start the complex wall curve \((Z(t),H(t))\) at
\((a,\bar a)\) on that arc and analytically continue its parametrised
germ along a finite path. No global inverse is assumed. Suppose
\(Z(t),\overline{H(t)}\in E\) before the endpoint \(t_*\); at the
endpoint let \(Z(t_*)\in E,\ \overline{H(t_*)}=p\in\partial D\).
Both maps must be holomorphic at the endpoint, \(H\) nonconstant;
the endpoint may be a branch point in either projection. Paths can
be taken piecewise analytic on a curve normalization. Then:

- If \(H\) is unramified at \(t_*\), the physical wall is analytic
  at \(p\). This is a conclusion about the *actual* wall and field.
- More generally let \(m=\operatorname{ord}_{t_*}(H-\bar p)\).
  Each side of the wall at \(p\) has a convergent parametrisation
  in fractional powers of distance along the tangent, with denominator
  dividing \(m\). A \(C^\infty\) wall is analytic there even in
  this ramified case.

The variables can be interchanged. No assertion is made at a
simultaneous source hit. The zero arc can be a portion of a pocket
or simply an arc in the fluid. For the regularity assertion it
already suffices that the arc is nodal for one nontrivial real
phase of the physical field. See [all-frequency uses and the
remaining ambiguity](soft-algebraic-wall-blockers.md).

## 1. Two edges and one Dirichlet transport equation

Use the real phase \(v=\Re U\), nontrivial by continuation and the
traveling incident asymptotic. On the real exterior it is a standing
plane plus a sum of outgoing and incoming compact-source single
layers on \(\partial D\) with bounded densities. Along paths in
\(E\times E^*\), \(E^*=\{\bar y:y\in E\}\), this formula defines
holomorphic germs, by continuing the logarithm of
\((z-b)(w-\bar b)\) in the Hankel kernels at each source \(b\).
Compact prefix paths have positive clearance. The Helmholtz equation
is \(v_{zw}=-\kappa v,\ \kappa=k^2/4\); use the same symbol for its
complex germ. Put
\[
 A(z)=v(z,\bar a),\qquad B(w)=v(a,w),\qquad v_0=v(a,\bar a),
 \qquad R(X,Y)=\sum_{n\ge0}\frac{(-\kappa XY)^n}{(n!)^2}.
\]
The following characteristic formula solves the equation and has
exactly those edges (differentiate, using \(R(X,0)=R(0,Y)=1\)):
\[
 \begin{split}
 v(z,w)={}&v_0R(z-a,w-\bar a)\\
  &+\int_a^z A'(s)R(z-s,w-\bar a)\,ds
   +\int_{\bar a}^w B'(s)R(z-a,w-s)\,ds.                         \tag{1}
 \end{split}
\]
Uniqueness follows by Taylor recursion or iterating the double
integral equation. Formula (1) continues on the two edge paths
independently, with their *specified starting germs*. It does not
claim physical odd reflection through a curved wall. Compare the
[two-edge continuation on a conformal double](../Schiffer_Ansh/scratchpad/hard-rational-all-rivals.md).

Put \(\alpha(t)=A(Z(t)),\ \beta(t)=B(H(t))\). The first is known
holomorphically along the full path through \(t_*\): its other
characteristic is held at \(\bar a\) and \(Z(t_*)\) is free. The
second is initially known only on the open prefix. Insert the graph
in (1). The left side is zero by the wall identity theorem. After
differentiation the upper endpoints have coefficients **one**, giving
\[
 \beta'(t)=-\alpha'(t)+C(t)
       +\int_{t_0}^t [K_1(t,s)\alpha'(s)+K_2(t,s)\beta'(s)]\,ds . \tag{2}
\]
Here \(C=-v_0\partial_t R(Z(t)-a,H(t)-\bar a)\);
\(K_1=-\partial_t R(Z(t)-Z(s),H(t)-\bar a)\) and
\(K_2=-\partial_t R(Z(t)-a,H(t)-H(s))\). Kernels are ordinary
holomorphic functions on the parameter charts, even at a stationary
point of \(Z\) or \(H\). In a final chart integrate the known
history only up to a fixed earlier point. The remaining Volterra
equation has analytic forcing and kernel on a disk through \(t_*\);
successive ordered integrals cost \(C^j L^j/j!\) on a path of length
\(L\). Thus \(\beta\) continues as a *bounded holomorphic germ in the
endpoint parameter*. This is not an estimate for a physical
single-layer boundary value obtained by passing its sources.

## 2. Returning to the physical germ, even with winding

Write \(H(t)=\bar p+h^m\) in a regular local parameter. The preceding
continuation gives the terminal \(B(\bar p+h^m)\) as a holomorphic
function of \(h\), including zero. Reality on the physical germ gives
\(A(z)=\overline{B(\bar z)}\) initially, hence on the **conjugate
edge path** \(z=\overline{H(t)}\) with conjugate determinations.
It gives \(A(p+g^m)\) holomorphic in \(g\). Now take (1) using
*only* these conjugate paths for its two integration histories;
discard the original \(Z\)-history used to learn \(\beta\). Past a
fixed point near the tip, integrate the two short final edges in
the local parameters \(g,h\). History terms are holomorphic in the
endpoints because \(R\) is entire. The result
\[
                    {\cal V}(g,h)=v(p+g^m,\bar p+h^m)
\]
is a genuine holomorphic bidisk germ at \((0,0)\). On the incoming
physical side, take \(h=\bar g\), with the conjugate roots selected
by those paths. This is the *native* scalar field there: continuing
on a real path in \(E\) uses the two conjugate edges of (1), starts
at the physical field and agrees with the ordinary single-valued
physical solution throughout. This argument does not identify the
germ obtained on an arbitrary edge loop with the native field.

For \(m=1\) this directly gives real-analytic continuation through
\(p\). A \(C^1\) embedded curve nodal for a nonzero analytic planar
Helmholtz solution is analytic, including at a critical point: the
first homogeneous term is harmonic and has only simple angular zeros.
Use the analytic implicit function theorem in signed polar radius
and angle along the given tangent line. Details in the
[nodal marker lemma](../Schiffer_Ansh/scratchpad/nodal-marker-regularity.md).

## 3. A bounded ramified determination is enough for a smooth wall

On the real parameter diagonal \(V(g)={\cal V}(g,\bar g)\) is a
nonzero real-analytic scalar, real by continuation from an open
physical sector. It solves
\[
          \Delta_g V+k^2m^2 |g|^{2m-2} V=0,
\]
initially off the origin and then everywhere in the parameter disk.
The physical exterior near \(p\) is one side of a \(C^2\) graph.
In a small disk its punctured exterior cap is simply connected
(the boundary is two radial graphs there, by regularity).
The selected root consequently continues throughout that cap; the
solution equals the physical one by unique continuation. The two
bounding half-arcs lift to zero half-arcs of \(V\), with well-defined
limiting angles; continuity gives \(V(0)=0\). Equivalently, one
can work in polar coordinates with a continuous angle across the
exterior side of the tangent line.

The first nonzero homogeneous Taylor term of \(V\) is harmonic
(the potential term has higher order than its Laplacian). In the
parameter radius \(\rho=|g|\), division by the leading power and
angular implicit inversion give an analytic half-arc
\(g=\rho\exp(i\theta(\rho))\) along each of the two indicated rays.
After raising to the \(m\)-th power, the distance along the physical
tangent has magnitude \(s=\rho^m C(\rho)\) with \(C(0)=1\),
\(C\) real analytic. The positive \(m\)-th root of \(s\) is thus
a regular analytic parameter on each side. The physical normal
graph has a convergent power series in \(s^{1/m}\) there. Rotate
the axes to the tangent and translate \(p\) before making this
comparison. If the wall is \(C^\infty\), a first noninteger power
would violate the corresponding finite derivative, so both series
use only integer powers. Their signed Taylor coefficients coincide
by smoothness. Thus they define one ordinary real-analytic graph.
For a \(C^2\) wall alone, a term of order \(2+1/m\) is not excluded.

**Why both edges matter.** In local real coordinates take
\(k>0,\ \kappa=k^2/4,\ p=a=0\) just for this local model and set
\[
 H(z,w)=z^{5/2}\sum_{j\ge0}
   \frac{(-\kappa zw)^j\,\Gamma(7/2)}{j!\,\Gamma(7/2+j)} .
\]
It solves \(H_{zw}=-\kappa H\) on a chosen sheet. Its \(z=0\)
edge is zero by a one-sided limit, but the other edge is \(z^{5/2}\);
one regular edge of a *complex* germ does not prove two-coordinate
regularity. There is even a real local zero wall of precisely finite
regularity: take \(v(x)=\sin(kx_2)/k+\epsilon\Re H(z,\bar z)\)
on the sector containing \(0\le\arg z\le\pi\), slightly widened
at both ends. Its zero graph near the positive axis has
\(x_2=-\epsilon x_1^{5/2}+o(x_1^{5/2})\); near the negative axis
it is exactly \(x_2=0\) because the real radial factor multiplies
the purely imaginary \(e^{5\pi i/2}\). The local implicit graphs
in \(s^{1/2}\) form one \(C^2\), not \(C^3\), wall. This is a
local scalar model, not an exterior obstacle with the prescribed
incoming plane. See also the [finite-cover tip criterion](../Schiffer_Ansh/scratchpad/rough-wall-frequency-completion.md):
here bounded regular parameter data are *derived* from the free
opposite coordinate, not assumed on all continuations.
