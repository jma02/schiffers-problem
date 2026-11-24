# Polynomial images of pockets and the angular density of a returning wave

Let \(W\) be **one bounded component** of \(\{|R(q)|<1\}\) for a
nonconstant rational \(R\), with regular unit level and
\(|R(\infty)|\ne1\). Let \(F\) be a nonconstant polynomial univalent
with nonzero derivative on a neighbourhood of \(\bar W\). Set
\(\Omega=F(W)\). Only this component must embed. The other components
can map anywhere; the background obstacle is not mapped or restricted.

Suppose \(\Omega\) lies in the connected exterior of a bounded planar
\(C^2\) soft obstacle, and the total field of
\[
             I_\mu(x)=\int_{S^1} e^{ikx\cdot d}\,d\mu(d),\qquad k>0,
\]
with a finite complex Borel measure has restriction in \(H^1_0(\Omega)\).
Then \(\mu=g\,d\theta/(2\pi)\), and, identifying \(d=e^{i\theta}\),
the density extends holomorphically to \(\mathbb C^*\) with
\[
                   |g(\xi)|\le C\exp(B(|\xi|+|\xi|^{-1})).          \tag{1}
\]
Equivalently its two-sided Fourier coefficients are bounded by
\(C'B'^{|j|}/|j|!\). In particular a traveling plane, any singular
measure, and **any nonzero illumination supported in a proper closed
angular subset** are impossible. Even an everywhere positive analytic
Poisson density with coefficients \(r^{|j|}\), \(0<r<1\), is excluded.
This is necessary, not sufficient. The wall may touch the actual
obstacle. The result concerns an *interior fluid pocket*, not data
from a conformally transformed scattering experiment.

The [individual-lobe proof](soft-lemniscate-pocket-growth.md) obtained
zero exponential type for fixed-coordinate slices on a physical growth
ray when \(F\) is the identity. The following triangle estimate gives
finite type of order **one half**, also after a polynomial image. It
does not require the reflected coordinate to converge at a particular
algebraic rate. A [non-lemniscate exact-doublet example](soft-mapped-cassini-doublet.md)
keeps the result from being just a different parametrisation.

## A Volterra inverse with a length-product bound

On a compact parameter interval \([0,T]\) let \(Z,H\) be two complex
piecewise \(C^1\) paths of lengths \(L_Z,L_H\), allowing stationary
points and winding. Put \(\kappa=k^2/4\),
\(J(X,Y)=\sum_{l\ge0}(-\kappa XY)^l/(l!)^2\). With the superscript
indicating the integration path, define
\[
 P_b^Z f(x)=f(x)+\int_0^x J_1(Z(x)-Z(s),b)\, f(s)\,dZ(s).
\]
For constant \(b\), \(P_b^Z=\exp(-\kappa b N_Z)\),
\(N_Z f(x)=\int_0^x f\,dZ\), by expanding both series on this
finite interval. Hence \(P_{-b}^Z\) is the exact inverse. The bound
\[
          \|P_{\pm b}^Z\|_{\infty\to\infty}
              \le\sum_{l\ge0}\frac{(\kappa |b| L_Z)^l}{(l!)^2}
              \le e^{2\sqrt{\kappa |b|L_Z}}                         \tag{2}
\]
uses the triangular integration length as well as the exponential
series factorial. This identity alone does not invert a variable shift.

For the moving shift \(g(x)=P_{H(x)-h}^Z f(x)\), with the parameter
frozen at the output \(x\), put \(u=P_{H(0)-h}^Z f\) and
\(V(x,y)=P_{H(y)-H(0)}^Z u(x)\). Constant-shift composition at each
endpoint gives \(V(x,x)=g(x)\), \(V(0,y)=u(0)\), \(V(x,0)=u(x)\).
The exponential series gives the mixed equation
\[
          V_{xy}=-\kappa Z'(x)H'(y)V .
\]
This may equivalently be used in integrated form for continuous
input. **First solve only on \(0\le x\le y\le T\)**. Integrating
over \([0,x]\times[x,y]\) yields the equation
\[
 V(x,y)=g(x)-\kappa\int_0^x dZ(s)\int_x^y dH(t)\, V(s,t).
\]
Every sampled point obeys \(s\le t\), so the iteration stays in the
triangle. At iterate \(l\) the \(Z\)-times are ordered and the
\(H\)-times are independently ordered (the extra cross constraints
only shrink the absolute bound). Hence its operator norm is at most
\((\kappa L_Z L_H)^l/(l!)^2\). This controls the **top edge**
\(V(x,T)\) by \(e^{2\sqrt{\kappa L_ZL_H}}\|g\|_\infty\).

Now integrate on \([0,x]\times[y,T]\), using the known top and
constant left edges. The full rectangle equation is
\[
 V(x,y)=V(x,T)+\kappa\int_0^x dZ(s)\int_y^T dH(t)\,V(s,t).
\]
Solve this second equation on **all of \([0,T]^2\)**, not only on
the triangle. The \(H\)-times now order in the other direction but
give the same factorial. Equivalently apply the iterates to the
already defined continuous \(V\); the remainder norm goes to zero
on the entire square. Reaching \(y=0\) and undoing (2) gives
\[
 \|f\|_\infty\le
 \exp\{4\sqrt{\kappa L_ZL_H}+2\sqrt{\kappa |H(0)-h|L_Z}\}
       \|g\|_\infty.                                                \tag{3}
\]
Interchange \(Z,H\) for the other moving shift. A forward moving
shift costs at most \(e^{2\sqrt{\kappa L_Z\sup|H-h|}}\) by the
series at each fixed output. Ordinary Volterra uniqueness gives
existence and uniqueness on compact intervals. The estimates use no
positivity of the kernel, monotonicity of the paths, global inverse
map, or permission to commute a variable coefficient past an integral.

## Transport the image mode, not a conformally pulled-back Helmholtz equation

Take a real point \(a\in\Omega\) off a finite exceptional set.
Use the [paired root construction and return equations (4)-(5)](soft-lemniscate-pocket-growth.md)
on the splitting surface for \(R(q_i)=t,\ R^*(b_j)=1/t\), but put
\[
                      Z_i=F(q_i),\qquad H_j=F^*(b_j)
\]
in **all physical kernels**. A star conjugates coefficients. At
\(|t|=1\) use the conjugate pairs on the selected wall. This solves
the ordinary physical mixed Helmholtz equation in \(z,w\); in
parameter variables the forms are \(dZ_i,dH_j\), not \(dq_i,db_j\).
The wall is regular analytic, hence every interior Dirichlet mode
extends over a thin collar. Its interior Green representation on a
slightly enlarged pocket supplies the fixed-anchor slices when
the moving physical coordinate is in the closed pocket.

For precision put \(j(t)=1/\bar t\) on the sphere and delete the
base set
\[
 T=\{0,\infty,R(\infty),j(R(\infty))\}
        \cup {\rm CritVal}(R)\cup j({\rm CritVal}(R)).
\]
All unit values are ordinary. On the connected normal joint
splitting cover over the resulting punctured sphere every \(Z_i,H_l\)
is finite holomorphic. Possible coincidences of two *image* values
and zeros of \(F'\) introduce **no** singular kernel: the chart is
on this cover, not on the image curve, and the equations only use
entire \(J\), its derivatives and the forms \(dZ_i,dH_l\). No inverse
of \(F\) is needed to solve them. At a unit base point \(x_0\) label
the conjugate pairs alike and let \(\mathcal I\) denote the indices
of real marks from \(\partial W\). For these indices define native
axis germs \(A_i=v(Z_i,\bar a), B_i=v(a,H_i)\) by paired real-pocket
connector paths from \(a\). Define \(P_{1,il}=P_{H_l(x)-\bar a}^{Z_i}\)
and \(P_{2,il}=P_{Z_i(x)-a}^{H_l}\), based at \(x_0\).
The value formula obtained by integrating the characteristic
Riemann formula by parts gives the ordinary germ identity
\[
               P_{1,ii}A_i+P_{2,ii}B_i=C_i,\qquad i\in\mathcal I .
\]
Indeed the coefficient on each endpoint value is one; the two
history kernels are \(J_1(Z_i(x)-Z_i(s),H_i(x)-\bar a)\,dZ_i(s)\)
and \(J_2(Z_i(x)-a,H_i(x)-H_i(s))\,dH_i(s)\).
The value of the physical field on the real wall is zero. The
corner \(v(a,\bar a)J\) and the initial connector histories supply
\(C_i\), single-valued holomorphic endpoint functions on the cover.

On an inner-sided excursion \(q_i\) from a selected mark stays
in \(W\), so \(A_i\) is supplied by the interior layers; on an
outer one the same holds for \(B_i\). At the end of an inner-sided
based loop let \(\sigma,\tau\) permute the two lists. Reindex back
to the base by the deck map. With superscript \(\ell\) for the
returned *germs*, their equations are exactly
\[
 A_i^\ell=A_{\sigma i}+E_i,\qquad
 B_i^\ell=P_{2,\sigma i\,\tau i}^{-1}
                 \bigl(C_i^\ell-P_{1,\sigma i\,\tau i}A_i^\ell\bigr).
\]
Here \(\sigma i\in\mathcal I\), \(E_i\) is a regular-layer period
(the log winding adds an entire \(J\) or its source derivative
integrated on each compact source curve), and \(C_i^\ell\) is the
reindexed \(C_i\) minus the two fixed loop histories. The initially
missing edge along that loop was determined by Volterra inversion
from its supplied partner. The new \(\tau i\) need not be selected:
it occurs only in a known **polynomial coordinate** of a kernel,
never as the unknown native \(B_{\tau i}\). Interchange \(A,1,\sigma\)
with \(B,2,\tau\) on an outer-sided return. This proves closure on
one loop without any field on another lobe.

To iterate, split the history of a prior forward shift after the
loop: it is the reindexed new shift on the returned input plus its
old compact history. For a previous solve \(P u=f\) this gives the
same inverse on returned \(f\) minus the compact history of \(u\).
The loop integrands exist by induction on expression depth, since
all native inputs are continuable on that one side. Thus induction
on word length uses only finite sums, shifts, their indicated
inverses and compact endpoint histories/periods, all with known
geometric reindexings. Insert unit-circle connectors and their
reverses between consecutive sided portions of an actual path.
The same germs are retraced on cancellation. The positive source
clearance in a collar permits using the circle itself. Crucially
the extra branches of \(F^{-1}\) are **not** an additional list of
unknown native fields in these equations.

For physical primary access delete just the finite plane set
\[
  {\cal B}=\bigl({\rm CritVal}(F)\cup F(R^{-1}(T))\bigr)\cap\mathbb C .
\]
Use \(a\in\Omega\setminus\mathcal B\), and choose ordinary unit
marks also avoiding this finite image list (there are only finitely
many preimages to avoid). First reverse the native connector back
to \(a\), chosen in the image lobe apart from its selected starting
wall mark. Then follow any specified physical exterior \(z\)-path
from \(a\) off \(\mathcal B\). Lift it by \(F(q)=z\) from its native
inverse, put \(t=R(q)\), and lift the labelled roots. The tracked
\(F(q_i)\) is exactly the specified \(z\) because of inverse
uniqueness; the other labels are just the coefficients above. No
branch crosses a deleted base fibre. On each ordinary chart
\(A_i=v(Z_i,\bar a)\) transports the *fixed-anchor* physical slice,
by analytic uniqueness. The reverse native connector retrieves the
physical germ at \(a\) before the exterior comparison starts; no
unknown physical boundary crossing is imposed. Connectedness of
the physical exterior permits finite detours. Piecewise polygonal access and
straight tails can be chosen with finitely many crossings of the
level; the curves and their polynomial images are semialgebraic,
and segments lying along an arc can be avoided. All sufficiently
far tails are off this level when \(|R(\infty)|\ne1\).
The error to avoid is evaluating \(v(Z_i,H_j)\) at the end: the
returned edge is the continued slice \(v(z,\bar a)\), and it agrees
with the physical slice on the chosen exterior path by germ uniqueness.

For \(z=z_0+\lambda S,\ |\lambda|=1\), all inverse roots of the
degree \(m\) polynomial \(F\) go to infinity at rate \(S^{1/m}\).
Thus \(t\to R(\infty)\), and every \(q_i\) going to infinity has
the same order in \(S\) as the chosen \(q\), by the local degree
of \(R\) at infinity. All the \(b_j\) have finite limits because
\(R(\infty)\ne1/\overline{R(\infty)}\). On the final path the
convergent Puiseux expansions give, for **every** pair of labels,
\[
                  L_{Z_i}([S_0,S])=O(S),\qquad
                  L_{H_j}([S_0,S])=O(1).
\]
Indeed escaping \(Z_i\) have order at most \(S\) and bounded
derivative, while a nonconstant convergent finite branch has
derivative \(O(S^{-1-\delta})\) for some \(\delta>0\). Any supplied
native projection stays in the bounded lobe and tends inside it
on that side, giving a bounded supplied edge. A fixed history and
its reindexings cost \({\rm poly}(S)e^{C\sqrt S}\). Indeed in any
fixed endpoint polydisk the two kernel arguments have sizes
\(O(1+S),O(1)\); the series for \(J\) bounds it by \(e^{C\sqrt S}\)
and fixed-radius Cauchy estimates give the same for its partials.
Source-normal derivatives on compact curves are bounded combinations
of these partials; integrating fixed finite histories costs constants.
Apply (2)-(3) on the final interval
also to the reindexed equations, splitting off every compact prefix.
The inverse *along \(H\)* has the same product length and a bounded
constant-shift cost. For its forward version \(\sup|Z-a|=O(S)\)
while \(L_H=O(1)\). A finite composition only adds finitely many
constants in the exponent. This proves
\[
                  |v(z_0+\lambda S,\bar a)|\le C e^{C\sqrt S}
                                                                    \tag{4}
\]
on the specified access. The reverse slice satisfies the same
bound by interchanging conjugate coordinates (or applying (4) to
the conjugate interior mode). No constants uniform over an infinite
sequence of more complicated accesses are asserted.

## What the two edges say about the incident data

On a specified path in the physical exterior from \(a\) to a far
ray keep the other characteristic fixed at \(\bar a\). The physical
scattered single layer has cost at most \(C(1+\log S)e^{C\sqrt S}\):
the bounded factor stays clear of every source, and the primary
source logarithms have bounded angular lifts on the compact access
and straight tail. Use their continued logarithms, not principal
ones. Subtract from (4); do the same for the opposite edge. With
\(d\nu(d)=e^{ik a\cdot d}\,d\mu(d)\), the two entire functions
\[
  E_-(z)=\int e^{ik z\bar d/2}\,d\nu(d),\qquad
  E_+(w)=\int e^{ik w d/2}\,d\nu(d)
\]
therefore have \(|E_\pm|\le C e^{C\sqrt r}\) on the four rays of
the coordinate quadrants, choosing separate accesses if necessary.
Here the characteristics are displaced from \(a,\bar a\); the
physical translations are already in \(\nu\). Their *a priori*
global bounds are \(Ce^{kr/2}\). In a quadrant centred at angle
\(\theta_c\), divide by \(\exp(M\sqrt{e^{-i\theta_c}z})\) with
the root positive on the centre ray. Its real-part exponent is at
least \(M\sqrt r/2\) since the rotated angle has magnitude at most
\(\pi/4\) before taking the root. The quotient is bounded on the rays
for large \(M\), is bounded near the origin, and has growth order
at most one, strictly below the quadrant threshold two. The
Phragmen-Lindelof theorem gives the same half-order bound throughout.
Taking the maximum over four quadrants costs a finite constant.

Cauchy's estimate for the coefficient of degree \(l>0\), on a
circle of radius proportional to \(l^2\), gives
\[
     |\widehat\nu(\pm l)|\le C l!(B/l)^{2l}\le C B_1^l/l!.
\]
The last inequality uses \(l!\le l^l\). The resulting absolutely
convergent Laurent series is the density of \(\nu\), by uniqueness
of Fourier coefficients of finite measures; it obeys (1).
Removing the anchor phase multiplies this extension by
\(\exp[-ik(a/\xi+\bar a\xi)/2]\), which preserves (1).
Conversely Cauchy estimates for such a density on large and small
circles give the factorial bound, enlarging its base constant.
This proves the claimed angular restriction. The estimate on
interior slices has the correct growth scale already for a radial
disk eigenmode: at an off-centre anchor \(J_0(k\sqrt{z\bar a})\)
grows as \(e^{c\sqrt{|z|}}\) up to powers on a suitable ray. An
analytic density is not a certificate for a physical pocket.
