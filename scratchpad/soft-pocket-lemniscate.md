# Rational lemniscate pockets: keep the branches instead of cutting them

Let \(R\) be a nonconstant rational function of the physical planar
coordinate \(z\). Suppose the **whole** set
\(W=\{z:|R(z)|<1\}\) is bounded and connected and \(|R|=1\) is a
regular level. A pole has modulus infinity. Holes in \(W\) are allowed.
Then no physical soft total field of a single traveling plane wave
can have zero trace on \(\partial W\) when \(W\) is in the connected
exterior \(E_D\) of the true obstacle, whether detached or attached.
The conclusion holds at every positive frequency and even for any
incident finite angular measure with a nonzero atom. There is no
restriction on the shape of \(D\).

This is a **fixed** class and is not a consequence of approximating
the wall by quadrature domains: the Schwarz capacity test can have a
strictly positive obstruction size on these very same domains. The
following argument uses opposite coordinates from the [root containment
theorem for a strictly nested rival](../Schiffer_Ansh/scratchpad/joint-exterior-winding.md).
There the root of a known outer solid would have to be occupied. Here
the *whole sublevel* lies in the fluid, even if the background sits
outside the oval or inside one of its holes.

## 1. A safe finite-valued reflection

On the real wall \(R(z)R^*(\zeta)=1\), with
\(\zeta=\bar z,\ R^*(u)=\overline{R(\bar u)}\). From a free outer
wall arc accessible in the complement of \(\bar D\) and the filled
pocket, take a smooth escaping physical path \(z\) into that
complement. Such an arc and path exist by the last-crossing argument
of the [single-valued test](soft-pocket-schwarz-capacity.md). End
with a fixed-offset straight ray \(z=z_*-i d_0 t\), where \(d_0\)
is the selected atomic direction. On the primary path \(|R(z)|>1\):
otherwise another sublevel component or a regular sublevel boundary
would be present outside the filled pocket. Avoid the poles of \(R\)
and the finitely many points for which \(1/\overline{R(z)}\) is a
critical value of \(R\), by a perturbation in the joint open fluid;
one may shift the far ray *parallel* to itself.

Lift the equation \(R(y)=1/\overline{R(z)}\) from the physical
solution \(y=z\) at the free wall. The inverse of a rational function
is a finite covering off its critical values; starting with its
regular wall germ suffices. The key is that **every** resulting
branch lies inside \(W\), since \(|R(y)|<1\). The lift therefore
cannot hit an unknown source on another sheet. At infinity the
target tends to a point of the open unit disk, since boundedness
of the entire sublevel implies \(|R(\infty)|>1\) or a pole there.
On the tail \(y\) tends to one particular finite preimage in \(W\):
use disjoint inverse neighbourhoods of the finite fibre, or local
Puiseux inversion if that value is critical.

Continue the physical kernel in \((z,\zeta)=(z,\bar y)\) along
this curve. On the compact prefix its two characteristic coordinates
avoid \(\bar D\). On the tail the reflected points stay in a single
small source-free disk. All source logarithms on the chosen sheets
are bounded in imaginary part uniformly over the compact sources
(by choosing local logs on that disk and on the far ray, after a
finite compact prefix). Thus the actual scattered layer is bounded
by \(C(1+\log t)e^{C\sqrt t}\) as in the single-valued test. The wall
identity continues from the physical arc, but the incident term
normalised by the plane in direction \(d_0\) tends to the nonzero
atomic mass, and that plane has modulus \(e^{kt/2+O(1)}\). This
contradiction proves the exclusion. A real phase with incident atoms
at \(d,-d\) works too, with both incoming and outgoing Hankel layers.
In particular [the antipodal test](soft-one-column-antipodal-gap.md)
also holds when one actual solid component belongs to this class:
its source-deletion proof only needs this scalar exclusion.

## 2. Exact carrier capacity of a Cassini oval

Fix \(0<a<1\), \(W=\{|z^2-a^2|<1\}\). This is a regular analytic
Jordan oval; each vertical slice within its two real extreme points
is one interval, by monotonicity in \(|y|\) of
\((x^2-a^2)^2+2(x^2+a^2)y^2+y^4\).
The single-valued Schwarz carrier invariant is exactly
\[
                     b(W)={\rm Cap}([-a,a])\ \ge\ 4a>0 .             \tag{1}
\]
In fact the wall germ obeys
\[
                    S(z)^2=a^2+(z^2-a^2)^{-1}=:G(z).
\]
The only poles inside are the two simple poles \(\pm a\); all zeros
are outside since \(|z^2-a^2|=a^{-2}>1\) there. The segment \([-a,a]\)
lies in \(W\). On its complement in \(W\) a global square root exists:
all closed-curve windings of \(G\) about zero are even, by the argument
principle (the two joined poles have equal winding and the exterior
zeros have zero winding). A sign fixes the single outer wall germ.
This gives the upper bound in (1).

Conversely let \(K\) be any compact interior carrier. For \(0<s<a\)
the vertical chord at \(x=s\) plus the outer boundary arc to its right
encloses only \(+a\). If the chord missed \(K\), the resulting loop
would lie on one meromorphic continuation of \(S\) from the outer
wall (work in the wall collar). The identity \(S^2=G\) holds along
that loop, where \(G\) has neither pole nor zero. Its winding is
\(-1\), impossible for a square. Use the left arc for \(-a<s<0\).
Compactness then gives \([-a,a]\subset{\rm proj}_x K\), even if
\(W\setminus K\) is disconnected. For a nonnegative smooth capacity
test \(u\ge1\) near \(K\), every one of those vertical lines has a
point with \(u\ge1\). The one-dimensional inequality
\(\int_{\mathbb R}(u^2+u_y^2)\,dy\ge2\sup_y u^2\) (apply
\(2|uu_y|\le u^2+u_y^2\) on both sides of a maximum) gives the
elementary lower bound \(4a\).

For the sharp lower bound use Steiner symmetrisation of the test
in the vertical variable: rearrange each vertical slice decreasingly
about zero. The [Steiner Polya-Szego inequality](https://cvgmt.sns.it/media/doc/paper/1713/steiner-final.pdf) does not
increase the full Dirichlet energy, and the \(L^2\) norm is unchanged.
The rearranged test is at least one on a neighbourhood of \([-a,a]\):
the original test is at least one on a fixed positive thickening of
the compact \(K\), whose projection covers that interval. Each nearby
vertical slice therefore has a uniformly positive length at level
one. Mollify with support smaller than that neighbourhood to get
smooth admissible tests for the segment without increasing the norm.
Tests of arbitrary sign can first be replaced by their positive parts
in \(H^1\). Infimising gives the reverse inequality in (1).

For an example at an **exactly double** prescribed frequency, use
\(W=\{|z^3-a^3|<1\}\) with small \(a>0\). This regular simply connected
domain tends in \(C^2\) (indeed analytically in \(a^3\) as a radial
graph) to the disk and is strictly convex. The threefold rotation
keeps the first dipole eigenvalue exactly double, by equivariant
continuity of its two-dimensional real spectral projection as in
[the earlier disk-cluster proof](soft-pocket-shadow.md). In this
case \(S^3=a^3+1/(z^3-a^3)\). Each vertical cut
\(-a/2<s<a\) encloses just the pole \(+a\) to its right and no
zeros of that function, since \(|z^3-a^3|=a^{-3}>1\) at a zero.
The same winding and slice arguments give \(b(W)\ge3a\). Nevertheless
section 1 rejects this fixed pocket. Dilation realises any chosen
positive \(k\); no assertion that the inhomogeneous capacity scales
linearly under dilation is required (the projection argument remains
strictly positive).

## 3. A capacity cost even when the number of sheets can increase

The rational proof also has a length-area generalisation that does
not require a finite Puiseux end. The precise hypotheses matter.
Take a compact \(K\subset W\), a Riemann surface \(M\), a proper
holomorphic branched projection \(\pi:M\to W\setminus K\) of finite
degree at most \(m\), and a meromorphic function \(S\) on \(M\).
Require the physical outer-wall Schwarz germ to occur locally at
each mark on an outer collar sheet (a distinguished locally regular
sheet over the collar, agreeing around the chosen outer boundary).
The starting sheet is specified by its germ from inside, not by
adding \(\partial W\) to the target of \(\pi\).
Require **no leak at any wall component, including every hole**: any
finite limit of \(\overline{S(q_j)}\) with \(\pi(q_j)\) tending to
any point of \(\partial W\) lies in the *closed* filled pocket. This
is for arbitrary sequences on any sheet, not just the starting collar
sheet. No condition on \(S\) at \(K\) is imposed.

If an atomic physical return exists, there is a constant \(c>0\)
independent of every such choice, even of its degree, for which
\[
                m\log(e+m)\,{\rm Cap}(K)\ \ge\ c.                  \tag{2}
\]
For \(m=1\) this recovers the single-valued obstruction. Keeping
the two square-root sheets of the Cassini oval with \(0<a<1\) gives \(m=2\),
\(K=\varnothing\): over the real wall the two physical projections
are \(y,-y\), both on the filled pocket wall by symmetry. Equivalently
use the normalised curve \(S^2=G(y)\) over \(W\), including the
ramified poles, with its meromorphic second coordinate.

Use the [same disjoint parallel strip](soft-pocket-schwarz-capacity.md)
from the accessible free arc, with primary path outside the filled
pocket. Lift now into \(M\) by the inverse of \(q\mapsto\overline{S(q)}\)
and put \(Y=\pi(q)\). The lift \(q(s,t)\) is still injective since its
primary coordinate determines the mark and time, but \(Y(s,t)\) can
have multiplicity up to \(m\). For any nonnegative measurable
\(f\in L^2(W)\), put \(\Lambda_T=\{(s,t):s\in J,\ 0<t<\min(T,L(s))\}\).
The precise transferred bound is
\[
  \int_{\Lambda_T} f(Y)^2 |Y_t|^2\,ds\,dt
  \le C_\Psi \int_{\Lambda_T} f(Y)^2 |\det DY|\,ds\,dt
  \le C_\Psi m\int_W f(y)^2\,dy .                                  \tag{3}
\]
Indeed away from isolated branch points \(Y\) is an anticonformal
map of the primary coordinate composed with \(\Psi\); the first
inequality uses only \(C_\Psi=\sup|\Psi_t|^2/|\det D\Psi|\).
The second is ordinary change of area with multiplicity since each
image \(Y\) has at most \(m\) preimages in \(M\), and each point in
\(M\) is used at most once. A finite stop, except on curves
hitting countably many critical values of \(S\), again must approach
\(K\). Indeed on interior compacts this follows by properness of
\(\pi\) and local inversion, and the no-leak condition excludes
boundary exits at a finite point of the exterior path.

In (3) first take \(f(y)=1+\int_{\partial D}|y-p|^{-1}ds_p\). Its
\(L^2(W)\) norm depends only on the given material and pocket as
proved in the single-valued test. On at least half the marks
\(\int_0^{\min(T,L)} f(Y)|Y_t|dt\le
(2TC_\Psi m/|J|)^{1/2}\|f\|_2\). For any such survivor at \(T\),
the continued log of \(Q_p=(z-p)(\bar Y-\bar p)\) is its bounded
initial log plus the time integral of
\(\Psi_t/(\Psi-p)+\overline{Y_t}/(\bar Y-\bar p)\).
Taking absolute values and integrating over \(p\) gives
\(\int|\log Q_p|ds_p\le C(1+T)+C\sqrt{mT}\), from the primary
clearance and that *same projected* weight \(f\). Also
\(|Q_p|\le C(1+T)\). The entire-plus-log series bound and the
fixed physical source density now give
\(C(1+T+\sqrt{mT})e^{C\sqrt{1+T}}\) for the scattered term.
All constants besides the displayed degree factor are independent
of \(M,\pi,S,K\), even if the original collar sheet is very thin:
the initial products there are the physical positive squared distances.
The atom costs at least \(c_1 e^{kT/2}\) for every sufficiently large
\(T\), uniformly over bounded reflected coordinates. Choosing
\(T=A+B\log(e+m)\) with fixed sufficiently large \(A,B\) therefore
forces those marks to stop. For every ordinary capacity cutoff
\(u\in C_c^\infty(\mathbb R^2)\), \(u\ge1\) near \(K\), each good
nonexceptional stopping lift starts at \(Y(s,0)=\Psi(s,0)\) and
enters that neighbourhood before \(T\). Integrating its one-dimensional
derivative, squaring and using Cauchy-Schwarz gives
\[
 |J|/2\le 2\int_J |u(\Psi(s,0))|^2\,ds
       +2T\int_{\Lambda_T}|\nabla u(Y)|^2 |Y_t|^2\,ds\,dt
 \le 2C_{\rm arc}\|u\|_{H^1}^2+2TC_\Psi m\|\nabla u\|_2^2 .
\]
Here (3) is used a second time with \(f=|\nabla u|\). The trace
constant comes only from the *fixed physical outer arc*, not a
collar metric on the cover. Infimising and substituting \(T\) proves
(2). No uniform bound on
the critical values, genus, ramification order, or number of sheets
in a sequence was needed.

One cannot omit the no-leak check by calling a wall algebraic. For
the right-hand component of \(\{|z^2-a^2|<1\}\) with \(a>1\), the
other square-root branch above a wall point \(y\) has primary value
\(-y\) on the *left* oval. This is outside the filled right-hand
pocket. This is a failure of the proposed safety check, not an
example of a scattering collision.

**Worked:** finite branching itself is not the obstruction. What
matters is whether a reflected branch can leave the safe fluid before
the primary coordinate reaches the incident growth ray. **What failed /
remains:** positive \(b(W)\) alone misses even a Cassini oval. For a
single selected component of a disconnected lemniscate or a general
algebraic wall, a different branch can leave the pocket and reach a
source. Algebraicity without a placement or sheet argument is not
enough.
