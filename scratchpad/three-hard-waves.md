# Three waves for the full planar hard class, with a generic last wave

Fix \(N=2,\ k>0\), and **any two distinct initial incidences**, even
antipodes. For each attainable pair of full sound-hard patterns:

1. Its fiber in the full admissible \(C^2\) obstacle class is at most
   countable, with no size bound.
2. Outside an at most countable set of third directions depending on
   those data, the third full pattern distinguishes **all** realizations
   in the fiber simultaneously.

The crucial local result is *one-sided*: among sufficiently close
two-pattern realizations of a fixed \(D\), none protrudes outside \(D\).
Isolation on the inward side is not required for countability. This
addresses the point-concentration difficulty of the [strip experiment](planar-strips.md)
without compactness of eigenfunctions on a sequence of thin domains.

**Follow-up:** [a two-wave version](two-hard-waves-2d.md) keeps the
departure-angle argument but replaces the floating-line test by
stratification using local continuation.

## 1. A boundary expansion and its uniform-order version

Work in an exterior conformal half-disk chart for the **fixed** \(C^2\)
boundary, with flat edge \(y=0\), exterior \(y>0\). Its derivative is
nonzero and continuous up to the edge. As in [the boundary zero argument](planar-strips.md),
after even reflection any real total-field combination \(v\) solves
\(\Delta v+Vv=0\) in a full disk. Here \(V\) is actually \(C^{0,\alpha}\)
for \(0<\alpha<1\): the conformal derivative is \(C^{0,\alpha}\) for the
original \(C^2\) curve, and even reflection preserves this exponent.
These are coordinates for the reference only; a rival curve in \(y>0\)
is not being reflected, and its Neumann condition is preserved by the
conformal change.

At a flat-boundary point, made the origin, let \(v(0)=0\) with \(v\)
nontrivial. Then for some integer \(n\ge1\) and real \(a\ne0\),
\[
     r^{-n}v(rX,rY)\ \longrightarrow\ a\,\Re\big((X+iY)^n\big)
                         \quad\text{in }C^2_{\rm loc}(\mathbb R^2).
 \tag{1}
\]
In this formula the real part is taken *after* raising to the \(n\)-th
power. For the justification, take the local positive even multiplier
\(b\) in the strip note and set \(g=(v/b)_x-i(v/b)_y\). On a common
smaller disk \(g=e^\sigma H\) for a continuous \(\sigma\) and holomorphic
\(H\), using \(|\partial_{\bar z}g|\le C|g|\). If \(H\equiv0\), then
\(v/b\) is constant, contrary to nontriviality and \(v(0)=0\). If \(H\)
has zero order \(n-1\) (order zero for nonzero \(H(0)\)), then
\(g(z)=C z^{n-1}+o(|z|^{n-1})\), \(C\) nonzero and real by evenness.
Integrate along radial segments and multiply by \(b\) to obtain the
value asymptotic. The rescaled equation has potential \(r^2V(r\,\cdot)\)
bounded and tending to zero in \(C^{0,\alpha}\) on compact disks. The
interior elliptic estimates (first \(W^{2,p}\), then Schauder) upgrade
locally uniform convergence to \(C^2_{\rm loc}\), including the
derivatives needed below. In particular \(n\ge2\) if also \(v_x(0)=0\).

For a **fixed finite-dimensional real space of independent such fields**
there is a uniform upper bound \(M\) on \(n\) at all their boundary zeros,
after normalizing the vector of coefficients to unit length. To check
this, otherwise take \(p_j\to p,\ v_j\to v\) with orders unbounded.
Use a single chart and a single multiplier \(b\) about \(p\).
The convergence of fields and their gradients is uniform (finite basis);
\(v(p)=0\) and \(v\) is nontrivial by independence. Choose a small circle
around \(p\) in the reflected chart on which \(g_v\) never vanishes.
Its winding number is finite and equals that of \(g_{v_j}\) on the same
circle for large \(j\). For each \(j\), \(g_{v_j}=e^{\sigma_j}H_j\);
the exponential contributes zero winding, and all zeros of \(H_j\)
inside count positively. In particular the order at \(p_j\) is bounded
by that winding number plus one. This is a bound for this reference and
space, **not** a universal angle bound for Helmholtz solutions.

## 2. Two ways an exterior Neumann arc cannot approach the wall

**An arc starting on the wall.** Suppose an arc in \(y>0\) starts at the
origin and has zero Neumann trace for \(v\). Its limiting tangent line
makes angle \(\beta\) with the flat wall. The leading gradient of (1)
is nonzero on each unit direction. Orthogonality to the limiting normal
gives \(\sin(n\beta)=0\). Hence the acute angle between the lines, if
nonzero, is at least \(\pi/M\) for the normalized fields above (with
the usual unoriented-line convention).

A distinct arc cannot depart *tangentially*, either. For \(n=1\),
\(\nabla v\ne0\) at the origin and is Lipschitz in the reflected chart;
its unique integral curve there is the flat edge, since \(v_y(x,0)=0\).
For \(n\ge2\), write a putative arc as \(y=f(x)>0,\ f(x)=o(x)\) on the
positive \(x\) side (reflect \(x\) for the other side). It must satisfy
\(f'=v_y/v_x\). In a sufficiently narrow cone \(0\le y\le\delta x\),
for small \(x>0\), (1) gives \(v_{yy}\) and \(v_x\) of strictly
opposite signs: compare
\(-a n(n-1)\Re(x+iy)^{n-2}\) and \(a n\Re(x+iy)^{n-1}\).
Since \(v_y(x,y)=\int_0^y v_{yy}(x,t)\,dt\), it follows \(f'<0\).
A positive curve cannot decrease away from \(f(0)=0\).

**A graph floating above a boundary point.** Suppose exterior Neumann
curves for the *same fixed field* tend in \(C^1\) to a full wall arc about
the origin, remaining strictly above it there. If \(v(0)=v_x(0)=0\),
put \(r_j=f_j(0)>0\). In coordinates scaled by \(r_j\), their graphs
converge in \(C^1\) on every bounded interval to the line \(Y=1\):
\(|f_j(r_jX)/r_j-1|\le |X|\sup|f'_j|\). By (1) their zero normal
conditions would give
\[
      -a n\,\Im (X+i)^{n-1}=0\qquad\text{for every real }X .
\]
This is a nonzero polynomial for \(n\ge2\) (its imaginary part before
multiplication has leading coefficient \(n-1\) at degree \(n-2\)).
This test needs a whole line, not just the normal at its center.

## 3. Why two incidences suffice for this local argument

The real span of the real and imaginary parts of the two reference total
fields has dimension at least three. For nonantipodal incidences the four
incident frequencies are distinct after conjugation, so all four are
independent by the ray-averaging argument in [the soft count](finite-waves.md).
For antipodes, a real relation \(\Re(c_+u_++c_-u_-)=0\) requires
\(c_-=-\bar c_+\) by the same averaging. The scattered linear combination
would be purely imaginary and outgoing, hence zero by the radiation
condition and Rellich. If there were two independent real relations,
they would exhaust this two-real-dimensional coefficient space, forcing
both sine and cosine incidences, and therefore the plane wave itself,
to scatter zero. The plane wave cannot satisfy Neumann at a support
point with normal parallel to the incidence. This proves the needed
rank without assuming the real and imaginary *gradients* independent.

Fix a realization \(D\). If there were arbitrarily \(C^1\)-close
protruding realizations, choose a sequence \(D_j\to D\) as parametrized
boundaries. They are small normal graphs on the finitely many boundary
circles. The graph of the upper of the two heights has connected exterior,
by the normal-collar homeomorphism described in the strip note. Thus
on every positive-height arc the fixed reference fields satisfy Neumann
on the rival arc, by equality in the unbounded exterior. No regularity
or trace estimates uniform over the varying fields are used.

On a component with any positive heights, either a positive open
interval has an endpoint of zero height, or the entire circle has
strictly positive height. In the former case pick, from the real field
space, a nontrivial normalized \(v\) vanishing at that endpoint. The
meeting angle is uniformly small as \(j\to\infty\) by \(C^1\) closeness;
conformality preserves it. The uniform order bound and the tangency
exclusion rule out such an endpoint for all large \(j\). In the latter
case pass to a subsequence protruding on a *fixed entire component*.
Fix any point of that component. There are at least three real
independent fields and only two real linear constraints there
(\(v=0,\ \partial_\tau v=0\)), so choose a **fixed nontrivial** combination
satisfying both. In its conformal chart the floating graphs in step 2
are impossible. These alternatives prove local outer exclusion.

## 4. Turn local outer exclusion into countable global ambiguity

Volume has a strict local maximum, relative to the fiber, at every
realization: every distinct sufficiently nearby realization must be
contained in it, hence have strictly smaller area (regular open sets).
Strict local maxima in a second-countable space are countable: assign
a basic neighborhood on which the point is the unique maximizer of the
function. No one neighborhood can be assigned to two points. This is
*not* an assertion that every realization is isolated.

For the topology here, choose one parametrization of the finitely many
boundary circles of each obstacle, in consistent orientation. Separate
by the finite number of components; each resulting set embeds as chosen
representatives in a finite product of separable \(C^1(S^1,\mathbb R^2)\)
spaces. The preceding argument applies in these metric subspaces, which
are second countable. The empty obstacle is already distinguished by
one wave. For any distinct pair in this countable fiber, the set of
bad incidences is finite: on \(S^1\) an infinite set has an accumulation
point, and analyticity, for each observation direction, would then imply
all-data equality, contrary to Theorem 1 of the PDF. The countable
union over pairs proves the stated third-wave assertion.

**Worked:** going back to the *fixed* exterior fields, rather than
normalizing signed thin-domain errors, handles even arbitrarily localized
protrusions. Positive arcs either meet the original wall or wrap all the
way round. **What failed:** one field value at the blow-up point is not
a test of the whole second line, and strict local maximality is not
two-sided local isolation. With only one wave the real space may have
dimension two, so one cannot always impose both conditions at a fixed
point; in higher dimension the line-angle obstruction is not the same.
