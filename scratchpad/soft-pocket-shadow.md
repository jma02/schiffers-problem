# Analytic pockets where every conormal chart fails but no physical field exists

For every \(k>0\) there is a strictly convex
analytic nonelliptical planar domain \(W\) with the following properties:

- \(k^2\) is its second and third Dirichlet eigenvalue, of multiplicity
  exactly two. Its boundary can be made arbitrarily close, after scaling,
  to the resonant circle in every fixed finite smooth norm.
- No nonzero Herglotz wave, even one with distributional angular
  density, vanishes on its wall. Thus **every** boundary parametrisation
  and **every** origin give full rank in the conormal Gram test.
- Nevertheless the resulting fixed geometry cannot be a Dirichlet
  discrepancy in the connected exterior of **any** admissible
  sound-soft obstacle, detached or attached, at *any* positive
  frequency and incidence.

There is no convex-cover bound on the physical background. We use the
[characteristic continuation and natural-edge method](../Schiffer_Ansh/scratchpad/analytic-outer-natural-boundary.md)
of the earlier work on a *true* analytic wall. Here it is applied to a
*proposed pocket*. The exact prescribed doublet, failure of every
conormal chart and direction of escape are the points of the test.
[Density within the exact doublet locus](soft-pocket-resonance-locus.md)
also removes the symmetry and proximity-to-a-disk assumptions.

## 1. A protected double eigenvalue and a nonextendible complex edge

First work in unscaled coordinates. Fix \(R>1\) close to one and set
\[
  n_j=1+3\cdot 2^j,\qquad
  F(w)=w+\epsilon\sum_{j\ge1}4^{-j}(w/R)^{n_j},\qquad W=F(\mathbb D).
\]
Take \(\epsilon\ne0\) real and sufficiently small. The series and its
first derivative converge uniformly on \(|w|\le R\). Write
\(L=\sup_{|w|\le R}|F'(w)-1|<1/3\); \(L\) can be made arbitrarily small.
Integrating along chords makes \(F\) bi-Lipschitz on this closed disk.
The physical wall is a strictly convex analytic Jordan curve by
finite \(C^2\) closeness to the circle. No arc of \(|w|=R\) admits
holomorphic continuation of \(F\): at each dyadic root of unity
\(\xi\), along \(w=rR\xi,\ r\uparrow1\), the tail terms of \(F''\)
have one complex phase since \(\xi^{n_j-2}=\xi^{-1}\) eventually.
Their absolute values increase to
\(|\epsilon|R^{-2}4^{-j}n_j(n_j-1)\), which do not tend to zero.
These boundary points are dense.

The map is equivariant under rotation by \(2\pi/3\). The disk dipole
eigenspace is the irreducible two-dimensional real representation of
this rotation. The isolated Dirichlet spectral projection onto the
perturbed dipole cluster is equivariant and close in norm, after
pullback by \(F\) and the unitary Jacobian weight, to the disk
projection. This follows from the smooth small coefficient perturbation
of the compact Dirichlet resolvent (the pullback weight is
\(|F'|^2\)). The restriction of the new projection to the old range
is therefore an equivariant isomorphism. A splitting into two simple
real eigenvalues would give invariant real lines; hence the cluster
stays exactly double, with one simple eigenvalue below and no third
mode at the cluster. Rescale all lengths by \(\sqrt{\lambda_2(W)}/k\)
to obtain the prescribed \(k\). The collar argument is unchanged by
this similarity. A noncircular
ellipse cannot have this threefold rotation. The wall cannot be a
circle either: centre zero would follow from the rotation, and an
injective disk map onto that disk fixing zero would be linear.

## 2. An escape path, not an escape ray

More generally let \(F(|w|=1)\) parametrise the outer wall of \(W\)
counterclockwise. Assume \(F\) is holomorphic and regular on
\(s<|w|<R\) for \(s<1/R<1<R\), embeds the closed collar
\(1/R\le|w|\le R\) continuously, and
\(F(\{1/R\le|w|<1\})\subset W\). The outer edge \(|w|=R\) is a full
natural boundary (no holomorphic extension on any open arc). The
outer wall encloses \(W\); holes deeper inside are harmless. Then
no nontrivial physical total field can satisfy
\(W\subset E_D,\ U|_W\in H^1_0(W)\).

Pick a point of \(W\) and follow a path to infinity in the connected
open \(E_D=\mathbb R^2\setminus\bar D\). Stop at its **first** hit of
the enclosing Jordan curve \(F(|w|=R)\). Take its **last** hit of
\(F(|w|=1)\) before that. Both points are in the open physical fluid.
Between them the path is in the embedded annulus \(1<|w|<R\) by Jordan
separation. Its inverse \(w\) tends to a point \(w_0\) of \(|w|=R\)
by continuity on the closed collar. At the free initial point \(U\)
vanishes on a whole arc by its zero trace from \(W\). Other parts of
the physical wall of the pocket need not be free.

Pair \(z=F(w)\) along the path with \(\zeta=F^*(1/w)\), where
\(F^*(v)=\overline{F(\bar v)}\). Apart from the free starting point,
\(\bar\zeta=F(1/\bar w)\) lies *inside* \(W\), including at the
terminal edge. Both real characteristic coordinates therefore remain
in \(E_D\) even for an attached pocket. Along the compact
paired path the physical total germ has a holomorphic continuation
in the two independent variables, including a full bidisk about the
endpoint. Indeed the standard exterior layer representation uses
sources \(y\in\partial D\), with planar Hankel kernel evaluated at
the square root of \((z-y)(\zeta-\bar y)\). Both factors are separated
from zero throughout the path. Continuing their kernel branches on
successive bidisks under the compact boundary integral gives the
claim; the incoming plane is entire. Branches need not be global.
The final two-variable germ \(V\) is not identically zero since its
initial germ is nonzero. Continuity up to the edge gives one fixed
endpoint bidisk and a connected inner half-neighbourhood. The identity
on the ending path germ holds on that half-neighbourhood by the
identity theorem.

The wall identity \(V(F(w),F^*(1/w))=0\) initially holds on the
physical unit arc, hence holomorphically near it, and then on the
inner side of the endpoint circle by continuation. The second
coordinate is holomorphic and regular across \(|w|=R\). Thus
\(\mathcal G(w,z)=V(z,F^*(1/w))\) is a nonzero holomorphic germ at the
endpoint, with \(\mathcal G(w,F(w))=0\) on the annular side. Divide out
any common power of \(w-w_0\); the endpoint fibre is now not identically
zero. Weierstrass preparation in \(z\) and removal of repeated factors
give a monic local polynomial with simple-root branches off isolated
exceptional \(w\)'s. At a nearby point on the edge avoiding those
exceptions, continuity of \(F\) selects one ordinary branch and gives
continuation across an open arc. This contradicts the full natural
boundary. For a distributional Herglotz wave the
complexification is already entire on \(\mathbb C^2\). The same proof
with no obstacle excludes every nonzero such wave on this wall.
Fourier injectivity then gives \(K=0\) in the [conormal test](soft-adapted-conormal.md).

## 3. Why the two edges of the chart must be distinguished

Even the **same round wall** can be parametrised with natural
boundaries in both directions. Put \(h(u)=\sum_{j\ge1}4^{-j}u^{2^j}\),
\(H(w)=h(w/R)+h(1/(Rw))\), and \(X(w)=w\exp(i\epsilon H(w))\).
Along \(|w|=1\), \(H\) is real and the angular map
\(\theta+\epsilon H(e^{i\theta})\) is a diffeomorphism for small
nonzero real \(\epsilon\). The map is \(C^1\)-close to the identity
on the closed annulus; it embeds there (the annulus is quasiconvex,
so the small derivative error is Lipschitz-small). It has no
continuation across an arc of either edge: a local nonzero logarithm
of \(X/w\) would continue \(H\), whose lacunary term on that edge
has divergent second derivatives at a dense set of angles. But
\(X^*(1/w)=1/X(w)\) is singular on the same outer edge. The two
endpoint coordinates no longer give the regular coordinate change
in section 2. This wall admits the nonzero entire Bessel dipoles at
\(k=j_{1,1}\). It is a counterexample to the *no entire mode* argument
if the regular reflected-edge assumption is dropped, not a scattering
counterexample.

**Worked:** a curved physical escape path, not necessarily a straight
ray, eliminates all convexity and separation restrictions on the
background. The paired coordinate stays inside the pocket. **What
failed / remains:** counting convex pieces blocking all straight rays
gives only a weaker angular shadow bound. A one-sided natural boundary
and a regular reflected edge are essential to this proof; an isolated
branch point, loss of univalence or two singular coordinates are not
covered.
