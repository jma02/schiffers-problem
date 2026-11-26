# A plane-wave soft far field cannot terminate in angular degree

In **every odd dimension \(N\ge3\)**, at every \(k>0\) and for every
single incident plane wave, the full far field of **any nonempty
admissible sound-soft obstacle** has infinitely many nonzero spherical
harmonic degrees. This is true about *every* choice of origin (with
the corresponding translation phase), not just a preferred center.
There is no shape, size or genericity restriction. In fact a finite
outgoing multipole sum added to the plane wave cannot vanish on even
**one local hypersurface patch** away from its pole.

For sound-hard obstacles in 3D one can at least rule out a pure monopole
about every center, without any shape or frequency restriction. A
finite-degree exclusion for a hard obstacle having an algebraic wall
patch is given below with its extra hypothesis. These are necessary
conditions on a physical pattern, not uniqueness results among all
patterns satisfying them.

## 1. The algebraic constraint that comes before the phase

Center at the proposed multipole point and remove the constant incident
phase so that the incoming wave is \(e^{ikx\cdot d}\). If the far
field had finite spherical degree then by separation and Rellich the
scattered field outside a ball would be exactly
\[
                    s(x)=e^{ikr}P(x,r),\qquad r=|x| ,
\]
with \(P\) rational in the Cartesian coordinates and \(r\), with
denominators just powers of \(r\) up to constants. Indeed each radial
factor is \(r^{-(N-2)/2}H^{(1)}_{l+(N-2)/2}(kr)\). In odd dimension
the Hankel order is a half-integer: the outgoing exponential times an
inverse square root and a finite polynomial in \(1/r\) (start with
orders \(\pm1/2\) and recur). The combined leading inverse power is
the integer \((N-1)/2\); a spherical harmonic is a homogeneous
polynomial at \(x/r\). Thus \(P\to0\) uniformly in direction as
\(r\to\infty\). This field continues to all punctured space and agrees
with the physical field in the exterior minus the center, which is
connected. The zero-pattern case is already impossible for a nonempty
soft obstacle because the incident field never vanishes.

Use parabolic coordinates off the forward ray from the center:
\[
  t=r-x\cdot d>0,\quad y=x-(x\cdot d)d,\qquad
  r=\frac{t^2+|y|^2}{2t},\quad x\cdot d=\frac{|y|^2-t^2}{2t}.
\]
Here \(y\) has \(N-1\) real coordinates and \(P\) is again a rational
function, with denominator nonzero for \(t>0\). On a hypothetical soft
patch \(P=-e^{-ikt}\), in particular \(|P|^2=1\). Clearing the real
denominator of \(|P|^2-1\) produces a **nonzero real polynomial**
\(H(t,y)\): on every fixed-\(t\) paraboloid \(P\to0\) as \(|y|\to\infty\).
A wall patch can be chosen off the forward ray and center since its
dimension is at least two.

On that patch choose a point of minimum vanishing order \(m\ge1\)
of \(H\). A suitable derivative \(h\) of order \(m-1\) vanishes on
the entire patch and has nonzero gradient at the selected point.
The smooth wall and the regular polynomial hypersurface \(h=0\)
coincide on a neighborhood there. This step derives an algebraic
subpatch; it does not assume an algebraic or analytic obstacle.

## 2. The variable phase cannot be algebraic

If \(t\) is constant on the subpatch, the wall is open in that
fixed-\(t\) paraboloid. The rational identity \(P(t,y)=-e^{-ikt}\)
on an open set of \(y\) gives the same identity on the **whole
paraboloid**, contrary to decay. Otherwise at some point \(dt\) is
nonzero along the subpatch. There some \(y_j\)-derivative of \(h\)
must be nonzero (otherwise its tangent plane would be \(dt=0\)).
Solve the polynomial equation for \(y_j\) in terms of \(t\) and the
remaining \(y\) coordinates. Fix those remaining coordinates at
the selected point. Along the resulting interval the analytic germ
\(y_j(t)\) is algebraic over \(\mathbb C(t)\), since it obeys that
nontrivial polynomial equation. So is the rational expression \(P\)
on the interval.

But \(-e^{-ikt}\) is not algebraic over \(\mathbb C(t)\).
A polynomial relation would yield, after clearing denominators,
\(\sum_{j=0}^M p_j(t)e^{-ikjt}=0\) with polynomials \(p_j\),
\(p_M\ne0\). This is an entire identity by continuation from the
interval. At \(t=iT,\ T\to+\infty\), divide by \(e^{kMT}\): all
lower terms tend to zero while a nonzero polynomial \(p_M(iT)\)
cannot do so. This contradiction proves the soft claim.

**A limited hard extension.** Suppose a 3D or odd-dimensional hard wall
has an open patch given by a regular polynomial graph in physical
coordinates (a regular polynomial level set suffices), on which
\(\nu\cdot d\) is nonzero somewhere. For example a compact globally
regular algebraic wall has such a patch near a support point. Shrink
to a patch with \(\nu\cdot d\ne0,\ t>0\). Use the polynomial gradient
\(n\) in place of its unit normal. The condition
\[
 e^{-ikt}=-\frac{n\cdot(\nabla_x P+ikP\,x/r)}{ik\,n\cdot d}
\]
is now rational in the parabolic coordinates; \(\nabla_x P\) here
includes differentiating \(r=|x|\). The wall's own polynomial equation
becomes rational and regular after the same coordinate change. If \(t\)
varies, restrict to an algebraic curve exactly as in the soft proof.
If \(t\) is constant, take \(n=\nabla t\) and extend the *Neumann
identity along the paraboloid* by analyticity. Its incident unit-normal
derivative has magnitude \(k\sqrt{t/(2r)}\), while the scattered
gradient is \(O(r^{-(N-1)/2})\). These orders cannot cancel at infinity.
For a general \(C^2\) hard wall the magnitude equation involves its
**unknown normal**; it does not supply the polynomial \(H(t,y)\) used
for arbitrary soft obstacles.

## 3. A hard monopole fails two axis tests and flux conservation

In 3D rescale to \(k=1\). Suppose the scattered field is \(c e^{ir}/r\),
\(c\ne0\). The center must be interior to the obstacle: the singularity
is unbounded along any approaching exterior sequence, whereas the
physical total field is locally bounded up to the wall. The axial
incidence and isotropic pattern [force rotational symmetry](axial-data.md).
Take the outermost exits from the closed obstacle on the forward and
backward axes, at distances \(R,S>0\). Their unit normals are axial:
every rotation fixing the axis fixes these boundary points and their
oriented normals. No convexity or uniqueness of ray intersection is
assumed. Normal differentiation along the two rays then gives
\[
 c=-\frac{iR^2}{iR-1},\qquad c=\frac{iS^2e^{-2iS}}{iS-1}.
\]
Their moduli imply \(R=S\) since \(R^2/\sqrt{1+R^2}\) is strictly
increasing. The phases now require \(e^{-2iR}=-1\).

There is an independent condition: zero flux through the hard wall
implies \(\Im c=|c|^2\) (the optical theorem for a monopole in this
normalization). To check the sign directly, the continued current
\(\Im(\bar u\nabla u)\) is divergence free on punctured space. Its
flux is independent of enclosing sphere radius and vanishes on a large
sphere by the physical boundary condition. At a small radius one has
\(u=c/r+(1+ic)+O(r)\), \(u_r=-c/r^2+O(1)\), giving the limiting flux
\(4\pi(|c|^2-\Im c)\). In the forward-exit formula
\(\Im c=R^2/(1+R^2)\) and \(|c|^2=R^4/(1+R^2)\), so \(R=1\).
This is incompatible with \(e^{-2iR}=-1\). A zero monopole is also
impossible since the incident plane wave alone fails Neumann at a
support point with normal \(d\). This rules out a pure monopole but
not a general anisotropic finite set of hard multipoles.

**Worked:** rational magnitude on a soft patch and transcendence of the
remaining plane/spherical phase exclude *exactly* finite single-center
expansions even as a local false-wall construction. The hard monopole
admits a different argument that needs no algebraic patch. **What
failed:** magnitude one alone does not impose the phase on a soft wall;
and the hard endpoint equations alone have solutions. Also a small
residual from truncated wave expansions is not evidence of an exact
boundary. `multipole_obstruction.py` tests these distinctions on a
truncated genuine soft-ball field and on separately matched hard
endpoint and flux constraints.
