# A small capacity, not a small diameter: exact one-wave soft uniqueness

In 3D write \(C=\operatorname{cap}(\bar D)\) for Newtonian capacity
in the normalization \(\operatorname{cap}(\bar B_a)=4\pi a\), and
\(c=C/(4\pi)\). At any fixed \(k>0\) and **any prescribed single
incident direction**, if a sound-soft reference satisfies
\[
                              kc\le 1/6 ,
\]
then its full complex pattern identifies it against **every admissible
sound-soft rival**. No capacity, diameter, volume, topology, component
count, curvature or smoothness constant is prescribed for the rival.
The reference can itself have arbitrarily large \(k\,\mathrm{diam}(D)\).
In particular every fixed admissible 3D soft obstacle is identified by
one wave at all sufficiently small positive \(k\), uniformly in the
incident direction. The constant \(1/6\) is sufficient, not asserted
sharp. The proof is deterministic, not a statement about a generic
shape or direction; the small-capacity hypothesis is essential to
*this estimate*.

## 1. A diameter-free perturbation estimate in the static energy norm

Let \(P\) be the capacitary potential: one on \(\bar D\), harmonic on
\(E_D\), tending to zero at infinity. Its energy and the total mass of
its equilibrium charge \(-\Delta P\) are \(C\). For \(0<t<1\) put
\(K_t=\{P\ge t\}\). Its volume obeys
\[
                   |K_t|\le \frac{4\pi}{3}(c/t)^3 .                 \tag{1}
\]
Indeed \(\min(1,P/t)\) equals one on \(K_t\) and has energy \(C/t\):
test the equilibrium charge of \(D\) against \(\min(t,P)\) to get
\(\int_{P<t}|\nabla P|^2=tC\). Use this trial potential and the
[isocapacitary inequality](https://arxiv.org/abs/1901.11309) (a ball
minimizes capacity at fixed volume). Alternatively first use an open
superlevel with a slightly smaller threshold and pass to the limit.
In particular \(\eta=(2P-1)_+\) is a compactly supported real cutoff,
one on the wall, with
\[
  \|\nabla\eta\|_2^2=2C,\qquad
  |\operatorname{supp}\eta|\le V=(4\pi/3)(2c)^3 .
\]
There is no surface-area bound in these inequalities.

Write \(I=e^{ikx\cdot d}\), and extend the scattered field \(s\) by
\(-I\) inside the obstacle. The extension is continuous, piecewise
Helmholtz, and \(\mu=(-\Delta-k^2)s\) is a single-layer source on the
physical wall (normal derivative jump, bounded density by \(C^2\)
boundary regularity). In all space
\[
  s=G_k*\mu,\quad G_k(x)=e^{ik|x|}/(4\pi|x|),\qquad
  v=G_0*\mu,\quad M=\|\nabla v\|_2 .
\]
The first identity follows by subtracting the two radiating solutions;
their difference is entire and outgoing. The static potential is
continuous, decays, is harmonic off the wall and satisfies
\(\langle\mu,v\rangle=M^2\), with pairing linear in the charge and
conjugate-linear in the test. These are identities for the *physical*
source, not an assumed inverse for a single-layer equation at an
exceptional interior frequency.

In distributions write
\[
       \mu=q-\operatorname{div}F,\qquad
       q=\nabla\eta\cdot\nabla v,\quad F=\eta\nabla v .
\]
To see this, test \(-\Delta v=\mu\) against \(\eta\phi\); its trace
agrees with \(\phi\) on the support of \(\mu\). Thus \(q,F\) are
supported in \(K_{1/2}\) and have
\[
     \|q\|_1\le\sqrt{2C}M,\qquad \|F\|_2\le M,\qquad
     \|F\|_1\le\sqrt V M .
\]
This replaces an uncontrolled total variation bound for the oscillatory
physical surface charge. In particular it does **not** replace \(\mu\)
by the positive equilibrium charge.

For \(L=G_k-G_0\), the radial formula
\(L(r)=ik(4\pi)^{-1}\int_0^1 e^{iktr}\,dt\) gives
\[
 |L|\le k/(4\pi),\qquad |\nabla L|\le k^2/(8\pi),\qquad
 \|\nabla^2 L\|_{\rm op}\le 2k^2/(4\pi r).
\]
For the last estimate the tangential eigenvalue is \(L'/r\);
integrating \(\int_0^1t^2e^{ikrt}\,dt\) once by parts gives the radial
bound \(|L''|\le k^3(2/kr)/(4\pi)\). There is no point mass in this
Hessian, since \(L'\) is bounded. On a set of measure at most \(V\),
\(\sup_x\int |x-y|^{-1}\,dy\le 2\pi(2c)^2\), by rearrangement about
\(x\). By Schur's inequality that also bounds the restricted \(L^2\)
operator norm. Expanding the two charges in
\(\langle\mu,L*\mu\rangle\), the \(qq,qF+Fq,FF\) terms respectively
give the following upper bound in modulus:
\[
 \left[\frac{k\,2C}{4\pi}
       +\frac{k^2\sqrt{2C V}}{4\pi}
       +\frac{2k^2}{4\pi}\,2\pi(2c)^2\right]M^2
       =\theta M^2,\qquad
 \theta=2\kappa+(4+4/\sqrt3)\kappa^2,\quad \kappa=kc .            \tag{2}
\]
The signs of the two mixed terms and conjugation of \(L\) in the
pairing are immaterial to these absolute estimates. For a direct
regularization, replace \(L\) by \(L*\rho_\epsilon\) with a positive
unit-mass smooth mollifier. All integrations by parts are then classical
against the compactly supported distributions. The uniform sup bounds
and the same two Schur bounds for the mollified Hessian hold by averaging
the translated radial majorant. Uniform convergence of the mollified
\(L\) on compact sets gives the original quadratic pairing against the
finite surface measures. The same argument applies to the pointwise
bound below.

The trace of \(s\) is \(-I\). Because
\(\|\nabla(\eta I)\|_2^2=\|\nabla\eta\|_2^2+k^2\|\eta\|_2^2\)
for this plane wave, it follows that
\[
 \begin{split}
 M^2&\le |\langle\mu,-I\rangle|+\theta M^2
       \le M\sqrt{2C+k^2 V}+\theta M^2,\\
 M&\le\sqrt C\,\frac{\sqrt{2+8\kappa^2/3}}{1-\theta}.
 \end{split}
\]
Here \(\eta I\) is the compactly supported test for the first pairing.
Where \(\theta<1\) the resulting uniform pointwise bound is
\[
 \|s-v\|_\infty=\|L*\mu\|_\infty
  \le \Big(\frac{k\sqrt{2C}}{4\pi}
       +\frac{k^2\sqrt V}{8\pi}\Big)M
  \le \delta,\qquad
 \delta=\frac{(\sqrt2\,\kappa+\sqrt{2/3}\,\kappa^2)
                       \sqrt{2+8\kappa^2/3}}{1-\theta}.           \tag{3}
\]
No small-\(k\) Taylor expansion over the diameter of the charge has
been taken: for remote components such an expansion need not be small
at all. The radial integral and the integration by parts in (2) are
valid also for \(kr\gg1\).

## 2. Enclose *unrestricted* rivals in a set of small volume

On \(\partial D,\ |v|\le1+\delta\). By the harmonic maximum principle
applied to each fixed-phase real part, \(|v(x)|\le(1+\delta)P(x)\)
on \(E_D\) (both functions decay at infinity). Thus
\(|s|\le(1+\delta)P+\delta\) there. At \(\kappa\le1/6\) one has
\(\theta\le55/108<1\) and \(\delta\le203/265<4/5\): for instance
use \(4/\sqrt3<7/3,\sqrt2<17/12,\sqrt{2/3}<5/6\),
\(\sqrt{2+8(1/6)^2/3}<29/20\) in (2)-(3). On
\(G=\{P<1/10\}\) this gives \(|s|<49/50<1\), so the **total** field
has no zeros there.

The open set \(G\) is connected: all sufficiently distant points
are in it; a bounded component would have constant boundary value
\(1/10\) and a strictly smaller interior minimum for a harmonic
function. Every point of \(G\) is therefore accessible from infinity
along a path contained in \(G\). For a matching soft rival, trace
that path from outside both obstacles. At first contact the physical
reference total field would vanish by continuity and equality from the
unbounded common exterior. There can be no first contact, so
\(\bar D'\subset K_{1/10}\). Moreover \(G\) belongs to the unbounded
common exterior, so even the **filled hull of both obstacles** lies
in \(K_{1/10}\). This is important for nonnested rivals that jointly
enclose a pocket.

Any genuine difference now gives a nonempty open comparison component
\(\Omega\) in that hull with a nonzero Dirichlet Helmholtz eigenfunction
at \(k^2\), by the [comparison argument](two-soft-waves.md). Its continuous
zero boundary values give the \(H^1_0(\Omega)\) test by truncation;
no regularity is attributed to the seam. Faber-Krahn requires
\(|\Omega|\ge(4\pi/3)(\pi/k)^3\). But (1) gives
\(|K_{1/10}|\le(4\pi/3)(10c)^3\) and \(10kc\le5/3<\pi\).
This contradiction proves the result.

## Examples and checks

- Capacity is subadditive. Arbitrarily many disjoint balls with sum of
  radii \(\le1/(6k)\) qualify **at arbitrary separations**. Taking the
  maximum of capacitary trial functions proves subadditivity without
  neglecting interactions in the physical field.
- Even connected strictly convex shapes can qualify with arbitrarily
  large diameter. A prolate spheroid of semiaxes \(a>b=b\) has
  \(c=\sqrt{a^2-b^2}/\operatorname{arcosh}(a/b)\). This follows, for
  instance, by using as potential the Newtonian potential of uniform
  line charge on its focal segment: the integral is proportional to
  \(\log[(r_++r_-+2f)/(r_++r_--2f)]\), with \(f=\sqrt{a^2-b^2}\)
  and distances \(r_\pm\) to the endpoints. Normalize to one on
  \(r_++r_-=2a\) and read the \(1/r\) coefficient at infinity.
  With \(b=a\,\mathrm{sech}(8ka)\) we get \(kc=\tanh(8ka)/8\).
  This is not a theorem just for spheroids: they witness the
  distinction between capacity and enclosing-ball hypotheses.
- Small *volume* is not interchangeable with small capacity. A very
  flat oblate spheroid of semiaxes \(a,a,b\), \(b\downarrow0\), has
  volume tending to zero but \(c\to2a/\pi\). For example integrate
  the ellipsoidal potential formula
  \(c=2/\int_0^\infty[(a^2+t)\sqrt{b^2+t}]^{-1}\,dt\),
  giving \(c=\sqrt{a^2-b^2}/\arccos(b/a)\).

`capacity_control.py` separately tests the charge decomposition on an
actual soft sphere, with physical source obtained from its spherical
partial waves. It compares its static energy and dynamic/static
potential difference with (2)-(3); the analytic proof makes no
assumption that the physical charge is positive. It also tests the
long thin and thin flat limits and the separated-cluster example in
[the enclosure follow-up](cluster-enclosure.md).

**Worked:** subtracting the static kernel in *energy* rather than taking
absolute values of a surface density gives a uniform reference-only
condition and an enclosure that can be very elongated or disconnected.
**What failed:** small volume does not imply small capacity. Small
capacity does bound volume by (1), but does not bound the variation
of the incident phase over the obstacle. For
\(kc>1/6\) this sufficient test makes no claim; it also does not
exclude a hard rival, for which a nonzero total field can still satisfy
zero normal derivative.
