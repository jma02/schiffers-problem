# Exterior Neumann arcs: an outer-containment test, and the hard disk at every ka

Two results. The first is rigorous for any planar hard reference. The
second reduces the [hard-disk theorem](disk-equator.md) at an
**arbitrary** \(ka\) to three explicit conditions on Bessel series.
Floating-point evidence says all three hold for \(0<ka\le10\). They are
**certified only for \(ka\le1\)** (experiment 37). For \(ka>1\) the
statement here is a conditional theorem plus numerical evidence, not a proof.

## 1. Outer containment from the reference field alone (2D, any hard \(D\))

Let \(u\) be the reference total field on its exterior \(E_D\). Call an
arc \(\gamma\subset E_D\) an **exterior Neumann arc** if
\(\nu\cdot\nabla\Re u=\nu\cdot\nabla\Im u=0\) along it. Equivalently,
\(\gamma\) is a common gradient line of \(\Re u\) and \(\Im u\). Such arcs
lie in \(Z_H=\{H=0\}\), \(H=\det(\nabla\Re u,\nabla\Im u)\). On \(Z_H\)
the gradients are parallel to a direction \(e\), and the arc is tangent
to \(e\). Since \(H\not\equiv0\) ([detector](two-hard-waves-2d.md)), the
closure \(\overline{\mathcal N}\) of the union of all such arcs has
empty interior.

> **Criterion.** If every connected component of
> \(E_D\setminus\overline{\mathcal N}\) is unbounded, every admissible hard
> rival with the same pattern lies in \(\overline D\).

*Proof.* A protruding rival gives a bounded comparison component
\(\Omega\subset E_D\) (as in [phase-obstruction.md](phase-obstruction.md)).
Its boundary consists of pieces of \(\partial D\) and exposed \(C^2\)
walls of the rival. On those walls \(u\) satisfies Neumann from the
common exterior, so they are exterior Neumann arcs of \(u\). Thus
\(\partial\Omega\cap E_D\subset\overline{\mathcal N}\). Hence
\(\Omega\setminus\overline{\mathcal N}\neq\emptyset\) is relatively open
and closed in \(E_D\setminus\overline{\mathcal N}\), so it contains a
whole component of it, which is bounded. Contradiction. \(\square\)

This replaces the phase-lift test \(|u^s|<1\) of experiments 33 and 37,
which fails for larger \(ka\). It asks only that the reference field
have no **closed** configuration of common gradient lines in its
exterior. Generically there are no exterior Neumann arcs at all. That
would take infinitely many conditions, since \(q=|e\cdot\nabla H|/|\nabla H|\)
must vanish along a whole arc of \(Z_H\). Symmetry creates exceptions. If
\(D\) is symmetric about the \(d\)-axis, the axis outside \(D\) is always
a Neumann arc, because \(u\) is even.

The soft analogue is the pocket reformulation of Schiffer's problem.
Soft rival walls in \(E_D\) are arcs on which \(u=0\), meaning common
nodal arcs of \(\Re u\) and \(\Im u\). If those do not enclose a bounded
region, every soft rival lies in \(\overline D\).

## 2. The hard disk at any ka, conditionally

Fix \(z=ka\). Use the expansion and notation of `disk-equator.md`, with
\(\theta\) measured from \(d\).

* **(E)** The exterior Neumann arcs of \(u\) are contained in the axis
  \(\theta\in\{0,\pi\}\) union a finite set.
* **(I)** On the punctured perpendicular segment \(0<r<z\),
  \(\theta=\pi/2\), the continued field has
  \(\det(\nabla\Re u,\nabla\Im u)\neq0\).
* **(C)** \(\partial_\theta u(z,\theta)\neq0\) for \(0<\theta<\pi\).

> **Theorem (conditional).** If (E), (I), (C) hold at \(z\), one plane
> wave identifies the hard disk of radius \(z/k\) among all admissible
> hard obstacles.

*Proof.*

1. **The rival lies in the closed disk.** The exterior of the disk minus
   the axis and a finite set has two components, the upper and lower
   half-exteriors, and both are unbounded. So the criterion of §1
   applies.
2. **Blow-up at the centre.** Along \(\theta=\pi/2\), \(\Re u\to+\infty\)
   as \(r\downarrow0\) at **every** \(z\). Each even term is
   \(2B_nw_n(r)\). For \(n>z\) both \(B_n\) and the coefficient
   \(-\tfrac{\pi z}2J_n'(z)\) of \(Y_n(r)\) in \(w_n\) are positive.
   The continued series is entire in \(1/r\), and as \(r\to0\) it is
   dominated by orders \(n\gg z\).
3. **Contact at the rim.** By (I) and the path test
   (hard-sphere-equator §3), both half-segments lie in the rival's open
   interior. So the rim points \(\pm ze_\perp\) are on the rival's
   boundary.
4. **The whole circle.** By (C), some real combination of
   \(\nabla\Re u,\nabla\Im u\) is a nonzero tangent field on each open
   semicircle. Its flow carries contact from each rim point over its
   semicircle. Regular openness gives equality.

Only hard rivals are treated. The soft-rival exclusion in experiments
33 and 37 used \(\Re u>0\) on a whole ray, which fails at large \(z\).

## 3. Floating-point evidence (`disk_allka_probe.py`)

| \(ka\) | \(Z_H\) points off axis | points with \(q<10^{-2}\) | sign changes of (I) on \([0.02z,0.999z]\) | \(\min\lvert\partial_\theta u\rvert/\sin\theta\) |
| ---: | ---: | ---: | ---: | ---: |
| 0.5 | 10814 | 0 | 0 | 0.950 |
| 1 | 10986 | 0 | 0 | 1.475 |
| 2 | 11083 | 0 | 0 | 2.466 |
| 3 | 11058 | 2 | 0 | 3.125 |
| 5 | 12391 | 4 | 0 | 4.055 |
| 6.5 | 12645 | 6 | 0 | 4.591 |
| 8 | 13020 | 2 | 0 | 5.044 |
| 10 | 13548 | 6 | 0 | 5.556 |

The exterior scan covers \(z<r\le z+25\) on a \(900\times900\) polar
grid. The few small values of \(q\) come in tight clusters around single
points. For example, at \(ka=5\) they sit near \((r,\theta)=(7.32,1.348)\)
and \((7.57,1.242)\). Doubling the grid (checked at \(ka=5\) and \(10\)) moves
the cluster minima by less than \(0.02\), and \(q\) grows linearly away
from them. These are
isolated tangencies of \(Z_H\) with the gradient direction, not arcs.
Beyond the scanned radius, \(H\sim\) a nonzero multiple of
\(r^{-1/2}|u_\infty|\sin(\angle(\hat x,d))\). Its zeros approach the axis
and the rays where \(u_\infty=0\). There the gradient tends to \(d\),
which is transverse to such a ray, so no Neumann arc can escape to infinity.

## 4. The soft disk: superseded

This section is superseded by [soft-disk-2d.md](soft-disk-2d.md)
(experiment 45). That note **certifies** that the soft-disk field has no
exterior zeros at all for \(0<ka\le3.875\). It then proves one-wave
identification against all soft rivals for every \(ka<j_{1,1}\). The
"isolated vortices near \(r\approx20z\)" reported here for \(ka\approx2.3\)
were a truncation artifact. The scan kept only about \(z+40\) angular
orders, while at \(r\approx48\) the plane wave needs more than 48.

## What worked and what failed

**Worked:** the criterion depends only on the reference field and is
local: rival walls must be common gradient lines. For the disk it is
much less restrictive than \(|u^s|<1\), which fails near \(ka\approx1.15\).
All three conditions show wide numerical margins through \(ka=10\).

**What failed / remains:**

* **(E) is not certified.** A certificate needs an interval proof that
  \((H,\,e\cdot\nabla H)\) has only isolated common zeros on a compact
  exterior annulus (Krawczyk boxes around each tangency), plus an
  asymptotic argument outside it.
* **(I) and (C) for \(z>1\)** need two-variable interval enclosures. The
  monotone ODE argument for \(w_1\) fails once \(z>1\).
* **Soft rivals and soft data** for large disks are not handled. For
  soft data the false wall is a nodal arc, and the same scan could be run
  on \(\{u=0\}\).

None of this addresses non-symmetric analytic references. For those the
seeding problem of [experiment 38](low-frequency-identification.md) is
open.
