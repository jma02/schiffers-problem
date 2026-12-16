# A row of equal disks with arbitrarily small gaps

In [the thin layer theorem](a-thin-layer-with-one-opening.md)
a passage was required to prevent exponentially small transmission.
For a row of equal disks there is **no lower bound on the gaps**.

**Theorem.** Keep the planar central obstacles, fixed incidence,
$k=1$, and layer $c-\epsilon_n\le r\le c+\epsilon_n$ of that
theorem, including $c>b$ and $Z_1(c)Z_{20}(c)\ne0$. Suppose
the common material is any finite union of disjoint closed disks
of radius $\epsilon_n$ centered on $r=c$. The number, angular
positions and positive gaps may vary arbitrarily with $n$.
For all sufficiently large $n$, the two complex far fields differ
already at that single prescribed incidence.

More generally allow arbitrary additional material within the layer.
It suffices that on some fixed open angular interval $I$ there
are disk centers becoming dense, with the following local condition.
For each such disk the two balls of radius $\epsilon_n/4$ about
its innermost and outermost radial points meet no other material.
By density we mean that each open subinterval eventually contains
such a center. No control of the material between these balls is
required, apart from the disks themselves being solid.

In the equal disk case the local condition is automatic for large
$n$. The distance of either radial tip from another center has
square at least $\epsilon_n^2+4(1-\epsilon_n/c)\epsilon_n^2$
by the cosine law. Failure of density on a subsequence would give
a fixed empty angular interval on a further subsequence, hence
a passage as in Section 5 of the thin layer proof.

## 1. The two tips

Suppose equality holds on a subsequence. Write $\epsilon=\epsilon_n$,
$U_n$ for the smaller obstacle's total field, $h_n$ for its gap
norm and $V_n=U_n/h_n$. By the thin layer theorem,

$$
       h_n\le \exp(-\gamma/\epsilon),\qquad
       \sup_{|r-c|\le \epsilon}|U_n|\le C \epsilon,\qquad
       |U_n-U^0|\le C \epsilon\quad(c+\epsilon\le r\le c+l/2)                 \tag{1}
$$

for fixed $\gamma,l>0$, with $U^0$ the disk field at $c$.
We use (4) and (5) there, so $V_n$ converges inside to $V$
after extraction, and $p=V(c,\cdot)$ is a nonzero trigonometric
polynomial. Put $g=\partial_r U^0(c,\cdot)$.

Fix a phase $\beta$ and an interval compactly contained in $I$
where $\Re(\exp(i\beta)g)$ has a positive lower bound. Write
$w_n=\Re(\exp(i\beta)U_n)$. Choose a sufficiently large fixed $D>2$.
Taylor expansion and (1) give $w_n\ge \epsilon$ throughout
$c+(D-1)\epsilon\le r\le c+(D+1)\epsilon$ on that interval. Also $w_n>0$
from $r=c+D\epsilon$ out to a fixed small distance from $c$ there.

On the radial line of any indicated disk whose angle stays
in a compact subinterval of this positivity interval, we claim

$$
 \begin{array}{ll}
 |V_n|\le C \epsilon^{-P} & (c-2\epsilon\le r\le c-\epsilon),\\
 w_n\ge0            & (c+\epsilon\le r\le c+D\epsilon).
 \end{array}                                                       \tag{2}
$$

For the **inner tip**, (5) of the thin layer proof gives the
first bound up to distance $\epsilon/32$ from the tip. For the remaining
part use coordinates centered at the tip, scaled by $\epsilon$, with
the outward radius vertical. In the ball of radius $1/4$ the
boundary is a fixed arc of the unit circle with fluid below.
The rescaled fields $\epsilon^P V_n$ are bounded on a fixed disk below
the tip by (5) there. They obey the doubling estimate on all
smaller fluid disks with fourfold enlargements in the fluid,
with unchanged constant. Section 4 of
[the moving graph proof](planar-doubling-along-fluid-paths.md)
gives a uniform bound up to the arc near the tip. That argument
uses only doubling, the zero data and an upper bound for the
wavenumber, here $\epsilon$. Compact subsets of the vertical segment
away from the tip are already covered by (5). This proves the
first bound uniformly.

For the **outer tip**, first show that in coordinates scaled by
$\epsilon$ the negative parts of $w_n/\epsilon$ tend locally to zero between
the levels $c-2\epsilon$ and $c+D\epsilon$, away from the angular endpoints.
On the lower circle their size is $O(h_n \epsilon^{-P-1})$ by (5) there.
On the upper circle they vanish. On the angular sides they are
bounded by a constant, by (1) and the radial bound (9) of that
proof. The negative parts are extended by zero on material.

Here are details of the comparison. For angular endpoints $s,t$
of the positivity interval, set

$$
  x=c(\theta-s)/\epsilon,\quad L=c(t-s)/\epsilon,\quad y=(r-c)/\epsilon .
$$

After multiplication by $\epsilon^2$ the operator $\Delta+1$ becomes

$$
    \mathcal L_n=\partial_y^2+(\epsilon/r)\partial_y+
                             (c/r)^2\partial_x^2+\epsilon^2 .
$$

For $0<\lambda<1/(D+2)$, $\mu=\lambda/3$, the positive function

$$
 B_n(x,y)=C\cos(\lambda y)
 \left[h_n \epsilon^{-P-1}+\exp(-\mu x)+\exp(-\mu(L-x))\right]
$$

satisfies $\mathcal L_n B_n\le0$ for all large $n$. Indeed
$\cos(\lambda y)$ is bounded below on $[-2,D]$, and
$-\lambda^2+(c/r)^2\mu^2+O(\epsilon)<0$. Taking $C$ large and using
(7) of the thin layer proof gives $(-w_n/\epsilon)_+\le B_n$ by
comparison. This proves the asserted convergence.

Now scale ordinary Cartesian coordinates by $\epsilon$ about the outer
tip and again point the vertical axis outward. The functions
$w_n/\epsilon$ are bounded there by (1) and (9) of the thin layer proof.
Any sequence of these tips admits a subsequential harmonic limit
in the open strip above the tip up to height $D-1$,
locally also on the fluid side of the fixed circular cap in
the ball of radius $1/4$. Here the limiting top height is measured
from the tip, which itself has radius $c+\epsilon$. Interior convergence
holds also a little beyond height $D-1$ by (1). Convergence near
the tip is in $C^1$ up to the fixed arc by the local Dirichlet
estimates on that smooth arc. The limit is nonnegative by the
comparison, and at height $D-1$ on the vertical axis it is at
least one. It is strictly positive throughout the connected
interior by the strong minimum principle. At the tip itself the
inward derivative into the fluid is strictly positive by the
Hopf lemma. Thus the approximants are nonnegative all along
the indicated vertical segment, first by the derivative near
zero and then by compactness away from zero. Applying this to
any alleged sequence of failures proves the second bound in (2).

## 2. Closing off a sector

Fix any angle strictly inside the positivity interval. By density
choose two of the indicated disks with center angles on opposite
sides of the fixed angle, a fixed distance from it and from the
endpoints. In the sector between their radial lines consider

$$
                    u_n=(-w_n/h_n)_+ .
$$

In $c-2\epsilon\le r\le c+D\epsilon$ the upper circular edge has
$u_n=0$ and the lower one has $u_n\le C\epsilon^{-P}$.
Each of the two radial sides is controlled by (2) at the two
ends and has zero data through the solid middle. Comparison for
the thin sector with a fixed multiple of
$\epsilon^{-P}\cos(2(r-c))$ thus gives $u_n\le C\epsilon^{-P}$
everywhere in that sector, including the zero extensions.
This step has eliminated the possibly exponential factor $1/h_n$
on the sides.

In a fixed smaller neighborhood of the chosen point on $r=c$,
$u_n$ is therefore bounded by $C\epsilon^{-P}$, vanishes for
$r>c+D\epsilon$, and is bounded by $C(c-r)^{-P}$ for
$r<c-2\epsilon$. Apply the averaging argument of Section 4 of
[the thin layer proof](a-thin-layer-with-one-opening.md).
Starting at a large value $m$, each step doubles the value at
cost at most $C(\epsilon+m^{-1/P})$ in distance. Here only
$O(1+|\log\epsilon|)$ steps are needed, so the total cost is
$O(\epsilon(1+|\log\epsilon|)+m^{-1/P})$. It tends to zero if
the starting value diverges. This proves a uniform local bound,
and the same mean inequality at the limiting circle gives

$$
              \Re(\exp(i\beta)p)\ge0
                  \quad\text{where }\Re(\exp(i\beta)g)>0
                  \quad\text{on }I .
$$

Varying $\beta$ gives $\overline p g-p\overline g=0$ on $I$.
Both sides are real analytic in the angle, by the finite sum
for $p$ and the factorially decreasing coefficients of $g$.
Hence the equality holds everywhere. This contradicts (6) of
the thin layer proof.

[Checks](check_disk_row.py) give elementary bounds for the
tip clearance and the comparison in the scaled strip.

**What worked.** One radial line through a solid disk controls
a full side of a sector. Two such lines turn the exponential bound
for the unwanted sign into a polynomial one, without any estimate
of transmission through a gap.

**Where this stops.** This argument needs enough components that
reach both edges and have controlled tips. The central obstacles
may be nonsymmetric, but they must still approach the specified
circles, and the exceptional layer radii in (1) of the previous
result remain excluded.
