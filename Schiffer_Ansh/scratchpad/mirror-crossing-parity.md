# Angle parity at locally mirror-related planar walls

Fix one plane wave at any positive frequency. Let two bounded planar $C^2$ obstacles have connected exteriors $E_1,E_2$, and use the same sound-soft or sound-hard boundary condition. Suppose their walls meet transversely at $p$ and that the local sector exterior to both obstacles belongs to the unbounded common exterior $G$. Assume Euclidean reflection $S$ in its tangent-angle bisector exchanges the two wall arcs in a neighborhood of $p$. In particular, it exchanges their local exterior sides. Let $\alpha=P\pi/Q\in(0,\pi)$ be the angle of this **common exterior** sector, reduced to lowest terms.

If $P$ is even, local equality of the measured far fields forces the total field on the common exterior sector to be **odd under $S$ in the soft case** and **even under $S$ in the hard case**. This yields the following all-frequency distinctions.

- If $D_2=S D_1$ globally, the soft obstacles have different data at every incidence. The hard obstacles have different data whenever the incident direction is not parallel to the reflection line.
- The same conclusions hold for merely locally mirrored walls whenever the sector belongs to the unbounded component of $E_1\cap S E_1$. This is automatic if $D_1$ is convex. The other obstacle need only satisfy the local hypotheses.
- In the soft case it also suffices that the bisector half-line pointing into the sector stays in $E_1$ for its entire positive length. In the hard case this same geometric condition distinguishes the obstacles whenever the incidence is not parallel to the line.

At hard parallel incidence the necessary symmetry is still testable on the data under either of the first two continuation hypotheses. Center coordinates on the reflection line. The far field must then be even under reflection in that line.

## 1. A reflection test on a genuine smooth exterior

Assume equal far fields. Rellich's lemma gives $U_1=U_2$ throughout $G$. In a small disk centered at $p$, form $W=U_2+U_1\circ S$ in the soft case, and $W=U_2-U_1\circ S$ in the hard case. This expression is defined and solves Helmholtz on the **entire local $E_2$ side** because the reflected physical exterior matches there. Each summand satisfies the respective homogeneous condition on the ordinary smooth wall of $D_2$.

Inside the common exterior sector $W$ is respectively even or odd, since there $U_2=U_1$ and reflection preserves the sector. Both wall rays bounding the common sector satisfy the same zero boundary or normal condition for $W$ by this symmetry. In the hard case $W(p)=0$ by continuity from the common exterior. The soft boundary condition gives the same zero directly.

If $W$ is nonzero, choose a nonzero real projection $w$. Use polar coordinates centered at $p$ with the true smooth tangent ray on $\theta=0$ and the other ray at $\theta=\alpha$. At a zero on a $C^2$ Dirichlet or Neumann wall, a nontrivial real solution has the one-sided leading expansion $w=r^n T_n(\theta)+o(r^n)$, with the corresponding differentiated expansion and an integer $n\ge1$. Here $T_n$ is a nonzero multiple of $\sin(n\theta)$ or $\cos(n\theta)$, respectively. Indeed a local conformal boundary chart flattens the wall. Odd or even reflection gives a full-disk equation with bounded potential, where the planar strong unique continuation and harmonic leading term apply. The chart is differentiable with similarity differential at the point. [Helffer, Hoffmann-Ostenhof and Terracini, Theorems 2.1 and 2.3](https://www.numdam.org/item/10.1016/j.anihpc.2007.07.004.pdf)

At the other wall the value condition in the soft case and the normal condition in the hard case both give $\sin(n\alpha)=0$. Hence $Q\mid n$. For even $P$ it follows that $\cos(n\alpha)=1$. Reflection about the bisector sends $\theta$ to $\alpha-\theta$, so

$$
\sin(n(\alpha-\theta))=-\sin(n\theta),\qquad
\cos(n(\alpha-\theta))=\cos(n\theta).
$$

These leading terms have the opposite parity to $w$ in both cases. This contradiction proves $W=0$ locally. In particular $U_1=-U_1\circ S$ on the sector for soft walls and $U_1=U_1\circ S$ there for hard walls.

**What worked.** The local reflection combines two physical fields into one solution on a smooth half-neighborhood at $p$. Thus the leading harmonic degree is an integer even though the sector itself has a corner. The two physical fields need only be $C^2$-wall solutions. **Where it stops.** For odd $P$, integer angular harmonics of both parities occur among the permissible vanishing orders.

## 2. Compare the forced symmetry with the incoming wave

If the obstacles are global reflected copies, $W$ is a solution throughout $E_2$, hence vanishes there by continuation. At infinity this makes the corresponding sum or difference of the two entire incident plane waves outgoing. An entire outgoing Helmholtz solution is zero by the flux identity and Rellich's lemma. The sum cannot vanish identically because on the full fixed line it is twice a plane wave. The difference vanishes identically precisely when the incident direction is parallel to the fixed line.

Under the second hypothesis, instead continue $U_1\pm U_1\circ S$ through the unbounded component of $E_1\cap S E_1$ directly from the sector. This gives the same entire incident combination and contradiction. For a convex true obstacle, its closure and its reflected closure share $p$ and are both convex. Their union is star-shaped about $p$. Every exterior point can reach infinity along its ray from $p$, since meeting either solid farther out would put the original point in that solid by convexity. The complement is therefore connected.

For the third hypothesis, let $e$ be the unit vector on the specified bisector half-line. At all small $t>0$, the local parity gives $U_1(p+te)=0$ in the soft case and $\partial_{\nu_S}U_1(p+te)=0$ in the hard case, where $\nu_S$ is a fixed unit normal to the line. Each is real analytic along the open ray in $E_1$, so it vanishes for all $t>0$. At infinity a soft incident plane wave has modulus one, and its hard normal derivative has modulus $k|d\cdot\nu_S|$. The scattered field and its first derivatives decay along the ray, which yields the asserted distinctions.

**What worked.** One accessible reflected wall pair enforces a definite symmetry on a physical wave. In the soft case this requires an impossible incident-wave parity at every angle of incidence. **Where it stops.** For hard parallel incidence, the incoming field already has the required even parity. For arbitrary nonconvex locally mirrored walls, a bounded reflected common-exterior component can obstruct the continuation.
