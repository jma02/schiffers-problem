# Macroscopic planar stars with unrestricted soft rivals

Fix any radius \(R>0\) and finite band \(0<k\le K\), with no bound on \(KR\). For every sufficiently large integer \(m\), let \(S_m\) be the straight radial star made of \(m\) equally spaced segments of length \(R\) from the origin. **Every connected admissible true solid sufficiently near this fixed finite star in filled-set Hausdorff distance is identified from one prescribed plane wave, at every \(0<k\le K\) and every direction, against all admissible soft obstacles.** The true solid and rival need share none of the star's symmetries. The rival may be disconnected and its distance to the star is unrestricted.

## Experiment 1. An area-zero tree can approximate a positive-area disk closely enough

Let \(B_R\) be the reference filled disk. Some Hausdorff neighborhood \(\mathcal N\) of \(B_R\), among connected admissible planar solids, ensures that every matching rival lies inside the true solid for every \(0<k\le K\) and \(d\in S^1\).

For \(k\) bounded away from zero this is the uniform version of the [Hausdorff connected-nonzero theorem](planar-hausdorff-nonzero.md), since the disk's nonzero exterior is connected at every wave. Indeed if its shape neighborhood failed on a compact band, choose \(D_j\to B_R,\ k_j\to k_*,\ d_j\to d_*\). The same planar Mosco, common radiation truncation and elliptic estimates give convergence on compact physical exterior sets and uniform small outgoing tails. The disk field is nonzero on paths from almost every exterior point to infinity. Any extra bounded nonzero region therefore has exterior area tending to zero. Inside the limiting disk the original thin-channel energy bound for connected \(\bar D_j\) near \(\bar B_R\) excludes concentration of its normalized Dirichlet eigenfunction, exactly as in experiments 1 and 2 of that theorem, with \(k_j\le K\). Thus the true nonzero exterior is connected and every rival is contained. At sufficiently small \(k\) the small-capacity theorem after scaling to unit frequency already identifies every true shape in a common enclosing disk. [Small-capacity proof](capacity.md)

For \(m\ge3\), \(d_H(S_m,\bar B_R)=R\sin(\pi/m)\): project each point onto the nearest radial arm, whose available length reaches to the disk boundary. Consequently \(S_m\) lies strictly within the radius of \(\mathcal N\) about \(\bar B_R\) for all sufficiently large finite \(m\). Fix one such \(m\). The area of its \(\epsilon\)-neighborhood is at most \(m(2R\epsilon+\pi\epsilon^2)\). Choose \(\epsilon>0\) so the closed \(\epsilon\)-ball about \(S_m\) stays in the indicated disk neighborhood when restricted to admissible connected solids, and the area bound is strictly less than \(2\pi j_{0,1}^2/K^2\).

For every such true \(D\), a matching rival \(K'\) is contained in \(D\). If unequal, a discrepancy in \(D\) has area at least \(2\pi j_{0,1}^2/k^2\), which exceeds \(|D|\). Thus the two obstacles coincide. This construction uses the star's zero area *after* fixing its finite number of arms.

Equal spacing is unnecessary. Any finite star in \(\bar B_R\) with sufficiently small largest angular gap, with every arm extending to the boundary, works. More generally any compact area-zero connected tree sufficiently Hausdorff-close to a reference connected solid having the connected-nonzero property on the relevant compact wave band has the same property for thin connected admissible approximants, provided the reference's thin-channel Hausdorff theorem applies.

**What worked.** Many straight macroscopic arms enforce proximity to a disk where protrusions are excluded, while sufficiently thin physical ribbons around those arms retain too little total area to hold an interior rival discrepancy. Positive capacity and unbounded curvature of the thin approximants pose no difficulty in the plane. **Where it stops.** The required number of arms can depend on \(KR\). This argument does not give one finite star uniformly for unbounded frequencies, nor an unrestricted theorem for a prescribed three-arm Y with long separated arms.

## Experiment 2. Transfer connectedness to the limiting screen itself

For the same large-\(m\) conclusion one can also prove that the actual finite-energy screen \(S_m\) has connected nonzero exterior, uniformly for all \(m\) sufficiently large on each compact positive frequency band. Suppose otherwise, with \(m_j\to\infty\). By the same compactness theorem for connected removed sets the true screen fields tend to the disk field outside \(\bar B_R\). A bounded nonzero component \(C_j\) carries a zero-extended Dirichlet eigenfunction of eigenvalue \(k_j^2\). Continuous zero trace at a star junction follows by resolving each wedge in angular Dirichlet modes: its finite-energy modes behave as positive powers \(r^{n\pi/\gamma}\) for wedge angle \(\gamma<2\pi\); at a tip the usual \(r^{1/2}\) behavior suffices. For application to one \(j\) no uniform junction bound is required. The filled exterior region has area outside \(\bar B_R\) tending to zero by disk path access. For a normalized real eigenfunction \(v_j\) on \(C_j\) the planar \(L^4\) bound on a common truncating disk forces its mass there to tend to zero.

Inside \(B_R\), angular slicing in each radius gives the stronger explicit estimate

\[
\int_{B_R}|v_j|^2
  \le (2R/m_j)^2 \int_{B_R}|\nabla v_j|^2
  \le (2R K/m_j)^2 .
\]

Indeed each angular interval between neighboring radial arms has length \(2\pi/m_j\) and both of its endpoint traces are zero. Apply the ordinary interval Dirichlet inequality on circles to compactly supported test functions off the screen and use closure. The mass contradiction proves the claimed connectedness directly for the screen. For a fixed screen with connected nonzero exterior and zero area, the [slit-limit filled-union argument](soft-thin-planar-screens.md) then identifies every sufficiently Hausdorff-near connected true solid against arbitrary rivals.

**What worked.** Dense angular Dirichlet cuts give an explicit bound on how much of any discrepancy wave fits inside a sector disk. The exterior path convergence is the only qualitative part in this version. **Where it stops.** A single wide sector of a sparse star does allow low angular modes.
