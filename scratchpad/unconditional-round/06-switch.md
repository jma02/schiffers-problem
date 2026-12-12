# Two curved zero walls at every jet order of an exposed switch

Fix $k>0$, $d\in S^{n-1}$, and $n\ge2$. Two independent real Helmholtz germs can vanish on exactly two strictly convex transverse sheets along their **whole compact intersection**. One can also prescribe any finite order of that complex germ along the whole intersection for a field with precisely the incident plane $e^{ikd\cdot x}$ and an outgoing remainder generated in the common material. These are distinct realizations. The first has exact zero walls locally. The second has the prescribed incidence globally and reproduces the wall zeros only through the specified order.

## Exact common zero walls

Put $s=x\cdot d$, $\rho=|x-sd|$, and use rotational parabolic coordinates $s=(u^2-v^2)/2, \rho=uv$, with $u,v>0$. Fix $a,b>0$. The two walls $u=a,v=b$ have meridian graphs

\[
 s=a^2/2-\rho^2/(2a^2),\qquad s=-b^2/2+\rho^2/(2b^2).
\]

They meet orthogonally on the sphere $M=\{\rho=ab,\ s=(a^2-b^2)/2\}\cong S^{n-2}$. For $n=2$ this gives two switch points. Both second fundamental forms are definite with the appropriate orientations. The meridional curvature magnitudes at the seam are $a/(a^2+b^2)^{3/2}$ and $b/(a^2+b^2)^{3/2}$. Their ratio and common scale can be chosen independently.

For real $t$, take $f_t(a)=g_t(b)=0, f_t'(a)=g_t'(b)=1$ and solve

\[
 f_t''+\frac{n-2}{u}f_t'+(k^2u^2-t)f_t=0,\qquad
 g_t''+\frac{n-2}{v}g_t'+(k^2v^2+t)g_t=0 .
\]

Then $V_t=f_t(u)g_t(v)$ solves Helmholtz. Indeed, on rotation-invariant functions $(u^2+v^2)\Delta=\partial_u^2+(n-2)u^{-1}\partial_u+\partial_v^2+(n-2)v^{-1}\partial_v$, by the cylindrical Laplacian and the planar quadratic coordinate map. All functions are real analytic on a neighborhood of the entire seam, which lies a positive distance from the axis. Their extension to the axis is unnecessary.

Write $h=u-a, j=v-b$. Each $V_t$ equals $hj$ times an analytic unit near $M$. The ODE gives

\[
 V_t-V_0=\tfrac t6 hj(h^2-j^2)+O((|h|+|j|)^5).
\]

Thus $V=V_0+i(V_1-V_0)$ has independent quadratures of orders two and four, and its complex zero set in the collar consists of exactly the two paraboloids. Their tangent cones, both curvatures and every higher derivative are compatible. At a switch a $C^1$ wall carried by this zero set must follow one of the two sheets through the switch, since the two tangent planes differ. These germs give no third smooth sheet. In the plane a general rational crossing angle $p\pi/q$ requires the two independent native orders after cancellation to be distinct multiples of $q$. The example realizes the smallest such orders for $q=2$. For general $n\ge3$ tangential variation can change the order after cancellation. For instance $e^{i\beta x_3}J_q(\sqrt{k^2-\beta^2}\,r)\sin(q\theta)$, with $0<\beta<k$ and polar coordinates in the first two variables, has real orders $q,q+1$ at the origin. [Planar boundary expansions](../../finite-list/finite_list.tex#L23350) · [Three-dimensional edge constraints](../../Schiffer_Ansh/scratchpad/three-dimensional-crossing-edges.md)

## Exact plane incidence with all jets through a prescribed finite order

Take the hypograph of the first paraboloid and epigraph of the second. Their common material is a compact convex lens with rim $M$. Cap each body smoothly away from the entire lens to obtain compact convex solids $D_1,D_2$. Explicitly, to the respective defining functions $s-a^2/2+\rho^2/(2a^2)$ and $-s-b^2/2+\rho^2/(2b^2)$, with material on the nonpositive side, add respectively $\chi(-s),\chi(s)$. Choose a smooth nonnegative convex function zero on a half-line containing all the values of $\pm s$ in the lens, and growing quadratically at $+\infty$. The defining functions are convex and coercive with negative minimum, so their zero levels are regular. The original lens and its sole transverse rim persist. The common exterior sector at each rim point escapes by increasing $\rho$ at fixed $s$.

Fix a small rotation-invariant ball $B$ centered on the axis strictly inside the lens. For each integer $N\ge0$ there is a field

\[
 U_N=e^{ikd\cdot x}+w_N,
 \qquad j^N_M U_N=j^N_M V,
\]

where $j^N_M$ means **all ambient derivatives through order $N$ at every point of $M$**. The remainder is a finite complex linear combination of outgoing fundamental solutions averaged over source orbits in $B$. Thus its compact source is a finite sum of orbit measures inside both solids. The resulting field is smooth on the axis away from its sources.

Here is the interpolation argument. Use the group $O(n-1)$ fixing the directed axis, including the reflection for $n=2$. Invariant solution jets on $M$ are determined at one point $p\in M$, because the group is transitive there. Their complex dimension is at most $2N+1$. At $\rho>0$, the meridional equation expresses the second $s$-derivative and its derivatives in terms of $s$-orders zero and one, giving $N+1+N$ entries. Suppose a functional on these jets kills every averaged outgoing pole from $B$. Extend it to a linear combination of ambient derivative evaluations at $p$, then average that distribution over its orbit to obtain $T$ supported on $M$. Its outgoing potential $G_k^+*T$ vanishes on $B$, by symmetry of the kernel and the assumed annihilation. Unique continuation makes it zero off $M$, whose complement is connected also for $n=2$. Its support is now contained in $M$. Applying the Helmholtz operator to this potential gives $T$ up to the fundamental solution's sign convention. Hence $T$ annihilates every local Helmholtz germ on a neighborhood of $M$, by testing with the germ times a cutoff equal to one there. This proves spanning in the finite-dimensional jet space. Apply it to $V-e^{ikd\cdot x}$, using at most $2N+1$ source orbits.

For these very solids, every traveling plane actually separates the pair. If their far fields agreed, the native total for $D_1$ would vanish on the exposed $v=b$ paraboloid. Fix a radial direction and continue along that real analytic meridian for $\rho>ab$. Its height is strictly above the entire hypograph defining $D_1$ at that radius, so it stays in the physical exterior all the way to infinity. The scattered field tends to zero there and the incident plane has modulus one. This contradicts the continued zero. Thus the finite-order construction cannot be upgraded by imposing the exact Dirichlet trace on both complete walls.

The switch test by itself does not exclude the crossing alternative for the isolated pair. Extending the escaping-zero argument would require a path on a continued wall that reaches infinity in a native exterior. Arbitrary bounded $C^2$ walls need not provide such an explicit continuation. In the strictly nested alternative there is no exposed transverse seam to test. [Isolated pair reduction](../../finite-list/finite_list.tex#L9377)
