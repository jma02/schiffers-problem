# How large must the last rival be?

Fix a prescribed traveling plane wave and its full complex far field in the plane. Suppose the true sound-soft obstacle fits in a disk of radius \(2.367/k\). Take both obstacles to be bounded regular closed solids with connected exterior and the variational Dirichlet boundary condition. Regular closed means that the solid is the closure of its interior. For one-sided \(C^{1,\mathrm{Dini}}\) walls the list has at most two members. The radius below measures the smallest disk containing a second member, with its center chosen independently of the true disk. [Two-candidate theorem](231-list-two.md)

Work in units with \(k=1\). Put \(a=2.367\), and let \(O(b,d)\) be the interior of the union of the closed radius-\(b\) disk centered at the origin and the closed radius-\(a\) disk centered at \((d,0)\). Write \(\lambda_3\) for the third Dirichlet eigenvalue, counting multiplicity. Define

\[
 b_* = \inf\{ b>0 : \lambda_3(O(b,d))\le1
                         \text{ for some }0\le d\le a+b\}.
\]

**Rival-radius theorem.** There is a single \(\eta>0\) such that every distinct rival has minimum enclosing radius greater than \((b_*+\eta)/k\), and \(3.807<b_*<3.815\). The same \(\eta\) works for every obstacle and incident direction in the stated class.

The meaning of \(b_*\) is geometric. A rival requires a bounded chamber of fluid carrying three independent Dirichlet trials. At \(b_*\), the two enclosing disks can first accommodate three trials of the required energy. The additional gap uses the prescribed traveling wave. The proof gives no numerical value for the gap.

## Which mode becomes available first?

Reflect across the line of centers. The earlier lower-radius certificate excludes three modes for every separation when \(b=3.807\). At \(b=3.815\) and \(d=3.45\), three explicitly inscribed trials have maximum Rayleigh quotient strictly below \(0.9999\), even with the small radius reduced to \(2.36\). [Lower certificate](231-list-two.py) · [Upper certificate](221-two-disks.md)

The new certificate partitions all separations from zero through \(a+3.815\) into 25 intervals. For each it encloses the entire swept region at \(b=3.815\). On 13 intervals there are at most two modes through one. On each of the 12 remaining intervals there are at most two even modes and at most one odd mode through one. Two independent **even** trials have Rayleigh quotient strictly below one throughout each of these intervals, for every \(3.807\le b\le3.815\). For the latter assertion use the disk of radius \(3.807\) and an inscribed small disk centered at the interval midpoint with its radius reduced by half the interval width. Each upper-half mesh sector fits in one of these disks. Even reflection of the upper triangulation doubles its mass and energy and gives conforming trials on the full union. The count uses cut-cell bounds. The inscribed trial inequalities use integer arithmetic after trial selection. [Parity certificate](321-critical-disks.py) · [Cut-cell bound](205-symmetric-count.md)

Every separation where three modes might fit lies in the transversely overlapping range \(2\le d\le5\). On that range the ordered eigenvalues are continuous in \((b,d)\). For the upper limit use a compactly supported smooth approximation of a finite trial space. For the lower limit take orthonormal trial eigenfunctions, extend by zero to a common large disk and use weak \(H^1\) and strong \(L^2\) compactness. The limits vanish outside the limiting closed union and belong to \(H^1_0\) of its interior by its Lipschitz boundary. Thus the infimum is attained, lies strictly between the certified endpoints, and at every minimizing separation \(d_*\) the third eigenvalue equals one. At such a separation there are exactly two strict lower modes, both even. The eigenspace at one is one-dimensional and odd.

## A physical field would have to contain that odd mode

Suppose distinct matching pairs have rival radii \(b_j\to b_*\). Translate and rotate each pair into the disk coordinates above, and absorb any constant phase in the total field. After passage to a subsequence the incident directions converge. Disjoint enclosing disks would give equality on the whole joint exterior and let the two fields glue to a free-space solution, which would equal the incident plane by free-space radiation uniqueness. Its zero extension across either solid, divided by the nowhere zero incident plane, would then be the indicator of its exterior. Such a nonconstant indicator cannot be locally Sobolev on the whole plane. The center separations therefore have a convergent subsequence. [Disjoint-disk argument](199-rival-radius.md)

Write \(U_j\) for the true total field. A distinct rival with material outside the true solid gives a bounded connected component \(C_j\) of the native nonzero set, lying in \(O_j=O(b_j,d_j)\). To see this with rough walls, let \(G_j\) be the unbounded common exterior. Within the true fluid, \(\mathbf{1}_{G_j}U_j\) is locally Sobolev by component projection of the rival's zero extension and equality on \(G_j\). Dividing by \(U_j\) on a connected nonzero chamber gives a Sobolev indicator, hence a constant almost everywhere. Regular closedness supplies an open ball of rival material in the true fluid. Take the chamber of a nonzero point in that ball. The indicator is zero there, so the chamber misses \(G_j\). The exterior of the union of the two disks is connected and belongs to \(G_j\), proving the claim. A proper rival contained in the true solid would instead give a chamber of the rival inside the true disk alone, which has first eigenvalue greater than one. [Component and nesting arguments](314-exterior-phase-volume.md)

On \(C_j\) put \(u_j=\Re U_j,\ v_j=\Im U_j,\ \rho_j=|U_j|\). The first two functions are independent real Dirichlet eigenfunctions at one. They belong to \(H^1_0(C_j)\) by zero extension and component projection, including for rough native walls. The modulus also belongs to this space. Write \(Q(f)=\int_{C_j}(|\nabla f|^2-f^2)\), and use the same letter for its bilinear form. Testing the two eigenfunctions gives \(Q(u_j,f)=Q(v_j,f)=0\) for every chamber test. Subtracting the modulus energy from the sum of the two quadrature energies gives
\[
 -Q(\rho_j)=\int_{C_j}\frac{|J_j|^2}{\rho_j^2},\qquad
 J_j=\Im(\overline{U_j}\nabla U_j).
\]
The current \(J_j\) is analytic in the connected true exterior and tends to the nonzero incident current at infinity. It therefore cannot vanish on the whole chamber. The modulus has strictly negative shifted energy, so these three functions span a three-dimensional space with Rayleigh quotient at most one. In particular \(\lambda_3(O_j)\le1\), and the limiting separation is minimizing by the certificate and continuity above. Put \(O=O(b_*,d_*)\). [Variational chamber restriction](312-rough-recovery.md) · [Modulus identity](33-phase-splitting.md)

Choose a real unit vector \(g_j\) in this trial space perpendicular in \(L^2\) to both strict lower modes of the **limiting** union \(O\), using zero extensions. The same compactness argument gives a unit limit \(g\in H^1_0(O)\). Its energy is at most one, and orthogonality forces equality. Thus \(g\) is an odd eigenfunction at one and \(Q(g_j)\to0\). Every interior ball in \(O\) has positive \(L^2\) mass of the nonzero analytic function \(g\), so every such ball eventually meets \(C_j\).

Let \(A\) be the limiting closed small disk and \(B\) the limiting open large disk. Off \(A\) the native fields have a subsequence converging locally in \(C^1\). Its limit \(U\) is the limiting incident plane plus an outgoing field. This follows by fixing coordinates at the small center for exterior compactness, then translating back. For a regular closed solid the same estimates follow by smooth outer approximation in any slightly larger disk. [Exterior collar compactness](191-all-size-planar-list.md#compactness-on-any-fixed-exterior-collar) · [Approximation for rough walls](319-dipole-rim.md)

The limiting current is analytic outside \(A\) and tends to the unit incident current at infinity. The open crescent \(B\setminus A\) contains a closed ball with nonempty interior where both the current and \(|U|\) are bounded away from zero. Eventually \(U_j\) has no zero there and the ball meets \(C_j\), so the entire ball lies in \(C_j\). Integrating over this one ball now gives \(-Q(\rho_j)\ge\tau>0\) uniformly along the sequence. In the chamber write \(g_j=t_j\rho_j+\Re(c_jU_j)\). Orthogonality for the shifted energy gives
\[
       -Q(g_j)=t_j^2[-Q(\rho_j)]\ \ge\ \tau t_j^2 .
\]
It follows that \(t_j\to0\), even if the pressure elsewhere in the chamber grows along the sequence. On the ball, the Gram matrix of \(\Re U,\Im U\) is positive definite. A vanishing real combination would continue to infinity and contradict the unit incident plane and decay of the scattered field. The unit norm of \(g_j\) and local boundedness of \(\rho_j\) therefore bound \(c_j\). Passing to a subsequence gives \(g=\Re(cU)\) on the ball with \(c\ne0\). The crescent is connected, so equality continues throughout it.

The **complex** field \(U\) vanishes on the exposed circular arc \(\partial B\setminus A\). Indeed, if it were nonzero at an arc point, take a ball around that point, disjoint from \(A\), throughout which \(|U|\) is bounded away from zero. The ball contains an interior subball of \(O\), so it meets \(C_j\) eventually. Local uniform convergence would put the entire ball in \(C_j\). It also contains a fixed point strictly outside the closed limiting union, hence outside \(O_j\) eventually. This contradiction gives the zero value along the arc without taking limits of obstacle boundary traces.

## Reflection contradicts a single traveling plane

Denote reflection across the line of centers by \(T(x,y)=(x,-y)\) and set \(S=(U+U\circ T)/2\). The crescent is invariant under \(T\). Oddness of \(g\) there gives \(\Re(cS)=0\), which continues throughout the connected exterior of \(A\). Write the limiting incident wave as \(e^{i(px+qy)}\), where \(p^2+q^2=1\). The incident part of \(S\) is \(e^{ipx}\cos(qy)\). Along the centerline at positive infinity,

\[
                  \Re(c e^{ipx})\longrightarrow0 .
\]

Since \(c\ne0\), this forces \(p=0\) and \(\Re c=0\). Thus \(q=\pm1\) and the even incident field is \(\cos y\). Its real projection after multiplication by \(c\) vanishes. The outgoing part of \(S\) has the same property, so it has constant complex phase. An outgoing solution of constant phase vanishes. After removing that phase the solution is real. Conjugation gives the incoming radiation condition as well, and Rellich's lemma gives zero. Hence \(S=\cos y\) outside \(A\).

But \(U\) vanishes on the exposed circular arc and the reflected arc, so \(S\) vanishes there. A circular arc cannot lie in the parallel zero lines of \(\cos y\). This excludes every sequence of physical rivals with \(b_j\to b_*\). The three-mode comparison had already excluded radii below \(b_*\). Choosing a smaller positive margin than the one furnished by this contradiction proves the strict uniform claim.

The unrestricted one-wave radius for the true obstacle is still explicitly \(2.3006/k\). At \(2.367/k\) this argument allows a sufficiently large second obstacle. For \(C^{1,\mathrm{Dini}}\) walls the entire list has at most two members. With arbitrary regular closed walls the radius obstruction applies separately to every rival. [One-wave radius](315-native-radius.md) · [Two-candidate bound](231-list-two.md)

Run from the repository root:

~~~sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/321-critical-disks.py
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/231-list-two.py --rival-radius --jobs 4
~~~
