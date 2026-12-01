# What one receiver misses at a Dirichlet wall

Fix \(k>0\), \(d\in S^{n-1}\), and \(n\ge2\). Let \(D\) be a bounded closed sound-soft solid with one-sided \(C^2\) boundary and connected exterior \(E_D\). It may have several components. Write \(G_D(x,y)\) for the outgoing Green function of \(-\Delta-k^2\) in \(E_D\), and \(g_D(\theta,y)\) for its **total** far coefficient, using \(r^{-(n-1)/2}e^{ikr}\). Mixed reciprocity gives
\[
 g_D(\theta,y)=c_{n,k} U_D(y,-\theta),
\]
where \(U_D\) is the total field for the indicated plane and \(c_{n,k}\ne0\) is the free fundamental solution's far constant. Thus matching full complex plane columns give identical \(g_D(-d,y)\) on the unbounded common exterior, including every derivative in \(y\). [Mixed reciprocity and the all-incidence comparison, §3](https://webdoc.sub.gwdg.de/ebook/e/2000/mathe-goe/habilita.pdf#page=94)

## A scalar that would suffice

Let \(A\subset S^{n-1}\) be any measurable receiver set of positive surface measure. For an exterior pole \(y\) define the radiated power into \(A\) by
\[
 P_{D,A}(y)=\int_A |g_D(\theta,y)|^2\,d\theta .
\]
**Proposition.** Knowledge of this one real function on any nonempty open set of pole positions in the unbounded common exterior distinguishes every two distinct solids in the stated class.

Indeed, \(P_{D,A}>0\) at every exterior point. If it vanished, angular real analyticity would give zero total point-source far field on the entire sphere. Rellich and continuation in the punctured exterior would then contradict the fundamental singularity. Conversely, \(P_{D,A}(y)\to0\) as \(y\) approaches a Dirichlet wall. This follows from mixed reciprocity and the zero boundary trace, uniformly over the compact sphere of incident directions by continuity of the exterior solution operator and local boundary regularity. Interior analytic estimates for the family \(U_D(\cdot,-\theta)\), uniform in \(\theta\) on each compact interior ball, give real analyticity of \(P_{D,A}\) in \(y\).

Equality of powers on the given open set therefore extends throughout the unbounded common exterior. For two distinct regular closed solids, after exchanging labels take a point of \(D_1^\circ\cap E_2\) and join it to infinity in \(E_2\). Traveling from infinity, a first contact with \(D_1\) gives a wall point in \(E_2\) reachable from the common exterior. There the limiting powers are zero for \(D_1\) and strictly positive for \(D_2\), a contradiction. In the plane one may even use a positive, summable weighted sum over infinitely many distinct receivers. An analytic function on the circle which vanishes at all of them vanishes identically.

At full aperture the observable is a regular Green diagonal,
\[
 \operatorname{Im}G_D(y,y)
 :=\lim_{x\to y}\operatorname{Im}G_D(x,y)
 =k P_{D,S^{n-1}}(y).
\]
The singular part of the free fundamental solution is real. To check the identity, apply Green's second identity to the outgoing total and its conjugate, or first take two distinct poles and then merge them. The physical wall term is zero and the outgoing flux on a large sphere gives \(2ik\int |g_D|^2\). The prescribed measurement supplies just the sample at \(-d\) of the integrand for each \(y\).

## An exactly blind row with a wall pole and a diagonal gap

Take concentric balls \(B_a\Subset B_b\), and let \(R\) reflect in a hyperplane through their center parallel to \(d\), choosing the center as origin. Use subscripts \(a,b\) for their Dirichlet kernels. Compare the actual ball \(B_b\) with the self-adjoint direct sum of the **even** sector of the exterior Dirichlet Laplacian for \(B_b\) and the **odd** sector for \(B_a\). On the exterior of \(B_b\) use the usual sum of the two spatial fields. The resulting Green kernel is
\[
 G_*(x,y)=\tfrac12\bigl(G_b(x,y)+G_b(x,Ry)\bigr)
          +\tfrac12\bigl(G_a(x,y)-G_a(x,Ry)\bigr).
\]
Reflection covariance gives symmetry in the poles. The mirrored free singularities cancel, leaving the ordinary single source. The scattering matrix is the orthogonal direct sum of the two ball scattering matrices on their respective parity sectors, hence unitary. The plane \(e^{ikd\cdot x}\) is even, so its whole scattered column is the nonzero physical column of \(B_b\). Also \(g_*(-d,y)=g_b(-d,y)\) for **every** exterior pole since an odd outgoing field vanishes in that receiver direction. The measured total vanishes on the whole sphere \(\partial B_b\).

Choose \(p\in\partial B_b\) off the reflection plane. For each fixed \(x\in E_{B_b}\), symmetry and the Dirichlet trace give
\[
 \lim_{y\to p}(G_*-G_b)(x,y)
       =\tfrac12\bigl(G_a(x,p)-G_a(x,Rp)\bigr).
\]
As \(x\to p\) this has the free pole with coefficient \(1/2\), since \(p\ne Rp\) and both points are regular exterior points of \(B_a\). Moreover the full-aperture power identity applies in the two orthogonal sectors, so
\[
 \lim_{y\to p}\operatorname{Im}(G_*-G_b)(y,y)
   =\frac{k}{4}\,\|g_a(\cdot,p)-g_a(\cdot,Rp)\|_{L^2(S^{n-1})}^2>0.
\]
To see strict positivity, a zero far difference would force the outgoing Green difference of two distinct sources to vanish away from both poles. Its pole at \(p\) contradicts that conclusion. Thus exact equality of the measured row, even at every frequency and with its entire nodal sphere, coexists with both the boundary-pole singularity and a nonzero diagonal discrepancy.

The second system assigns different walls to different reflection sectors. A genuine competing Dirichlet solid must impose the same local wall on every sector. The construction therefore rules out deriving the diagonal from reciprocity, radiation, losslessness and the measured nodal wall alone. For two genuine solids it remains to use their common boundary condition across all illuminations to exclude simultaneous blindness at the prescribed direction. The power proposition requires additional angular data. [Fixed-offset and finite-source analysis](../../Schiffer_Ansh/scratchpad/green-claim.md) · [Finite-list reduction](../../finite_list_short.tex)
