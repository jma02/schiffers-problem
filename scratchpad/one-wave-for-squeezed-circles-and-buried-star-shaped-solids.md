# A geometrically squeezed circle separates all buried star-shaped solids at every frequency

Fix \(0<b<R\) in the plane. There exists \(\epsilon=\epsilon(b/R)R>0\) such that every pair of smooth sound-soft solids satisfying
\[
 K\subset\overline B_b,\qquad
 \overline B_{R-\epsilon}\subset O\subset\overline B_{R+\epsilon},
\]
with connected exteriors and \(K\) star-shaped about some point, has different complete far fields at **each** \(k>0\) and **each** single traveling incidence \(d\). There is no common bound on either wall's curvature, perimeter, derivatives or analytic continuation radius. Both solids may vary with the frequency. In particular the statement applies to asymmetric analytic ovals with relative burial depth as small as prescribed. The squeeze width depends on that depth.

## On a compact positive band the inner solid can collapse to a screen

Suppose instead that \(\epsilon_j\downarrow0\) and take matching \(K_j,O_j,k_j,d_j\). Scale to \(R=1\). First suppose \(k_j\to k\in(0,\infty)\) and \(d_j\to d\). Pass to a Hausdorff limit \(K_*\) of the compact connected \(K_j\), and a limit of their star centers. The compact limit is star-shaped about this point. Its exterior is connected because every exterior point can escape radially outward from the center. The limit is allowed to have empty interior.

On a fixed truncating disk the Dirichlet spaces for \(K_j\) converge in the sense of Mosco to the Dirichlet space for \(K_*\), by the planar domain theorem of Šverák. With zero outer-boundary data the complementary component count is at most two. A cutoff supported away from the outer circle and equal to one near every obstacle transfers the result to a free outer trace. The physical inner totals, extended by zero on the solids, are uniformly bounded in local \(H^1\) by the star-shaped multiplier on this band. Their weak limit has zero quasi-continuous trace on \(K_*\), solves the equation elsewhere, and is the physical limit with the limiting incidence. Indeed test against compact fluid tests, and pass the outgoing condition on a common free circle by interior regularity and continuity of its Dirichlet-to-Neumann map. The limit exterior is connected and exterior uniqueness identifies the solution. Interior estimates give smooth convergence on compact subsets of that exterior. [Šverák's theorem and its extension, Theorem 5.9](https://mate.dm.uba.ar/~jfbonder/papers/Sverak.pdf) · [Truncation and scattering compactness](../Schiffer_Ansh/scratchpad/planar-hausdorff-nonzero.md)

The inner total vanishes on \(\partial O_j\) by nesting. Every ray from zero meets this wall at a radius tending uniformly to 1 by the squeeze. Uniform convergence across this free annulus makes the limiting total vanish on the whole unit circle. It therefore agrees outside the disk with the disk's physical total \(G\). The disk calculation continues \(G\) real analytically throughout the punctured plane and proves that all its real zeros in \(0<|x|<1\) are locally discrete. Indeed a nonconstant-radius zero arc is excluded by the angular-fiber argument, and a second constant-radius arc by the high angular orders. Since the exterior of \(K_*\) remains connected after removal of the origin, unique continuation gives agreement with \(G\) throughout that punctured exterior. [Continuation and common-zero proof, Experiments 1–3](../Schiffer_Ansh/scratchpad/soft-disk-angular-fibers.md)

If \(K_*\) is a point, it is polar. Its physical total is the incident plane wave, which has no zeros. Otherwise choose a boundary point \(p\) distinct from both centers with \(G(p)\ne0\). A nondegenerate compact star-shaped set has uncountably many boundary points. If it has empty interior its boundary contains a whole segment. If it has interior, radial projection of its boundary from an interior point covers a circle. The discrete residual zeros are countable. Choose a small ball \(V\) about \(p\) on which \(G\) is smooth and nonvanishing. The quotient of the zero-extended weak limit by \(G\) belongs to \(H^1(V)\). It equals 1 on \(V\setminus K_*\) and is zero quasi-everywhere on \(V\cap K_*\). An \(H^1\) function taking just the values zero and one almost everywhere has gradient zero and is constant on the connected \(V\). The ball meets the open exterior, so the quotient equals 1 quasi-everywhere in \(V\). This contradicts the nonpolar subsegment from \(p\) towards the star center in \(V\cap K_*\). This argument covers solid limits with radial slits or thin spikes. For \(k_j\to0\), small-capacity uniqueness applies uniformly because all the inner solids lie in \(B_b\). [Small-capacity theorem](../Schiffer_Ansh/scratchpad/capacity-all-dimensions.md)

## High frequency and the indicator of the moving outer solid

Suppose \(h_j=1/k_j\to0\). Rotate the configurations so the incidence \(d\) is fixed. Choose \(b<a<t_0<t_1<1\). For the argument below, restrict observation to \(|x|<2\), \(v\cdot x>t_0\), with a unit normal \(v\) chosen so
\[
                0<v\cdot d<\tfrac12(t_0-a)/(2+a).
\]
Such a nearly transverse \(v\) exists in the plane. Write \(U_j=P_j+w_j\) in this cap, with \(P_j=e^{id\cdot x/h_j}\). The star-shaped multiplier gives uniform local bounds on \(U_j,h_j\nabla U_j\). Cut \(w_j\) off by a fixed function that vanishes near \(B_b\) and equals one outside \(B_a\). The resulting free outgoing volume potential has an \(L^1\) source of size \(O(h_j^{-1})\) supported in \(B_a\), by the same energy bound on the cutoff annulus. Hence in the cap every semiclassical momentum of \(w_j\) is a unit vector with
\[
                        v\cdot\xi\ge(t_0-a)/(2+a).
\]
In detail, localize smoothly in the cap and take a semiclassical Fourier transform in \(x\). The free kernel phase is \(|x-y|-x\cdot\xi\). Its gradient cannot vanish away from the displayed directions, since \(v\cdot(x-y)>t_0-a\) and \(|x-y|<2+a\). The separated outgoing kernel has a classical amplitude. Repeated integration by parts controls each forbidden compact frequency set to arbitrary order, including the source's fixed inverse power of \(h_j\). Ellipticity gives rapid decay near fiber infinity. The momenta of \(P_j\) and \(w_j\) are disjoint. Thus, in this cap the local semiclassical measure of \(U_j\) is
\[
                         \mu=dx\,\delta_d+\mu_w,\qquad \mu_w\ge0,
\]
after passage to a subsequence. Both terms have strictly positive \(v\)-momentum. [Volume source and momentum separation](convex-silhouettes-without-curvature-bounds.md)

The measure \(\mu\) charges no part of the unit circle lying in the cap. It is supported on \(|\xi|=1\) and locally invariant under \((x,\xi)\mapsto(x+t\xi,\xi)\), since the physical field solves the free homogeneous equation across this whole cap. For a compact piece inside the cap take a small flow interval staying in the free region. Average the indicator of the spatial circle over this interval and use invariance and Fubini. A straight line intersects the circle at at most two times, even at tangency, so the average mass there is zero. The same holds for the limiting energy density of \(|U_j|^2+|h_j\nabla U_j|^2\), whose spatial measure is the projection of \((1+|\xi|^2)\mu\). The identity follows by interior ellipticity and compact frequency cutoff. It follows by first taking a fixed small neighborhood of the circle and then shrinking it that the energies in any shrinking such tubes, localized compactly in the cap, tend to zero. [Evans and Zworski, Theorems 5.4–5.5](https://math.mit.edu/~vwg/semiclassicalEvansZworski.pdf)

Take nonzero \(f\in C_c^\infty((t_0,t_1);\mathbb R)\), and put \(F(t)=\int_{-\infty}^t f(s)^2\,ds\). The current \(J_j=h_j\operatorname{Im}(\overline U_j\nabla U_j)\) has zero divergence wherever \(F(v\cdot x)\ne0\) inside \(O_j\), and vanishes on its wall by the matching assumption. Integration gives
\[
                          0=\int_{O_j}f(v\cdot x)^2\,v\cdot J_j\,dx .
\]
A smooth cutoff equal to one on \(B_{3/2}\) and supported in \(B_2\) may multiply the integrand since all \(O_j\subset B_{3/2}\) eventually. The symmetric difference of \(O_j\) and \(B_1\) lies in the shrinking circular tube. Its contribution tends to zero by the energy estimate just obtained. Approximation of the fixed disk indicator by smooth functions inside the cap uses the very same zero-boundary-mass fact. The right side therefore tends to
\[
 \int_{|x|<1}f(v\cdot x)^2(v\cdot\xi)\,d\mu
      \ \ge\ (v\cdot d)\int_{B_1} f(v\cdot x)^2\,dx>0.
\]
This contradiction completes the proof. Only the limiting circle entered the estimate for indicator convergence. The moving outer walls need no common local perimeter bound.

A buried obstacle with arbitrarily strong trapping need not satisfy the uniform annular field bound used here. For a fixed trapping obstacle the complementary [volume and inradius estimate](volume-and-width-of-a-trapping-obstacles-enclosing-rivals.md) applies with a constant depending on its geometry.
