# A measured matrix restricts the star centers of buried candidates

Fix a smooth planar sound-soft Jordan host \(D\), a positive wavenumber and a traveling plane. From its physical conormal form the real column \(q_D=(\Re\partial_\nu U_D,\Im\partial_\nu U_D)^T\), and for each trial center set
\[
            M_D(c)=\int_{\partial D}(x-c)\cdot\nu_D\,q_Dq_D^T\,ds.
\]
If a strictly buried matching rival \(K\) is star-shaped about \(c\), then \(M_D(c)\) is positive definite. In particular the **whole material** of a convex buried rival lies in \(\{c:M_D(c)\succ0\}\), an open convex set specified by the measured native conormal. There is no restriction on curvature of the trial wall. For a star-shaped rival the restriction is on its star centers.

Indeed write \(u=(\Re U_K,\Im U_K)^T\) in \(\Omega=D^\circ\setminus K\). It vanishes on both walls, and its conormal on the outer wall equals the measured value (using the outward normal of the filled solid for each obstacle). Apply the Dirichlet Rellich identity for the multiplier \(x-c\) to each real linear combination and polarize:
\[
       M_D(c)-M_K(c)=2 k^2\int_\Omega u u^T dx .
\]
The right-hand side is positive definite. A nontrivial real combination cannot vanish on an open part of the shell because it would then vanish in the connected exterior of \(K\), in conflict with its traveling incident plane at infinity. The assumed star center gives \((x-c)\cdot\nu_K\ge0\), so \(M_K(c)\) is positive semidefinite. If a positive-area open window \(W\subset\Omega\) has been certified free from the known continuation, one may subtract \(2k^2\int_W uu^T\) from the measured matrix while retaining strict positivity when the shell outside the window still has interior. For a general non-star-shaped buried candidate the exact identity still quantifies the negative weighted pressure it must reproduce.

## A moderate-frequency nonconvex test

The [exploratory script](nonconvex_rellich_centers.py) uses the unmodified analytic radial host
\[
 r(\theta)=1+1.5e^{25(\cos\theta-1)}
                   +0.055\sin(2\theta)+0.03\cos(3\theta+0.4).
\]
It is a positive radial graph with a long upstream protrusion for negative axial incidence. Its curvature numerator changes sign. The script fits a layer of outgoing point sources buried on a contracted copy of the host to the incident wall data, differentiates the explicit fields, and checks the weighted matrices at points of the wall. The implementation uses NumPy and the platform Bessel library. The numerical angle is in degrees.

With 250 sources contracted by a factor of 0.81, the smallest eigenvalue along the wall at \(k=4\) was approximately \(-12.0\) for incidence angle \(90^\circ\), while the maximal collocation-independent Dirichlet residual was \(0.130\) on the finer grid and its tangential derivative residual was \(2.34\). At \(k=7\), \(220^\circ\), a value near \(-26.5\) occurred near \((2.383,0.212)\), but the trace error reached \(0.380\) and the tangential residual \(6.55\). At \(k=4\) under axial negative incidence the same trial gave positive sampled values. The physically relevant numerical signs of the candidate support cuts are **unverified**. The reproducible command for the two negative samples is `python nonconvex_rellich_centers.py --sources 250 --ratio .81 --frequency 4 7 --heading 90 220`.

**What worked.** The full two-quadrature matrix gives a deterministic shape restriction from a single prescribed wave. Known interior windows strengthen it through an exact positive-definite mass term.

**Where it stopped.** The narrow protrusion made the radial source ansatz inaccurate at moderate frequencies. A refined physical solve and a posteriori conormal error estimate would be necessary before claiming that it removes material from this example. The matrix alone does not exclude every star-shaped rival, and arbitrary non-star-shaped inner walls need not have a star center.
