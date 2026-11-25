# One connected planar obstacle against an arbitrary rival near the disk dipole

There is a universal \(\epsilon>0\) such that a prescribed traveling plane wave determines any connected planar sound-soft \(C^2\) solid among all admissible rivals in a known closed disk of radius \(R\) whenever
\[
                    0<kR\le j_{1,1}+\epsilon.
\]
Each candidate has connected exterior. The measurement is the full complex far field. The margin obtained here is qualitative.

The connected-true reduction leaves just a connected solid \(D\) and the rival \(D\mathbin{\dot\cup}L\), where \(L\) is a disjoint connected solid and the native total \(U_D\) vanishes on \(\partial L\). Scale to the unit disk \(B\), rotate the incident directions to a fixed direction and suppose such collisions occur at \(k_j\to a=j_{1,1}\) from above. Denote the common exterior total by \(W_j\). The existing chamber and screening estimates give
\[
 B_{1-h_j}\subset L_j^\circ,\qquad h_j\to0,\qquad
 D_j\longrightarrow\partial B\quad\text{in Hausdorff distance},\qquad
 m_j:=\omega_{D_j\cup L_j}^{\infty}(\partial L_j)\to0 .
\]
On compact subsets outside the closed unit disk, \(W_j\) converges smoothly to the disk total \(U_B\) at \(a\). The complex conormal \(q(t)=\partial_r U_B(e^{it})\) is smooth and nonzero everywhere. Each nontrivial real projection of the native total restricts to a nonzero Dirichlet eigenfunction of \(L_j^\circ\) at \(k_j^2\). [Connected-true reduction](strict-disk-enclosure-gap-for-connected-pairs.md) · [Chamber and guard estimates](exponential-darkening-of-a-detached-disk-chamber.md) · [Harmonic exposure estimate](complete-harmonic-screening-on-disk-arcs.md) · [Disk conormal certificate](../Schiffer_Ansh/scratchpad/disk_projective_flux_variation.py)

## The chamber occupies a single limiting guard angle

Let \(f_j\) be the conformal map from \(\{|z|>1\}\) onto the exterior of \(D_j\), fixing infinity with positive leading coefficient. Each map extends homeomorphically to its Jordan boundary. Since \(D_j\to\partial B\), the Carathéodory kernel at infinity is the exterior of the closed disk, also along every subsequence. Thus \(f_j\to\mathrm{id}\) locally uniformly there. For every fixed \(b>1\), the curve \(f_j(\{|z|=b\})\) encloses the full unit disk for large \(j\), by uniform convergence and winding number. Consequently the Jordan solids \(K_j=f_j^{-1}(L_j)\) lie in \(1<|z|<1+o(1)\). By conformal invariance their harmonic measure from infinity in the complement of \(K_j\cup\overline B\) is \(m_j\).

In fact \(\operatorname{diam} K_j\to0\). Otherwise a simple path inside \(K_j\) has angular lift spanning an interval of width bounded below, since its radial range tends to zero. After a subsequence one can choose a fixed subinterval \(I\) of positive width less than \(\pi/2\) in the lifted ranges, modulo full turns. Taking the path between its last visit to the first side before the first visit to the second side gives a crosscut of \(1<r<2,\ t\in I\). It lies below \(r=3/2\) eventually. Every path within the wedge from \(r=3/2\) to the inner circle crosses this subpath. Starting from infinity, Brownian motion first hits the circle of radius \(3/2\) uniformly in angle. Conditional on starting in the middle third of \(I\) there, its probability of reaching the inner circle before the other three sides of the wedge is bounded below by a positive constant, by positivity and continuity of this fixed harmonic measure. This implies \(m_j\) is bounded below, a contradiction. After another subsequence, \(K_j\) tends to a single point \(p\) of the conformal unit circle.

## A relative error bound in the physical collar

Write \(G_\Omega=(-\Delta_\Omega)^{-1}\) for the Dirichlet Green operator of a bounded planar domain. The Cranston–McConnell lifetime estimate gives an absolute constant \(C\) such that for every positive harmonic \(H\) in \(\Omega\),
\[
             G_\Omega H(x)\le C|\Omega| H(x).
\]
Indeed the expected lifetime under the Brownian Doob transform by \(H\) is \(2G_\Omega H(x)/H(x)\) for the Brownian generator \(\Delta/2\). The estimate holds for multiply connected domains as well. [Cranston and McConnell, 1983](https://doi.org/10.1007/BF00534989) · [Chung's proof, pp. 349–351](https://www.numdam.org/item/AIHPB_1984__20_4_349_0/)

Suppose \(F\) prescribes bounded real boundary data on a smooth bounded domain, and let \(H_F,H_{|F|}\) be the two harmonic extensions. Put \(\alpha=Ck^2|\Omega|<1\). The Helmholtz extension \(u\) with these boundary values satisfies
\[
             |u-H_F|\le \frac{\alpha}{1-\alpha}H_{|F|}.
             \tag{1}
\]
In fact the Neumann series \(\sum_{n\ge0}(k^2G_\Omega)^n H_F\) is dominated term by term by \(\alpha^n H_{|F|}\), using positivity and the lifetime inequality. It solves the boundary problem. The same inequality with \(H=1\) gives uniqueness in the bounded class through the resolvent equation.

Fix a small \(\eta>0\) and put \(b=1+\eta\), \(\ell=\log b\). Use the physical domain \(\Omega_j\) inside \(f_j(\{|z|=b\})\), exterior to both solids. Its area is at most \(\pi[(1+2\eta)^2-(1-h_j)^2]=O(\eta)\) for all sufficiently large \(j\), since the outer curve lies in \(B_{1+2\eta}\) and \(L_j\) contains the inner disk. Thus (1) has \(\alpha=O(\eta)\) with an absolute implied constant. Harmonic extensions in \(\Omega_j\) can be evaluated in the round annulus \(A_b=\{1<|z|<b\}\) with \(K_j\) removed. The area estimate used in (1) is in physical coordinates.

## An enclosing arc where one quadrature is positive

Choose a fixed unit phase \(e^{i\gamma}\) so that \(Q(t)=\Re(e^{i\gamma}q(t))\) equals \(|q(p)|\) at \(p\), identifying points and angles on the unit circle. Write \(w_j=\Re(e^{i\gamma}W_j)\). In conformal coordinates the outer data for this real field are
\[
   F_j(t)=w_j(f_j(be^{it}))
          =\ell Q(t)+O(\eta^2)+o_j(1).
\]
Here \(j\to\infty\) at fixed \(\eta\). The formula uses smooth exterior convergence, then radial Taylor expansion of \(U_B\). All data on the two solid walls are zero.

Let \(V_j\) be the harmonic extension in the *full* round annulus of \(F_j\) on the outer circle and zero on the inner circle. Put \(y=\log r\). Throughout this annulus,
\[
       |V_j-yQ(t)|\le (C\eta+o_j(1)/\ell)y,\qquad
       H_{|F_j|}^{A_b}\le C y
       \tag{2}
\]
for all sufficiently large \(j\) at fixed \(\eta\). Indeed the outer data error extends with bound \((O(\eta^2)+o_j(1))y/\ell\). In the flat cylinder \(0<y<\ell\), the Laplacian of \(yQ(t)\) is \(yQ''(t)\), whose inhomogeneous zero-boundary correction is bounded by \(\tfrac12\ell\|Q''\|_\infty y(\ell-y)\) by comparison. The final estimate follows from \(\|F_j\|_\infty=O(\ell)\) and radial harmonic interpolation.

Choose a fixed \(0<s<1/4\) small enough that \(Q(t)\ge c>0\) whenever \(|e^{it}-p|\le 2s\). Choose \(0<\eta<s/4\) sufficiently small for the errors proportional to \(\eta\) below. Write \(\Sigma=\{z\in A_b:|z-p|=s\}\). The change in the harmonic extension upon removing \(K_j\) obeys
\[
       |H_{F_j}^{A_b\setminus K_j}-V_j|
           \le \sup_{K_j}|V_j|\,\omega_{A_b\setminus K_j}^{z}(\partial K_j).
\]
The supremum tends to zero by (2) and \(K_j\to p\). On \(\Sigma\) the harmonic measure factor is at most \(C_{s,\eta}y\), uniformly in \(j\). To see this, the factor is a bounded harmonic function, zero on the inner circle, throughout a fixed neighborhood of each inner endpoint of \(\Sigma\) on the annulus side. For large \(j\) these neighborhoods miss \(K_j\). Odd reflection across the unit circle by inversion gives a bounded harmonic extension and hence a uniform gradient bound in smaller neighborhoods. Away from the inner endpoints \(y\) has a positive lower bound on \(\Sigma\). It follows that the change caused by \(K_j\) is \(o_j(1)y\) all along \(\Sigma\).

The positive extension of \(|F_j|\) only decreases when the hole is inserted. Equations (1) and (2) therefore bound the additional Helmholtz error by \(C'\eta y\) with \(C'\) independent of \(s,\eta,j\). Since \(Q\ge c\) on the angular projection of \(\Sigma\), we obtain
\[
                w_j(f_j(z))\ge(c/2)\log|z|>0
               \qquad(z\in\Sigma)
\]
after choosing \(\eta\) small and then \(j\) large. On the outer arc \(|z|=b,\ |z-p|\le s\), the boundary data themselves are positive by their Taylor estimate.

The conformal cap \(A_b\cap B(p,s)\) contains all of \(K_j\) for large \(j\). On the boundary of the physical image of this cap minus \(K_j\), the field \(w_j\) is nonnegative. The physical domain is contained in \(\Omega_j\), so its first Dirichlet eigenvalue exceeds \(k_j^2\) by Faber–Krahn and the small area bound. Testing with the negative part gives \(w_j\ge0\) throughout. In particular the native real projection has nonnegative outward conormal on the **whole** chamber wall, since it is zero there and agrees with \(w_j\) on its exterior side. Every individual wall is smooth, and the native total continues through it.

## The chamber conormal must change sign

Normalize this same native projection in \(L^2(L_j^\circ)\) by its positive norm, writing the result as \(v_j\). Its zero extension belongs to \(H^1_0(B)\) and has gradient norm \(k_j\). A subsequence converges strongly in \(L^2\) and weakly in \(H^1_0(B)\) to a unit function \(v\). Every compact subset of the open unit disk eventually lies in \(L_j^\circ\), so testing the equation there yields \(-\Delta v=a^2v\). Thus \(v\) is a nonzero real disk dipole. For every nonnegative smooth compactly supported test \(\phi\) in the plane, Green's identity and the conormal sign give
\[
   0\le\int_{\partial L_j}\phi\,\partial_{\nu_{L_j}}v_j\,ds
     =\int_B(\nabla v_j\cdot\nabla\phi-k_j^2v_j\phi)
     \longrightarrow\int_{\partial B}\phi\,\partial_r v\,ds .
\]
The radial derivative of a nonzero real disk dipole is a nonzero first angular harmonic and takes strictly negative values on an open arc. A test supported there gives a contradiction. This excludes every detached collision sequence at the endpoint. Combining it with the connected-true reduction and rescaling gives the stated universal strict margin.

## Additional shared components near the rim

The cap argument gives a conditional extension when the true obstacle has several components. Suppose there is a detached collision sequence with the same centered chamber estimate and disk limit for the common total. Suppose one connected true component \(D_j^*\) converges to the unit circle, and let \(f_j\) now normalize its exterior. In the coordinates of this component suppose \(K_j=f_j^{-1}(L_j)\to p\in\partial B\). Write \(J_j\) for the union of the preimages of **all** the other true components. If there exist two angles, one on either side of \(p\), whose fixed open neighborhoods on the circle miss the radial projections of \(J_j\) eventually, and throughout the intervening closed arc
\[
          \Re(e^{i\gamma}q(t))\ge c>0
\]
for some single phase, then such a sequence is impossible. This includes the case where \(K_j\) and all components of \(J_j\) cluster at one conformal point.

Indeed \(K_j\cup J_j\subset\{1<|z|<1+o(1)\}\), by enclosure of the physical unit disk by the conformal circles. The full-annulus comparison function \(V_j\) is consequently \(o_j(1)\) on their union. The harmonic extension after inserting all holes differs from \(V_j\) by at most this supremum times the harmonic measure of their union. On the radial cuts at the two stated angles that measure is \(O(\log r)\), by the identical reflection estimate, since fixed neighborhoods of their inner endpoints miss all holes. These two cuts and the two circles bound a sector containing \(K_j\). Its outer and side data have the required sign. All boundary pieces cut out by the other true components have zero data. Testing with the negative part again gives nonnegativity throughout the physical sector fluid and hence on the exterior side of the entire chamber wall. The same disk dipole contradiction applies. This condition allows the number, shapes and mutual distances of the additional shared components to vary.
