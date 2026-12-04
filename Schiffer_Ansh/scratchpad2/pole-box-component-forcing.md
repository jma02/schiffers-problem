# A finite collection of analytic wall poles forces separate buried components

Let \(W_0\) be a filled regular real-analytic planar Jordan body. Fix a positive integer \(M\) and a compact frequency interval \(I\Subset(0,\infty)\). There is one finite set of prescribed marks in the [meromorphic pole perturbation](pole-marks-support.md), defining analytic Jordan solids \(W_h\to W_0\) in every fixed smooth norm, such that for all sufficiently small \(h>0\),

\[
 \begin{gathered}
   k\in I,\quad d\in S^1,\quad K\Subset W_h^\circ,\quad F_{K,k,d}=F_{W_h,k,d}\\
                     {}\Longrightarrow\quad
             K\ \hbox{has at least }M\hbox{ material components}.
 \end{gathered}
\]

The true wall, the perturbation, and the finite list of poles are fixed before choosing the one measured wave. No perimeter, curvature, area, or convex-cover bound is placed on the rival. A proper contained match with a wall contact is excluded by the separate [contact theorem](../scratchpad/contact-audit.md). A finite prescribed ceiling \(0<k\le k_{\max}\) follows as well, since the first Dirichlet eigenvalue of a fixed containing disk excludes strictly buried matches uniformly below its square root. The conclusion concerns contained competitors. Earlier natural-boundary constructions already prove qualitative density of unrestricted generators; here the entire specified one-parameter family with finitely many wall poles has the stated component count.

## 1. The fixed paths in wall parameters

Write the positively oriented parametrization as \(z=Z_0(t)\) for \(|t|=1\). After shrinking a collar, this map is holomorphic and univalent there. With \(a_h=e^{-1/h^2}\), the perturbations have the form
\[
             Z_h(t)=Z_0(t)+a_h\sum_i\frac{u_i t_i}{t-(1-h)t_i},
             \qquad |u_i|=|t_i|=1.
\]
The pole-mark theorem gives \(\operatorname{dist}(Z_0(t_i),K)\le Ch\) for every strictly buried equal-data rival, at all \(k,d\). Along compact parameter sets disjoint from the marked rim points \(t_i\), \(Z_h-Z_0=O(a_h)\) in every fixed holomorphic derivative norm on a slightly smaller neighborhood. On the whole real wall every fixed smooth derivative costs only a fixed power of \(h^{-1}\).

For one wave the true conormal of \(W_0\) cannot vanish identically on any open arc, by Cauchy uniqueness. At a regular point choose a real phase \(P_0=\operatorname{Re}(e^{i\gamma}U_0)\), an interval of angles \(J\), \(L>0\), and \(c>0\) such that the inward continuation satisfies
\[
                        P_0(Z_0(e^{-s+i\theta}))\ge cs,
                      \qquad \theta\in\overline J,\ 0\le s\le L .    \tag{1}
\]
The inward derivative at \(s=0\) is the nonzero conormal times a nonzero scalar. Analytic extension of the Dirichlet solution through the fixed analytic wall gives (1) by shrinking \(L,J\). These choices work on a neighborhood of the wave parameters with a common \(c\). Cover \(I\times S^1\) by finitely many such neighborhoods, using compact subpatches of them for uniform estimates. Each of their wall intervals can be shrunk to a nonempty subinterval with all chosen subintervals disjoint, by first choosing distinct points in the finitely many original open intervals. Shortening \(J\) retains its whole parameter neighborhood and positive \(L\).

Inside each selected interval choose \(M\) successive marked angles, interlaced with \(M+1\) unmarked angles \(\alpha_0,\ldots,\alpha_M\), one on either side of each mark. Use the finite union of these marks in \(Z_h\). Consider the real images under \(Z_h\) of

* the \(M+1\) spokes \(t=e^{-s+i\alpha_j}\), \(0\le s\le L\);
* one transverse segment \(t=e^{-L+i\theta}\), \(\alpha_0\le\theta\le\alpha_M\), reached by traversing the first spoke.

These finitely many compact paths avoid all limiting pole points in the parameter plane. Along each path \(Z_h\) and \(Z_h^*(1/t)\) converge holomorphically on fixed small neighborhoods, where a star conjugates coefficients and the parameter. The moving real curves are \(C^1\)-close to the corresponding embedded curves of the base chart. They lie strictly inside \(W_h\) except for the initial rim points. The reciprocal physical point \(Z_h(1/\bar t)\) lies in the exterior whenever \(s>0\). For \(s\) bounded away from zero these assertions follow by compact separation for \(Z_0\). Close to the rim they follow by univalence and transversality on fixed, unmarked crossing arcs. Uniform constants here may depend on the entire finite net. No assertion of univalence over the boxes containing the poles is needed.

## 2. Continuation is stable along a clean spoke and a transverse segment

For every one of the paths just described, the native total \(U_h\) continues as real Helmholtz germs along the real curve \(Z_h(t)\), converging in \(C^1\) there to the corresponding base continuation. There is also a rate. With all paths fixed, the error on each is \(O(e^{-c_1/h^2})\) for some \(c_1>0\), including first spatial derivatives. At a rim endpoint compare the two fields on their respective parametrized curves. On every fixed clean curve one may equivalently evaluate the base continuation at the moving physical point, with the same form of estimate. The statements hold uniformly on the compact wave-parameter patches above.

Here are details because a short-distance continuation estimate based on distance to the nearest pole alone does not prove the transverse assertion. Complexify \(x+iy=z,\ x-iy=w\) independently, and write \(V_{zw}=-(k^2/4)V\). Choose an anchor \(A\) just outside the appropriate unmarked starting arc and let \(F(z)=V(z,\bar A)\), \(G(w)=V(A,w)\). Their Goursat reconstruction is
\[
\begin{split}
 V(z,w)={}&F(z)+G(w)-V(A,\bar A)R(z-A,w-\bar A)\\
 &+\int_A^z R_1(z-y,w-\bar A)F(y)\,dy
   +\int_{\bar A}^{w}R_2(z-A,w-y)G(y)\,dy,\\
 &R(u,v)=\sum_{\ell\ge0}\frac{(-k^2uv/4)^\ell}{(\ell!)^2}.
\end{split}
\]
The formula follows by differentiation and the two initial traces. Both traces are native and holomorphic on exterior characteristic paths, because a boundary Green representation has a continued logarithm with factors \(z-y\) and \(w-\bar y\) away from the physical boundary sources. Fix the logarithm by continuation from the exterior anchor. On paths compactly inside the physical exterior the same outward conormal Green representation gives uniform convergence of these traces under smooth boundary perturbation. The source points, density, and path all vary continuously. [Detailed scalar reconstruction and reflection](../scratchpad/analytic-soft-all-waves-inner-probes.md)

To start across the wall, take a fixed sufficiently small unmarked sector about the starting angle. Here \(Z_h\) is uniformly holomorphic and univalent in a common complex neighborhood, with nonvanishing derivative. The zero Dirichlet wall data and local analytic elliptic regularity supply a common small complex neighborhood of the real crossing for the native fields pulled back in the local wall chart. The analytic boundary estimates are uniform since the chart and its inverse have common holomorphic bounds, the wavenumber stays bounded and the physical local \(H^1\) norms stay bounded. Compactness and uniqueness identify the local limit with the base germ.

For the stated rate, a smooth ambient diffeomorphism mapping the base real wall to the perturbed one differs from the identity in any fixed real \(C^r\) norm by \(O(a_h h^{-C_r})\). It may be taken to be the cutoff extension of the real boundary displacement in fixed tubular coordinates. On a bounded region with a fixed outer radiation Dirichlet-to-Neumann condition, invertibility of the exterior Dirichlet problem and elliptic estimates give the same type of estimate for the physical field and the pulled-back conormal in any prescribed finite norm. These estimates hold uniformly on any compact positive frequency band. On a fixed native real open box just outside the unmarked crossing, the two local analytic fields are thus \(O(a_h h^{-C})\)-close. Uniform holomorphic bounds imply \(O((a_h h^{-C})^\beta)\) on a smaller complex neighborhood of the crossing for some \(\beta>0\): in each complex coordinate apply the two-constants estimate on a disk slit along a real subinterval, successively in local real Cartesian coordinates, then propagate along a finite chain of overlapping complex polydisks within the common crossing neighborhood. Cauchy bounds give the same form of rate on smaller sets for first derivatives. The native exterior characteristic traces away from the crossing have error \(O(a_h h^{-C})\) directly from the Green integrals along paths remaining a fixed positive distance from the source wall. The known functions on the initial compact histories and the reciprocal paths accordingly converge exponentially.

On the continued wall graph \(z=Z_h(t),\ w=Z_h^*(1/t)\), impose \(V(z,w)=0\). Continuing the identity from the initial zero wall germ by the displayed reconstruction gives a scalar Volterra equation for \(F(Z_h(t))\). Its endpoint coefficient is one. Its other unknown contribution is an integral of \(R_1 F\,dz\) along the already traversed inner path, while \(G\) is a known native exterior trace on the reciprocal path. The conjugate parameter graph \(z=Z_h(1/\bar t),\ w=\overline{Z_h(t)}\) gives the transposed equation for the other inner trace \(G(\overline{Z_h(t)})\) with known outer \(F\). All kernels are entire and bounded on the fixed compact paths and small tubes about them. Path lengths and derivatives are uniformly bounded. Picard iteration gives unique analytic continuation locally at each endpoint and uniform continuous dependence by the Volterra estimate. These arguments work on a concatenated spoke and transverse path by retaining the completed spoke as history. The kernels, histories, line elements and two native outer inputs differ from their base versions by \(O(e^{-c_1/h^2})\), after reducing \(c_1\) if necessary. The same estimate holds for the resulting inner traces, including in a sufficiently small tube about every portion of a clean path. Reconstructing at \(z=Z_h(t),w=\overline{Z_h(t)}\) gives the claimed real germs and the first derivatives by Cauchy's estimate. This proof assigns branches along the particular traversed paths. It makes no assertion about a single-valued extension on a region surrounding a pole.

## 3. Distinct components in the marked cells

For one matched wave use its assigned regular patch. On every spoke the continued phase is strictly positive for \(s>0\), by (1), its exact zero value at the rim, and the \(C^1\) convergence. On the transverse path the phase is also strictly positive since its base value is at least \(cL\). If a buried matching \(K\) were to meet such a path, start the path at the rim in its native exterior. Exterior Rellich uniqueness and the exterior collar of the strictly buried rival identify its field there with the continuation of \(U_h\). Up to the first contact the same equality persists in the rival's physical exterior; continuity at that contact would force the continued total to vanish on its Dirichlet wall. This contradicts strict positivity. The transverse path starts from the known free first spoke. Thus every indicated real path is free of rival material. At an intersection between two independently traversed paths one needs only the two resulting material-free conclusions.

For all small \(h\), each neighboring pair of spokes, the intervening segment of the rim, and their transverse connector form a simple closed Jordan curve. The cells so bounded have disjoint interiors, as follows by \(C^1\) convergence of each edge to the embedded base grid, transversality at its corner points, and the common endpoints in the chart. The true rim is free of \(K\) by strict burial. At the top of each cell lies its marked point \(Z_0(t_i)\) up to an \(o(1)\) displacement. A fixed neighborhood of this original point meets \(W_h\) only on the cell side of the adjacent true rim and away from the two spokes and transverse connector. The pole-mark distance estimate provides an actual material point in the cell for every small \(h\). Since its whole boundary is free of \(K\), the connected component of this material point stays in that cell. The \(M\) cells therefore force \(M\) distinct material components.

**What worked.** Each unmarked spoke connects the physical wall to a fixed positive depth. Continuing from one spoke along a transverse path closes all the cells. Adjacent cells then charge separate components even if their prescribed marks are close and any hidden material near them is very small.

**Where the component count stops.** A finite number of cells alone cannot exclude rivals with arbitrarily many components. For the exterior conformal parametrization, the [simple-pole branch argument](pole-box-branch-capacity.md) additionally forces positive one-dimensional content of material in a specified depth band of a single cell. The [local Cauchy-data estimate](marked-box-capacity.md) bounds its capacity from above and rules out every strictly buried rival. The [single-opening shell model](one-gate-exact-doublet.md) separately demonstrates why a near-everywhere material condition and an exact double eigenvalue do not by themselves give the component obstruction.
