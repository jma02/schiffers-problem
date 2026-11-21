# Wide, connected analytic obstacles inside a thin slab

In \(\mathbb R^3\), for every fixed \(k>0\) there are **connected real-analytic sound-soft obstacles of arbitrarily large Newtonian capacity and arbitrarily large transverse extent in two directions**, each identified among all admissible obstacles by the full complex far field of one traveling plane wave. The construction works uniformly for all prescribed directions, one at a time, and uses a single connected boundary. It is possible to prescribe arbitrarily many separated round solid portions and to connect them by sufficiently thin passages in a single plane.

The detectable examples here have a thin network of passages. The proof establishes no result for a general solid plate of small thickness whose planar interior is filled throughout.

## 1. Confinement into a subwavelength slab

Let the true obstacle satisfy \(\overline D\subset\{|x_3|<h\}\) with \(2kh\le\pi\). If its actual scattered field has \(|w(x)|<1\) whenever \(|x_3|\ge h\), one prescribed unit-amplitude plane wave determines \(D\) among every admissible rival. To see this, a rival reaching the upper or lower closed halfspace has an extremal boundary point there. Approach it from infinity along the outward vertical ray. That ray lies in the unbounded common exterior, and its boundary limit would force the true total field to vanish at a point where the scattered modulus is less than one. Hence both obstacles and the bounded complement of the unbounded common exterior lie in the slab. For distinct candidates a bounded discrepancy component supports two independent real Dirichlet eigenfunctions at \(k^2\). By the one-dimensional Dirichlet inequality applied to each vertical line after zero extension,
\[
                 \lambda_1(C)\ge\pi^2/(2h)^2\ge k^2.
\]
The first eigenvalue is simple and the complex traveling wave supplies two independent components, so \(\lambda_1(C)<k^2\), a contradiction. This argument deals with buried pockets of the common exterior without knowing their number, regularity or lateral diameter.

**What worked.** The entire pair and every buried discrepancy share a transverse Dirichlet bound once the two outer halfspaces are known directly from the field of the true obstacle. **What fails for an arbitrary thin true obstacle.** Its small material thickness alone puts no restriction on how far an unknown component or a pocket closed by a competing wall could reach.

## 2. A coplanar array with a uniform margin on both halfspaces

Scale to \(k=1\) and choose \(h=1\). Choose a fixed small ball radius \(a\) so that an isolated ball at the origin has \(\sup_{|x|\ge1}|w^0(x)|<1/8\), uniformly in the direction of its unit plane wave. For instance \(a=1/64\) works by the explicit Newton-potential calculation in the geometry capacity experiment. For verification, write \(c=4\pi a\), \(M=\sqrt2\), \(L_0=\sqrt{8/3}\). Its physical charge has Newton-energy norm at most \(\frac52\sqrt c\). The difference of the Helmholtz and Newton potentials has supremum at most \((5/2)a(M+L_0a/2)\). For the ball the cutoff \((2p-1)_+\) of its equilibrium potential is supported in \(B_{2a}\), has gradient norm at most \(M\sqrt c\), and \(L^2\) norm at most \(L_0a\sqrt c\). Testing the Newton kernel on this cutoff gives
\[
 |w^0(x)|\le\frac52 a
 \left(M+L_0 a/2+\frac{M}{1-2a}+\frac{L_0 a}{(1-2a)^2}\right)<\frac18
 \qquad (|x|\ge1,\ a=1/64).
\]

Put \(m\) such closed balls at coplanar centers \(c_j\in\{x_3=0\}\); their minimum center separation is \(L\). For fixed \(m\) sufficiently large \(L\) gives for their union \(D_0\)
\[
                          \sup_{|x_3|\ge1}|w^0_{D_0}(x)|<1/2. \tag{1}
\]
First choose \(R_m\) so the isolated scattered field is less than \(1/(8m)\) for \(|x|\ge R_m\), uniformly in direction, by the far-field decay and rotational covariance. With \(L>2R_m\) at most one isolated field needs the preceding \(1/8\) bound at any given halfspace point. All other isolated fields together contribute less than \(1/8\). Translation just multiplies each incident-normalized field by a unit phase. The interactions among the balls have total supremum less than \(1/4\) on these halfspaces for large enough \(L\). For detail, denote by \(P_j\) the isolated outgoing Dirichlet solution operator with trace on ball \(j\). The boundary system for the exact sum \(\sum P_jg_j\) has identity on each diagonal and off-diagonal operators of size \(O(1/L)\) on fixed \(H^{1/2}\) trace spaces: a fixed surrounding sphere and Green's formula give this bound for the solution and its first derivative on the remote ball. For fixed \(m,a\), Neumann inversion gives \(O_m(1/L)\) error in each trace from the isolated data. The same fixed-sphere Green estimate bounds \(P_j\) from that trace space to the uniform norm on \(|x_3|\ge1\), whose distance from each ball is at least \(1-a\). One may use a surrounding sphere of radius less than one. This proves (1), uniformly in \(d\).

**What worked.** The constants for one component at height one need no \(1/m\) margin. At most one center is nearby, and the remaining individual fields are small by separation. **Limitation.** The required separation increases with the prescribed number of balls.

## 3. Give the true body a single analytic wall

Fix the separated centers and draw a finite embedded planar tree \(T\) joining all of them, for example a polygonal tree with segment interiors disjoint outside balls and transverse attachments. Choose the centers as part of the construction if needed to arrange this property. Let
\[
                           F=\overline D_0\cup T .
\]
For a sequence \(\epsilon\downarrow0\) take connected smooth solids surrounding \(F\), contained in its \(\epsilon\)-neighborhood, with connected boundary and exterior. One elementary construction slightly enlarges the balls, attaches small smooth solid tubes to the resulting tree of balls and rounds the finitely many junctions inside a prescribed outer tolerance. A finite tree thickens to a ball topologically. Existing attachments along internal corners can be handled by including small solid balls at corners and attaching the two tubes there. Keep a positive inner margin around all of \(F\).

There are real-analytic such solids \(D_\epsilon\) with the same containments and topology. For each smoothed solid, extend a signed-distance defining function from a compact boundary collar to a globally smooth function that is constant and positive far outside and constant negative well inside. Convolve this function with a Gaussian of sufficiently small width. The convolution is real analytic everywhere, since the function is constant outside a compact set. It approximates the defining function uniformly with two derivatives; the original derivatives are bounded and uniformly continuous. Inside its collar the normal derivative stays positive, so the new zero set is a single normal graph by the implicit function theorem. The fixed sign margins away from the collar prevent extra components, and the solid can still contain \(F\) and remain in the \(\epsilon\)-neighborhood. This approximation is chosen separately for each \(\epsilon\).

The scattered fields of \(D_\epsilon\) converge to the bead-array scattered field uniformly on **both entire halfspaces** \(|x_3|\ge1\). Here are details for the topological degeneration through the sequence of shrinking tubes. The additional tree \(T\) has zero relative \(H^1\) capacity in a large fixed ball. For one finite segment a radial logarithmic cutoff between tube radii \(\delta\) and \(\sqrt\delta\) has gradient energy \(O_T(1/|\log\delta|)\) and vanishing \(L^2\) mass; finite subadditivity covers the tree.

Truncate at a fixed ball \(B_R\) containing the entire fixed configuration with a margin and use its exact outgoing DtN form
\[
 A(v,\phi)=\int_{B_R}(\nabla v\cdot\nabla\bar\phi-v\bar\phi)
     -\langle \mathrm{DtN}(v|_{\partial B_R}),\phi|_{\partial B_R}\rangle .
\]
Extend the scattered field inside its solid by minus the incident field as usual. Write \(V_\epsilon\) for the \(H^1(B_R)\) subspace vanishing in \(D_\epsilon\) and \(V_0\) for the corresponding ball-union subspace. We have \(V_\epsilon\subset V_0\). Further, every \(\phi\in V_0\) is a strong \(H^1\) limit of \(\phi_\epsilon\in V_\epsilon\). First approximate \(\phi\) by smooth functions on the closed trapping ball vanishing in a neighborhood of \(\overline D_0\), by smooth-boundary zero-trace density. Multiply each by one minus a small-energy cutoff equal to one near the tree. For fixed choices in these two approximations, their product vanishes in an open neighborhood of the compact \(F\), hence on all \(D_\epsilon\) for \(\epsilon\) sufficiently small. A diagonal sequence finishes.

The forms on \(V_\epsilon\) have uniformly bounded inverse norm for all sufficiently small \(\epsilon\). Otherwise unit-norm approximate null vectors \(v_\epsilon\) have a weak limit in \(V_0\) solving \(A(v,\cdot)=0\) on \(V_0\) by the approximants just constructed. The limit vanishes by exterior Dirichlet uniqueness for the fixed union of balls. Interior \(L^2\) and boundary \(L^2\) traces converge strongly by compactness, and the usual Gårding bound (the real parts of the sphere DtN eigenvalues are bounded above) makes the gradients converge strongly to zero as well. This contradicts normalization. Fix a common smooth lift equal to minus the incident wave near \(F\) and supported inside \(B_R\); after fixing its neighborhood it works for all sufficiently small \(\epsilon\). Subtract the lift and compare the two variational solutions. The inclusion \(V_\epsilon\subset V_0\), strong approximability and the uniform inverse bound give strong \(H^1(B_R)\) convergence of the extended scattered waves. Convergence is uniform in the incident direction by compactness: for a hypothetical countersequence pass to convergent directions, using smooth convergence of the incident functions on the fixed ball and the same uniform inverse bound.

On every bounded portion of \(|x_3|\ge1\) inside a slightly larger truncation, interior regularity upgrades convergence to uniform convergence because \(F\) and all approximants are a common positive distance away. Outside a still larger fixed sphere a spatial cutoff Green formula applies to the outgoing difference, with compactly supported source bounded by its annular \(H^1\) error. The outgoing kernel is bounded there by the fixed positive separation. This gives uniform convergence on the unbounded remainder. Thus (1) persists with upper bound \(3/4\), and the actual analytic \(D_\epsilon\) satisfy the slab theorem for all sufficiently small \(\epsilon\).

**What worked.** A zero-capacity connector may change component count and the topology of a true obstacle while leaving its exterior field almost unchanged on the two controlling halfspaces. The positive margin there is all the slab argument needs. **Limitation.** The required neck thickness is qualitative. Taking a flat sheet as the connector changes the limiting variational space because a sheet has positive capacity.

## 4. Check that small capacity and small diameter cannot explain the result

Let \(c=4\pi a\), and let \(\mu_j\) be the Newtonian equilibrium charge on the \(j\)th closed ball. Each has mass and self energy \(c\). By the spherical shell theorem the interaction between distinct charges is \(c^2/(4\pi|c_i-c_j|)\). Testing the energy characterization of capacity with the sum of these charges divided by its mass yields
\[
 \operatorname{cap}(\overline D_\epsilon)\ \ge\
 \operatorname{cap}(\overline D_0)\ \ge\
                  \frac{m c}{1+(m-1)a/L}.
\]
All analytic bodies contain the closed balls by construction. Choose \(L\ge ma\) in addition to the separation requirements, then send \(m\to\infty\). In the scaled frame the capacity is arbitrarily large. The centers can be chosen on a large two-dimensional grid, so both in-plane extents exceed any prescribed wavelength multiple. Rescaling back to the original \(k\) makes \(k\operatorname{cap}(\overline D_\epsilon)\) arbitrarily large while each example remains thinner than \(2/k\) in the perpendicular direction.

**Restart point.** To treat a genuinely filled thin plate, it would suffice to prove a nonzero lower bound for the limiting screen's total field on the two external halfspaces, uniform on their unbounded parts, or to locate its zeros in additional thin connected sets whose buried component spectra stay above \(k^2\). The polar-tree comparison above cannot provide such a bound for a screen with nonempty planar interior.
