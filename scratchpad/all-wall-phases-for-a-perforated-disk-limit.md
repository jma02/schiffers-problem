# Every wall phase at a perforated disk limit

Let \(D\) be a bounded smooth planar Jordan solid, \(B_r(c)\Subset D^\circ\), and \(K_j\Subset D^\circ\) smooth sound-soft solids with connected exteriors. Set \(L_j=D^\circ\setminus K_j\). Assume that the zero-extended spaces \(H^1_0(L_j)\) converge in Mosco sense in \(H^1_0(D^\circ)\) to \(H^1_0(B_r(c))\). Thus every weak limit from the moving spaces belongs to the limiting space and each limiting test has a strongly convergent recovery sequence. No geometric control of the number or placement of the interior perforations is needed.

Suppose the full complex far fields of \(D\) and \(K_j\) agree for a traveling plane wave with \((k_j,d_j)\to(k,d)\), \(k>0\). Then \(kr=j_{l,b}\) is a positive disk zero of angular order \(l\ge1\). For **every** real phase \(\alpha\), the enclosing conormal satisfies
\[
 \operatorname{var}_{\partial D}\Re(e^{-i\alpha}q_D(\cdot;k,d))\le 2l .
 \tag{1}
\]
Here variation counts strict cyclic sign alternations. Consequently \(2l+2\) alternating nonzero measurements of any one real quadrature exclude a match. The proof produces one closed curve in the actual fluid on which every nonzero member of the physical two-dimensional mode space has at most \(2l\) zeros. The curve follows the conserved current of two real modes.

The same conclusion holds along **moving smooth Jordan enclosures** \(D_j\) lying in a common ball, with \(K_j\Subset D_j^\circ\) and Mosco convergence in the Dirichlet space of that ball. Along any matching sequence with \(k_j\to k>0\), for all sufficiently large \(j\) every phase of the actual conormal on \(\partial D_j\) has variation at most \(2l\). No convergence of the conormals or of the outer walls is required. In the proof use zero extensions and define the stream functions on the common ball throughout. Exclude the stream value on the outer zero region as well as the material values. Each separating fluid loop lies inside the Jordan wall \(\partial D_j\), so its filled interior also lies in \(D_j^\circ\). The routing then applies on that member's own enclosing wall. Taking a violating subsequence gives the eventual assertion before any passage to limiting physical wall data.

## The limiting current has circular streamlines

At a match the native total of \(K_j\) vanishes on both walls of \(L_j\). Its real and imaginary parts span a real two-plane of Dirichlet modes with eigenvalue \(k_j^2\). A dependence on an open fluid set would continue throughout the connected exterior of \(K_j\), contradicting the traveling incident wave at infinity. Choose an \(L^2(L_j)\)-orthonormal real basis \((u_j,v_j)\) of this plane. Each zero extension has mass one and energy \(k_j^2\). After subselection both converge weakly in \(H^1_0(D^\circ)\) and strongly in \(L^2(D^\circ)\). The weak Mosco condition gives the limiting boundary condition and strong test recovery passes the eigenfunction identities to the limit. The limits are orthonormal disk modes at \(k^2\). Each limiting energy is exactly \(k^2\), so convergence is strong in \(H^1\). The absence of common positive zeros of distinct integer Bessel orders implies that the two modes span an angular doublet. By one orthogonal change of basis, and with polar coordinates about \(c\), write the limit as
\[
 (u,v)=g(\rho)(\cos(l\theta),\sin(l\theta)),\qquad
 g(\rho)=C J_l(k\rho).
\]
This basis change makes no assumption on the relative amplitudes of the native physical quadratures. [Discrepancy modes and disk eigenspaces](measured-wall-signs-at-a-hidden-disk-resonance.md)

For the zero-extended pair \(F_j=(u_j,v_j)\) put \(J_j=u_j\nabla v_j-v_j\nabla u_j\). The current has distributional divergence zero on \(D^\circ\). Indeed for a smooth compactly supported \(\varphi\), test the equations of \(v_j,u_j\) with \(u_j\varphi,v_j\varphi\), respectively, and subtract. The cross-gradient and mass terms cancel. Since \(D^\circ\) is simply connected there is a scalar stream function \(H_j\) with \(J_j=\nabla^\perp H_j\), where \(\nabla^\perp=(-\partial_y,\partial_x)\). Take all stream functions to have zero mean on \(D^\circ\). The zero extension of \(J_j\) is continuous because both eigenfunctions vanish on the smooth material walls and are smooth up to each wall for fixed \(j\). Thus \(H_j\) is \(C^1\), is smooth in the fluid, and is constant on each connected material component.

Strong \(H^1\) convergence, hence strong \(L^4\) convergence in the plane, gives \(J_j\to J=u\nabla v-v\nabla u\) strongly in \(L^{4/3}\). By Poincaré the stream functions converge strongly in \(W^{1,4/3}(D^\circ)\) to \(H\). In the disk
\[
 J=\frac{l\,g(\rho)^2}{\rho}\,e_\theta,\qquad
 H'(\rho)=\frac{l\,g(\rho)^2}{\rho}.
 \tag{2}
\]
Choose a thin radial band compactly inside the disk near its rim, avoiding the zeros of \(g\). Choose the band so near the rim that removing any concentric disk whose radius lies in the band leaves a reference annulus with Dirichlet ground energy strictly above \(k^2\), by Faber–Krahn.

After subselection choose two fixed radii \(\rho_-<\rho_+\) in this band on whose circles \(H_j\to H\) uniformly. Indeed integrating the \(W^{1,4/3}\) norms to the power \(4/3\) of the circular restrictions of \(H_j-H\) over the band gives convergence to zero. A further subsequence gives convergence in this one-dimensional Sobolev norm for almost every radius, hence uniform convergence there. Write \(T=\{\rho_-<\rho<\rho_+\}\). Fix real \(a<b\) strictly between \(H(\rho_-)\) and \(H(\rho_+)\), in that order. For large \(j\) the inner circle has \(H_j<a\) everywhere and the outer circle has \(H_j>b\) everywhere.

## A closed fluid curve with bounded winding

For almost every \(t\in(a,b)\), \(\{H_j=t\}\cap T\) is a finite union of smooth embedded circles in the fluid. Exclude the finitely many material values (each fixed smooth compact wall has finitely many components) and the critical values in the open fluid by Sard's theorem. The level misses both bounding circles, so its intersection with the closed annulus is a compact regular one-manifold. At least one component separates the two boundary circles. Otherwise all the component curves would bound disks inside the annulus, and the complement of the outermost of these closed disks would contain a path between its boundary circles avoiding the entire level, contrary to the intermediate value theorem.

Orient a level curve \(\Gamma\) along \(J_j\). The current is nonzero there, hence \(F_j\ne0\). Along arclength its continuous argument has derivative
\[
 \frac{d}{ds}\arg(u_j+i v_j)
 =\frac{J_j\cdot\dot\Gamma}{|F_j|^2}
 =\frac{|J_j|}{|F_j|^2}>0 .
\]
Its winding \(w_j(\Gamma)\) is therefore a positive integer. This orientation works on every component, including contractible ones. The coarea formula gives
\[
 2\pi\int_a^b\ \sum_{\Gamma\subset\{H_j=t\}\cap T}w_j(\Gamma)\,dt
   = \int_{T\cap\{a<H_j<b\}} \frac{|J_j|^2}{|F_j|^2}\,dx .
 \tag{3}
\]
Set the quotient to zero at zeros of \(F_j\). For fixed \(j\) the stream function is Lipschitz on the closed annulus, and the integrand is bounded by \(|\nabla u_j|^2+|\nabla v_j|^2\). These gradient-energy densities are uniformly integrable by strong \(H^1\) convergence. Along a further subsequence \(F_j,\nabla F_j,H_j\) converge almost everywhere on \(T\). The limiting \(F\) has nonzero modulus throughout \(T\), and the two limiting stream levels \(a,b\) have zero area by (2). Hence the right side of (3) tends to
\[
 \int_{T\cap\{a<H<b\}} \frac{l^2g(\rho)^2}{\rho^2}\,dx
 =2\pi l(b-a),
\]
by (2). If every separating component on almost every regular level had winding at least \(l+1\), the left side of (3) would be at least \(2\pi(l+1)(b-a)\). Thus, for every sufficiently large \(j\) along this subsequence, one can select a separating curve \(\Gamma_j\) of winding at most \(l\). It surrounds \(\overline B_{\rho_-}(c)\) and lies inside \(B_{\rho_+}(c)\). Strict monotonicity of the argument on the curve proves that **every** nonzero real combination of \(u_j,v_j\) has exactly \(2w_j(\Gamma_j)\le2l\) simple zeros there.

## Transfer to the physical enclosing wall

Remove the closed Jordan interior of \(\Gamma_j\) from \(L_j\), and call the remaining open set \(R_j\). Its Dirichlet ground energy is uniformly above \(k_j^2\) for large \(j\). Otherwise unit-mass Dirichlet tests in \(R_j\) with energies at most \(k^2+o(1)\) have a strong \(L^2\), weak \(H^1\) limit of mass one. Their zero extensions belong to \(H^1_0(L_j)\) and vanish on \(B_{\rho_-}(c)\). The weak Mosco condition places their limit in \(H^1_0(B_r(c))\), and the zero value inside the inner disk puts it in \(H^1_0(B_r(c)\setminus\overline B_{\rho_-}(c))\). The choice of band makes its energy strictly greater than \(k^2\), a contradiction.

Fix any physical phase. A strict wall sample enters a sign component of its shell mode in \(R_j\) with the opposite sign to the sampled outer normal derivative. Each such component must reach a same-sign open interval of \(\Gamma_j\). Otherwise the signed restriction to that component has zero values on the whole frontier and, by truncation, gives a Dirichlet test in \(R_j\) of Rayleigh quotient \(k_j^2\). Finitely many wall entrances can be routed to distinct matching points of the curve by disjoint arcs in their sign components. For entrances sharing a component take parallel paths around a tree to one accessible interval. Cyclic order is preserved in the annulus between the enclosing wall and the selected Jordan curve. Therefore there are at most \(2l\) cyclically alternating wall samples. The shell phase agrees with the native exterior phase on the enclosing conormal. Any finite set of strict samples of that conormal at \((k,d)\) persists at \((k_j,d_j)\) by continuity for the fixed smooth \(D\). This proves (1). [Full routing argument](sign-changes-from-a-pocket-to-the-measured-wall.md)

In particular all the finite complex-phase tests and the high-frequency size exclusion for a disk limit apply under the stated Mosco hypothesis. The high-frequency conclusion is uniform for sufficiently advanced pairs on each fixed compact band. [Measured complex phases and high-frequency bounds](measured-wall-signs-at-a-hidden-disk-resonance.md)

For \(j_{1,1}\) the two-nodal-domain bound at a second eigenvalue already gives this wall sign count. The current proof retains the same two-sign-change bound at \(j_{1,b}\) when the radial index \(b\) is arbitrarily large. At a fixed smooth enclosing wall with a compactly buried limiting pocket there is also a direct continuation obstruction. A hypothetical strict match gives a regular analytic wall arc, and a common inward sign strip for nearby experiments forces a fixed open ball of exterior fluid away from the pocket. A bump test in that ball contradicts the weak Mosco condition. Moving enclosing walls are an application where such a fixed arc need not persist. [Fixed-wall argument](measured-wall-signs-at-a-hidden-disk-resonance.md) · [Asymmetric limiting pockets](wall-phase-counts-at-an-asymmetric-cavity-doublet.md)
