# Planar receiver profile and the dimension dependence of focusing

Write \(n\ge2,\ m=n-1,\ \nu=n/2-1\). At one fixed incident traveling plane, normalize the far field by \(u^s(r\omega)=r^{-m/2}e^{ikr}(F(\omega,d)+O(r^{-1}))\). The outgoing fundamental solution has coefficient
\[
       \gamma_n(k)=\frac{e^{i\pi(3-n)/4}}{2(2\pi)^{m/2}} k^{(n-3)/2}.
\]
Use the probability receiver density proportional to \(e^{kL a\cdot\omega}\), translated to a fixed waist \(p\) as in the [three-dimensional experiment](soft-gaussian-receiver-beam.md). With \(z=a\cdot(x-p),\ r=|\pi_{a^\perp}(x-p)|,\ V^2=(L-iz)^2-r^2\), its exact Herglotz field is
\[
 B=\frac{H_\nu(kV)}{H_\nu(kL)},\qquad
 H_\nu(\zeta)=\int_{-1}^{1}e^{\zeta t}(1-t^2)^{(n-3)/2}\,dt.
\]
The function \(H_\nu\) is an even entire function equal to a nonzero constant times \(\zeta^{-\nu} I_\nu(\zeta)\). The integral confirms that no branch choice is needed. Absolute values give \(|H_\nu(kV)|\le H_\nu(k\Re V)\); on nonnegative real arguments the latter is comparable to \(e^{k\Re V}/(1+k\Re V)^{m/2}\) by integration near \(t=1\). Split at \(\Re V=L/2\) to get the dimension-dependent-constant version of the improved exponential envelope of the three-dimensional note. In the central region the ordinary large-argument expansion gives
\[
 e^{ikz}B\ \sim\ \left(\frac L{L-iz}\right)^{m/2}
              \exp[-k r^2/(2(L-iz))].
\]

Assume the true physical soft current has the uniform Kirchhoff estimate \(\left|e^{-ikd\cdot x}q-2ik\min(d\cdot\nu_D,0)\right|\le C_D k^{2/3}\) on a positively curved smooth wall. In the plane it is the corrected-current expansion on a smooth strictly convex Jordan curve. On an illuminated subarc the classical expansion has leading \(2ikd\cdot\nu_D\), with rapid decay on deep shadow subarcs. Near each shadow boundary the leading uniform term is \(k^{2/3}b(s)\Psi(k^{1/3}Z(s))\), where \(\Psi(t)\) differs from its one-sided leading linear function by \(O(1)\) for real \(t\); all remaining terms are of order at most \(k^{2/3}\). The coefficient of the linear limit is fixed by the illuminated leading term. This yields the stated global bound, with finitely many chart constants for a fixed reference. [Ecevit–Eruslu, Theorem 1 and the transition function](https://arxiv.org/pdf/1609.02216) · [Melrose–Taylor, corrected Kirchhoff expansion](https://www.sciencedirect.com/science/article/pii/0001870885900933)

Integrating the leading physical current against this beam gives the following limits, with the same placements and sign of \(h\) as in the three-dimensional proof:

* A transversal forward crossing has \(J_D\to i e^{i\pi(3-n)/4} L^{m/2}\).
* A true tangency shifted outward by \(h/\sqrt k\) has \(J_D\to i e^{i\pi(3-n)/4}L^{m/2}\Phi(-h/\sqrt L)\).
* At an illuminated off-forward specular point with \(\beta=-d\cdot\nu_D>0\), \(J_D\to i e^{i\pi(3-n)/4}\beta/\sqrt{\det(M/L-2i\beta\,{\rm II})}\), with the determinant on its \(m\)-dimensional tangent space.

The transverse Gaussian integrals are those in \(m\) dimensions. At tangency, one wall coordinate has width \(w^{1/2}\), and the other \(m-1\) coordinates width \(w=\sqrt{L/k}\). The weighted wall measure is \(O(w^{m-1/2})\), also at \(m=1\) when there are no other coordinates. Dividing the integrated conormal error by \(L^{m/2}\) therefore gives \(O(k^{-1/3}w^{-1/2})\), independent of dimension. At \(\Re V\ge L/2\) the integral-ratio envelope above avoids losing a power of \(kL\); the remaining region is exponentially small. The local far-axis majorant in dimension \(m-1\) integrates to a polynomial in \(|S|\) times Gaussian decay in the longitudinal scaled coordinate \(S\). This proves the planar version of the Gaussian profile, the positive response at a sufficiently large fixed multiple of \(k^{-2/3}\), and the near-Airy projected containment estimate for buried star-shaped rivals. In the plane the projected set is an interval. The two actual silhouette points and one fixed specular chord with both endpoints in the illuminated halfplane of their joining line give a fixed triangle family as in §7 of the three-dimensional note, hence a common closed disk of positive radius in every convex buried rival at sufficiently large \(k\). These two- and three-dimensional statements use the physical current estimates specified above. For higher \(n\) the displayed calculation is an implication from the same uniform physical-current hypothesis.

There is also a direct all-dimensional negative control at fixed \(k\), requiring no geometric optics. At \(z=0\) and \(r^2=L^2+j_{\nu,1}^2/k^2\) the beam vanishes, with an invertible two-dimensional real derivative in \((r,z)\), since \(j_{\nu,1}>0\) is a simple positive zero of \(J_\nu\). The degree argument in §11 of the three-dimensional note gives two distinct nested translated balls with identical single scalar readout in any \(n>2\), using their capacity difference at order \(t^{n-2}\). In \(n=2\) take radii \(t,2t\). The difference of the two disk monopole coefficients \(J_0(kt)/H_0^{(1)}(kt)\) has a nonzero constant times \(\log 2/|\log t|^2\) as its first term, by the small-argument logarithm of \(Y_0\). Every higher angular mode has total size \(O(t^2)\), by the factorial large-order bounds for the cylinder series. Dividing by the logarithmic first term thus again gives the same regular limiting beam zero, including first center derivatives by the exact translation law. A common real translation realizes exact scalar cancellation for each sufficiently small \(t\).

**What worked.** The receiver's Gaussian integral, the glancing quadratic wall geometry and the physical current error scale so that the normalized grazing loss is dimension independent. The two-dimensional small-disk blind control requires the *difference* of two logarithmic monopoles.

**Where it stops.** Higher-dimensional physical-current estimates have been left as a stated hypothesis here. One blind scalar does not make the rest of the measured far column blind.
