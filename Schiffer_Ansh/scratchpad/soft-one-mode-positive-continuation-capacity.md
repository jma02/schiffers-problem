# An entire one-mode wall perturbation can force every continuation carrier to have positive capacity

Fix \(0<r_0<1\) and a real-analytic angular chart on the unit circle as constructed below. For every sufficiently small real \(\epsilon\ne0\), use the radial normal height \(\epsilon\cos s\) in that *same* chart. For every \(k>0\) and single traveling incident wave, every compact carrier outside which its physical sound-soft scattered field has a single-valued Helmholtz continuation from infinity has inhomogeneous \(H^1(\mathbb R^2)\) capacity at least \(c(r_0)>0\), uniformly as \(\epsilon\to0\). The reference disk has the point carrier \(\{0\}\). Heights tend to zero in every exponential Fourier norm in \(s\). Thus persistence of a small-capacity continuation carrier is a genuine additional hypothesis even on a one-dimensional family with an entire chart height.

## 1. A real-analytic angular diffeomorphism with a specified reflected edge

Write \(w=e^{i\theta}\) on the unit circle, \(m_j=2^j\), and use the annulus \(r_0<|w|<1/r_0\). Put
\[
 g(w)=\tfrac12\sum_{j\ge1}4^{-j}r_0^{m_j}(w^{m_j}+w^{-m_j}),\qquad
 C(w)=(w+w^{-1})/2,\quad H(w)=C(w)+\eta(1-C(w)^2)\,g(w)
\]
for a small fixed real \(\eta\ne0\). The series is holomorphic in the annulus and \(C^1\) up to its two closed edges, since \(\sum_j4^{-j}m_j<\infty\). Both edges are natural boundaries. For example, at the inner edge the positive powers are analytic across it, while \((w\partial_w)^2\) applied to the negative-power sum leaves positive equal coefficients. Its radial limit is unbounded at every dyadic argument as \(|w|\downarrow r_0\) because eventually every \(e^{-im_j\theta}\) equals one. Those arguments are dense, excluding an analytic continuation across any open arc. The outer edge is analogous and the analytic factors \(1-C(w)^2\) are nonzero on either edge.

On the unit circle define \(s\) modulo \(2\pi\) by
\[
 \cos s=H(e^{i\theta}),\qquad
 \sin s=\sin\theta\,\sqrt{1-2\eta\cos\theta\,g-\eta^2\sin^2\theta\,g^2},
\]
using the positive root. These are real analytic and their squared sum is one. Differentiation gives \(s'=(1-\eta(2\cos\theta\,g+\sin\theta\,g'))/\sqrt{1-2\eta\cos\theta\,g-\eta^2\sin^2\theta\,g^2}>0\) for small \(\eta\), including at the removable endpoint expressions. Thus \(s\) is a real-analytic circle diffeomorphism. Define
\[
           R_\epsilon(w)=1+\epsilon H(w),\qquad
           Z_\epsilon(w)=wR_\epsilon(w),\qquad
           T_\epsilon(w)=R_\epsilon(w)/w .
\]
The physical wall is \(Z_\epsilon(e^{i\theta})=e^{i\theta}(1+\epsilon\cos s)\), and \(T_\epsilon(w)=Z_\epsilon^*(1/w)\) is its conjugate characteristic coordinate. Both share a natural boundary on \(|w|=r_0\) for \(\epsilon\ne0\); their ratio is the known \(w^2\). For small \(\epsilon\), \(R_\epsilon\ne0\) and \(Z_\epsilon,T_\epsilon\) are uniformly \(C^1\)-close on the closed annulus to \(w,1/w\), respectively. They are uniformly bi-Lipschitz there. For detail the annulus is quasiconvex with a constant depending on \(r_0\), so the small supremum derivative error also bounds its Lipschitz error. The inversion \(1/w\) is bi-Lipschitz on the annulus, giving the same result for \(T_\epsilon\). In particular the inner-edge images are embedded curves lying near the circles of radii \(r_0,1/r_0\).

## 2. Every angle blocks at least one of three prescribed paths

Let \(P\) be a compact continuation carrier. It suffices to assume that a single-valued scattered Helmholtz solution exists on its unbounded open complementary component, extending the far germ. For each \(\theta\) consider:

* the outward physical radial ray starting at \(Z_\epsilon(e^{i\theta})\);
* \(Z_\epsilon(\rho e^{i\theta})\) for \(r_0\le\rho\le1\);
* \(\overline{T_\epsilon(\rho e^{i\theta})}\) for \(r_0\le\rho\le1\).

Their union must intersect \(P\). Otherwise the first ray lies in the true physical exterior up to the wall and connects it to infinity. Both other paths continue from that wall and therefore stay in the unbounded complement of \(P\). All paths have positive clearance from \(P\) after truncation outside a sufficiently large ball, including at the inner edge. Localize the continued scattered field by a smooth cutoff equal to one near these paths and infinity, zero near the complement of the unbounded component. The cutoff can have its compact gradient support away from the paths by their positive clearance. The resulting global outgoing distribution agrees there with the continued field and equals the outgoing convolution of its smooth compact source. A conventional cutoff on the whole unbounded component that vanishes in a sufficiently thin neighborhood of its boundary is one such choice.

In the independent complex coordinates \(z=x+iy,\ \zeta=x-iy\), that convolution has holomorphic germs along the path \((Z_\epsilon(w),T_\epsilon(w))\), including a full bidisk at its edge endpoint. Indeed the two factors of squared source distance are \(z-y_s\) and \(\zeta-\overline{y_s}\), writing a real source as \(y_s\in\mathbb C\). Neither vanishes along the path or near the closed endpoint, because both real characteristic paths miss the source support. The logarithmic outgoing kernel branches continue under the bounded compact-source integral on a finite chain of neighborhoods. Add the entire incident field. At the initial wall point the total agrees with the physical one on its exterior side by Rellich and continuation along the free ray. Its zero Dirichlet trace extends to the holomorphic identity \(V(Z_\epsilon(w),T_\epsilon(w))=0\) from the real wall arc near \(|w|=1\), then along the chosen inward parameter path. This uses the continued branches and does not presume a single global holomorphic branch off the paths.

At an edge point \(w_0\), write \(R_*=R_\epsilon(w_0)\ne0\). The germ
\[
                    W(w,R)=V(wR,R/w)
\]
is holomorphic on a full bidisk there and is nonidentically zero. The coordinate substitution has nonzero determinant \(2R/w\) up to sign, and the incoming traveling total was nontrivial. But \(W(w,R_\epsilon(w))=0\) on the annular side near \(w_0\) by continuation and continuity up to that edge. Divide out the highest pure \(w-w_0\) power. Weierstrass preparation in \(R\) gives a local monic polynomial whose zero set contains this graph. After removing repeated factors, off isolated discriminant and vertical exceptional values its roots are individual holomorphic functions. Choose a smaller ordinary edge point nearby: continuity of \(R_\epsilon\) on the closed side identifies it with one such root, extending it through an edge arc. This contradicts the proved natural boundary. The two-coordinate substitution is what permits *both* original coordinate functions to have the same natural edge. [Related natural-boundary core argument](analytic-outer-natural-boundary.md)

## 3. Uniform positive capacity and a forced nested core

Take a smooth nonnegative compactly supported \(\chi\) equal to at least one on a neighborhood of \(P\). Each \(\theta\) contributes at least one to the sum of the three squared trace suprema of \(\chi\) on the paths of §2. On a finite parameter interval, \(\sup|\psi|^2\le C(\|\psi\|_2^2+\|\psi'\|_2^2)\); the same estimate on the full radial half-line beginning at \(1/2\) holds with a uniform constant by its one-dimensional Sobolev inequality. For the physical ray use the latter, since every wall radius exceeds \(1/2\). Integrating over \(\theta\) bounds its contribution by \(C\|\chi\|_{H^1(\mathbb R^2)}^2\) using \(r\,dr\,d\theta\). For each compact path use the finite interval bound on \([r_0,1]\), integrate over the annulus whose polar Jacobian is comparable to one there, and change variables by the uniform bi-Lipschitz \(Z_\epsilon\) or \(\overline{T_\epsilon}\). This proves \(2\pi\le C(r_0)\|\chi\|_{H^1}^2\). Infimizing over \(\chi\) gives the asserted uniform strictly positive capacity bound. No field norm estimate, sign of a sheet density, or restriction on the diameter of \(P\) was used.

There is a stronger inclusion for a genuinely nested same-data rival \(K\subset D_\epsilon\). Every such rival contains the filled inner core enclosed by \(Z_\epsilon(|w|=r_0)\). Otherwise a path in \(E_K\) from infinity reaches a free point inside this core. Stop at its first intersection with the core boundary and use the part following its last crossing of the true wall. It lies in the annular collar \(Z_\epsilon(\{r_0<|w|<1\})\), and reaches an edge point while physically free. Transverse paths may be chosen, and all endpoints used are outside \(\bar K\). Its paired physical coordinate is \(Z_\epsilon(1/\bar w)\) throughout, strictly exterior to \(D_\epsilon\) on the open part by univalence on the whole closed symmetric annulus. At the initial true wall point the rival field agrees with the true total immediately outside. Thus the same bidisk/Weierstrass contradiction applies to this lifted path in the rival exterior. This gives containment of the open core, hence its closure. In contrast with the capacity proof, that path need not be radial.

Consequently, for any prescribed \(k_{\max}<\infty\), one can first choose \(r_0\) sufficiently close to one, then \(\eta\) and \(|\epsilon|\) sufficiently small, so every \(D_\epsilon\), \(0<|\epsilon|<\epsilon_0\), is uniquely identified by every individual traveling plane wave with \(0<k\le k_{\max}\), against all admissible soft rivals. The disk's connected nonzero exterior is stable under these \(C^2\) perturbations jointly over a compact positive wave band by the exterior-path and discrepancy-volume argument. Near-zero frequencies use the bounded-enclosure capacity theorem. Any remaining rival is nested and contains the inner core; the intervening collar has arbitrarily small area by the choice of \(r_0,\epsilon\), below the discrepancy lower bound uniformly on the band. [Disk exterior property](soft-disk-angular-fibers.md) · [Band stability and discrepancy argument](analytic-outer-natural-boundary.md)

**Outcome.** Smallness of an entire graph height in a fixed analytic chart does not preserve even an arbitrarily small positive-capacity continuation carrier. One-wave uniqueness itself can persist throughout precisely this kind of perturbation family.

## 4. The same family has a natural circle in its first physical shape derivative

For completeness the first variation exhibits the obstruction locally along every open arc, without a capacity argument. Let \(q(\theta)\) be the disk's nonzero conormal, entire in \(\theta\). At the disk the outgoing Dirichlet shape derivative has boundary data \(-q\cos\theta+\eta Q(\theta)g(e^{i\theta})\), \(Q=-q\sin^2\theta\), nonzero and entire. The first term has a regular inward continuation to every positive radial circle. For the other term each angular frequency \(N\) is multiplied on radius \(r\) by \(H^{(1)}_{|N|}(kr)/H^{(1)}_{|N|}(k)\). Uniformly on compact positive \(r\)-intervals this is \(r^{-|N|}(1+O(1/(1+|N|)))\) at high order. [Fixed-argument large-order Hankel asymptotics](https://dlmf.nist.gov/10.19)

Write \(Q(\theta)=\sum_\ell Q_\ell e^{i\ell\theta}\); the \(Q_\ell\) decay faster than any fixed exponential. Apply the preceding multiplier to the cluster \(4^{-j}r_0^{m_j}Q(\theta)e^{\pm im_j\theta}\), and differentiate twice in the physical angle. Its value is
\[
       -(r_0/r)^{m_j}e^{\pm im_j\theta}Q(\theta\pm i\log r)
         +O\big((r_0/r)^{m_j}/m_j\big)
\]
uniformly for \(r_0<r\le r_0+\delta<1\). Indeed when \(|\ell|\le m_j/2\) the Hankel remainder is \(O(1/m_j)\), and \((\pm m_j+\ell)^2/m_j^2=1+O((|\ell|+\ell^2)/m_j)\); all weighted \(\ell\)-moments of \(Q_\ell\) are finite. The terms with \(|\ell|>m_j/2\) are exponentially smaller uniformly by the arbitrarily strong Fourier tail and \(r^{-|\pm m_j+\ell|}\le r^{-m_j}r^{-|\ell|}\). The factor \(4^{-j}=m_j^{-2}\) cancels the two angular derivatives. Sum the positive and negative clusters with factor \(1/2\). Their error series is uniformly bounded since \(\sum_j1/m_j<\infty\).

At a dyadic angle the phases are eventually both one. The coefficient \(Q(\theta+i\log r_0)+Q(\theta-i\log r_0)\) is nonzero except for finitely many real angles: its Fourier coefficients are \(2\cosh(\ell\log r_0)Q_\ell\), so it is nontrivial and analytic on the compact circle. On this dense dyadic subset the angular second derivative diverges in modulus as \(r\downarrow r_0\), because \(\sum_{j\text{ large}}(r_0/r)^{m_j}\to\infty\). The physical first shape derivative thus has no analytic continuation through any point of the circle \(|x|=r_0\) from its exterior annulus. This last statement concerns the derivative; §§2–3 concern the actual perturbed radiating field itself.
