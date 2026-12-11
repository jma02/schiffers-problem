# A free characteristic recovers an analytic arc from a rough zero edge

This is a local lemma for a possible limit of planar one-wave coincidences. The chart below need not have a continuous parametrization on its edge. The physical endpoint is required to have zero trace on an interval of the conformal parameter. The separate [smooth endpoint argument](finite-wall-free-characteristic.md) assumes a physical wall and obtains such a chart by contour separation.

## 1. Hypotheses

Use independent characteristics \(z,w\), a vector \(V\) of two real Helmholtz phases with \(V_{zw}=-pV,\ p=k^2/4>0\), and a lower half-disk parameter \(\tau=x-iy,\ y>0\). The hypotheses on a smaller half-disk are as follows.

* The functions \(z=z(\tau)\) and \(w=w(\tau)\) are bounded and holomorphic, \(z\) is univalent, \(w\) is nonconstant, and \(|w-\bar z|\) is bounded below by a positive constant. The area integral \(\int|z'|^2\) is finite by univalence.
* The physical restriction \(u(\tau)=V(z,\bar z)\) has two real components, linearly independent on every open subset, and solves \(\Delta u+k^2|z'|^2u=0\). Either it is bounded with zero nontangential limits almost everywhere along the real interval or it belongs to \(H^1\) with zero trace there.
* The same complexified solution is available from \((z,\bar z)\) to a remote zero \(V(z,w)=0\) on specified second-coordinate paths. We require compatible local analytic continuation so that integration, the endpoint rule, and parameter differentiation on these paths apply. Define
\[
 H_j=\int_{\bar z}^w \frac{(w-t)^j}{j!} V(z,t)\,dt,\quad j=0,1,2,
 \qquad \mu=V_w(z,w),\quad A=V_{ww}(z,w),\quad B=V_{www}(z,w).
\]
These six vectors are bounded. The same regular free coordinate neighborhoods and bounded analytic germs there are available near any cluster with a regular chart and separated endpoints, to apply the [analytic continuation ODE](finite-wall-free-characteristic.md) once a \(C^1\) chart has been found. For instance one can use a fixed compact connecting path away from the physical edge with a short physical terminal leg inside the chart. No bound on the \(w\)-area integral is imposed.

**Conclusion.** There is a nonempty smaller open edge interval on which \(z,w\) extend holomorphically through the edge, with both derivatives nonzero. In particular the physical zero edge there has a real analytic regular parametrization. The proof through Section 4, which gives the \(C^1\) patch with both derivatives nonzero, uses just the six bounded vectors and their differential identities. It does not need a priori regularity of the lifted remote germs at the limiting edge.

## 2. First-order boundary estimates in the conformal parameter

Put \(\rho=|z'|^2\). Shrink the half-disk to make \(m=\int \rho\) small. For its center on the diameter taken as 0 and radius \(R\), write \(v(\tau)=R-|\tau|\). Let \(G\) be the Dirichlet inverse of \(-\Delta\) there. The operator \(G(\rho\,\cdot)\) has norm at most \(Cm\) in the sup norm and in the combined norm
\[
                 \sup|f|+\sup \frac{v(\tau)}{y}|f(\tau)|.
\]
Indeed the half-plane Green bound is \(C\log(1+4yy'/|\tau-\sigma|^2)\), writing \(y'=|\Im\sigma|\). Within distance \(\min(v,y)/2\) of \(\tau\), the submean estimate bounds \(\rho\) by \(Cm/\min(v,y)^2\). When \(v<y\), for the sup norm use also the full-disk Green bound \(C\log(1+C v(\tau)v(\sigma)/|\tau-\sigma|^2)\). Thus the local logarithm costs at most \(Cm\) and outside that ball the smaller Green bound is \(O(1)\). In the weighted estimate it suffices to take \(y<v\). For \(|\sigma-\tau|<v/2\), the factor \(v(\tau)/v(\sigma)\) is bounded by two. The half-plane kernel times \(y'/y\) is bounded outside distance \(y/2\), with the same integrable local logarithm inside. On \(|\sigma-\tau|\ge v/2\), the kernel times \(v/y\) is bounded directly.

In the bounded case, \(u-k^2G(\rho u)\) is bounded harmonic with zero limits almost everywhere on the diameter, since the Green integral tends to zero there on smaller intervals by the local area bound and exhaustion. Its odd reflection and the interior gradient estimate put it in the combined norm. Equivalently one may first use the Poisson representation of bounded harmonic functions on the half-disk. Contraction in both norms gives \(|u|\le Cy\) locally. In the \(H^1\) case choose a semicircle with \(H^1\) arc trace, extending continuously by the zero diameter. The bounded harmonic lift is of finite energy, and contraction as above constructs a bounded solution. Its Green remainder has finite energy by truncating the integrable right side and using the uniform sup estimate in the energy identity. The difference from the original solution belongs to \(H^1_0\) and vanishes by the small-area Dirichlet inequality
\[
            \int \rho|\psi|^2\le C m \int |\nabla\psi|^2 .
\]
Indeed push compactly supported tests to the univalent image and apply Faber–Krahn, then use density. The original weighted \(L^2\) norm is finite by the same inequality for the difference and the bounded comparison solution.

Thus \(Q=\partial_\tau u\) is continuous up to each smaller edge interval. To check this, use the local gradient kernel \(C/|\sigma-\tau|\) for the logarithmic potential of \(\rho u\), plus the reflected kernel if using odd extension. For \(y'\le 3|\sigma-\tau|\), the factor \(y'\) in the source cancels the singularity. In the remaining ball use \(\rho\le C m_{\rm loc}/y^2\) on distances below \(y/2\) by submean, where \(m_{\rm loc}\) tends uniformly to zero at the edge by absolute continuity of the area integral. This proves continuity by truncating first to a fixed neighborhood of the edge point and then shrinking it. The edge values of \(Q\) are purely imaginary.

No nontrivial real combination of the two \(Q\)-components vanishes on an open edge subinterval. Otherwise extend the corresponding scalar \(u\) by zero across that interval, using its zero Cauchy trace. In a small half-disk solve \(h=1+k^2G(\rho h)\). The solution is bounded above and below by positive constants, with \(h-1\in H^1_0\) by the same energy estimate. Extend \(h\) by 1 and \(\rho\) by 0. On the doubled local patch the quotient of the extended \(u\) by \(h\) satisfies the weak equation with conductivity \(h^2\). Indeed test below the edge and use \(h\nabla u-u\nabla h\); for a cutoff across the edge the error tends to zero by \(\nabla u=0\) on the edge, \(|u|\le Cy\), and finite energy of \(h\). [Planar divergence-form unique continuation](https://arxiv.org/abs/1004.4527) gives the contradiction. Shrink to an interval where \(|Q_2|\ge c>0\).

## 3. A boundary Lipschitz estimate for the projective derivative

Write \(E=Q_1/Q_2\), continuous up to the edge and real there. Extend by conjugate reflection. We claim, locally, for every real \(x_0\),
\[
                         |E(\tau)-E(x_0)|\le C|\tau-x_0| .             \tag{1}
\]
In the lower half-disk the equation gives
\[
           \bar\partial E=-p\rho (u_1-Eu_2)/Q_2 .
\]
By integrating \(u_y=-i(Q-\bar Q)\) from the diameter, the last numerator is bounded by \(C y\) times the largest difference of \(E(\tau)\) from values on the vertical segment joining \(\tau\) to \(\bar\tau\). The same bound holds after reflection, with \(\rho\) reflected evenly. There is no distributional jump since \(E\) is continuous.

Here are details of the endpoint estimate. On a small doubled disk with \(v=R-|\tau|\) as above, let
\[
       M_\epsilon=\sup_{\tau,x_0}\frac{v(\tau)|E(\tau)-E(x_0)|}
                                           {|\tau-x_0|+\epsilon},
\]
with \(x_0\) real in the disk. The vertical segment estimate using the common foot \(x\) gives
\[
       |\bar\partial E(\sigma)|\le C M_\epsilon
                    \rho(\sigma)y'(y'+\epsilon)/v(\sigma),
\qquad
       |\bar\partial E(\sigma)|\le C\|E\|_\infty \rho(\sigma)y'.
\]
Write \(E\) as a bounded holomorphic term plus the Cauchy transform of \(\bar\partial E\) on a slightly smaller disk, now using that smaller disk for \(v\). The transform is bounded by the second estimate and
\[
         \sup_\tau\int\frac{\rho(\sigma)y'}{|\sigma-\tau|}\,dA_\sigma
                                 \le C m ,
\]
which follows by the local submean argument of §2 using a doubled radius for \(m\), so that artificial outer-circle effects are absent. Use the same smaller disk in the definition of \(M_\epsilon\). The holomorphic term contributes a fixed bound by Cauchy's estimate, splitting at \(d=|\tau-x_0|=v(\tau)/4\). For \(d\ge v(\tau)/4\) use boundedness directly. For \(d<v(\tau)/4\), the transform difference has kernel of modulus \(d/(|\sigma-\tau||\sigma-x_0|)\). Outside \(|\sigma-\tau|<v(\tau)/2\) use the second estimate and \(v(\tau)\le2|\sigma-\tau|\). Inside, insert the first estimate with \(v(\tau)/v(\sigma)\le2\). The term with \(y'^2\) uses \(y'\le|\sigma-x_0|\). For the \(\epsilon y'\) term use \(d\epsilon/(d+\epsilon)\le d\le|\sigma-\tau|+|\sigma-x_0|\). This proves
\[
                    M_\epsilon\le C_0+C_1m M_\epsilon .
\]
Choosing the disk small and passing to zero in \(\epsilon\) proves (1). In particular \(|\bar\partial E|\le C y^2\rho\).

## 4. Finding a regular subarc

Set \(H=H_0\). Direct differentiation of the paths and the two zero identities gives, on the open side,
\[
\begin{split}
 Q&=-\mu w'+pHz',& \quad \mu'&=Aw',&\quad A'&=Bw'-p\mu z',\\
 \partial_\tau H&=(w-\bar z)Q-p z'H_1,
 & \bar\partial H&=-u\overline{z'},\\
 \partial_\tau H_1&=w'H+\tfrac12(w-\bar z)^2 Q-p z'H_2,
 & \bar\partial H_1&=-(w-\bar z)u\overline{z'} .
\end{split}                                                        \tag{2}
\]
Here \(\mu,A\) are holomorphic. Both \(\bar\partial H\) and \(\bar\partial H_1\) are bounded and tend uniformly to zero at the edge since \(y|z'|\to0\) by finite area. The bounded vectors \(H,H_1\) have nontangential limits almost everywhere by subtracting continuous Cauchy transforms and applying Fatou's theorem. Also \(\det(\mu,A)\) is not identically zero. Otherwise \(\mu'=Aw'\) gives projectively constant \(\mu\), or identically zero \(\mu\). A nontrivial complex combination of the phases then has zero Cauchy data on a regular part of the noncharacteristic joint graph, violating analytic uniqueness and the independence of the real phases.

If \(\det(\mu,H)\) stays away from zero along any sequence approaching an interior edge point, the first equation of (2) bounds \(z',w'\) wherever that determinant is sufficiently separated from zero. Its own gradient is then bounded by (2). Consequently a fixed-radius neighborhood on the open side of a sufficiently late sequence point has the same separation with half the margin: integrate on straight lines up to the first failure. This gives an open edge subinterval with bounded derivatives, hence continuous traces for \(\mu,H\) and, by the solved linear system, continuous traces for \(z',w'\).

Otherwise \(\det(\mu,H)\) tends to zero locally uniformly at the edge. Since \(Q\wedge\mu=p z'(H\wedge\mu)\), at almost every edge point the limiting \(\mu\) is collinear with \(Q\). Indeed any positive-measure failure gives angular limit zero for the holomorphic \(1/z'\), impossible by [Luzin–Privalov uniqueness](https://encyclopediaofmath.org/wiki/Luzin-Privalov_theorems). Thus
\[
                         F=\mu_1-E\mu_2
\]
has zero trace almost everywhere and \(|\bar\partial F|\le C y^2\rho\). Subtracting its continuous Cauchy transform leaves a bounded holomorphic function with continuous almost-everywhere boundary representative on the interval, so \(F\) extends continuously there by zero. This uses the local Poisson formula. In fact \(|F(\tau)|\le Cy\). For the transform difference from \(x=\Re\tau\), use the difference kernel from §3 with \(d=y\), now with source \(O(y'^2\rho)\). Alternatively extend \(F\) by zero above the edge and subtract the transform on a full disk, leaving a holomorphic term. Cauchy's estimate on a disk of radius \(y/2\), applied to the holomorphic \(\mu_1-E(x)\mu_2\) and using (1), now gives
\[
                    |(A_1-E(x)A_2) w'|\le C.                         \tag{3}
\]
At almost every edge point \(A_1-E(x)A_2\) has nonzero nontangential limit. Otherwise \(\det(\mu,A)\) would vanish on a positive-measure set of angular limits.

If \(H\) has nonzero nontangential limit on a set of positive length, select such a point where the coefficient in (3) also has nonzero limit. Along an approaching sequence both are bounded below. Equation (3) bounds \(w'\), and (2) then bounds \(z'\) where those two separations hold. Both coefficients have bounded gradients there by (1) on the real interval and (2). The same fixed-radius argument gives a subinterval with bounded \(z',w'\).

The last case is \(H=0\) almost everywhere on the edge. By subtracting the Cauchy transform as for \(F\), it extends continuously there by zero. In fact \(\partial_\tau H\to0\) locally uniformly. To see this extend by zero through the edge, so the distributional \(\bar\partial H\) equals \(f=-u\overline{z'}\) on the original side and zero above. Locally \(f=o(1)\), and on a disk of radius \(y/2\) about \(\tau\), \(\|\nabla f\|_\infty=o(1)/y\) by (2), the boundedness of \(Q\), and Cauchy estimates on \(z'\). Compare the derivatives of the Cauchy transform at \(\tau,\bar\tau\). Inside radius \(y/2\) about \(\tau\), subtract \(f(\tau)\) against the principal-value kernel to obtain \(o(1)\), and the reflected kernel is regular there. Within distance \(3y\) but outside this small disk both kernels cost \(O(1)\) in integral against the vanishing sup bound on the support side. Farther away their difference is bounded by \(Cy/|\sigma-\tau|^3\). Splitting at a small fixed distance and then shrinking that distance makes this contribution \(o(1)\) as well. The holomorphic remainder has continuous derivative, and the extension above is zero. This proves the assertion.

Equation (2) yields \(p z'H_1=(w-\bar z)Q+o(1)\), with the right side bounded below in norm. Thus \(H_1\) has nonzero nontangential limits almost everywhere by the same uniqueness argument for \(1/z'\). Repeat the argument after (3) with \(H_1\) in place of \(H\), using the last row of (2) for its gradient. Again \(z',w'\) are bounded on a subinterval.

In both degenerate cases the separated coefficient in (3) now implies that \(w'\) has continuous boundary values on a smaller interval. Indeed \(\mu,A\) extend continuously there with bounded first derivatives in the open patch. The trace identity \(\mu_1=E\mu_2\) holds everywhere. On a smaller interval \(\mu_2\ne0\) by one-sided uniqueness and the nonvanishing of \(\det(\mu,A)\) as a holomorphic function. Hence \(\mu_1/\mu_2\) extends by ordinary Schwarz reflection as a real-valued boundary ratio. Differentiating it and using \(\mu'=Aw'\) determines \(w'\) continuously. If \(H\) is separated from zero, use the first equation of (2) to extend \(z'\); in the final case use \(p z'H_1=(w-\bar z)Q+o(1)\) and continuity of \(H_1\) from its now bounded derivatives. In all cases shrink to an interval on which both derivatives are nonzero by one-sided uniqueness and nonconstancy.

## 5. Analyticity and the remaining global issue

On that \(C^1\) interval use \(g(\tau)=\overline{z(\bar\tau)}\) on the opposite half-disk. The physical edge has zero trace and the remote graph is regular. The real conormals have nonconstant projective ratio by §2. The [two-zero characteristic ODE, §§2–3](finite-wall-free-characteristic.md) applies. The local family in that ODE takes values in the \(C^1\) norm of the second-coordinate trace. At the physical end this follows using the ordinary two-axis characteristic formula with the \(C^1\) physical field and the now regular conformal coordinate. On compact interior continuation paths it follows by the assumed regular germs, and then \(V_{zw}=-pV\) gives the mixed derivative. The ODE extends \(z,w\) analytically through a smaller edge interval.

This is an implication for a chart, not a construction of the chart. In degenerating obstacles a limiting cavity may obstruct physical access, a slit can be an artificial cut in a chosen parametrization, and a limiting field need not have finite energy. One must establish the hypotheses on an actual open edge interval before drawing conclusions about angular finiteness.
