# A growing one-wave uniqueness band for asymmetric polynomial ovals

Fix \(A>6\) and \(m\ge4\). For the explicit planar sound-soft obstacle
\[
 D_m=f_m(\mathbb D),\qquad
 f_m(t)=t+m^{-A}(t^2+i t^3+t^m),
\]
there are \(c_A>0,m_A<\infty\) such that, for every \(m\ge m_A\), **every** single traveling plane wave at **every** \(0<k\le c_A m/\log m\) identifies \(D_m\) among all bounded star-shaped sound-soft solids with \(C^2\) boundary and connected exterior. The competitors have unrestricted area, position and star center. The true ovals have positive curvature and trivial Euclidean symmetry. The same conclusion holds for \(f_m(t)=t+m^{-A}t^m\). The thresholds here are asymptotic.

More generally let \(F\) be holomorphic and univalent with nonvanishing derivative on a neighborhood of the closed disk, with strictly positive curvature on the boundary image, and set \(D=F(\mathbb D)\). For \(f_m(t)=F(t)+m^{-A}t^m\) the full identification holds on
\[
                 k_0(F)\le k\le c(F,A)m/\log m
\]
for all sufficiently large \(m\). For any \(A>2\), all the corresponding conclusions hold with upper endpoint \(m^\beta\) for each \(0<\beta<\min(1,(A-2)/4)\). Throughout the remaining positive frequencies below \(k_0(F)\), the wall-node theorem still gives inclusion of the true solid in every matching star-shaped rival. A compact set of those wave parameters also gives full identification for all sufficiently large \(m\) when the reference total's exterior nonzero set is connected for each parameter in that set. [Wall nodes and material inclusion](polynomial-wall-nodes-order-all-star-shaped-rivals.md) · [Compactness of exterior nonzero chambers](robust-fixed-solid-illumination-bank.md)

## The ray estimate needed on the fixed reference

At the upstream supporting point \(p=p(d)\) of \(D\), the exterior unit normal is \(-d\). Write \(y(t)=p-td\), \(P(x)=e^{ikd\cdot x}\), and \(w=U-P\) for the reference scattered field. The planar reflected-ray estimates for the fixed reference, with \(B_p(t)=(1+2\kappa(p)t)^{-1/2}\), give
\[
 \begin{aligned}
  e^{-ik(d\cdot p+t)}w(y(t))&=-B_p(t)+O_{C^1([0,1])}(k^{-1}),\\
  e^{-ik(d\cdot p+t)}w(y(t))&=-B_p(t)+O(k^{-1}t^{-1/2}),\qquad t\ge1 .
 \end{aligned}                                                    \tag{1}
\]
The reference is fixed while \(d\) varies on the circle. The boundary-current expansion is uniform in incident angle on this compact family, the incidence cosine is one at \(p(d)\), and the curvature there is bounded above and below by positive constants. The stationary-phase charts and their complementary nonstationary estimates in the reflected-ray proof are uniform under this parameter, including the compactification \(1/t\) at the far end. For a disk rotation invariance gives the same uniformity directly. Formula (1) is the reference estimate used below. Every estimate for the moving boundary will follow from a perturbation of its differential operator. [Derivation of both parts of (1)](../Schiffer_Ansh/scratchpad/illuminated-rays.md) · [Uniformity in incidence](homothetic-single-wave-all-frequencies.md) · [Ecevit and Eruslu, Theorem 1, boundary-current asymptotics](https://arxiv.org/pdf/1609.02216)

## Comparing physical fields on one fixed exterior

First assume \(A>9\), and write \(\epsilon=m^{-A}\). Extend the boundary parametrization change to a plane diffeomorphism \(\Phi_m\) equal to the identity off a fixed collar of \(\partial D\). In signed normal coordinates \((\theta,r)\) add \(\epsilon\chi(r)e^{im\theta}\) to the physical position, where \(\chi=1\) near zero and has support inside the collar. In the asymmetric disk example also add \(\epsilon\chi(r)(e^{2i\theta}+i e^{3i\theta})\). The identity extension has \(C^j\) displacement bounded by \(C_j\epsilon m^j\), \(0\le j\le3\), and is a global diffeomorphism for all large \(m\) by its small \(C^1\) displacement. It carries the reference exterior \(E\) onto the exterior of \(D_m\).

Let \(L_m v=(\Delta(v\circ\Phi_m^{-1}))\circ\Phi_m\) and \(B_m=L_m-\Delta\). The second-order coefficient difference involves the inverse first derivative of \(\Phi_m\); the first-order coefficients also involve its second derivative. Taking one derivative and using \(\epsilon m\to0\) gives, on a fixed bounded collar neighborhood \(Q\) in \(E\),
\[
          \|B_m v\|_{H^1(E)}\le C\epsilon m^3\|v\|_{H^3(Q)} .
                                                               \tag{2}
\]
All sources in (2) have support in one fixed closed bounded part of \(\overline E\). They may extend up to the true reference boundary.

Let \(R(k)g\) be the outgoing solution of \((\Delta+k^2)v=g\) on \(E\) with zero Dirichlet trace. For \(k\ge1\), a fixed support for \(g\), and fixed bounded observation neighborhoods up to the boundary,
\[
 \|R(k)g\|_{H^1_{\rm loc}}+ k\|R(k)g\|_{L^2_{\rm loc}}\le C\|g\|_2,
 \qquad
 \|R(k)g\|_{H^3_{\rm loc}}\le C k^2\|g\|_{H^1}.
                                                               \tag{3}
\]
The first estimate is the nontrapping or star-shaped Dirichlet resolvent estimate. The second is ordinary local \(H^3\) elliptic regularity on the fixed smooth Dirichlet domain with right hand side \(g-k^2v\) in \(H^1\), using the first estimate on a larger neighborhood. Subtract from the reference total a cutoff of \(P\) vanishing near the wall and equal to \(P\) near infinity. The difference is outgoing with zero trace and compact forcing of \(L^2\) norm \(O(k)\). Thus \(\|U\|_{H^1_{\rm loc}}=O(k)\). The homogeneous equation and elliptic regularity give \(\|U\|_{H^3(Q)}=O(k^3)\), uniformly over directions. [Baskin, Spence and Wunsch, Theorem 3.1, equation (29)](https://arxiv.org/pdf/1504.01037)

On \(H^1(E)\) sources supported in the fixed closed collar, (2) and (3) give \(\|B_m R(k)\|\le C\epsilon m^3 k^2\). This tends uniformly to zero for \(1\le k\le m\). Solve
\[
               (1+B_mR(k))g=-B_m U
\]
by the norm-convergent Neumann series. Then \(U+R(k)g\) solves the pulled-back total-field problem, with the original incident wave at infinity and homogeneous wall trace. Exterior uniqueness gives
\[
         \|U_m\circ\Phi_m-U\|_{C^1_{\rm loc}}\le C\epsilon m^3 k^5
                                                             \tag{4}
\]
by (2), (3) and planar \(H^3\) embedding. The same bound holds for \(w_m\circ\Phi_m-w\), since the local \(C^1\) difference \(P\circ\Phi_m-P\) is \(O(\epsilon(km+k^2))\). Off a fixed large ball \(\Phi_m\) is the identity and \(V=R(k)g\) is the outgoing difference. Multiply \(V\) by a smooth cutoff vanishing on the collar and equal to one outside a larger ball. Its free outgoing volume source is a fixed-annulus commutator using only \(V,\nabla V\), so its \(L^1\) norm is at most the right hand side of (4) times a fixed constant. The outgoing kernel \((i/4)H_0^{(1)}(k|x-z|)\) is uniformly bounded for \(k\ge1\) past a further unit separation. This extends the value bound for the scattered difference to the entire far region.

Along \(x(t)=\Phi_m(y(t))\), the difference of the two scattered fields after multiplication by \(e^{-ik(d\cdot p+t)}\) therefore tends to zero in \(C^1([0,1])\) and uniformly in value for \(t\ge1\). The derivative costs at most an additional \(k\), so the near error is bounded by \(C\epsilon m^3 k^6=o(1)\) uniformly on \(1\le k\le m\). On \([0,1]\), \(B_p\) is bounded below and \(B'_p\le-b<0\) uniformly. Choose \(k_0(F)\) large in (1), then \(m\) large in (4). The derivative of \(|w_m(x(t))|\) on \([0,1]\) is then strictly negative by \(C^1\) continuity of the modulus away from zero. At \(t=0\) the exact Dirichlet boundary condition gives \(|w_m(x(0))|=1\). For \(t\ge1\) the second line of (1) has a uniform margin below unit modulus, preserved by (4) and the far-region estimate. Hence
\[
            |w_m(x(t))|<1,\qquad U_m(x(t))\ne0
               \quad(0<t<\infty,\ k_0(F)\le k\le m).
\]
This single curve starts at the moving wall and escapes to infinity. Every strictly enclosing matching rival would put a zero of \(U_m\) on it. An enclosing rival touching the true boundary has an exposed same-side contact. The Dirichlet contact theorem identifies the connected true and rival boundaries and their bounded sides. Star-shapedness and the connected exterior ensure the rival has one boundary component. Together with inclusion from the nodes, this proves the general high-frequency assertion. [Same-side contact and component propagation](../Schiffer_Ansh/scratchpad/cusp.md)

To reach the stated exponents take \(0<s<1\). The undifferentiated coefficient estimate is \(\|B_m\|_{H^2\to L^2}\le C\epsilon m^2\). Interpolating with (2) gives \(H^{2+s}\to H^s\) norm \(O_s(\epsilon m^{2+s})\). Likewise \(R(k):L^2_{\rm comp}\to H^2_{\rm loc}\) has norm \(O(k)\) by (3) and the \(H^2\) Dirichlet estimate. Interpolating with the \(H^3\) estimate in (3) gives \(H^s\to H^{2+s}\) norm \(O_s(k^{1+s})\) for the localized resolvent. These interpolations can be made on ordinary Sobolev spaces on the smooth exterior, with fixed smooth cutoffs on input and output equal to one on the collar. The equation for \(g\) is solved there with the input cutoff inserted; its right hand side then forces \(g\) to be supported in the collar. The reference total has local \(H^2\) norm \(O(k^2)\) by its homogeneous equation, the \(L^2\) bound \(O(1)\) from the incident cutoff argument and fixed-domain elliptic regularity. Thus its local \(H^{2+s}\) norm is \(O_s(k^{2+s})\). Planar \(H^{2+s}\) embeds in \(C^1\). The Neumann-series norm is now bounded by \(C_s\epsilon m^{2+s}k^{1+s}\), and the demodulated \(C^1\) error by \(C_s\epsilon m^{2+s}k^{4+2s}\). For \(A>6\) choose \(s>0\) with \(6+3s<A\); the error tends to zero uniformly for \(k\le m\). For the asserted \(\beta\) choose \(s>0\) with \(2+s+\beta(4+2s)<A\) and use \(k\le m^\beta\). These ranges also make the Neumann-series norm tend to zero. The rest of the ray and node arguments uses the same constants as above for the fixed choice of \(s\).

## Closing the bounded frequency interval for the disk

At every positive \(k\) and every direction, the disk total has locally discrete complex zeros in its open exterior. Its exterior nonzero set is therefore connected. Convergence of \(D_m\) to the disk by the diffeomorphisms above implies Dirichlet Mosco convergence on any fixed truncating ball, by pullback of functions or by inner and outer concentric disk bounds. The compactness theorem for exterior nonzero chambers then implies, on each compact positive band and uniformly in \(d\), that every equal-data rival of a sufficiently late \(D_m\) is contained in \(\overline D_m\). Only the exterior portion of that theorem is used. The small-capacity uniqueness theorem applies uniformly for \(k\) near zero since the true solids lie in one bounded disk. The same compact-band argument applies to the general reference on compact parameter sets satisfying the stated connectedness condition. [Disk angular-fiber proof, Experiments 2–3](../Schiffer_Ansh/scratchpad/soft-disk-angular-fibers.md) · [Compactness of the physical exterior nonzero chamber](robust-fixed-solid-illumination-bank.md) · [Low-frequency capacity bound](../Schiffer_Ansh/scratchpad/capacity-all-dimensions.md)

For the explicitly asymmetric example the opposite inclusion follows from the wall-node proof with the low-degree part \(F_m(t)=t+\epsilon(t^2+i t^3)\). On a fixed larger disk \(F_m\to\mathrm{id}\) in every derivative. In the node equations the divided difference \(H\) and its first derivatives therefore have uniform bounds and \(|H|\) has a uniform positive lower bound. The chord and curvature margins for univalence and convexity are uniform as well. These are all the reference-dependent bounds in the net, tangent, transport and star-center arguments. They give the same \(c_A m/\log m\) band. Intersecting the inclusions completes the proof at every frequency stated.

Finally, any Euclidean symmetry induces by \(f_m\) an automorphism or an antiautomorphism of the disk. The corresponding polynomial identity for the two parametrizations excludes a finite Möbius pole, since a nonconstant polynomial composed with a map having such a pole has a pole there. In the orientation-reversing case one conjugates the parameter first to apply this holomorphic identity. The disk map is therefore \(t\mapsto\eta t\) or \(t\mapsto\eta\bar t\) with \(|\eta|=1\). Its fixed zero forces vanishing of the translation part of the physical symmetry. The linear coefficient of \(f_m\) forces the physical multiplier also to be \(\eta\), and the real nonzero quadratic coefficient gives \(\eta^2=\eta\) in either case. The imaginary nonzero cubic coefficient excludes conjugation. Thus only the identity remains.
