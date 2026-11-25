# A three-dimensional one-wave theorem in terms of Newtonian capacity alone

Fix \(k>0\) in \(\mathbb R^3\). Normalize Newtonian capacity by \(\operatorname{cap}(\overline B_a)=4\pi a\), and use \(a=\operatorname{cap}(\overline D)/(4\pi)\) for the capacitary radius of an arbitrary admissible sound-soft obstacle. Then
\[
                         ka\le 1/8
\]
implies that one prescribed incident traveling plane wave determines \(D\) among **all** admissible sound-soft obstacles. The threshold allows arbitrary diameter, orientation, curvature and component count, including components arbitrarily far apart. Every step concerns deterministic full complex far-field data for the prescribed single wave.

## Experiment 1. Test the Helmholtz kernel against charges supported on an extended small-capacity set

Write \(K=\overline D\), \(c=\operatorname{cap}(K)=4\pi a\). Its Newtonian equilibrium potential \(p\) equals one on \(K\), tends to zero at infinity and has \(\int|\nabla p|^2=c\). The admissible \(C^2\) wall makes \(p\) continuous. Equivalently one may obtain \(p\) by extending the exterior capacitary Dirichlet solution as one in \(D\). Set \(\chi=(2p-1)_+\), \(M=\sqrt2,\ L_0=\sqrt{8/3}\). This compactly supported function equals one on \(K\) and satisfies
\[
 \|\nabla\chi\|_2\le M\sqrt c,\qquad
 \|\chi\|_2\le L_0 a\sqrt c,\qquad
 \sup_x\left(\int_{\operatorname{supp}\chi}|x-y|^{-2}\,dy\right)^{1/2}
 \le M\sqrt c. \tag{1}
\]
For \(0\le b_0<b_1\le1\), \(\int_{b_0<p<b_1}|\nabla p|^2=(b_1-b_0)c\). Indeed the signed charge \(-\Delta p\) lies on the boundary where \(p=1\); its total mass is \(c\) by testing against \(p\). Testing against \(F(p)\), \(F(s)=\min((s-b_0)_+,b_1-b_0)\), gives the identity by the chain rule. Spatial cutoffs justify these tests since \(p=O(1/r)\) and \(\nabla p=O(1/r^2)\). Applied to \((b_0,b_1)=(1/2,1)\) this gives the first inequality of (1). The cutoff \(\min(1,p/s)\) for \(s<1/2\) equals one near \(\{p\ge1/2\}\) and has energy \(c/s\) by the same identity. Letting \(s\uparrow1/2\) bounds the capacity of \(\operatorname{supp}\chi\) by \(2c\). The isocapacitary inequality then bounds its volume by that of \(B_{2a}\), giving the second estimate. The integral of \(|x-y|^{-2}\) over a set of that volume is at most its integral over \(B(x,2a)\), equal to \(8\pi a=2c\). [Isocapacitary inequality](https://ems.press/journals/rmi/articles/17452)

Let \(X\) be the Hilbert space completion of smooth complex surface charges on \(\Gamma=\partial D\) in the homogeneous dual norm
\[
 \|\sigma\|_*=\sup_{\|\nabla v\|_2\le1}|\langle\sigma,v\rangle|
             =\|\nabla (S_0\sigma)\|_{L^2(\mathbb R^3)},\qquad
 S_0\sigma(x)=\left\langle\sigma(y), (4\pi|x-y|)^{-1}\right\rangle .
\]
The supremum tests the completion of compactly supported smooth functions in gradient norm. The equality is the Riesz isometry for the fundamental solution of \(-\Delta\), proved first for smooth surface densities by weak integration by parts and then by completion. We use the usual conjugations in dual pairings, so the static single-layer form is the Hilbert inner product on \(X\). Limits in \(X\) are compactly supported distributions supported on \(\Gamma\). All tests below can first be made with smooth surface charges and continued by the estimates. Since \(\chi\) has trace one on \(\Gamma\), each smooth test \(f\) costs at most \(\|\nabla(\chi f)\|_2\).

Set \(g(x)=(e^{ik|x|}-1)/(4\pi|x|)\). Its continuous value at zero comes from
\[
 g(r)=\frac{ik}{4\pi}\int_0^1 e^{ikrs}\,ds .
\]
For \(r>0\) this gives \(4\pi |g|\le k,\ 4\pi|g'|\le k^2/2,\ 4\pi|g''|\le k^3/3\). In the weakly differentiable sense the gradient of any unit directional derivative is bounded by \((k^3/3+k^2/(2r))/(4\pi)\), from the Cartesian Hessian of a radial function. The singularity is locally square integrable in three dimensions. With \(t=ka\) put
\[
 A_0=M+L_0t/2,\qquad A_1=M+L_0t/3.
\]
For \(v=g*\sigma\), applying (1) to \(g(x-\cdot)\) and its coordinate derivatives gives
\[
 \|v\|_\infty\le \frac{k\sqrt c}{4\pi}A_0\|\sigma\|_*,
 \qquad
 \|\nabla v\|_\infty\le \frac{\sqrt3\,k^2\sqrt c}{4\pi}A_1\|\sigma\|_* . \tag{2}
\]
For the coordinate derivative the three terms, divided by \(k^2\sqrt c/(4\pi)\), are \(M/2\) from \(\nabla\chi\), \(L_0t/3\) from the radial second derivative, and \(M/2\) from the \(1/r\) term. Taking the three-coordinate Euclidean norm gives \(\sqrt3\). One may mollify \(g\) first. After convolution the estimates follow by Minkowski from the same uniform-in-\(x\) translated bounds. For smooth charges the mollified potentials converge to the usual continuous potential with the asserted Lipschitz bound. The uniform bounds pass to \(X\) by completion.

**What worked.** The cutoff controls both the measure on which test derivatives are paid and the gradient cost of the cutoff. Neither depends on the diameter. A sign-changing charge can have much larger total variation than its Newton energy would suggest, so the entrywise bound on the kernel alone would not give (2).

## Experiment 2. Invert the physical single layer and trap the filled union

For \(\sigma,\tau\in X\), test \(v=g*\sigma\) against \(\tau\) by inserting \(\chi\). Equations (1) and (2) imply
\[
 |\langle \tau,g*\sigma\rangle|
 \le B(t)\|\tau\|_*\|\sigma\|_*,
 \qquad B(t)=t(M A_0+\sqrt3 L_0t A_1).
\]
For the incident wave \(I=e^{ikd\cdot x}\) the functional similarly costs
\(\|\nabla(\chi I)\|_2\le \sqrt c\,(M+L_0t)\) for every real unit \(d\). The Helmholtz single-layer form is the sum of the static inner product and the perturbation above. For \(0\le t\le1/8\), \(A_0<1.517,\ A_1<1.483,\ B(t)<0.334\). A Neumann series on \(X\) finds a charge \(\sigma\) with
\[
 \langle \tau,S_0\sigma+g*\sigma+I\rangle=0\quad(\tau\in X),
 \qquad \|\sigma\|_*\le\frac{M+L_0t}{1-B(t)}\sqrt c<\tfrac52\sqrt c .
\]
The trace here is meaningful since \(S_0\sigma\in\dot H^1\) and \(g*\sigma\) is locally Lipschitz. In particular the variational identity tests against all smooth surface densities, so gives the zero Dirichlet trace. Off \(\Gamma\) the sum \(S_0\sigma+g*\sigma\) is the outgoing Helmholtz potential of the compactly supported distribution \(\sigma\): identity with the kernel holds by approximation, testing the smooth kernel in \(y\) localized near \(\Gamma\) away from \(x\). Its outgoing behavior follows by differentiating the usual large-distance expansion a finite number of times in \(y\) on a fixed compact neighborhood of the support. Exterior uniqueness identifies this potential with the physical scattered field \(w\). Finally (2) gives
\[
               \|w-S_0\sigma\|_{L^\infty(E)}
                \le \tfrac52 t A_0 <1/2. \tag{3}
\]

Suppose a rival \(D'\) has equal data. Let \(G\) be the unbounded component of the common exterior and \(H=\mathbb R^3\setminus G\). Rellich, unique continuation, the zero wall conditions and \(|I|=1\) give \(|w|=1\) everywhere on \(\partial G\), taking traces from \(G\). By (3), \(|S_0\sigma|>1/2\) there. The Newton potential restricted to \(G\) extends continuously to its boundary by its representation as the difference of the physical field and the continuous \(g*\sigma\). Use the trial equal to one on \(H\) and \(\min(1,2|S_0\sigma|)\) on \(G\). It equals one in a neighborhood of \(H\) by strictness and compactness, and its Dirichlet energy is at most \(4\|\sigma\|_*^2<25c\). It yields
\[
                         \operatorname{cap}(H)\le25c . \tag{4}
\]
For compact support of the trial, multiply by spatial cutoffs at radii going to infinity. For each fixed compactly supported charge in \(X\), its Newton potential at large distances is \(O(1/r)\) by testing against the differentiated smooth localized Newton kernel; hence cutoff error tends to zero. Mollification preserves the value one near \(H\).

If the obstacles differ, the two independent real projections of the physical total field supply sign-changing Dirichlet eigenfunctions on a bounded discrepancy component inside \(H\). Faber–Krahn for its two complementary sign sets gives \(|H|\ge2\omega_3(\pi/k)^3\). This lower bound, including the independence argument for a single traveling plane wave and zero traces at rough contacts, is proved in the companion capacity experiment. Isocapacity yields
\[
 \frac{k\operatorname{cap}(H)}{4\pi}\ge 2^{1/3}\pi .
\]
This contradicts (4), whose bound gives \(k\operatorname{cap}(H)/(4\pi)\le25/8<2^{1/3}\pi\). It proves the theorem.

**What worked.** Direct inversion in the Newton-energy norm controls the difference between the actual complex outgoing potential and a static potential of small *global* Dirichlet energy, pointwise. Using the exact energy of a layer of the capacitary potential improved the first \(1/64\) threshold to \(1/8\). **Limitation.** The constant is sufficient. This proof uses the three-dimensional kernel difference and its locally square integrable second derivatives. In higher dimensions the analogous estimates require a separate analysis.

## Experiment 3. Explicit long-wire and sparse-array bounds

Let \(D\) lie within distance \(\epsilon\) of a line segment of length \(L\). At distance \(s\) its capsule has volume \(\pi Ls^2+4\pi s^3/3\) and surface area \(2\pi Ls+4\pi s^2\). Take the trial for Newton capacity equal to one up to distance \(\epsilon\), zero after distance \(T>\epsilon\), and linear in \(\log s\) between them. Its Dirichlet integral gives
\[
 \frac{\operatorname{cap}(\overline D)}{4\pi}
 \le\frac{L}{2\log(T/\epsilon)}
       +\frac{T-\epsilon}{\log^2(T/\epsilon)} .
\]
One may first enlarge \(\epsilon\) slightly to meet the open-neighborhood convention and then take its limit. In particular, with \(T=1/k\), the fully explicit condition
\[
 \epsilon\le k^{-1}\exp\!\left[-2kL-\sqrt{4(kL)^2+8}\right]
\]
suffices against every admissible rival, for a single pure plane wave at any orientation. It follows by putting \(s=\log(1/(k\epsilon))\) and solving \(kL/(2s)+1/s^2\le1/8\).

If \(D\) is contained in finitely many balls \(B(x_j,r_j)\), the same theorem applies whenever \(k\sum_j r_j\le 1/8\), irrespective of the centers. Indeed capacity is subadditive, as follows by taking the maximum of capacitary trials for all the balls and summing their energies as an upper bound. **What worked.** Both geometric criteria are explicit, and the second imposes no separation hypothesis on a sparse array. **Limitation.** For the straight tube the sufficient thickness decreases exponentially in \(kL\). The calculation gives no necessary thickness.
