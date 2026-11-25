# One incident plane wave distinguishes spheroids in three dimensions

For either fixed boundary condition and every \(k>0\), the full complex far field of a single prescribed plane wave identifies an obstacle within the class of single solid spheroids, allowing arbitrary position, orientation, and semiaxes. This includes both prolate and oblate shapes and balls. Incidence may be axial, transverse, or oblique. Against a general admissible rival, a prolate spheroid forces its entire closed focal segment into one closed component of the rival. An oblate spheroid forces the same for its focal ring and forbids exterior loops linking that ring an odd number of times. The sizes and the rest of the rival's wall require additional information outside the spheroid class.

The proof below uses the standard separated forward equations. Adelman, Gumerov and Duraiswami give the plane-wave scattering expansion for both boundary conditions. Miloh represents individual prolate wave functions by sources on the focal segment. The issue here is whether a prescribed incident plane wave could cancel the detectable singularities upon adding up the modes. No priority claim is made. [Adelman, Gumerov and Duraiswami](https://users.umiacs.umd.edu/~ramanid/pubs/Adelman_Gumerov_Duraiswami_JASA_2014.pdf) · [Miloh](https://www.akzh.ru/pdf/2016_6_pp663-671.pdf)

## 1. Continue the measured field in spheroidal coordinates

Put the center at zero and the axis along \(z\), remove the harmless constant incident phase, and write \(f>0\) for the focal scale. For \(\sigma=1\) (prolate) or \(\sigma=-1\) (oblate), put \(P(\xi)=\xi^2-\sigma,\ c=kf,\ \eta=\omega_z,\ \omega\in S^2\). The map into physical space is
\[
 X(\xi,\omega)=f\big(\sqrt{P(\xi)}\,\omega_x,\sqrt{P(\xi)}\,\omega_y,\xi\eta\big).
\]
The prolate physical branch has \(\xi>1\), the oblate branch \(\xi>0\). The wall has constant \(\xi=\xi_0\) in this branch. The homogeneous wall condition is \(u=0\) or \(u_\xi=0\). On the round unit sphere take an orthonormal joint eigenbasis of \(A=-\Delta_{S^2}+\sigma c^2\eta^2\) and the axial rotation generator \(-i\partial_\phi\), with eigenvalues \(\lambda_j,m_j\). A separated radial coefficient has equation
\[
(P R_j')'+(c^2\xi^2-\lambda_j-\sigma m_j^2/P)R_j=0. \tag{1}
\]
Indeed the azimuthal coefficient before separation splits as \(1/(1-\eta^2)+\sigma/P\). Also \(m_j^2\le\lambda_j+c^2\) by the angular energy. [NIST prolate coordinates](https://dlmf.nist.gov/30.13) · [NIST oblate coordinates](https://dlmf.nist.gov/30.14)

Set \(s_j=(1+\max(0,\lambda_j))^{1/2}\). Both wall Cauchy traces of the scattered field have angular coefficients bounded by \(C_b e^{-b s_j}\) for every \(b>0\). Here are details needed for inward continuation.

* The scattered Dirichlet trace in the soft problem, or its coordinate derivative in the hard problem, is a plane-wave trace with a sign. It has the form \(g=p(\omega)e^{i v\cdot\omega}\), with \(p\) of degree at most one. Its high round spherical-harmonic tail decays faster than every exponential in degree, by truncating the exponential series, since restrictions of polynomials of degree \(L\) have no higher round harmonics.
* This decay transfers to the spheroidal eigenbasis. Write \(\Pi_L\) for round harmonics of degrees at most \(L\) and \(\Phi_j\) for a normalized joint eigenfunction. Multiplication by \(\eta^2\) couples degrees at distance at most two, by polynomial degree and self-adjointness. Project the angular eigen-equation. If \(L(L+1)<\lambda_j\),
\[
\|\Pi_L\Phi_j\|_2\le {c^2\over\lambda_j-L(L+1)}\|\Pi_{L+2}\Phi_j\|_2 .
\]
Starting at \(L=\lfloor s_j/2\rfloor\) and iterating up to \(3s_j/4\) costs \(O(s_j^{-2})\) per step for at least \(s_j/9\) steps for large \(j\). The low projection is superexponentially small in \(s_j\). Splitting \(\langle g,\Phi_j\rangle\) at \(L\) gives the desired decay.
* The outgoing boundary map between the two coordinate Cauchy traces is diagonal on this joint basis. Projection onto one angular mode commutes with the differential equation. At large \(\xi\), \(X=f\xi\omega+O(\xi^{-1})\) uniformly with angular derivatives, and \(\partial_{f\xi}X=\omega+O(\xi^{-2})\). The radiating field satisfies \(w=O(\xi^{-1})\) and \(\nabla w=ik\widehat Xw+O(\xi^{-2})\) from differentiation of its outgoing layer representation. The projected mode is outgoing since the same radial estimate persists after projection and its smooth fixed angular factor contributes only lower-order errors in the physical radial derivative. Exterior uniqueness then gives diagonality even in a joint eigenspace of multiplicity greater than one. The diagonal multipliers grow polynomially in \(s_j\). The usual bounded exterior Dirichlet-to-Neumann and Neumann-to-Dirichlet maps on the fixed smooth wall give this by applying each to one normalized angular mode, multiplying by the fixed smooth positive coordinate metric factors to convert derivatives and measures as required. All fixed angular Sobolev norms of the eigenmode grow polynomially by elliptic regularity on the sphere. Thus both traces obey the asserted rapid decay.

On any compact \(\xi\) interval in \((1,\infty)\) in the prolate case, or in \(\mathbb R\) in the oblate case, Grönwall applied to \((R_j,R'_j/s_j)\) in (1) bounds the amplification by \(C e^{C s_j}\). Higher derivatives cost polynomial factors. The angular eigenvalue count below \(s_j\le t\) is \(O(1+t^2)\) by min–max comparison with the round sphere. Summing gives smooth continuation throughout those coordinate domains, including \(\xi=0\) for the oblate field. On regular physical coordinate patches this solves Helmholtz, hence is real analytic there by elliptic regularity. The same continuations hold after adding the incident wave.

**What worked.** Bandwidth two of the spheroidal angular perturbation transfers the incident wave's factorial tail to both Cauchy traces. The radial amplification uses this spare decay to pass through any fixed compact coordinate interval with \(P>0\).

**Where the first analogy fails.** The prolate radial equation is singular at \(\xi=1\). Extending its solution onto both sides by the oblate argument would lose the focal segment's logarithmic singularity.

## 2. Read the full focal ring of an oblate spheroid

The full real oblate map is a two-sheeted cover away from the ring \(\rho=f,z=0\), with \(\rho=(x^2+y^2)^{1/2}\). Its sheet exchange is \((\xi,\eta,\phi)\mapsto(-\xi,-\eta,\phi)\). Indeed
\[
\bigl(\rho^2+z^2-f^2+2ifz\bigr)/f^2=(\xi+i\eta)^2.
\]
The transverse map to the complex left side has rank two at every ring point, so a little meridian about that point exchanges the roots. Elsewhere the two roots together with the azimuth give regular preimages (the \(\omega\) coordinates handle the poles on the axis). The cover is connected because deleting the one-dimensional preimage ring from \(\mathbb R\times S^2\) leaves a connected manifold.

The two field germs are different. Equality of germs on one patch would give equality under the deck transformation throughout the regular cover by analytic continuation. The field would descend and be locally bounded at the ring by the smooth coordinate continuation. A smooth compact curve in three dimensions is removable for a bounded Helmholtz solution. To check this directly, use a cutoff increasing from zero to one as an affine function of log distance between \(\epsilon^2\) and \(\epsilon\) from the ring. The tubes have transverse area element \(O(r\,dr)\), so the cutoff has gradient squared integral \(O(1/|\log\epsilon|)\). Caccioppoli with these cutoffs and boundedness first gives finite local gradient energy, then testing with the same cutoffs yields the weak equation across the ring by Cauchy–Schwarz. The bounded weak solution extends smoothly. The descended scattered wave would be entire and outgoing, hence zero. The incident wave fails the Dirichlet trace everywhere and its Neumann trace at a support point in its direction. This is a contradiction.

Therefore continuation of the physical germ along a small meridian, joined to infinity by any path avoiding the ring, changes that germ. If one ring point were in the connected exterior of a rival, such a based loop can be chosen in that exterior (a smooth curve removed from an open connected three-dimensional set does not disconnect it). A rival physical field is single-valued there, contradiction. This puts the whole ring in one closed component of the rival. More generally any loop of odd linking number with the ring exchanges the sheets: equivalently the complex quantity in the displayed identity winds an odd number of times about zero, as follows by transverse meridians or by intersection with the disk spanning the ring. Such a loop in the rival exterior is impossible.

**What worked.** Boundedness on the regularized coordinate domain makes trivial monodromy equivalent to an impossible entire extension. Every meridian, wherever taken on the ring, then detects the singularity.

**Where it stops.** A rival may surround the ring by solid material. The topological condition alone gives no radial semiaxes.

## 3. Detect every open part of a prolate focal segment

The prolate map is bijective and regular from \((1,\infty)\times S^2\) onto physical space minus the closed focal segment joining \(z=-f\) to \(z=f\). There is no linking monodromy for a line segment in three-dimensional space. Instead average the continued scattered field over all rotations about the focal axis. This retains precisely \(m=0\). Near an interior portion of the segment, write \(\xi=\cosh y\). As \(y\downarrow0\), its averaged field divided by \(\log(1/y)\) converges on compact interior \(\eta\)-intervals to a real-analytic complex-valued coefficient \(B(\eta)\). We next justify convergence and show \(B\not\equiv0\).

Each averaged radial mode satisfies
\[
(\sinh y\,R_y)'=(\lambda-c^2\cosh^2 y)\sinh y\,R . \tag{2}
\]
Put \(s=(1+\max(0,\lambda))^{1/2}\), \(y_0=\operatorname{arcosh}\xi_0\), and \(y_*=\min(y_0,1/s)\). In \([y_*,y_0]\), the system for \((R,R_y/s)\) has norm growth controlled by integration of \(C s+\coth y\). Thus its amplification is bounded by \(Ce^{Cs}\) there, including the factor from the logarithmic integral. On \(0<y<y_*\), set \(\tau=\log(\tanh(y_*/2)/\tanh(y/2))\). Then
\[
R_{\tau\tau}=(\lambda-c^2\cosh^2y)\sinh^2y\,R,\qquad
|(\lambda-c^2\cosh^2y)\sinh^2y|\le C e^{-2\tau}.
\]
The initial values of \(R,R_\tau\) at \(\tau=0\) have the same \(Ce^{Cs}\) bound times the wall data. Volterra's integral equation and Grönwall, dividing the bound for \(R(\tau)\) by \(1+\tau\), give \(|R(\tau)|\le C(1+\tau)(|R(0)|+|R_\tau(0)|)\), since \((1+v)e^{-2v}\) is integrable. In particular \(R_\tau\) tends to a finite \(b_j\), and \(R-b_j\tau\) has a finite limit, since \(\int_0^\infty (1+v)^2 e^{-2v}\,dv<\infty\). The finitely many low eigenvalues satisfy the same conclusion directly. Since the wall data decay arbitrarily exponentially, so do the \(b_j\), and the bound for each mode divided by \(1+|\log y|\) is summable including the angular sup norms.

For each fixed mode \(\tau/\log(1/y)\to1\). Thus \(B(\eta)=\sum_{m_j=0} b_j\Phi_j(\eta)\) by dominated convergence, in fact uniformly for \(-1\le\eta\le1\). On compact subsets of \((-1,1)\) the angular differential equation has analytic coefficients with \(1-\eta^2\ne0\). Continuation to a fixed small complex neighborhood costs at most \(Ce^{Cs_j}\), by the first-order system for \((\Phi_j,\Phi'_j/s_j)\) and the polynomial real-axis bounds. The sum there converges holomorphically, proving the asserted real analyticity in the interior.

If \(B\) vanished identically on an interval, analyticity and angular orthogonality would give all \(b_j=0\). Every averaged outgoing radial solution would then be bounded as \(y\downarrow0\) and satisfy \(\sinh(y)R_y=-R_\tau\to0\). Its constant flux \(\operatorname{Im}(\bar R\sinh(y)R_y)\) from (2) is zero. At infinity the flux of the individually outgoing mode is a positive constant times its far-field squared norm, so its far field vanishes. Equivalently the physical flux on spheroids is \(f\operatorname{Im}(\bar R P R')\|\Phi_j\|^2\) by the metric, and equals the far flux by Green's identity. Rellich gives zero mode. This would annihilate the whole averaged scattered wave.

The averaged incident wave is \(e^{ikd_z z}J_0(k\sqrt{1-d_z^2}\,\rho)\). It cannot satisfy the homogeneous condition on the spheroid. Its value at a pole has modulus one. For Neumann and \(d_z\ne0\) its axial derivative at a pole is nonzero. For \(d_z=0\), take points close to a pole with \(\rho>0\) small: \(J'_0(k\rho)\ne0\) and the outward normal has nonzero radial component. The averaged scattered field must therefore be nonzero, proving \(B\not\equiv0\).

Any open subsegment contains points with \(B\ne0\). If a rival missed such a subsegment, its physical field would extend across a ball centered there. Its field equals the prolate continuation off the segment throughout the rival exterior with the segment removed, by connectedness and continuation from infinity. On a smaller ball, rotational averaging about the axis would give a bounded averaged scattered field, contradicting the logarithmic blowup above. Hence the rival contains the entire closed segment in its closure. A connected segment lies in one closed obstacle component since there are finitely many, positively separated.

**What worked.** The azimuthal average cannot scatter trivially, even for exactly transverse incidence. The nontrivial analytic coefficient of its logarithm prevents an accidental interval of cancellation of the focal singularity.

**Where it stops.** The proof allows isolated zeros of the logarithmic coefficient. It detects singular support by failure of extension in every neighborhood, and does not assert pointwise blowup along every approach.

## 4. Distinguish the type and the remaining confocal size

For two prolates, equality continues off both focal segments. If a point of the interior of one segment were off the other, a small ball there would provide a smooth extension, contradicting part 3. Interchange the shapes to obtain equal segments. This argument examines the *continued* field of the rival spheroid even inside its physical solid. Two oblates with different rings are distinguished by a based meridian at a point on just one ring, along a path avoiding both. An oblate and a prolate are distinguished by a meridian at a ring point off the segment, since prolate continuation along any such loop is single-valued. The single-valued punctured continuation for a ball similarly excludes equality with an oblate or a prolate. Two balls with different centers have different single-point singular supports. [Ball continuation](modes.md)

After locating a common nondegenerate focal set the candidate spheroids are levels of the same coordinates. Suppose their levels are \(\xi_0<\xi_1\). Projection of the smaller obstacle's total wave on the angular eigenbasis between those levels satisfies (1), with zero values or zero derivatives at both ends. Integrating by parts gives
\[
0=\int_{\xi_0}^{\xi_1}P|R'_j|^2+
(\lambda_j+\sigma m_j^2/P-c^2\xi^2)|R_j|^2\,d\xi .
\]
In prolate coordinates the coefficient of \(|R_j|^2\) is positive for all large \(\lambda_j\). In oblate coordinates use \(P\ge1+\xi_0^2>1\) and \(m_j^2\le\lambda_j+c^2\) to reach the same conclusion. All sufficiently high angular modes would vanish on the shell and then throughout the exterior by (1). This contradicts the plane-wave asymptotic. Indeed on large levels \(X=f\xi\omega+O(1/\xi)\) uniformly and the scattered wave tends uniformly to zero. The incident traces have a fixed positive \(L^2(S^2)\) norm and tend weakly to zero. For the last fact integrate a test function first over parallels orthogonal to \(d\), then apply the Riemann–Lebesgue lemma in \(\omega\cdot d\). Uniformly small errors preserve weak convergence, which in a fixed finite-dimensional space would imply norm convergence to zero. The analogous concentric-ball argument uses round harmonics. Thus the two spheroids coincide.

**What worked.** The singularity structure fixes the confocal family and shell energy fixes its unique radial level. Both arguments apply at the prescribed frequency and incidence.

**Where it stops.** Arbitrary smooth competitors need not have a focal continuation surface. The rival-enclosure conclusions of parts 2 and 3 survive in that setting, while the recovered-type and shell arguments compare two individual spheroids.
