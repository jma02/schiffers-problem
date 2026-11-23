# A single real quadrature on bounded triaxial families and four modes without a size bound

Fix one three-dimensional triaxial confocal family, including center, axes and focal ellipse, one positive \(k\), and one traveling plane wave in any prescribed direction \(d\). Its unknown member can be soft or hard, including the two-sided elliptic screen at zero shortest semiaxis.

* On **any prescribed bounded interval** of shortest semiaxes, one real linear far-field measurement identifies both the radius and the wall label. One chooses a sufficiently high active separated angular mode and takes one fixed quadrature of its coefficient. On this compact prior the two label ranges have a positive gap, and the radius inverse is Lipschitz within either label, with constants depending on the selected mode and prior.
* Without any upper size bound, **two adaptive real readings** suffice, first one fixed scattered intensity and then one selected signed quadrature. With the receiver weights fixed in advance, three real readings suffice after deterministic mixing of four individually specified separated modes. The four-mode selection involves only the known family, including the finite zeros of one known radial function on a compact interval.

## 1. Physical normalization and arbitrarily high active modes

Rescale lengths by \(k\) so the frequency is one. Center and rotate the data, removing the known translation phase. Write \(z\) for the dimensionless shortest semiaxis, \(0=b_1<b_2<b_3\), \(kX_i=\sqrt{z^2+b_i}\,\omega_i\) and \(a(z)=\sqrt{(z^2+b_2)(z^2+b_3)}\). The [triaxial separation proof](soft-triaxial-signed-radius.md) constructs a real orthonormal joint eigenbasis \(\Phi_j\) for the commuting angular operators \(A_i\) on \(S^2\). Include the three commuting coordinate reflections in the simultaneous diagonalization. Denote the eigenvalues by \(\gamma_{ij}\), and the eigenvalue of \(A=\sum b_i A_i=-\Delta_{S^2}+\sum b_i\omega_i^2\) by \(\lambda_j\). The angular identities and radial equation are

\[
\sum_i\gamma_{ij}=1,\qquad
\sum_i b_i\gamma_{ij}=\lambda_j,\qquad
(a R_j')'+a Q_jR_j=0,\qquad
Q_j=\gamma_{1j}+\sum_{i=2,3}\frac{z^2\gamma_{ij}}{z^2+b_i}.
\]

All radial coefficients are real analytic across \(z=0\). A bounded potential shifts the round angular cluster of degree \(n\) by \(O(1)\); for all large \(n\) its joint modes have antipodal parity \((-1)^n\). For example the opposite parity spectrum of the unperturbed Laplacian is \(O(n)\) away, so it cannot reach this cluster under the bounded quadratic potential. Infinitely many even and infinitely many odd high modes are active at every \(d\): otherwise \(\delta_d+\delta_{-d}\), or \(\delta_d-\delta_{-d}\), would have a finite smooth angular spectral expansion. The distributional expansions exist by elliptic spectral theory on the sphere.

Let \(R=J+iY\) be normalized by \(u=\sqrt a\,R\sim(-i)^{n+1}e^{iz}\), so \(a\Im(\bar R R')=1\). The plane-wave coefficient equals \(4\pi i^n\Phi(d)J\): projection solves the same real radial equation, and ordinary stationary phase at \(\pm d\), with \(kX=z\omega+O(1/z)\), gives its regular standing-wave combination at infinity. This holds also if another known direction is used in computing \(J\). The regular factor is even or odd at \(z=0\) according to the \(\omega_1\) reflection parity of \(\Phi\), by reflecting that variable in the plane-wave integral. For each active mode the known affine calibration of its raw complex coefficient yields \(E^D=-\bar R/R\) or \(E^H=-\bar R'/R'\), respectively, in the normalization of the [spheroidal calculation](prolate-two-axial-modes-unknown-wall.md). The additive offset is real, so \(\Im E\) is itself a real linear functional of the scattered far field.

The same formulas hold at \(z=0\) for the elliptic disk. On its two faces \(\omega_1\) has opposite signs. In the signed coordinate the radial derivative part of the Dirichlet form is \(\int a|U_z|^2\,dz\,d\omega\), uniformly controlling an unweighted local radial derivative even at zero. The remaining angular kinetic weights, given by the separated rotational form in the cited proof, stay bounded and nonnegative there. In particular a smooth angular mode times a smooth radial cutoff, including one nonzero at zero, gives an admissible finite-energy exterior test at the rim and may have different traces on the two faces. Trace from a positive slice establishes the ordinary angular \(L^2\) trace at zero. Dirichlet face conditions give zero angular value; the natural Neumann variational identity gives \(a(0)R'(0)=0\) for the total radial coefficient. These justify the stated screen projections. [Ellipsoidal screens](ellipsoidal-soft-screens-and-porous-arrays.md)

## 2. High modes on a fixed bounded radial interval

Fix \(T>0\). Choose a fixed guard radius \(Z>T+2\). On \(0\le z\le Z\) the native radial coefficient obeys \(-Q_j\ge c_Z n-C_Z>0\) for all high modes. This is the endpoint coercivity proved in Experiment 3 of [the signed-radius note](soft-triaxial-signed-radius.md): the rotational energies involving the short axis are bounded below by round degree \(\ell\), even when the other rotation loses its coefficient at \(z=0\). The low round projection of a degree \(n\) perturbed angular mode is \(O(n^{-2})\), uniformly among its joint basis. In outward natural time \(ds=dz/a(z)\), the ordinary equation is \(R_{ss}=\beta_j R\) with \(\beta_j=-a^2 Q_j>0\). Choose a common sign for \(J,Y\) so that the nontrivial regular focal value or derivative is positive. The focal parity and the positive equation give \(J>0,\ J_s>0\) for \(0<z\le Z\).

For all sufficiently high modes \(S=|R|^2\) has \(S'(Z)<0\). To see this, apply the outgoing exterior Dirichlet-to-Neumann operator on the fixed smooth guard ellipsoid to the separated boundary datum \(\Phi_j\). For the normal directed from solid to fluid its principal symbol is \(-|\xi|_{\partial}\): the decaying half-space factor in outward distance is \(e^{-|\xi|t}\). The real quadratic form therefore satisfies

\[
-\Re\langle\Lambda_{\rm ext} f,f\rangle_{\partial}
\ \ge c\|f\|_{H^{1/2}(\partial)}^2-C\|f\|_{L^2(\partial)}^2 .
\]

The physical \(H^{1/2}\) norm of \(\Phi_j\) is bounded below by \(c\sqrt n\) by norm equivalence under the fixed guard chart and the high round angular projection. Its physical \(L^2\) norm is bounded. The separated radial normal derivative times the surface Jacobian is precisely \(a(Z)R'(Z)\,d\omega\) in dimensionless units. Hence \(\Re(R'(Z)/R(Z))<0\). Only the local order-one symbol enters; radiation affects lower orders. [Exterior Helmholtz Dirichlet-to-Neumann operators](https://arxiv.org/abs/1011.5261) · [Boundary symbol calculation](https://mtaylor.web.unc.edu/wp-content/uploads/sites/16915/2018/04/dton.pdf)

At the guard, \(S_s<0,\ JJ_s>0\) imply \(YY_s<0\). Since \(JY_s-J_sY=1\), necessarily \(Y<0,\ Y_s>0\) there. Propagating inward the positive two-component system for \((-Y,Y_s)\), with \(\beta>0\), preserves both signs on \([0,Z]\).

Uniformly on that fixed interval \(J,J_s=O_Z(e^{-\gamma n\log n})\). Project the known plane wave and its radial derivative at a direction maximizing \(|\Phi_j|\). The integrands are an exponential of a bounded linear form in \(\omega\) times a bounded polynomial of degree zero or one. The low angular projection of \(\Phi_j\) is superfactorial by iterating the bandwidth-two eigen-equation before degree \(3n/4\), while the plane-wave upper projection has the factorial Taylor remainder. Division by \(\max|\Phi_j|\ge(4\pi)^{-1/2}\) proves the asserted bound. All constants are uniform among high joint angular modes and in \(z\) on the indicated interval.

The unit Wronskian at \(Z\) now gives \(\max(-Y(Z),Y_s(Z))\ge c e^{\gamma n\log n}\). Along the fixed positive inward-time distance from \(Z\) to \(T\), both components \((-Y,Y_s)\) increase, the derivative of the first in inward time is the second, and the derivative of the second is \(\beta(-Y)\), with \(\beta\ge1\) there for all high degrees. Thus **both** \(-Y\) and \(Y_s\) are at least \(c_T e^{\gamma n\log n}\) throughout \(0\le z\le T\). In particular both \(E^D,E^H\to1\) uniformly on every such compact interval as the degree increases, with both ratios \(J/(-Y)\) and \(J_s/Y_s\) uniformly small. This proof allows arbitrarily eccentric physical ellipsoids in the pencil, including those near the screen.

Choose one sufficiently high active mode. The soft phase \(\theta=\arg R\) stays in \([-\pi/2,-\pi/2+\epsilon]\) and increases strictly: \(\theta_s=1/|R|^2\). The hard phase \(D=\arg R_s\) stays in \([\pi/2-\epsilon,\pi/2]\) and decreases strictly: \(D_s=-\beta/|R_s|^2\). The sign and phase choices are unaffected if the common normalization was reversed. Taking \(\epsilon<\pi/8\), \(\Im E^D=\sin(2\theta)\) strictly decreases from a nonpositive value, and \(\Im E^H=\sin(2D)\) strictly increases from a nonnegative value. At zero, exactly one of the two unspecified labels has zero imaginary part, since an even \(J\) has \(J_s(0)=0,J(0)>0\), and an odd \(J\) has the opposite. Hence the two compact ranges are disjoint, and their positive gap distinguishes the label. The derivative in each label is continuous and has strictly positive absolute minimum in \(z\) on \([0,T]\), by the ordinary endpoint, positive \(\beta\), compactness and the phase margin. This proves the real-linear, Lipschitz compact-prior assertion.

## 3. Four individually selected modes suffice on the entire unbounded pencil

Choose an active opposite-antipodal-parity pair \(A,B\), of increasing and well-separated high degrees, sufficiently high that \(|E_j^D(0)-1|,|E_j^H(0)-1|<1/4\) for both modes by §2. Write \(\Delta=\lambda_B-\lambda_A>0\). For every fixed joint mode, the radial normal-form potential is

\[
 V=1-Q+\frac{a''}{2a}-\frac{(a')^2}{4a^2}
 =\frac{\lambda_j}{z^2}+O_j(z^{-4}).
\]

The potential is real and has a convergent even Laurent expansion near infinity. Substitution of \(e^{iz}\sum_{l=0}^m c_l z^{-l}\) in the Jost equation gives the standard differentiated finite-order asymptotics: taking extra terms makes the residual \(O(z^{-m-2})\), and the outgoing sine-kernel integral for the remainder and its cosine-kernel first derivative costs one power. In particular \(|u_j|^2=1+\lambda_j/(2z^2)+O_j(z^{-4})\); in the normalized series \(c_1=i\lambda_j/2,\ c_2=\lambda_j(2-\lambda_j)/8\), and odd orders are imaginary while even orders are real. As in the [large-radius decoder](spheroid-one-reading-unknown-label-large-radius.md), for \(S=E_A+E_B\) and either label,

\[
 |S|=\Delta/z+O(z^{-3}),\qquad \partial_z|S|=-\Delta/z^2+O(z^{-4}).
\]

Indeed the two limiting calibrated phases differ by a sign, and \(\theta'_j=1/|u_j|^2\). For the hard phase the two shifts \(\pi/2+\arctan(a'|u_j|^2/(2a)-(|u_j|^2)'/2)\) differ by \(O(z^{-3})\). Since \(E^D_j=(-1)^{n_j}e^{-2iz}(1-i\lambda_j/z+O(z^{-2}))\), \((S/|S|)\exp(2i\Delta/|S|)\) tends to \(i(-1)^{n_A}\) for soft and its negative for hard. Thus \(A,B\) alone distinguish all pairs for which both radii are at least a sufficiently large \(T\).

On the compact set \(0\le z\le T\) each labeled analytic function \(S(z)\) has only finitely many zeros: it is real analytic across zero, its denominators do not vanish by the Wronskian, and its tail expansion rules out an identity. None of those zeros are at the screen by the initial choice of \(A,B\). Choose a third sufficiently high active mode \(C\) with the antipodal parity of \(A\) such that

\[
 E_C(z)\ne E_A(z)\quad\text{at every labeled zero of }S\text{ on }[0,T].
\]

At any zero with \(E_A\ne1\), this holds for all sufficiently high \(C\) because \(E_C\to1\) uniformly on the compact set. At any zero with \(E_A=1\), the positive-radius sign strictness for both labels in §2 gives \(E_C\ne1\). There are finitely many zeros and infinitely many active modes of the required parity. Now the three readings distinguish every radius in \([0,T]\) from every sufficiently large radius \(z\ge L\), across both labels: a contradictory sequence with \(z\to\infty\) would give \(E_B/E_A\to-1,\ E_C/E_A\to1\) for its far members and hence both equations at a limiting labeled core member by compactness. With \(L>T\) large enough, select one further mode \(D\) by §2 identifying the entire compact interval \([0,L]\). The cases both radii \(\le L\), both \(\ge T\), and one \(\le T\) with the other \(\ge L\) exhaust all comparisons. This proves the four-mode assertion.

The center, frame, pencil and incident direction are known in each selection. The method uses no probabilistic choice or additional illumination. Every threshold can be sought among integer degrees by the proven strict tests; the proof gives no small numerical threshold.

## 4. Two adaptive real readings, or three fixed real readings

First suppose a choice of the second receiver can use the first reading. Measure \(I=\tfrac14|E_A-E_B|^2\), the scattered intensity of one fixed angular combination: the known offsets \(1\) in the two factors cancel. Since \(|E_A|=|E_B|=1\), this determines \(s=|E_A+E_B|=2\sqrt{1-I}\). Select \(T_0\) from the known pair's tail expansion so that, for both labels, \(0<s(z)\le2\Delta/z\) at every \(z\ge T_0\). If the actual \(s=0\), take \(R=T_0\); if \(s>0\), take \(R=\max(T_0,2\Delta/s)\). The first reading proves that every candidate has radius in \([0,R]\). With this computed upper bound select the high mode from §2 and read the real number \(\Im E\). Its two signed branches distinguish the label and size. This uses exactly the same physical illumination, regardless of which second weight the first number selects.

For fixed acquisition, take the first real reading \(x=\Im E_A\). On each wall label this is a nonconstant real-analytic scalar function of radius, as follows already from its rotating tail phase. In each bounded square of radii, the locus of distinct labeled pairs with equal \(x\) therefore has dimension at most one: its defining real analytic difference cannot vanish on an open product of intervals. Exhaust this locus by compact subanalytic sets, separating the two radii from the diagonal on same-label components. On it, \(v=(\Delta E_A,\Delta E_B,\Delta E_C,\Delta E_D)\ne0\) by §3. For each such \(v\), the complex polynomial \(v_1+t v_2+t^2v_3+t^3v_4\) has at most three roots in \(t\). Over a compact piece of radius pairs and a bounded compact disk in the \(t\)-plane the set of these roots is subanalytic of real dimension at most one, by finite fibers and projection, hence has nowhere dense compact image. Exhaust pair space and the \(t\)-plane by bounded pieces. A deterministic nested sequence of closed rational disks, each in the preceding disk's interior and outside the next forbidden compact, shrinking to a point, selects a \(t\) excluded by none of the pairs. Then the single additional complex reading \(E_A+tE_B+t^2E_C+t^3E_D\) distinguishes every pair left by \(x\). Its known additive offset can be removed. Thus the first signed quadrature and the real and imaginary parts of one fixed coherent linear combination give **three fixed real measurements**, with weights supported on just these four known separated modes.

**What worked.** On a compact size prior, a high outgoing mode has negative real impedance on one fixed exterior guard. The separated equation transfers that sign and both independent amplitudes all the way down to the ordinary focal disk. The two physical labels then occupy opposite short phase arcs, so a single fixed quadrature is sufficient. At infinity, opposite-parity modes encode both label and radius; a third phase excludes the finitely many bounded states mimicking their limiting relation.

**Where it stops.** The four-mode argument does not claim the two-mode bound of the rotational or planar families for a general triaxial pencil. The single-real-quadrature result depends on the specified upper size bound. Finite angular coefficients by themselves here compare members of the supplied confocal family; the separate full-column theorem treating rivals of arbitrary shape is linked in §1.
