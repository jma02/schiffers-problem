# Large-clearance scalar coincidences for a forward Gaussian receiver

Throughout, \(k>0\) and the actual plane wave \(e^{ikd\cdot x}\) are fixed. The receiver has the same angular axis \(a=d\), concentration \(\kappa>0\), and focus \(z\). It measures \(B_F(z)=\int_{\mathbb S^{n-1}} e^{ik\omega\cdot z} e^{\kappa d\cdot\omega}F(\omega,d)\,d\sigma/\int e^{\kappa d\cdot\omega}\,d\sigma\). The beam axis means the line through \(z\) parallel to \(d\). We specify whether a distance refers to the nominal transverse waist \(\sqrt\kappa/k\) at the focus or to the beam footprint at a distant axial plane.

## 1. Two explicit strictly nested planar disks with a forward scalar coincidence

Take \(k=16,\ \kappa=13\). In the orthonormal frame \((d,Jd)\), let the outer disk be centered at the origin with scaled radius \(kR=32\), and the inner disk have scaled radius \(kr=8\) and scaled center \((-22,-6)\). Strict nesting follows from \(\sqrt{520}+8<32\). There is **exact equality of the two complex Gaussian scalars** for a focus whose scaled coordinates \((X,Y)=kz\) satisfy
\[
 \big\|(X,Y)-(-398.91957915,-31.35100014)\big\|_\infty<10^{-7}.
\]
The axis crosses an outer chord longer than \(12.8/k\) and misses the inner disk by more than \(4.81\sqrt{13}/k\). The focus is \(12.5\) outer radii from the outer center. The beam arriving at the disk has propagated a long distance and its footprint is substantially broader than its waist at the focus. The real parts of the normalized forward *angular observations* \(F(d,d)\), sharing the same overall disk normalization for both bodies, lie in \((33.57739738,33.57739740)\) and \((8.98895005,8.98895006)\).

The [interval checker](gaussian_forward_fresnel_certificate.py) proves a simple zero by contraction. In the common nonzero normalization and after removing the phase \(e^{iX}\), the integrable disk profile at scaled relative focus \((x,y)\) is
\[
 \sum_{m\ge0}(2-\delta_{m0})\,\frac{J_m(kR)}{H_m^{(1)}(kR)}
    \cos(m\theta)e^{13(\cos\theta-1)}e^{ix(\cos\theta-1)+iy\sin\theta}.
\]
For the inner disk use \((x,y)=(X+22,Y+6)\). Its translation phase \(e^{ik(d-\omega)\cdot c}\) is then accounted for even with the common dephasing. We use the unnormalized angular average, differing from the designated scalar by a common nonzero factor. Its derivatives have factors \(i(\cos\theta-1),i\sin\theta\).

The exact rational cylindrical Bessel seed and recurrence calculation includes all orders through \(64\). For \(m\ge65\) the Poisson representation bounds \(|J_m(r)|\le\min(1,(r/2)^m/m!)\). The negative-\(Y_m\) recurrence and this numerator give a real-circle tail \(<10^{-22}\) at both \(r=8,32\). Evaluate the resulting finite expansion and its first derivatives by a 1024-node trapezoid with outward rounding throughout. On \(|\Im\theta|\le1/2\), the absolute sum of the \(129\) terms is at most \(129 e^{32}\) before the Gaussian and focus factors, since \(|J_m/H_m|\le1\). The Gaussian is bounded by \(e^{13(\cosh(1/2)-1)}\). Since \(|x|+|y|<450\), the phase factor is bounded by \(e^{450\sinh(1/2)}\). Each first derivative costs a factor below \(3\). Thus the whole strip sup is \(<e^{280}\). Fourier-coefficient decay bounds the real trapezoid error by \(2e^{280}/(e^{512}-1)<10^{-90}\). This also bounds the simpler angular quadrature of the Gaussian weight alone.

For the two-real-component difference \(f\), at the displayed center \(p\) the verified approximate inverse \(A\) has norm \(<3956\), \(\|Af(p)\|_\infty<9.10\,10^{-9}\), and \(\|I-A Df(p)\|_\infty<6.93\,10^{-10}\). Each real second partial derivative on the square is bounded by \(33.36\), using the sum of the absolute modes, angular average of the unnormalized weight below \(0.12\), and factors of modulus at most two. Consequently \(u\mapsto u-Af(u)\) maps the \(10^{-7}\) square strictly into itself with Lipschitz constant \(<0.053\). The contraction gives the exact coincidence, and the inverse derivative remains nonsingular in the square. Arbitrarily small smooth perturbations of both disks preserve a nearby coincidence by the implicit function theorem. They may make both obstacles analytic, strictly convex and free of any isometry; the explicit asymmetric exterior conformal maps in [the earlier construction](gaussian-scalar-nested-and-scans.md) suffice. Translating the resulting configuration fixes any prescribed focus. This also preserves strict clearance and inequality of the full columns.

The [exploratory survey](gaussian_forward_disk_search.py) sampled dimensionless radii \(8,16,24,32,48\) and various inner radii and eccentricities. It found no waist-scale zero with the focus inside the outer circle. An axial extension from \(O(R)\) to the longer diffraction scale of order \(kR^2\) found the certified example. Absence in a grid is a computational observation.

At the exact center of a disk there is a separate positivity control. In the common partial-wave normalization, writing \(x=kR\),
\[
 \Re B_R(0)=\sum_{m\in\mathbb Z}\frac{I_m(\kappa)}{I_0(\kappa)}
               \frac{J_m(x)^2}{|H_m^{(1)}(x)|^2}>0 .
\]
All weights are positive and \(J_0,J_1=-J_0'\) never vanish simultaneously. Every real linear projection of the complex centered reading nevertheless fails to be strictly inclusion monotone for a nonzero choice of projection. Indeed \(J_m/H_m=(1+\overline{H_m}/H_m)/2\), and the fixed-order large-argument Hankel expansion gives \(\overline{H_m}/H_m=i(-1)^m e^{-2ix}+o(1)\). The Gaussian weights are absolutely summable, so a finite-order cutoff followed by a uniform tail bound gives
\[
 B_R(0)=\frac{e^\kappa}{2I_0(\kappa)}+
         \frac{i e^{-\kappa}}{2I_0(\kappa)}e^{-2ix}+o(1).
\]
Here \(\sum I_m(\kappa)=e^\kappa\), \(\sum(-1)^mI_m(\kappa)=e^{-\kappa}\). Thus every nonzero real linear projection has alternating large-radius subsequences above and below its midpoint, even when the focus and both disk centers coincide exactly.

### Infinitely many exactly equal complex readings at the common sphere center

In dimension \(n\ge2\), put \(p=n-1\). If \(\kappa>p/2\), then already the family of concentric spheres with the focus fixed at their common center has infinitely many pairs of distinct radii with identical complex forward Gaussian readings. The outer radii tend to infinity while the corresponding inner radii stay bounded. This result concerns an axis that meets both bodies.

Normalize the spherical angular harmonics by zonal polynomials \(P_l(1)=1\), and expand \(e^{\kappa t}=\sum_{l\ge0} c_lP_l(t)\). In the plane one may take the even Fourier series. The coefficients are nonnegative with factorial decay, by the Funk–Hecke integral or the power series of \(I_{l+(n-2)/2}(\kappa)\). Write \(C=\operatorname{avg}e^{\kappa d\cdot\omega}\), \(\nu_l=l+(n-2)/2\). Separation of the incident plane wave and the outgoing radial wave cancels their opposing \(l\)-dependent phases in the far field. Removing the one common nonzero dimensional constant gives
\[
 B(x)=\frac1C\sum_{l\ge0}c_l\,\frac{J_{\nu_l}(x)}{H_{\nu_l}^{(1)}(x)},
 \qquad x=kR.
\]
For example, expanding the plane wave as \(\sum_l c_{n,l} i^l (kr)^{-(n-2)/2}J_{\nu_l}(kr)P_l(\omega\cdot d)\) gives a far-field kernel with the reproducing zonal multiplicities \(c_{n,l}\), up to a common constant. Pairing this kernel against the Gaussian recovers exactly its coefficients \(c_l\). Put \(A=e^\kappa/(2C)\), \(b=e^{-\kappa}/(2C)\), and \(Z=B-A\). Dominated convergence and \(J_\nu(x)/H_\nu(x)\to0\) at zero give \(|Z(0+)|=A>b\). At infinity a second-order expansion gives
\[
 |Z(x)|=b\left[1-\frac{p\kappa(2\kappa-p)}{2x^2}+O_\kappa(x^{-3})\right],
 \qquad \arg Z(x)=\tfrac{p\pi}{2}-2x+O_\kappa(x^{-1})\pmod{2\pi}.
 \tag{1}
\]

To verify this formula, use signed weights \(W_l=(-1)^lc_l/e^{-\kappa}\), summing to one. With \(a_l=(4\nu_l^2-1)/8\), the outgoing phase ratio in \(J_\nu/H_\nu=(1+\bar H_\nu/H_\nu)/2\) gives
\[
 \frac{Z(x)}{b\,e^{ip\pi/2-2ix}}
 =1-\frac{2i}{x}\sum W_la_l-\frac{2}{x^2}\sum W_la_l^2+O_\kappa(x^{-3}).
\]
The dimension \(n\) is fixed in these constants. Uniform summation follows from the exact Hankel representation
\[
 \frac{H_\nu^{(1)}(x)}
 {\sqrt{2/(\pi x)}e^{i(x-\nu\pi/2-\pi/4)}}=
 \frac1{\Gamma(\nu+1/2)}\int_0^\infty
  e^{-s}s^{\nu-1/2}(1+is/(2x))^{\nu-1/2}\,ds.
\]
It follows from the real Laplace integral of \(K_\nu\) by changing variables and analytically continuing the resulting integral to argument \(-ix\). For \(\nu\le 2x^{1/8}\), Taylor's integral remainder after the quadratic term is bounded by \(C(1+\nu)^3(s/x)^3e^{(\nu+3)s/(2x)}\). Gamma integration makes its error \(O((1+\nu)^6/x^3)\), since \((1-(\nu+3)/(2x))^{-\nu-7/2}\) stays uniformly bounded in this range. The first coefficient is \(ia_l/x\); the quadratic coefficient is real and cancels when dividing the conjugate series by the series. The same polynomial remainder therefore bounds that ratio. For \(l>x^{1/8}\) the original ratio has modulus one, and the factorial coefficient tail with any fixed polynomial factor decays faster than every inverse power of \(x\). [NIST DLMF, modified Bessel Laplace integral](https://dlmf.nist.gov/10.32.E8)

The eigenvalue \(\lambda_l=l(l+p-1)\) of \(-\Delta_{\mathbb S^p}\) gives \(a_l=\lambda_l/2+\mathrm{constant}\). Write \(D=(1-t^2)\partial_t^2-pt\partial_t\) for the zonal spherical Laplacian. Evaluating \(De^{\kappa t}\) and \(D^2e^{\kappa t}\) at the antipode \(t=-1\), where \(P_l(-1)=(-1)^l\), gives
\[
 \sum W_l\lambda_l=-p\kappa,\qquad
 \sum W_l\lambda_l^2=p\kappa((p+2)\kappa-p).
\]
Consequently \(\sum W_la_l^2-(\sum W_la_l)^2=p\kappa(2\kappa-p)/4\). Taking the absolute value gives (1).

If \(\kappa>p/2\), the tail of \(Z\) approaches the radius-\(b\) circle strictly from the inside and winds around its center without bound. Choose an early finite time \(x_0\) with \(|Z(x_0)|<b\), then a small positive \(\eta\) with \(|Z(x_0)|<b-\eta\). A compact initial subarc crosses from radius \(b\) to radius \(b-\eta\) inside that closed annulus, using first and last hitting times. Its lift to the annular covering strip joins its two radial edges and has bounded angular coordinate. Every sufficiently late tail lies in \(b-\eta<|Z|<b\), and its lifted angle tends to \(-\infty\). Therefore it crosses infinitely many \(2\pi\)-translates of the early crosscut: enclose the chosen compact lift in a finite rectangle in the strip. A curve going from strictly to the right of this rectangle to strictly to its left, while remaining between the radial edges, must meet a curve joining those two radial edges. This rectangle crossing property applies to continuous curves and needs no simplicity assumption. Projection gives the exact scalar coincidences. The full columns of distinct spheres differ, as the fixed-argument large-order asymptotic of \(J_{\nu_l}(x)/H_{\nu_l}(x)\) distinguishes every positive radius through its factor \(x^{2\nu_l}\).

## 2. A forward receiver can miss a change even with the focus inside the new solid

**Theorem.** Fix any \(k,\kappa,d,z\), any transverse clearance \(L>0\), and any fixed bounded smooth sound-soft obstacle \(K_0\) with connected exterior. Translate \(K_0\) sufficiently far transversely to get \(K\) at distance \(>L\) from the receiver axis. There is a smooth soft solid \(D\) strictly containing \(\overline K\), with \(z\) in its interior, such that
\[
                  B_{F_D}(z)=B_{F_K}(z),\qquad F_D(d,d)\ne F_K(d,d).
\]
The outer solid may have four components if \(K_0\) is connected. In dimensions \(n\ge3\), it can also be chosen connected with connected exterior when \(K_0\) is connected. One can choose \(K_0\) asymmetric, and likewise the connected outer geometry. This construction allows thin parts and provides no lower bound on the area of the new wall around the focal point.

Put the focus at zero, absorbing the common translation phase. Write \(v(x)=\int w(\omega)e^{-ik\omega\cdot x}\,d\sigma\) and \(E(x)=e^{ikd\cdot x}v(x)\), where \(w\) is the normalized Gaussian weight. The key is that the values of \(E\) already positively span the complex plane, despite forward alignment. Let
\[
  b_n(w)=\operatorname{avg}_{\mathbb S^{n-1}}e^{iw\omega\cdot e}.
\]
This is the normalized real Bessel profile, \(\sin w/w\) in three dimensions and \(J_0(w)\) in two. Take a negative local minimum \(w_*\) of \(b_n\), which exists by Bessel oscillation. Set \(\rho=\sqrt{\kappa^2+w_*^2}\), pick \(e\perp d\), and define \(p(X)=(Xd+\rho e)/k\). Put \(C_\kappa=\operatorname{avg} e^{\kappa d\cdot\omega}>0\). Continuing the spherical exponential integral in its vector argument gives
\[
 E(p(X))=e^{iX}b_n\big(\sqrt{\rho^2-(\kappa-iX)^2}\big)/C_\kappa .
\]
Thus \(E(p(0))=b_n(w_*)/C_\kappa<0\) and its derivative in \(X\) is \(iE(p(0))\) because \(b_n'(w_*)=0\). The two values at \(\pm X\) are conjugate for real \(X\). For small fixed \(X>0\), the factors at \(p_0=0,\ p_1=p(X),\ p_2=p(-X)\) are therefore \(1\) and a nonreal conjugate pair with negative real part. Their convex hull contains zero strictly.

For the translated background obstacle \(K\), replace \(E(p_j)\) by \(v_j=U_K(p_j,d)V_K(p_j)\), where \(V_K\) is the total solution for the incident Herglotz field \(v\). As the translation tends to transverse infinity, the point values of \(U_K-I\) tend to zero by translation covariance and far-field decay. The same assertion for \(V_K-v\) follows by integrating the scattered plane waves, with the far-region bound for the fixed reference obstacle uniform in incident direction. This preserves the strict cone above. It also gives \(\Re[U_K(p_j,d)U_K(p_j,-d)]>1/2\) for all three sites, since the free product is one. Fix such a translate, also satisfying the desired clearance.

Enlarge the smooth \(K\) by a normal parallel offset \(\epsilon^2\) to \(K_\epsilon\). Its two measured changes are \(O(\epsilon^2)\) by smooth shape dependence at fixed geometry. Add disjoint small Dirichlet balls at \(p_j\) with first-order strength \(\epsilon t_j\), where each \(t_j\) ranges in a fixed compact subinterval of \((0,\infty)\). For \(n\ge3\) their Newtonian capacities are exactly \(\epsilon t_j\). In the plane use radii \(\exp[-2\pi/(\epsilon t_j)]\). Write \(D_{\epsilon,t}\) for the resulting union and let \(c_{n,k}\ne0\) be the outgoing free fundamental solution's far prefactor. Uniformly on the parameter set,
\[
 \frac{B_{F_{D_{\epsilon,t}}}(0)-B_{F_K}(0)}{-c_{n,k}\epsilon}
       =\sum_{j=0}^2 t_j v_j+o(1).
\]
For the forward angular value the corresponding leading expression is
\(\sum_j t_j U_K(p_j,d)U_K(p_j,-d)\). In particular its real part is positive uniformly when the \(t_j\) stay positive. These are expansions for the *physical* exterior boundary problem. To verify them, use the total outgoing Green kernel of \(K_\epsilon\) in a three-sphere single-layer system. On each scaled sphere the inverse constant-charge block has total charge \(\epsilon t_j\) times its exciting incident value to relative \(o(1)\) in the scaled distribution norm (or absolute \(o(\epsilon)\) when that value vanishes). Cross blocks are smooth since the centers are separated. Their fields are \(O(\epsilon)\), so contribute only \(o(\epsilon)\) to the leading charges. Smooth convergence of the background, separation and compactness of the \(t_j\) give uniform errors. Pairing with the reciprocal exterior solution gives the stated coefficients. The detailed one-ball operator scaling and block extension are in [the earlier probe proof, §1](common-exterior-probe-transfer.md). [Planar acoustic small-disk justification](https://www.fresnel.fr/perso/cassier/papers/Foldy-Lax.pdf)

Fix \(t_0=1\). Since the perturbed triangle still contains the origin in its interior, \(\sum t_jv_j=0\) has a solution with \(t_1,t_2>0\), and its real \(2\times2\) derivative in these two weights is invertible. Choose a closed parameter disk around it contained in the positive quadrant. The limiting affine map has nonzero degree at zero on that disk. For small \(\epsilon>0\), the physical scalar difference on its boundary stays uniformly close after scaling, so the same degree gives exact equality somewhere inside. The separately controlled forward angular value differs everywhere on the parameter disk. The focus lies at the center of an added ball throughout.

One may instead begin with empty background and omit its enlargement. The same degree shows that an entire complex neighborhood of zero (of radius proportional to the common strength \(\epsilon\)) occurs among forward Gaussian scalar readings of nonempty obstacles containing the focus. The exactly zero reading coexists with nonzero forward angular scattering. The construction below makes these examples connected for \(n\ge3\).

### Connecting the components in dimensions three and higher

For each such fixed small \(\epsilon\), join the enlarged background and the three balls by a smooth embedded finite tree of arcs entering their interiors. Use a tree without cycles, with positive clearance from the other solids away from endpoint entries. For parameters in a sufficiently small compact disk the same arcs can terminate in the common inner parts of the variable balls. Thicken the arcs to radius \(\delta\) and smooth the ball junctions in collars shrinking with \(\delta\). The result can depend smoothly on the ball radii, e.g. prepare one joined member and use smooth radial diffeomorphisms supported in disjoint fixed center neighborhoods to transport the three attachment regions with the radii. The radii stay in compact positive intervals. These maps preserve the central radially straight portions of the arcs. The joined body has connected exterior when \(K_0\) does: successively attaching each separate ball by a single embedded tube creates no closed separating surface in the exterior.

As \(\delta\downarrow0\), the scattering fields of the joined bodies converge to those of the corresponding disjoint bodies, uniformly for the compact parameter disk. Here is the reason the dimension matters. A finite tree of smooth arcs has zero \(H^1\) capacity in \(n\ge3\); logarithmic cutoffs in distance to arclength give the borderline three-dimensional case. For \(\delta_j\downarrow0,\ t^{(j)}\to t\), the zero-extended Dirichlet spaces in a fixed truncating ball converge in the Mosco sense to the space with just the disjoint bodies removed. For the weak limit, open subsets of each limiting body's interior are eventually solid. For recovery, smooth tests compactly separated from the limiting bodies can be cut off near the polar tree with \(H^1\) cost tending to zero, followed by a diagonal approximation. Use a fixed exterior collar to leave the truncating sphere trace unchanged. The compactness and uniqueness argument for the exact outgoing sphere boundary condition then gives strong local convergence of the total fields. In detail, unbounded solutions normalized in \(H^1\) would have a weak homogeneous limit solving the disjoint exterior problem by Mosco recovery. Exterior uniqueness, compact \(L^2\) convergence and the bounded-domain Gårding estimate for the exact outgoing sphere form force the normalized norms to zero. The unnormalized weak limits therefore solve the desired problem, with smooth convergence in the common exterior collar and hence convergence of the two far measurements. Compactness of the parameter disk gives the claimed uniformity.

Choose \(\delta\) so small that the boundary degree and the forward angular gap persist. Apply degree once more to obtain exact scalar equality for the connected pair. If a prescribed finite length of the beam axis is required inside \(D\), one may include that segment as a terminal branch of the same tree, extended slightly beyond the required endpoints. To impose asymmetry, choose \(n+1\) affinely independent marked vertices of the tree and there leave round caps of distinct radii \(c_j\sqrt\delta\). Use tangentially smoothed junctions with no open spherical patch of those radii (a rotational meridian interpolating with nonconstant curvature suffices). Straight cylindrical connectors and curved tubes of radius \(\delta\) have a radial principal curvature of magnitude \(1/\delta\), while the remaining original walls have curvatures bounded for fixed \(\epsilon\). Thus any isometry preserves each individual marked cap's sphere center, forcing it to be the identity. The zero-capacity limit and uniform degree persist with these vanishing caps. In dimension two a nondegenerate connecting arc has positive capacity, so this proof gives a disconnected general example there. Section 1 provides connected, convex examples in that dimension at its specified focus distances.

**Outcome.** The exact forward Gaussian average has no universal strict inclusion sign, even for connected smooth physical obstacles, and even when its axis meets only the outer body. The first test realizes this with an explicit planar convex pair at a distant waist. The second places the focus in added solid and allows every prescribed clearance for the inner obstacle, with connectedness in \(n\ge3\). Its limit uses very small scattering components and thin connections, and does not give a lower bound for the area of an illuminated boundary patch. The true forward angular observation obeys its own optical theorem; the two distinct full columns here are separated by that angular observation.
