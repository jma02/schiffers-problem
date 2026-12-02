# One physical phase on two opposite interior patches of a near-critical guard

Scale \(k=1\), take incident wave \(e^{ix}\), and let \(D\subset\overline B_a\) be the planar native solid. The two real quadratures of its total field \(U\) on any connected native discrepancy \(C\) are independent Dirichlet eigenfunctions of eigenvalue one. They have to approximate the *same* comparison eigenfunction on two separated open patches with one common real linear combination. We give a quantitative test, a uniform gap for smooth curved guards at their simple third threshold, and a finite-reading singleton result for the strong-scattering axial examples at native radius \(2.23\) through \(2.367\). The guard test uses only the original plane wave.

## Measured Gram inequality

Let \(P\) be a known bounded connected Lipschitz guard for both occupied solids and their filled joint hull, with
\[
 \lambda_2(P)<\lambda_3(P)\le1<\lambda_4(P).
\]
A convex guard containing both solids suffices. Let \(\phi\) be the real unit third mode. Set \(d=1-\lambda_3(P)\), \(b=\sqrt{d/(\lambda_4(P)-1)}\), and write \(Q(u,v)=\int(\nabla u\cdot\nabla v-uv)\). Suppose \(W_+,W_-\Subset P\setminus\overline B_a\) are disjoint connected open patches on opposite sides of the disk, with native \(|U|>0\) throughout each. Put \(W=W_+\cup W_-\). Assume \(\|\phi\|_{L^2(W_\pm)}>b\) separately. Choose any real nonnegative \(\eta\in C_c^\infty(W)\) and calculate
\[
 K_\eta=\min_{\tau=\pm1}\{-Q((\tau\phi)^+,\eta)\}
                  -b\|(-\Delta-1)\eta\|_2 .
\]
If \(K_\eta>0\), choose \(s>0\) with \(2sK_\eta-s^2 Q(\eta,\eta)>0\), and set
\[
 \Gamma=\frac{2sK_\eta-s^2Q(\eta,\eta)}
                {(\sqrt{1+b^2}+s\|\eta\|_2)^2}.
\]
Here and below all eigenspaces and least-squares coefficients are real. A native-side discrepancy then requires
\[
 \boxed{\displaystyle
       \min_{c\in\mathbb C}\|\phi-\Re(cU)\|_{L^2(W)}
                     \le b+\sqrt{d/\Gamma}.}                       \tag{1}
\]
If \(a<j_{1,1}\), failure of (1) identifies the native among all rivals in this guard. A rival inside the native disk would independently require three modes in that disk. Any other rival has a nonempty native-side discrepancy. No boundary patch of the guard has to be straight or externally reached by a path with nonzero pressure.

**Proof.** Choose the native-side connected discrepancy \(C\subset P\), the positive unit ground state \(h\) in it, and its two physical quadratures. Extend these three Dirichlet functions by zero. Their span has Rayleigh quotient at most one. Take an element perpendicular to the first two guard modes, normalized to have unit coefficient on \(\phi\). This coefficient is nonzero since the fourth guard eigenvalue exceeds one. Write the same element in its two representations,
\[
 g=\phi+v = t h + \Re(cU)\mathbf1_C .
\]
Here \(v\perp\phi_1,\phi_2,\phi_3\). With \(\gamma=1-\lambda_1(C)>0\), orthogonality in the chamber gives
\[
                -\gamma t^2=Q(g,g)=-d+Q(v,v),\qquad
                \|v\|_2\le b,\qquad \gamma t^2\le d.
\]
The boundary of \(C\) in native fluid has zero native pressure. Each connected patch is therefore either wholly in \(C\) or misses it. In the latter case \(g=0\) there, contradicting the assumed mass of \(\phi\) on that patch. Thus both patches are in the very same \(C\). [Discrepancy trace](../../finite_list_short.tex)

Take \(\tau\) with \(\tau t\ge0\) and put \(u=(\tau g)^+\in H^1_0(C)\). The chamber equation \((-\Delta-1)(\tau g)=-\gamma\tau t h\) gives \(Q(u,u)=-\gamma\tau t\int_C h u\le0\). The positive-part map is a contraction in \(L^2\); moving both derivatives onto the smooth test \(\eta\) gives \(Q(u,\eta)\le-K_\eta\). Thus \(u+s\eta\) is an admissible trial in \(C\) with \(Q(u+s\eta,u+s\eta)\le-2sK_\eta+s^2Q(\eta,\eta)\). Its norm is at most \(\sqrt{1+b^2}+s\|\eta\|_2\), giving \(\gamma\ge\Gamma\). On both patches \(\phi-\Re(cU)=t h-v\). Taking its norm proves (1). This use of an actual physical phase is additional to the [weighted-capacity test](229-native-capacity.md), which allowed the full three-dimensional space, including the positive ground state, to approximate the third mode.

The left side of (1) is a two-by-two Gram calculation. Write \(T=(\Re U,\Im U)^t\), \(G_\pm=\int_{W_\pm} T T^t\), \(z_\pm=G_\pm^{-1}\int_{W_\pm}T\phi\), and let \(r_\pm\) be the separate minimal residual norms. Both Gram matrices are positive definite by unique continuation and the traveling plane at infinity. The **square** of the joint residual is exactly
\[
 r_+^2+r_-^2+
 (z_+-z_-)^t(G_+^{-1}+G_-^{-1})^{-1}(z_+-z_-).                    \tag{2}
\]
This follows by minimizing the sum of the two completed squares. The last term measures the error caused by using different physical phases at the two sites. The patches may be selected from the measured native continuation and may have different shapes.

## A uniform margin using an interior nodal segment on each side

Let a fixed guard \(P_0\) as above be critical, \(\lambda_3(P_0)=1\), with simple third eigenfunction \(\phi_0\). Suppose its zero set contains two regular open intervals of the incident axis, one beyond each end of \(\overline B_a\), in the interior of \(P_0\). Then there is \(\epsilon>0\) such that all matching rivals confined to \((1+\epsilon)P_0\) coincide with their native in \(\overline B_a\), provided \(P_0\) is convex and \(\overline B_a\Subset P_0\). The same statement holds for a nested family of open guards with the same spectral and interior-eigenfunction convergence as these dilates. The argument only needs the zero line to have a nonzero projection of the incident direction.

Take the compact closure of all physical native fields on compact exterior subsets. Its members are still the prescribed plane plus an outgoing wave with the original exterior disk. On either axial interval no limiting field vanishes identically; moreover no nonzero real projection of such a field vanishes identically there. Real analyticity continues the identity along the corresponding entire exterior half-ray. A nonzero sinusoid along that ray cannot be canceled by the decaying scattered field. For each limit, choose two small closed balls centered at its nonzeros on the indicated regular intervals, staying in exterior fluid. Their interiors are the patches. Both have positive \(\phi_0\) mass. Every such limiting field has strictly positive least-squares residual on their union: an exact fit on an open patch would vanish along the axial subinterval, forcing \(c=0\), whereas \(\phi_0\) is nontrivial there. Positive definiteness makes the residual continuous under local convergence. [Exterior compactness at fixed native size](191-all-size-planar-list.md)

Take \(\eta\) nonnegative and positive across the nodal segment inside the first ball. At criticality \(-Q((\pm\phi_0)^+,\eta)=\int_{\{\phi_0=0\}} \eta|\nabla\phi_0|\,ds>0\) for both signs by integrating by parts on the respective side of the regular line. A finite set of choices of ball pairs and bumps covers the compact field family, with strictly positive margins for the patch mass, nonvanishing, bump and joint residual. Upon small dilation of the guard, \(d,b\to0\) and its unit third eigenfunction converges smoothly on these fixed patches. Thus \(\Gamma\) stays bounded away from zero for the finite menu. Inequality (1) fails uniformly. The strict inclusion of the disk in the critical guard gives \(j_{1,1}^2/a^2=\lambda_3(B_a)>\lambda_3(P_0)=1\) by strict Dirichlet monotonicity, which covers a rival contained in the native disk. This interior test applies to curved comparison boundaries. The [straight-edge compactness argument](188-polygon-edge-gap.md) instead cuts out balls crossing the *outside* of the guard. For a fixed strictly enclosing physical obstacle, an earlier [buried-rival criterion](92-first-pair.md) used an isometry of a limiting entire real phase.

For the forty-cut polygon of the axial capacity example, \(1<\lambda_3(P)<1.003\); its third mode is the simple first odd mode, strictly positive on the upper half. The levels below it are even and \(\lambda_4>1.1\). Every wall has centered clearance above \(3.48\), as follows by squaring its rational support inequality. Thus \(P_0=\sqrt{\lambda_3(P)}P\) has both required intervals outside \(B_{2.367}\), for example subintervals of \(5/2<|x|<3\) on the axis. For native radius through 2.367 any actual rival has to leave some fixed enlargement \((1+\epsilon)P_0\). It is possible to use genuinely curved guards with the same spectral ordering: replace the maximum of the normalized affine wall inequalities by the logarithm of the sum of their exponentials divided by the steepness parameter, and use its unit sublevel. The uniformly convergent convex approximations are symmetric, strictly convex and smooth (the affine normals span the plane with two opposite pairs). Concentric dilations sandwich each approximation with factors tending to one. The half-domain Dirichlet and even-sector min–max bounds converge by the same inclusions, so the isolated odd third mode persists. Scale again to exact criticality. The established endpoint \(2.225\) has a separate physical [guard certificate](237-native-radius.md). No explicitly bounded \(\epsilon\) here puts every rival at \(2.23\) in the required guard. [Polygon and spectral inequalities](229-native-capacity.md)

## A strict joint-phase cost on separated measurements

An explicit model shows the last term of (2) can matter even with the correct incident wave and a third mode of the correct parity. Take
\[
 P=(-5,5)\times(-H,H),\quad \alpha=\pi/10,\quad
 \beta=\sqrt{1-\alpha^2},\quad H=\pi/\beta,\quad
 \phi=\cos(\alpha x)\sin(\beta y)/\sqrt{5H}.
\]
The separated Dirichlet eigenvalues \(n^2\alpha^2+j^2\beta^2/4\), \(n,j\ge1\), give exactly two levels strictly below the simple \(\lambda_3=1\). Use \(U=e^{ix}\), the limit of vanishing sound-soft disks. Take \(W_+\) with \(|x-\pi|<1/4,\ -1/4<y<1/2\), and \(W_-=-W_+\); these lie fully outside the radius-2.367 disk. The cosine and sine readings are orthogonal on each box. In the cosine coordinate the two independent fits have opposite numerators \(B=\int_{W_+}\phi\cos x\) and \(-B\) and the same denominator \(M=\int_{W_+}\cos^2 x\). The sine-coordinate fits coincide. Hence the common-coefficient penalty in (2) is \(2B^2/M>1/60000\). For the strict numerical estimate, \(M\le3/8\), \(1/\sqrt{5H}>1/5\), \(\cos(\alpha x)>2/5\), \(|\cos x|>9/10\) throughout the positive box, and \(\int_{-1/4}^{1/2}\sin(\beta y)dy=\int_{1/4}^{1/2}\sin(\beta y)dy>1/20\) using \(\beta>9/10\). Thus \(|B|>9/5000\). The penalty persists for sufficiently small nonempty soft disks by continuous dependence of the exterior wave. This is a strict difference between joint and separate readings, without any assertion of a second obstacle realizing them.

The same boxes give a finite check with **three levels strictly below one**. Dilate this rectangle by \(\sigma=1+10^{-14}\), so \(\lambda_3=\sigma^{-2}\) and \(\phi_\sigma(z)=\sigma^{-1}\phi(z/\sigma)\). The same pointwise trigonometric estimates give \(2B_\sigma^2/M>1/60000\), and \(\|\phi_\sigma\|_{L^2(W_\pm)}\ge |B_\sigma|/\sqrt M\). Separation gives \(\lambda_4>1.1\) and \(b<5\cdot10^{-7}\). Write \(f(t)=(1-t^2)_+^3\) and take \(\eta=f(8(x-\pi))f(8y)\) in the positive box. This compactly supported \(C^2\) bump is admissible by smoothing in \(H^2\). On the axial interval \(|x-\pi|\le1/16\) it is at least \(27/64\), and \(\partial_y\phi_\sigma>(1/5)(2/5)(9/10)\). Integration by parts on either side gives the positive interface integral plus \(d\int(\pm\phi_\sigma)^+\eta\) in \(-Q((\pm\phi_\sigma)^+,\eta)\). The elementary derivative bounds \(|f'|\le6\), \(|f''|\le30\) give \(\|\eta\|_2\le1/4\), \(Q(\eta,\eta)\le288\), \(\|(-\Delta-1)\eta\|_2\le3841/4\). Hence \(K_\eta>0.003\) and the choice \(s=10^{-5}\) gives \(\Gamma>3\cdot10^{-8}\). The right side of (1) is below \(0.0010005\), while its left side exceeds \(\sqrt{1/60000}>0.004\). The strict finite-dilation exclusion persists for native fields in an exterior neighborhood of the incident-only limit, including nonempty smooth natives. Weak-data uniqueness in this radius range already follows from the echo test. This calculation exhibits the two-patch margin above the third threshold. [Rational checks](243-opposite-phase.py) · [Weak-data test](203-echo-test.md)

## The axial capacity obstruction itself gives singleton data

In the [capacity construction](229-native-capacity.md) the limiting sound-soft segment has center \(c=(1.33,0)\), half-length 0.9, and prescribed-wave norm \(S>0.75\). Its scattered field satisfies \(|w|<0.999\) on \(|z-c|\ge3.8\). Indeed approximate it by the smooth ellipses of that construction with no distant point markers. They lie in the disk of radius \(0.92\) about \(c\). The uniform rational upper bound there is strictly below \(0.999\) (numerically about \(0.998777634488\)), and passes to the exterior limit. Every smooth native within the disk of radius \(3.75\) about \(c\), whose data lie sufficiently close in finitely many readings to the segment data, consequently has **no rival whatsoever**. In fact the exterior of the radius-3.8 disk lies in the unbounded nonzero chamber of the reference on the exterior of the radius-3.75 disk. The [finite-reading stability theorem](211-finite-readings.md) bounds its limiting trial space by the disk count \(N_{B_{3.8}}^{\le}(1)=1\), since \(3.8<j_{1,1}\). [Rational scattered bound](../quantitative-trace.md) · [Strong scattering of the segment](229-axial-scattering.md)

In particular, for every fixed \(2.23\le a\le2.367\) there are asymmetric smooth natives of minimum enclosing radius exactly \(a\) with \(S>0.75\), vanishing third-eigenvalue gain in the axial limit, and singleton full lists. Use the thin ellipse and the radius-\(\varepsilon\) left marker centered at \((-a+\varepsilon,0)\). For \(a>2.23\) add a right marker at \((a-\varepsilon,0)\) and choose \(\varepsilon\) small compared with \(a-2.23\); for \(a=2.23\) use the ellipse's own right endpoint. Add the radius-\(\varepsilon\) marker at \((0,1)\) to break axial symmetry. The two tips \(\pm a\) pin the enclosing radius. All components fit in the radius-3.75 reporting disk, because \(a+1.33\le3.697\). Their finitely many extra limiting points have zero planar Sobolev capacity. Monotone form convergence for fixed \(a\), as in the capacity proof, gives the segment's scattering and the perforated-polygon spectral limit. In particular \(\lambda_3(P'\setminus D_\varepsilon)\to\lambda_3(P')<1\) for the same \(P'=(501/500)P\). Every sufficiently thin member is therefore uniquely identified although the capacity-removal count on \(P'\) still admits at least three modes. At arbitrary data in this radius range the remaining task is a uniform, quantitative enclosure or joint-phase violation for every surviving geometry.

## Strong singleton data on reporting rectangles of arbitrary length

The same strong segment data give an explicit *uniform* transverse width even if the native diameter is arbitrarily large. Let \(K\) be any bounded axial reporting rectangle with half-width at most \(h=1/750\), containing the reference segment on its midline. There is a finite-reading neighborhood of the segment data on which **all** smooth natives in \(K\) are singletons against unrestricted rivals. The cutoff and tolerance may depend on the length. The same holds for any reference in the exterior closure for this rectangle whose total field is nonzero outside \(B_{3.8}(c)\), with \(c\) on the midline and the disk intersecting the rectangle. The argument allows bounded components of native nonzero pressure and inaccessible zero arcs inside that disk.

Write \(R=3.8\), \(r_0=R+1/1000\), \(b_0=r_0+1/50=3.821\). The complement of the union of the closed disk and the rectangle belongs to the unbounded nonzero component of the reference: the complement of these overlapping convex sets is path connected (the union is star shaped about a common point). Hence every limiting trial in the finite-reading theorem vanishes a.e. outside the union. To bound its mode count allow even the full infinite strip joined to the disk. For a unit trial \(u\in H^1(\mathbb R^2)\) supported there with \(\int |\nabla u|^2\le1\), the mass on \(|z-c|>r_0\) is at most \((2h/\pi)^2\). Indeed those support points satisfy \(|x-c_x|>R\) because \(r_0^2>R^2+h^2\), and on every such vertical slice the Dirichlet interval Poincaré inequality applies. Define \(\theta\) radially about \(c\), equal to zero up to \(r_0\), increasing linearly to \(\pi/2\) over length \(\ell=1/50\), and constant afterwards. For \(\chi=\cos\theta\), \(\xi=\sin\theta\), the identity \(|\nabla(\chi u)|^2+|\nabla(\xi u)|^2=|\nabla u|^2+|\nabla\theta|^2|u|^2\) bounds
\[
 \frac{\int|\nabla(\chi u)|^2}{\int|\chi u|^2}
 \le \frac{1+(h/\ell)^2}{1-(2h/\pi)^2}
 < \left(\frac{3.83}{3.821}\right)^2
 < \lambda_2(B_{b_0}).
\]
Multiplication by \(\chi\) is injective on any trial subspace with quotient at most one, by the same norm bound. A two-dimensional trial space would contradict the disk min–max principle. The finite-reading criterion for convex reporting sets therefore gives a singleton. For general reference centers on the midline it suffices that the closed disk and the reporting rectangle intersect, which holds for the given segment. [Rational checks](243-opposite-phase.py) · [Finite-reading theorem for convex reporting sets](211-finite-readings.md)

For every prescribed minimum enclosing radius \(a\ge2.23\), choose the thin ellipses and extreme markers of the preceding construction. For this extension place the asymmetric marker at \((0,h/2)\) instead of \((0,1)\), and take its radius less than \(h/2\). All native solids then lie in \([-a,a]\times[-h,h]\). Their limit scattering is still that of the segment and the two extreme points still force exact minimum disk radius \(a\). Every sufficiently thin member has \(S>0.75\) and singleton full list at this arbitrary size. The capacity comparison with the particular forty-cut polygon applies in the earlier radius range where all markers fit inside it. The strip result extends the thin-rectangle reference criterion for the incident-only pattern or a zero-free disk field to a reference with only a verified outer zero-free circle. The reference pattern neighborhood remains conditional; there is no uniqueness assertion for every native of a fixed positive strip width.

The proof scripts for the numerical inputs can be run locally.

~~~sh
python3 -IB scratchpad/unconditional-round/243-opposite-phase.py
python3 -IB scratchpad/quantitative_m2_cert.py
python3 -IB scratchpad/unconditional-round/229-axial-screen.py
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/229-axial-spectrum.py
~~~
