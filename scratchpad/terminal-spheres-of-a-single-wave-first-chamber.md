# A terminal sphere of a measured phase must meet material

Fix a unit traveling plane \(P=e^{ikd\cdot x}\) with \(k>0\) in dimension \(n\ge2\). A compact sound-soft solid \(D\) has connected exterior \(E_D\) and total field \(U_D=P+w_D\), with \(w_D\) outgoing. For \(x\in E_D\) and \(a\in\mathbb C\setminus\{0\}\), let \(\rho_a(x)\) be the supremum of radii of real balls centered at \(x\) on which a single real Helmholtz solution extends the germ of \(h_a=\Re(aU_D)\) at \(x\). Unique continuation on overlapping concentric balls gives a solution on the full open ball of this radius.

Whenever \(r=\rho_a(x)<\infty\),
\[
                          D\cap\partial B_r(x)\ne\varnothing .             \tag{1}
\]
More precisely, let \(C\) be a component of \(\partial B_r(x)\setminus D\) reached from \(x\) by a path in \(E_D\) that stays in \(B_r(x)\) until its endpoint in \(C\). The centered solution extends through every point of \(C\) as the native phase. At least one such component exists. In particular, if the free part of the sphere is connected, every point of the sphere where the centered solution fails to extend belongs to \(D\).

To prove this, join \(x\) to infinity in \(E_D\) and stop at the first exit from \(B_r(x)\). At its exit point the path has a fluid neighborhood, and agreement along the path propagates to the inner side of this neighborhood. A compact path along the free sphere from the exit point to another point of its component has a finite chain of fluid balls. They can be chosen with consecutive overlaps meeting the inner ball. Interior unique continuation propagates agreement along this chain, proving the component assertion. If the whole sphere were free, this would extend the centered solution through the whole sphere, hence to a larger centered ball by compactness. For this last gluing step, overlapping local extension balls centered on the sphere have connected overlap meeting the interior of the sphere, as is seen on the chord between their centers. This proves (1), including when \(D\) has several components. The argument only uses connectedness of the physical domain and the homogeneous equation there.

## Rejection of a first chamber

Use the measured unbounded nonzero chamber \(A_\infty\) and let \(V\) be a retained bounded continuation on \(A\) just beyond a regular first crossing. The two-chamber proposal in the first-crossing criterion has residual solid
\[
                  K_A=\mathbb R^n\setminus
                        \operatorname{int}\overline{A_\infty\cup A}.
\]
Compute \(\rho_a(x)\) from \(\Re(aV)\) at any \(x\in A\). If it is finite and \(\partial B_{\rho_a(x)}(x)\) misses \(K_A\), that first chamber fails the matching condition. Under a match the physical solution on \(E_{K_A}\) has precisely the seed germ being used, so (1) would apply. The test also works if a larger proposed solid enclosure for \(K_A\) misses the sphere. If every retained first chamber fails one such test, the datum has a unique variational realization. At a point of \(A_\infty\), (1) instead gives a sphere that must hit *every* realizing solid. [First-crossing criterion](../finite-list/finite_list.tex)

A particular nonextendible point \(p\) also rejects the proposal if \(p\) is in a free sphere component reached through \(B_{\rho_a(x)}(x)\) from the seed in the proposed exterior. For a disconnected residual solid the sphere test checks for a hit among its actual radial distance sets. Each connected residual component supplies a closed interval of distances from \(x\). A gap between two of these intervals is enough to reject a finite terminal radius in that gap.

## Spherical coefficients and the two possible radii

Write \(\nu=(n-2)/2\), and take an orthonormal real basis \(Y_{\ell m}\) of the spherical harmonics in each degree. In a small ball about \(x\) the regular expansion is
\[
 h_a(x+s\omega)=\sum_{\ell,m} b_{\ell m}(a)
             s^{-\nu}J_{\ell+\nu}(ks)Y_{\ell m}(\omega).
\]
Fourier projection on a sufficiently small sphere gives the coefficients, choosing its radius to avoid the Bessel zeros. The radius in (1) is
\[
 \frac1{\rho_a(x)}=\frac k2\limsup_{\ell\to\infty}
    \left(\frac{\|b_{\ell\cdot}(a)\|_2}{\Gamma(\ell+\nu+1)}\right)^{1/\ell}.
                                                                    \tag{2}
\]
The value zero on the right gives infinite radius. Indeed the Bessel series yields the leading factor \(s^\ell(k/2)^{\ell+\nu}/\Gamma(\ell+\nu+1)\) with relative error \(O(1/\ell)\) uniformly on compact positive \(s\)-intervals. Below the radius in (2) the series converges in local \(L^2\) to a distributional solution and hence to a smooth Helmholtz field. Extension beyond it would give square-summable angular coefficients on a strictly larger sphere, contradicting the limsup. [Bessel power series](https://dlmf.nist.gov/10.2.E2) · [Shifted-center radius calculation](../Schiffer_Ansh/scratchpad/one-column-support-critical-heights.md)

At fixed \(x\) there are at most two values of \(\rho_a(x)\). Indeed for each \(s>0\) the coefficients \(a\) whose real phase extends to \(B_s(x)\) form a real vector subspace of \(\mathbb C\). Three distinct radii would give two distinct nonzero proper members of this decreasing family, which is impossible in dimension two. When \(r<s\) both occur, the longer radius is attained on a unique real line of coefficients. For centers \(y\) sufficiently close to \(x\) on the same determination, a phase of finite radius obeys
\[
                  |\rho_a(y)-\rho_a(x)|\le |y-x|.
\]
This follows by inside-ball containment in each direction and agreement of the germs on the overlap. One can restrict the centers to a common ball of regularity for the two basis germs, hence for every combination. An entire phase has infinite radius throughout. In particular the exceptional real line is locally constant on the open set where the two radii differ. At a gap \(s-r>0\), every other line has radius at most \(r+|y-x|\), whereas the exceptional line has radius at least \(s-|y-x|\) if \(s\) is finite. This proves local constancy also when the longer radius is infinite.

There is an angular localization at any differentiability point of a finite radius on the chosen determination. Let \(p\) be a nonextendible point on the terminal sphere. At least one exists by the compact gluing argument above. For nearby \(y\) the bound \(\rho_a(y)\le |y-p|\) holds, since a larger regular ball at \(y\) would extend the centered solution through \(p\) by agreement on the connected ball overlap. The bound is an equality at \(x\). Differentiability therefore forces the same point for every such \(p\),
\[
                        p=x-\rho_a(x)\nabla\rho_a(x).
\]
If the free part of the sphere is connected, this point belongs to the residual solid of any matched proposal. More generally the component test above excludes its location on any accessible free part of the sphere. [Terminal points and finite-offset recovery](../Schiffer_Ansh/scratchpad/one-column-support-critical-heights.md)

## Which measured phases give finite spheres

Use the far-field normalization \(w_D(s\theta)=s^{-(n-1)/2}e^{iks}F(\theta)+O(s^{-(n+1)/2})\). On any real analytic continuation of the measured germ, including an unverified first crossing, \(\rho_a(x)=\infty\) holds exactly when
\[
             a F(\theta)=e^{-i\pi(n-1)/2}\,\overline{a F(-\theta)}
             \quad\text{for every }\theta .                              \tag{3}
\]
An extension to all real space agrees along the continuation path back to infinity. Conversely an entire extension of the exterior phase follows that path to the chosen seed.

To verify (3), put \(\beta=(n-1)/2\). Subtract from \(\Re(a w_D)\) the entire Herglotz field with density
\[
          g(\theta)=\tfrac12(k/(2\pi))^\beta
                     e^{-i\pi\beta/2}\overline{a F(-\theta)}.
\]
Stationary phase gives its incoming coefficient \(\overline{a F(\theta)}/2\) at position direction \(\theta\), equal to that of \(\Re(a w_D)\). The remainder is outgoing with far field \(\big[aF(\theta)-e^{-i\pi\beta}\overline{a F(-\theta)}\big]/2\). If the phase extends throughout real space, the remainder is entire and outgoing, hence zero. If (3) holds, Rellich's lemma makes the remainder zero in the far exterior, providing the entire phase after the real incident wave is added back. The column of a nonempty soft solid is nonzero because its prescribed incident plane never vanishes. Consequently rank two of \(\{F(\theta),\overline{F(-\theta)}\}\) over \(\mathbb C\) gives finite radii for every nonzero real quadrature. Rank one gives one line of entire phases and finite radii for all the other lines. This criterion uses the original angular measurement. The material hit additionally requires the proposed germ to be native for the solid being tested. [Entire quadrature criterion](unique-deficient-direction.md)
