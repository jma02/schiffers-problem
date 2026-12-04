# One controlled third of the rim identifies a near-disk host on the measured area band

Fix an incident direction \(d\) in the plane and rotate coordinates so \(d=(1,0)\). Let \(D\) be a filled \(C^2\) Jordan solid, and let \(f\) be its normalized exterior conformal map, with \(f(\infty)=\infty\) and positive real derivative at infinity. Fix \(M<\infty\). Assume \(f\) has a holomorphic extension bounded by \(M\) solely on
\[
  S=\{w:\ .44<|w|<2.3,\quad 2\pi/3<\arg w<4\pi/3\}.
\]
There is \(\delta(M)>0\) such that if the filled Hausdorff distance from \(D\) to the closed unit disk is below \(\delta(M)\), **the one incident plane in direction \(d\) identifies \(D\) among all admissible planar sound-soft rivals, at every \(7.0155\le k\le7.05\)**. Each frequency is a separate one-plane experiment. The controlled one-third arc faces the incoming plane. No complex extension, curvature bound, or length bound is required on the other two-thirds. The neighborhood size is qualitative. A rotated incidence whose own witnessing angular rectangle union stays compactly inside a given controlled arc works as well. In particular one controlled semicircle works simultaneously for incident directions within 30 degrees of its marked axis, each in its own one-wave experiment.

Only the candidate's actual native waves are analytically extended. General nonlocal reflection formulas are known for planar analytic elliptic equations with homogeneous Dirichlet data. Here a real one-dimensional hyperbolic boundary problem for **imaginary angular translations** gives continuous dependence to the specified finite depth using one sector alone. The measured-area certificate uses the polar angles \(484\pi/720\le\theta\le 2\pi-484\pi/720\), or 121 through 239 degrees, compactly inside the stated open sector. [Savina, *On non-local reflection for elliptic equations of the second order in* \(\mathbb R^2\)](https://arxiv.org/abs/1009.1262) · [Certified sign boxes and area](reachable-disk-phase-area.md)

## 1. Angular translation by a hyperbolic initial-boundary problem

Argue by contradiction with \(D_j\) tending to the unit disk, \(k_j\to k\) in the band and rivals returning the same column. The normalized exterior maps \(f_j\) tend to the identity on compact exterior subsets by kernel convergence. Inside \(S\) their uniform bound and the identity theorem give the same convergence, including all derivatives on smaller compact sets. Limit first to a slightly enlarged angular interval containing the full witnessing range.

Use the **external** log-radius \(t=\log r\ge0\). In the actual exterior put \(V_j(t,\theta)=U_{D_j}(f_j(e^{t+i\theta}))\). It solves
\[
 V_{tt}+V_{\theta\theta}+Q(t,\theta)V=0,\qquad V(0,\theta)=0,\qquad
 Q(t,\theta)=k_j^2e^{2t} f_j'(e^{t+i\theta})(f_j^\#)'(e^{t-i\theta}),
 \quad f^\#(w)=\overline{f(\bar w)} .
\]
On real exterior sectors \(0\le t\le.81\) both the fields and their first derivatives converge to the disk data. Indeed the filled-Hausdorff convergence gives bounded physical \(H^1\) fields on a fixed truncating disk and smooth exterior convergence away from the reference wall. On the controlled angular sector the conformal coordinates give a common real chart up to \(t=0\), uniformly smooth coefficients converging with derivatives and homogeneous flat Dirichlet data. The coordinate \(H^1\) norms are uniformly bounded there since \(f_j'\to1\). Local boundary elliptic estimates give convergence in every fixed \(C^m\) norm on smaller closed charts, identified with the physical disk limit on \(t>0\). The maps are the physical exterior maps on the entire positive real side. [Filled-Hausdorff field convergence and sign-order transfer](hausdorff-one-wave-near-disk.md)

We need \(h(\theta)=-V_t(0,\theta)\), the derivative in the subsequent inward log coordinate, at complex angles \(|\Im\theta|\le.8\). For fixed real \(\theta\) solve in the triangle \(t\ge0,\ t+|y|\le.81\)
\[
 W_{yy}-W_{tt}=Q(t,\theta+iy)W,\qquad W(0,y)=0,\qquad
 W(t,0)=V(t,\theta),\quad W_y(t,0)=iV_\theta(t,\theta).              \tag{1}
\]
Here \(W=W(t,y;\theta)\) and the wall condition is at \(t=0\). The two holomorphic-map arguments have moduli \(e^{t-y},e^{t+y}\in[e^{-.81},e^{.81}]\subset(.44,2.3)\). For the \(f^\#\) factor the conjugated argument has the same real polar angle \(\theta\) as the first factor. No point away from the designated angular sector enters (1).

For a direct construction extend the two real-\(t\) initial functions oddly across \(t=0\) and \(Q\) evenly in \(t\). On \(y\ge0\), with \(g(t)=V(t,\theta)\) and \(b(t)=iV_\theta(t,\theta)\) denoting their odd extensions,
\[
 \begin{split}
 W(t,y)={}&[g(t+y)+g(t-y)]/2+\tfrac12\int_{t-y}^{t+y} b(s)\,ds\\
 &+\tfrac12\int_0^y\int_{t-y+\tau}^{t+y-\tau}
             Q(|s|,\theta+i\tau)\,W(s,\tau)\,ds\,d\tau .
 \end{split}
\]
Use the reversed time coordinate for \(y<0\). Successive substitution with a uniform coefficient bound converges by the factorial Volterra majorant. It depends continuously on the initial functions and \(Q\) on these compact triangles. The solution is odd in \(t\) and has a derivative there up to the wall. For example when \(y>0\),
\[
 W_t(0,y)=g'(y)+b(y)+\int_0^y
               Q(y-\tau,\theta+i\tau)W(y-\tau,\tau)\,d\tau ,
\]
which also proves convergence of the translated normal derivative. Only the real outward ray at that \(\theta\), with its tangential derivative, is used in the initial functions.

To verify that (1) actually gives the angular holomorphic extension, differentiate with respect to the real parameter \(\theta\) on a slightly enlarged angular interval. Set \(E=W_y-iW_\theta\). Since \(Q_y=iQ_\theta\), this difference satisfies the same homogeneous wave equation with potential. Its initial displacement is zero, and its initial velocity is \(V_{tt}+Q V+V_{\theta\theta}=0\) by the physical equation. Its wall value is zero. Uniqueness in the finite-speed triangle gives \(E=0\), the Cauchy–Riemann equation. One can differentiate on \(t>0\) and use the zero Dirichlet boundary for this argument, or use the odd extension weakly; the initial displacement has matching first derivatives across the reflecting line. It follows by taking the wall derivative (equivalently the uniform limit of holomorphic difference quotients) that \(-W_t(0,y;\theta)=h(\theta+iy)\). The preceding uniform estimates prove its convergence to the disk conormal on \(|y|\le.8\).

Finally use **inward** log-radius \(x=-\log r\ge0\). The imaginary-angle d'Alembert–Volterra equation in [the full-rim calculation, §2](reachable-disk-phase-area.md) now continues the native fields and their inward derivatives down to \(r=.45\) in the witnessing sector. In that formula the real angular coordinate stays fixed, and all imaginary displacements obey \(|\Im\theta|\le.8-x\). The continued maps and the area Jacobians converge uniformly there on the compact real test regions.

## 2. The reached area lies inside the actual host even in the presence of folds

The physical conormal on the uncontrolled part of the boundary need not converge pointwise. The weak sign-order transfer for filled Jordan hosts supplies the same fourteen strictly alternating real signs on the actual wall near each disk wave. Alternatively extract the limit wave and use its fixed strictly signed open disk arcs. This uses the same phase \(7\pi/16\) as the analytic area computation.

By exterior chamber stability and connectedness of the disk's exterior nonzero set at these waves, every returning rival is contained in \(D_j\) for sufficiently large \(j\). Planar same-side contact excludes a proper contained competitor touching the wall, so consider \(K_j\Subset D_j^\circ\). Continue along the certified radial entrance and then the connected sign boxes. These paths on the inward chart begin inside \(D_j\) near the birth wall. A first contact with \(K_j\) would force the measured nonzero branch to vanish by continuity of its physical field. A first **exit from \(D_j\)** would also force it to vanish: throughout the actual exterior of \(D_j\) the rival field agrees with the physical true field by Rellich, and therefore its trace on all of \(\partial D_j\) is zero. This argument allows the uncontrolled boundary to fold into the geometric test neighborhood. Under a match the entire connected strict-sign union must nevertheless be in \(D_j^\circ\setminus K_j\), in one real nodal domain. The local conformal map embeds this union since it converges in \(C^1\) to the identity on a larger compact sector.

The certified excess over \(\pi\) of the reached area plus seven other Faber–Krahn nodal costs is at least \(0.00489458\). It persists after multiplication by the local area Jacobians \(1+o(1)\). The host area is at most \(\pi+o(1)\) by its outer Hausdorff inclusion. This proves the contradiction. [Native area verifier and exterior/contact references](reachable-disk-phase-area.md)

## 3. Analytic hosts with no common global annulus and unbounded curvature

Take \(j\ge2\), \(p_j=1-1/j,\ \eta_j=e^{-j}/(4j^2)\) and
\[
           f_j(w)=w+\eta_j\exp(1/(w-p_j)).
\]
For \(|w|\ge1\), \(\Re(1/(w-p_j))\le j\). For two exterior points the exponential difference is bounded by \(e^j\) times the difference of the reciprocals, whose absolute value is at most \(j^2|w_1-w_2|\). Thus the perturbation has Lipschitz constant at most \(1/4\) on the closed exterior, proving injectivity there. It maps onto the unbounded component outside its regular analytic Jordan wall by conformality, injectivity and the normalization at infinity. The wall position differs from the circle by at most \(1/(4j^2)\), so the filled bodies approach the disk. On the upstream half-plane \(\Re w<0\) the exponential has modulus at most one and gives the required uniform sector bound, for example \(M=3\). On the downstream ray \(p_j\uparrow1\) are essential singularities, so these normalized maps have no common global annulus of positive inward depth. At \(w=1\), \(f'_j(1)=3/4,\ f''_j(1)=(j^2+2j)/4\), and the signed curvature of \(f_j(e^{i\theta})\) at \(\theta=0\) equals \((f'_j(1)+f''_j(1))/f'_j(1)^2\), which diverges.

These walls cannot even contain an open real algebraic arc. Otherwise a nonzero complex polynomial \(P(z,\bar z)\) would give \(P(f_j(w),f_j(1/w))=0\) on a unit-circle arc, hence identically on \(\mathbb C\setminus\{0,p_j,1/p_j\}\). The second argument is holomorphic and nonconstant near \(w=p_j\) because \(1/p_j>1\). Express \(P\) as a polynomial in the first argument; its leading nonzero coefficient evaluated at \(f_j(1/w)\) vanishes at most to finite order at \(p_j\). The ordinary polynomial root bound therefore bounds \(f_j(w)\) by a fixed multiple of a finite reciprocal power of \(|w-p_j|\) near that point. Along \(w\downarrow p_j\) this contradicts exponential growth. A polynomial independent of its first argument would already force the nonconstant second argument to be constant.

**What worked.** Finite speed after imaginary angular translation makes a one-sector continuation estimate depend only on physical exterior data above that sector. It preserves the positive physical area margin while the remainder of the wall can lose every global complex collar.

**Where the result stops.** The theorem controls a designated incidence relative to the analytic sector of the candidate wall. It gives neither all incidences for these one-sector hosts nor a numerical Hausdorff neighborhood size. The frequency and area margins are the certified ones in the linked computation.
