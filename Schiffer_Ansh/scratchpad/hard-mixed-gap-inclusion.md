# A mixed eigenvalue test for one-wave identification of small hard obstacles

Let \(D\subset B_a(c)\) be a bounded smooth sound-hard configuration with connected exterior in fixed dimension \(n\ge2\). It can be disconnected. Write
\[
 \Lambda(D,a)=\inf_{0\ne v\in H^1(B_{2a}(c)\setminus\bar D),\
                        v|_{\partial B_{2a}(c)}=0}
             \frac{\int |\nabla v|^2}{\int |v|^2}.
\]
This artificial-cavity eigenvalue has Dirichlet data on the outer sphere and Neumann data on the obstacle. The obstacle and its artificial cavity need not be thin, convex or star-shaped.

**Theorem.** There are constants \(c_n>0,C_n<\infty\) depending only on dimension such that, if \(ka<c_n\) and \(\Lambda(D,a)>C_n k^2\), the physical field for any one incident traveling plane wave is nonvanishing on its closed exterior and has a single-valued phase there. Every equal-data smooth rival is contained in \(\bar D\), even with several components of different soft or hard types. If the rival is itself hard and star-shaped about any interior point, the obstacles coincide after decreasing \(c_n\) by a dimension-only factor. In the plane a nonanalytic germ on each true component instead gives equality against every admissible rival.

Consequently, a sufficiently subwavelength hard scatterer with even one physical exterior zero must satisfy \(\Lambda(D,a)\le C_n k^2\). This quantitative alternative also applies to a sequence of degenerating obstacles and incidence directions. The [shrinking-access configurations](hard-closing-door-vortices.md) demonstrate why the spectral alternative matters.

Experiment 4 strengthens the necessary bound to \(\Lambda(D,a)\le k^2(1+C_n ka/\gamma(ka))\), where \(\gamma=1\) for \(n\ge3\) and \(\gamma(t)=1/(1+|\log t|)\) for \(n=2\).

## 1. Uniform coercivity at the physical frequency

Translate the ball center to zero, normalize the radius to one, and remove the constant incident phase. Write \(t=ka\), \(I=e^{itd\cdot x}\), \(\Omega=B_2\setminus\bar D\), \(\lambda=a^2\Lambda(D,a)\). For \(v\in H^1(\Omega)\) put \(P=\|\nabla v\|_2^2\), \(M=\|v\|_2^2\) and let \(m\) be its mean trace on \(\partial B_2\). A fixed-shell Poincaré inequality gives \(\|v-m\|_{L^2(B_2\setminus B_{5/4})}\le C_n\sqrt P\). This follows also by contradiction on the fixed smooth annulus, using convergence of the mean trace in the constant limit. Take a smooth radial cutoff \(\chi=1\) on \(B_{5/4}\), \(\chi=0\) beyond \(B_{7/4}\). The mixed variational definition applied to \(\chi(v-m)\) gives
\[
     M\le C_n\big[(1+\lambda^{-1})P+|m|^2\big].                 \tag{1}
\]
All constants are uniform in the actual boundary area and number of components.

Let \(T_t\) be the spherical outgoing exterior DtN map on \(\partial B_2\), and let \(\gamma(t)=1\) for \(n\ge3\), \(\gamma(t)=(1+|\log t|)^{-1}\) for \(n=2\). Write \(\nu=(n-2)/2\). The degree-\(\ell\) radial multipliers are logarithmic radial derivatives of \(r^{-\nu}H^{(1)}_{\ell+\nu}(tr)\). Each has nonpositive real part because the squared Hankel modulus decreases, by Nicholson's product integral for real order. On constants the negative real part at \(r=2\) is bounded below by \(c\gamma(t)\) for small \(t\). For \(n\ge3\) its limit is \((n-2)/2\). In \(n=2\), \(H_0(z)=1+(2i/\pi)\log z+O(1)\), \(zH'_0(z)=2i/\pi+o(1)\), so the negative real radial derivative is asymptotic to \(1/(2|\log t|)\). [Bessel product formula](https://dlmf.nist.gov/10.9.E30) · [Small-argument forms](https://dlmf.nist.gov/10.7) · [Derivative recurrence](https://dlmf.nist.gov/10.6)

Set \(Y^2=P+\gamma(t)|m|^2\). By (1) and the modal signs, whenever \(t<c_n\) and \(\lambda>C_n t^2\), the real part of the truncated Helmholtz form satisfies
\[
  \Re A_t(v,v)=P-t^2M-\Re\langle T_tv,v\rangle\ge c'_n Y^2.
\]
Here absorption uses \(t^2(1+\lambda^{-1})\) small and \(t^2=o(\gamma(t))\).

Choose a fixed radial \(\eta=0\) on \(B_{5/4}\), \(\eta=1\) beyond \(B_{7/4}\). Compare the physical field \(U\) with \(b=1+\eta(I-1)\). Then \(v=U-b\) satisfies homogeneous inner Neumann and homogeneous outer outgoing conditions, with volume forcing \(f=(\Delta+t^2)b=t^2(1-\eta)+2\nabla\eta\cdot\nabla I+(\Delta\eta)(I-1)\). The last two terms are \(O_n(t)\) on the fixed annulus and vanish elsewhere. Thus
\[
 |(f,v)|\le C_n\{t^2[(1+\lambda^{-1/2})\sqrt P+|m|]
                         +t[\sqrt P+|m|]\}
             \le C'_n tY/\sqrt{\gamma(t)}.
\]
Testing with \(v\) gives \(Y\le C_n t/\sqrt{\gamma(t)}\). In particular the scattered field \(w=U-I\) has \(L^2\) norm at most \(C_n t/\gamma(t)\) on the fixed annulus \(5/4<r<2\), using its fixed-collar Poincaré inequality and \(|b-I|=O(t)\).

**What worked.** Subtracting the outer mean before applying the mixed gap keeps the planar logarithmic loss off the term \(P/\lambda\). Placing the order-\(t\) forcing in a fixed free collar yields a spectral threshold of order \(k^2\), even for varying geometries. **Where it stops.** This estimate only gives a small perturbation of the plane wave away from the unknown walls.

## 2. Positivity in the interior, winding at infinity, and inclusion

On the sphere \(r=3/2\) the trace of \(w\) is \(O_{m,n}(t/\gamma(t))\) in each \(C^m\) norm by fixed interior Helmholtz estimates. For \(r\ge3/2\) continue each spherical harmonic using the outgoing radial multiplier divided by its value on that sphere. Its modulus is at most one by the preceding monotonicity. For any fixed smooth spherical harmonic basis the sum of the absolute coefficients weighted by the corresponding sup norms is bounded by a finite-order Sobolev norm of the trace. Indeed harmonic multiplicities and individual sup norms grow polynomially in \(\ell\) by the spherical addition formula, and integrating powers of the spherical Laplacian gives any prescribed inverse power for each coefficient. Thus \(\sup_{r\ge3/2}|w|\le C_n t/\gamma(t)<1/4\) for a dimension-only threshold.

The real part of the total field is then positive on \(r=3/2\), since \(3t/2\) is small. In \(B_{3/2}\setminus\bar D\) its negative part has zero outer trace. Extending the negative part by zero to \(B_2\setminus\bar D\) gives an admissible test for \(\lambda>t^2\). The Neumann equation tested with it gives \(\int|\nabla v_-|^2=t^2\int v_-^2\), forcing \(v_-=0\). The domain \(B_{3/2}\setminus\bar D\) is connected: paths to infinity in the obstacle exterior reach its free collar before leaving, and the collar is connected. Strong minimum principle and Hopf on the hard walls now give strict positivity on its closed exterior portion. Inside this sphere use its right-half-plane phase. Outside it use \(td\cdot x+\operatorname{Arg}(1+e^{-itd\cdot x}w)\). The two branches match on the sphere because both are close to zero there.

For the bounded complement of the unbounded common exterior \(G\) in \(E_D\), compare \(\operatorname{div}(\varphi J)=|U|^2|\nabla\varphi|^2\) on \(E_D\) and \(G\) with identical outer cutoffs, where \(J=\Im(\bar U\nabla U)\). The normal current vanishes on either physical wall type by the homogeneous boundary condition and equality in \(G\). For \(G\), use a cutoff vanishing within \(\epsilon\) of the union of the obstacles and equal to one beyond \(2\epsilon\). Its gradient has size \(O(\epsilon^{-1})\), points along a nearest-wall normal almost everywhere, and its support has volume \(O(\epsilon)\) by smoothness for the fixed pair. The physical current component along this normal is \(o(1)\) uniformly, using the physical field of the nearest obstacle, the common-side equality and its continuous boundary gradient. The phase on this compact region is bounded. The two identities give zero integral of the nonnegative density on \(E_D\setminus G\). A protruding rival would thereby force constant phase on an open set, in conflict with unique continuation and the traveling-wave asymptotic.

For a hard star-shaped rival inclusion first puts it in \(B_1\). If \(q\) is its star center, the divergence theorem for \((x-q)|g|^2\) on its portion of \(B_2\) gives \(n\int |g|^2\le6\|g\|_2\|\nabla g\|_2\) whenever \(g\) vanishes on \(\partial B_2\). The inner star-normal term is nonpositive and \(|x-q|\le3\). Thus its mixed gap is at least \(n^2/36\), and the inclusion theorem applies in reverse. The analogous uniform bound for obstacles with interval sections along some fixed direction follows by integrating the one-dimensional Poincaré estimate over each line slice of \(B_2\), giving \(\lambda\ge1/16\). Reverse inclusion holds for such hard rivals as well. In two dimensions a nonanalytic true-wall germ on each component supplies full uniqueness as in [the streamline audit](hard-stream-loop-audit.md).

**What worked.** Curvature, slopes, component separation and a positive inradius never enter the uniform constants. A remaining tiny vortex-containing chamber must have a low mixed eigenvalue relative to the physical frequency. **Where it stops.** The dimensional constants have not been optimized or numerically enclosed. For a wholly analytic true shape the one-sided conclusion still allows a smaller hard rival without the mixed gap.

## 3. A measured finite-frequency version

Fix any frequency and a sphere of radius \(R\) strictly containing a hard candidate. Take the outgoing coefficients of its measured single-wave far field in an orthonormal spherical harmonic basis. They determine the spherical trace coefficients \(b_{\ell j}(R)\) of \(w\) by the known outgoing radial factors and their far-field normalization. Let
\[
                 Q_R=\sum_{\ell,j}|b_{\ell j}(R)|\,\|Y_{\ell j}\|_\infty .
\]
The series is finite in value for the smooth trace. For every exterior radius the scattered field has modulus at most \(Q_R\). Suppose \(Q_R<1\), the total trace on \(\partial B_R\) lies in an open complex half-plane through zero, and the mixed eigenvalue for \(B_R\setminus\bar D\) exceeds \(k^2\). Then every rival is contained in the candidate. Rotate the trace into the open right half-plane, propagate positivity through the ball by the same negative-part test, and match the interior phase to the exterior phase given by \(Q_R<1\). On the connected sphere the two continuous lifts differ by a single integral multiple of \(2\pi\), which is removed by a constant shift. No small-frequency assumption is needed for this conditional test. If the center incident phase has been normalized and \(kR<\pi/2\), the easily checked inequality \(Q_R<\cos(kR)\) supplies both trace conditions.

**What worked.** The observation-dependent terms use the measured single far field on real directions and known outgoing multipliers. The mixed eigenvalue is the sole geometric input once the containing sphere is fixed. **Where it stops.** A finite truncation needs a certified tail bound for \(Q_R\). The far-to-near continuation can be ill-conditioned, and the sufficient trace condition can fail at large \(kR\).

The measured criterion also applies to a true configuration with soft or mixed components. The negative-part test has zero trace on each soft component; using the same all-Neumann inner variational gap still suffices. Strict positivity holds in the open exterior. Its chosen phase stays bounded near a soft wall because it takes values in a fixed half-plane there. The distance cutoffs in the flux comparison therefore work even though \(U\) vanishes on that wall: the normal current there tends to zero from the adjacent exterior. Applying cutoffs first and Fatou's lemma to the nonnegative density gives its integrability on compact sets up to the true wall; the same distributional identity on \(E_D\) and \(G\) then gives inclusion as above. The purely geometric estimate in Experiment 1 uses hard data on every component.

## 4. The asymptotic leading coefficient of the necessary bound is at most one

Work with the normalization of Experiment 1. There are dimension-only \(A<\infty\) and \(t_0>0\) such that the inclusion and phase conclusions already follow from
\[
      0<t<t_0,\qquad \lambda>t^2(1+A t/\gamma(t)).              \tag{2}
\]

First, every eigenvalue of the self-adjoint part of \(-T_t\) is at least the one on constants. In Nicholson's integral for \(|H_\alpha^{(1)}(tr)|^2\), logarithmic differentiation shows that \(-\partial_r\log |H_\alpha^{(1)}(tr)|\) is \(1/(2r)\) times the weighted average of \(p(s)=sK_1(s)/K_0(s)\), \(s=2tr\sinh v\), with positive weight \(K_0(s)\cosh(2\alpha v)\,dv\). The derivative \(p'(s)=s[(K_1/K_0)^2-1]\) is positive, as \(K_1(s)>K_0(s)>0\) by the positive hyperbolic-cosine integral. For \(\alpha\ge\nu\ge0\), the weight ratio \(\cosh(2\alpha v)/\cosh(2\nu v)\) is increasing; its covariance with \(p(s(v))\) is nonnegative (integrate the product of the two differences over two independent copies of the weight). The additional radial power \(r^{-\nu}\) is common to all spherical degrees. By Experiment 1 we may therefore choose \(\eta=c_n\gamma(t)>0\) such that
\[
    E(v):=P-\Re\langle T_tv,v\rangle
               \ \ge\ P+\eta\int_{\partial B_2}|v|^2 .
\]
[Nicholson's integral](https://dlmf.nist.gov/10.9.E30) · [Modified Bessel integral](https://dlmf.nist.gov/10.32.E9) · [Derivative identities](https://dlmf.nist.gov/10.29)

Let \(\mu>0\) be the principal eigenvalue on \(\Omega\) of the local Robin form on the right. Normalize its nonnegative eigenfunction \(\phi\) to \(L^2\)-norm one. All claims below involving its size are uniform in the inner boundary. If \(\mu\le2t^2\), integration of its equation against one gives \(\eta\int_{\partial B_2}\phi=\mu\int_\Omega\phi\le C_n\mu\). On the free collar \(5/4<r<2\) the spherical average \(p_0(r)\) solves \(p_0''+(n-1)p_0'/r+\mu p_0=0\), with \(p_0(2)=O_n(\mu/\eta)\) and \(p_0'(2)=-\eta p_0(2)\). Bounded ODE propagation over this fixed interval keeps the average \(O_n(\mu/\eta)\). Positivity now bounds the full \(L^1\) norm on that collar by \(C_n\mu/\eta\). On any fixed smaller compact subannulus the field is \(O_n(\mu/\eta)\) in sup norm by the local \(L^1\)-to-\(L^\infty\) estimate for positive solutions, or the Harnack inequality and the collar integral.

Take a fixed radial \(\chi\) which equals one on \(B_{4/3}\) and zero beyond \(B_{5/3}\). The squared mass where \(\chi\ne1\) is \(O_n(\mu+\mu/\eta)\): apply the ordinary fixed-annulus Poincaré trace inequality there, \(P\le\mu\), and \(\int_{\partial B_2}\phi^2\le\mu/\eta\). In particular \(\int\chi^2\phi^2\ge1/2\) for \(t\) small. Testing the Robin equation with \(\chi^2\phi\), its mixed Rayleigh quotient becomes
\[
     \lambda\le
     \frac{\|\nabla(\chi\phi)\|_2^2}{\|\chi\phi\|_2^2}
     =\mu+\frac{\int\phi^2|\nabla\chi|^2}{\|\chi\phi\|_2^2}
     \le \mu\,[1+C_n\mu/\eta^2].                               \tag{3}
\]
The small eigenfunction can differ substantially from zero inside a poorly accessible chamber; its exterior collar value is controlled by its positive total flux.

Write \(h=t/\gamma(t)\). For \(\mu\le2t^2\), (2) and (3) imply \(\mu/t^2>1+Ah/2\) for small \(t\), since the relative error in (3) is \(O_n(h^2)\). If \(\mu>2t^2\) the same lower bound holds upon decreasing \(t_0\). Consequently \(\Re A_t(v,v)=E(v)-t^2M\ge \beta E(v)\), with \(\beta\ge c_n Ah\) for small \(t\). In the forcing estimate one may use \(\sqrt M\le E(v)^{1/2}/\sqrt\mu\le E(v)^{1/2}/t\) for the \(O(t^2)\) term, and the fixed-collar Poincaré trace bound \(C_n[E(v)/\gamma(t)]^{1/2}\) for the \(O(t)\) term. Testing the equation of Experiment 1 now gives \(E(v)^{1/2}\le C_n t/(\beta\sqrt{\gamma(t)})\). Hence the scattered field on the fixed free collar has \(L^2\) norm at most \(C_n[t+t/(\beta\gamma(t))]\le C'_n[t+1/A]\). Choose \(A\) large enough to ensure the far and outer-sphere bounds in Experiment 2 after applying its fixed interior and spherical estimates, then choose \(t_0\) small enough for these inequalities. The inner negative-part test applies because \(\lambda>t^2\). Experiment 2 therefore gives (2).

**What worked.** The positive Robin ground state places the Dirichlet and Robin eigenvalues within a relative \(O_n((t/\gamma(t))^2)\) when the latter is of order \(t^2\). This brings the sufficient dimensionless ratio \(\lambda/t^2\) down to \(1+O_n(t/\gamma(t))\). **Where it stops.** This necessary upper bound for an actual field zero does not construct a sequence of zeros attaining a limiting ratio of one. The constant in the shrinking remainder is existential.
