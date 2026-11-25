# Finite Gaussian steering at a fixed focus for one prescribed plane wave

Fix \(k>0\), one incident plane \(d\), and one focus \(p\in\mathbb R^n\), \(n\ge2\). Let \(F=F_D-F_K\) denote two complex far columns in the same normalization. Write \(d\sigma\) for probability surface measure on the observation sphere. For \(\beta>0,\ s\in S^{n-1}\) a unit-total-variation focused receiver gives
\[
 B_\beta(s,p)=\int \frac{e^{\beta s\cdot\omega}}{Z_n(\beta)}
                 e^{ik\omega\cdot p} F(\omega)\,d\sigma(\omega),
 \qquad Z_n(\beta)=\int e^{\beta s\cdot\omega}d\sigma(\omega).
\]
The angular envelope is positive; the focus phase is explicit. These numbers are computed from the prescribed wave, with no additional incidence. The statements in Experiments 1–3 apply to any two columns regardless of nesting or wall labels.

## Experiment 1. Any one focus and any nonzero concentration are sufficient

Put \(f(\omega)=e^{ik\omega\cdot p}F(\omega)\), \(\delta=\|F\|_{L^2(d\sigma)}=\|f\|_2\). The steering operator is zonal convolution \(K_\beta f(s)=B_\beta(s,p)\). On spherical harmonics of degree \(\ell\) its scalar multiplier is
\[
 m_\ell=\frac{I_{\nu+\ell}(\beta)}{I_\nu(\beta)},\qquad \nu=(n-2)/2 .
\]
This follows by the plane exponential Funk–Hecke expansion, or for \(n>2\) by integrating \(e^{\beta t}\) against the Gegenbauer Rodrigues formula \(\ell\) times and using the positive integral representation of \(I_{\nu+\ell}\). In the circle case it is the elementary Fourier expansion of \(e^{\beta\cos\theta}\). All multipliers are strictly positive. Hence *for every fixed focus and every fixed \(\beta>0\)*, \(\delta>0\) implies nonzero response on an open dense set of axes, intersecting every nonempty open steering patch; the response is real analytic in the axis. Centers tending to infinity or concentrations tending to infinity are unnecessary for existence of detection. This is an equivalence of measurement descriptions and permits \(F\equiv0\).

For a quantitative lower bound, let \(r_a=I_{a+1}(\beta)/I_a(\beta)\). For \(a\ge0\), \(0<r_a<1\): the real integral representation and one integration by parts identify it as the expectation of \(t\in[-1,1]\) under the positive weight proportional to \(e^{\beta t}(1-t^2)^{a-1/2}\). The recurrence gives
\[
 \frac{1}{r_a}=\frac{2(a+1)}{\beta}+r_{a+1}
       <1+\frac{2(a+1)}{\beta},\qquad
 m_\ell\ge \exp[-\ell(\ell+n-1)/\beta].
\]
In particular these positive multipliers decrease with degree. The inverse on an unrestricted \(L^2\) ball is unbounded because \(m_\ell\to0\). No orientation-scan theorem by itself gives a shape-uniform noise tolerance.

## Experiment 2. A finite number of axes with an explicit prior and a fixed signal floor

First suppose the two soft columns, including their far-field normalization constant, have a joint compact-source representation \(F(\omega)=\int e^{-ik\omega\cdot x}d\mu(x)\) with support in \(\bar B_R(p)\), \(\|\mu\|_{\rm TV}\le M\). One can add the two separate conormal masses or use any available prior bound. A lower bound \(\delta_0>0\) on the desired distinguishable column norm is the signal floor. Choose an integer \(L\ge1\) with
\[
           M\frac{(kR)^{L+1}}{(L+1)!}\le \delta_0/6 .
\]
The Taylor polynomial in the *real* scalar \(k\omega\cdot(x-p)\) gives a spherical polynomial \(f_L\) of degree at most \(L\) with uniform error at most \(\delta_0/6\), using the integral Taylor remainder of a unit-modulus exponential. For hard walls a density term of the form \((\omega\cdot v(x))e^{-ik\omega\cdot x}\) increases the band by one; include the corresponding weighted density norms in \(M\) and truncate its exponential at degree \(L-1\). These are source-norm priors, not automatic bounds for arbitrary bounded obstacles at resonant trapping geometries.

Take any positive cubature on the sphere exact to degree \(2L\), and steer at its nodes with the fixed focus. There is one with at most \(\dim\mathcal P_{2L}(S^{n-1})=\binom{n+2L}{n}-\binom{n+2L-2}{n}=O_n((L+1)^{n-1})\) nodes, by the finite-dimensional convex-hull theorem for its probability moment vector (the constant coordinate is fixed). Standard product polar cubatures also give direct implementations; on the circle use \(2L+1\) equispaced axes. The output \(K_\beta f_L\) is a degree-\(L\) spherical polynomial, and \(|K_\beta f_L|^2\) has degree at most \(2L\), so its maximum sampled modulus dominates its full \(L^2\) norm. The kernel is nonnegative of integral one and therefore preserves the uniform error.

Choosing
\[
             \beta\ge L(L+n-1)/\log 2
\]
gives \(m_L\ge1/2\) and, for every \(\delta\ge\delta_0\),
\[
      \max_{\rm nodes}|B_\beta(s,p)|
        \ \ge\ \tfrac12(\delta-\delta_0/6)-\delta_0/6
        \ \ge\ \delta/4 .
\]
All axes and beam parameters depend only on the stated priors. A crude fully explicit selection follows from \(N!\ge(N/e)^N\): take \(L+1\ge\max(2 e kR,\log_2(6 M/\delta_0),2)\).

**Outcome.** A single focus and \(O_n(L^{n-1})\) fixed steering axes detect every column difference above the prescribed floor with a quarter-norm lower bound. No search for a wall-dependent ray or an intensity contrast is required. The physical width and center of an optimized highly localized beam need not coincide with the focus used in this norm estimate.

## Experiment 3. Leave concentration fixed in advance

For any \(\beta>0\), choose \(L\) such that \(\|\Pi_{\le L}f\|_2\ge\delta/2\). This can be estimated from the preceding source prior or read from the known trial column difference. Then \(\|B_\beta\|_2\ge m_L\delta/2\). Choose \(J\) large enough that
\[
 T_J=\frac{e^\beta}{Z_n(\beta)}
             \frac{\beta^{J+1}}{(J+1)!}\le m_L/8 .
\]
Truncating the kernel \(e^{\beta s\cdot\omega}\) in \(s\cdot\omega\) gives a polynomial \(P_J(s)\) of degree \(J\) with \(\|P_J-B_\beta\|_\infty\le T_J\|f\|_1\le T_J\delta\). A positive \(2J\)-cubature now yields
\[
             \max_{\rm nodes}|B_\beta(s,p)|
                          \ge (m_L/2-2T_J)\delta\ge m_L\delta/4 .
\]
In particular the Gaussian width need never change, although weak angular multipliers at that width can make the guaranteed signal small. For arbitrary nonzero data with no common norm/tail priors, the union of any increasing dense sequence of steering grids detects each nonzero column at some finite stage.

## Experiment 4. Detection versus physical dominance of a wall

An exact receiver has \(v(p)=1,\ \|\nabla v\|_\infty\le k\). If the focus is on the outer wall and the inner wall comes within \(h\) of that point with \(kh<\pi/2\), then \(\sup_{\partial K}|v|\ge\cos(kh)\): the real part of every plane component at the nearby point is at least \(\cos(kh)\) and the untranslated envelope is a positive probability measure. More generally if both walls are within Hausdorff distance \(h\), their sup norms against any such beam differ by at most \(kh\), uniformly over its focus, concentration and axis. Also \(|B_D-B_K|\le\|F_D-F_K\|_\infty\) for every allowed beam. For nested smooth normal offsets with gap tending to zero the right side tends to zero uniformly; no receiver in this normalized family has a fixed absolute separation there. In particular a robust claim asking simultaneously for \(|B_D|\ge c\|F_D\|_\infty\) and \(|B_K|\le(1-\eta)|B_D|\) fails on an open set of sufficiently close nested pairs at any fixed \(c,\eta>0\) and nonzero reference column. A large ratio with both readings arbitrarily small has a different noise interpretation.

**Outcome.** At every positive angular width a nonzero column difference is detectable by Gaussian steering at one fixed focus. Generic steering for this detection does not imply a beam with geometrically dominant absolute wall illumination, or prior-independent normalized separation of arbitrarily close physical walls.

## Experiment 5. An explicit finite stencil inside any prescribed steering cap

Fix \(\beta>0\) and the focus \(p\). Suppose \(\|\Pi_{\le L}f\|_2\ge\delta/2\), as can be secured by the source-norm and signal-floor priors above. Allow all axes only inside a prescribed cap of angular radius \(\alpha\), \(0<\alpha\le\pi/2\). Put \(D_\alpha=\pi e/\alpha\), and choose \(J\ge1\) large enough that
\[
        (e^\beta/Z_n(\beta))\frac{\beta^{J+1}}{(J+1)!}
                              \le m_L/(8D_\alpha^{2J}).
\]
The factorial assures existence for every positive cap radius. Start with a full-sphere \(2J\) cubature. For each of its nodes choose one great circle through the node and the steering-pole direction. Replace this node by \(2J+1\) equally spaced points on its great-circle interval \([-\alpha,\alpha]\) about the pole. This gives at most \(O_n((J+1)^n)\) axes, all inside the allowed cap. In dimension two all great circles coincide, so the same \(2J+1\) axes suffice. For a strictly open steering cap one can use any smaller closed cap in it.

For any spherical polynomial \(P\) of degree at most \(J\), along the chosen great circle \(e^{iJt}P(t)\) is an ordinary polynomial of degree at most \(2J\) in \(z=e^{it}\). At the equispaced nodes \(z_j=e^{i(-\alpha+j\alpha/J)}\), the separation satisfies \(|z_j-z_m|\ge(2\alpha/(\pi J))|j-m|\). At every unit \(z\), Lagrange interpolation and \(|z-z_m|\le2\) therefore bound the sum of the moduli of its cardinal weights by
\[
       \left(\frac{\pi J}{\alpha}\right)^{2J}
          \sum_{j=0}^{2J}\frac1{j!(2J-j)!}
             \le D_\alpha^{2J}.
\]
Since the original cubature captures \(\|P\|_2\) by its maximum sampled modulus, the cap nodes capture at least \(D_\alpha^{-2J}\|P\|_2\). Apply this to the degree-\(J\) receiver-kernel approximation of Experiment 3. Its uniform error is at most \(m_L\delta/(8D_\alpha^{2J})\), while \(\|B_\beta\|_2\ge m_L\delta/2\). Thus at least one cap node has
\[
              |B_\beta(s,p)|\ge \frac{m_L}{4D_\alpha^{2J}}\delta .
\]
**Outcome.** The concentration, focus, and an arbitrarily narrow nonempty steering cap may all be prescribed simultaneously. Finitely many axes inside it still detect any trial difference meeting the spectral-mass prior. The explicit deterioration in a narrow aperture is substantial; the argument does not promise a noise-independent reconstruction.
