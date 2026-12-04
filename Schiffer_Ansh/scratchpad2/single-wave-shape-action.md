# Integrating the pressure of one prescribed plane wave along enlarging obstacles

Fix \(n\ge2,\ k>0,\ d\in S^{n-1}\). Let \(K_s,\ 0\le s\le1\), be a smooth nested path of bounded sound-soft obstacles with connected exteriors, increasing toward the fluid, with nonnegative normal speed \(h_s\) positive on an open wall patch at each parameter. Write \(S=I+A\) in the usual unitary angular normalization, \(f_s=A_{K_s}(\cdot,d)\), \(\langle f,g\rangle=\int\bar f g\). Throughout the deformation the incident plane and wavenumber stay fixed. Intermediate columns can be calculated from the proposed shapes.

## A strict directional obstruction

Define
\[
 e_s=\left|\Im\{f'_s(d)+\langle f_s,f'_s\rangle\}\right|,\qquad
 \mathcal R_d=\int_0^1\frac{\|f'_s\|_2^2}{e_s}\,ds .
\]
Both quantities use only the stated incident direction. The integral is invariant under a smooth increasing reparametrization. If the two endpoint columns coincide then
\[
                         \mathcal R_d>2\pi.                     \tag{1}
\]
Consequently \(\mathcal R_d\le2\pi\) rules out the pair for that one wave. For the non-strict part one only needs a \(C^1\) path with the usual shape derivatives. The strictness proof below uses a regular swept wall patch and the analyticity of constant-coefficient Helmholtz solutions in the fluid.

Indeed the Hadamard formula and time reversal give \(f'_s(d)+\langle f_s,f'_s\rangle=C_k\int h_s|\partial_\nu U_{K_s,d}|^2\) with \(C_k\) a fixed nonzero imaginary constant. This is a continuous quantity of fixed sign, strictly nonzero by Cauchy uniqueness on a moving patch. Put \(A=\int e_s\,ds\) and \(L=\int\|f'_s\|_2ds\). If the column returns, its forward point value returns as well, and
\[
     A=\left|\Im\oint\langle f,df\rangle\right|
         \le \frac{L^2}{2\pi} \le \frac{A\mathcal R_d}{2\pi}.
\]
For the first inequality take the unit-period, constant-speed parametrization and subtract its mean, which leaves the integral unchanged. Cauchy–Schwarz followed by the periodic Wirtinger inequality gives the displayed constant. The second inequality is weighted Cauchy–Schwarz. Equivalently the first two inequalities are the length and kinetic-energy forms of the isoperimetric inequality for the signed area of a complex Hilbert-space loop. The equality case of the first inequality requires \(f-\bar f=v\exp(\pm2\pi i t)\) for a fixed vector \(v\) in that parametrization. This follows from the equality criterion of Cauchy–Schwarz with imaginary scalar proportionality and the first Fourier modes in Wirtinger. [Native pressure identity](frozen-column-and-moving-rivals.md)

In fact **a nonconstant increasing physical deformation cannot have its columns in an affine complex line on any interval with a regularly moving wall patch**. Suppose otherwise. Choose an interior parameter \(s_0\) with such a patch. Its radiating shape derivative \(V\) is nonzero since \(e_{s_0}>0\). Affine collinearity of the columns and Rellich uniqueness give, for \(s>s_0\) within the interval,
\[
       U_{K_s,d}=U_{K_{s_0},d}+c(s)V
                 \quad\hbox{in the exterior of }K_s .
\]
Here \(c(s)\) is smooth, as seen by applying a linear functional nonzero on the column derivative. In a small open set swept by the moving patch, the quotient \(Z=U_{K_{s_0},d}/V\) equals the one-parameter complex value \(-c(s)\) wherever \(V\ne0\). Such points contain a nonempty open set by unique continuation. The real rank of \(dZ\) there is at most one. With \(U=U_{K_{s_0},d}\), the analytic functions
\[
 \Im\big(\overline{V\partial_iU-U\partial_i V}\,
                    (V\partial_j U-U\partial_j V)\big)
\]
therefore vanish throughout its connected exterior, even through zeros of \(V\).

This contradicts its far-field behavior. Write \(p=(n-1)/2>0\), select a meridian \(\omega(t)\) with \(\omega(0)=d\) on which the far amplitude \(v\) of \(V\) is not identically zero, and put \(\phi(t)=k(d\cdot\omega(t)-1)\). On any sufficiently small closed angular interval on which \(v\ne0\), outgoing expansions give
\[
             Z=r^p e^{ir\phi(t)}a(r,t)+b(r,t),
\quad a(r,t)=a_0(t)+O(r^{-1}),\quad a_0(t)=1/v(t)
\]
with the same fixed far-field normalization absorbed into \(v\). The function \(b\) is the ratio of the two outgoing fields and has a smooth limit with an \(O(r^{-1})\) remainder. These expansions may be differentiated in \(t\), and the radial derivatives of \(a,b\) are \(O(r^{-2})\), by the differentiable outgoing expansion from a fixed surrounding sphere. Direct differentiation cancels the order \(r^{2p+1}\) term and gives
\[
 r^{-2p}\Im(\overline{Z_r}Z_t)\longrightarrow
 |a_0|^2\big(p\phi'-\phi\,\partial_t\log|a_0|\big).
\]
Choose a unit-speed meridian with \(v(t)=Ct^m(1+O(t))\), \(C\ne0,\ m\ge0\), using angular analyticity and the first nonvanishing Taylor term at \(d\). As \(t\downarrow0\), the last parentheses equal \(-k(p+m/2)t+O(t^2)\). Fix a small positive \(t\) with nonzero coefficient and send \(r\to\infty\). This produces a nonzero rank-two minor, proving strictness in (1).

There is an endpoint discrepancy estimate even if no equality is presumed. Close the column path by the straight segment from \(f_1\) to \(f_0\), and put \(g=f_1-f_0\). The added segment contributes \(-\Im\langle f_0,g\rangle\) to the signed integral. Thus
\[
 A\le \left|\Im\{g(d)+\langle f_0,g\rangle\}\right|
                  +\frac{(L+\|g\|_2)^2}{2\pi}.                 \tag{2}
\]
For example, if \(A>L^2/(2\pi)\), every \(\epsilon\ge0\) with
\(\max(1,\|f_0\|_2)\epsilon+(L+\epsilon)^2/(2\pi)<A\) is a lower bound for \(|g(d)|+\|g\|_2\). This compares one measured forward receiver and a full-column angular norm, with a threshold derived from the candidate path.

**Experiment outcome.** Positivity survives integration as a signed area of the actual column. Its exact differential contains the forward reading and its remaining term depends on the whole path. The older fixed-frequency crossing test follows the full relative scattering operator and counts at least two crossings per cut. Formula (1) instead uses one column on the candidate path, needs no operator eigenvalue tracking, and includes equality in its exclusion. The relative determinant formula tracking phase from zero frequency addresses another input. No bound on (1) for every nested pair has been established. [Relative-path crossing theorem, §4](../scratchpad/nested-one-wave-finite-jet-and-phase.md) · [Relative determinant and shell index](../scratchpad/soft-nested-relative-phase-index.md)

## A nonround resonant three-dimensional shell

Scale \(k=1\). For spheres use normalized angular area and \(x\) for their radius. The partial waves are \(s_l(x)=-\overline{h_l^{(1)}(x)}/h_l^{(1)}(x)\). Set \(w_l=2l+1,\ R_l=|x h_l^{(1)}(x)|^{-2}\). The Wronskian gives \(s_l'=-2i R_l s_l\), so by zonal orthogonality the effective action per unit radius is
\[
                        2\,\frac{\sum w_lR_l^2}{\sum w_l R_l}.
\]
On every tenth-unit interval covering \([15,18.4]\), rational arithmetic bounds this ratio by \(1.41875\). In particular \(\mathcal R_d<(18.4-15)(8/5)=5.44<2\pi\) on the entire path and on every subinterval. The checker uses \(Q_l=R_l^{-1}=\sum_{j=0}^l \binom{2j}{j}4^{-j}(l+j)!/((l-j)!\,x^{2j})\), hence each \(R_l\) is increasing and \(R_l\le1\). For \(l\ge41\) the last positive term of \(Q_l\) bounds \(w_lR_l\) by \(w_l x^{2l}/((2l-1)!!)^2\), summed by a geometric bound on term ratios. The second checker gives the coefficient recurrence from the radial ODE. [Exact rational action check](sphere_single_column_action.py) · [Partial-wave polynomial derivation](sphere_frozen_pressure_check.py)

Consider the shell between radii 15 and \(b\). At \(b=15+\pi\), its lowest eigenvalue in the axially equivariant sector \(m=5\) strictly exceeds one. Indeed the sector splits into spherical degrees \(l\ge5\); after multiplying the radial function by \(r\), the radial operator is \(-\partial_r^2+l(l+1)/r^2\) with Dirichlet ends. At \(b=18.4\), testing degree 5 with the first radial sine bounds this eigenvalue above by
\[
                    \frac{\pi^2}{3.4^2}+\frac{30}{15^2}<1 .
\]
At that same endpoint all degrees \(0,\ldots,5\) have a strictly subfrequency radial mode, giving at least 36 eigenvalues strictly below one, counted with multiplicity.

Apply the axial dilation \(\operatorname{diag}(1,1,1+\eta)\) to every ball of radii \(15\le x\le18.4\). For all sufficiently small \(|\eta|>0\) the two strict sector inequalities persist by pullback of the Dirichlet forms. Continuity in the outer radius gives an intermediate \(b=b(\eta)\) with eigenvalue exactly one in sector \(m=5\). Complex conjugation supplies an independent \(m=-5\) eigenfunction on this real axisymmetric shell. For balls the corresponding crossing has multiplicity at least eleven. The native columns and their shape derivatives on this compact path vary continuously in \(\eta,x,d\) in the uniform receiver norm via smooth-boundary pullback and the outgoing inverse. The denominator \(e_x\) has a strictly positive minimum for the path of balls. Thus the strict action bound below \(2\pi\) persists, uniformly in \(b\) and \(d\), for the indicated small dilations. The endpoints are two strictly convex nonround spheroids. Every prescribed single traveling column separates these two candidates at their resonant frequency.

**Experiment outcome.** The action excludes a physical nested pair at an exact multiple Dirichlet shell eigenvalue in a nonround shell. The estimate at width 3.4 also tolerates dozens of strictly lower modes. This comparison concerns the specified pair and nearby paths, with other possible rivals unrestricted by the calculation.

## All three frozen pressure readings can return on an actual connected shell

For any specified \(k,d\) in three dimensions there are smooth connected strictly nested obstacles \(K\Subset D\) with connected boundaries and connected shell for which, with \(g=f_D-f_K\),
\[
        g(-d)=0,\qquad \Im\{g(d)+\langle f_K,g\rangle\}=0,
        \qquad \|g\|_2>0.                                      \tag{3}
\]
These are the three real first-order pressure readings at the baseline. Keeping also the real part of the second functional would force a full return by the exact identity \(\Re\{g(d)+\langle f_K,g\rangle\}=-\|g\|_2^2/2\). Thus that real component is already a full-column discrepancy in disguise.

Again scale \(k=1\). For individual spheres let \(B(x)=f_x(-d)=\sum w_l(-1)^l(s_l(x)-1)\) and let
\[
   T(x)=\Im\{(f_x-f_{15})(d)+\langle f_{15},f_x-f_{15}\rangle\}
        =\sum w_l\Im(s_l(x)\overline{s_l(15)}).
\]
There is \(x_*\in(17.75450664,17.75450665)\) with \(T(x_*)=0\). The Arb certificate proves opposite signs at these endpoints, \(70<T'<71\), \(22<\Re B'<23\), and \(-28<\Im B'<-27\) throughout. It includes all angular orders, using the positive \(Q_l\) polynomial to bound the derivative tail past degree 49 by \(9.47\,10^{-30}\). Since \(T'(15)=-2\sum w_l R_l<0\), the frozen signed optical reading has reversed derivative and returned even for two strictly nested round balls. The entire columns differ already in their monopoles, since \(x_*-15\notin\pi\mathbb Z\). [Reproducible interval certificate](sphere_frozen_pressure_check.py)

Take three copies of the ball of radius 15 centered at \(p_j=L t_j+j\pi d/3,\ j=0,1,2\), with distinct fixed transverse vectors \(t_j\perp d\). The competing outer balls, on the same centers, have variable radii \(x_j\) near \(x_*\). For a single translated ball the column acquires \(\exp(i(d-\omega)\cdot p_j)\). As \(L\to\infty\) the array columns uniformly approach the sum of their individual translated columns in the uniform angular norm, uniformly over a compact radius neighborhood. This follows by the combined-field integral equation on each fixed reference sphere, whose cross operators are \(O(L^{-1})\) between local coordinates. The diagonal inverses are uniformly bounded on the radius neighborhood, and the angular far-field extraction is uniformly bounded. In angular inner products, all cross terms between different centers tend uniformly to zero by the Riemann–Lebesgue property of smooth measures on the sphere and compactness of the local radius family. It follows that the limiting three observations in (3) have complex and real components
\[
   \sum_{j=0}^2 e^{2\pi i j/3}\big(B(x_j)-B(15)\big),
          \qquad \sum_{j=0}^2 T(x_j).
\]
Their joint zero at \(x_j=x_*\) has nonsingular real Jacobian. The first two rows comprise the three cube roots times \(B'(x_*)\ne0\); the last row is constant \(T'(x_*)\ne0\). Choose a small parameter ball about this point with nonzero Brouwer degree and nonzero boundary margin. Uniform convergence gives a genuine zero of the finite-array observations there for every sufficiently large fixed \(L\). Meanwhile the squared norm of the column difference tends uniformly to \(\sum_j\|f_{x_j}-f_{15}\|_2^2\), which is bounded away from zero on a small such ball by the monopoles. This proves (3) first for disconnected materials.

For connected materials fix such a finite \(L\). Attach smooth thin tubes along a fixed embedded tree through the balls, of thickness \(\delta\) for the inner obstacle and \(3\delta\) for the outer. Round the radial joins smoothly with strict inclusion, continuously on the compact radius neighborhood. Each regular neighborhood is a topological ball; the region between the two smooth nested balls is connected (also by the Jordan–Brouwer separation theorem). The fixed finite-length arcs have zero \(H^1\) capacity in three dimensions, so the outgoing Dirichlet solutions converge to the bare-array solutions uniformly over this compact parameter family. More precisely the zero-trace energy spaces Mosco-converge on a fixed reporting ball by logarithmic cutoffs near the arcs, and uniqueness plus compactness gives strong convergence of the reporting far fields in the uniform angular norm. This convergence preserves the boundary margin of the degree, the three observations including their angular integral, and the strictly positive full-column gap. After the corresponding radius correction the connected obstacles satisfy (3) exactly. Rotate and rescale for any \(k,d\). [Separated-ball estimates and connected approximation, §§1,3](../scratchpad/nested-one-wave-finite-jet-and-phase.md)

**Experiment outcome.** The three frozen pressure observations can return simultaneously at the endpoints of a connected physical shell even when the remaining data separate the bodies. Each moving-wall native pressure retains its positive derivative in its own optical functional. Replacing that functional by the fixed inner-wall reading away from the baseline loses the sign. The connected construction controls these three real endpoints; it produces no equal full-column pair.

## An exact double shell resonance can accompany all three returned readings

The construction in (3) can also impose that \(k^2\) is a Dirichlet eigenvalue of multiplicity at least two on the **same connected difference shell**. The extra condition uses a separate central outer radius and a cyclic symmetry of the geometry.

Take \(k=1\) and first align \(d\) with the rotation axis. Replicate each of the three phase groups just used \(M\) times for a large multiple \(M\) of three. Choose the \(M\) transverse directions in each group as disjoint orbits of rotation by \(2\pi/3\), using distinct transverse rays throughout all three groups. Place the \(3M\) centers at \(L t_{j,l}+j\pi d/3\). All radii in group \(j\) are controlled by the same outer variable \(x_j\) in the degree neighborhood of \(x_*\); shrink that neighborhood so \(x_j-15<\pi\). Add a central ball with center zero and inner radius 15, whose outer radius \(b\) ranges from 17.5 to 18.4. Divide the three scattering observations by \(M\). In the separated limit they are the previous three-variable map \(H(\mathbf x)\) plus the central sphere contribution divided by \(M\), uniformly bounded by \(C/M\) throughout the \(b\)-interval. Take \(M\) large enough relative to the side boundary margin of \(H\), then \(L\) large at this fixed \(M\). The normalized three observations remain uniformly that close to \(H\) (with an additional \(o_L(1)\) error), and the full discrepancy remains positive throughout the small parameter region by the diagonal angular norm limit.

Use for the fourth equation the lowest Dirichlet eigenvalue on the shell in the nontrivial rotation character \(\chi=e^{2\pi i/3}\), minus one. At \(b=17.5\) every disconnected annulus in the bare shell has thickness strictly less than \(\pi\), so even the unrestricted lowest eigenvalue exceeds one uniformly. At \(b=18.4\) the central annulus alone has a degree-one, azimuthal-order-one trial in this character (or its conjugate, with the same energy), with Rayleigh quotient at most \(\pi^2/3.4^2+2/15^2<1\). Thus the fourth function has strictly opposite signs on the two \(b\)-faces.

At fixed \(M,L\) use an equivariant tree of thin tubes to connect the central ball to all satellite balls for both materials. The radial center-to-center straight spokes give such a tree: their transverse directions are distinct, their central joins are distinct for small tube thickness, and for sufficiently large \(L\) each spoke avoids every unrelated ball. Use the same smooth radial joins on rotated copies. Besides the preceding convergence of the scattering observations, the Dirichlet eigenvalue in character \(\chi\) of the connected shell converges uniformly to its bare-shell counterpart over the compact parameter neighborhood. Indeed all shells lie in one fixed ball. A bounded sequence of zero-extended \(H^1_0\) functions has a strongly \(L^2\)-convergent subsequence. Its weak \(H^1\) limit is zero almost everywhere outside the limiting bare shell, since the swept thin connectors converge to a finite union of arcs. Smoothness of the bare walls identifies this support condition with \(H^1_0\) on the bare shell. For recovery, use compactly supported functions in that shell cut off near the capacity-zero arcs, then project by the three-term finite-group character projection. This goes through also for convergent radii and yields the asserted uniformity by compactness. For fixed positive thickness all four functions vary continuously with the radii by smooth pullback. Choose the thickness sufficiently small to preserve both eigenvalue face margins, the three-observation side margin, and the full-column gap.

The joint four-real-variable map now has nonzero degree on the product of the original parameter ball and the \(b\) interval. Homotope the fourth component to a signed affine function of \(b\) with its same face signs, then the first three to \(H(\mathbf x)\); the side margin and face signs exclude boundary zeros throughout. The product degree is nonzero. An actual zero gives (3) and a shell eigenfunction at energy one transforming by \(\chi\). Its complex conjugate transforms by the distinct character \(\bar\chi\), ensuring full multiplicity at least two. All these degree margins and the full-column norm margin persist under a sufficiently small tilt of the prescribed incident direction on the fixed finite construction. Solve again and rotate the whole arrangement back to \(d\). In particular, the incidence can make a nonzero angle with the symmetry axis, in which case its incoming wave has nonzero components in all three cyclic characters (the three rotated plane waves have distinct directions). Scaling restores arbitrary \(k\).

**Experiment outcome.** Even the combination of the three returned native-pressure readings with an actual multiple shell eigenvalue cannot identify the nested pair. The nonvanishing full-column discrepancy is retained in the very construction that enforces these four constraints. The result specifies spectral multiplicity; it does not construct two shell eigenfunctions carrying the measured exterior Cauchy data.
