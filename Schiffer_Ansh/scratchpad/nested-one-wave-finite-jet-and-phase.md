# Exactly matching backward coefficients for nested sound-soft solids

Fix any \(n\ge2,\ k>0\), one traveling incident direction \(d\), and an integer \(r\ge0\). Two different strictly nested smooth Dirichlet obstacles can have exactly the same full complex angular jet of order \(r\) at observation \(-d\) for this incident plane wave. Separately, two such obstacles can have identical first \(r+1\) coefficients of the outgoing expansion of their regular self Green function on the backward ray. In either construction their forward scattering amplitudes differ, and their difference shell can contain arbitrarily many strictly subfrequency Dirichlet eigenvalues. For \(n\ge3\) the two obstacles can be chosen connected with smooth connected boundaries. In dimension two the construction here uses finite unions of disks.

## 1. Finite jets with a large difference shell

Choose coordinates tangent to the observation sphere at \(-d\); for example \(\theta(y)=-d\sqrt{1-|y|^2}+Ey\) with \(E:\mathbb R^{n-1}\to d^\perp\) orthonormal. List the \(N\) monomials \(t^\gamma,\ |\gamma|\le r\). Pick \(N\) distinct points \(t_j\in\mathbb R^{n-1}\) giving an invertible evaluation matrix. This can also be done recursively: until the rows span, some nonzero polynomial in the current nullspace has a nonzero value at another point.

For each \(j\) use three ball centers
\[
 p_{j\ell}=L E t_j+\sqrt L E v_\ell+\frac{\pi\ell}{3k}d,\qquad
                         \ell=0,1,2 ,
\]
where the three \(v_\ell\) are distinct. All mutual distances tend to infinity; within each triple \(p_{j\ell}/L\to Et_j\) and \(e^{2ikd\cdot p_{j\ell}}=\omega^\ell,\ \omega=e^{2\pi i/3}\). For a centered ball write \(f_a(\theta,d)\) for its far field at radius \(a\), and \(c_a=f_a(-d,d)\). The function \(c_a\) is real analytic for positive radius and nonconstant by the small soft ball expansion \(f_a(-d,d)=-c_n t_a(1+o(1))\), with \(t_a\) its small-ball charge. Thus \(c'_b\ne0\) at arbitrarily large \(b\). Pick such a large \(b\), then choose a small \(a>0\) so \(f_b(d,d)\ne f_a(d,d)\). This is possible by the optical theorem for a nonempty ball and vanishing of the small-ball far field. [Small soft ball scaling](common-exterior-probe-transfer.md)

The inner array has all radii \(a\). The outer array starts with all radii \(b\), independently variable in a small fixed neighborhood. For a fixed finite list of radii \(s_{j\ell}\) in that neighborhood the translated individual far amplitudes add, up to a multiple-scattering error. After multiplying each derivative \(\partial_y^\gamma\) by \(L^{-|\gamma|}\), the far jet converges uniformly to the vector
\[
  \left(\sum_{j,\ell}(-ik)^{|\gamma|}t_j^\gamma\,
                     \omega^\ell c_{s_{j\ell}}\right)_{|\gamma|\le r}.
  \tag{1}
\]
Indeed use a combined-field boundary integral equation on the fixed reference spheres after scaling their radii. Its diagonal inverses are uniformly bounded in the radius windows. The off-diagonal operators and any fixed finite number of their derivatives in bounded local coordinates and radii have norm \(O(\min_{i\ne j}|p_i-p_j|^{-(n-1)/2})\), by the separated outgoing kernel estimate. Inverting the block system by a Neumann series gives individual densities up to the same order for a fixed incident plane (the translations have unit modulus). The far kernel is the product of a local analytic kernel and \(e^{-ik\theta\cdot p_{j\ell}}\). After the stated derivative normalization the density error still tends to zero. For an isolated translated ball the leading derivatives come from the first derivatives of that exponential's phase and the incident factor \(e^{ikd\cdot p_{j\ell}}\). Higher derivatives of the phase contribute lower degree in \(L\). This proves (1) and uniform convergence with any fixed number of radius derivatives.

At the all-\(b\) outer vector, (1) vanishes because \(1+\omega+\omega^2=0\). It vanishes for the all-\(a\) inner array too. The derivative with respect to the outer radii at \(b\) has columns \(c_b'\omega^\ell((-ik)^{|\gamma|}t_j^\gamma)_\gamma\). They span \(\mathbb C^N\) over the reals by the unisolvent matrix and the two independent phases \(1,\omega\). In fact all three per group sum to zero with positive coefficients. Fix \(2N\) columns forming a real basis, and hold the other radii fixed. The normalized limiting map from these radius changes to the outer-minus-inner jet is nonsingular at its zero. Choose a small parameter ball on whose boundary the limiting map avoids zero, with degree \(\pm1\). Uniform convergence gives an actual exact zero for large \(L\). Applying this argument on a sequence of decreasing neighborhoods gives outer radii tending to \(b\); uniform \(C^1\) convergence also gives local nonsingularity at the corrected zero. Since every original component is strictly inside its enlarged component, the obstacle pair is strictly nested.

At the forward direction each translation phase is one. Therefore the forward difference tends to \(3N(f_b(d,d)-f_a(d,d))\ne0\). Taking \(b\) large places as many disjoint balls with first Dirichlet eigenvalue below \(k^2\) as desired inside a single radial difference shell. Their first eigenfunctions extended by zero give that many independent strictly subfrequency Dirichlet trial directions. The shapes can also be taken in the opposite, thin-shell regime by starting all outer radii at \(a\) with \(c'_a\ne0\). The real kernel of the finite-jet map contains a strictly positive speed, by the positive spanning of the limiting triple columns and its stability for large finite \(L\). A local level manifold through the inner array in this strictly positive direction gives outward radius changes with identical finite jet. For sufficiently small changes, each shell has first Dirichlet eigenvalue above \(k^2\) and full column equality is again impossible.

**Experiment outcome.** At any prescribed \(k,d\), passivity and strict inclusion allow exact equality of every preassigned finite number of backward angular derivatives, with nonzero separation in the same plane wave's forward direction. The pair can have an arbitrarily large number of low Dirichlet modes in its bounded discrepancy. Taking a limit over the number of constraints changes the obstacles and gives no equality of entire columns.

## 2. Any finite number of actual backward self Green coefficients

For \(m=(n-1)/2\), successive normalized outgoing coefficients on a sphere are obtained by applying
\[
  A_0=I,\qquad A_{j+1}=
   \frac{\Delta_S+m(1-m)+j(j+1)}{2ik(j+1)} A_j .
\]
This follows by substituting \(e^{ikr}r^{-m}\sum_{j\ge0}r^{-j}a_j\) in the Helmholtz equation. The \(j\)-th normalized coefficient of the regular self Green function at \(-Rd\) is consequently
\[
  b_j=c_n\sum_{\ell=0}^j
     \big(A_{\ell,\alpha}A_{j-\ell,\beta} F(\alpha,-\beta)\big)
                 \big|_{\alpha=\beta=-d}.
\]
Only \(b_0,b_1\) are automatically obtained from the original one-incidence column by reciprocal symmetry as explained in the preceding experiment. [Backward-ray expansion](common-exterior-probe-transfer.md)

Apply the array construction with \(N=r+1\) transverse centers with distinct \(|t_j|^2\). For an isolated translated ball its amplitude \(F(\alpha,-\beta)\) has multiplier \(e^{-ik(\alpha+\beta)\cdot p_{j\ell}}\). After normalization by \(L^{-2q}\) in the coefficient of order \(q\), the individual limit is
\[
           c_n\,\omega^\ell\,c_{s_{j\ell}}\,
                    (ik|t_j|^2)^q/q!.
\]
Indeed each Laplace–Beltrami operator contributes \(-k^2L^2|t_j|^2\) at leading order, and \(\sum_{\ell=0}^q1/(\ell!(q-\ell)!)=2^q/q!\). In the coupled array differentiated incident directions also differentiate the incident phase at its source ball, costing at most one factor \(CL\) per derivative. The block-inverse estimates of §1 therefore still give \(o(1)\) for the normalized interaction error, including the required radius derivatives. The resulting real Jacobian has full rank by the Vandermonde matrix in \(|t_j|^2\). The previous degree correction gives exact equality of \(b_0,\ldots,b_r\), including arbitrarily many of the unmeasured coefficients if they are granted. The forward separation and arbitrarily high shell index persist.

**Experiment outcome.** No finite truncation of the backward self Green expansion enforces strict separation of nested soft obstacles. For \(r=1\) this applies directly to the two coefficients that the real one-wave experiment fixes. Higher relative coefficients and the near-wall singularity belong to different questions.

## 3. Joining the components in three and higher dimensions

First fix a sufficiently large finite \(L\) for a construction above, its corrected radius vector, and a small outer-radius parameter ball on which the limiting-array map has nonzero degree and nonvanishing boundary gap. Connect the centers by a finite embedded smooth tree whose edges near each individual ball enter radially through disjoint small caps. In \(n\ge3\) the edges can avoid all unrelated balls and each other. Thicken the tree outside the balls by tubes of thickness \(\delta\) for the inner array and \(3\delta\) for the outer. Round the finitely many radial joins in \(O(\delta)\) collars, choosing the outer tube to contain the inner one strictly. On radii varying in a sufficiently small fixed parameter neighborhood these joins can be made smooth continuously in the radii (use a fixed rotationally rounded transverse tube/sphere join in each radial cap). The larger sphere radii already give a uniform margin on the inner spheres and their near-sphere joins. A regular neighborhood of a tree of disjoint balls is a topological ball; its boundary and exterior are connected.

Both Dirichlet scattering problems converge to the corresponding bare-array problems as \(\delta\downarrow0\), uniformly on the compact radius parameter box. A finite union of smooth finite-length arcs has zero \(H^1\) capacity in dimension \(n\ge3\), using logarithmic transverse cutoffs in the borderline dimension three. For sequences of radii tending to a limit, the zero-extended Dirichlet energy spaces converge in the Mosco sense: any weak limit is zero in the interiors of the limiting balls, and for recovery one first approximates by smooth functions supported away from the closed balls, then cuts them off near the polar arcs at arbitrarily small energy cost. On a fixed enclosing ball this convergence and Rellich compactness give convergence of the outgoing solutions: an unbounded sequence normalized in energy has vanishing normalized incident load, a homogeneous outgoing weak limit, hence zero by uniqueness, contradicting the energy estimate and compact lower terms. The same compact argument applies to the finitely differentiated incident waves and to the smooth outer-sphere observation functionals. Thus all indicated finite output maps converge uniformly, by subsequence compactness of the radius box. The nonzero degree survives, giving an exact zero after thickening. Forward scattering remains separated. The finitely many subfrequency trial balls in §1 can be kept away from the tree; their strict inequalities persist. This dimension-three step uses the vanishing capacity of curves and supplies no connected planar version. [Related thin-connector compactness](soft-separated-small-solids.md)

**Experiment outcome.** Connectedness of both physical walls, strict disjointness of their boundaries, and arbitrarily many shell eigenvalues below \(k^2\) do not rescue finite backward detection in dimension three or higher. The construction matches finitely many prescribed outgoing quantities and is not a counterexample for the whole one-wave column.

## 4. A positive fixed-frequency test along a nested path

Let \(D_t,\ 0\le t\le1\), be a real-analytic family of smooth soft obstacles enlarging with nonnegative normal speed \(h_t\) toward their fluid exteriors. Assume \(h_t\) is strictly positive on some open wall patch at each \(t\). All computations here are forward problems for the candidate path at the single prescribed \(k\). Write \(S_t\) for the unitary scattering operator in the incoming-channel convention, so the free operator is the identity. The two radial incident/outgoing density coordinates differ by a fixed antipodal and phase convention which does not affect the formulas below. Set \(W_t=S_t^*S_0\). It is unitary, \(W_0=I\), and \(W_t-I\) has a smooth kernel, real analytic in \(t\) with all angular derivatives.

**Necessary condition for collision.** If one traveling incident wave \(d\) gives \(F_0(\cdot,d)=F_1(\cdot,d)\), then for almost every angle \(\vartheta\in(0,2\pi)\) the path \(W_t\) has \(e^{i\vartheta}\) as an eigenvalue at parameter values whose total eigenspace multiplicity is at least two. More precisely this holds for every \(e^{i\vartheta}\ne1\) outside the endpoint spectrum of \(W_1\). Also
\[
   \int_0^1\operatorname{tr}\big(-iW_t^*W_t'\big)\,dt \ \ge\ 4\pi .
\]
Thus either one cut of multiplicity at most one outside the endpoints, or a total phase budget \(<4\pi\), excludes coincident columns at the given incidence. Neither condition requires a smallness assumption on \(k\), or an extra observed column. Checking the spectral path condition from shapes can require full forward-operator calculations. These are sufficient separation conditions; no claim of a uniform advantage over every geometric shell bound is needed.

For the sign identity normalize ordinary incoming/outgoing amplitudes by \(r^{-m}e^{\mp ikr}\). An incoming density \(g\) generates the total field \(u_{t,g}\), and its shape derivative has zero incoming amplitude, outgoing amplitude \(S'_t g\), and Dirichlet value \(-h_t\partial_\nu u_{t,g}\) on the wall. The exterior Green identity with \(\bar u_{t,g}\), using the orientation toward the fluid for \(\nu\), gives
\[
    2ik\langle S'_t g,S_tg\rangle
             =\int_{\partial D_t}h_t|\partial_\nu u_{t,g}|^2\,ds .
\]
Here the inner product is linear in its first argument. Hence \(P_t=iS_t^*S_t'\) is positive and \(Q_t=-iW_t^*W'_t=W_t^*P_tW_t\) is positive as well. These operators have smooth kernels and are trace class. Their tested quadratic forms are strictly positive on every nonzero incoming distribution, using the smooth extension of the kernel pairing. In fact a zero integral would give both Cauchy traces zero on a moving open patch, then the entire total field zero in the exterior, which forces its incoming distribution to be zero. The identity for distributional inputs follows by smooth angular approximation inside the quadratic form. This sign applies to the operator matching its own outgoing channel, rather than to the measured bilinear square in one backward observation. [Kirsch and Kress, far-field and shape identities](https://epubs.siam.org/doi/10.1137/S0036139997332257) · [Obstacle monotonicity in the inverse problem](https://www.waves.kit.edu/downloads/CRC1173_Preprint_2020-6.pdf)

Under a collision the returning generalized inputs \(\{g:W_1g=g\}\) contain the complex two-plane generated by \(\delta_d\) and \(J S_0\delta_d\), where \(J\) is conjugation and antipodal reflection in plane-wave coordinates. Indeed \(S_tJS_t=J\), and the latter input has its sole atom at \(-d\) plus a smooth function. The atom locations show independence. [Time-reversed input generated from the actual one-wave data](reversed-column.md)

Fix a cut \(\zeta=e^{i\vartheta}\ne1\) outside \(\sigma(W_1)\), and denote the sum of its crossing multiplicities by \(N(\zeta)\). There are finitely many such parameter values: \(\zeta-W_t\) is a real-analytic Fredholm family invertible at \(t=0,1\). Its crossing eigenspaces are finite dimensional and smooth as functions of angular position. Near a crossing one may choose real-analytic eigenphases and orthonormal eigenvectors in the finite dimensional spectral cluster using the self-adjoint local logarithm and analytic Hermitian diagonalization. The derivatives of the phases are strictly positive, by the positive definite compression of \(Q_t\) on that eigenspace. Thus poles of the inverse are simple along the path. The eigenvectors and projectors vary analytically in smooth angular norms as well because \(W_t-I\) is smoothing and \(\zeta\ne1\).

If the returning subspace has finite dimension \(q>N(\zeta)\), choose a nonzero returning distribution \(g\) annihilating all these crossing eigenvectors. On every regular interval define the Cayley transform
\[
 C_t=i(\zeta+W_t)(\zeta-W_t)^{-1},\qquad
 C_t'=2\,(\zeta-W_t)^{-*}Q_t(\zeta-W_t)^{-1}.
\]
It is self-adjoint there, and \(C_t-C_0\) is smoothing. The finite scalar \(\langle(C_t-C_0)g,g\rangle\) is increasing, with strictly positive derivative already near \(t=0\). At each pole, a crossing eigenvector's coefficient against \(g\) vanishes to first order, so its squared modulus times the simple pole extends continuously (in fact real analytically). The other, uniformly invertible spectral complement also extends. Hence the scalar cannot decrease across a pole. Yet \(W_1g=g\) and endpoint invertibility imply \(C_1g=C_0g\), a contradiction. We have proved \(N(\zeta)\ge q\), in particular \(N(\zeta)\ge2\).

For the trace estimate, on any compact arc avoiding 1 the eigenvalue clusters admit finitely many local smooth branch charts on the compact parameter interval. The sum of their increasing eigenphase velocities at any time is bounded by \(\operatorname{tr}Q_t\), by the positive trace bound on their orthonormal eigenvectors. Counting level crossings by one-dimensional change of variables, or partitioning these charts before integrating, gives \(\int_{\rm arc} N(e^{i\vartheta})\,d\vartheta\le\int_0^1\operatorname{tr}Q_t\,dt\). Exhaust the circle minus 1. The discrete endpoint spectrum outside 1 has length zero. This gives \(2\pi q\) as a lower bound for every finite-dimensional returning subspace. In particular the full distributional returning space is finite dimensional and has dimension at most the integer part of the total phase budget divided by \(2\pi\).

**Experiment outcome.** Strict outward movement is visible to the Hermitian scattering generator at every frequency. A returning plane wave forces a second returning channel and at least two crossings of each spectral cut, producing an unmodified one-wave separation criterion. The endpoint phases themselves are measured modulo \(2\pi\); the local sign does not prohibit complete turns along an arbitrary path.

## 5. A radial check on the sign and phase wrapping

For a soft ball of dimension three in spherical degree \(\ell\) at \(s=ka\), its unitary scattering eigenvalue is \(-\overline{h_\ell^{(1)}(s)}/h_\ell^{(1)}(s)\). The Bessel Wronskian shows that its continuous phase has derivative
\[
       -2\,\Im\frac{(h_\ell^{(1)})'(s)}{h_\ell^{(1)}(s)}
          =-\frac{2}{s^2 |h_\ell^{(1)}(s)|^2}<0 .
\]
In the regular monopole channel this gives exactly \(-2\) and the relative eigenvalue returns whenever \(k(b-a)\) is an integral multiple of \(\pi\), with arbitrarily many full turns. Other fixed degrees also have arbitrarily many turns as \(b\to\infty\). A single traveling plane wave excites every degree, so one returning partial channel does not give equality of its full output. This explicit check explains why a strictly signed spectral differential need not order the actual complex coefficient of a fixed channel. [Spherical Bessel Wronskians](https://dlmf.nist.gov/10.50)

**Experiment outcome.** The radial phase verifies the generator sign and gives arbitrarily high-index examples of exact partial-wave returns. The nested arrays of §§1–3 establish the finite backscatter obstruction for the actual prescribed plane wave, independently of this partial-wave example.

## 6. Exact convex countertests at a large disk or sphere

There is also a connected convex construction in the plane; it gives a thin difference shell. The argument applies to a large round ball using the illuminated-region geometric optics expansion of the soft conormal. If \(q_e(R\nu)\) is the physical conormal on the radius-\(R\) sphere for incident direction \(e\), on each compact illuminated cap \(\nu\cdot e<0\) this expansion gives
\[
        q_e(R\nu)=e^{ikR\nu\cdot e}\big(2ik\,\nu\cdot e+O(R^{-1})\big).
\]
The amplitude is a classical symbol on the cap, so the expansion holds in each fixed finite tangential derivative norm there. This is the unit-sphere high-frequency result at parameter \(kR\), rescaled by \(R^{-1}\) for the physical conormal. Rotational invariance of the round sphere then gives the same amplitude bounds for derivatives in \(e\) near \(d\). Only compact subsets of the strictly illuminated zone are used. [Melrose and Taylor, corrected Kirchhoff approximation](https://www.sciencedirect.com/science/article/pii/0001870885900933) · [Domínguez, Graham and Smyshlyaev, planar conormal estimates, §5](https://api.newton.ac.uk/website/v0/events/preprints/NI07004)

Choose the interpolation points \(t_j=E^T\nu_j\) of §1 from an open subset of the transverse unit disk where \(0<|t|<1\). Use the illuminated hemispherical graph \(\nu_j\cdot d=-\sqrt{1-|t_j|^2}\). Since this function has nonzero derivative at these points, within angular distance \(O(R^{-1})\) of each \(\nu_j\) there are three directions \(\nu_{j\ell}(R)\) with \(e^{2ikR\nu_{j\ell}\cdot d}=\omega^\ell\). They can be taken distinct. For any nonnegative outward speed \(h\), the shape derivative of the far kernel from incidence \(d\) into observation \(\theta\) is a fixed nonzero multiple of \(\int_{\partial B_R} h q_d q_{-\theta}\). Take nonnegative smooth speeds of surface integral one supported on very small disjoint neighborhoods of the chosen sample points, making all tested integrals as close as desired to their center values for that fixed \(R\).

After multiplying each angular derivative of order \(|\gamma|\) by \(R^{-|\gamma|}\), its leading evaluation vector on that spot tends to
\[
       c\,(2ik\,\nu_j\cdot d)^2\,\omega^\ell
                        \big((-ik)^{|\gamma|}t_j^\gamma\big)_\gamma .
\]
This follows by differentiating the incident-direction phase of \(q_{-\theta}\) in Hadamard's formula; the slowly varying amplitude costs no factor \(R\). The three columns in each group have the same nonzero common real-amplitude factor up to the single complex constant \(c(2ik)^2\), and the combined limiting columns positively span all outputs as in §1. For the finitely many self-Green coefficients instead, apply their two angular operators to \(q_{-\beta}q_{-\alpha}\); the leading vector is the corresponding Vandermonde vector in \(|t_j|^2\) from §2. The finite positive-span property persists for large finite \(R\). All finitely many speed functions can then be replaced by real-analytic nonnegative spherical polynomials, for instance by uniform square approximations to the square roots of the smooth speeds. Hadamard's tested integrals are continuous in the uniform norm at fixed \(R\) and the positive-span property persists.

Add the positive constant speed one. Its derivative is canceled by a nonnegative combination of the polynomial speeds, since their images positively span the target. The resulting strictly positive real-analytic speed belongs to the kernel of the finite measurement derivative, which is surjective on the same finite parameter family. The implicit function theorem on these normal-graph parameters produces a curve of surfaces keeping the chosen observables *exactly* equal to those of the original disk or sphere, with this strictly positive initial normal speed. Small positive parameters give nested real-analytic strictly convex walls. Their full far columns differ, by the Dirichlet lower bound on the first eigenvalue of a sufficiently thin normal shell (integrate the one-dimensional normal Poincaré inequality in the fixed tubular chart). Convexity and strict inclusion are open at each fixed \(R\).

**Experiment outcome.** Even a round true body and a strictly convex, analytic enclosing rival can exactly agree to any preassigned finite backward order for the actual traveling plane wave. This version includes a single planar disk. Its difference shell is thin; the independent large-index construction in §§1–3 supplies that separate conclusion.
