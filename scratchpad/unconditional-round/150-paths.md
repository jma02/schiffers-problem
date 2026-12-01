# Pairing returns of the phase current on one measured contour

Let \(Q\) be a smooth Jordan disk in the plane. Its counterclockwise rim \(\Gamma\) lies in a known fluid collar. Suppose a completion on \(Q\setminus K\) solves the homogeneous Helmholtz equation at \(k>0\), where \(K\Subset Q\) consists of finitely many smooth sound-soft solids with connected exterior. The conclusion includes \(K=\varnothing\). For a proposed strictly buried rival, the collar can be a continued collar inside the outer wall, with the rival wholly inside \(Q\). Write \(f=U|_\Gamma\), \(g=\partial_n U|_\Gamma\), and orient positive angles counterclockwise.

Put \(J=\Im(\overline U\nabla U)\) and \(\nabla H=RJ\), where \(R\) is positive rotation by \(\pi/2\). The current is divergence free and vanishes on every soft wall. All periods of \(RJ\cdot dx\) consequently vanish. The single-valued stream function \(H\) is constant on each wall, and its rim trace is known up to one additive constant from \(\partial_\tau H=\Im(\bar f g)\).

### A computable integer at each stream height

For a regular value \(s\) of \(H|_\Gamma\), mark the rim crossings \(H=s\) in spatial cyclic order. A crossing enters \(Q\) if \(J\cdot n<0\) and exits if \(J\cdot n>0\). The two kinds alternate, and all their phases \(\theta=\arg f\) are defined. For every noncrossing perfect matching \(M\) of entries to exits, assign to each pair the **positively directed** circular interval from the entry phase to the exit phase, taking a whole circle for equal phases. Write \(m_M(\alpha)\) for the number of these intervals covering \(\alpha\), away from their endpoints. Choose \(M_*\) minimizing the sum of their lengths, and set \(m_*(s,\alpha)=m_{M_*}(\alpha)\). Use zero for the empty matching. The minimizing profile is unique even in a tie. Indeed the distributional derivative of every profile in \(\alpha\) is the sum of the entry point masses minus the sum of the exit point masses, so two profiles differ by a constant integer.

For almost every \(s\), there is a nonnegative integer \(b(s)\) such that for every \(\alpha\) off the marked phases,
\[
 \#\{x\in Q\setminus K:H(x)=s,\ U(x)/|U(x)|=e^{i\alpha}\}
       =m_*(s,\alpha)+b(s).                                      \tag{1}
\]
In particular, with \(\rho=|U|\),
\[
 \int_{Q\setminus K}\frac{|J|^2}{\rho^2}\,dx
 =\int_{\mathbb R}\left[\int_0^{2\pi}m_*(s,\alpha)\,d\alpha+2\pi b(s)\right]ds . \tag{2}
\]
Set the integrand on the left to zero where \(U=0\). Both statements use only the prescribed wave. The unknown core enters (1) and (2) through extra complete turns.

**Proof.** Discard interior critical values, boundary critical values and the finitely many wall constants. These sets are null by Sard's theorem on the open fluid and the rim, and by finiteness. The level is now a compact regular one-manifold with boundary, away from the walls and from \(U=0\). Its interval components give a perfect matching. Their disjointness in the filled Jordan disk forces this matching to be noncrossing, even when the core has several components. Any component is oriented by \(J\). Along its arclength the phase increases at rate \(|J|/\rho^2>0\). On an interval the phase advance is its assigned interval length plus \(2\pi\) times a nonnegative integer. A closed component contributes a positive integer number of turns. Every complete turn supplies one point at every unmarked angle. The actual matching profile differs from the minimizing one by a nonnegative constant integer. This proves (1). Coarea with \(|\nabla H|=|J|\) gives (2). On regular boundary-height intervals the finite endpoint lists vary continuously; their phases, optimal costs and the resulting functions are measurable, with the full-circle convention at endpoint ties. The integrand on the left is bounded by \(|\nabla U|^2\).

### Two tests behind the same rim

An a priori upper bound on the number of joint roots \((H,\arg U)=(s,\alpha)\) anywhere in the possible fluid is enough to use (1). For example, suppose the data have a known single-valued continuation of \(U,H\) on \(Q\setminus S\), with the stream constant calibrated on the rim, and every proposed completion agrees there throughout its fluid, with \(S\subset K\). Every physical root belongs to the root set counted on \(Q\setminus S\). An upper count smaller than \(m_*\) at some unmarked angle for each \(s\) in a positive-measure set excludes all such completions. Using a positive-measure height set avoids imposing unobserved regularity at one selected height. Conversely, if a measured interior patch already contains \(c(s,\alpha)\) such roots, (1) forces at least \(\max(0,\sup_\alpha[c(s,\alpha)-m_*(s,\alpha)])\) additional *whole* turns above the minimizing profile at that height, at every unmarked angle.

For an energy test let \(h\) be the harmonic extension of \(|f|\) into the filled \(Q\). The zero extension of \(\rho\) across the core is an \(H^1(Q)\) competitor with the same trace. The amplitude-phase energy identity, the harmonic Dirichlet principle and Green's formula yield
\[
 k^2\int_{Q\setminus K}|U|^2 +\Re\int_\Gamma\bar f g
 \ \ge\ \int_Q|\nabla h|^2+\int_{\mathbb R}\int_0^{2\pi}m_*(s,\alpha)\,d\alpha\,ds . \tag{3}
\]
An independently available mass or energy upper bound turns (3) into a rejection test. A collection of disjoint measured disks allows the costs to be added. These comparisons use spatial order in addition to the angular flux and its positivity. [Angular flux on a cut](../../Schiffer_Ansh/scratchpad/soft-angular-cut-mass-and-saturation.md) · [Return times of the current](../return-times-of-the-measured-phase-current.md) · [Complex-value winding on a collar](81-nested-transport.md) · [Signed phase paths](146-wall.md)

### A full extra turn occurs for an actual prescribed plane

Take spatial cyclic order \(I_1,O_1,I_2,O_2,I_3,O_3\). At the entries give the phases \(0,4\pi/3,2\pi/3\), respectively. At the exits give the phases \(2\pi/3+\eta,\eta,4\pi/3+\eta\), with \(0<\eta<\pi/3\). Disregarding spatial order, the unique minimum sends each phase to itself plus \(\eta\) and costs \(3\eta\). Its three chords have endpoints \((1,4),(3,6),(5,2)\) and cross. Every other cost differs by an integer multiple of \(2\pi\), and pairing each \(I_j\) with the neighboring \(O_j\) attains \(2\pi+3\eta\). The surcharge persists under sufficiently small independent perturbations of all six phases. In fact every pair length changes by exit perturbation minus entry perturbation, as no pair wraps across an endpoint tie under such perturbations.

These gates occur on an enclosing contour for **every fixed planar smooth bounded sound-soft obstacle** illuminated by \(e^{ikx}\). To see this first use the plane alone, so that \(H=ky\). Choose a smooth bottom boundary \(y=B(x)-T\) whose graph crosses \(y=-T\) transversely at the following six increasing values of \(kx\):
\[
       0,\quad 2\pi/3+\eta,\quad 4\pi/3,\quad 2\pi+\eta,
          \quad 8\pi/3,\quad 10\pi/3+\eta .
\]
Take \(B<0\) between marks 1 and 2, 3 and 4, and 5 and 6, and positive elsewhere. Make it a fixed positive constant near its ends. Close the curve above this graph with sides of fixed horizontal positions and a fixed roof. Choose the sides wide enough and the roof high enough to enclose the actual obstacle, and smooth the corners away from the six marks. Every height sufficiently close to \(-kT\) gives the indicated neighboring pairing of the horizontal current lines.

Now use the actual physical total. On each fixed-size rectangle translated to the bottom strip, \(U-e^{ikx}\) and its first derivatives tend uniformly to zero as \(T\to\infty\), by outgoing far-field asymptotics. Thus, after a constant shift, \(H\) converges in \(C^1\) there to the local linear stream coordinate. The six transverse crossings persist on an open interval of heights, with phases arbitrarily close to the six above. There are no remote new crossings on the sides: \(H_y=J_x>k/2\) throughout the fixed-width column sufficiently far below the obstacle. The remaining upper part of the column is fixed and compact, with \(H\) bounded up to the walls; the test heights tend to minus infinity in the fixed global calibration. The same observations put the entire level in the three bottom fingers, where \(H_y>0\) and the neighboring marks pair by graphs over \(x\). Their continuous phase lifts converge to \(kx\), so that they attain the minimizing cost with \(b(s)=0\) on a smaller open interval. This is a physical example with a nonempty enclosed solid and a single prescribed plane. The enclosing contour is an observation contour in the actual fluid, with no second soft wall asserted.

The spatial order can therefore force one full turn that independent flux tests miss. Even this extra turn is physically admissible. For an arbitrary last buried pair a signed-path incompatibility still requires an upper root count, an energy budget, or further information that restricts the possible returns behind the contour.
