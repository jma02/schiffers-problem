# A quantitative one-column estimate for ordered perturbations of any smooth wall

Let \(D_*\) be any bounded \(C^\infty\) sound-soft solid in dimension \(n\ge2\), with compact boundary and connected exterior. Fix a compact positive wavenumber interval \(J\). There are a finite integer \(p\ge0\), a sufficiently small neighborhood of \(D_*\) among \(C^{p+4,\alpha}\) normal graphs (\(0<\alpha<1\)), and positive constants independent of \(k\in J,d\in S^{n-1}\), with the following property. Suppose two graphs \(D_0\subset D_1\) lie in that neighborhood. Write \(V=|D_1\setminus D_0|\), and let \(\Delta F=F_1(\cdot,d)-F_0(\cdot,d)\) for the one physical incident plane at \(k\). With the outgoing normalization \(e^{ikr}r^{-(n-1)/2}F\), define
\[
 {\cal A}_0(f)=-\Im\left[\overline{C_n} f(d)+\int_{S^{n-1}}\overline{F_0(\omega,d)} f(\omega)\,d\omega\right],\qquad
 C_n=(2\pi/k)^{(n-1)/2}e^{-i\pi(n-1)/4}.
\]
Then \({\cal A}_0(\Delta F)\ge c V^{2p+1}\). The neighborhood allows arbitrary smooth functional perturbations with the stated finite-norm bound. It neither requires a fixed parameter family nor puts a lower bound on the thickness of the added material. Constants depend on the reference and band; distances and rates below are in fixed units with \(V<1\). When the pressure \(\partial_\nu U_*\) is nowhere zero throughout the specified compact wave set, take \(p=0\).

## A uniform lower bound for the illumination of the moving wall

Let \(q=\partial_\nu U\) on the wall. At every point of the reference, some finite tangential derivative of \(q\), including order zero, is nonzero. Otherwise the homogeneous Dirichlet trace and the Helmholtz equation in smooth boundary-normal coordinates imply successively that every normal and mixed derivative vanishes. The native field would vanish to infinite order. One can odd-reflect in normal coordinates, where tangential-normal principal cross terms vanish, to get a uniformly elliptic equation with Lipschitz principal coefficients and bounded potential. Strong unique continuation forces the field to vanish identically, contrary to its incident asymptotic. Directional derivatives determine each symmetric derivative tensor; a suitable real projection and a single tangential direction suffice. Compactness of position, \(k,d\) gives finitely many patches and a largest order \(p\). A nonzero derivative keeps a fixed sign and lower modulus on a smaller patch in the product of wall and wave parameters. The conormal and its derivatives through order \(p\) vary continuously in these graph charts by pulling the exterior Dirichlet problem back to a fixed domain, using the outgoing Dirichlet-to-Neumann condition on a fixed enclosing sphere, and applying local elliptic boundary estimates. The same finite cover and lower margins work on a sufficiently small neighborhood. [Boundary continuation](https://onlinelibrary.wiley.com/doi/10.1002/%28SICI%291097-0312%28199710%2950%3A10%3C935%3A%3AAID-CPA1%3E3.0.CO%3B2-H)

For \(p\ge1\) this proves the uniform surface-measure sublevel bound \(|\{|q|\le s\}|\le C s^{1/p}\) for \(0<s<1\). On a coordinate line with an \(m\)-th derivative bounded below, a set of length \(a\) where the projected value has modulus \(\le s\) supplies \(m+1\) points spaced by at least \(a/(2m+2)\). Its divided difference, together with the mean value theorem, gives \(a^m\le C_m s\). Integrate transverse to the line and sum the finite charts. A zeroth-order patch contributes nothing for sufficiently small \(s\).

Interpolate the graph heights linearly with parameter \(t\) and use the outward normal speed \(h_t\ge0\) on the moving surface. It is uniformly bounded, and \(\int_0^1\int h_t=V\) by the change of variables for moving volumes. Put \(W=\int_0^1\int h_t|q_t|^2\). The total \(h_t\)-weighted mass on the small sublevel is \(\le C_1s^{1/p}\). Choosing \(s=(V/(2C_1))^p\) leaves at least \(V/2\) on its complement. Hence \(W\ge cV^{2p+1}\). For \(p=0\) the argument reads \(W\ge V\inf|q|^2\).

## A signed reading of the original far field

Write \(z_t=F_t-F_0\). The boundary variation formula gives \(\dot F_t(\omega)=c_{n,k}\int h_t q_{t,d}q_{t,-\omega}\) up to a fixed sign depending on normalization. The second conormal is uniformly bounded on our chart for all real receiver angles. Cauchy–Schwarz therefore gives \(\int_0^1\|\dot F_t\|_2\,dt\le C\sqrt{VW}\). For plane incidence the outward Green flux identity is \(-\Im\langle C_n\delta_d+F_t,\dot F_t\rangle=(2k)^{-1}\int h_t|q_t|^2\). It follows by first using smooth incident densities and passing to a Dirac distribution against the smooth scattered wave. Thus
\[
 \left|{\cal A}_0(\Delta F)- W/(2k)\right|
 \le \int_0^1\|z_t\|_2\|\dot F_t\|_2\,dt\le C V W .
\]
Shrink the chart once, uniformly on \(J\), to absorb this error. The statistic uses one endpoint's native column for calibration and the scalar forward observation. Absolute pressure variation at a zero never had to be divided by the pressure. [Flux normalization](monotone-scattering-path.md) · [Dirichlet shape derivative](https://people.math.ethz.ch/~hiptmair/Seminars/SHAPECALC/Papers/KIR93.pdf)

## A finite receiver on any open aperture

Fix a closed cap with nonempty interior inside the desired open aperture. The angular difference has a degree-\(L\) spherical-polynomial approximation \(P_L\) with
\[
 \|\Delta F-P_L\|_\infty\le C\sqrt{VW}\,A^L/L!.
\]
In the Hadamard integrand apply the map \(I\mapsto\partial_\nu I-\Lambda_t(\gamma I)\) to the polynomial Taylor approximation in angle of \(e^{-ik\omega\cdot x}\). Here \(\Lambda_t\) is the exterior outgoing Dirichlet-to-Neumann map. This formula allows arbitrary smooth trial functions. Bound the incident truncation and its spatial derivatives through order three on the containing ball; a fixed enlargement of \(A\) absorbs losses polynomial in \(L\). Local boundary estimates give a uniform sup bound on the resulting conormal error. Integrating \(h_t|q_{t,d}|\) gives \(\sqrt{VW}\).

For every spherical polynomial \(P\) of degree at most \(L\), \(\|P\|_{S^{n-1},\infty}\le B^L\|P\|_{\mathrm{cap},\infty}\) with \(B\) depending only on the cap. On a great circle through its center and a chosen target, multiply the restricted trigonometric polynomial by \(e^{iL\theta}\). Interpolate the resulting degree-\(2L\) ordinary polynomial at \(2L+1\) equally spaced points on a fixed short arc inside the cap. Node distances on the unit circle are bounded below by a constant times \(|i-j|/L\), and numerator factors are bounded by two. The Lagrange formula and \(\sum_j[j!(2L-j)!]^{-1}=2^{2L}/(2L)!\) give the asserted exponential factor. The calibration functional on this finite-dimensional real space of complex polynomials consequently has norm at most \(CB^L\) in the cap norm. Hahn–Banach and measure representation give a complex measure on the cap representing the real reading. Its four positive real and imaginary parts can each be replaced by a finite point quadrature for every polynomial moment through degree \(L\) by finite-dimensional convexity. This costs at most a fixed factor in total variation. The resulting real linear combination \(A_L\) of complex point readings has \(\|A_L\|\le C B^L\), agrees with \({\cal A}_0\) on \(P_L\), and satisfies
\[
 |A_L(\Delta F)-{\cal A}_0(\Delta F)|\le C\sqrt{VW}\,(AB)^L/L!.
\]

Given any lower target volume \(0<v<1\), choose \(L\) with \((AB)^L/L!\le c_1 v^p\) for a sufficiently small chart constant. Then \(A_L(\Delta F)\ge c W\) for *every* ordered perturbation of the calibrated base with \(V\ge v\). No unknown input enters the quadrature choice. The degree required is \(O(1+\log(1/v)/\log(2+\log(1/v)))\) as \(v\downarrow0\). In particular for every \(\delta>0\),
\[
 \|\Delta F\|_{C(\mathrm{cap})}\ \ge\ c_\delta V^{2p+1+\delta}.
\]
Indeed take \(v=V\) in the preceding existence bound, and use \(B^L=O_\delta(V^{-\delta})\). The sup uses the whole aperture; the finite design for a specified resolution uses the predetermined \(v\). An unknown bootstrap value of \(V\) is unnecessary.

When \(p=0\), a **single fixed finite receiver** on the aperture works at every resolution. In this case it can even be calibrated at \(D_*\) for every ordered pair in the neighborhood (for the fixed \(k,d\)). To check this, replacing \(F_0\) in the calibration by \(F_*\) costs at most \(\|F_0-F_*\|_2 C\sqrt{VW}\), which is a small multiple of \(W\) since \(W\ge cV\). The zeroth-order property holds, for example, for each fixed smooth three-dimensional wall throughout a sufficiently low positive frequency band, by its static positive equilibrium conormal. The constructor may depend on the illumination and the reference.

**What worked.** Boundary unique continuation controls how much newly added material can stay in a weakly illuminated part of the wall. The signed Hadamard identity converts that control into a power of displaced volume with constants uniform over an infinite-dimensional neighborhood. Angular analyticity allows a receiver on an arbitrarily prescribed open aperture at a specified volume resolution.

**Where the estimate stops.** The signed speed and the volume identity need the two graphs to be ordered. No control is asserted for corrugations crossing the reference wall or for topological changes. The constants, derivative order and local chart radius have not been computed for a general reference. The one-frequency estimate assumes the stated graph regularity near a smooth reference. For unrestricted signed changes even near a smooth reference, finite receivers can have exact aliases.
