# How fast the largest pressure channels must move for two soft walls to return one wave

Consider a smooth path of nested sound-soft obstacles increasing outward at fixed \(k\), or a positive volume-penalty interpolation of the same endpoints. Use the free-identity unitary scattering matrix \(S(t)\), with the increasing *clockwise* generator \(G(t)=iS(t)^*S'(t)\succeq0\). Assume \(S\) is continuously differentiable with smoothing derivative in the angular variables, and \(\int \operatorname{tr}G<\infty\). A positive volume penalty on a half-open parameter interval is also allowed when the scattering matrix has its norm limit at the endpoint. Write \(\|G\|_{(q)}=\sum_{i=1}^q\lambda_i(G)\) for the sum of the \(q\) largest eigenvalues.

## 1. A direct operator-norm obstruction to one returning plane wave

A physical plane-wave equality at the two endpoints forces
\[
             \int\|G(t)\|_{\rm op}\,dt\ \ge 2\pi .                         \tag{1}
\]
For a smoothly expanding true wall in dimension three use unnormalized Herglotz inputs \(I_g=\int g(d)e^{ikd\cdot x}\,d\omega(d)\), \(S=I+(ik/2\pi)F\), and \(Q_t g=\partial_\nu U_t[I_g]\). For outward normal velocity \(h_t\) one has
\[
     G(t)=\frac{k}{8\pi^2} Q_t^*h_t Q_t .
\]
Indeed the derivative total wave is outgoing with wall value \(-h_t Q_tg\). The Green pairing with the undeformed total on the wall is \(\int h_t|Q_tg|^2\); its outer flux is \(2ik(2\pi/k)^2\langle S'g,Sg\rangle\), with the inner product linear in its first argument. On any open patch of strictly outward velocity the pressure of a nonzero angular distribution consisting of atoms and smooth density cannot vanish identically, by Cauchy uniqueness and its nonzero incoming amplitude. For a positive volume penalty use the corresponding volume norm from the same Green identity. A proper monotone path has an interval of strict motion.

If the left side of (1) is less than \(2\pi\), choose a middle time \(t_m\) splitting the operator-norm length in half. Then \(V(t)=S(t_m)^*S(t)\) avoids \(-I\) throughout. Indeed the closed unit sphere in a complex Hilbert space with its real spherical metric has distance \(\arccos\Re\langle x,y\rangle\); following \(V(t)g\) with \(\|g\|=1\) gives the uniform positive lower bound for \(\|(I+V(t))g\|\). The Cayley operator \(B=-i(I-V)(I+V)^{-1}\) is smoothing with
\[
 \langle B'y,y\rangle=2\langle G(t)g_t,g_t\rangle,\qquad
                 g_t=(I+V)^{-1}y .
\]
On a returning Dirac input \(\delta_d\), take \(y=(I+V(0))\delta_d=(I+V(1))\delta_d\). All inverses here are \(I/2\) plus smoothing. Thus \(y=2\delta_d+\text{smooth}\), \(g_t=\delta_d+\text{smooth}\); the smoothed quadratic forms extend continuously to these distributions by pairing smooth tests. Differentiation gives a strictly positive integrated difference, whereas \(B(1)y=B(0)y\) directly from the returning column. This proves (1).

For a three-dimensional concentric spherical path the operator norm of \(G\) is exactly \(2k\) per unit radial speed. The monopole has that speed and every higher mode has no larger speed by the positive spherical Hankel square polynomial. Two radii separated by \(\pi/k\) return the same monopole Herglotz wave. This gives equality in the general returning-input length estimate, with the incident angular distribution changed from a plane wave to that monopole. For the plane wave the higher modes prevent that example from returning.

## 2. A bound on each sum of largest pressure channels

Let \(V=S(0)^*S\), and let \(J(\theta)\) be the total clockwise crossing multiplicity of \(e^{-i\theta}\), \(0<\theta<2\pi\), by \(V(t)\). Select regular cuts outside the endpoint spectrum. Suppose \(J(\theta)\ge m\) for such cuts arbitrarily close to \(2\pi\). Then
\[
                 \int\|G(t)\|_{(q)}\,dt\ \ge\ 2\pi q,\qquad 1\le q\le m.    \tag{2}
\]
For the plane-wave collision the existing two-distribution argument gives \(m=2\), using the returning Dirac and its time reverse, whose only point atom is at the opposite angle. For the positive volume-penalty path, the stronger relative standing-index theorem gives \(m=N_{D\setminus K}^{\le}(k^2)\), hence at least three per connected full shell component of an equal-data pair. These dependencies are proved in the project's \(\texttt{nested-one-wave-finite-jet-and-phase.md}\) and \(\texttt{soft-nested-relative-phase-index.md}\). The derivative functional in (2) differs from the total determinant-phase budget by omitting all but \(q\) channels, no matter how many small pressure eigenvalues there are.

To verify (2) first work with finite matrices, \(V(0)=I\). The clockwise eigenphases admit absolutely continuous nondecreasing lifts starting at zero; locally diagonalize a logarithm away from a spectral cut. At a differentiability point the velocities in a repeated cluster are the eigenvalues of the compression of \(G\) to that spectral subspace. Any selected \(r\) lifted branches therefore have total velocity at most \(\|G\|_{(r)}\). If there are at least \(q\) cut crossings, allocate \(q\) of them to their branches. A branch accounting for \(b\ge1\) crossings ends at phase at least \(\theta+2\pi(b-1)\ge b\theta\). There are at most \(q\) selected branches. Their total gain proves the lower bound \(q\theta\) for the left side of (2).

For compact trace-class generators compress \(G(t)\) by an increasing family of finite-rank projections \(P_N\to I\) strongly, and solve \(V_N'=-iV_N P_NGP_N,\ V_N(0)=I\). The integral of \(\|G-P_NGP_N\|\) tends to zero by dominated convergence, so \(V_N\to V\) uniformly in norm by the unitary variation-of-constants formula. A regular cut stays out of the endpoint spectrum along the straight interpolation of the generators for large \(N\). Its oriented spectral flow is therefore unchanged. Equivalently partition the path into finitely many norm neighborhoods admitting finite-dimensional spectral projections onto short arcs around the cut, then use the rank changes at the common subdivision points. At every finite stage positivity makes the oriented count the unsigned crossing count, assigning crossings by nondecreasing lifts; no negative crossings can cancel. Finite-dimensional variational comparison gives \(\|P_NGP_N\|_{(q)}\le\|G\|_{(q)}\). First use the finite argument at this fixed cut, then let \(\theta\uparrow2\pi\).

As a related positive-eigenphase check, choose \(q\) arbitrary ending eigenphases in finite dimension and integrate their velocities; the sum of the \(q\) largest *lifted* phases is bounded by the left side of (2). The sum of principal phases without tracking windings is generally smaller. For a single outer sphere of increasing radius, fixed partial-wave order diagonalizes the entire path and orders the velocities. Consequently the largest lifted phase attains the operator-norm length, and ordered partial sums of lifted phases attain their respective speed sums.

**What worked.** Positive shape motion makes all angular incident channels move in the same phase direction. Following only the necessary channels and using the operator-norm or Ky Fan metric gives a spectral cost invisible in the sum of all weak channels. The proof uses the fixed plane measurement for the return and forward operators of model interpolations for the certificate. **Where it stops.** A relative phase cut already constrains the shell Dirichlet count even for geometry pairs with unequal columns. The new speed inequalities supply a way to exclude candidates using model pressure bounds along a path; they do not imply that every nested pair is distinguished independently of its size. The equality example changes the incident wave and supplies no physical plane-wave ambiguity.
