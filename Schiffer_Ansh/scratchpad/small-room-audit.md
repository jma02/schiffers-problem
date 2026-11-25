# Separated sound-soft rooms, uniform constants and an all-dimensional capacity version

Use one prescribed plane wave at one prescribed positive frequency. A room may contain any finite admissible configuration. All constants below are uniform in the number of occupied rooms and in the contents of each room. Obstacles and rivals have the standard smooth one-sided wall and connected exterior. The Dirichlet space arguments tolerate Lipschitz walls wherever zero boundary values hold continuously. No claim about arbitrary unregularized rough sets is needed.

## 1. Audit of the physical separation theorem

I checked [the equal-room argument and its explicit 3D version](soft-separated-small-solids.md). The local variational complement is the outgoing scatterer difference on one fixed free annulus. Coercivity on the full outer ball at small scaled frequency implies the same bound on every closed subspace with internal zeros. Testing against arbitrary regular local data followed by the Green formula thus gives the asserted absolute off-diagonal estimates. All product operators use the maximum norm, so the row sum suffices without counting rooms.

In the explicit three-dimensional proof, with \(b^2=4\pi a\), the linear cutoff has
\[
 \|\nabla\chi\|_2^2/b^2=7/3,\qquad
 \|\chi\|_2^2/(a^2b^2)\le8/3,\qquad
 \sup_x\|\chi/|x-\cdot|\|_2^2/b^2\le2 .
\]
The last inequality follows by replacing its support by the centered ball of radius \(2a\) in the integral of the decreasing function \(|x-y|^{-2}\). The three bounds justify all factors 2 in the cutoff estimate on scalar tests. From the weak Hessian bound on \(g=(e^{ikr}-1)/(4\pi r)\), the source-side first-derivative terms in units of \(Sp^2\) are \(1\) (cutoff differentiation), \(2p/3\) (radial second derivative), and \(1\) (the \(1/r\) part). Taking three coordinates gives \(\sqrt3(2+2p/3)\). The second cutoff gives \(4p+12p^2\).

The two ordered row constraints imply \(D_{ij}\ge256\max(a_i,a_j)\), even for widely varying radii. Consequently \(k a_s+a_s/r\le1/32+2/256<1\) for points on either receiving or sending test support, and the scaled mixed Hessian factor \(a_ia_j(k^2+3k/r+3/r^2)\) is less than one there. A sending test for the kernel costs \(8a_j/D_{ij}\) after dividing each charge norm by its own \(b_j\). Receiving differentiation contributes \(8\sqrt3 a_j/D_{ij}\); testing again costs \(16(1+\sqrt3)a_j/D_{ij}<44a_j/D_{ij}\). The total preconditioned perturbation bound is \(0.30859375\), and the charge size is \(2(1+1/32)/(1-0.30859375)<3\).

For \(x\) outside every enlarged ball use the ordinary Euclidean nearest center \(i\). Its own ratio is at most \(1/64\), and every other distance satisfies \(|x-c_j|\ge D_{ij}/2\), independent of the radii. The scattered modulus is at most \(24(1/64+2/256)=9/16\). The complement of the enlarged closed balls is connected, and reaching a rival wall for the first time from there would contradict the continuous zero trace. If two solids differ, one of the open sets \(E_s\setminus\bar G\), where \(G\) is the unbounded common exterior, contains a nonempty component. It lies in one closed enlarged ball. The corresponding total field vanishes on the whole boundary of this component by the original soft condition and equality on approach from \(G\). Real truncations give an \(H^1_0\) eigenfunction, contradicting \(64ka_i\le2<\pi\). This argument handles possible cavities of the union of the two solids and places no connectedness hypothesis on the rival solid.

**What worked.** Both the interaction estimate and the first-contact enclosure avoid summing errors proportional to the number of rooms. The numerical inequalities have strict margins. **Limit.** These checks establish the claims for admissible obstacles. An arbitrary compact screen or fractal closure would require its own rule for traces at exceptional points.

## 2. Physical row sums with unequal radii in dimensions three and higher

For \(n\ge3\), put \(s=(n-1)/2\). There are dimensional constants \(\epsilon,\kappa>0\) such that
\[
 k\max_i a_i\le\kappa,\qquad
 \max_i\sum_{j\ne i}(a_j/D_{ij})^s\le\epsilon
\]
imply the same unrestricted-rival conclusion. The equal-radius proof uses rescaled \(H^1(B_4)\) norms in *individual* rooms. To retain uniformity for unequal radii, bound a receiving Cartesian derivative by a relative factor \(C(k+1/r)\), and multiply by the receiving radius. Indeed, in the sender's rescaled variables at distance \(R\ge 5\), the Green kernel (including its fixed sender normal derivative) is bounded by \(CR^{-s}\). Each additional spatial derivative costs \(C(p+1/R)\) in this bound, by the small- and large-argument Hankel derivative formulas, with \(p=ka_j\). Thus in physical units a receiver-scaled derivative costs at most \(C(ka_i+a_i/D_{ij})\) times \((a_j/D_{ij})^s\). Both quantities in parentheses are bounded by the hypotheses. Pairwise separation follows from the two ordered rows. The \(H^1(B_4)\) rescaled interaction norm therefore has row sum \(C\epsilon\) independently of radius ratios. The nearest-center estimate and a discrepancy confined to one ball \(B_{Ta_i}\) finish the proof with a fixed dimensional \(T\) and \(kTa_i<j_{n/2-1,1}\).

**What worked.** Differentiating the physical far kernel at the receiver retains its true small parameters \(ka_i\) and \(a_i/D_{ij}\). **What went wrong with direct radius substitution.** A coarse uniform bound on derivatives solely in the sender's variables introduces the uncontrolled ratio \(a_i/a_j\).

## 3. Electrical separation with capacity weights in every dimension

In units \(k=1\), assume \(K_i\subset B_{1/16}(c_i)\), \(D_{ij}=|c_i-c_j|\ge2\). Write \(q_i\) for the inhomogeneous \(H^1(\mathbb R^n)\) capacity of the closure of room contents, not the capacity of the room ball. For \(n\ge2\), there exists \(\delta_n>0\) such that
\[
 \max_i q_i+\max_i\sum_{j\ne i}q_j(1+D_{ij})^{-(n-1)/2}\le\delta_n
 \quad\Longrightarrow\quad\hbox{uniqueness against every admissible rival.}
\]
At general \(k\), use \(kK_i\), electrically scaled center distances, and \(k\) times each room radius. Empty rooms can be removed.

Take a capacitary trial equal to one near \(K_i\) and of \(H^1\) norm at most \(\sqrt{2q_i}\). Multiplying by a translated fixed cutoff equal to one on \(B_{1/12}\), supported in \(B_{1/4}\), gives a trial \(\chi_i\) of norm at most \(C_n\sqrt{q_i}\). Consequently on the charge space \(X_i\), the \(H^{-1}\)-closure of smooth wall densities, testing \(f\) near the room costs \(C_n\sqrt{q_i}\|f\|_{C^1(B_{1/4})}\). The Yukawa form is the \(H^{-1}\) inner product, and the decomposition \(R^+=Y+A+B\) of the free outgoing resolvent in [the single-cluster proof](capacity-all-dimensions.md) gives \(\|A\|_{H^{-1}\to H^1}\le1/3\) and an everywhere bounded \(C^2\) kernel for \(B\). Two localized tests therefore bound the self perturbation by \(1/3+C_nq_i\).

Write \(S=\max_i\|\sigma_i\|_{H^{-1}}/\sqrt{q_i}\). On a pair of cutoff supports, all mixed source and target kernel derivatives through one in each variable are bounded by \(C_n(1+D_{ij})^{-s}\), \(s=(n-1)/2\). This follows from the large-distance Helmholtz kernel bounds and the distance \(3/2\) between the two supports at smallest spacing. Testing at the source gives the incident \(C^1\) norm \(C_n q_j S(1+D_{ij})^{-s}\) on the receiver. Testing at the receiver and dividing out \(\sqrt{q_i}\) introduces only a dimensional factor. The plane wave supplies a normalized forcing bounded by \(C_n\). Choosing \(\delta_n\) small enough now inverts the full system with \(S\le C'_n\). The resulting finite sum of outgoing potentials has the physical zero traces.

For \(x\notin\bigcup B_{1/2}(c_i)\), the distance to every cutoff support is at least \(1/4\). One sending test bounds the full scattered modulus by \(C''_n\sum_jq_j(1+|x-c_j|)^{-s}\). The nearest-center bound majorizes this sum by \(\max q_i+2^s\max_i\sum_{j\ne i}q_j(1+D_{ij})^{-s}\). After further decreasing \(\delta_n\) the true total field is nonzero on the connected exterior of the pairwise separated closed half-unit balls. Each discrepancy is confined to one such ball, whose first Dirichlet eigenvalue is \(4j_{n/2-1,1}^2>1\).

**What worked.** Two localized energy tests leave a full factor of the sender's actual capacity, including the logarithmic smallness available in dimension two. Electrically large overall span and unbounded total capacity are allowed. **Limit.** The assumption \(kD_{ij}\ge2\) supplies a fixed regularity scale for the two kernel tests. The physical-distance criterion in Experiment 2 is preferable for configurations much smaller than a wavelength with arbitrarily many centers.
