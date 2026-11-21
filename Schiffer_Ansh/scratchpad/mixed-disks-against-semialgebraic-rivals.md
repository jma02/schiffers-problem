# Hard and componentwise mixed disk arrays against semialgebraic walls

The [algebraic-arc argument](disk-arrays-against-semialgebraic-rivals.md) extends to true disk arrays where each circle is independently soft, hard, or homogeneous constant Robin, and to rival \(C^2\) semialgebraic walls carrying independently the same kinds of componentwise conditions. The following checks concern arrays of at least two true disks. For a single true disk, the previously proved all-array comparison does not itself classify an arbitrary semialgebraic hard rival; that case requires the separate single-disk hard wall theorem in any use of this corollary.

## 1. Positive types of the derivative traces on every branch

Use \(P(z)=w_z(z,\zeta_*),Q(\zeta)=w_\zeta(z_*,\zeta)\). The [mixed derivative circle formula](all-mixed-disk-arrays.md) gives first-order type \(k\lambda(g)/2\) on at least one branch of each at a finite mark and at most that type on every branch. For constant Robin, hard and soft walls the loop-difference argument of [disk-array-schottky.md](disk-array-schottky.md), Experiment 2, upgrades the sharp type to every branch. Here is the needed quantitative check.

The native exterior loops give entire derivative differences of square-root logarithmic growth at infinity by the same outgoing Green kernel and its differentiated regular Bessel companion. Subtracting circle relations cancels the incident forcing also for mixed labels, since each relation is compared with itself around a pair of reflected loops. The extra \(J_i'\) and \(\beta_i=a_i\eta_i/(z-c_i)\) coefficients are the fixed rational functions of that circle. Compact history integrals against \(R,R_u,R_v\) cost at worst polynomial factors times \(\exp(C\sqrt T)\) near an inverted infinity, and are bounded at other finite pairs.

At a center, the full weighted Volterra kernel of the derivative equation on the ray \(S\le T\) has bound
\[
 C\big[T/S^2+T(T-S)/S^3\big]\exp(C\sqrt{(T-S)/S}) .
\]
After weighting by \(e^{\epsilon(S-T)}\) its integral tends to zero for **every** \(\epsilon>0\), exactly as for the positive target type. At infinity the reanchored kernel is bounded by
\[
 C\big[\delta+(T-S)/T^2+1/T\big]\exp(C\sqrt{\delta(T-S)}),
\]
where \(\delta=O(1/T_0)\) is the maximum opposite-anchor displacement on a terminal ray beyond \(T_0\). For every \(\epsilon>0\) choose \(T_0\) sufficiently large that its \(e^{-\epsilon(T-S)}\)-weighted norm is \(<1/2\). Hence subcritical differences transfer through the reflected loops in both directions, on all subsequent paths and one-turn approaches. Fixed-anchor changes for differences by the differentiated Goursat identity cost only polynomial factors times \(\exp(C\sqrt T)\). At ordinary finite pairs use bounded-kernel Gronwall. The same tree generation by reflected native loops proves subcriticality of every loop difference. Thus all branches and turns of \(P,Q\) at every finite mark have the same strictly positive type \(k\lambda(g)/2\). In particular this step does not require the physical scattered derivative itself to be small on all sheets at infinity; subcritical *differences* and its physical exterior square-root growth also give that stronger conclusion.

## 2. The variable slope on an algebraic arc

On the normalization of a genuine physical algebraic arc, away from poles and critical points of \(Z,W\), write \(\zeta=f(z)\). Its tangent derivative gives \(U_z+f'(z)U_\zeta=0\) for a soft wall. For a hard wall the conormal gives \(U_z-f'(z)U_\zeta=0\), since for the complex unit tangent \(T\), \(f'=\bar T/T\) along the physical arc. If the radial convention for the boundary normal is replaced by either unit normal \(n=\pm iT\), a constant Robin coefficient gives instead
\[
     U_z-f'(z)U_\zeta+b(z)U=0,\qquad
     b=\frac{\eta}{\pm iT}.
\]
On this arc \(1/T\) is a branch of \(\sqrt{f'}\). After a finite branched cover of the compact normalization, this is a meromorphic coefficient. The physical branch chooses the appropriate sign. On every finite unramified chart used in the mark argument, \(b\) is regular and bounded after excluding its finitely many poles. One may pull both coordinate projections to this compact cover once, retain the connected component of the physical germ, and exclude those poles in the access paths. Removing finitely many extra points does not affect accessibility; charts for the contraction-orbit comparisons can be chosen away from them.

Substitute (2) of the [mixed disk proof](all-mixed-disk-arrays.md) into these identities. On any given finite unramified chart the \(P\)-Volterra kernels are \(R_u+\sigma f'R_v+bR\), with bounded coefficients and an explicit leading coefficient one for \(P\). The \(Q\) coefficient \(\sigma f'\) never vanishes there; the reverse formula also has a bounded regular kernel. Consequently an isolated mark and an ordinary point cannot be paired, and at two paired isolated marks the exact type covariance is
\[
                  \lambda(f(z))=|f'(z)|\lambda(z).
\]
The proof is identical to Experiment 2 of the soft case: bounded kernels have no influence on the first logarithmic order of either variable, and a reverse estimate gives equality. It is unnecessary to use this relation where \(f'\) is zero, infinite, or where a coefficient has a pole.

The four-mark cross-ratio and Schwarzian argument for three or more disks, and the rank-one geometric progression argument for two disks, therefore force every such real-algebraic rival wall arc to be a generalized circle. Every \(C^2\) semialgebraic rival boundary component is a complete circle by continuity of its curvature on a finite decomposition into such arcs. The [mixed disk-array identification](all-mixed-disk-arrays.md) then recovers both the geometry and all the individual constants.

**What worked.** The endpoint estimates for constant Robin traces remain valid with an arbitrarily small positive exponential weight, which makes the monodromy differences invisible at first order. On a finite unramified arc a variable geometric slope costs only bounded analytic coefficients, and the normal orientation can be encoded on a finite square-root cover.

**Limits.** The abstract algebraic-arc test also works with an algebraic Robin coefficient once pulled to its finite cover, but identification against arrays with completely unspecified algebraic profile poles requires further work. The stated comparison uses the known class of componentwise *constant* impedances on the rival. Degree and geometry of its semialgebraic arcs are unrestricted.
