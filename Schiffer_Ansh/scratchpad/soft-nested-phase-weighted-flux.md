# A phase-sensitive positive-flux inequality on two soft walls

Suppose \(K\Subset D\) are strictly nested smooth three-dimensional soft obstacles with the same column for one prescribed \((k,d)\). Write \(S=D\setminus\bar K\), \(U\) for the smaller obstacle's total in \(S\), \(q_K,q_D\) for the physical complex conormal measures, and \(\mu_D\) for the outer conductor's Newtonian equilibrium measure of mass \(C_D\). Both outer-wall traces of the single-layer fields satisfy \(G_k*q_j=I=e^{ikd\cdot x}\) on \(\partial D\).

For \(y\in\bar D\) put \(dP_y(z)=N(z-y)d\mu_D(z)\). This is a positive probability measure, by the constant equilibrium potential. Set

\[
 s_D(k,d)=\max_{y\in\bar D}
 \left|\int_{\partial D} e^{ik(|z-y|-d\cdot(z-y))}\,dP_y(z)\right|.
\]

Then \(0<s_D<1\) for collision candidates and

\[
 k^2\int_S |U|\,dx\;\ge\;\|q_D\|_{\rm TV}+\|q_K\|_{\rm TV}
 \;\ge\; 2C_D/s_D . \tag{1}
\]

The first inequality is harmonic lifting with test trace approaching the conjugate sign of the shell conormal on both walls; see [the flux calculation](nested-soft-double-flux.md). For either physical source, pair its outer-wall representation with \(\bar I\,d\mu_D\). Exchanging integrations is valid even on the common wall by smooth single-layer integrability. The left side is \(C_D\); at each source point the resulting test has modulus at most \(s_D\). This proves (1) and positivity of \(s_D\) for every physical outer conductor.

Continuity in \(y\) follows by splitting the single-layer integral about its integrable diagonal. Equality in the triangle inequality would make the phase constant on each compact wall component, since the equilibrium measure has positive density everywhere. The delay itself would then be constant there by continuity. For positive delay the level is a smooth paraboloid with no compact component; a compact boundary hypersurface inside it would be relatively open and closed by invariance of domain. At zero delay the level is a ray. Thus the strict upper bound holds. For fixed \(D\), uniformly in \(d\) and \(y\), the Taylor expansion of the squared modulus, obtained by taking the cosine of the difference of two delays, gives

\[
 s_D(k,d)=1-\tfrac12 k^2\min_{y\in\bar D}
   \operatorname{Var}_{P_y}(|z-y|-d\cdot(z-y))+O_D(k^4).
\]

The minimum variance is positive even when directions vary, by the same level-surface argument and compactness.

There is also a pointwise positive-potential estimate throughout space:

\[
 N*(|q_D|+|q_K|)(z)\le k^2N*(|U|\mathbf1_S)(z).
\]

For \(z\notin\partial S\) take harmonic lifts with wall trace bounded by \(N(z-\cdot)\), choosing its phase to approximate the conjugate conormal sign. The harmonic lifts have modulus bounded by \(N(z-\cdot)\) since this kernel is superharmonic, including for a pole inside the shell (exhaust away from a shrinking ball there). Green's formula gives the inequality; continuity of the potentials extends it to the walls.

For the star-shaped buried candidate in [the fixed-frequency pressure test](nested-soft-double-flux.md), (1) gives \(|S|P_D(c)>8C_D^2/(k^2s_D^2)\). This coexists with the measured far-field lower bound and may replace it whenever larger. It uses only the specified outer geometry and one prescribed incident wave.

**What worked.** Multiplying by the actual incident phase retains strictly more than taking a Newtonian modulus in each equivalent-source comparison. The result bounds flux at every wavenumber even when the shell eigenvalue is high. **Where it stops.** The outer geometry enters the strict factor \(s_D\), and no universal deficit below one has been proved for arbitrary diameter and arbitrary geometry.
