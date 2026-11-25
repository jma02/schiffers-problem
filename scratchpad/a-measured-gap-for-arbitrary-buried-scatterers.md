# A measured gap for arbitrary buried scatterers and for one oblique incidence

Fix \(n\ge2\), \(0<b<R\), and \(0<k_-\le k_+<\infty\). The inner sound-soft scatterer \(K\) is an arbitrary compact variational obstacle in \(\bar B_b\) with connected exterior. The outer sound-soft solid \(O\) has connected exterior and satisfies \(\bar B_{R-\epsilon}\subset O\subset\bar B_{R+\epsilon}\). The balls are concentric. Neither a bound on trapping nor a common bound on the energy of the individual inner fields is assumed.

Write \(N_<\) for the number of Dirichlet eigenvalues of \(B_R\) **strictly** below \(k_+^2\), counting multiplicities. Choose \(p\) distinct prescribed directions, including antipodal choices. If \(2p>N_<\), there exist \(\epsilon,\gamma>0\) such that at every \(k\in[k_-,k_+]\)
\[
  \max_{s\le p}\|u^\infty_K(\cdot;k,d_s)-u^\infty_O(\cdot;k,d_s)\|_{L^2(S^{n-1})}
                                                     \ \ge\ \gamma .
  \tag{1}
\]
The constants can be uniform on any compact family of such direction tuples. In particular **one prescribed wave** gives a positive uniform data gap through the first ball dipole, and through a positive interval beyond it, against all buried compact scatterers. The width and gap depend on \(b/R\), the frequency band and the length scale. The assertion for all directions of that one wave is uniform. The extension above an endpoint uses compactness at the endpoint; the integer count itself jumps there.

There is also a single-wave consequence **on every compact positive frequency band, however high**. Suppose each inner obstacle has orthogonal symmetries about the common center that carry the prescribed direction \(d\) to at least \(p\) distinct directions uniformly separated on the sphere, \(2p>N_<\). Then its one measured column has distance at least a fixed \(\gamma>0\) from the single column of any sufficiently squeezed outer solid. No symmetry of the true or proposed outer wall is needed. In three dimensions this includes any buried obstacle of revolution about an axis through the center, when \(d\) stays a fixed positive angle from the unoriented axis. Handles, many components, strong trapping and degenerating geometry of the inner obstacle are all allowed. The squeeze and the gap here may depend on the frequency band and angular separation.

## Cancel the low modes before normalizing

Suppose widths and data differences tend to zero in (1). Extract \(k_j\to k\in[k_-,k_+]\) and limits of the directions. Squeezing implies convergence of the outer far fields to the full Dirichlet ball's fields at the limiting parameters. Indeed in a fixed truncation the obstacle spaces converge by the two inclusions: weak limits vanish in the ball, and every smooth test away from it is admissible eventually. Outgoing uniqueness for the ball, compact volume embedding and the fixed-sphere Gårding estimate give convergence of the exterior solutions on free annuli, hence of their far fields. [Proof of outer convergence](squeezed-spheres-and-buried-convex-solids.md)

For the \(j\)-th inner obstacle write \(U_{sj}=P_{sj}+w_{sj}\) for the total field, incident plane and outgoing field. Take real coefficients of Euclidean norm one, or equivalently complex \(c_{sj}\) of norm one, so that
\[
        V_j=\Re\sum_{s=1}^p c_{sj}U_{sj}
\]
is orthogonal in real \(L^2(B_R)\) to every ball Dirichlet mode strictly below \(k_+^2\). Use the zero extensions on the inner obstacle. These are only \(N_<\) homogeneous real equations on \(2p\) real unknowns. Extract \(c_{sj}\to c_s\), with norm one at the limit. Write \(P_c=\sum c_s e^{ikd_s\cdot x}\) and \(P=\Re P_c\). The complex sum \(P_c\) is nonzero by distinctness. Its real part can vanish for antipodal choices; those are treated below.

We record why normalizing this **real** combination is legitimate with no bound on the other quadratures. Use the outgoing convention \(w(r\omega)=r^{-(n-1)/2}e^{ikr}A(\omega)+o(r^{-(n-1)/2})\). The incoming spherical amplitude of \(\Re\sum c_{sj}w_{sj}\) is \(\tfrac12\overline{A_j(\omega)}\), where \(A_j=\sum c_{sj}w_{sj}^\infty\). Choose an entire Herglotz wave \(H_j=\int e^{ik_j\theta\cdot x}g_j(\theta)\,d\sigma(\theta)\) having that incoming amplitude. By stationary phase its incoming coefficient is \((2\pi/k_j)^{(n-1)/2}e^{i\pi(n-1)/4}g_j(-\omega)\), so \(g_j\) is a fixed bounded scalar multiple of a reflection and conjugation of \(A_j\), continuous in \(k_j>0\). The far fields for each individual scatterer are smooth. After subtracting \(H_j\) the scattered real combination is outgoing, by the far-zone expansion with its radial derivative or by spherical harmonics. Its outgoing amplitude is the outgoing coefficient \(\frac12 A_j\) minus the outgoing coefficient of \(H_j\). Thus
\[
              V_j=I_j+v_j^{\rm out},\qquad
              I_j=\Re\sum_s c_{sj} P_{sj}+H_j,
\]
with \(I_j\) uniformly bounded in every local smooth norm and converging to the corresponding incident-plus-Herglotz term for the real ball combination. The outgoing amplitudes converge in \(L^2\) as well. This uses only the measured amplitudes and linearity.

Set \(t_j=1/\max(1,\|V_j\|_{L^2(B_R)})\) and take a subsequence with \(t_j\to t\in[0,1]\). Testing with \(\chi^2t_jV_j\) for compact cutoffs in \(B_R\) gives local Caccioppoli bounds on the normalized zero extensions, uniformly for arbitrary inner obstacles. On a fixed sphere of radius \(s\) with \(b<s<R\), interior free Helmholtz estimates give smooth compactness of the normalized traces. Outside that sphere the outgoing remainder has these same total traces minus the traces of \(t_j I_j\); the incident terms are uniformly bounded in every smooth norm. Fixed-sphere exterior Dirichlet solvability gives uniform bounds on each fixed exterior annulus, including across \(\partial B_R\). Combined with the interior estimate these give a uniform \(H^1(B_R)\) bound. Extract a weak limit \(v\) and strong volume \(L^2(B_R)\) convergence.

The normalized fields converge smoothly on free annuli to \(t V_B=t\Re\sum_s c_s U_{B_R}(k,d_s)\) outside \(B_R\). Indeed the outgoing amplitude of the fixed-sphere limiting correction is determined by the limit of its far fields, which are known from the decomposition above. Rellich uniqueness identifies it with the correction for the indicated real ball combination. Alternatively every fixed angular harmonic of an outgoing correction is determined by its measured coefficient and outgoing radial Hankel function. Smooth convergence through the material-free sphere now gives \(v|_{\partial B_R}=0\) and bounded normal derivatives there.

Green's identity, using the variational Dirichlet condition on \(K_j\), gives
\[
 \int_{B_R}|\nabla(t_jV_j)|^2
   =k_j^2\int_{B_R}|t_j V_j|^2
       +\int_{\partial B_R}(t_jV_j)\,\partial_r(t_j V_j).
\]
This follows also by a cutoff tending to the characteristic of the ball in the material-free annulus. The boundary term tends to zero. The limit \(v|_{B_R}\in H^1_0(B_R)\) is orthogonal to all modes below \(k_+^2\). Lower semicontinuity and strong volume convergence therefore give
\[
 k_+^2\|v\|_{L^2(B_R)}^2
       \ \le\ \|\nabla v\|_{L^2(B_R)}^2
       \ \le\ k^2\|v\|_{L^2(B_R)}^2.
\]
Consequently the interior limit is zero or an actual ball eigenfunction at \(k^2=k_+^2\). Any such eigenfunction continues to the whole space and decays on real spheres at infinity. Indeed the finite-dimensional ball eigenspace consists of a finite sum of regular radial Bessel modes times spherical harmonics, each \(O(r^{-(n-1)/2})\). On the material-free collar this eigenfunction (or zero) agrees in value and conormal with \(tV_B\) on \(\partial B_R\). Uniqueness of the Cauchy continuation identifies the two on the whole exterior. If \(t>0\), its decay forces \(P=0\) since \(V_B=P+O(r^{-(n-1)/2})\) and the squared mean of a nonzero real trigonometric sum on expanding balls is positive. For directions distinct modulo sign this already contradicts \(\|c\|=1\).

For antipodal choices, \(P=0\) leaves \(V_B=\Re w_c\), where \(w_c\) is the outgoing scattered field for \(P_c\) on the sphere. A finite angular expansion of \(\Re w_c\) throughout the exterior forces \(w_c\) itself to have only finitely many angular degrees. In a real harmonic basis each higher coefficient would be an outgoing radial Hankel mode with identically zero real part on an interval, which forces its complex coefficient to vanish by real Bessel independence. On the ball wall \(P_c=-w_c\), so \(P_c\) has only finitely many angular degrees there. The regular radial Bessel factor at radius \(R\) is nonzero in every sufficiently high degree. Thus the entire \(P_c\) is a finite sum of regular spherical modes and itself decays at infinity, impossible for its nonzero finite exponential sum. This excludes \(t>0\) in every case. [Spherical radial modes at high order](https://dlmf.nist.gov/10.19)

When \(t=0\), the exterior limit is zero, and the interior eigenfunction also vanishes by its zero Cauchy data. Strong \(L^2(B_R)\) convergence to zero contradicts the unit normalized volume norm. The same contradiction works for sequences with \(k_j\le k_++o(1)\), keeping the very same orthogonality constraints. This proves the claimed positive extension after possibly reducing \(\epsilon,\gamma\). [Fixed-sphere normalization argument](full-screen-limit-at-the-ball-dipole.md)

For the one-wave symmetry statement, assume a sequence with vanishing single-column differences. The outer fields for that one column approach the sphere's. Rotate the inner obstacle's measured column by each chosen symmetry. Scattering covariance leaves the inner obstacle fixed, and rotational invariance leaves the comparison **ball** fixed. These \(p\) rotated inner columns therefore all approach the corresponding hard-ball columns. A subsequence of the direction tuples has distinct limiting directions by the separation assumption. The preceding contradiction applies. For an obstacle of revolution and oblique incidence the orbit is a latitude circle, from which any fixed finite number of directions uniformly separated modulo sign can be chosen when the incidence stays away from the axis.

## Any smooth reference solid of revolution

Let \(D\) be any bounded \(C^2\) domain with connected exterior, and fix a compact set \(E\Subset D\). The inner scatterer is any compact variational obstacle \(K\subset E\) with connected exterior. For the outer solid use the two inclusions \(\overline{D_{-\epsilon}}\subset O\subset\overline{D_{+\epsilon}}\), where the subscripts denote inward and outward distance offsets. On a compact positive frequency band, let \(N_{\le}\) count all Dirichlet eigenvalues of \(D\) up to and **including** \(k_+^2\), with multiplicity. For \(p\) directions distinct modulo sign, \(2p>N_{\le}\) implies the positive uniform gap (1). The gap is uniform on compact families of projectively distinct direction tuples. The reference can have handles. The actual outer wall may have arbitrary fine corrugations.

To see this, take two large concentric balls \(D\Subset B_s\Subset B_T\). Impose the \(N_{\le}\) orthogonality equations on \(D\), and normalize by the real combination's \(L^2(B_T)\) norm as before. Caccioppoli in \(B_T\), free estimates on \(\partial B_s\), and the outgoing solution from that sphere give weak \(H^1(B_T)\) and strong \(L^2(B_T)\) compactness. The zero-width exterior comparator is now the solid \(\overline D\). Its scattering convergence follows from the same two inclusions, density in the exterior Dirichlet space, and outgoing uniqueness. Rellich identifies the limiting field throughout its connected exterior. The inner obstacles stay a fixed distance from \(\partial D\), so the normalized fields converge smoothly in a neighborhood of that wall and their boundary values tend to zero. Green's identity on \(D\) and orthogonality give
\[
  \lambda_{N_{\le}+1}(D)\|v\|_{L^2(D)}^2
  \le \|\nabla v\|_{L^2(D)}^2
  \le k^2\|v\|_{L^2(D)}^2.
\]
The first eigenvalue here exceeds \(k_+^2\), forcing \(v=0\) on \(D\). Smooth convergence across its wall and unique continuation give a zero limit on the whole exterior. For \(t>0\) this would force the nonzero real incident trigonometric sum to decay at infinity. For \(t=0\) the volume norm on \(B_T\) must tend to both zero and one. This proves the gap.

In three dimensions let \(D\) be invariant under rotations about a line. Let each \(K\) have the same rotational symmetry, with no restriction on its meridional section, other than burial in \(E\) and connected exterior. **One oblique traveling wave distinguishes all such \(K\) from every sufficiently squeezed \(O\) on any compact positive frequency band, with a positive lower bound on the measured far-field difference.** Choose \(p\) as large as required on a latitude orbit of the incident direction, avoiding coincidence and antipodality. Rotations of the one inner column approximate the corresponding columns of \(D\) if the one-column gap could vanish. The preceding theorem contradicts this. The constants can be uniform for incidence bounded away from the axis. A fixed smooth solid torus about the axis is one possible reference. More generally, any group preserving \(D\) and the individual \(K\) and affording the requisite separated orbit gives the same conclusion. These arguments leave both the size of the gap and the permissible squeeze existential.
