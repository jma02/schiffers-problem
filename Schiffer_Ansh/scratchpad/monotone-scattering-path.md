# A strict single-column phase bound for outward sound-soft deformations

Fix \(k>0\) and one incident direction \(d\) in \(\mathbb R^N,\ N\ge2\). Suppose \(D_t,\ 0\le t\le1\), is a smooth nested path of bounded smooth sound-soft obstacles with connected exteriors. Write \(\Gamma_t=\partial D_t\), \(h_t\) for the outward normal velocity, \(u_t\) for the total field, and \(q_t=\partial_\nu u_t\) on the moving wall. Suppose \(h_t\ge0\) and is strictly positive on some open patch at each \(t\). Write \(F_t(\omega,d)\) for the single physical far-field column, normalized by \(u_t^s(r\omega)=r^{-(N-1)/2}e^{ikr}(F_t(\omega,d)+O(r^{-1}))\), using usual surface measure on the unit sphere. Then equality of the endpoint columns requires
\[
 \boxed{\quad
 L_d:=2k\int_0^1
     \frac{\|\partial_t F_t(\cdot,d)\|^2_{L^2(S^{N-1})}}
          {\int_{\Gamma_t}h_t|q_t|^2\,dS}\,dt\ >\ 2\pi .
 \quad} \tag{1}
\]
In particular \(L_d\le2\pi\) rules out equality even if \(k^2\) is a multiple Dirichlet eigenvalue of the shell between the two fixed endpoints. The quantity is invariant under increasing reparametrizations of the shape path. Its evaluation requires the forward solutions of proposed shapes on the path, not measurements at additional incoming directions or frequencies.

## Experiment 1. The signed flux and area of a single column

Smooth shape dependence follows by pulling the exterior Dirichlet problem back to a fixed truncated space, using the exact outgoing DtN operator on a containing sphere, and differentiating the invertible variational problem. The Eulerian derivative of the physical field is outgoing with wall trace \(-h_tq_t\), since the incident field is fixed. Both \(b_t^{\rm en}:=(2k)^{-1}\int h_t|q_t|^2\) and \(\|\partial_tF_t\|_2^2\) are strictly positive. An open patch with zero \(q_t\) would give zero Cauchy data, contradicting the plane-wave asymptotics. A zero shape-derivative far field would by Rellich force zero trace \(h_tq_t\).

For a smooth incident Herglotz density \(g\), the outgoing coefficient of its total field is \(B_t=C_Ng+F_tg\), where \(F_tg\) denotes the integral operator applied to \(g\) and
\[
 C_N=(2\pi/k)^{(N-1)/2}e^{-i\pi(N-1)/4}.
\]
The angular stationary phase at \(d=\omega\) yields this outgoing coefficient of the incident wave, and at \(d=-\omega\) gives its incoming coefficient. Green's identity for the total Herglotz field and its outgoing shape derivative gives
\[
 2ik\langle B_t,\dot B_t\rangle
     =\int_{\Gamma_t}h_t|\partial_\nu u_{t,g}|^2\,dS.
\]
Here the inner product is antilinear in the first argument. The wall contributes \(-h_t|\partial_\nu u_{t,g}|^2\) to the Wronskian flux oriented outward from the exterior domain. At infinity the incoming part paired with the outgoing derivative cancels between the two terms; the two outgoing coefficients contribute \(2ik\langle B_t,\dot B_t\rangle\). Smooth densities approximating the point mass \(\delta_d\) give the same identity with the pairing between a distribution and a smooth function: the angular far-field kernel, its shape derivative, and the physical wall currents are smooth in the incident direction on the compact path. In particular
\[
 b_t^{\rm en}
   =-\Im\langle C_N\delta_d+F_t(\cdot,d),\partial_tF_t(\cdot,d)\rangle .
\]
If the two endpoint columns agree, set \(z(t)=F_t(\cdot,d)-F_0(\cdot,d)\). The distributional term and the constant \(F_0\) term integrate to zero. Consequently
\[
 E:=\int_0^1 b_t^{\rm en}\,dt
        =-\Im\int_0^1\langle z,\dot z\rangle\,dt>0.
\]
The regular curve \(z\) is closed in the complex Hilbert space \(L^2(S^{N-1})\). Parameterize it by \(ds/dt=\|\dot z\|^2/b_t^{\rm en}>0\); its parameter interval now has length \(L_d\), and \(\int_0^{L_d}\|z_s\|^2\,ds=E\). Subtract the mean of \(z\), which does not change the area. The periodic Wirtinger inequality gives
\[
 E\le \frac{L_d}{2\pi}\int_0^{L_d}\|z_s\|^2\,ds
     =\frac{L_d}{2\pi}E .
\]
Equivalently, expand the mean-zero function in its Hilbert-valued periodic Fourier series: each mode \(m\ne0\) contributes a multiple of \(-m\) to the signed area and of \(m^2\) to the energy. Equality forces only \(m=-1\), fixing the orientation.

At \(L_d=2\pi\) this would give \(z=(e^{-is}-1)v\) for one nonzero fixed far-field amplitude \(v\). Let \(W\) be the corresponding outgoing field in the initial exterior, obtained by dividing the initial shape derivative field by the nonzero scalar \(-i\,ds/dt|_0\). Rellich and nesting give \(u_t=u_0+(e^{-is}-1)W\) in the entire exterior of \(D_t\). On \(\Gamma_t\) inside the initial exterior this implies \(|u_0-W|^2=|W|^2\). The moving patches sweep an open subset of that exterior by positive normal velocity. The two sides are real analytic throughout the connected initial exterior, so the identity extends to infinity. This is impossible because the incident wave has modulus one and the two scattered fields decay. This proves the strict inequality in (1).

**What worked.** The positive Hadamard form at each intermediate obstacle becomes the signed area enclosed by a single far-field column if that column returns. The strict inequality uses the spatial Helmholtz fields as well as the unitary flow. **What failed.** Instantaneous positivity alone does not sign the difference of two endpoint forward amplitudes, since a unitary scattering channel can complete an entire turn.

For endpoints whose columns need not agree, there is an actual signed forward-pairing estimate. Put \(\Delta F=F_1(\cdot,d)-F_0(\cdot,d)\) and \(E=\int_0^1 b_t^{\rm en}\,dt\). Then
\[
 -\Im\left[\overline{C_N}\Delta F(d)
       +\langle F_0(\cdot,d),\Delta F\rangle_{L^2(S^{N-1})}\right]
                         > (1-L_d/\pi)E. \tag{2}
\]
In particular this endpoint scalar is strictly positive if \(L_d\le\pi\). To see this, keep the parametrization and reflect the open curve \(z\) onto a second interval by setting \(z(s+L_d)=\Delta F-z(s)\), \(0\le s\le L_d\). The new closed periodic curve has twice the kinetic energy, and twice the signed area because the extra linear term has integral \(-\langle\Delta F,\Delta F\rangle\), which is real. The same periodic Fourier bound yields \(-\Im\int_0^{L_d}\langle z,z_s\rangle\le (L_d/\pi)E\). Subtract this from the integrated flux identity to get (2). Equality in this upper area bound would force the original path to be a circular arc \(z=(e^{-i\pi s/L_d}-1)v\). The same trace identity and real analytic continuation used above rule this out. The pairing in (2) uses the pure forward observation and the ordinary \(L^2\) pairing of just the two observed columns.

## Experiment 2. A direction-independent test and an exactly resonant calibration

Let \(P_t\) be the outgoing exterior Dirichlet-to-far-field map on \(\Gamma_t\). Its extension from \(L^2(\Gamma_t)\) to \(L^2(S^{N-1})\) is bounded on smooth boundaries: equivalently, the far coefficients are obtained by integration against the smooth normal traces of the adjoint total plane waves. Since \(\partial_tF_t=P_t(-h_tq_t)\),
\[
 L_d\le2k\int_0^1\|P_t\sqrt{h_t}\|_{L^2(\Gamma_t)\to L^2(S^{N-1})}^2\,dt .
\]
If this last quantity is at most \(2\pi\), all individual plane-wave directions distinguish the endpoints. A smooth outward path is required; a change of topology or two arbitrary nonnested obstacles need separate arguments.

To see why retaining the single direction can be strictly better, take concentric expanding spheres of radius \(r\) in three dimensions. The scattering operator \(S=I+C_3^{-1}F\) acts on spherical harmonics of degree \(\ell\) by the unit scalar \(-\overline{h_\ell^{(1)}(kr)}/h_\ell^{(1)}(kr)\); this follows by decomposing the incident regular wave as half the incoming and outgoing waves. The magnitude of its negative phase velocity per unit radius is
\[
 v_\ell(r)=\frac{2k}{(kr)^2|h_\ell^{(1)}(kr)|^2}
\]
by the spherical Wronskian. These velocities decrease with \(\ell\), since the modulus of \(H_{\ell+1/2}^{(1)}(x)\) strictly increases with order at fixed positive \(x\), by Nicholson's positive integral. For a point incidence the weight of each degree of its spherical-harmonic projections is \((2\ell+1)/(4\pi)\) by the addition theorem. Thus its integrand per radius in (1) is
\[
 R_d(r)=\frac{\sum_{\ell\ge0}(2\ell+1)v_\ell(r)^2}
              {\sum_{\ell\ge0}(2\ell+1)v_\ell(r)}.
\]
The sums converge by the large-order Hankel estimates, and the value is independent of \(d\). In particular, the unitary generator's operator norm \(v_0=2k\) overestimates \(R_d\).

Write \(y=(kr)^{-2}\). The first three scaled velocities \(v_\ell/(2k)\) are \(1,\ (1+y)^{-1},\ (1+3y+9y^2)^{-1}\). For \(kr\ge2\),
\[
 \frac{5v_2(v_1-v_2)}{v_0(v_0-v_1)}
        =\frac{5(2+9y)}{(1+3y+9y^2)^2}>1.
\]
All \(\ell\ge3\) also contribute on the low side of \(v_1\), proving \(R_d<v_1\). For any \(ka\ge2\) select \(b>a\) uniquely by
\[
            k(b-a)-\big(\arctan(kb)-\arctan(ka)\big)=\pi .
\]
Then \(\int_a^b v_1(r)\,dr=2\pi\): the degree-one channels return exactly and \(k^2\) is a shell eigenvalue of multiplicity at least three. Meanwhile \(\int_a^b R_d\,dr<2\pi\), and the full operator-norm length \(2k(b-a)>2\pi\). Thus the direction-specific criterion distinguishes the pure plane wave in a genuinely resonant shell at which a smooth Herglotz incidence in degree one gives identical endpoints. [Nicholson integral](https://dlmf.nist.gov/10.9.E30) and [spherical Hankel functions](https://dlmf.nist.gov/10.49)

The strict margin \(L_d<2\pi\) in this calibration persists for sufficiently small smooth perturbations of the whole expanding path that preserve nesting. Shape dependence of the fields and their first shape derivatives, continuity of the boundary integral under change of surface coordinates, and positivity of the denominator give this by compactness of the path and incident sphere. Hence nearby nonspherical endpoint pairs satisfy the same pure-wave exclusion uniformly in \(d\).

**What worked.** A full turn of an actual physical spherical scattering channel shows why an unrestricted global operator sign would fail. Weighting the angular velocities by the prescribed singular plane-wave incidence proves that the complete column cannot return in this example. **Limitation.** A path for which \(L_d>2\pi\) can still distinguish its endpoints. The bound supplies no general exclusion for large accumulated phase.

## Experiment 3. Exact counterexample to a global forward-pairing sign for a pure incident wave

Take \(k=1,\ a=15,\ b=18\) and the concentric three-dimensional spheres. Divide the left side of (2) by \(|C_3|^2/(4\pi)>0\). By the diagonal scattering calculation the resulting scalar is
\[
      \sum_{\ell\ge0}(2\ell+1)\sin\left(\int_a^b v_\ell(r)\,dr\right).
\]
It belongs to **\((-6.850,-6.848)\)**, by the companion exact-rational certificate \(\mathrm{forward\_sign\_check.py}\). For reproduction, write
\[
 h_\ell^{(1)}(x)=(-i)^{\ell+1}\frac{e^{ix}}x p_\ell(x),\quad
 p_\ell(x)=\sum_{j=0}^{\ell}
       \frac{(\ell+j)!}{j!(\ell-j)!}\left(\frac{i}{2x}\right)^j .
\]
Each summand is \(-(2\ell+1)\Im(e^{-6i}\overline z/z)\) with \(z=p_\ell(18)\overline{p_\ell(15)}\). For \(0\le\ell\le48\) the complex ratios are exact in rational arithmetic, and Taylor's formula to order 70 encloses both \(\sin6,\cos6\) within \(6^{71}/71!\). The finite squared-Hankel expansion has positive coefficients with top coefficient \(((2\ell-1)!!)^2\), so the absolute tail starting at \(\ell=49\) is bounded by the sum of \(6(2\ell+1)18^{2\ell}/((2\ell-1)!!)^2\). Its ratio is at most \((2\ell+3)18^2/(2\ell+1)^3\) at the first omitted index and decreases thereafter. The script includes both finite Taylor error and the geometric majorant of the infinite tail. [Squared-Hankel expansion](https://dlmf.nist.gov/10.49.E18)

For \(b\) sufficiently close to \(15\), (2) gives a strictly positive scalar. Thus by continuity the same single-plane forward pairing is zero for some \(b\in(15,18)\). Yet throughout this entire interval the first Dirichlet shell eigenvalue is \(\pi^2/(b-15)^2>1\): its positive radial ground state is proportional to \(\sin(\pi(r-15)/(b-15))/r\). In particular no endpoint column collision is possible there. **What worked.** The concrete sign reversal occurs for the measured pure plane wave and for completely physical nested obstacles, even before the first shell resonance. **What failed.** A vanishing of this signed forward scalar, despite use of the whole outgoing column in its second term, does not imply equality of columns.

## Experiment 4. Angular order of contact at a true column collision

For a connected nested shell let \(M\) be the real dimension of its Dirichlet eigenspace at \(k^2\), and write \(\Delta(d)=F_1(\cdot,d)-F_0(\cdot,d)\). At a direction where \(\Delta(d)=0\),
\[
          \dim_{\mathbb R}\ker D_d\Delta\big|_{T_dS^{N-1}}
                        \le \lfloor M/2\rfloor-1.
\]
For any tangent \(v\) in this kernel the smaller obstacle's differentiated field is zero on both shell walls, by Rellich and differentiation with respect to the incident direction. For a real basis \(v_1,\ldots,v_s\) of such tangents the differentiated fields and the original one provide \(2(s+1)\) independent real eigenfunctions. A proposed real linear relation continues to the full smaller exterior, where its incident part is the real part of \((A+ik B\cdot x)e^{ikd\cdot x}\), \(B=\sum_j c_jv_j\) with complex coefficients. The scattered terms and their direction derivatives decay uniformly. If \(B\ne0\), choose a real unit ray \(\omega\) on which \(B\cdot\omega\ne0\) and \(d\cdot\omega\ne0\). An unbounded sequence of radii then makes the real part of the leading term grow linearly, a contradiction. Thus \(B=0\), and the oscillation along the incident ray forces \(A=0\). This proves the bound.

In particular for \(M=2\) or \(3\) the derivative is injective into the far-field Hilbert space, hence bounded below on the unit sphere of the finite-dimensional tangent space. Taylor expansion gives \(\|\Delta(d')\|\ge c\,\mathrm{dist}(d',d)\) locally. More generally, a zero of order \(p\) of the vector column difference on a regular great-circle parametrization costs at least \(2p\) real shell dimensions. The incident field differentiated to order \(j\) is \(e^{ikd\cdot x}\) times a polynomial whose leading homogeneous part is \((ik\,v\cdot x)^j\), so the same ray argument separates the successive leading degrees. **Limitation.** Directional perturbations affect the incidence, whereas the primary question prescribes a single fixed direction.
