# Two remote rigid pieces can make any fixed finite list arbitrarily hard to distinguish

Fix \(n\ge2\), \(k>0\), and distinct bounded admissible sound-soft primaries \(A_1,\ldots,A_N\) with connected exteriors. An empty primary is allowed. Given any separation \(R\) from a ball enclosing them, one can place two disjoint compact **real-analytic** sound-soft pieces wholly beyond that separation and use exactly the same two pieces in all the experiments. The combined exterior is connected in every experiment. Once their shapes and size have been chosen, the only moving parameter is their relative translation \(2h\). As \(h\downarrow0\), for every fixed finite \(m\),
\[
 \max_{i,j}\|F_{A_i\cup C_h}-F_{A_j\cup C_h}\|_
 {C^m(S^{n-1}_{\hat x}\times S^{n-1}_d)}
             \ \le\ C_m \exp(-c/\sqrt h).
\]
Here \(F(\hat x,d)\) is the complete complex scattering kernel at \(k\); constants can depend on the chosen scale, frequency, and list. Thus one opening gives any prescribed tolerance simultaneously at *all* incident and observation directions. Both pieces retain their individual positive reach, volume, and shape. The portion of every completed solid in the original observation ball is its unchanged primary. For nonempty primaries their pairwise filled Hausdorff distances can be kept exactly equal to the original distances.

The pieces may be placed beyond the maximum of the finitely many remote exclusion radii for the pairs. With that choice, for **every** \(h>0\) and every \(d\), the completed columns of any two distinct primaries are different. In particular the strictly positive minimum separation at each fixed opening can tend to zero faster than every power of that opening. The obstruction to a uniform quantitative strengthening of the exact remote exclusion already occurs with two additional components of fixed smooth shape, in a fixed overall support ball for all sufficiently small \(h\). [Exact remote exclusion](45-disjoint-sources.md)

## Two explicit rigid pieces and one choice of scale

The planar cross-section shows where the two passages close as \(h\) decreases. The inner disks illustrate two fixed alternatives. [Shield and cavity geometry](66-shield-figure.pdf) · [Figure source](66-shield-figure.py)

Translate the center of the enclosing ball to the origin. In units of the template radius define
\[
   C^+=\{x:(|x|^2-1)^2\le x_n\},\qquad C^-=-C^+,\qquad
   C_h=(sC^++he_n)\ \cup\ (sC^--he_n).
\]
For \(x=t\omega\), \(t>0\), write \(L(t)=(t^2-1)^2/t\). This decreases strictly to zero for \(t\le1\) and increases strictly for \(t\ge1\), by \(L'(t)=(3t^2+1)(t^2-1)/t^2\). Write \(r_-(q)\le1\le r_+(q)\) for the two roots at \(q\in[0,1]\), coalescing at \(q=0\). On each upper ray \(C^+\) fills precisely the interval between the roots for \(q=\omega_n\); it is absent on open lower rays. Its boundary is regular analytic: away from the equator the radial roots are simple, and the defining polynomial's gradient on the equator is \(-e_n\). Each piece is a connected compact solid with connected exterior. In fact its inner and outer radial caps meet along their equator to form one embedded sphere. A fluid point on an upper ray can escape by following it outwards if above the outer root, or moving inwards towards the free origin if below the inner root; the origin escapes on a lower ray. Compact smooth embedded boundaries have positive reach.

At \(h=0\) the two pieces meet exactly on the equatorial \(S^{n-2}\) of radius \(s\). Their union contains the whole radius-\(s\) sphere. The two complementary components are the star-shaped bounded cavity \(s\Omega\) and the outer fluid, with
\[
       \Omega=\{t\omega:0\le t<r_-(|\omega_n|)\},\qquad
       E_{\rm out}=\{t\omega:t>s r_+(|\omega_n|)\}.
\]
In particular \(B_{r_-(1)}\subset\Omega\subset B_1\). The translation by \(h\) increases the norm of every northern material point, and the southern translation has the same effect. On choosing \(s\) large the pieces stay beyond any required enclosing radius and distance. They are then in the unbounded common exterior of every bare pair. The gap between them has width \(2h\), attained at opposite translated equators. The positive-gap completed exteriors are connected: the primary and the two pieces have connected individual exteriors and are pairwise disjoint, so paths can detour along mutually disjoint thin outer collars. For nonempty \(A_i\subset B_M\) choose the minimum distance from \(B_M\) to the shield greater than \(2M\). Then the nearest point of \(A_j\cup C_h\) to any point of \(A_i\) lies in \(A_j\), which proves the Hausdorff assertion. The symmetric differences of materials are exactly the original symmetric differences.

Use a short dilation interval \([s_0,s_1]\) already beyond all required distances. Include \(A_0=\varnothing\) among the spectral tests below. For every primary the cavity \(P_{i,s}=s\Omega\setminus A_i\) is connected: outside a centered ball containing the primary and lying in \(s\Omega\), any point can be joined radially to that ball, and exterior paths within the ball can detour along an inner concentric sphere enclosing the primary. As \(s\) increases these domains are nested, and the larger domain contains an open ball disjoint from the closure of the smaller one. Every indexed Dirichlet eigenvalue therefore decreases strictly. Indeed if the \(j\)th eigenvalue were equal at two scales, choose a nonzero vector in the first \(j\)-dimensional smaller eigenspace sum, extended by zero, orthogonal to the first \(j-1\) larger eigenfunctions. Its Rayleigh quotient realizes equality in the larger min–max principle. It would be a larger-domain eigenfunction vanishing on the added ball, contradicting unique continuation. This argument works at multiple eigenvalues and needs no boundary regularity at the equator. On the bounded scale interval only finitely many indices can hit \(k^2\), by comparison with \(B_{s_1}\). A single \(s\) therefore avoids \(k^2\) in *all* the listed cavity spectra. The same finite exclusion works for any prescribed finite list of positive frequencies.

## The outgoing problems have a common exterior limit

Truncate on one larger sphere enclosing every solid for \(0\le h\le h_0\). Use \(H^1\) Dirichlet functions extended by zero throughout the material and the exact outgoing Dirichlet-to-Neumann map on the reporting sphere. For each \(i\) the spaces for \(A_i\cup C_h\) converge in the sense of Mosco to the direct sum of the outer Dirichlet space for \(E_{\rm out}\) in the reporting ball and \(H^1_0(P_{i,s})\).

For the weak condition, every compact subset of either limiting material interior lies in the corresponding translated solid eventually. A weak limit thus vanishes in the material and has zero trace on each smooth wall away from the equatorial contact. The contact set has zero \(H^1\) capacity in all \(n\ge2\). In normal polar coordinates a cutoff rising logarithmically from zero at radius \(\delta^2\) to one at \(\delta\) has squared gradient integral \(O(1/|\log\delta|)\). For bounded functions multiplication by this cutoff converges strongly in \(H^1\); first truncate an arbitrary \(H^1\) function to reduce to that case. Away from the contact all zero-trace boundary patches are smooth, giving the separate Dirichlet spaces by density. Conversely, functions smooth up to the reporting sphere and vanishing near the compact limiting material are dense in the resulting sum, using the same cutoffs and ordinary smooth-wall extension and approximation. Each such test is admissible for all small translations, proving strong recovery. This proves the splitting at the tangent contact without requiring the cusp of the cavity to be Lipschitz.

The truncated form is
\[
 a(u,v)=\int(\nabla u\cdot\nabla\bar v-k^2u\bar v)
                    -\langle T_k\gamma u,\gamma v\rangle ,
\]
where the volume integral can be taken over the whole reporting ball. Its Gårding estimate is uniform on all the closed spaces since the sphere and its outgoing map are fixed. Equivalently the principal negative of that map contributes a nonnegative order-one boundary term, with lower-order compact remainder. The limiting homogeneous outer problem has only zero by its radiation identity, Rellich and connectedness. The limiting homogeneous cavity problem has only zero by the scale choice. Thus the inverses for small positive \(h\) are uniformly bounded for bounded loads in the dual of the zero-extended spaces. Otherwise norm-one solutions with vanishing loads would have a weakly convergent subsequence, with a limit solving the two homogeneous problems by strong recovery tests. Compactness of the \(L^2\) embedding in the fixed ball, compactness of the lower-order boundary term, and the Gårding inequality then contradict their unit norms.

The total plane-wave load acts only on the reporting sphere. Hence the limiting field is zero in each cavity and is the same on \(E_{\rm out}\) for every primary, including \(A_0\). For all incident directions, and for every fixed finite order of tangential incident derivatives, the loads are uniformly bounded. The preceding inverse estimate supplies uniform \(H^1\) bounds on the corresponding totals. On an exterior annulus interior elliptic estimates and the far-field representation on an intermediate sphere give convergence of their full patterns. The next estimate gives a rate for their differences. [Earlier cavity convergence with variable material masks](../../Schiffer_Ansh/scratchpad/soft-physical-inverse-nowhere-continuous.md) · [Dirichlet space convergence for scattering](../mosco-stability-of-nonzero-chambers.md)

## Exponential attenuation in the equatorial opening

Write \(\rho=|x'|\), \(z=x_n\). Near its equator the lower wall of \(sC^+\) is the analytic graph \(z=g(\rho)\), with \(g(s)=g'(s)=0\), \(0\le g(\rho)\le C_s(\rho-s)^2\). For \(|\rho-s|<\sqrt h\) the fluid throat between the two pieces is bounded above and below by \(z=\pm(h+g(\rho))\). Its thickness is at most \(C h\). In the plane this describes a throat at either end of the equatorial diameter.

Let \(U\) be one of the physical totals or any fixed incident-angle derivative. On this throat it solves the homogeneous Helmholtz equation with zero Dirichlet traces above and below. Denote by \(E(b)\) the integral of \(|\nabla U|^2\) on the throat restricted to \(|\rho-s|<b\). A cutoff in \(\rho\) equal to one on width \(b-\ell\), zero at width \(b\), and with slope at most \(2/\ell\) gives
\[
          E(b-\ell)\le C(k^2+\ell^{-2})h^2 E(b),
                    \qquad 0<\ell<b\le\sqrt h .
\]
Indeed testing with the squared cutoff times \(U\) gives the usual Caccioppoli inequality. The one-dimensional Dirichlet Poincaré inequality on each vertical interval bounds the \(L^2\) integral by \(C h^2 E(b)\); the cylindrical volume factor is independent of \(z\). Choose \(\ell=Lh\) with \(L\) fixed sufficiently large and then \(h\) small so the displayed multiplier is at most \(1/2\). Iteration through \(\lfloor(2L\sqrt h)^{-1}\rfloor\) layers gives
\[
        \|U\|_{H^1(\mathrm{throat},\,|\rho-s|<\sqrt h/2)}
                              \le C\exp(-c/\sqrt h).
\]
The starting energy is uniformly bounded by the outgoing estimate. This calculation uses two fixed smoothly tangent walls; the length available for iteration is of order \(\sqrt h\).

Take a smooth radial cutoff \(\chi_h\) equal to zero at \(|x|\le s-h\) and to one at \(|x|\ge s+h\), with derivative bounds \(C_j h^{-j}\) for \(j\le2\). Every fluid point in its transition shell belongs to the middle throat just estimated. Indeed, if \(z>h\), being outside the translated northern piece gives
\[
       s^3(z-h)<\big(|x-he_n|^2-s^2\big)^2\le C_s h^2
                                     \quad\text{when } \big||x|-s\big|\le h .
\]
The reflected estimate handles \(z<-h\). Thus \(|z|\le h+C_s h^2\), \(|\rho-s|\le2h\) for small \(h\), and the local cap graphs identify the intervening fluid interval.

Use \(\chi_h U\) as a shield-only field with the same incident load. It is zero in a neighborhood of every primary; on the remaining fluid it obeys the same wall conditions. Its volume residual is \(-(\Delta\chi_h)U-2\nabla\chi_h\cdot\nabla U\), supported in that middle throat and bounded in \(L^2\) by \(C h^{-2}\exp(-c/\sqrt h)\). This also follows in the weak formulation, with no distribution on a primary boundary since the cutoff vanishes there. The shield-only inverse is uniformly bounded because \(A_0\) was included in the scale choice. After reducing \(c>0\), the \(H^1\) difference from the shield-only total is at most \(C\exp(-c/\sqrt h)\). Outside the cutoff shell \(\chi_h U=U\) on the reporting annulus. The far-field representation there bounds each finite receiver derivative by the local solution norm, using interior estimates for normal derivatives on an intermediate sphere. Applying the calculation to incident-angle derivatives proves the full-kernel estimate.

At \(h=0\) the joined pieces touch, their exterior has an isolated bounded cavity, and the completed object fails the connected-exterior requirement. The closed-contact configuration is therefore outside the admissible class. For each \(h>0\) the remote material has two separate smooth pieces, but the reach of the whole shield is at most \(h\): the equatorial midpoint of the gap has two distinct nearest material points at distance \(h\). The construction yields arbitrarily small positive far-field differences while retaining the exact equality exclusion beyond the pair-dependent radius. It does not supply an exactly matching admissible pair.
