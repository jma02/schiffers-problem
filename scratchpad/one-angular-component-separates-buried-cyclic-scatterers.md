# One angular component separates buried cyclic scatterers

Fix a two-plane in \(\mathbb R^n\), \(n\ge2\), and let \(g\) rotate it by \(2\pi/M\) while fixing its orthogonal complement, where \(M\ge2\) is an integer. Set \(q=\lfloor M/2\rfloor\). For spatial fields and angular far fields use \(T_g f(x)=f(g^{-1}x)\) and
\[
          \Pi_q f=\frac1M\sum_{h=0}^{M-1}e^{2\pi i qh/M}\,T_g^h f.
\]
In polar angle \(\theta\) in the two-plane this orthogonal projection keeps precisely the Fourier modes \(e^{im\theta}\) with \(m\equiv q\pmod M\). It can be evaluated by rotating copies of a **single measured far-field column** in its observation variable.

Let \(D\) be a fixed smooth bounded connected reference domain, invariant under \(g\), with connected exterior. Fix a compact set \(L\Subset D\). Inner compact variational sound-soft scatterers \(K\subset L\) have connected exterior and satisfy \(gK=K\). Outer sound-soft solids \(O\) have connected exterior and lie between the filled inner and outer offsets of \(\overline D\) of width \(\epsilon\). No rotational condition is imposed on \(O\). Write \(F_J(\cdot;k,d)\) for the full complex far field of a scatterer \(J\) for the unit traveling wave from direction \(d\).

**Theorem.** Fix \(0<k_-\le k_+<\infty\), and require that the length of the projection of \(d\) onto the two-plane be at least \(\alpha>0\). If \(D\) lies in the cylinder of radius \(a\) about the fixed orthogonal complement, the condition
\[
                              k_+a\le j_{q,1}                                \tag{1}
\]
suffices for constants \(\epsilon,\gamma>0\) such that
\[
  \big\|\Pi_q\big(F_K(\cdot;k,d)-F_O(\cdot;k,d)\big)\big\|_{L^2(S^{n-1})}
          \ge\gamma \qquad(k_-\le k\le k_+).                               \tag{2}
\]
For a reference ball \(D=B_R(0)\) the stronger sufficient condition is
\[
                        k_+ R\le j_{q+(n-2)/2,1},                            \tag{3}
\]
where \(j_{\nu,1}\) is the first positive zero of \(J_\nu\). In (3) one may take \(a=R\) in (1), and the bounds agree for \(n=2\). At equality in either bound the conclusion extends to a positive interval beyond \(k_+\), after allowing a smaller squeeze and gap. The bounds are uniform over the indicated directions and all the inner scatterers, regardless of trapping or component count.

In particular \(M=2\lceil k_+a\rceil\) works in (1). A buried obstacle of revolution in three dimensions can use this finite subgroup on any bounded band when \(D\) has the same axial symmetry. Only the angular component in (2) is needed. Oblique and perpendicular incidences are both covered. For balls with \(L=\overline{B_b(0)}\), \(b<R\), rotations of the two-plane also have common constants by orthogonal covariance. [Volume-index bound for several columns](a-measured-gap-for-arbitrary-buried-scatterers.md)

## The angular energy bound

For a complex \(u\in H^1_0(D)\) with \(\Pi_q u=u\), extend by zero. Write \(r\) for the distance to the fixed orthogonal complement. The angular Fourier series has \(\lvert m\rvert\ge q\), since \(q=\lfloor M/2\rfloor\). Parseval on each angular circle, integrating in the transverse coordinates, gives
\[
  \int_D|\nabla u|^2
     \ \ge\ \int_{\mathbb R^n}r^{-2}|\partial_\theta u|^2
     \ \ge\ \int_{\mathbb R^n}q^2r^{-2}|u|^2
     \ >\ \frac{q^2}{a^2}\int_D|u|^2
           \qquad(u\ne0).                                                    \tag{4}
\]
Apply the circle calculation first on \(r>\delta\) and then let \(\delta\downarrow0\). Strictness follows from \(q>0\) and \(r<a\) almost everywhere in the support. Finite rotational symmetry of \(D\) suffices since the zero extension has the same character.

In fact on almost every transverse two-plane the slice of the zero extension belongs to \(H^1_0(B^2_a)\), because it belongs to \(H^1\) of the whole plane and vanishes outside that disk. Its Fourier orders have \(\lvert m\rvert\ge q\). The first radial Dirichlet eigenvalue in order \(\lvert m\rvert\) is \(j_{|m|,1}^2/a^2\), increasing with order by the centrifugal term in the radial quotient. Integrating the disk estimate over the axial coordinates improves the lower bound to \(j_{q,1}^2/a^2\). The inequality \(j_{q,1}>q\) also follows by applying (4) to a first disk mode in that character. For \(n>2\) the improvement is still strict for every nonzero compactly supported \(u\), since equality would require all axial derivatives to vanish and an \(L^2\) function independent of the axial variables is zero. For \(n=2\), equality would make the zero extension to \(B_a\) a first disk eigenfunction in the character. If \(D\) is a proper smooth subdomain, a nonempty open part of \(B_a\) is missed and unique continuation rules this out. The remaining endpoint \(D=B_a\) is the ball case below.

On \(B_R\), no spherical harmonic of degree \(\ell<q\) can have that character. Such a harmonic restricts a homogeneous polynomial of degree \(\ell\), whose angular frequencies in the two-plane have magnitude at most \(\ell\). Degree \(q\) occurs through \((x_1+i x_2)^q\) in coordinates in that plane. Separation into radial Dirichlet modes thus gives the exact bottom of the character spectrum as \(j_{q+(n-2)/2,1}^2/R^2\). The first radial energies increase with \(\ell\) by the angular term \(\ell(\ell+n-2)/r^2\) in their Rayleigh quotient. At its lowest energy every character eigenfunction is a finite sum of regular spherical Bessel modes and continues to all of space with decay \(O(|x|^{-(n-1)/2})\) at infinity. [Dirichlet ball modes and continuation](a-measured-gap-for-arbitrary-buried-scatterers.md)

## Compactness for the projected field

Suppose (2) fails along squeezes tending to zero and take subsequences \(k_j\to k\), \(d_j\to d\). The squeezed outer columns converge in \(L^2(S^{n-1})\) to the column of \(\overline D\) at these parameters. Indeed the two offsets give Mosco convergence of the variational spaces to the exterior Dirichlet space of \(\overline D\). Strong recovery follows for tests supported off \(\overline D\), and weak limits vanish inside \(D\), giving the zero trace by smoothness. The outgoing variational problem on a fixed truncation then has convergent solutions by compactness and exterior uniqueness. Thus the projected inner amplitudes converge to \(\Pi_q F_{\overline D}(\cdot;k,d)\). [Squeeze and outgoing compactness argument](squeezed-spheres-and-buried-convex-solids.md)

By invariance of \(K_j\) the projected total \(V_j=\Pi_q U_{K_j}(k_j,d_j)\) is its native total for incidence
\[
        P_j(x)=\frac1M\sum_{h=0}^{M-1}e^{2\pi i qh/M}
                              e^{ik_j(g^h d_j)\cdot x}.
\]
Its correction is outgoing with the projected amplitude. The incident fields converge locally smoothly to a nonzero finite exponential sum \(P\). The positive transverse projection of \(d\) makes all \(M\) vectors \(g^h d\) distinct, and their plane waves are complex-linearly independent. In particular \(P\) cannot tend to zero at infinity, since its mean squared modulus on expanding balls tends to the sum of the squared coefficient magnitudes.

Set \(t_j=1/\max(1,\|V_j\|_{L^2(D)})\), using variational zero extensions, and pass to \(t_j\to t\). Caccioppoli estimates for the normalized fields bound them in \(H^1\) on compact subsets of \(D\), including near the inner obstacles. To control the reference wall choose a smooth inner offset \(D'\Subset D\) containing \(L\) with positive clearance. For small offset width its exterior is connected and its wall lies in a fixed free collar inside \(D\). Free interior estimates there give smoothly precompact normalized traces on \(\partial D'\). Outside \(D'\) the normalized scattered fields solve the outgoing exterior problem with boundary values equal to these traces minus \(t_jP_j\). Continuous fixed-domain exterior Dirichlet solvability gives bounds on each exterior compact set and convergence on free annuli. Together these estimates give a bounded sequence in \(H^1(D)\), strong subsequential \(L^2(D)\) convergence to \(v\), and smooth convergence in a full neighborhood of \(\partial D\).

By continuity of fixed-domain Dirichlet-to-far-field maps and convergence of the measured amplitudes, the limiting field outside \(\overline D\) is \(t\Pi_q U_{\overline D}(k,d)\) by Rellich uniqueness. The reference symmetry gives this projected total zero Dirichlet trace on \(\partial D\), so \(v\in H^1_0(D)\) and \(\Pi_qv=v\). Green's identity with the variational inner condition gives
\[
   \int_D|\nabla(t_jV_j)|^2
    = k_j^2\int_D|t_jV_j|^2+
          \Re\int_{\partial D}\overline{t_jV_j}\,\partial_\nu(t_jV_j).
\]
The outer boundary term tends to zero. Lower semicontinuity yields \(\|\nabla v\|_2^2\le k^2\|v\|_2^2\). Under (1) the transverse disk estimate forces \(v=0\) except at the disk endpoint just identified. Smooth convergence through the free wall then gives zero Cauchy data for \(t\Pi_q U_{\overline D}\). If \(t>0\), continuation would make the projected total vanish throughout the reference exterior. Its correction decays and its nonzero incident \(P\) does not. If \(t=0\), the strong \(L^2(D)\) convergence to zero contradicts the normalized unit norm.

Under (3) the ball variational principle instead gives either \(v=0\) or equality at the lowest character energy. In the latter case \(v\) is a ball eigenfunction there, since the angular subspace reduces the Dirichlet Laplacian. Its decaying entire continuation and the limiting exterior field have the same Cauchy data on the sphere by the smooth collar convergence. If \(t>0\), equality in the exterior would again force the nonzero \(P\) to decay. If \(t=0\), the eigenfunction has zero Cauchy data and vanishes, contradicting the normalized unit norm. The proof in both geometries only uses the limiting frequency, so sequences of upper endpoints tending down to a permitted endpoint give the same contradiction and establish the stated extension.
