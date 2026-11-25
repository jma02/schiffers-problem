# The outer cylindrical radius and the wall condition from one wave

Let a three-dimensional bounded nonempty \(C^2\) solid \(D\) with connected exterior be invariant under rotations around an affine line \(L\). Let \(e\) be its unit direction and \(h=\sqrt{1-(d\cdot e)^2}>0\). Write \(R_*=\max_{x\in\bar D}\operatorname{dist}(x,L)\). Use the far-field normalization \(u^s(r\omega)=e^{ikr}F(\omega)/r+O(r^{-2})\). Translate the phase to any center \(c\) on \(L\), and let \(A_m=(P_m f_c)(d)\) be the \(m\)-th azimuthal Fourier coefficient evaluated at the original incident direction. The input is one traveling wave at one \(k>0\).

For either homogeneous wall type the **exact data formula**
\[
 R_*={2\over kh}\lim_{m\to\infty}
             \left((m!)^2\,|\Re A_m|\right)^{1/(2m)}
\]
holds. For all sufficiently large \(m\), the sign of \(\Re A_m\) is strictly negative for a sound-soft wall and strictly positive for a sound-hard wall. The affine position for a proposed direction can first be found by the [offset test](axis-mode-optics.md). The limit concerns exact infinite-mode data.

## Experiment 1. Keep the real part of the mode energy

Use the centered coordinate system; write \(s\) for axial height, \(\rho\) for cylindrical radius and choose azimuth zero in the incidence meridian on the side of the transverse incidence. The projected incident field is \(I_m=i^mJ_m(kh\rho)e^{im\varphi+ik(d\cdot e)s}\). Let \(w_m\) denote its scattered field, obtained by the same projection of the measured outgoing field. On the physical wall both are pure order \(m\). Pairing the outgoing representation of \(w_m\) with the conjugate of this incident circle density gives
\[
 4\pi A_m=\int_{\partial D}
      \left(w_m\partial_\nu\overline{I_m}
                         -\overline{I_m}\partial_\nu w_m\right)\,dS,
\]
with \(\nu\) pointing out of \(D\). In this identity the angular integral of the projected outgoing column against the conjugated incident density is exactly its value at \(d\), by its rotation character. [Mode normalization](axis-mode-optics.md)

Choose a sphere of radius \(B>\max_{x\in\bar D}|x-c|\), put \(\Omega=B_B(c)\setminus\bar D\), write \(T\) for its outgoing Dirichlet-to-Neumann map on the sphere, and put \(E_H[v]=\int_H(|\nabla v|^2-k^2|v|^2)\). Green's identity in the two domains gives the same positive quantity in both calculations:
\[
 \begin{aligned}
 -4\pi\Re A_m&=E_D[I_m]+E_\Omega[w_m]-\Re\langle T w_m,w_m\rangle
                 &&\text{for Dirichlet},\\
  4\pi\Re A_m&=E_D[I_m]+E_\Omega[w_m]-\Re\langle T w_m,w_m\rangle
                 &&\text{for Neumann}.
 \end{aligned}
\]
For the first formula insert \(w_m=-I_m\) on the wall; for the second insert \(\partial_\nu w_m=-\partial_\nu I_m\). Both energies are nonnegative when \(m>kB\), because the squared azimuthal derivative contributes \(m^2|v|^2/\rho^2\). The sphere has \(\Re T\le0\) by the half-integer Hankel formula, or just on all sufficiently high degrees using its fixed-argument large-degree expansion. The interior energy is positive since \(I_m\) does not vanish identically on any open subset. [Sign of the exact sphere map](one_sided_small.md)

**What worked.** The boundary condition changes the sign in the same coercive identity. The scalar optical theorem instead gives a positive imaginary part for either type.

## Experiment 2. Determine the exponential factor

Write \(t_m=(kh/2)^m/m!\). Uniformly on the solid, \(J_m(kh\rho)=t_m\rho^m(1+O(1/m))\) by the defining series. Given \(0<b<R_*\), the solid contains an open subset of positive volume at \(\rho>b\). On that subset the interior energy bound gives
\[
             4\pi|\Re A_m|\ \ge C_b(m^2/B^2-k^2)t_m^2 b^{2m}
\]
for all sufficiently large \(m\). By the fixed exterior Dirichlet or Neumann solution operator on the truncated ball, \(\|w_m\|_{H^1(\Omega)}\) is bounded by a constant times the relevant wall trace norm of \(I_m\). These trace norms and \(\|I_m\|_{H^1(D)}\) are at most \(C(1+m)^p t_m R_*^m\) for a fixed \(p\). Indeed the Cartesian incident expression is a constant phase times \(t_m(x_1+ix_2)^m e^{ik(d\cdot e)s}\) times the uniformly bounded Bessel power series in \(\rho^2\) starting at 1. Its first two derivatives on the solid satisfy the same bound with polynomial factors; \(R_*>0\) is fixed. The boundary trace theorem and the boundedness of \(T\) now give \(|\Re A_m|\le C(1+m)^{2p}t_m^2 R_*^{2m}\). Taking roots and letting \(b\uparrow R_*\) proves the stated limit.

**What worked.** The interior integral prevents cancellation of the leading exponential scale on the physical wall even if there are multiple rings at maximum radius, flat segments, holes or disconnected components. The physical radius and boundary type are obtained once the trial line is correct. The limit alone does not decide which line is correct or determine axial heights.

## Experiment 3. Evaluate the limit for a unit sphere

At \(k=2\) and transverse incidence, evaluation of the exact separated sphere coefficients gave the following estimates of the radius 1. The independently truncated partial-wave sums agreed within \(10^{-10}\) at the orders tested. The signs in the preceding proof follow directly from the regular and irregular spherical Bessel ratios for these modes. [Reproducible Python calculation](azimuth_radius_check.py)

| Azimuthal order | Soft radius estimate | Hard radius estimate |
|---:|---:|---:|
| 10 | 1.080204 | 1.075171 |
| 80 | 1.017273 | 1.017194 |
| 320 | 1.005406 | 1.005401 |

**What worked.** Logarithmic scaling avoids underflow in modes of order 320. Even in this explicit example the raw limit converges slowly; the calculation provides no finite-order enclosure for an unknown shape.
