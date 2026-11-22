# What a single real puncture forces on a sound-hard body of revolution

In \(\mathbb R^3\) fix any one traveling incident plane wave of wavenumber \(k>0\). Let a nonempty \(C^2\) hard body of revolution produce the measured complex far field. If its scattered field admits a single-valued Helmholtz continuation throughout \(\mathbb R^3\setminus\{p\}\), then \(p\) is on the axis and every meridian wall germ at positive cylindrical radius is real analytic. A regular rotational pole distinct from \(p\) also has a real-analytic surface germ. Thus one nonanalytic off-axis germ suffices to exclude point-punctured data. When the true incidence is nonaxial this identifies the body among all bodies of revolution of unknown axis, even with unknown homogeneous soft or hard type on the rival. The derivation uses [the oblique-axis theorem](oblique-axis-growth.md) and [common-axis uniqueness, including mixed types](hard-nonaxial-common-axis.md).

## Experiment 1. Center location and independence of the projected phases

For nonaxial incidence recover the transverse location of the axis by the first angular log-modulus moment in equation (5) of the oblique-axis theorem. Center at \(p\). The outgoing representation on every small physical sphere of radius \(\epsilon\) about \(p\) gives on the complex unit quadric the bound \(\log^+|F_p(\omega)|\le C_\epsilon+k\epsilon|\Im\omega|+C\log(2+|\omega|)\), by the surface Green formula. On the complexified forward latitude parametrized by \(|w|=R\) in that theorem, \(|\omega|=O(R)\), and the restriction is nonzero by the optical theorem at the forward point. Sending \(\epsilon\downarrow0\) yields \(o(R)\) log-positive supremum. The circular mean of the log modulus itself is bounded below by \(-C(1+\log R)\) by convexity in \(\log R\) on annuli. Thus its first angular log-modulus moment divided by \(R\) tends to zero. The offset formula forces the transverse position relative to \(p\) to vanish. For axial incidence the column and physical field are invariant under the axis rotations. A nonremovable puncture is unique by continuation in the complement of two points; its rotation orbit must therefore be a single point. In either case a removable puncture would make the entire outgoing field identically zero, impossible for a compact hard wall at a support point normal to the incident direction.

Take coordinates \((\rho,z)\) about this axis. The rotational mean \(v\) of the total field continues real analytically through every finite meridional point except possibly \(p\). Rotation commutes with the normal on the rotational wall. Off the axis its equation is
\[
 v_{\rho\rho}+v_{zz}+\rho^{-1}v_\rho+k^2v=0,\quad
 v_\nu=0,\quad
 v=e^{ik t z}J_0(kh\rho)+w,\qquad t=d\cdot a,\ h=\sqrt{1-t^2},
\]
with an inessential constant phase removed; \(a\) is the unit axis. Here \(w\) is the outgoing rotational mean of the scattered wave. The nonzero incident mean prevents \(v\equiv0\). If \(t\ne0\), sending \(z\to+\infty\) at fixed \(\rho\) with nonzero Bessel value shows that \(v\) cannot have fixed complex phase.

If \(t=0\), any fixed phase must be real, by the same limit at fixed \(\rho\). It would make \(w\) a real outgoing field, hence zero by the outgoing expansion and Rellich uniqueness. The remaining \(J_0(k\rho)\) cannot have homogeneous Neumann data on a smooth compact wall. Take a support direction having both axial and transverse components. At an attaining point the outward normal is this direction and \(\rho>0\), since a regular rotated wall point on the axis has axial normal. On a small profile arc there both the radial component of the normal and the radial component of the unit tangent are nonzero. Neumann would force \(J_0'(k\rho)=0\) over a nondegenerate interval of radii. This contradiction proves real-phase independence for the transverse case too.

**What worked.** The small-sphere growth bound determines the puncture's transverse position even when no second candidate axis was assumed. The Bessel support-normal test excludes the only possible real-valued transverse projected field.

## Experiment 2. Direct far-field test for the determinant

For nonaxial \(t\ne0\), approach \(z\to+\infty\) at fixed positive \(\rho\). The determinant \(\Im(v_\rho\overline{v_z})\) tends to \(-k^2ht J'_0(kh\rho)J_0(kh\rho)\), which is nonzero for some \(\rho\). At exactly transverse incidence the incident-only determinant vanishes; the scattered contribution must be retained.

At a fixed polar angle \(0<\vartheta<\pi\), \(s=\sin\vartheta<1\), \(\cos\vartheta\ne0\), write the outgoing expansion \(w=e^{ikr}A(\vartheta)/r+O(r^{-2})\). In particular \(w_z=ik\cos\vartheta \,e^{ikr}A(\vartheta)/r+O(r^{-2})\) and \(w_\rho=O(r^{-1})\). The scaled determinant \(r^{3/2}\Im(v_\rho\overline{v_z})\) has leading term a nonzero real constant (depending on \(k,\vartheta\)) times
\[
     \sin(krs-\pi/4)\,\Re(e^{ikr}A(\vartheta)),
\]
with error tending to zero. This follows from the real large-argument Bessel expansion of \(J'_0\). If \(A(\vartheta)\ne0\), this product cannot tend to zero: after dividing by \(|A|^2\) the mean square of the product over \(r\in[1,L]\) tends to \(1/4\) as \(L\to\infty\), by integrating its distinct-frequency trigonometric factors. This is a deterministic identity. Thus an identically zero determinant would force \(A\) to vanish at every such angle and then everywhere by continuity. Rellich would give \(w=0\), excluded in Experiment 1. [Large-argument Bessel expansions](https://dlmf.nist.gov/10.17)

**What worked.** The two unequal radial frequencies from the incident Bessel wave and the outgoing Hankel wave rule out cancellation. **Limit.** Nontriviality of the determinant alone permits switching between analytic zero arcs at an isolated singular point.

## Experiment 3. A single nonanalytic meridian germ is impossible

At any off-axis wall point choose a real nontrivial projection \(u=\Re(\alpha v)\) with \(u(p_0)=0\), possible by the phase independence proved above. Its first nonzero homogeneous Taylor term \(H_m\), \(m\ge1\), is harmonic because \(\rho^{-1}\partial_\rho+k^2\) has lower order and analytic coefficients. Rotate and translate the meridian coordinates to write the \(C^1\) wall as \(y=g(x)\) tangent to \(y=0\). Neumann implies \(H_m=c\Re(x+iy)^m\). The ratio \(u_y(x,xh)/u_x(x,xh)\) is analytic near \((x,h)=(0,0)\) after canceling \(x^{m-1}\). Its \(h\)-derivative at the origin is \(-(m-1)\). With \(h=g/x\), the ODE takes the form \(x h'+m h=R(x,h)\), \(R(0,0)=R_h(0,0)=0\). Its unique small continuous solution is analytic by the contraction
\[
     h(x)=\int_0^1 \tau^{m-1}R(\tau x,h(\tau x))\,d\tau
\]
on real and then complex disks. This includes simultaneous critical points. [Full local Neumann wall argument](planar-wall-germs.md)

At a regular point on the axis away from the puncture the wall is the rotational graph \(z=g(\rho)\) with \(g'(0)=0\) after translation. The three-dimensional real projection vanishing at that point has first homogeneous term an axisymmetric solid harmonic \(H_m=c(\rho^2+z^2)^{m/2}P_m(z/\sqrt{\rho^2+z^2})\). Neumann gives \(\partial_z H_m(1,0)=0\), hence \(m\) is even and \(H_m(1,0)\ne0\). Radial homogeneity and the axisymmetric Laplace equation give \(H_{m,\rho}(1,0)=mH_m(1,0)\) and \(H_{m,zz}(1,0)=-m^2H_m(1,0)\). In the same blowup ratio \(u_z(\rho,\rho h)/u_\rho(\rho,\rho h)\) the derivative in \(h\) at zero is therefore \(-m\). The graph equation has favorable coefficient \(m+1\); the contraction gives a unique analytic solution. Axial rotational invariance makes the signed meridian solution even for \(g\), so \(g(\rho)=G(\rho^2)\) with analytic \(G\). This is a real-analytic surface germ.

**What worked.** Only the principal Laplacian and phase independence are needed off-axis. At a smooth pole the zonal leading harmonic yields the same favorable ODE sign. **Remaining case.** Point-punctured fields of analytic generating profiles, or a wall with its only nonanalytic point exactly at the on-axis puncture, are not excluded by this local test.

## Experiment 4. Include an axially illuminated rival

Suppose the true body has a nonaxial axis and one nonanalytic meridian germ at positive radius. A nonaxial rival with a different nonparallel axis would force a single real puncture by the two-axis theorem; a parallel nonaxial rival has the same affine axis by the transverse offset formula. The common-axis theorem then identifies both the body and its wall type.

If a rival is axially illuminated, write \(L\parallel d\) for its affine axis. The same exterior total field is invariant near infinity under every affine rotation \(S\) about \(L\), because the incident plane wave is unchanged by that rotation, as is the rival. Therefore \(S(D)\), the rotated true body, also has the same single measured far field by covariance of the boundary problem. Choose a rotation for which the direction of the rotated true axis is not parallel to the original nonaxial direction. These two nonaxially illuminated generating axes again force a point-punctured continuation, which the true germ excludes.

**What worked.** An axial competitor supplies an entire rotation group fixing the incident field. It generates the two nonparallel nonaxial axes needed for the previously established two-axis theorem.
