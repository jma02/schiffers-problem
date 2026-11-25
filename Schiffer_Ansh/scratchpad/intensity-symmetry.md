# Independent bracket audit and rotational symmetry from one far-field intensity

For a nonempty sound-soft or sound-hard obstacle in \(\mathbb R^N\), \(N\ge3\), fix one incident direction \(d\) and frequency \(k>0\). If its **intensity** \(|F(\omega,d)|^2\) depends only on \(\omega\cdot d\), the obstacle has an axis of revolution parallel to \(d\). Equality of two full complex patterns is unnecessary for this conclusion. The position of the axis is not an intensity observable, because translating an obstacle multiplies its far field by a unit phase. The proof first resolves this phase ambiguity for rotationally symmetric data, then uses the [complex-column symmetry result](zonal-data.md).

## Experiment 1. Check the Frobenius calculation

I independently audited the [three-dimensional Lie-bracket argument](hard-lie.md). Put \(d=e_z\), \(s=\sin\theta,\ c=\cos\theta,\ E=\exp(ik(r-z))\), and write the outgoing expansion as \(w=e^{ikr}(F+G/r+O(r^{-2}))/r\). Its Green representation on a fixed sphere gives the expansion with differentiated angular remainders. Work at \(0<\theta<\pi\) away from phases with \(\Im(EF)=0\). Write \([p,q]=\Im(\bar p q)\), \(Z=e^{-ikz}u_z,\ P=e^{-ikz}u_\rho,\ T=e^{-ikz}u_\varphi/\rho^2\). The \(\rho^{-2}\) is required by the cylindrical metric acting on two covectors. Set \(D=[Z,P]\). The coefficients of the unique one-form \(d\varphi+A\,dz+B\,d\rho\) annihilating the two gradients are \(B=-[Z,T]/D,\ A=-[T,P]/D\). Direct differentiation gives
\[
\begin{aligned}
D &= D_1/r+D_2/r^2+O(r^{-3}),&
D_1 &= k^2s\,\Im(EF),\\
D_2&=k^2s\,\Im(EG)+ks\,\Re(EF)-kc\,\Re(EF_\theta),\\
-[Z,T]&=N_3/r^3+N_4/r^4+O(r^{-5}),&
N_3&=k\,\Re(E F_\varphi)/s^2,\\
N_4&=k\{\Re(EG_\varphi)+c\Re(\bar F F_\varphi)\}/s^2,\\
-[T,P]&=-k\,\Re(\bar F_\varphi F)/(s r^4)+O(r^{-5}).
\end{aligned}
\]
In \(D_2\) the cross term involving the two leading outgoing gradients vanishes because those two terms are both real multiples of \(i E F\). In particular \(B_2=N_3/D_1\), \(B_3=(N_4-B_2 D_2)/D_1\) in \(B=B_2/r^2+B_3/r^3+\cdots\). These expressions are rational periodic functions of \(\tau=k(r-z)\) at fixed angles.

The correct bracket condition is \(B_z-A_\rho-A B_\varphi+B A_\varphi=0\). At order \(r^{-2}\) it gives \(k(c-1)(B_2)_\tau=0\). For \(F_\varphi/F=p+iq\), \(ks^3 B_2=p\cot(\tau+\arg F)-q\). Thus \(p=0\) and the coefficient of \(r^{-3}\) in \(A\) vanishes identically there. In particular its fast \(\rho\)-derivative contributes nothing at the next order. That order gives \(k(c-1)(B_3)_\tau=2c B_2+s(B_2)_\theta\). A rational periodic function of \(e^{i\tau}\) cannot have a nonzero constant derivative on one open interval: by meromorphic uniqueness that derivative would have to be constant throughout, in conflict with periodicity. The resulting identity \(\partial_\theta(s^2 B_2)=0\) yields the phase condition in the original proof. These coefficient limits are justified on sequences of radii with each fixed admissible fast phase, and no limit at a vanishing \(D_1\) is required.

For a direct check of the forward optical theorem, the integral of \(\Im(\bar u\,\partial_r u)\) over a large sphere is zero by either real homogeneous boundary condition. In dimension three its scattered contribution tends to \(k\int |F|^2\). In the incident–scattered cross term the leading contribution is \(kr\Re\int(1+c)e^{ikr(1-c)}F(\omega)\,d\omega\). Integrating the azimuthal average by parts in \(c\) gives \(-4\pi\Im F(d)\), and the backward endpoint has factor \(1+c=0\). The averaged smooth remainders vanish by oscillation. A nonempty Dirichlet obstacle cannot have zero far field because the plane wave never vanishes; for a Neumann obstacle use a support point with normal \(d\). Thus \(F(d)\ne0\). The usual dimension-dependent optical theorem gives the same nonvanishing in higher dimensions.

**What worked.** The original three-dimensional Frobenius dichotomy survives independent differentiation to the second order, including the terms with \(G\). The two-gradient distribution is integrable wherever regular throughout the exterior precisely in the axial case. The independent analytic-collar and finite-strata arguments in the original note apply under their stated analyticity and connectivity hypotheses.

**Where it stops.** The fast-phase test is undefined on individual rays and radii where its meridional denominator vanishes. The forward cap and analytic continuation address these gaps; evaluating the quotient at such a zero itself would give an invalid test.

## Experiment 2. Recover the missing angular phase

Use \(N=3\) first. By Green's representation on a fixed enclosing sphere the far field extends to an entire Fourier–Laplace expression \(F(\zeta)\) on \(\mathbb C^3\) with
\[
  |F(\zeta)|\le C(1+|\zeta|)\exp(K|\Im\zeta|).
\]
Indeed its integrand is a linear combination of \(e^{-ik\zeta\cdot y}\) and its source normal derivative on that sphere, with smooth fixed weights and bounded \(y\). Different choices of enclosing sphere give the same analytic restriction to \(\zeta\cdot\zeta=1\).

Let \(F^*(\zeta)=\overline{F(\bar\zeta)}\). Axially invariant intensity implies that \(FF^*\) is invariant under those rotations on the whole complex quadric \(Q=\{\zeta\cdot\zeta=1\}\). One justification is the ordinary analytic identity theorem in local coordinates, starting on the maximal totally real unit sphere, then continuing on the connected smooth complex quadric. Choose transverse axes and put
\[
 z=\zeta_3,\qquad q=\zeta_1+i\zeta_2,\qquad
 \zeta_1-i\zeta_2=(1-z^2)/q.
\]
For \(q\ne0\) this is a global chart with \(z\in\mathbb C\). A real rotation sends \(q\) to \(e^{it}q\). For each fixed \(z\), the holomorphic function \((FF^*)(z,q)\) is therefore independent of \(q\), by differentiation on these circles. Its value \(g(z)\) is entire by evaluation at \(q=1\). On \(-1<z<1\) it agrees with the original angular intensity by setting \(|q|=\sqrt{1-z^2}\); hence \(g(1)=|F(d)|^2>0\).

Fix complex \(z\) with \(z\ne\pm1\) and \(g(z)\ne0\), and set \(H_z(q)=F(\zeta(z,q))\). Both \(H_z\) and \(1/H_z=F^*(\zeta(z,q))/g(z)\) are holomorphic on \(\mathbb C^*\). Write \(H_z=q^m e^{L(q)}\) with integer \(m\) and single-valued holomorphic \(L\) on \(\mathbb C^*\), by first removing its winding on the generator. The integer is locally constant in \(z\), so constant off the discrete excluded set. On a real latitude near \(d\), \(F\) stays near the nonzero \(F(d)\), giving zero winding. Thus \(m=0\).

The upper and lower growth bounds from the two Fourier–Laplace expressions give
\[
 |\Re L(q)|=O_z(1+|q|+|q|^{-1}+|\log|q||).
\]
For Laurent coefficients \(\ell_j\) of \(L\), the \(j\)-th angular Fourier coefficient of \(\Re L(re^{it})\) is \((\ell_j r^j+\overline{\ell_{-j}}r^{-j})/2\). Taking \(r\to\infty\), then \(r\downarrow0\), shows \(\ell_{\pm j}=0\) for \(j\ge2\). In particular
\[
 H_z(q)=A(z)\exp\!\left(B(z)q+C(z)/q\right).
\]
The coefficients \(B,C\) are holomorphic in \(z\) on the allowed set: they are respectively the constant and negative of the \(q^{-2}\) Laurent coefficients of \(H_z'/H_z\), with prime denoting \(q\)-derivative. This avoids choosing a logarithm simultaneously in \(z\).

For each fixed allowed \(z\), take \(q\) along the ray maximizing \(\Re(Bq)\) and let \(|q|\to\infty\). The original *uniform exponential type* yields \(|B(z)|\le K\), since \(\limsup |\Im\zeta|/|q|\le1\), and the prefactor contributes only logarithmically. Going to \(q=0\) along a ray maximizing \(\Re(C/q)\) similarly gives \(|C(z)|\le K|1-z^2|\). Thus \(B\) and \(C/(1-z^2)\) are bounded holomorphic functions off a discrete set, extend through it by removability, and are constant by Liouville. Denote the constants by \(b,h\). The angular factor becomes \(\exp[b(\zeta_1+i\zeta_2)+h(\zeta_1-i\zeta_2)]\). On any real nonzero latitude with \(F\ne0\), the modulus is constant; the two first angular harmonics therefore have zero real part in the exponent, implying \(h=-\bar b\). For some fixed real transverse vector \(v\),
\[
 F(\omega)=\Phi(\omega\cdot d)\,\exp(i v\cdot\omega).
\]
The identity holds initially on a forward cap, then the normalized angular invariance continues globally on the real sphere. Moreover \(v=\nabla_{S}\arg F(d)\) from that formula and regularity at the pole. One can equivalently read this from tangential derivatives along small real latitudes, since the normalized zonal function has zero tangential gradient at the pole. Translation of the coordinate origin by \(-v/k\) cancels the angular phase.

For general \(N\ge3\) restrict the original entire expression to each complexified three-dimensional subspace containing \(d\). The same proof gives a transverse phase vector on that subspace, necessarily the corresponding projection of \(\nabla_S\arg F(d)\). For any two observations at the same latitude, one such real three-dimensional subspace contains both observations and \(d\). Their normalized values therefore agree. The [one-column symmetry theorem](zonal-data.md) identifies the rotational symmetry of every generating obstacle, for both boundary conditions.

**What worked.** The exponential type prevents the transverse center shift from varying with latitude. The product with the reflected entire function supplies a lower as well as an upper bound needed for the Laurent argument. The result applies to absolute values of one far-field column.

**Where it stops.** A real-analytic function such as \(\exp(i\omega_3\omega_1)\) has constant modulus on the sphere and a variable transverse phase. It violates the necessary linear exponential type on the complex quadric. Modulus symmetry by itself for abstract analytic kernels would not establish the result. A translated obstacle retains exactly the same intensity, so the transverse axis position cannot in general be read from the intensity alone.

## Experiment 3. Two phaseless directions for a true ball

At any \(k>0\), two nonparallel phaseless far-field columns of a true ball in \(N\ge3\) identify it among arbitrary admissible competitors up to translation, for either boundary condition. Each column forces the rival to be a body of revolution about some line parallel to its incidence. The volume centroid of a bounded nonempty obstacle is fixed by each rotation group, so both axes pass through it. The two stabilizers generate \(SO(N)\) as shown in the [symmetry proof](zonal-data.md); connected exterior then makes the rival a ball.

Here is a radius readout using only the observed angular intensity once the shape has been determined. For a ball center the origin (translations have no effect on intensity), put \(x=ka,\ \alpha=(N-2)/2>0\). Write \(\Phi(z)\) for its zonal far field. Separation in spherical harmonics gives, up to a nonzero degree-independent complex constant,
\[
 \Phi(z)=\sum_{l\ge0}(l+\alpha)b_l\, C_l^\alpha(z),\qquad
 b_l=J_{l+\alpha}(x)/H_{l+\alpha}^{(1)}(x)
\]
for the soft condition. For the hard condition take the ratio of the \(x\)-derivatives of \(x^{-\alpha}J_{l+\alpha}(x)\) and \(x^{-\alpha}H_{l+\alpha}^{(1)}(x)\). The incident factor \(i^l\) cancels the degree phase \(e^{-i\pi l/2}\) of the outgoing wave; the angular projection coefficient divided by \(C_l^\alpha(1)\) is proportional to \(l+\alpha\). These assertions also follow by the usual plane-wave Gegenbauer expansion. [Bessel and Gegenbauer expansion](https://dlmf.nist.gov/10.23.E9)

The fixed-positive-argument large-order Bessel estimates give \(J_\nu(x)\sim (x/2)^\nu/\Gamma(\nu+1)\), \(Y_\nu(x)\sim-\Gamma(\nu)(2/x)^\nu/\pi\). The hard ratio differs to leading order from the soft one by a negative real factor tending to \(-1\), by the radial derivative recurrence. Thus \(|b_l|\) and \(|\Im b_l|\) are comparable to \((x/2)^{2l+2\alpha}/(\Gamma(l+\alpha+1)\Gamma(l+\alpha))\), with a constant sign of \(\Im b_l\) for all sufficiently large \(l\). [Large-order estimates](https://dlmf.nist.gov/10.19) · [Bessel derivative recurrence](https://dlmf.nist.gov/10.6)

The Gegenbauer polynomial has positive leading coefficient \(2^l\Gamma(l+\alpha)/(l!\Gamma(\alpha))\) and all roots in \((-1,1)\). At any real \(z>1\) it lies between that leading coefficient times \((z-1)^l\) and times \((z+1)^l\). The coefficients ensure locally uniform convergence for all complex \(z\). The large-degree fixed-sign projection gives a lower bound even though the individual far-field coefficients are complex. Up to multiplicative constants and finitely many polynomial terms, \(|\Phi(z)|\) is bounded below by \(S(x^2(z-1)/2)\) and above by \(S(x^2(z+1)/2)\), with
\[
 S(t)=\sum_{l\ge0}\frac{t^l}{l!\Gamma(l+\alpha)}
 =t^{(1-\alpha)/2}I_{\alpha-1}(2\sqrt t).
\]
The fixed-order positive-real large-argument asymptotic of \(I_{\alpha-1}\) gives \(\log S(t)=2\sqrt t+O(\log t)\). [Modified Bessel series](https://dlmf.nist.gov/10.25.E2) · [Positive-axis asymptotic](https://dlmf.nist.gov/10.40.E1)

The entire function \(G(z)=\Phi(z)\overline{\Phi(\bar z)}\) is determined by the observed intensities on \([-1,1]\). On the positive real extension,
\[
 ka=\lim_{z\to+\infty}\frac{\log G(z)}{2\sqrt{2z}}.
\]
The nonzero normalization constant affects this limit by zero. This step uses exact analytic continuation and supplies no stable noisy-data algorithm.

**What worked.** The common centroid aligns the two symmetry axes even when translation phases have been lost separately. The aligned high-degree partial-wave phases retain the radius in the growth of the angular intensity extension.

**Where it stops.** One axially symmetric intensity leaves an unconstrained meridian profile by this argument. Two phaseless columns leave the ball center undetermined because every translation has the same intensities. Previous work also studies phaseless recovery of radii in particular measurement configurations. [Sound-soft ball](https://www.sciencedirect.com/science/article/pii/S0022247X09009718) · [Sound-hard ball](https://www.tandfonline.com/doi/full/10.1080/00036811.2017.1408078)
