# Regular incident channels can use up a double shell resonance

Fix strictly nested connected sound-soft solids \(K\Subset D\) in \(\mathbb R^n\), \(n\ge2\), with connected exteriors and connected shell \(A=D\setminus\bar K\). The question is whether a particular traveling plane wave can produce the same outgoing column for both obstacles at \(k>0\). A positive answer requires more than a two-dimensional real Dirichlet eigenspace of the shell. A single known regular returning incident wave excludes every traveling plane wave when the eigenspace has dimension exactly two. The last two experiments construct strictly convex, analytic and nonaxisymmetric examples in three dimensions.

## Experiment 1. Count angular atoms after removing known returning channels

An incoming finite complex measure \(\mu\) on \(S^{n-1}\) describes the entire incident wave \(\int e^{ik\omega\cdot x}d\mu(\omega)\). Call it returning when the two physical outgoing patterns coincide. Restriction of the common total field to \(A\) embeds the space of returning measures linearly into the complex Dirichlet shell eigenspace \(E\). Vanishing in the shell would propagate to the connected exterior of \(K\); then the entire incident wave would be outgoing and would vanish. Fourier uniqueness for finite measures gives \(\mu=0\).

If \(\delta_d\) returns, complex conjugation of the common total field gives a second returning input whose measure is a nonzero multiple of \(\delta_{-d}\) plus a smooth density. Indeed the conjugate scattered field is incoming, with smooth angular coefficient; it can be split into a smooth Herglotz incident field with that incoming asymptotic and a radiating remainder. This is the usual time-reversed column identity, and needs only the common scattered field. [Time-reversed incoming channel](reversed-column.md)

Let \(h\) be the dimension of any known complex subspace of non-atomic returning measures. If a set \(P\) of distinct plane directions returns, extraction of angular point masses shows
\[
             \dim_{\mathbb C} E\ \ge\ h+\#(P\cup(-P)).
\]
For each distinct point of the union choose one of the returned plane or conjugate measures with its sole atom there. They are independent modulo the non-atomic subspace. In particular, \(\dim E-h\le1\) excludes plane-wave coincidences at *every* direction. An explicit sufficient condition for one non-atomic return is any nonzero entire Herglotz wave with \(L^1\) angular density vanishing on both walls. Its scattered field is zero for both. This information concerns the proposed shell and does not request that extra illuminations be measured.

This is different from merely requiring the relative scattering kernel to be finite dimensional. Real cubature approximations of a radial standing wave give finite atomic superpositions vanishing on two convex closed surfaces, so such a kernel can genuinely contain point masses in linear combinations. A simultaneous plane return would specifically require the two isolated atom directions just counted. [Atomic counterexample](nested-translation-and-torque-pencil.md) · [Exact shell response test](shell-response.md)

## Experiment 2. Pin one Herglotz state at an exact double resonance

Scale \(k=1\). Let \(a<b\) be the first and second positive zeros of the spherical Bessel \(j_1\), so \(\tan a=a,\ \tan b=b\). At the concentric shell \(a<r<b\), the eigenspace at one is precisely the three degree-one waves \(j_1(r)\omega_x,j_1(r)\omega_y,j_1(r)\omega_z\). There is no radial \(l=0\) mode since that would require \(b-a\in\pi\mathbb Z\), contradicting the two tangent equations. For \(l=1\) this is the first radial eigenvalue by absence of an intermediate zero; every higher \(l\) has strictly larger first eigenvalue by its positive centrifugal difference on this interval.

Start with the real entire Herglotz wave
\[
 u_\epsilon=j_1(r)\omega_x+\epsilon j_3(r)\omega_x(5\omega_z^2-1).
\]
The angular degree-three polynomial restriction is harmonic since \(x(5z^2-r^2)\) is harmonic. Regular spherical waves are Fourier transforms of smooth spherical harmonics. Near either reference sphere, divide by \(\omega_x\) using the displayed formula. The two simple radial zeros give two real-analytic radial graphs over \(S^2\) for all small \(\epsilon\); they retain positive principal curvatures and strict nesting. Their functions only depend on \(\omega_z^2\), so \(u_\epsilon\) and its \(y\)-counterpart give two exact independent eigenstates at one.

The original vertical state leaves the eigenvalue as soon as \(\epsilon\ne0\) is small. At either reference radius \(r_0\), \(j_1'=j_0\), \(j_3=-5j_0/r_0\), and \(j_0(r_0)^2=1/(1+r_0^2)\). The wall velocity is \(5(5\omega_z^2-1)/r_0\). In the \(z\)-parity sector the vertical mode is simple at zero perturbation. Its Hadamard derivative has nonzero factor
\[
 \left(\frac{a}{1+a^2}-\frac{b}{1+b^2}\right)
              \int_{S^2}\omega_z^2(5\omega_z^2-1)d\omega .
\]
The first factor is positive since \(b>a>1\); the integral is positive by spherical moments. The isolated cluster argument therefore leaves exactly an eigenvalue of multiplicity two at one for small fixed nonzero \(\epsilon\).

## Experiment 3. Two nonspheroidal analytic walls at the same double resonance

Fix such an \(\epsilon\) and prescribe the entire wave
\[
 u_{\epsilon,s,t}=u_\epsilon+s j_3(r)\omega_x(\omega_y^2-\omega_z^2)
                     +t j_5(r)\operatorname{Re}(\omega_x+i\omega_y)^5 .
\]
Both added angular factors are harmonic homogeneous restrictions and are divisible by \(\omega_x\) as polynomials. The two perturbed walls are again the simple radial zero graphs after division by \(\omega_x\). They are even under each coordinate reflection. The \(x\)-odd, \(y,z\)-even state \(u_{\epsilon,s,t}\) stays pinned at one. The \(y\)-odd, \(x,z\)-even state in the isolated cluster is simple in its own symmetry sector, and its eigenvalue depends analytically on \(s,t\). At \(\epsilon=0\) its \(s\) derivative has the same nonzero radial factor as above times
\[
                 \int_{S^2}\omega_y^2(\omega_y^2-\omega_z^2)\,d\omega>0 .
\]
Its simplicity in that sector holds even at the original triple eigenvalue. Therefore this derivative remains nonzero at the fixed small \(\epsilon\). The implicit function theorem gives \(s(t)\), \(s(0)=0\), keeping the \(y\)-odd eigenvalue exactly one. For sufficiently small \(t\) no other eigenvalue joins this double cluster. The pinned state is a returning smooth angular measure supported spectrally in the finite degrees \(1,3,5\). Experiment 1 excludes coincidence for every single incident direction.

Both walls really lose continuous rotational symmetry. At \(t=0\), their equatorial scalar radius is independent of azimuth \(\phi\). In the \(t\)-derivative of each equatorial radial graph, the \(j_5\) perturbation after division contributes the nonzero fourth harmonic from \(\cos(5\phi)/\cos\phi=1-2\cos(2\phi)+2\cos(4\phi)\). The implicit \(s'(0)\) term on the equator contains only degrees zero and two in \(\phi\), and the scalar radial derivative used as denominator is independent of \(\phi\). Nonvanishing of \(j_5\) at the equatorial wall follows by continuity from \(j_5(r_0)/j_1'(r_0)=14/r_0-315/r_0^3\); the first root is below \(3\pi/2<\sqrt{22.5}\) and the second exceeds \(2\pi>\sqrt{22.5}\).

To exclude a different continuous rotation axis, use the centered volume second-moment tensor of each enclosed solid. The centroid is the origin by the three reflections, and the tensor is diagonal. At fixed small \(\epsilon\ne0\) its vertical eigenvalue is separated from the equatorial doublet because the first radial variation \(5(5\omega_z^2-1)/r_0\) has nonzero quadrupole projection. This separation persists for small \(t\). Any rotation axis would then have to be vertical: an axisymmetric inertia tensor requires a repeated eigenvalue in the orthogonal plane, and its third eigenline would be the isolated vertical one. The nonzero fourth harmonic of the equator excludes that possibility. The boundaries are strictly convex and analytic throughout. Dilation produces such pairs at each prescribed \(k>0\).

**What worked.** Entire regular waves can be used to construct exact, geometrically nonseparable shell degeneracies while precluding the two atomic incoming channels needed by a traveling plane wave. The result excludes a specific nested pair for every incidence at its exact double resonance. **What remains.** An arbitrary double shell need not provide any non-atomic returning channel; finite-dimensionality and wall analyticity alone do not establish one.
