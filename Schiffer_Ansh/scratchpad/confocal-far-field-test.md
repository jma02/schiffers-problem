# Recognizing a planar sound-soft ellipse from its measured angular coefficients

Fix a pair of distinct trial foci \(c\pm f e\), a positive wavenumber, and one traveling incident wave. Translate the measured complex far field to center \(c\) using the usual translation phase and take the major axis along \(e\). Expand it in an orthonormal eigenbasis of \(L=-\partial_\theta^2+2q\cos2\theta\), \(q=k^2 f^2/4\). Use the degree labeling \(\lambda_n=n^2+O_q(1)\) with multiplicities. For a nonempty admissible sound-soft obstacle,

\[
   |F_n|\le C^{n+1}/(n!)^2\quad\text{for all modes, for some } C<\infty
\]

holds if and only if it is an ellipse with those two foci. This gives a test directly on the datum, with arbitrary incident direction, eccentricity, frequency and competing boundary geometry. It uses exact high-degree data. [Notation and geometric uniqueness proof](soft-ellipse-all-k.md)

## Experiment 1. Use the physical boundary in both factorial estimates

For a true confocal ellipse at \(\rho=a\), the angular projections of the incident Dirichlet datum are \(O(C^{n+1}/n!)\). Consider separately the physical outgoing solution with Dirichlet trace \(\phi_n\) and denote its far pattern by \(B_n\phi_n(\hat\theta)\). It has this form by separation and the fact that on the expanding confocal level the physical observation angle tends uniformly to \(\theta\) and the difference of the physical radius and \(R=fe^\rho/2\) tends uniformly to zero. Equivalently compare the far traces on such levels and project to each angular mode. The corresponding physical normal derivative at \(\rho=a\) is \(h_n'(a)\phi_n/h\), where \(ds=h\,d\theta\); the multiplier \(h_n'(a)\) has polynomial growth.

In the Green far integral the single-layer term is thus a polynomially bounded multiplier times the Fourier–Mathieu projection of the conjugate observation plane wave. The double-layer term is the projection of that same wave multiplied by the trigonometric polynomial \(ik\hat x\cdot\partial_\rho X(a,\theta)\), of degree one. Both are \(O(C^{n+1}/n!)\), uniformly in observation direction, by [the Fourier compression estimate](mathieu-factorial.md). Hence \(|B_n|\le C^{n+1}/n!\) by taking the angular norm. Multiplying the two bounds gives the necessary two factorials.

**What worked.** Both the incident and observation factors enjoy the same one-factorial Mathieu bound. Exact separation prevents transfer between distinct angular modes in the far field.

## Experiment 2. Construct an outgoing solution normalized at infinity in each mode

Let \(v_n\) have prescribed far pattern \(\phi_n\). For now construct it only outside a fixed large circle from the circular Fourier coefficients \(c_{nm}\) of \(\phi_n\), using outgoing circular waves with unit-modulus degree-dependent phases and a fixed normalization constant. The compressed Mathieu equation implies

\[
 |c_{nm}|\le C^{s+1}/(s!)^2,qquad
 s=\left\lfloor (|m|-n)/2\right\rfloor,\quad |m|\ge n.
\]

There is also the uniform bound \(|c_{nm}|\le C\). For any sufficiently large fixed \(L\), the fixed-order Hankel asymptotics at orders zero and one and the three-term recurrence on \(|z|\ge L,\ |arg z|\le\pi/3\) give

\[
 |\sqrt z e^{-iz}H^{(1)}_m(z)|\le C_L(4/L)^{|m|}|m|!.
\]

Indeed the successive maxima of the normalized moduli are bounded by the initial constant times \(\prod_{j=1}^{|m|}(1+2j/L)\); writing the product via gamma functions gives the stated bound after absorbing the fixed polynomial loss into \(2^{|m|}\). Constants at fixed \(L\) can be large. [Hankel recurrence](https://dlmf.nist.gov/10.6) · [Sector asymptotics](https://dlmf.nist.gov/10.17)

Evaluate the circular series at the complex confocal points of Experiment 2 of the ellipse proof, with real \(\theta\) and \(R\) in the far sector. Its complex circular radius is \(r_c=\sqrt{X\cdot X}=R+O(R^{-1})\). Both angular exponential factors \((X_1\pm iX_2)/r_c\) have modulus at most \(\exp(C/|R|^2)\). In each tail \(|m|=n+2s\) or \(n+2s+1\), use \((n+2s)!\le3^{n+2s} n!(s!)^2\); the extra factor \(n+2s+1\) in the second case is harmless after a fixed exponential enlargement. Choose \(L\) sufficiently large and then the far sector's lower radius sufficiently large so that the resulting series in \(s\) converges geometrically. The terms \(|m|<n\) cost only \(C^{n+1}n!\) altogether. The resulting normalized bound is

\[
 |\sqrt R e^{-ikR}v_n(X(\rho,\theta))|\le C^{n+1}n!,
\]

uniform in that complex sector and on all real angles. For each fixed \(n\) the ordinary real far limit of the circular series is the prescribed \(\phi_n\) by dominated convergence from these same summable bounds.

On real sufficiently large confocal radii this field is exactly in angular mode \(n\). Project onto a different basis member there. Its radial coefficient \(y(R)\) satisfies the separated ODE and is \(o(R^{-1/2})\) because that projected far pattern is zero. More explicitly \(v=\sqrt R\,y\) satisfies \(v''+(k^2+O_j(R^{-2}))v=0\). Variation of constants for the integrable potential gives sine and cosine asymptotics for a bounded \(v\) at infinity. If \(v\to0\) both coefficients vanish; integrating the resulting zero-free-term Volterra equation from infinity gives \(\sup_{R\ge T}|v(R)|\le O_j(1/T)\sup_{R\ge T}|v(R)|\), so \(v=0\). This argument applies to unused basis members even within a repeated eigenspace. Therefore \(v_n=h_n^\infty(\rho)\phi_n(\theta)\), also in the complex sector by continuation. Project at a fixed large real radius and in a complex neighborhood of it to bound its radial Cauchy data by \(C^{n+1}n!\). The entire radial ODE increases this bound only by \(C_K^{n+1}\) on any fixed compact \(\rho\)-set.

**What worked.** The two upper-tail factorials from angular compression absorb the circular Hankel growth in the tail. Prescribing a sufficiently large initial observation radius pays for the remaining exponential constants.

## Experiment 3. Start from the data alone and recover the shape

Under the stated bound, sum \(F_n h_n^\infty\phi_n\). One factorial remains after Experiment 2. The angular estimate from [the ellipse proof](soft-ellipse-all-k.md) now gives the same compact exponential type in \(b\), and the same far-strip estimate (2) there, as for an actual confocal ellipse. The sum gives an entire continuation on the elliptic cylinder, with possible projection branching at the foci. It represents the outgoing field with the prescribed physical far pattern in an outer region. Indeed the circle series is normally convergent there, the far limit passes through the angular sum by the uniform far-sector majorants, and the reflected/incoming-free radial estimates give the outgoing condition. One can also identify it there by circular Fourier projection: each summand uses outgoing Hankel functions and the reconstructed far coefficients agree mode by mode.

The incident field has its previous confocal phase, so all the projected common-zero curves of the total field and its reflection have constant elliptic radius. Lifting a local rival exterior path to the two-sheet cover puts each physical wall arc away from the foci on a zero level. There can be at most one real full zero level, since any distinct two would make all high angular modes vanish by the radial energy identity, contradicting the incoming plane wave at infinity. The level \(\rho=0\) maps to a line segment and cannot contain the compact smooth boundary. Existence of a nonempty physical obstacle therefore supplies one nondegenerate confocal ellipse and forces the full wall to be that ellipse.

**What worked.** The data themselves produce the analytic continuation needed to recognize the wall. A noncircular physical ellipse passes the test for exactly one unordered pair of trial foci, because the Euclidean ellipse has unique foci. **Remaining issue.** This argument uses all angular degrees and gives no error tolerance for noisy or truncated data.
