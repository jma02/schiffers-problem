# Arbitrary multiplicity at the second Dirichlet eigenvalue of a sound-soft comparison shell

Fix a dimension \(n\ge3\), wavenumber \(k>0\) and integer \(h\ge1\).
There are a ball \(D_1\) and a smooth strictly star-shaped solid \(D_2\)
with \(\overline D_1\subset D_2\) for which the connected shell
\(C=D_2\setminus\overline D_1\) satisfies

\[
 \lambda_1(C)<k^2=\lambda_2(C)=\cdots=\lambda_{h+1}(C)
                <\lambda_{h+2}(C).
\]

At this same frequency every single traveling plane wave distinguishes the
two sound-soft obstacles, even with a real-analytic outer wall. A smooth
choice of outer wall also distinguishes the
pair for every nonzero entire incident solution at every positive frequency.
Thus the shell can supply any number of independent Dirichlet modes while
having exactly one eigenvalue below the measurement energy and admitting
no physical coincidence. The missing condition is the continuation of a
shell mode to a total field with its prescribed incident and outgoing parts.

## Preserving a spectral cluster while opening a hole

Use the family from Proposition 6.1 of Chen, Long and Zhang, including the
estimate following their equation (6.6). The authors construct unperforated
domains. We use their uniform matrix estimate to introduce the inner obstacle.
[Chen, Long and Zhang, §6.1](https://arxiv.org/html/2610.39794v2#S6.SS1)

In their construction \(p\) runs over the closed radius-\(r\) ball \(K\)
in the real symmetric \(h\times h\) matrices with operator norm. The radial
graphs \(\Omega_p\subset B_1\) depend continuously on \(p\) in \(C^2\)
and each contains the origin. By compactness \(B_{2a}\subset\Omega_p\)
for some common \(a>0\). The eigenvalues numbered 2 through \(h+1\)
lie in a fixed interval, separated by uniform gaps from both endpoints and
the rest of the spectrum. On this cluster their continuous orthonormal
frame \(J_p\) represents the Laplacian by a symmetric matrix \(C_p\) with
\[
 \sup_{p\in K}\left\|\tau^{-1}(C_p-cI)-p\right\|<r/2
\]
for constants \(\tau>0\) and \(c>0\) independent of \(p\).

Write \(T_{p,\epsilon}\) for the resolvent \((-\Delta^D+1)^{-1}\)
on \(\Omega_p\setminus\overline B_\epsilon\), extended by zero to
\(L^2(B_1)\). Use \(T_{p,0}\) for the unperforated domain. Then
\[
 \lim_{\epsilon\downarrow0}\sup_{p\in K}
          \|T_{p,\epsilon}-T_{p,0}\|=0 .
\]
Here is a direct compactness proof. Given \(p_j\to p\),
\(\epsilon_j\downarrow0\) and \(f_j\rightharpoonup f\) in \(L^2(B_1)\),
the zero-extended variational solutions \(T_{p_j,\epsilon_j}f_j\) are
bounded in \(H^1_0(B_1)\). Each subsequential weak limit is supported in
\(\overline\Omega_p\) by uniform convergence of the radial graphs. The
smooth boundary makes the limit an element of \(H^1_0(\Omega_p)\).
Every smooth compactly supported test function in \(\Omega_p\setminus\{0\}\)
is admissible for all sufficiently large \(j\). These tests are dense in
\(H^1_0(\Omega_p)\), since a cutoff on \(B_{2\delta}\) equal to one
on \(B_\delta\) can have squared gradient norm \(O(\delta^{n-2})\).
The limit is therefore \(T_{p,0}f\), and convergence is strong in \(L^2\)
by compact embedding. The same argument without the hole gives
\(T_{p_j,0}f_j\to T_{p,0}f\). Applying this to a hypothetical sequence of
unit norm witnesses and taking a convergent subsequence of \(p_j\) proves
the uniform estimate. With a fixed positive hole radius the same proof
gives norm continuity in \(p\), since the limiting shell has smooth
boundary on both components.

Let \(P_{p,\epsilon}\) be the projection onto the corresponding cluster
of \(T_{p,\epsilon}\), using the image of the original spectral interval
under \(s\mapsto(s+1)^{-1}\). The gap and norm estimate give uniform
projection convergence. The frame
\[
 J_{p,\epsilon}=P_{p,\epsilon}J_p
           (J_p^*P_{p,\epsilon}J_p)^{-1/2}
\]
is an isometry onto that cluster for small \(\epsilon\). Compressing the
function \(s\mapsto 1/s-1\) of the resolvent to this cluster in this
frame gives a matrix \(C_{p,\epsilon}\). The cluster stays separated from
zero, so continuous functional calculus gives \(C_{p,\epsilon}\to C_p\)
uniformly, with continuity in \(p\) for each fixed \(\epsilon\).
The preserved gaps put exactly one eigenvalue below the cluster.

Choose \(\epsilon<a\) so small that
\(\sup_p\|C_{p,\epsilon}-C_p\|<\tau r/4\).
The map \(p\mapsto p-\tau^{-1}(C_{p,\epsilon}-cI)\) then maps \(K\)
continuously into its radius-\(3r/4\) ball. Brouwer's fixed point theorem
gives \(p_\epsilon\) with \(C_{p_\epsilon,\epsilon}=cI\). This construction
works for every sufficiently small \(\epsilon\). The parameter choice retunes the outer wall after opening the hole.

## Checking the incident waves

At frequency \(\kappa=\sqrt c\), the scattered field of the inner
ball tends to zero uniformly for all incidence directions and all
\(a\le |x|\le1\) as \(\epsilon\downarrow0\). For example, represent it as
\[
 u^s(x)=\epsilon^{n-2}\int_{S^{n-1}}
     \Phi_\kappa(x-\epsilon y)\,\sigma_\epsilon(y)\,dS_y .
\]
Here \(\Phi_\kappa\) is the outgoing fundamental solution. Its scaling
on the sphere gives the boundary equation
\(S_{\epsilon\kappa}\sigma_\epsilon(y)=-e^{i\epsilon\kappa d\cdot y}\),
where \(S_t\) is the unit sphere's single-layer trace. In \(n\ge3\) its
Laplace limit \(S_0:H^{-1/2}\to H^{1/2}\) is invertible. Norm continuity
at zero follows from the small-argument expansion of the fundamental
solution, whose leading singularity is the Laplace kernel. Hence the
densities are bounded in \(H^{-1/2}\), uniformly in \(d\). At separated
observation points the kernels in the last integral have uniformly
bounded \(H^{1/2}\) norm, giving \(u^s=O(\epsilon^{n-2})\).

Take the radius small enough that this bound is less than \(1/2\).
The inner ball's total field then has modulus at least \(1/2\) everywhere
on the outer wall, in every incidence direction. Equality of the far
fields would identify both total fields outside \(\Omega_{p_\epsilon}\)
by Rellich's lemma. Continuity at that wall would force the inner
field to vanish there. Finally, dilate both obstacles by \(\kappa/k\).
The shell eigenvalue becomes \(k^2\), and scaling carries the wall-trace
test to that frequency.

## A shell for which no nonzero entire illumination realizes a match

One can also choose the smooth outer solid so that, at **every** positive
frequency, the two scatterers have different full far fields for **every**
nonzero entire incident Helmholtz solution. The same prescribed
second-eigenvalue multiplicity still holds at \(k^2\).

Let \(R_p\) be the radial functions in the spectral family. Approximate
all of them by a common degree cutoff in spherical harmonics. The
approximations converge uniformly in \(C^2\) over \(p\), by the higher
Sobolev bounds of this compact smooth family. They depend continuously on
\(p\) and are analytic functions of the angle. To each approximant add
the same arbitrarily small positive multiple of a fixed smooth function
\(b\) which is real analytic on no open subpatch of one angular cap.
Such \(b\) exist by Baire's theorem in the smooth topology. On each closed
rational subball of the cap, each fixed integer factorial bound
\(\sup |D^\alpha b|\le A B^{|\alpha|}|\alpha|!\) on all derivatives
in analytic coordinates is closed with empty interior. Given finitely
many seminorm tolerances, a small oscillatory bump supported inside that
subball can exceed the bound at a higher order. Every analytic patch
satisfies one of the countable bounds on a smaller ball.
Consequently the new radial graphs have no analytic subpatch on this
cap, and can be made uniformly close in \(C^2\) to the original ones.

Choose a sequence of these approximating families with error tending
to zero and a sequence of inner radii tending to zero. The compactness
proof above applies to the resulting shells verbatim. If \(p_j\to p\),
their outer radii converge uniformly to \(R_p\), which is all the
support and interior-test arguments need. Use a slightly larger ambient
ball for the zero extensions. Continuity within each approximating family
also holds. The cluster gap, frame transport and Brouwer argument therefore
give a shell with the same scalar cluster, a ball as inner wall, and the
specified nonanalytic patch on its strictly star-shaped smooth outer wall.
A common dilation again fixes the prescribed frequency.

Taking just the finite spherical-harmonic approximations, with the bump
omitted, gives the real-analytic outer wall in the first assertion. The
uniform small-ball estimate still distinguishes every traveling plane wave
at the prescribed frequency. For these approximations the walls remain in
\(a\le |x|\le2\), where the same separated-kernel estimate applies.

To check the new illumination statement, fix any frequency and any
nonzero entire incident solution. The total field for the inner obstacle
cannot vanish identically in its exterior. Otherwise the incident wave
would itself be outgoing there, and an entire outgoing solution is zero
by the flux identity and Rellich's lemma. If the two far fields matched,
this total field would vanish on the whole outer wall. Choose a nonzero
real or imaginary quadrature of it. On the radial cap the quadrature and
all tangential derivatives vanish. Its normal derivative must be nonzero
at some point of the cap, since zero Cauchy data on an open patch imply
local vanishing by extension by zero and unique continuation. The
quadrature solves Helmholtz across the cap in the actual exterior of the
inner ball, so is real analytic there. At the point of nonzero gradient
its zero set, and hence the coincident wall patch, are real analytic.
Radial projection is analytic and transverse on the strictly star-shaped
wall, so its inverse radius would be analytic on an angular subpatch.
This contradicts the construction of \(b\).
