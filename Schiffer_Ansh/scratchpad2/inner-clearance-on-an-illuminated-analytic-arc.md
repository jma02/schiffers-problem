# A strictly buried rival clears each illuminated arc by more than logarithmically many inverse wavenumbers

Fix a smooth planar strictly convex sound-soft body \(D\) of strictly positive curvature and one real incident direction \(d\). Let \(J\) be a compact subarc of its illuminated boundary, \(\beta=-d\cdot\nu\ge\beta_0>0\). For every \(B<\infty\) and all sufficiently large \(k\), **every** strictly buried admissible matching rival clears the normal collar
\[
          \{p-t\nu(p):p\in J,\quad 0\le t\le B\log(k)/k\}.        \tag{1}
\]
Neither the geometry nor the number of components of the inner rival is bounded. In particular a nested pair cannot have a shell of thickness \(O(\log(k)/k)\) at even one point on a compact illuminated arc along a sequence of high one-wave matches. If the arc is analytic with an analytic neighborhood along the wall, the result is an intrinsic property of the **known continued exterior total field**: its magnitude at \(p-t\nu(p)\) is at least \(c_J t\) in (1). Strict burial forces the analytic-wall hypothesis whenever it matters.

More generally, any matching rival whatsoever either contains the whole \(D\) as a material component or clears (1). Its remaining material may extend outside \(D\) in this alternative. The exposed wall and same-side contact argument below supplies the needed access to the inward normal, so no global containment assumption is required.

The prior reflected-ray theorem proves the one-sided exterior lower estimate into the native fluid and exposes the illuminated arc to every rival. The earlier close-patch theorem fixes the smaller wall, assumes polynomial control on its conormal, and perturbs the enclosing wall by a smooth graph. Here the larger, measured wall is fixed; the other wall and its exterior amplitudes enter no estimates. [Exterior incident and reflected rays](https://github.com/jma02/schiffers-problem/blob/main/Schiffer_Ansh/scratchpad/illuminated-rays.md) · [Previous close-patch result](https://github.com/jma02/schiffers-problem/blob/main/scratchpad/one-close-illuminated-patch.md)

## Analytic control of the true continuation on the required scale

Suppose first that an open analytic patch contains \(J\); all estimates below use a slightly wider compact strictly illuminated patch. Write \(U\) for the true exterior total. It has zero Dirichlet data on this patch. Fix \(B>0\), put \(l=B\log(k)/k\), and parameterize the physical normal by \(x=p-t\nu(p)\), so negative \(t\) is exterior. The germ \(U(p-t\nu(p))\) extends holomorphically in \(t\) to \(|t|<7l\), with bound \(C_B k^{P_B}\) uniformly for \(p\in J\), for some finite \(P_B\).

For details form the three-variable harmonic function \(H(x,v)=e^{kv}U(x)\) in the exterior product with a real auxiliary line. It has homogeneous Dirichlet data on the local analytic product wall. In a ball of radius \(Ml\) centered at \((p,0)\), on its fluid side, its norm is bounded by \(C\exp(kMl)\) because exterior geometric optics bounds \(U\) uniformly on a fixed illuminated collar. After scaling this ball to unit size, the boundary is a homogeneous analytic Dirichlet chart with uniform analytic graph bounds and uniformly nonsingular flattening. Indeed an analytic compact arc has a fixed complex chart radius and bounded analytic derivatives; its rescaled translated graphs converge analytically to planes. Standard analytic boundary estimates for the Laplacian give a holomorphic extension on a fixed smaller complex ball of radius \(c\) in the scaled coordinates, with norm bounded by the original sup times a constant. Equivalently the boundary-centered derivative estimates take the form \(C^{m+1}m!\) times a fixed local Sobolev norm; homogeneous boundary Caccioppoli and ordinary fixed-order regularity bound that norm on a smaller ball by the sup. These constants depend only on ellipticity and the common analytic chart bounds, independently of \(M\) once \(Ml\) is sufficiently small. Choose a fixed \(M>8/c\) and then take \(k\) large. In physical normal coordinates with \(v=0\) the stated bound follows. This lift removes the growing wavenumber from the equation to which analytic boundary estimates are applied. [Costabel, Dauge and Nicaise, analytic estimates at smooth boundary points](https://dauge.pages.math.cnrs.fr/publis/CoDaNi_Analytic_Part_I.html)

## Continuation of the finite reflected-ray expansion

In a fixed non-glancing part of the exterior ray collar the physical total has the geometric-optics expansion, for every chosen integer \(N\),
\[
 U(x)=W_N(x)+O_N(k^{-N}),\qquad
 W_N=e^{ikd\cdot x}-e^{ik\psi(x)}\sum_{m=0}^{N}k^{-m}a_m(x).
                                                               \tag{2}
\]
Here \(x=y+s r(y)\), \(r=d+2\beta\nu\), \(\psi=d\cdot y+s\), and \(a_0(y,0)=1\), \(a_m(y,0)=0\) for \(m\ge1\). This all-order, real exterior expansion is uniform up to the wall on the closed trimmed patch; in its strictly hyperbolic Poisson parametrix the phase is the one local outgoing reflected branch, while separated boundary rays are absent there. In particular (2) holds on the real intervals \(-3l\le t\le-2l\). The finite ray phase and transport coefficients are real analytic in local physical coordinates on both sides when the initial wall patch is analytic. The ray coordinate map has nonsingular Jacobian at \(s=0\), the first transport is the ray Jacobian, and each further transport is an integration along \(s\) of earlier analytic derivatives with analytic coefficients. The signs in (2) give \(W_N(p)=0\) exactly. [Local hyperbolic Poisson construction and differentiated transport remainders](https://github.com/jma02/schiffers-problem/blob/main/scratchpad/simplex-illuminations-for-a-positively-curved-wall.md) · [Galkowski, Appendix C](https://www.homepages.ucl.ac.uk/~ucahalk/ScatteringByThinBarriers.pdf#page=167)

The same holomorphic normal disk \(|t|<7l\) has \(|W_N|\le C_{N,B} k^{P'_B}\), where the power \(P'_B\) is independent of the order \(N\). To see this, the finitely many analytic coefficients for each fixed \(N\) are bounded in a complex neighborhood of the compact real arc, which can shrink with \(N\) since \(l\to0\). Only the two fixed phase exponentials contribute a positive power of \(k\): their imaginary parts cost \(O(l)\) on these disks because their real gradients are bounded on a fixed complex neighborhood and their values are real on the real wall.

Let \(F=U-W_N\), restricting the continuations to a normal complex line. On \(|t|<6l\) it has bound \(C_{N,B}k^{P}\) with \(P\) independent of \(N\), and on \([-3l,-2l]\) the bound is \(C_Nk^{-N}\). In the radius-six disk of the scaled variable \(t/l\) slit along \([-3,-2]\), the harmonic measure of the slit is bounded below by a fixed \(\theta>0\) on \(|t/l|\le3/2\). Apply the two-constants theorem to \(\log|F|\). It gives at most \(C_{N,B} k^{(1-\theta)P-\theta N}\) there. Take \(N\) so large that this is \(O(k^{-3})\). Cauchy's estimate on \(0\le t\le l\) now gives \(F'=O(k^{-3}/l)=O(k^{-1})\); \(F(0)=0\) implies the stronger small-depth bound
\[
            |U(p-t\nu)-W_N(p-t\nu)|\le C t/k,\qquad 0\le t\le l .
                                                               \tag{3}
\]
The harmonic measure bound is independent of \(B,k,N\). The procedure does not require an exponentially small real remainder or analytic regularity of competing fields near the smaller wall.

## Positive curvature fixes the sign of the inward amplitude change

The leading transported modulus on each outgoing reflected ray is exactly
\[
              a_0(y,s)=\left(1+2\kappa(y)s/\beta(y)\right)^{-1/2}
\]
as long as the local ray coordinates are nonsingular. In arclength coordinates the transverse Jacobian is \(\beta(y)+2\kappa(y)s\). At an inward normal point \(x=p-t\nu(p)\), inversion of the ray coordinates gives \(s=-t/\beta(p)+O(t^2)\) and \(y=p+O(t)\); thus
\[
                  a_0=1+\kappa(p)t/\beta(p)^2+O(t^2).
\]
For each fixed truncation all other coefficients have magnitude \(O_N(t)\), because they vanish at the wall and are smooth across it. The complex reflected amplitude in (2) therefore has modulus at least \(1+c_J t\) at every such inward point for sufficiently large \(k\). The incident plane has modulus one, both ray phases are real there, and (3) proves the asserted strictly positive lower bound. The bound retains meaning even at distances far smaller than any inverse power of \(k\).

Finally take a strictly buried matching \(K\). Its native total equals \(U\) outside \(D\) and is smooth in a neighborhood across the entire outer wall, with zero trace there. The outer boundary is then real analytic near each illuminated point: the native conormal on the compact illuminated patch is \(2ik(d\cdot\nu)e^{ikd\cdot p}+O(1)\) and hence nonzero. A suitable real quadrature of the smooth-through Helmholtz solution has nonzero gradient there, so its analytic zero curve locally is exactly the outer wall. This argument at one large-frequency match gives an analytic neighborhood of the *fixed* arc; if it lacks one there are no such high-frequency buried matches. Along each inward normal until its first material intersection, unique continuation identifies the rival total with the analytic true continuation. A native zero at this first point contradicts (3) and the positive amplitude gap. This proves (1), including for arbitrarily trapping and disconnected strictly buried rivals.

For an unrestricted rival, cover a slightly wider illuminated arc by the exterior reflected rays on which \(|U-e^{ikd\cdot x}|<1\) all the way to infinity. These rays miss the rival, since their first rival wall point reached from infinity would be a zero. They form a free accessible exterior collar by transversality at the host. If the rival contacts that arc, its wall has the same exterior normal there as the host and the exterior above their local graphs is common. The Dirichlet contact theorem identifies the entire Jordan wall with a component of the rival, hence the filled host with a material component by connectedness of the rival exterior. If the rival omits this component, its field continues across each point of the wider illuminated arc and vanishes there by the free collar. Nonvanishing true conormal again forces host analyticity there. The initial point and the open part before a potential first contact on each inward normal lie in the same fluid component as the accessible exterior near that point. The same continuation and strict lower bound prove the unrestricted alternative. [Reflected-ray access and global same-side contact, Experiment 2](https://github.com/jma02/schiffers-problem/blob/main/Schiffer_Ansh/scratchpad/illuminated-rays.md)

In particular, along any strictly buried high-frequency match sequence and any fixed illuminated subarc of positive length \(|J|\),
\[
             \frac{k}{\log k}|D\setminus K|\longrightarrow\infty .
\]
Indeed the area of the forced normal collar is \(|J|B\log k/k+O_J((B\log k/k)^2)\) for each fixed \(B\), by its normal-coordinate Jacobian \(1-\kappa(p)t\). The conclusion holds locally as well, using only the shell area over \(J\). This gives thickness information throughout every fixed compact illuminated arc, independent of the native shell's Dirichlet index.

**What worked.** Positive curvature makes the continued reflected amplitude exceed the incident amplitude immediately inside the illuminated wall. Analytic continuation and an all-order exterior approximation retain this strict inequality for any fixed multiple of \(\log(k)/k\). At a strict match the necessary host analyticity on the relevant arc comes from the rival's own Helmholtz field.

**Where it stops.** The bound leaves the glancing endpoints and the shadow side unrestricted. It does not put the whole rival inside the host or rule out a rival buried beyond the indicated collar. The polynomial control on a logarithmic complex disk does not give the same argument at fixed physical depth.
