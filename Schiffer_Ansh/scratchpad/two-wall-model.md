# A physical scattering problem with exactly two nested sound-soft candidates

This example tests the proposal to turn a second compatible wall into infinitely many walls by gluing solutions or selecting nodal components. It changes the prescribed incident plane wave to a single coherent smooth superposition of plane waves. The rest of the three-dimensional sound-soft forward problem is as in the setup. The exact far field then has **precisely two** admissible obstacles, even when disconnected, nonspherical competitors are allowed. The real and imaginary parts of the total field are linearly independent, and the outgoing far field is nonzero.

## Experiment 1. Arrange two modal zeros at precisely two radii

Use units with \(k=1\). Write \(j_\ell,n_\ell,h_\ell=j_\ell+i n_\ell\) for the spherical Bessel, Neumann and outgoing Hankel functions. Away from \(r=0\), \(v_0(r)=\sin(r-a)/r\) is a radial solution with zeros precisely \(r=a+n\pi>0\), \(n\in\mathbb Z\). Use for the second mode the real radial combination
\[
v_3(r)=j_3(a)n_3(r)-n_3(a)j_3(r).
\]
It vanishes when \(h_3(r)/h_3(a)\) is real. Up to a positive radial factor the elementary order-three Hankel formula is
\[
h_3(r)=r^{-4}e^{ir}\{A(r)+iB(r)\},
\qquad A=r^3-15r,\quad B=6r^2-15 .
\]
At the zeros of \(v_0\) the extra phase \(e^{i(r-a)}\) is real. Simultaneous zeros are therefore the points \(r=a+n\pi\) satisfying \(A(a)B(r)-B(a)A(r)=0\).

On \(0<r<\sqrt{15}\) and on \(r>\sqrt{15}\) the function \(Q=B/A\) decreases strictly. The numerator of its derivative is \(-6r^4-45r^2-225\). On \(0<a<\sqrt{5/2}\) it takes all positive values from \(+\infty\) to zero. The second branch does so as well, so there is a unique continuous \(b(a)>\sqrt{15}\) with \(Q(b)=Q(a)\). Its limits as \(a\) increases are \(\sqrt{15}\) and \(+\infty\), respectively. Because \(\sqrt{15}<2\pi\), the intermediate value theorem gives \(b(a)-a=2\pi\) for some such \(a\). Fix one. The pole \(\sqrt{15}\) cannot solve the cross-multiplied equation, since \(A(a)B(\sqrt{15})\ne0\). These two numbers \(a,b\) are the only simultaneous positive zeros of the two radial functions.

**What worked.** A monopole and an order-three spherical harmonic admit a simultaneous two-wall resonance. A rational function of radius excludes every additional common zero. **Where it stops.** The calculation uses freedom to prescribe two angular modes for the incident field.

## Experiment 2. Count all compatible obstacles

Fix a real spherical harmonic \(Y_3\) that is not identically zero. Set \(U=v_0(r)+i v_3(r)Y_3(\hat x)\). This is a complex Helmholtz solution throughout punctured space. Each real radial combination \(\alpha j_\ell+\beta n_\ell\) splits as \((\alpha+i\beta)j_\ell-i\beta h_\ell\). Apply this to both terms, retaining the extra factor \(iY_3\) on the second. The sum of the regular parts is the prescribed incident field. It is a smooth Herglotz wave by the spherical plane-wave expansion. The sum of the \(h_\ell\) terms is outgoing. Its monopole coefficient is nonzero because \(v_0=\cos(a)j_0+\sin(a)n_0\) and \(0<a<\sqrt{5/2}<\pi\). Both centered balls \(B_a,B_b\) satisfy the Dirichlet condition and give the same data. Independence of the two real components follows by varying the angle at a radius where both radial factors are nonzero.

For any other candidate the continued \(U\) agrees with its physical exterior field everywhere in the exterior with the origin removed. This follows by Rellich's lemma and unique continuation on this connected punctured domain. The origin belongs to the obstacle closure since its real monopole has a nonremovable pole there. No boundary can pass through the origin. At every other boundary point \(\Re U=0\) places it on one of the discrete positive-radius spheres \(r=a+n\pi\), whose radii are bounded below away from zero. A \(C^2\) boundary through the origin would have noncentral boundary points arbitrarily near it.

Each connected boundary component now lies in one of these spheres by continuity of radius. It is the entire sphere by equal dimension (its inclusion in the sphere is locally open) and compactness. The imaginary trace forces \(v_3\) to vanish at that radius, since \(Y_3\) is nontrivial. Only the two radii \(a,b\) are available. The origin is interior and the exterior is connected. The ball inside the outermost boundary sphere contains no exterior point, as any such point would be separated from infinity. Regular openness of the candidate gives precisely the full ball. This rules out extra components as well as nonspherical surfaces.

**What worked.** Gluing or selecting components of zero walls terminates after two distinct obstacles in an actual outgoing scattering problem with complex data. This rules out a general implication from finite ambiguity to uniqueness based only on the outgoing condition, connected exteriors and two independent real phase components. **Where it stops.** The smooth incident angular density is supported in harmonic degrees zero and three. A single traveling plane wave carries a point mass in the angular variable. It cannot give this incident field, as the nonzero modes of every degree show.
