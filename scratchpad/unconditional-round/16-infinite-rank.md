# Two concentric walls admit two fields with full derivative rank at every order

At each prescribed \(k>0\), two concentric planar sound-soft disks have a two-dimensional real subspace of global native fields for which **every** local constant-coefficient differential relation follows from \(\Delta+k^2=0\) on each field separately. Their full common space has dimension three. All its incident densities are smooth, so every individual plane distinguishes the disks. This tests the all-orders criterion on one fixed pair of walls. [Chamber derivative criterion](15-chamber-derivatives.md)

## A radial and an angular resonance coincide

On \(a<r<1\), write \(\lambda_{m,j}(a)\) for the \(j\)-th radial Dirichlet eigenvalue of angular order \(m\). As \(a\downarrow0\) these eigenvalues converge to the disk values \(j_{m,j}^2\). For the upper min-max bound multiply each disk trial mode by a radial cutoff rising linearly in \(\log r\) from zero at \(a\) to one at \(\sqrt a\). Its Dirichlet energy tends to zero. Zero extension gives the lower bound.

The disk zeros satisfy \(j_{0,2}<j_{3,1}\). Indeed \(x=j_{0,2}>j_{1,1}>\sqrt8\) by interlacing and the alternating series for \(J_1\), which is positive on \((0,\sqrt8]\). Here \(J_1(x)=-J_0'(x)<0\). The Bessel recurrence gives \(J_3(x)=(8/x^2-1)J_1(x)>0\), and order monotonicity gives \(j_{3,2}>x\). Thus \(x\) precedes the first zero of \(J_3\). [Interlacing and monotonicity](https://dlmf.nist.gov/10.21) · [Bessel recurrence](https://dlmf.nist.gov/10.6)

In a thin annulus the ordering reverses. The radial interval operator after multiplication by \(\sqrt r\) is \(-\partial_r^2+(m^2-1/4)/r^2\), whose fixed angular potential stays bounded as \(a\uparrow1\). The difference between the second and first free interval levels grows as \(3\pi^2/(1-a)^2\). Continuity gives a crossing \(\lambda_{0,2}=\lambda_{3,1}=\lambda\). The first radial levels increase strictly with \(m\), as do the second levels, so only orders zero and three occur at this eigenvalue. Dilate both radii by \(\sqrt{\lambda}/k\). All three modes extend radially throughout the exterior of the inner disk and vanish on the outer circle. Conversely, restriction to the shell embeds all local common fields into this eigenspace, giving dimension three. Their incoming densities contain only angular orders zero and three.

## Why the derivative spaces are independent

Write two real modes as

\[
 v=A J_0(kr)+B Y_0(kr),\qquad
 w=(C J_3(kr)+D Y_3(kr))\cos(3\theta).
\]

The real vectors \((A,B)\) and \((C,D)\) are linearly independent. Otherwise at both distinct positive scaled wall radii \(t=kr\) the determinant \(J_0(t)Y_3(t)-Y_0(t)J_3(t)\) would vanish. The recurrence reduces that determinant to

\[
       (8/t^2-1)(J_0(t)Y_1(t)-Y_0(t)J_1(t)).
\]

The second factor is a nonzero constant divided by \(t\) by the Wronskian. There is only one possible radius. This argument allows zero components in either vector. [Bessel Wronskians](https://dlmf.nist.gov/10.5)

Let \(D_\pm=\partial_1\pm i\partial_2\). Modulo the Helmholtz equation, each complex polynomial in the derivatives has a unique Laurent representation in \(D_+\), since \(D_+D_-=-k^2\). Each Laurent monomial shifts the angular order by its exponent. In the signed-order basis \(Z_\ell(kr)e^{i\ell\theta}\), for either \(Z=J\) or \(Y\), the upward shift \(D_+\) multiplies by \(-k\), and the downward shift \(D_-\) multiplies by \(k\). Thus in any resulting order \(\ell\) every contribution from \(P(\partial)v\) lies in the radial line with coefficient vector \((A,B)\) in the basis \(J_\ell,Y_\ell\). Every contribution from \(Q(\partial)w\) lies in the line with vector \((C,D)\). This includes the negative-order part of the cosine, since \(Z_{-3}=-Z_3\) for both Bessel species.

A local identity \(P(\partial)v+Q(\partial)w=0\) continues to the whole annulus. The independent radial lines force the two summands to vanish separately in each angular order. A nonzero Laurent symbol on \(v\) always leaves a nonzero term at its largest shift. For \(w\), the largest resulting order comes only from the \(+3\) term and that same largest shift, so it too is nonzero. Both Laurent symbols must therefore be zero. Equivalently both polynomials are divisible by \(\Delta+k^2\). This also proves independence over the reals and on every open subset of the shell. The circular check uses a two-plane inside a three-dimensional common space.
