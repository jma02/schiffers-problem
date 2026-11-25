# How much boundary regularity follows from a continued sound-soft field?

The planar [wall-germ argument](planar-wall-germs.md) suggests trying the same local argument in higher dimension. Here is an explicit obstacle to that extension at the \(C^2\) regularity of Problem 1. It is a test of a proposed proof step.

Work first in three variables \(x,y,z\). Put \(r=(x^2+y^2)^{1/2}\) and set
\[
H=z(x^2+y^2)-\tfrac23 z^3+\Re(x+iy)^5 .
\]
This polynomial is harmonic. Indeed the first two terms have Laplacians \(4z,-4z\), respectively, and the last term is the real part of a holomorphic monomial. A whole \(C^2\) graph through zero lies in its zero set. To see it, put \(z=r^3 w\), \(c=\cos(5\theta)\). For \(r>0\) the equation becomes
\[
w-\tfrac23 r^4w^3+c=0.
\]
Near \(r=0\), uniformly for \(-1\le c\le1\), this has a real-analytic branch \(w=W(r^4,c)=-c+O(r^4)\). This follows by the implicit function theorem with derivative one in \(w\) at \(r=0\), and compactness of the \(c\)-interval. Taking \(z=g(x,y)=r^3W(r^4,\cos5\theta)\) and \(g(0)=0\) gives the graph. Derivatives up to order two on \(r>0\) are bounded by \(C_j r^{3-j}\), from the polar derivative formulas and bounded derivatives of \(W\). Thus \(g\) extends with two continuous derivatives and its two-jet at zero vanishes.

It is not \(C^3\) at zero. Its leading term is \(-r^3\cos(5\theta)\). A cubic Taylor polynomial would have to equal this on the unit circle, whereas restrictions of homogeneous cubic polynomials have only the angular frequencies \(1,3\) and their negatives.

In dimension four adjoin a variable \(s\) and take, for any \(k>0\),
\[
u(x,y,z,s)=e^{iks}H(x,y,z).
\]
This solves the constant-coefficient Helmholtz equation, its real and imaginary parts are independent on every open set, and it vanishes on the \(C^2\) hypersurface \(z=g(x,y)\). The same construction works in higher dimensions by ignoring the remaining variables.

**What worked.** This exact field violates the proposed inference that a wall across which a complex Helmholtz field extends must be analytic at every point. The graph is analytic away from its singular set, in agreement with the [open-patch theorem](exposed-patches.md). Thus one cannot replace the no-open-analytic-patch assumption in that theorem by one nonanalytic point using just the local PDE and two independent real components in these dimensions.

**Where it stops.** The field above grows polynomially in transverse directions, and the graph is local. To construct two obstacles giving the same single plane-wave data one would also need bounded complete walls and the prescribed outgoing behavior at infinity. This example establishes a regularity limitation, without supplying such obstacles.
