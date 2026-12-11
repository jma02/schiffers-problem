# A double common zero cannot reconnect in any analytic planar Helmholtz family

Let \(u,v\) be real analytic in a real parameter \(s\) and two real spatial variables. Suppose
\[
               \Delta u+q u=\Delta v+q v=0,
               \qquad q(0,0)\ne0
\]
with analytic \(q\). Assume the two real solutions at \(s=0\) are independent as spatial germs. Let \(g\) be any common real analytic factor in all three variables whose spatial slice at \(s=0\) has order **two** at the origin. The two branches of \(g=0\) then remain two analytic arcs crossing at a moving common point for every nearby \(s\), however high the vanishing orders of \(u\) and \(v\). This complements the [majority result](frequency-interval-investigation.md). The proof also covers a double factor within a larger joint divisor.

## The first scale of a purported split

The leading spatial form of \(g\) divides a nonzero harmonic homogeneous polynomial, so is a product of two distinct real lines. Its spatial Hessian is nonsingular. Take the real analytic center where \(\nabla g=0\) by the implicit function theorem. If the value of \(g\) there stays zero, the conclusion follows by dividing by the squared polar radius about that center and following the four simple angular roots, pairing opposite rays by signed radius.

Otherwise the critical value begins with \(c s^a\), \(a\ge1,\ c\ne0\). Complexify space at the moving center with independent \(z=x+iy,\ w=x-iy\), put \(s=\tau^2\), scale both coordinates by \(\tau^a\), and divide \(g\) by \(\tau^{2a}\). The leading polynomial is a nondegenerate real pair-of-lines form plus \(c\). The top lines have the form \(w=\gamma_i z\), \(|\gamma_i|=1\). Their slopes have root-of-unity ratio since those lines divide the original harmonic leading polynomial. By fixed nonzero complex rescalings of \(z,w\), and harmless multiplication of the factor by a constant, the scaled factor \(G_\tau\) has leading polynomial
\[
            G_0=z^2-2\cos\alpha\,zw+w^2-\sin^2\alpha ,
            \quad \alpha=\pi k/d,\quad (k,d)=1,\quad d\ge2 .
\]
Indeed normalize the two slopes to \(e^{\pm i\alpha}\), then choose the common scale by the constant term.

Scale the solutions in the same coordinates. Their equation becomes
\[
                    U_{zw}+\tau^L p_\tau U=0,\qquad
                    L=2a,\quad p_0\ne0
\]
with \(p_0\) a constant. Normalize by the lowest \(\tau\) powers, choosing two solutions \(U,V\) with independent initial spatial polynomials. For detail, two spatial coefficients of the original solutions have nonzero two-by-two minor at \(s=0\). Its order after scaling is finite. If the two normalized initial polynomials are proportional, subtract a constant multiple and divide out the new positive power of \(\tau\). This strictly decreases the order of that minor and therefore terminates. Each normalized solution is divisible by \(G_\tau\), since orders in \(\tau\) add in a product with nonzero polynomial initial terms.

## Chebyshev modes of the initial polynomials

Define \(J\) to integrate from 0 to \(z\) and from 0 to \(w\) in the two variables. Joint analyticity and the equation give, uniformly on fixed compact sets of scaled space,
\[
 U=A_\tau(z)-B_\tau(w)-\tau^L p_0 J U_0+O(\tau^{L+1}).
\]
Here the pure functions are the axis traces, with the shared constant counted once. At \(\tau=0\), \(U_0=A_0(z)-B_0(w)\) is a polynomial vanishing on the conic. Parametrize it by \(z=\cos\theta,\ w=\cos(\theta+\alpha)\). In the finite cosine series of \(A_0(\cos\theta)=B_0(\cos(\theta+\alpha))\) only frequencies \(n\) with \(n\alpha\in\pi\mathbb Z\) can survive by taking the odd part. Thus
\[
 U_0=\sum_{n\in d\mathbb N} a_n
      \big[T_n(z)-\cos(n\alpha)T_n(w)\big],
 \qquad T_n(\cos\theta)=\cos(n\theta).
\]
The sum is finite with no constant mode. Write \(b_n\) for the corresponding coefficients for \(V_0\). By subtracting a constant multiple if necessary we may assume the highest degrees \(N_U,N_V\) are different.

## Closing a deformed cycle

Fix generic real \(\theta\) and start at \(z_0=\cos\theta\). On \(G_0=0\) use the alternating steps
\[
 z_j=\cos(\theta+2j\alpha),\qquad
 w_j=\cos(\theta+(2j+1)\alpha),\qquad
 z_d=z_0 .
\]
Each pair \((z_j,w_j)\) and \((z_{j+1},w_j)\) belongs to the conic. Avoiding finitely many angles ensures both partials are nonzero at every pair. Keep \(z_0\) fixed and use the implicit function theorem successively to take the same steps on \(G_\tau=0\), solving for \(w_j(\tau)\) then \(z_{j+1}(\tau)\). The end \(z_d(\tau)\) is near \(z_0\) but is not assumed equal to it.

Write \(\mathcal S H=\sum_{j=0}^{d-1}[H(z_j,w_j)-H(z_{j+1},w_j)]\) at the original conic points. Evaluate the expansion of \(U\) on the deformed steps and take this signed sum. The pure terms telescope exactly, giving
\[
          A_\tau(z_0)-A_\tau(z_d(\tau))
              =\tau^L p_0\mathcal S J U_0+O(\tau^{L+1}).
\]
Since \(A_0'(z_0)\ne0\) for generic \(\theta\), the endpoint displacement is \(O(\tau^L)\). The analogous identity for \(V\) forces equality of the two leading displacements, hence equality of the ratios of \(\mathcal S J U_0\) and \(\mathcal S J V_0\) to the respective pure derivatives at \(z_0\).

For \(n\ge2\) a primitive of \(T_n\) at \(\cos t\) is
\[
 R_n(\cos t)=
 \frac{T_{n+1}(\cos t)}{2(n+1)}
   -\frac{T_{n-1}(\cos t)}{2(n-1)}
 =-\frac{\cos(nt)\cos t+n\sin(nt)\sin t}{n^2-1}.
\]
Thus for a mode \(T_n(z)-\cos(n\alpha)T_n(w)\), the double primitive modulo pure terms equals \(wR_n(z)-z\cos(n\alpha)R_n(w)\). At \((z_j,w_j)\) this is \(n\sin(n\theta)\sin\alpha/(n^2-1)\), and at \((z_{j+1},w_j)\) its negative. Pure terms cancel around the original closed cycle. The pure derivative is \(n\sin(n\theta)/\sin\theta\). Consequently
\[
 \left(\sum_n\frac{a_n n\sin(n\theta)}{n^2-1}\right)
 \left(\sum_n b_n n\sin(n\theta)\right)
 =
 \left(\sum_n\frac{b_n n\sin(n\theta)}{n^2-1}\right)
 \left(\sum_n a_n n\sin(n\theta)\right).
\]
This trigonometric identity is impossible at frequency \(N_U+N_V\), since \(1/(N_U^2-1)\ne1/(N_V^2-1)\). This contradiction proves persistence.

**Consequence.** In the [frequency interval endpoint alternative](frequency-interval-investigation.md) a singularity away from the critical parameters that actually prevents branch transport must now have spatial gcd order \(m\ge3\) and both phase orders at least \(2m\ge6\). The argument does not control an irreducible higher-order common factor, a critical hit, or a projected pinch.
