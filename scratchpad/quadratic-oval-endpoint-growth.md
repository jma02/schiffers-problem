# Endpoint growth identifies the scale and orientation of the quadratic oval

Consider the planar domain \(D=\{c+a(t+t^2/K): |t|<1\}\), where \(a,c\in\mathbb C,\ a\ne0,\ K>4\). The [least convex carrier theorem](even-dimensional-wall-monodromy.md) determines the unoriented segment with endpoints \(c,c-a/K\) from the full complex far field of one prescribed real traveling wave at any \(k>0\). The following estimates separate these endpoints and determine \(|a|\) at \(c\). Together they identify every template in this family, without knowing scale, rotation, translation, or \(K\). This is a conclusion within the specified family.

## Physical characteristic traces in an exterior half-plane

At either candidate endpoint \(e\) use the orientation-preserving physical coordinate change sending \(e\) to zero and the outward unit vector of the segment there to \(+1\). Write \(z=x+iy,\ w=x-iy\) for the independent characteristic coordinates in this frame, \(d=d_x+i d_y\) for the incident direction there, and normalize each total by its known constant incident phase at the new origin. The segment is now \([-\eta,0]\) with \(\eta>0\) its measured length. The scattered wave and its real-space conjugate extend holomorphically to \(\{\Re z>0,\ \Re w>0\}\). Indeed any compact access path in this product stays in \(\{\Re z,\Re w>\epsilon\}\) for some \(\epsilon>0\). Take a smooth Green layer closely enclosing the segment to its left, with all source points of real part \(<\epsilon\); the principal logarithms of \(z-y,w-\bar y\) are then holomorphic throughout those half-planes. Shrinking \(\epsilon\) gives consistent germs by uniqueness from their common real physical exterior. This determines the lifts from the measured column.

Choose a fixed large positive real anchor \(L\). Write \(W_\sigma\) for the scattered lifts, \(\sigma=+1\) outgoing or \(\sigma=-1\) its real-space conjugate, so the signed incident is \(I_\sigma=\exp(i\sigma k(\bar d z+d w)/2)\). Put \(P_\sigma(z)=W_\sigma(z,L),\ Q_\sigma(w)=W_\sigma(L,w)\). In either variable in the right half-plane at large argument on closed subsectors about the positive real ray, both traces are \(O(\exp(C\sqrt{|\cdot|}))\). Use any fixed enclosing layer with \(L\) outside the enclosure; the varying coordinate is large in that sector, the fixed distance factor is bounded above and away from zero, and the square roots of the source distances are of size \(O(\sqrt{|\cdot|})\) on bounded argument determinations. Fixed powers from differentiating the kernel can be absorbed in the bound. [Physical Goursat trace and growth estimates](../Schiffer_Ansh/scratchpad/collinear-disk-goursat.md)

All estimates use the characteristic formula for the **scattered** field (suppress \(\sigma\)):
\[
\begin{split}
 W(z,w)={}&P(z)+Q(w)-W(L,L)\mathcal R(z-L,w-L)\\
 &+\int_L^z \mathcal R_u(z-s,w-L)P(s)\,ds
 +\int_L^w \mathcal R_v(z-L,w-s)Q(s)\,ds,\\
 \mathcal R(u,v)={}&\sum_{j\ge0}(-k^2uv/4)^j/(j!)^2 .
\end{split}
\tag{1}
\]
It follows by integrating the Riemann formula by parts, or by checking \(\partial_z\partial_w W=-(k^2/4)W\) and both characteristic initial values. The paths lie in their respective half-planes. The kernel and its first derivatives have bounds \(e^{C\sqrt{|uv|}},\ C|v|e^{C\sqrt{|uv|}},\ C|u|e^{C\sqrt{|uv|}}\), respectively, by their convergent series.

## Direct endpoint \(e=c\)

In this frame the map is \(f(t)=A t+\eta t^2\) with \(A=|a|>0\). Let \(\tau(z)\) be the inverse near \(z=0\) with \(\tau(0)=0\). The complex wall identity has the branch
\[
  w=S(z)=f(1/\tau(z))
     =\eta A^2 z^{-2}+O(z^{-1}) .
 \tag{2}
\]
For small \(z\) in \(|\arg z|<\pi/8\) the actual half-plane lifts satisfy \(I_\sigma(z,S(z))+W_\sigma(z,S(z))=0\). Indeed \(t=v e^{i\phi}\), \(v>0,\ |\phi|<\pi/4\), gives \(\Re f(t),\Re f(1/t)>0\). This connected sector contains real-physical wall seeds at \(v=1\) and supplies the identity on the whole sector by analyticity in \(t\). The small \(\tau(z)\) above is in this sector and \(S(z)\) tends to infinity in a closed subsector of the right half-plane on any fixed such ray.

For each \(|\theta|<\pi/8\) define the measured rate
\[
 B_\sigma(\theta)=\limsup_{r\downarrow0} r^2\log^+|P_\sigma(r e^{i\theta})| .
\]
Then
\[
 B_\sigma(\theta)
   =\max\!\left(0,-\frac{\sigma k}{2}\Im\!\left(d\,\eta A^2e^{-2i\theta}\right)\right).
 \tag{3}
\]
To prove it set \(z(r)=r e^{i\theta},\,0<r\le r_0\). Insert \(w=S(z(r))\) in (1) and use the zero identity. In the \(P\) integral go from \(L\) to \(z(r_0)\) along a fixed compact path and then down the ray. Write \(p(r)=P(z(r))\). The resulting Volterra equation has the form
\[
 p(r)=-I_\sigma(z(r),S(z(r)))+O(e^{C/r})
             +\int_r^{r_0} M(r,s)p(s)\,ds,\qquad
 |M(r,s)|\le C r^{-2}e^{C\sqrt{s-r}/r}.
 \tag{4}
\]
Indeed \(|S(z(r))|\asymp r^{-2}\) and the kernel bound gives (4) on the ray and \(O(e^{C/r})\) on the compact \(P\) segment. For the \(Q\) integral use a straight or piecewise path from \(L\) to \(S(z(r))\) in a fixed closed right subsector, of length \(O(r^{-2})\) and modulus \(O(r^{-2})\). Its compact part stays away from the carrier and its large part has \(|Q|\le e^{C/r}\) by the far trace estimate. The kernel there costs at most \(C e^{C/r}\) since \(z(r)-L\) is bounded. The direct \(Q\) and \(\mathcal R\) terms have the same bound.

Let \(b\) be the right side of (3). The logarithm of the incident modulus is its corresponding *signed* coefficient divided by \(r^2\), plus \(O(1/r)\), by (2). For each \(b'>b\) the weight \(e^{-b'/r^2}\) makes the first two forcing terms bounded. It also makes the integral contractive near zero. On \(r\le s\le2r\),
\[
 \frac{C\sqrt{s-r}}r+b'/s^2-b'/r^2
          \le O(r)-c_{b'}(s-r)/r^3
\]
by Young's inequality. The resulting kernel integral is \(O(r)\). For \(s\ge2r\) it costs \(O(r^{-2}e^{C/r-3b'/(4r^2)})\). Taking suprema over \(r\ge r_{\min}>0\), absorbing at sufficiently small radii, and letting \(r_{\min}\downarrow0\) proves \(B_\sigma\le b'\), hence \(B_\sigma\le b\). When \(b>0\), a strict inequality \(B_\sigma<b\) would give \(|p(s)|\le C e^{b''/s^2}\) for some \(0<b''<b\). The other terms in (4), including its integral, then grow at most as \(C r^{-2} e^{b''/r^2+C/r}\), too slowly to cancel the incident along this ray. This proves (3), including \(b=0\) by the upper bound.

Choose a \(\theta\) with \(|\theta|<\pi/8\) and \(\Im(d e^{-2i\theta})\ne0\), possible for every physical direction. The larger of the two measured rates determines \(A^2=2\max_\sigma B_\sigma(\theta)/(k\eta|\Im(d e^{-2i\theta})|)\). Thus there is at most one scale, and one \(K=A/\eta\), per choice of the direct endpoint.

## Other endpoint \(e=c-a/K\)

At this endpoint the two normalized traces instead have at most polynomial growth from the outward side and both rates vanish. To see this, use the real acnode in the [segment proof](even-dimensional-wall-monodromy.md). In the frame here the original segment lies to the left of zero. The real branches of the complex wall reach \(z=w=0\) through positive real \(z,w\) from the transformed physical leftmost seed; the two possible approaches are exchanged by \(t\mapsto1/t\). Before this translation and rotation those paths were \(t\in[-1,p_*]\) and their reciprocals; both coordinate paths stayed strictly left of \(-1/K\) up to the endpoint, where \(p_*^2+Kp_*+1=0,\ |p_*|<1\). Consequently on a small right cone about the positive axis there is a fixed real-coefficient holomorphic germ \(S(z)=\Lambda z+O(z^2)\), \(\Lambda=p_*^{-2}>1\), such that
\[
       I_\sigma(z,S(z))+W_\sigma(z,S(z))=0,\qquad
       I_\sigma(S(z),z)+W_\sigma(S(z),z)=0 .
 \tag{5}
\]
Both identities apply to the *same physical determinations* (1): the real trajectories used the positive characteristic half-planes, and a sufficiently small complex cone about their endpoint stays in those half-planes. The second identity uses parameter \(1/t\), which interchanges \(f(t),f(1/t)\) on the same real-analytic zero oval. This argument covers the whole cone by the one-variable identity theorem and does not continue through zero.

Use the local real-coefficient linearizing coordinate \(h\) with \(h(0)=0,\ h'(0)=1,\ h(S(z))=\Lambda h(z)\). For example, the attracting inverse \(T=S^{-1}\) has \(|T(z)|\le q|z|\) on a small disk for a fixed \(1/\Lambda<q<1/\sqrt\Lambda\). The successive differences of \(\Lambda^j T^{\circ j}(z)\) are \(O((\Lambda q^2)^j|z|^2)\). Hence they converge there to such a holomorphic \(h\) with unit derivative, which has an analytic inverse. For angles \(\vartheta\) in a fixed closed right cone containing \([-\pi/8,\pi/8]\) in its interior and a sufficiently small \(R_0\), put
\[
         z_\vartheta(r)=h^{-1}(r e^{i\vartheta}).
\]
Then \(S(z_\vartheta(r))=z_\vartheta(\Lambda r)\), and the paths for \(0<r\le\Lambda R_0\) stay in the half-plane with bounded speeds, uniformly in \(\vartheta\).

Suppress the angle and \(\sigma\), and define \(p(r)=P(z_\vartheta(r)),\ q(r)=Q(z_\vartheta(r))\). In (1) with the first identity (5), go along fixed compact accesses from \(L\) to \(z_\vartheta(R_0)\) for the first variable and to \(z_\vartheta(\Lambda R_0)\) for the second; then continue on their respective \(r\)-curves. These accesses can be chosen uniformly within a compact subset of the right half-plane. Here both characteristic arguments are bounded, so all kernels and the incident term are bounded. Thus
\[
 |p(r)|\le C+|q(\Lambda r)|
                 +C\int_r^{R_0}|p(s)|\,ds
                 +C\int_{\Lambda r}^{\Lambda R_0}|q(s)|\,ds .
\]
The interchanged identity gives the same inequality with \(p,q\) switched. For \(M(r)=\max(1,\sup_{r\le s\le\Lambda R_0}(|p(s)|+|q(s)|))\), Grönwall on \([r,R_0]\) with forcing controlled by \(C M(\Lambda r)\) gives \(M(r)\le C' M(\Lambda r)\). This applies for each fixed angle with constants uniform across the cone; positive radii in \([R_0,\Lambda R_0]\) furnish a uniform starting bound. Iteration gives \(M(r)\le C r^{-N}\) for some finite \(N\), uniformly there. Every sufficiently short straight ray of angle \(|\theta|<\pi/8\) lies in this parametrized cone since \(h'(0)=1\). It follows that the two \(B_\sigma(\theta)\) computed on this side are zero.

Exactly one end of the measured segment therefore has the positive rate (3) for one of the signed waves. This end is \(c\); the segment's outward direction there gives \(a/|a|\), and (3) yields \(|a|\) and \(K\). The method uses the exact continued column. No stability of the endpoint rates under noisy angular data is asserted.
