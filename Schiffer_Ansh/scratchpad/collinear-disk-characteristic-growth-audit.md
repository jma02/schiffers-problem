# All-angle characteristic growth at the centers of a planar disk array

I independently checked the reduction behind [the characteristic-variable disk-array argument](collinear-disk-goursat.md). The earlier [positive real-ray proof](collinear-centers-growth-checkpoint.md) is a separate verification for parallel incidence.

## 1. The global two-variable sheet and its Goursat data

Denote \(z=x+iy,\ \zeta=x-iy,\ p=k^2/4\). The continued outgoing field \(w=U-I\) above the real center line extends as a single-valued holomorphic solution \(w_{z\zeta}=-p w\) on \(\mathbb H^+\times\mathbb H^-\). To establish this directly, contour-integrate the real-space outgoing kernel over a thin real contour enclosing the compact singularity carrier on that line. Coordinate factors \((z-y_0)(\zeta-\bar y_0)\) do not vanish anywhere when \(\Im z>\delta,\Im\zeta<-\delta\) and the contour is thinner than \(\delta\). These parameter sets are simply connected, so fix the kernel branch on the physical slice. It is the unique common extension on every overlapping product, since the physical open real slice is maximally totally real. Take the union as \(\delta\downarrow0\). For fixed \(\zeta_*\in\mathbb H^-\), its characteristic outgoing trace \(F(z)=w(z,\zeta_*)\) has \(\log^+|F(z)|\le C(1+\sqrt{|z|})\) at infinity uniformly in the *entire upper halfplane*, including sequences at arbitrarily small height. Indeed a fixed contour is valid outside a large \(z\)-semidisk at this fixed \(\zeta_*\), where both the contour and the origin are avoided and the determinations have uniformly bounded winding. Its kernel argument is \(O(\sqrt{|z|})\). The sheet agrees on the overlap high in the upper halfplane and hence throughout that exterior semidisk. The corresponding lower trace \(G(\zeta)=w(z_*,\zeta)\) has the analogous estimate. For real points not in the singular carrier, these traces also extend across the axis there, by the same contour construction locally with a notch around the point.

On each true zero circle with center \(c\), the holomorphic identity
\[
 w(c+a^2/(\zeta-c),\zeta)=-I(c+a^2/(\zeta-c),\zeta),\qquad \zeta\in\mathbb H^-
\]
follows from its physical upper semicircle, since the inversion maps the entire lower halfplane into the upper halfplane. This direction of inversion avoids any multivalued physical path.

Let \(X=z-z_*, Y=\zeta-\zeta_*\) and \(R(X,Y)=\sum_{m\ge0}(-pXY)^m/(m!)^2\). The Goursat formula for \(w\) is
\[
 w=w_*R(X,Y)
  +\int_{z_*}^z F'(s)R(z-s,Y)\,ds
  +\int_{\zeta_*}^\zeta G'(t)R(X,\zeta-t)\,dt .
\]
It satisfies both axis data, and differentiating in \(z,\zeta\) gives the PDE by \(R_{XY}=-pR\) and \(R(X,0)=R(0,Y)=1\). The power series or rectangular Picard iteration gives uniqueness on every finite product path. Integrating both integrals by parts expresses \(w\) as \(F(z)+G(\zeta)-w_*R\) and two undifferentiated-data integrals, with kernels \(R_X,R_Y\), respectively. Their signs do not affect the absolute-value bounds in the argument. In particular \(|R_Y(X,u)|\le C|X|\exp(C\sqrt{|X||u|})\), uniformly for finite complex arguments.

## 2. Check the sharp center constants through a vertical Volterra equation

Write \(d=d_x+i d_y\) with \(|d|=1\), \(I=\exp[\tfrac{ik}2(\bar d z+d\zeta)]\), \(z_i=c+a^2/(\zeta-c)\), and \(\zeta=x-ih\). After evaluating the Goursat formula at the zero circle, put the \(G(\zeta)\) term alone on the left, and choose the terminal part of its integration path on \(x-is,\ h\le s\le H\). Its kernel is bounded by
\[
 \frac C h \exp\!\left(C\sqrt{(s-h)/h}\right),
\]
since \(|z_i-z_*|\le C/h\) near the center. All other scattered-data terms cost at most \(\exp(C/\sqrt h)\) uniformly as \((x,h)\to(c,0)\): the initial \(G\)-path is compactly inside the lower halfplane, the \(F\)-integral has bounded \(\zeta\)-length and uses the outgoing trace at complex \(z\) infinity. The straight segment from \(z_*\) to \(z_i\) stays uniformly inside the upper halfplane until it is at large \(|z|\), even if the endpoint approaches horizontal infinity. Its length is \(O(1/h)\), whose polynomial cost is harmless.

The remaining explicit forcing is \(-I(z_i,\zeta)\). Setting \(\zeta-c=r e^{-i\theta}\), \(0<\theta<\pi\), gives
\[
 h\log |I(z_i,\zeta)|=-\frac{k a^2}{2}
       \sin\theta\,\Im(\bar d e^{i\theta})+o(1).
\]
Since \(-\sin\theta\sin(\theta-\arg d)\) has supremum \((1-d_x)/2\), this has sharp upper exponent \(a^2 B_-\) for \(B_-=k(1-d_x)/4\). Interchanging the two halves gives \(B_+=k(1+d_x)/4\).

For any \(E>a^2B_-\), divide the integral inequality by \(\exp(E/h)\). For \(h\le s\le2h\) the difference \(E/s-E/h\le-E(s-h)/(2h^2)\); after the change \(s-h=h^2v\) the kernel's relative integral is \(O_E(h)\). For \(2h\le s\le H\) the relative integral is bounded by \(Ch^{-1}\exp(C_H/\sqrt h-E/(2h))\). Thus \(\exp(E/h)\) times a constant is a true supersolution on a uniform small \(h\)-interval. Classical backwards Volterra comparison can also be obtained by taking the running supremum on compact intervals \(h\ge h_0>0\) and absorbing this factor \(<1/2\). Let \(E\downarrow a^2B_-\). If the limsup \(A_G(c)=\limsup_{\zeta\to c}(-\Im\zeta)\log^+|G(\zeta)|\) were smaller than \(a^2B_-\) when that constant is positive, use its measured smaller exponential upper bound in the same integral near \(c\); the part with \(s\) bounded away from zero costs at most \(\exp(C/\sqrt h)\). On the optimizing real angular approach the explicit forcing has the larger rate and cannot be cancelled. The zero constant needs only nonnegativity. Consequently
\[
 A_F(c)=a^2B_+,\qquad A_G(c)=a^2B_- .
\]
This calculation handles approaches arbitrarily tangent to the center line. The nonzero maximum of the two constants is \(k(1+|d_x|)/4\), including for perpendicular incidence.

## 3. Noncenters, finite indicators, and nesting

For \(x\ne c\) in the compact shrunken interval of a disk, the inverse point \(q=c+a^2/(x-c)\) is finite. In a neighborhood of \(x\) the inverted height is
\[
 \Im z_i=\frac{a^2 h}{(x'-c)^2+h^2}
       =\left(\frac{a^2}{(x-c)^2}+o(1)\right)h .
\]
All Goursat kernels for \(G(x'-ih)\) are now bounded on the finite path rectangles. For the incoming \(F\)-term descend to the inverse point on a vertical segment, taking its horizontal segment at a fixed positive height. For every \(\epsilon>0\) the limsup \(A_F(q)\), if finite, gives the uniform bound \(\exp((A_F(q)+\epsilon)/\Im z_i)\) on the terminal vertical piece, after absorbing a constant for its higher part. The same type of bound then holds for \(G\) itself, since its own terminal Volterra integral has bounded kernel; ordinary one-dimensional Gronwall costs only a constant on a fixed bounded interval. Hence \(A_G(x)\le (x-c)^2 A_F(q)/a^2\) and conversely \(A_F(x)\le (x-c)^2 A_G(q)/a^2\).

For clarity it is possible to prove finiteness before using these pointwise inequalities. The preceding supersolution gives uniform \(\exp(C/h)\) bounds in whole center neighborhoods. On the remaining compact noncentral portions of the shrunken intervals choose small fixed \(H\) so that all inverse heights are at least \(\Lambda s\) for \(s<H\), uniformly for \(\Lambda>1\); the shrunken radii are uniformly strictly less than the physical radii for the given finite array. All inverse coordinates there are bounded. The bounded-kernel Gronwall estimate just proved controls either characteristic trace at height \(h\) by a constant times the supremum of the opposite trace at heights \(\ge\Lambda h\) on a fixed compact region. Away from the shrunken intervals both traces extend regularly across the real axis. Combining the three regions gives \(M(h)\le C\exp(C/h)+C M(\Lambda h)\) for the two traces' compact-strip supremum; iteration gives \(\log M(h)=O(1/h)\). Suprema exclude complex infinity, which has its own square-root growth. Thus both upper semicontinuous indicators are globally finite and vanish outside the compact carrier.

With \(A=\max(A_F,A_G)\), the two inequalities give \(A(x)\le(r^2/a^2)A(q)\), \(r=|x-c|\). If positive, \(q\) lies inside a different disk and its boundary depth is strictly less than \(a^2/r-a\) by the positive gap. Thus \((r/a)\mathrm{depth}(q)<a-r\). The upper semicontinuous maximum of \(A/\mathrm{depth}^2\), over the compact shrunken intervals with depths bounded below, cannot occur at a noncenter. The exact center maximum then proves \(A(x)\le\max(B_+,B_-)\mathrm{depth}(x)^2\) everywhere. Applying this intrinsic function to either disk array at every center of the other yields mutual disk containments, hence equality.

**What worked.** The characteristic circle identity gives the explicit plane-wave forcing exactly on opposite complex halfplanes; the remaining outgoing-data integrals have only square-root logarithmic growth there. Solving the short vertical integral with its proper exponential weight controls all possible cancellations and is stable even in nearly horizontal approaches. I found no unresolved obstruction to every-incidence planar collinear uniqueness among disk arrays.

**Scope.** The characteristic-variable reduction uses the planar constant-coefficient Helmholtz equation. The positive real-ray proof for parallel incidence extends to balls in higher dimensions: after multiplying by \((r/a)^{(N-2)/2}\), the same kernel results and the additional radial powers cost only \(O(t)\) in the logarithmic bounds. The rival class in either disk/ball array identification is specified; the characteristic nesting proof uses that every rival supplies circle identities of its own.
