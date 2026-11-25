# An explicit depth cost at the first disk dipole

Let \(B\) be the open planar unit disk and \(H\subset B\) the open inside of a Jordan curve with \(\bar H\subset\bar B\). Its boundary may be piecewise smooth. Put \(a=j_{1,1}\) and suppose \(\lambda_3(H)\le a^2+\delta\), counting multiplicity. If \(0<\delta\le10^{-9}\), then
\[
       B_{1-4000\sqrt\delta}\subset H .
\]
The constant is universal and the center is that of the enclosing disk.

Put \(b^2=\lambda_4(B)=j_{2,1}^2\). The first three zero-extended Dirichlet modes on \(H\) span a space of Rayleigh quotients at most \(k^2=a^2+\delta\). Its subspace orthogonal to the disk ground state maps injectively into the two-dimensional disk dipole space under orthogonal projection, because \(k^2<b^2\). It has dimension at least two, so it maps onto that space. Choose lifts \(f_i\) of two orthonormal real disk dipoles \(g_i\). For \(e_i=f_i-g_i\), orthogonality gives \(\|\nabla e_i\|_2^2\le \delta+k^2\|e_i\|_2^2\), while \(b^2\|e_i\|_2^2\le\|\nabla e_i\|_2^2\). The brackets \(3.8<a<4\), \(b>5\) give
\[
      \int_B|\nabla e|^2
        \le \frac{2b^2\delta}{b^2-k^2}<7\delta,
        \qquad e=(e_1,e_2).
\]
Indeed \(k^2<17\) and \(2\cdot25/(25-17)<7\). [Disk eigenvalue brackets, Experiment 8](../Schiffer_Ansh/scratchpad/soft-angular-threshold-margin.md)

Let \(h=\sup_{B\setminus H}(1-|x|)\), using zero when the complement in \(B\) is empty, and set \(s=\min(h,1/4)\). Assume \(s>0\). The exterior of the closed Jordan solid is path connected and accumulates on its whole boundary. A path in this exterior thus reaches from outside \(B\) to depth greater than \(s/2\). At a point \(z\) of depth \(s/2\) on the path, follow it back toward the exterior until its first exit from the radius-\(s/16\) ball about \(z\). This gives a compact connected set \(E\) of diameter at least \(s/16\) disjoint from \(\bar H\). The depths on \(E\) are in \([7s/16,9s/16]\).

The two normalized dipoles have paired magnitude \(|(g_1,g_2)|=c_0J_1(a|x|)\), where \(c_0\ge\sqrt{2/\pi}>7/10\). Indeed \(|J_1|\le1\) by the real integral formula and \(\int_B\cos^2\theta=\pi/2\). In the interval \([2.87,a]\), positivity of \(J_1\) before its first zero and \(J_0'=-J_1\) give \(J_1'=J_0-J_1/t\le J_0(2.87)<-1/6\). The final bound is certified in the disk calculation below. On \(E\) one has \(a|x|\ge3.8(1-9/64)>2.87\). The simple integral from \(a|x|\) to \(a\) gives
\[
    |e|=|(g_1,g_2)|\ge (7/10)(3.8/6)(7s/16)>s/8
             \quad\hbox{on }E.
\]
The lifts vanish in an open neighborhood of \(E\). [Certified Bessel sign and derivative bounds, planar estimate](../Schiffer_Ansh/scratchpad/soft-angular-threshold-margin.md)

Choose a radial Lipschitz cutoff \(\chi\) about \(z\), equal to one through radius \(s/16\), linear down to zero at \(s/8\) and zero beyond. The projection of \(E\) onto one of the coordinate axes has length at least \(s/(16\sqrt2)>s/24\). On almost every perpendicular line through that interval, \(F=\chi |e|\) attains at least \(s/8\) on \(E\) and goes to zero at distance at most \(s/4\). Sobolev line representatives have the indicated value at the point of \(E\) since \(e\) is smooth on a neighborhood there. The one-dimensional Cauchy–Schwarz inequality followed by integration over the projection gives
\[
               \int |\nabla F|^2\ge
                \frac{s}{24}\frac{(s/8)^2}{s/4}
                    =\frac{s^2}{384}.
\]
On the cutoff support one has \(1-|x|\le5s/8<s\) and \(|x|>1/2\). The one-dimensional Hardy inequality from the zero trace at radius one, with \(1/2<r<1\) for the polar-area weight, gives
\[
 \int_{1/2<|x|<1}\frac{|e|^2}{(1-|x|)^2}
                 \le 8 \int_{1/2<|x|<1}|\partial_r e|^2 .
\]
Thus
\[
 \int|\nabla F|^2
    \le 2\int |\nabla e|^2 + (512/s^2)\int_{B(z,s/8)}|e|^2
    \le 4098\int_B|\nabla e|^2 .
\]
Combining these inequalities yields \(s^2 <384\cdot4098\cdot7\,\delta <4000^2\delta\). For \(\delta\le10^{-9}\) the last bound on \(s\) is strictly below \(1/4\), so \(s=h\). This proves the asserted centered subdisk inclusion. The same proof by sending \(\delta\downarrow0\) covers the endpoint \(\lambda_3(H)\le a^2\).
