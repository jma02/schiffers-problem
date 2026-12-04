# A fixed noncircular obstacle for which compulsory material raises every eigenvalue

Fix the filled planar Jordan obstacle with interior \(D=f(\mathbb D)\), where
\[
 f(t)=c+a[(b+t)^m-b^m],\qquad a\ne0,\quad b>m,\quad m\ge3 .
\]
For each such **fixed, unmodified** obstacle there is a compact set \(E\Subset D\), independent of frequency and incidence, with
\[
 \lambda_j(D\setminus E)>\lambda_j(D)\quad\text{for every }j\ge1.
 \tag{1}
\]
Every admissible rival giving its full far field at a single prescribed traveling plane wave contains \(E\). In particular **no properly contained competitor of any shape** is possible for \(0<k^2\le\lambda_3(D\setminus E)\), uniformly over all incident directions. Thus the exclusion runs a positive distance beyond the third eigenvalue of the actual obstacle. For each fixed incident direction the separate [exterior-frequency theorem](../scratchpad/fixed-obstacle-discrete-wall-frequencies.md) excludes protruding rivals outside a locally finite set of positive frequencies. As a consequence there is also a nonempty open interval immediately above \(\sqrt{\lambda_3(D)}\) on which that direction identifies the fixed obstacle among all rivals. The width from this argument is qualitative and can depend on the direction.

## The set that every competitor must contain

John's analysis of power ovals shows that every rival contains the closure of the finite circle-reflection marks. The infinite reduced words give a Cantor subset on the invariant parameter circle \(|t+b|=\sqrt{b^2-1}\). Choose \(E\) to be the physical image of the binary subfamily below, inside the primary unit disk. John's argument includes the stronger fact that limit points themselves belong to the interior of any smooth rival. Closed inclusion suffices here. [Reflection marks from a single prescribed column](https://github.com/jma02/schiffers-problem/blob/main/scratchpad/polynomial-power-ovals.md) · [Positive-capacity subset](https://github.com/jma02/schiffers-problem/blob/main/scratchpad/power-oval-rival-continuation.md) · [Limit points in the material](https://github.com/jma02/schiffers-problem/blob/main/scratchpad/power-oval-all-limit-interiors.md)

The primary parameter disks have radius one and centers \(u_\ell=b(e^{2\pi i\ell/m}-1)\), with \(u_0=0\). Let \(S_i(t)=u_i+1/\overline{(t-u_i)}\) denote their circle inversions. On the closed unit disk the two maps \(S_0 S_1,S_0 S_{m-1}\) have disjoint compact images in the open disk. Their contraction constants are strictly below one by the separation of the primary disks. The inversion distance formula also gives a common positive *lower* distance ratio \(\ell\) for both maps. Their binary limit set lies on the invariant circle, since that circle meets the unit disk, is preserved by both maps, and iterated image diameters tend uniformly to zero. Applying the univalent \(f\) gives \(E\). The map and its inverse have bounded local derivatives on the closed unit disk and its image. In particular \(f\) has a positive lower distance ratio there by compactness and injectivity.

Give each level-\(q\) cylinder mass \(2^{-q}\). This is a deterministic construction of a test measure \(\mu\) on \(E\). Points whose word codes first differ after \(q\) symbols are separated by at least \(A\ell^q\) in physical distance for some \(A>0\). At a fixed code the mass of other codes first differing there is \(2^{-q-1}\). Thus the logarithmic potential of the measure is bounded above on its support, and its logarithmic energy is finite. This proves positive planar capacity without assigning any distribution to obstacles or incident directions.

## A true-domain eigenfunction cannot vanish on the marked circle arc

Suppose a nonzero Dirichlet eigenfunction on \(D\) vanishes quasi-everywhere on \(E\), meaning away from a set of zero Sobolev capacity. The finite-energy measure just constructed charges no such set. The restriction of the analytic eigenfunction to the invariant circular arc therefore has accumulating zeros at an ordinary interior point. It vanishes along the whole connected arc in \(D\). Its parameter precursor is the portion of the invariant circle inside the unit disk. Its endpoints on the true wall are \(p=(-1+i\sqrt{b^2-1})/b\) and \(\bar p\). The analytic Dirichlet wall allows local analytic extension of the eigenfunction at either endpoint.

Near \(p\) use \(t=(p-s)/(1-ps)\), \(s=x+iy\). The unit circle and the invariant circle become the two coordinate axes. For example \(b+t=(b+p)(1+\bar p s)/(1-ps)\), \(|b+p|=\sqrt{b^2-1}\). Write \(G=(f\circ t)'\) and \(H=|G|^2\). The continued eigenfunction \(v\) satisfies \(\Delta v+\lambda Hv=0\) and vanishes on both axes. We need the axis case of the [right-angle compatibility calculation](../scratchpad/orthogonal-crossings.md). Here is the short proof for one scalar mode.

The leading Taylor polynomial is a nonzero multiple of \(r^n\sin(n\theta)\) with even \(n\ge2\). The degree-\(n+1\) term is harmonic and vanishes on both axes, hence is zero. At degree \(n+2\), the angular part is a linear combination of \(\sin(n\theta)\) and \(\sin((n+2)\theta)\), by solving the forced angular equation with zero endpoint values. At degree \(n+4\) project the angular equation on \(\sin((n+4)\theta)\) on \(0\le\theta\le\pi/2\). The angular operator on that term has zero projection by integration by parts. In its source, the constant-potential times degree-\(n+2\) terms and the \(x^2,y^2\) quadratic terms have zero projection by sine orthogonality. The mixed quadratic term contributes a nonzero multiple of \(H_{xy}(0)\), since
\[
 \int_0^{\pi/2}\sin((n+4)\theta)\sin(n\theta)\sin(2\theta)\,d\theta
       =-\frac{n(n+4)}{6(n+1)(n+3)} .
\]
Thus \(H_{xy}(0)\) would be zero. In this chart
\[
 G(s)=C(1+\bar p s)^{m-1}(1-p s)^{-(m+1)},\qquad
 \frac{H_{xy}(0)}{H(0)}=-12m\Im(p^2)
                   =24m\frac{\sqrt{b^2-1}}{b^2}>0.
\]
Indeed the imaginary part of the quadratic coefficient of \(G/C\) is \(3m\Im(p^2)\). This contradiction proves the asserted injectivity of restriction to the marks on **every interior eigenspace**. [Independent calculation](orthogonal-circle-nodal-audit.md)

If equality held at some index \(j\) in (1), take the span of the first \(j\) Dirichlet modes on \(D\setminus E\), zero extended to \(D\). Choose a nonzero member orthogonal to all true-domain eigenfunctions strictly below \(\lambda_j(D)\). Its Rayleigh quotient has to equal \(\lambda_j(D)\), so it is an eigenfunction on \(D\) vanishing quasi-everywhere on \(E\), which was excluded. This proves (1), with multiplicities. The complement \(D\setminus E\) is connected. In the conformal disk the Cantor subset lies strictly inside a single circular arc and has no intervals. A path meeting that arc transversely in finitely many places can move each crossing into a neighboring gap.

For a strictly buried matching rival \(K\), its shell \(D\setminus K\) is connected: each point can reach the free connected collar of the true wall by following a path in the connected exterior of \(K\). Its two independent real physical phases would be Dirichlet eigenfunctions at \(k^2\), above its simple ground state. Every shell eigenvalue is strictly larger than its counterpart on \(D\setminus E\), by the same min–max argument and unique continuation on an open ball of \(K\setminus E\) in the connected enlarged domain. This proves the endpoint inclusion in the stated scattering consequence. A properly contained smooth rival touching the true wall is already excluded by the [same-side contact theorem](../scratchpad/contact-audit.md).

## A quantitative test from a finite matrix

Let \(G\) now denote any bounded smooth planar comparison domain containing \(E\) compactly. Let \(\lambda=\lambda_j(G)\), and let \(g>0\) be the difference to the next *distinct* eigenvalue. Normalize the positive measure \(\mu\) as above. Suppose \(\int|v|^2d\mu\le C_\mu\int_G|\nabla v|^2\) for \(v\in H^1_0(G)\) and let \(c_\lambda>0\) be the smallest eigenvalue of the matrix \((\int\phi_i\overline{\phi_j}\,d\mu)\) in an \(L^2(G)\)-orthonormal basis of the \(\lambda\)-eigenspace. Then
\[
 \lambda_j(G\setminus E)-\lambda\ \ge\
       \frac{c_\lambda g}{c_\lambda+C_\mu(g+\lambda)} .                  \tag{2}
\]
Choose a unit vector from the first \(j\) constrained modes orthogonal to all free modes strictly below \(\lambda\). Split it into \(v_0+v_+\) at and above \(\lambda\). If its Rayleigh excess is \(\eta\), then \(\|v_+\|_2^2\le\eta/g\) and \(\|\nabla v_+\|_2^2\le(1+\lambda/g)\eta\). The vector has zero trace on \(E\), so \(c_\lambda(1-\eta/g)\le\|v_0\|_{L^2(\mu)}^2=\|v_+\|_{L^2(\mu)}^2\le C_\mu(1+\lambda/g)\eta\). This yields (2). One may take \(C_\mu=\sup_{x\in E}\int G_G(x,y)\,d\mu(y)\), where \(G_G\) is the positive Dirichlet Green kernel of \(-\Delta\). Indeed its symmetric integral operator on \(L^2(\mu)\) is bounded by that number by the Schur test. The Dirichlet energy identity applied to the Green potential of a bounded density times \(\mu\) and energy duality give the trace estimate, first on smooth tests and then by closure.

**What worked.** The reflected marks are known from one incident wave. Their limit set has enough capacity to enter the Dirichlet space. Its location on a circle would still allow some eigenfunctions to vanish there. The incompatible fourth-order wall jets rule that out for all the eigenspaces of this particular fixed host.

**Where this stops.** The proof gives an increase at each eigenvalue, with no claim of a lower bound uniform in the eigenvalue index. Above the third threshold the shell may still have a multiple eigenvalue. A general smooth obstacle need not have a compulsory set on an arc with this boundary geometry. The following [cubic calculation](cubic-oval-enclosing-disk-gap.md) gives an explicit common-enclosure application of (2).

For two particular cubics, the estimates can be made numerical. One proof measures the increase above the third level of the actual oval. The other measures it above the third level of an enclosing disk, allowing some rivals that cross the true boundary. [Actual cubic](power-oval-third-gap.md) · [Enclosing disk](cubic-oval-enclosing-disk-gap.md) · [Capacity and ground-state bound](power-oval-capacitary-spectrum.md)
