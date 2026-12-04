# A positive-capacity common core improves a disk or ball enclosure

Let two possible sound-soft generators of the same traveling-plane far field be contained in a closed ball \(B\), whose open interior is denoted \(B^\circ\). Suppose their common material contains a compact set \(E\Subset B^\circ\) of positive Sobolev \(H^1\) capacity. All dimensions \(n\ge2\) are allowed. Two different generators require
\[
             k^2\ \ge\ \lambda_3(B^\circ\setminus E)
                        \ >\ \lambda_3(B^\circ).
\]
The gain in the strict inequality depends only on the ball and the compulsory material. For the specific planar cubic below we prove a numerical gain in squared wavenumber of more than \(1/64\), uniform over all incident directions.

For the first inequality use a bounded nonempty discrepancy component supplied by [the two-obstacle argument](../two_wave.tex). It is fluid for one of the generators, lies inside the ball, and avoids their common material. Both real phases of its physical field give independent Dirichlet eigenfunctions there. Since it is connected its ground state is simple and lies strictly lower, so its third eigenvalue is at most \(k^2\).

For the strict gain suppose equality held, and zero extend the first three constrained modes to the ball. The span has a subspace of dimension at least two orthogonal to the ground state. Every element there must attain the unconstrained second eigenvalue, which equals the third and is the first angular dipole. Hence \(E\) is contained, except for a capacity-zero set, in the simultaneous zeros of two independent dipoles. Their common radial factor has no zero in the open ball away from the center, and the dipoles vanish jointly on the intersection of two independent linear hyperplanes through the center. This set has zero \(H^1\) capacity. For example, in its two normal coordinates use a cutoff equal to one up to radius \(\epsilon^2\), decreasing linearly in log radius to zero at radius \(\epsilon\), and localize the remaining coordinates in a fixed box. Its energy is \(O(1/|\log\epsilon|)\) and its squared mass tends to zero. This contradicts the assumption on \(E\). The same two-dipole observation appeared previously in the [limiting-screen argument](three-dimensional-signs.md). Here a prescribed common core yields a fixed-domain comparison, and the explicit estimate below uses its reconstructed location.

## A cubic with certified constants

Take the true wall \(z=f(t)=t+t^2/4+t^3/48,\ |t|=1\), and \(B=\overline B(0,R)\), \(R=61/48\). Every point of the true solid is in \(B\). This is the power oval \(m=3,b=4,a=1/48,c=0\). At all \(k,d\) the measured reflection marks force every rival to contain the same binary Cantor set \(E\) in its interior. [Definition and source of the marks](compulsory-cantor-spectral-gap.md)

Use \(T_\pm=S_0 S_\pm\) in the unit parameter disk, with \(u_\pm=-6\pm2\sqrt3\,i\). Both maps send it into the disks of radius \(1/180\) about \(u_\pm/48\). In fact on \(|t|\le1\) the first inversion differs from \(u_\pm\) by at most \(1/(\sqrt{48}-1)\). The second inversion changes that distance by the reciprocal product of the two radii from zero. This gives an error at most \(1/[(\sqrt{48}-1)\sqrt{48}(\sqrt{48}-1/(\sqrt{48}-1))]<1/180\). Thus each parameter limit has modulus \(<0.15\), real part close to \(-1/8\), and first-image sets in the parameter disk have separation \(>0.133\). In physical coordinates \(|f(t)-t|\le0.15^2/4+0.15^3/48<0.00570\). In particular for every \(z\in E\),
\[
                         |z|<0.156,\qquad |\Re z|>0.113 .
\]
The two inversions making up each \(T\) each have lower distance ratio \(1/8^2\) on the inputs used, by the inversion distance formula and the upper bounds \(1+\sqrt{48}<8\) and \(\sqrt{48}+1/(\sqrt{48}-1)<8\). On \(|t|\le0.15\) the map \(f\) has lower distance ratio \(>0.92\), by integrating its derivative on the straight segment and bounding \(|f'-1|\). Thus physical points whose first distinct symbols follow \(q\ge0\) common symbols are separated by more than \(0.12\,8^{-4q}\).

For the measure assigning equal mass to the two child cylinders, the positive disk Green kernel gives
\[
 C_\mu=\sup_{z\in E}\int G_{B^\circ}(z,w)d\mu(w)
 \le\frac{\log(1.30/0.12)+4\log 8}{2\pi}<1.72 .
\]
Indeed the numerator in the disk Green ratio is \(|R^2-z\bar w|/R<1.30\), and the mass with common prefix exactly \(q\) is \(2^{-q-1}\), of mean \(q=1\).

Put \(j=j_{1,1}\), the first positive zero of \(J_1\), and \(\lambda=j^2/R^2\). Let \(g=(j_{2,1}^2-j^2)/R^2\) be the gap to the next distinct disk eigenvalue. In the first three modes of \(B^\circ\setminus E\) choose a unit combination orthogonal in the free disk to the ground state and to the \(y\)-dipole. Its projection to the free dipole eigenspace is then a multiple of the normalized \(x\)-dipole
\[
 u_x(z)=N J_1(j|z|/R)\Re(z)/|z|,
 \qquad N^2=2/(\pi R^2 J_2(j)^2).
\]
This extra orthogonality is available at index three. On the marked set \(j|z|/R<0.48\), so \(J_1(x)\ge x/2-x^3/16>0.485x\) there. The Bessel root brackets and normalization verified below give \(9<\lambda<9.2,\ g>7.1,\ N^2>12/(\pi R^2)\). Consequently
\[
       \int |u_x|^2d\mu\ >\
       \frac{12}{\pi R^2}(0.485)^2\,9\,(0.113)^2\ >\frac1{16}.
\]
Applying the projection inequality from the [finite-matrix bound](compulsory-cantor-spectral-gap.md) on this one retained dipole gives
\[
            \lambda_3(B^\circ\setminus E)-\lambda
             > \frac{7.1}{1+16(1.72)(7.1+9.2)} >\frac1{64}.
\]
The displayed fraction is increasing in \(g\) and decreasing in \(\lambda,C_\mu\). The independent normalization follows from the usual Bessel integral at a Dirichlet root. Critical strict inequalities, including the root identification and the two numerical gain comparisons, are checked by [the exact rational verifier](cubic_enclosure_gap_check.py) and [its independent proof](cubic-enclosure-gap-audit.md).

Every \(0<k\le\sqrt{(48j_{1,1}/61)^2+1/64}\) and every incident direction therefore distinguish this fixed cubic from every distinct admissible rival in \(B\). A rival may protrude outside the true oval and may have arbitrarily many smooth components. This is a common ball constraint. There is also a conclusion without prescribing the rival's size: if the rival misses an open part of the true solid and the complement of the union of the two solids is connected, a component of \(D\setminus K\) provides the same three trials, entirely in \(B^\circ\setminus E\). On its piece of the true boundary the actual field for \(K\) is zero by exterior equality, and on the remainder it has its own zero boundary condition. Signed level truncations justify the Dirichlet test even at seams. Thus every such comparison is excluded on the same interval. A rival strictly enclosing the true obstacle need not furnish that chamber.

**What worked.** The first three comparison modes allow two orthogonality conditions, leaving the dipole pointing toward the known material. Its amplitude there has an explicit positive lower bound. The gain depends on the geometric location and capacity of the marks, without knowing a radius for a ball inside the rival.

**Limit.** This scalar estimate concerns the stated enclosure or accessible joint exterior. It supplies no unconditional exclusion of a large enclosing competitor. The unrestricted third-eigenvalue increase for competitors *inside the true wall* uses a separate right-angle argument on the oval itself.
