# One wave for obstacles spread over several disks

Suppose a planar sound-soft obstacle has one-sided \(C^{1,\mathrm{Dini}}\) boundary and connected exterior. Cover the solid by finitely many closed disks with centers \(c_i\) and radii \(2.125/k\). If
\[
 \sigma=\max_i\sum_{j\ne i}\frac{1}{\sqrt{k|c_i-c_j|}}\ \le 2^{-64},
\]
then its exact complex far field for **any one prescribed incident plane wave** determines it among all obstacles in this class. The cover is a hypothesis on the true solid alone. Each disk can hold several components, and the number of disks, the overall diameter and the total area are unbounded across the class. The separation constant is deliberately conservative. For two disks it asks for \(k|c_1-c_2|\ge 2^{128}\).

The single-disk result uses six supporting lines to trap a rival in a polygon \(P\) with \(\lambda_3(P)>k^2\). To apply that argument to a cloud one must both control the waves scattered between its pieces and prove that a possible disagreement stays inside *one* translated polygon. Merely counting all the modes of the union fails as the number of disks increases. [Single-disk proof and spectral certificate](179-radius.md) · [Interval and coupling verifier](176-separated-walls.py)

## How much can the local field change?

Scale to \(k=1\). At distance \(b=9/4\) from a center, write \(g_n\) for the Fourier coefficients of the scattered pressure and set \(\|g\|_+^2=\sum_n(1+|n|)|g_n|^2\). Let \(W_g\) be its outgoing continuation outside this circle. Write \(S_i h\) for the outgoing trace produced by scattering a regular incident solution \(h\) at the portion of solid in disk \(i\). Such a local input only needs to solve Helmholtz in a neighborhood of the filled disk. Its boundary value on the solid defines the outgoing exterior problem there.

For any such input,
\[
                   \|S_i h\|_+\le 512\|\gamma h\|_+.
\]
Indeed \(b<j_{0,1}\), so the regular solution minimizes the Helmholtz energy for given values on the reporting circle. Extend the total field by zero inside the solid and compare its energy with this minimum. The nonnegative real difference is \(-2\pi\sum_n t_n g_n\overline{(h_n+g_n)}\), where \(t_n=-2i/(\pi J_{|n|}(b) H_{|n|}^{(1)}(b))\). Multiply by \(1+16i\) and take real parts. The verifier checks
\[
 \Re[(1+16i)t_n]\ge (1+|n|)/2,\qquad
 |(1+16i)t_n|\le256(1+|n|).
\]
These bounds and Cauchy–Schwarz give the estimate. The orders \(0,\ldots,7\) use rational Bessel intervals. For \(n\ge8\) the recurrences give \(t_n=2n-bJ_{n+1}/J_n-bH_{n-1}/H_n\). The alternating series for \(J_n\) gives \(0<bJ_{n+1}/J_n\le 2b^2/(4(n+1)-b^2)\). The adjacent Hankel modulus ratio is at most one and \(\Im t_n<0\). These prove both bounds for every remaining order. Existence of the local scattering solution uses connectedness of its exterior. Any enclosed fluid component left by a single portion would also be enclosed by the full solid, since the other portions lie outside its disk. [Energy comparison in the manuscript](../../finite_list_short.tex) · [Bessel recurrences](https://dlmf.nist.gov/10.6)

Let \(Y(w;x)\) be the largest absolute value among \(w\) and its first and second derivatives in any real unit directions (including mixed derivatives) at \(x\). With \(r\) measured from the reporting center, we will use
\[
 Y(W_g;x)\le
 \begin{cases}
       16384\|g\|_+ & r\ge 5/2,\\
       64r^{-1/2}\|g\|_+ & r\ge32 .
 \end{cases}
\]
Here are the kernel estimates. Write \(M_j(s)=|H_j^{(1)}(s)|\). Each unit directional derivative of \(H_n(r)e^{in\theta}\) is a linear combination of its two adjacent orders with coefficients of absolute value \(1/2\). Iteration and monotonicity in order bound every ordered derivative of \(H_0\) of degree \(j\) by \(M_j\). The scaled outgoing derivative \(T_n=bH_n'/H_n\) has \(\|T\|_{+\to-}\le4\), where the minus norm uses reciprocal weights. For order zero the verifier checks the ratio at \(b\); the other orders follow from \(|T_n|\le |n|+b\). In Green's formula on the circle the angular plus norm of the differentiated kernel is bounded by its angular \(H^1\) norm; a tangential derivative costs at most \(bM_{j+1}\). Pair its normal derivative with \(g\) in angular \(L^2\). Since \(M_n\) decreases in its radial argument, the resulting bound for \(j\le2\) is
\[
 (\pi/2)\{4(M_j(r-b)+bM_{j+1}(r-b))+bM_{j+1}(r-b)\}\|g\|_+
 \le 25M_3(r-b)\|g\|_+ .
\]
The rational tests give \(M_3(1/4)<650\), \(M_3(3)<1\). For \(r\ge32\), \(s=r-b\ge r/2\), and \(sM_3(s)^2\) decreases for \(s\ge3\), giving \(M_3(s)\le\sqrt{6/r}\). [Scaled Hankel monotonicity](161-shifted-enclosure.md) · [Nicholson integral](https://dlmf.nist.gov/10.9.E30)

## Sum the interactions, then look for a rival wall

Put \(p=e^{ix\cdot d}\). The physical outgoing traces solve
\[
 g_i=S_i h_i,\qquad h_i=p+\sum_{j\ne i}W_{g_j}.
\]
For a point within 32 of \(c_i\) its distance from \(c_j\) exceeds half the center separation. The far kernel bound thus gives \(Y(h_i-p;x)\le100\sigma\max_j\|g_j\|_+\). On the reporting circle the plus norm of a trace is at most three times the supremum of its value and unit first derivatives, by the angular \(H^1\) bound. The linear interaction operator on the product of trace spaces has norm at most \(153600\sigma<1/2\). Its convergent geometric series solves these equations. Each \(W_{g_i}\) continues to the native outgoing solution outside solid \(i\), by matching its trace to the isolated scattering solution for \(h_i\). Adding these continuations gives the required physical field, since it is outgoing after removal of \(p\) and has zero pressure on every wall.

Parseval and Cauchy–Schwarz give \(\|\gamma p\|_+^2\le1+b/\sqrt2<4\). Consequently \(\max_i\|g_i\|_+\le2048\). Relative to the isolated solution \(p+W_{S_i p}\), the change in the local incident field and its derivatives is at most \(204800\sigma\) on the 32-disk. The change in the local outgoing trace has norm at most \(1536\cdot204800\sigma\). In the annulus \(5/2\le r_i\le32\) the total field and all its first and second unit directional derivatives therefore change by at most
\[
                 e=(1+16384\cdot1536)\,204800\sigma .
\]
Our unnormalized support normals \(v\) and tangents \(\tau\) have squared length less than two. Hence each of \(U,U_\tau,U_{\tau\tau},U_v\) changes by at most \(2e<2^{-20}\).

Where every \(r_i\ge32\), choose a nearest center. Then \(r_j\ge |c_i-c_j|/2\) for every \(j\ne i\), again giving a bound \(204800\sigma\) for their total contribution. The isolated scattered field is below \(0.96187\) in modulus there. Adding the change in its own radiation and the other radiators leaves the full scattered modulus below \(0.96187+e<1\). Thus the connected region outside all the 32-disks has nonzero true pressure. A matching rival cannot reach it: following a fluid path in this region from infinity to a first rival wall point would give zero true pressure by equality in the common exterior. The same argument by continuity at each circle excludes wall contact there.

Inside any occupied 32-disk a line supporting the local portion of a rival has a free outward ray until it leaves that disk, provided the true local disk lies strictly behind the line. At the exit it touches the region just proved common. Along this ray and on the local exterior side the two fields agree. At a first contact they must satisfy \(U=U_\tau=0\), \(U_{\tau\tau}=sU_v\) with real \(s\ge0\), including at a singular zero where \(U_{\tau\tau}=0\). The translated isolated field differs from the unit-center calculation by a constant phase. After removing it, the verifier excludes these conditions even if all four readings are changed by independent complex errors of modulus \(2^{-20}\). In the two-reading test this increases the uncertainty of a linear combination by the error times the sum of its coefficient moduli. In the curvature test it enlarges each of the three re-centered complex means by the same coefficient-weighted amount. This controls *all* possible curvatures and errors; the coefficient covariance for the isolated field is unchanged. The first three representative sides and their reflections are checked before using them to restrict the domain for the fourth side. With the error included, the four final subdivision levels had respectively 243, 302,748, 1,043, and one boxes; every one passed. Run the verifier with no arguments to check all constants and all four sides in this order.

Both obstacles now lie strictly inside the union of the translated polygons. Its outside is connected, hence belongs to their common exterior. If the obstacles differ, a bounded connected discrepancy domain exists after choosing which candidate's field to use, and it lies in a single polygon. Its two independent real pressure phases and its strictly lower Dirichlet ground state demand three modes at or below one inside that polygon, in contradiction to the verified count of two. This proves the claim.

The global size restriction has disappeared for widely separated pieces. For an arbitrary connected obstacle the single-disk bound is still \(2.125/k\). For nearby pieces the incoming field on one piece may differ substantially from the illuminating plane. Neither part of this proof bounds that error for general obstacles.
