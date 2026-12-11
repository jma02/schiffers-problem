# A small opposite characteristic excludes a rival, even along separated scales

Let \(f(w)=a w+b_0+\sum_{j=1}^p b_j w^{-j}\), \(a b_p\ne0,\ p\ge2\), be the regular univalent exterior chart of a planar sound-soft Jordan host. Fix one prescribed traveling plane and \(k>0\). All comparisons use the full complex far-field column.

**Consequence.** Suppose an analytic Jordan component of a matching rival has a regular exterior chart \(g\). If \(g\) continues from an arc through the punctured parameter disk to an isolated singularity at \(t_0\), then the following are impossible:

* a pole at any \(0<|t_0|<1\),
* an isolated essential singularity at any \(|t_0|<1\), including zero, of any order.

Here the access through \(0<|t|<1\) is along one regular analytic continuation path, and at its end a whole punctured disk about \(t_0\) must carry the single-valued holomorphic determination. Other singularities away from the access and the final disk are allowed. The component can be the principal body or an optional oval. In particular if its exterior chart extends meromorphically to \(\mathbb C^*\), the component must be the original wall. Nonzero poles are excluded, then the isolated singularity at zero must be a pole or removable, leaving a finite Laurent map and an algebraic arc. Apply the [one-arc conclusion](no-algebraic-arc-on-any-distinct-principal-wall.md).

A more general zero-track test below only requires local holomorphic graphs on logarithmic rectangles. In particular the opposite coordinate need not converge. We use the notation \(X=f(w),Y=f^\#(v)\), where \(f^\#\) conjugates the coefficients, and \(U(w,v)\) is the native total on its log cover.

## 1. A lower bound at every sufficiently small radius

Fix an ordinary \(w_0\) and a bounded determination of its logarithm. Put \(\tau=(p+1)/2\) and let
\[
 b(\rho)=\sup_{|v|=\rho}\log^+|U(w_0,v)|
\]
on one fixed full turn of log arguments. Then
\[
                         c\rho^{-\tau}\le b(\rho)\le C\rho^{-\tau}
                         \qquad(0<\rho<\rho_0).                 \tag{1}
\]
The upper bound is the [fixed-edge estimate](analytic-end-exclusion.md). For the lower bound we give the changes to §§1–3 of that proof. They matter here since we allow a sequence of separated scales. Suppose \(b(\rho_j)=o(\rho_j^{-\tau})\) for a sequence decreasing to zero.

To transfer the small bound outward, avoid the log seam by considering
\[
                 U^\flat=U-\frac{\log v}{2\pi i}P ,
\]
where \(P\) is the measured regular jump and the opposite coordinate is fixed. This is single valued. On either boundary \(\log^+|U^\flat|=o(\rho_j^{-\tau})\), because the jump has exponent \(p/2<\tau\). The maximum principle and restoration of bounded-argument determinations give this bound on \(\rho_j\le|v|\le \rho_0\). This one-sided annulus is all that is needed.

Moving \(w_0\) to a fixed large \(X\)-circle on the native outer branch costs \(O(\rho_j^{-p/2})\) on the logarithmic scale by the characteristic rectangle. In the expansion (1) of [the fixed-edge proof](analytic-end-exclusion.md), the positive regular orders thus satisfy for a fixed sufficiently small \(c_0>0\), \(L_j=\rho_j^{-\tau}\),
\[
 |c_\nu|\le e^{o(L_j)} C^\nu \Gamma(1+\nu)L_j^{-(1+\delta)\nu},
 \qquad \delta=(p-1)/(p+1).
 \tag{2}
\]
Indeed take the \(Y\)-circle of radius \(c_0\rho_j^{-p}\) in that Cauchy extraction. Its entire small-\(v\) inverse lies on the outward side of \(\rho_j\). The single-layer and order-derivative subtractions cost \(O(\rho_j^{-p/2})\). The original upper bound in (1) gives also \(|c_\nu|\le C B^\nu/\Gamma(1+\nu)^\delta\) by the unrestricted-radius extraction. No smaller-order assumption enters these two estimates.

Now take the angular modulus \(r=\kappa L_j^\delta\) in the growing-sector argument of that proof, with \(\kappa>0\) fixed and small. On its fixed box \(M=\min|R|\asymp \kappa^{1/\delta}L_j\), and \(\max|R|\le C_* M\) with box constants independent of \(\kappa,j\). Use \(N=\lceil\epsilon M\rceil\) with fixed small \(\epsilon>0\). As in the minimal-type refinement there, the normalized Hankel multiplier approximations have errors \(O(e^{-2N})\), logarithmic bounds \(O(\epsilon N)\) and ratio errors \(O(\epsilon)\). For positive orders \(\nu\le K M\) with \(K\) any fixed large constant, (2) bounds their angularly weighted coefficients by
\[
             e^{o(L_j)}(C\kappa(1+\nu)/L_j)^\nu .
\]
In particular the sum up to \(N\) is \(e^{o(N)}\), and for \(N<\nu\le KM\) the extra factor \(C(1+C(1+\nu)/M)^{1+\nu}\) in the normalized Hankel bound is absorbed, giving a tail \(O(e^{-2N})\) after choosing \(\kappa\) sufficiently small. For \(\nu>KM\), use the global coefficient bound and the regular Poisson integral. The normalized cost per term is bounded by
\[
 C\sqrt{|R|}\,\big(C r|R|/\nu^{1+\delta}\big)^\nu .
\]
Since \(r\asymp M^\delta\), take \(K\) sufficiently large independently of \(\epsilon,\kappa,j\). The other coefficients in the proof cost only \(e^{O(r)}=e^{o(N)}\), with their tails estimated exactly as before.

The propagated bound on the analytic approximation is therefore exponentially small as before. More explicitly fix the box and its positive three-circle weight, then fix \(K\), take \(\epsilon\) small enough that the \(O(\epsilon N)\) losses in propagation and division are less than half the resulting decay rate and the off-diagonal sum is below \(1/2\), then take \(\kappa\) small for the positive-order tail. The imaginary-period subtraction isolates the same nonzero measured coefficients, and the same constant-coefficient extraction gives a contradiction. This proves (1).

## 2. Graphs on large annuli

Let \(r_j\to0\). Suppose that on each fixed log box
\[
   v=r_j e^\zeta,\qquad |\Re\zeta|\le L+1,\quad
                 -1\le\Im\zeta\le2\pi+1
\]
for all sufficiently large \(j\) there is a nonzero holomorphic graph \(w=h_j(v)\) on the logarithmic parameter such that \(U(h_j(v),v)=0\) on continued determinations. It is enough to have these graphs for arbitrarily large fixed \(L\), and they can change with \(L\). Require
\[
 \sup_{\rm box}\big(1+|h_j|+|h_j|^{-p}\big)=o(1/r_j).           \tag{3}
\]
Allow a polynomial number in \(1/r_j\) of logarithmic turns at the starting point, in either coordinate. **Such graphs cannot exist.**

Here are the bounds without a convergence or length hypothesis on the companion. Write \(r=r_j\), and use paths radially inward in \(v\) from \(e^L r\) to \(r\) on one full turn. By Cauchy's inequality on the slightly larger box, \(f(h_j)\) has total variation \(o_L(1/r)\) on each such path. The log of \(h_j\) can be chosen holomorphic on the box. Its real part is bounded by \(O_L(1+|\log r|)\) from (3), so its variation on the smaller box is \(O_L(1+|\log r|)\) by the harmonic gradient estimate. Thus the allowed sheet bounds persist on the paths. Put \(D_j=o_L(1/r)\), increased as necessary to bound the first variation, the left side of (3) and one. Composing with \(f^\#\) on the second path gives variation \(O_L(r^{-p})\).

Estimate initial values \(U(h_j(s),v(0))\) for every point of the graph's first-coordinate path. Work first on bounded log determinations. Use a characteristic rectangle from \(w=w_0\) and a fixed \(v=v_0\) to the required pair. The first path (bounded rotation and radial motion) has \(X\)-variation \(O(D_j)\). The edge at \(v_0\) costs \(O(D_j)\) in log modulus by the finite exponential type bound. The edge at \(w_0\) from fixed radius to \(e^L r\) costs at most \(C e^{-\tau L}r^{-\tau}+O_L(1)\) by (1), with \(C\) independent of \(L\). The rectangle costs \(O_L(\sqrt{D_j r^{-p}})=o_L(r^{-\tau})\). Restoring the sheets adds only \(o_L(r^{-\tau})\) on this scale, since the Bessel jumps have that same rectangle-size bound in log modulus and the number of turns is polynomial.

Propagate from the initial values through the two triangles of [the zero-graph formula, §4](analytic-end-exclusion.md). The primitive paths now have \(X\)-variation bounded by \(D_j\), so each triangular step costs \(O_L(\sqrt{D_j r^{-p}}+\log(1/r))\) in log modulus. Returning to \(w_0\) from the graph starting point by one characteristic rectangle costs the same, adjusting log lifts before the return if needed. Altogether
\[
                b(r)\le C e^{-\tau L} r^{-\tau}+o_L(r^{-\tau}).
\]
Choosing \(L\) large and then \(j\) large contradicts (1).

The graph condition also covers a bounded holomorphic **physical** opposite coordinate on finite log sectors tending to infinity whenever it lifts holomorphically there, with the stated sheet bounds. Indeed every inverse root over a compact physical set stays in a fixed compact parameter annulus. A single continuous escape path lacking such graph neighborhoods does not give the needed variation estimate.

## 3. Access from an actual rival chart

Let \(g\) be the normalized exterior map of the proposed analytic Jordan component. From one wall arc the two zero identities continue on the native log cover with
\[
        X=g^\#(1/t),\qquad Y=g(t),\qquad 0<|t|<1.             \tag{4}
\]
Here we interchange the names of the physical coordinates and conjugate \(f\) if necessary, so that the large physical coordinate will be \(Y\). The prescribed plane remains a traveling wave. Indeed the actual inverse \(w\) over \(X\) is obtained by composing the exterior parameter with the [principal inverse](essential-cycles-and-optional-ovals.md) when this is the principal component. For an optional component, its whole wall has the regular inverse from the principal exterior, but extensions over the optional component's own exterior need not stay in that principal exterior. In either case one can continue the chosen inverse germs along a path avoiding the finite critical values of the corresponding \(f,f^\#\), and then continue the two zero identities by the identity theorem. For a bounded terminal \(X\), a local Puiseux inverse is enough, even if its limit is a critical root. For a divergent \(X\) with \(|X|\le C r\), every inverse root satisfies \(1+|w|+|w|^{-p}=O(1+r)\). Holomorphic dependence near that end on sufficiently small simply connected sectors follows by avoiding the finitely many branch values. These are continuations of the original native solution, with its actual sheet changes, not separate physical external fields of the optional component.

Suppose first that the continuation of \(g\) reaches a pole at \(t_0\ne0\) in the disk. Then \(X\) stays in a fixed compact set at the end, and \(Y\to\infty\) has a Puiseux inverse there. If the reached \(v\) is the outer inverse, vary \(Y\) on a sector so that the incident plane has growth \(\exp(c|Y|)\). Its correction has growth \(\exp(C\sqrt{|Y|})\) for the bounded \(w\) on this access, by the [outer-characteristic estimate](../scratchpad/annular-double.md). This is incompatible with a zero. If \(v\) is an inner inverse, the relation \(Y=f^\#(v)\) and the Puiseux inverse for \(t\) give exactly the holomorphic graphs of §2 with bounded companion, on every fixed log box, by taking the center sufficiently close to the pole. The inverse of \(X\) is holomorphic in a root of \(t-t_0\), so both lifts have bounded argument change on these boxes. The contradiction proves the off-center pole assertion. A pole in a finite ramified parameter works the same way.

## 4. Essential singularities of arbitrary order

Let \(t_0\) now be an isolated essential singularity and put \(s=1/(t-t_0)\), \(G(s)=g(t_0+1/s)\), holomorphic for \(|s|\) sufficiently large. We need large annuli of inverse values with a controlled access. We give details to include functions of infinite order.

Define
\[
 u(x)=\log\max_{|s|=e^x}|G(s)|,\qquad \lambda(x)=u'_+(x).
\]
The three-circles theorem gives convexity, and \(u(x)/x\to\infty\) by the nonzero Laurent coefficients of arbitrarily high positive order. Thus \(\lambda(x)\to\infty\). There are \(x_j\to\infty\) with \(\lambda_j=\lambda(x_j)\le u_j^2,\ u_j=u(x_j)\), and
\[
       \lambda(x_j+h/\lambda_j)/\lambda_j\longrightarrow 1
             \quad\text{uniformly on compact real }h\text{-intervals}.
 \tag{5}
\]
For completeness, the set where \(\lambda>u^2\) on a far tail has length at most \(\int u'/u^2\) there, tending to zero. For fixed \(K,\epsilon>0\), partition the values of \(\lambda\) above a large starting value \(m\) into geometric bands \(m(1+\epsilon)^l\) to \(m(1+\epsilon)^{l+1}\). By monotonicity each preimage is an interval, possibly empty. The points in this interval for which the shift \(|h|\le K\) can leave it lie within \(K/(m(1+\epsilon)^l)\) of its endpoints. The sum of the discarded lengths tends to zero as \(m\to\infty\). A diagonal choice proves (5).

Choose \(s_j\) of modulus \(e^{x_j}\) attaining the maximum. The normalized holomorphic functions
\[
       G(s_j e^{\zeta/\lambda_j})/G(s_j)
              \longrightarrow e^\zeta
 \tag{6}
\]
converge on every compact \(\zeta\)-disk. Indeed (5) bounds their moduli by \(\exp(\Re\zeta+o(1))\) there. Every subsequential normal limit multiplied by \(e^{-\zeta}\) has modulus at most one and equals one at zero. On any prescribed fixed disk, the logarithm of the quotient chosen near zero is therefore \(\zeta+o(1)\) with convergent derivatives on smaller disks. It admits a holomorphic inverse on that prescribed disk after using a larger one first. Consequently on any fixed log box in \(Y/G(s_j)\) we have an inverse with \(s=s_j e^{O(1/\lambda_j)}\), using a log lift. On this region
\[
        |Y|\asymp e^{u_j},\qquad
        |X|=O(1+e^{x_j})=e^{o(u_j)} .
 \tag{7}
\]
If \(t_0=0\), the first coordinate in (4) has a simple pole in \(t\); otherwise it has a finite regular limit. In either case the reached inverse \(w\) is holomorphic on these boxes for large \(j\), with the bound from §3.

### Controlling the chosen sheet on the access

The number of logarithmic turns of the inverse \(v\) of \(f^\#\) can be taken polynomial in \(u_j\) on the selected access to (6). We justify this because an uncontrolled choice of log determinations could change the continued zero.

Pass to a subsequence with \(\arg s_j\to\theta_*\) in a bounded interval. From a fixed sufficiently large radius \(R_*\), use radial access in \(s\) at angles \(\theta_j\) arbitrarily close to \(\arg s_j\), avoiding the discrete preimages of the finite critical values. Take \(|\theta_j-\arg s_j|=o(1/\lambda_j)\), so the endpoints are still in the local boxes of (6). A fixed initial access and a short compact arc provide these starting determinations. Choose \(R_*\) so the starting circle misses all critical preimages, and so that \(X\) avoids the critical values of its inverse on the far end. This last fact follows from the simple pole or regular nonconstant limit in (4), even if the limit is a critical value. The \(w\)-argument along these paths has bounded change, by its local Puiseux expansion.

Choose parallel disjoint half-lines from the finitely many critical values to infinity, with direction \(e^{i\psi}\). The slit plane is simply connected, and each inverse has a holomorphic logarithm there. Each determination has bounded imaginary part up to a fixed additive multiple of \(2\pi\): use finite local Puiseux branches near finite branch points and near infinity, and finitely many ordinary charts on the remaining compact part of the two banks and interior. At infinity the parallel rays cut a sufficiently far exterior into finitely many sectors or narrowing strips, each with bounded argument. Thus each crossing of a supporting line changes the running unwrapped argument by at most a fixed amount in addition to the bounded variation in range on one slit determination. For this count only the parallel half-lines in \(Y\) are needed.

For each critical value \(b\), the number of intersections with its supporting line on the radial access is bounded by the real zeros of
\[
 B_\theta(z)=\frac{ e^{-i\psi}(G(e^{i\theta}z)-b)
       -e^{i\psi}(\overline{G(e^{i\theta}\bar z)}-\bar b)}{2i}
\]
on \(R_*\le z\le e^{x_j}\), with \(\theta=\theta_j\). These functions are holomorphic in the exterior annulus. Choose \(\psi\) so that no \(B_{\theta_*}\) is identically zero; there is at most one forbidden direction modulo \(\pi\) for each nonconstant radial image, in addition to the finitely many directions giving overlapping cuts. At a fixed inner radius near \(R_*\) with none of the finitely many limiting functions zero on its circumference, their log means are bounded below uniformly as \(\theta_j\to\theta_*\), and their winding numbers there are bounded. At the outer radius \(e^{x_j+1/\lambda_j}\) their log means are at most \(u_j+O(1)\) by (5). The annular Jensen formula now bounds the number of zeros up to \(e^{x_j}\) by \(O((u_j+x_j+1)\lambda_j)=O(u_j^3)\): the inner winding contributes at most \(O(x_j+1)\), and each counted zero contributes at least \(1/\lambda_j\) to the increase after this linear term. Take the inner radius slightly below \(R_*\). This proves the required bound, also for tangencies. On the final scaled disks the logarithm of \(Y/G(s_j)\) is bounded in each fixed box, so the local inverses there add only a bounded argument change. The accesses can avoid all isolated critical preimages by the stated angle choice and small initial detours.

### Contradiction on the inverse boxes

If \(v\) is the outer inverse, (7) and the correction estimate in [§5.1 of the characteristic-order proof](analytic-end-exclusion.md) give \(\log^+|\text{correction}|=o(|Y|)\), including all sheet terms. The fixed box can contain a complete turn in \(Y\), contradicting the incident exponential. If \(v\) is any inner inverse, then \(v\asymp |G(s_j)|^{-1/p}\) in modulus. More precisely set \(r_j=e^{-u_j/p}\); for \(v=r_j e^\zeta\) on any prescribed fixed log box, \(f^\#(v)/G(s_j)\) has a bounded logarithm with variation bounded by a constant depending on the box. Choose the additive integer by starting in the local determination supplied by the radial access and following the connected small-\(v\) annulus. Substitution in (6) gives exactly the graphs of §2, since \(e^{x_j}=o(1/r_j)\). The sheet count above is more than sufficient. To accommodate arbitrarily large fixed boxes choose the disks in (6) by a diagonal exhaustion, retaining a subsequence with the same outer or inner alternative. The second contradiction proves the essential singularity assertion.

**Scope.** The result applies to arbitrary rivals satisfying the stated continuation tests. A conformal chart with a natural boundary, or a complex zero curve with only one irregular escape path and no graph neighborhoods of the required width, need not meet them. No inference about such a path follows merely from its bounded companion.

