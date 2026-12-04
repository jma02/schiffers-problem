# Reflection limits raise every Dirichlet level of a polynomial power oval

For \(m\ge3,\ b>m,\ a\ne0\), let \(f(t)=c+a[(b+t)^m-b^m]\) and \(D=f(\mathbb D)\). There is a single explicit compact subset \(E\Subset D\), independent of the wave, lying in the closed material of **every** matching sound-soft rival, including protruding rivals. Its logarithmic capacity obeys (1) below. With the Dirichlet Laplacian on each indicated open set,
\[
    \lambda_j(D)<\lambda_j(D\setminus E)<\lambda_j(D\setminus K)
                   \qquad(j=1,2,\ldots)
\]
for every properly contained matching rival \(K\). All indices count multiplicities. Consequently one traveling plane wave excludes **all** proper contained competitors for \(k^2\le\lambda_3(D\setminus E)\). This crosses the host's third Dirichlet level strictly and includes the new upper endpoint. For a normalized cubic with \(b=6\) there is a numerical lower bound of \(10^{-47}\) on the first-level increase. For another fixed cubic with \(b=10^6\) the [two-cylinder calculation](power-oval-third-gap.md) gives a third-level increase greater than \(10^{-17}\).

## Experiment 1. A lower bound for the forced logarithmic capacity

Set \(u_j=b(e^{2\pi i j/m}-1)\), \(B_j=\overline B(u_j,1)\), and \(S_j(t)=u_j+1/\overline{t-u_j}\). Let
\[
 D_{\min}=2b\sin(\pi/m),\qquad
 \ell=(2b+1)^{-4},\qquad \delta=(D_{\min}-2)/(2b+1)^2.
\]
All these constants are positive. The maps \(T_i=S_0S_i,\ i=1,2\), send \(B_0\) into disjoint compact subsets of its interior. Under each transition \(S_i:B_j\to B_i\), \(i\ne j\), the exact difference formula divides the distance by \(|t-u_i|\,|t'-u_i|\). It follows that each \(T_i\) has upper Lipschitz constant \((D_{\min}-1)^{-4}<1\) and lower distance ratio \(\ell\) on \(B_0\). The first level sets \(T_1 B_0,T_2 B_0\) are separated by at least \(\delta\) since \(B_1,B_2\) are at distance at least \(D_{\min}-2\) before applying \(S_0\).

The nested binary disk intersections form a Cantor set \(F\subset B(0,1)\). In fact \(F\subset\{|t|\le1/(D_{\min}-1)\}\). It lies on the parameter circle \(|t+b|=\sqrt{b^2-1}\). Each \(S_j\) preserves that circle since its inversion circle is orthogonal to it, as \(|u_j+b|^2=b^2=(b^2-1)+1\). Starting at \(-b+\sqrt{b^2-1}\in B_0\) and applying all prefixes gives the same code limits by contraction. The points \(T_{i_1}\cdots T_{i_n}(\infty)\) give the same limits, because the rightmost \(S_0S_i(\infty)=S_0(u_i)\) lies in \(B_0\). All these words are reduced. Their physical images are actual interior material marks for every rival by [the polynomial power oval theorem](https://github.com/jma02/schiffers-problem/blob/main/scratchpad/polynomial-power-ovals.md). Thus \(E=f(F)\) is contained in the closed material of every rival, and lies on \(|z-(c-ab^m)|=|a|(b^2-1)^{m/2}\).

The physical map has lower distance ratio
\[
       L=m|a|(b-1)^{m-1}\cos((m-1)\arcsin(1/b))>0
\]
on \(B_0\). Integrate \(a^{-1} f'\) on the straight segment. Its real part is at least the stated expression divided by \(|a|\), since \(|\arg(b+t)|\le\arcsin(1/b)\); the angle is below \(\pi/2\) because \(\arcsin x\le\pi x/2\) and \(b>m\).

Put the deterministic measure of mass \(2^{-n}\) on every physical length-\(n\) cylinder. For its product measure the pairs agreeing on exactly \(j\) initial symbols have mass \(2^{-(j+1)}\), by counting cylinders. Pairs agreeing on all symbols have mass zero. The distance of a pair in the former set is at least \(L\delta\ell^j\). Integration of \(-\log|x-y|\), using \(\sum_{j\ge0}j2^{-(j+1)}=1\), therefore proves
\[
     \operatorname{cap}_{\log}E\ \ge\ L\delta\ell
             = {L(2b\sin(\pi/m)-2)\over(2b+1)^6}.                 \tag{1}
\]
Here capacity is \(\exp(-\inf I(\mu))\) for probability measures on the specified compact set. The measure construction states a deterministic inequality for every rival and every incident wave. Each cylinder has a rescaled positive-capacity subset by the same lower distance ratios. The inequality also directly proves the binary measure is a bounded functional on \(H^1_0(D)\): enclose \(D\) in \(B_R\), bound the disk Green kernel by \((2\pi)^{-1}\log(2R/|x-y|)\), and use its energy identity.

**What worked.** A constrained two-letter iteration gives both separation and a lower contraction rate with explicit coefficients. Finite marks alone form a countable polar set; their compact closure supplies the positive energy measure. **Limit.** At \(m=2\) this binary tree is absent.

## Experiment 2. Strict spectral separation at all indices

A planar Dirichlet eigenfunction on \(D\) which vanishes quasi-everywhere on \(E\) must vanish on an entire incident arc of the invariant circle. Its restriction to the circle is real analytic at every interior point; a polar exceptional set cannot carry the binary measure of Experiment 1, which has no atoms, so the remaining zeros have an accumulation point in \(E\Subset D\). In the original disk coordinates the intersection of the invariant circle and the open unit disk is a connected open arc. Its image reaches the two regular transverse intersections with the physical wall. The simultaneous-zero corner obstruction with \(H_{xy}/H=24m\sqrt{b^2-1}/b^2\ne0\) at one of these intersections rules out any nonzero host Dirichlet eigenfunction on this arc. Its hypothesis is imposed only after this real analytic identity extension. The circle is traced locally by the holomorphic chart conformally straightening the two crossing parameter circles.

For the variational implication take the first \(j\) eigenfunctions of \(D\setminus E\), extended by zero to \(D\), and suppose \(\lambda_j(D\setminus E)=\lambda_j(D)=\lambda\). Their \(j\)-dimensional span contains a nonzero vector \(u\) orthogonal to all host eigenvectors of eigenvalues strictly below \(\lambda\), since their number is smaller than \(j\). Its Rayleigh quotient is at most \(\lambda\) by the punctured-domain trial span and at least \(\lambda\) by host spectral resolution. Hence \(u\) itself is a \(\lambda\)-eigenfunction on \(D\), vanishing quasi-everywhere on \(E\), which was just excluded. This proof covers both interior positions and endpoints of eigenvalue multiplicity blocks. The same conclusion holds for any compact positive-capacity subset of \(E\).

The open set \(D\setminus E\) is connected. A polygonal path between two of its points lies a positive distance from \(\partial D\), and its line segments meet the invariant circle in finitely many points. Near each collision one may cross at a nearby point of a relatively open gap in the compact Cantor set, shrinking the detour to remain in \(D\). The resulting path misses \(E\). More explicitly one may choose the polygonal path transverse to the circle first, then substitute local arcs with the same endpoints crossing the circle at a gap. If a path endpoint lies on the circle outside \(E\), start in its open free neighborhood. Every admissible solid \(K\supset E\) has an open material ball inside \(D\setminus E\) whenever \(K\) is properly buried. Equality of any indexed eigenvalues for \(D\setminus K\) and \(D\setminus E\) would similarly give an eigenfunction on connected \(D\setminus E\) vanishing on that ball, in contradiction with ordinary unique continuation.

For strict burial the connected chamber \(D\setminus K\) carries the two linearly independent real quadratures of the traveling-wave field as Dirichlet eigenfunctions at \(k^2\). Dependence on the chamber would continue throughout the rival exterior by unique continuation, contradicting the incoming traveling plane and the outgoing asymptotics. The first chamber eigenvalue is simple, so \(\lambda_3(D\setminus K)\le k^2\). Proper containment with contact is already excluded by [the planar contact result](../scratchpad/contact-audit.md).

**What worked.** The positive-capacity material signature forces a common circle arc of zeros for any eigenfunction surviving at equality. The corner obstruction then rules out equality without assumptions about multiplicity. **Limit.** A strict increase at every fixed index gives neither a uniform gap over indices nor its magnitude at the third level.

Capacitary eigenvalue perturbation theory also gives asymptotics for a compact set shrinking to a point, with the leading variation depending on the vanishing order of a host eigenfunction. The comparison here uses the fixed reflection-limit subset and an elementary equality condition in min–max. [Abatangelo, Felli, Hillairet and Léna, *Spectral stability under removal of small capacity sets*](https://www.research.unipd.it/handle/11577/3460397?mode=complete)

## Experiment 3. An explicit first-eigenvalue increase for one cubic

Take \(m=3,\ b=6,\ a=1/108,\ c=0\), so \(f(t)=t+t^2/6+t^3/108\). Write \(\lambda_i=\lambda_i(D)\). By the boundary perturbation bound \(19/108\) and Rouché's theorem,
\[
         B_{.82}\subset D\subset B_{1.18}.
\]
For the inner disk use the radial test \(p(s)=(1-s)(1-s/3)\) with \(s=r^2/.82^2\). Its unit-radius quotient is \(4\int_0^1 s|p'|^2/\int_0^1 p^2=110/19\). Enclosing \(D\) in the square of side \(2.36\) gives
\[
    \lambda_1\le {110\over 19(.82)^2}<8.62,\qquad
    \lambda_2\ge {5\pi^2\over(2.36)^2}>8.84 .
\]
In particular \(1-\lambda_1/\lambda_2>.02\).

Let \(\varphi>0\) be the \(L^2\)-normalized ground state with maximum \(M\). Then \(M>.4\) by the disk area bound. A maximizer \(x_0\) has boundary distance \(h>.09\): support \(D\) by the tangent line to its nearest boundary point, let \(s\) be distance to that line, and \(L_0=2.36\). The nonnegative strip barrier \(\lambda_1 M s(L_0-s)/2\) majorizes \(\varphi\) by comparison since \(-\Delta\varphi=\lambda_1\varphi\le\lambda_1 M\); hence \(h\ge2/(\lambda_1 L_0)>.09\). Here convexity follows from \(\Re(1+tf''/f')>0\) for the power oval. The set \(E\) lies in \(B_{.11}\): its parameter roots obey \(|t|\le1/(6\sqrt3-1)<.107\), followed by the explicit cubic bound. By convexity the entire straight segment from \(x_0\) to any \(x\in E\) stays at boundary distance at least .09, and has length at most 1.29. The harmonic lift \(e^{\sqrt{\lambda_1}z}\varphi(x)\) is positive on \(D\times\mathbb R\). In a three-dimensional ball of radius .09 its value at a point at distance at most .045 is at least \(2/9\) its value at the centre, by the ball Poisson kernel. Use at most thirty such steps on the segment to obtain \(\varphi(x)\ge .4(1/5)^{30}>10^{-22}\).

For the cylinder measure \(\mu\), (1) gives \(e^{-I(\mu)}>10^{-6}\): use \(L=75(17/18)/108\), \(2b\sin(\pi/3)=6\sqrt3\) and \(2b+1=13\). The disk Green-energy estimate gives \(\|\mu\|_{H^{-1}(D)}^2\le (2\pi)^{-1}\log(2.36\cdot10^6)<3\), with \(\|\nabla\cdot\|_2\) on \(H^1_0\). Put \(p_0=\int\varphi\,d\mu>10^{-22}\). For a normalized lowest state of \(D\setminus E\), write its zero extension as \(u=c_0\varphi+v,\ v\perp\varphi\). Its restriction vanishes \(\mu\)-almost everywhere by the energy bound. With \(g=\lambda_1(D\setminus E)-\lambda_1\),
\[
 g\ge(1-\lambda_1/\lambda_2)\|\nabla v\|_2^2,\quad
 |c_0|p_0\le\|\mu\|_{H^{-1}}\|\nabla v\|_2,\quad
 |c_0|^2\ge1-g/(\lambda_2-\lambda_1).
\]
Rearrangement gives
\[
   g\ge {(1-\lambda_1/\lambda_2)p_0^2\over
       \|\mu\|_{H^{-1}}^2+p_0^2/\lambda_2}>10^{-47}.
\]
The last quotient increases with \(p_0^2\). This lower bound concerns the actual eigenvalue difference in the stated units.

The [first-level rational checker](power_oval_capacity_check.py) verifies the indicated numerical bounds, including a capacity lower bound \(1.14030\cdot10^{-6}\) and an eigenvalue increase exceeding \(5\cdot10^{-47}\).

**What worked.** The finite-energy measure and positivity of the host ground state give a numerical overlap without computing any eigenfunction. **Limit.** Higher eigenfunctions can change sign across \(E\); the same positive-state Harnack argument cannot quantify the third-level gain.
