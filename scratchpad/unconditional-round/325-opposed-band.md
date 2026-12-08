# A last rival forces angular radiation beyond every fixed order

Center a native reporting disk of radius \(kR\le2.367\) at the origin, use \(k=1\) coordinates, and take the incident pressure \(p=e^{ix_1}\). Write the outgoing pressure
\[
             w(r,\theta)=\sum_{m\in\mathbb Z} b_m H_{|m|}^{(1)}(r)e^{im\theta}.
\]
The \(b_m\) are the measured far-field Fourier coefficients up to known phase factors and the fixed far-field normalization. If a different regular closed solid with connected exterior matches, then

\[
      \boxed{\displaystyle
      \sum_{1\le |m|\le 600}|b_m|\,|H_{|m|}^{(1)}(5/2)|
                          > \frac1{400000}.}                       \tag{1}
\]

Thus small *nonmonopole* readings through order 600 can exclude the last rival, without an upper bound on the rival radius or a restriction on the centered monopole coefficient. The weighting converts the measured modes to the reporting radius \(5/2\). The same necessary lower bound applies to \(\sqrt{1200}\) times their weighted \(\ell^2\) norm. The bound is conservative, especially in the unweighted far-field norm. [Rational check of the constants](325-opposed-band.py)

## A continuum of zeros in the two exterior caps

The five-mode polygon \(Q\) contains the bounded native chamber \(C\) necessary for a different rival. The opposite-cap area test supplies an axis \(v\) for which \(C\) meets both half-planes \(\pm v\cdot x>3.10\). This step uses only the two physical Dirichlet modes on \(C\), its ground state, and the polygon cut count, so the rough-wall component projection also suffices. If the native were itself the greatest match then any proper match's chamber would be confined to the subcritical native disk, which is impossible. [Opposite-cap estimate](310-opposite-caps.md) · [Rough-wall reduction](312-rough-recovery.md)

For every \(t\in I=[-3.1,-2.5]\cup[2.5,3.1]\), the line \(v\cdot x=t\) meets the connected chamber. The line is disjoint from the native disk. At each endpoint of a component interval of its bounded open intersection with \(C\), the analytic native field \(U=p+w\) vanishes. Thus the projection of the actual zero set in these two bands covers \(I\), of length \(6/5\). This conclusion uses the same field throughout the two bands. The polygon fits in \(\{|x|<9\}\); its maximum squared vertex radius is \(80647480225/1073741824\). Earlier tests impose simultaneous jets at two locations or a matrix inequality on an assigned interval of a rear line. [Simultaneous axial contacts](217-axial-pair.md) · [Assigned rear line](311-chamber-traces.md)

## Explicit separation from every centered monopole

For every complex \(c\), some actual zero in the two bands satisfies
\[
            |p(x)+cH_0^{(1)}(|x|)|>\varepsilon,\qquad
                    \varepsilon=1/200000.                           \tag{2}
\]
Put \(H=H_0^{(1)}\). On \(5/2\le r\le9\),
\[
      -(\log|H|)' >1/20,\qquad 0<(\arg H)'<21/20.
\]
Indeed Nicholson's formula writes \(|H(r)|^2=(8/\pi^2)\int_0^\infty K_0(u)(u^2+4r^2)^{-1/2}\,du\). The zeroth and second moments of \(K_0\) both equal \(\pi/2\). Differentiation shows that \(-(\log |H|)'\) is \(1/(2r)\) times the weighted mean of \(4r^2/(u^2+4r^2)\). The weight tilts the \(K_0\) density by a decreasing function of \(u\), so the tilted second moment is at most one. This gives the lower bound \((1-1/(4r^2))/(2r)\). Jensen also gives \(|H|^2\ge (2/(\pi r))(1+1/(4r^2))^{-1/2}\). The Wronskian gives the phase derivative \(2/(\pi r|H|^2)\). [Nicholson’s formula](https://dlmf.nist.gov/10.9.E30) · [Modified Bessel moments](https://dlmf.nist.gov/10.43.E19) · [Wronskian](https://dlmf.nist.gov/10.5.E2)

Consider the points in this annulus where the left side of (2) is at most \(\varepsilon\). If any exist, \(c\ne0\); fix a radius \(r_*\) of one. All these radii differ from \(r_*\) by at most \(20\log((1+\varepsilon)/(1-\varepsilon))<41\varepsilon\), since \(|cH|\in[1-\varepsilon,1+\varepsilon]\). The distance of \(x_1\) modulo \(2\pi\) from the argument of \(-cH(r)\) is at most \(2\arcsin\varepsilon<3\varepsilon\), by normalization of this complex number to unit magnitude. Thus \(x_1\) is within \(47\varepsilon\) of the single lattice \(\arg(-cH(r_*))+2\pi\mathbb Z\). At most three of its sites \(s\) can occur since \(18+94\varepsilon<6\pi\).

For each such site,
\[
      |x_2^2-(r_*^2-s^2)|
        \le [18\cdot41+(18+47\varepsilon)47]\varepsilon
        <1600\varepsilon .
\]
Hence \(x_2\) is within \(40\sqrt\varepsilon\) of one of the two signed values \(\pm\sqrt{(r_*^2-s^2)_+}\). The entire near-zero set lies in at most six rectangles. Their total projection length in any direction is bounded by \(12(47\varepsilon+40\sqrt\varepsilon)<6/5\), proving (2). Taking \(c=b_0\) shows that the nonmonopole scattered field exceeds \(\varepsilon\) in modulus at an actual zero of \(U\).

## A certified finite band

Use normalized angular \(L^2\), and put \(b=2.38,\ R_0=5/2\). We first bound \(\|w(b,\cdot)\|_2<50000\) independently of the native shape. Let \(f\) be the trace of \(U\) on that circle. In the \(m\)-th angular mode its outward derivative times \(b\) is \(T_nf_m+h_m\), with \(n=|m|\), \(T_n=bH_n'(b)/H_n(b)\), \(|h_m|=2/(\pi|H_n(b)|)\) by the Wronskian for the unit incident plane, and \(H_n=H_n^{(1)}\). The empty-disk outward multiplier is \(d_n=bJ_n'(b)/J_n(b)\). Subcritical Dirichlet minimization in the disk, followed by the real energy identity for the native solution extended by zero in its solid, gives
\[
  \sum_m(d_n-\Re T_n)|f_m|^2\le\Re\sum_m\bar f_m h_m,\qquad
  \sum_m\Im T_n |f_m|^2=-\Im\sum_m\bar f_m h_m .
\]
These are the usual two circle trace identities. [Native Fourier budget](180-quadrature-budget.md)

Every coefficient \(d_n-\Re T_n+500\Im T_n\) exceeds \(1/10\). Radial decrease gives \(\Re T_n<0\) and \(\Im T_n=2/(\pi |H_n|^2)>0\). At orders zero and one rational Bessel brackets give \(J_0(b)>1/100,\ J_1(b)>2/5,\ |H_0(b)|^2,|H_1(b)|^2<1\). Use \(|J_n|\le1\) and \(d_n=n-bJ_{n+1}/J_n\). At \(n\ge2\), the alternating-series bound already gives \(d_n\ge n-2b^2/(4(n+1)-b^2)>1/10\).

For \(n\ge8\) and \(x\in\{b,R_0\}\), write \(D_n(x)=(x/2)^n/n!\). The series gives \(3D_j/4\le J_j(x)\le D_j\) at \(j=n-1,n\). The adjacent-order Wronskian and \(|H_{n-1}|\le |H_n|\) squeeze \(2/(\pi x)\) between \(|H_n|(J_{n-1}-J_n)\) and \(|H_n|(J_{n-1}+J_n)\). In particular
\[
            \frac{2}{3\pi nD_n(x)}\le |H_n(x)|
                   \le\frac{2}{\pi nD_n(x)} .
\]
At orders \(n\le7\), Nicholson's formula and \(|H_0(b)|^2>1/4\) give \(|h_m|<2\). The higher-order bound \(|h_m|\le3nD_n(b)\) gives \(\|h\|_2<8\) by a geometric tail. The two circle identities then give \(\|f\|_2\le10\sqrt{1+500^2}\|h\|_2\), hence the claimed bound on \(w\).

Writing \(q=b/R_0\), the same Hankel inequalities and radial decrease give \(|H_n(r)/H_n(b)|\le3q^n\) for \(r\ge R_0,\ n\ge8\). Parseval and Cauchy–Schwarz yield the absolute uniform error beyond order \(M\):
\[
          50000\left(\frac{18q^{2(M+1)}}{1-q^2}\right)^{1/2}
                 <1/400000\qquad (M=600).
\]
Combining this with (2) and radial decrease on the retained orders proves (1).

The sufficient uniqueness test is attained even when the *smallest* native reporting radius is exactly \(a=2.367\). Take the union of two radius-\(\eta\) disks centered at \((\pm(a-\eta),0)\). The endpoints \((\pm a,0)\) force minimal radius \(a\), and the shrinking material converges to those two polar points. Its scattered coefficients tend to zero at every fixed order. To check this directly, the uniform trace bound at \(b=2.38\) and the geometric high-order estimate yield uniform smooth bounds on a collar of \(b'=2.39\) (the same adjacent-order argument works at each radius strictly above \(b\); derivatives cost polynomial factors). Lift the traces at \(b'\) in a fixed free collar, with uniformly bounded \(H^1\) norm. Subtract that lift in \(B_{b'}\): subcritical coercivity and the variational equation give a uniform \(H^1\) bound on the native zero extensions. Each weak limit solves Helmholtz off the two limiting points, hence everywhere by their zero capacity, and the exterior coefficient limits retain the outgoing scattered condition. Free-space uniqueness identifies the limit with the incident plane. The sum in (1) involves finitely many modes and thus falls strictly below its cutoff for all sufficiently small \(\eta\). The positions of the two limiting points alone do not furnish a smaller enclosing radius for any member of this family.

## Uniform exclusion near higher finite-order models

For each fixed \(N\), a shape-independent positive threshold in some **finite** band \(N<|m|\le M(N)\) is necessary. There is a terminating search for such a threshold. The bound above gives compact explicit boxes for the first \(2N+1\) scattered coefficients. For each such vector \(c\), let \(V_c\) be the plane plus the centered multipole sum of degree \(N\). For each of the 28 axes form
\[
    \max_{t\in I}\ \min_{|y|\le9}|V_c(tv+yv^\perp)|.
\]
Its minimum over all coefficient boxes and axes is strictly positive. Otherwise the corresponding finite outgoing multipole plus plane would have a zero on every tested line, hence infinitely many zeros in a compact set away from its source. The local real-analytic zero graph would contain an arc, excluded by the single-site finite-multipole theorem. The case of a pure plane is immediate. All extrema here concern computable functions with effective derivative bounds on explicit compact sets disjoint from the origin. Rational grids for the coefficients and the two interval coordinates with uniform enclosure errors therefore eventually give a positive lower bound. Choose \(M(N)>N\) by the preceding geometric estimate to make the remainder less than half this bound. This proves the finite-band assertion; only the \(N=0\) band above has been numerically specified. [No analytic zero arc for a finite one-site multipole](../planar-two-monopole-exclusion.md#arbitrary-finite-order-multipoles-at-one-site)

There is also a center-independent qualitative far-field conclusion. In normalized coordinates the class of columns with a different rival has strictly positive \(L^2(S^1)\) distance from (i) all single-site multipole columns of any prescribed maximum degree \(N\), with arbitrary site, and (ii) all sums of two monopole columns, with arbitrary sites. For a proof by contradiction, take ambiguous columns approaching one of these model classes. The native circle bound and large-order estimates give subsequential convergence of the columns in \(L^2\), and of the native fields uniformly on compact subsets of \(r\ge2.5\) (the same estimate works on every fixed collar \(r>b\)). Pass to a fixed witnessing axis. Each line \(t\in I\) still contains a limit zero by spatial compactness on that line. Hence the limit has a nontrivial analytic zero arc.

For (i), write the model far fields as \(e^{-i\omega\cdot y_j}P_j(\omega)\) with trigonometric polynomials of degree at most \(N\). Their norms bound those of \(P_j\), a fixed finite-dimensional space. Extract a limiting polynomial. An escaping site gives weak limit zero by Fourier decay of integrable circle densities (by smooth approximation and stationary phase); bounded sites yield another one-site model. For (ii) the known strong-limit classification gives two monopoles, a monopole and a directional dipole at one site, or zero. By exterior uniqueness and analytic continuation the limiting total coincides with its finite-source representation on \(r>b\) away from the isolated sites. Any zero arc there contains a subarc avoiding those sites. Each possible nonzero model is excluded by the corresponding no-arc theorem, and the pure incident plane has no zero. Earlier strict distances from such models concerned one fixed physical column. Here the distance is uniform over the entire native ambiguity class. [Two-site exclusion and collision of sites](../planar-two-monopole-exclusion.md#strict-data-distance-from-every-pair-of-monopoles)

The test uses a positive length of wall projections forced by the same field in both caps. A general attainable column may have far larger higher-order readings than (1); a one-wave proof for every native shape still requires another obstruction.
