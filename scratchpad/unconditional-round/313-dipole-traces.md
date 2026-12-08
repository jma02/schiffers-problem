# A degenerating chamber at the disk dipole has two inner modes and an exterior mode

Suppose a sequence of planar sound-soft obstacles lies in disks of scaled radius \(a=j_{1,1}\), the first positive zero of \(J_1\). Scale lengths by the wavenumber, center the disks at zero, and rotate the incident plane to \(e^{ix_1}\). Use the bounded, one-sided \(C^{1,\mathrm{Dini}}\) class with connected exterior. For each obstacle suppose that one bounded nonzero chamber \(C_i\) of its native total field has \(\lambda_1(C_i)\to1\). Its two real quadratures are independent Dirichlet eigenfunctions at one. A common exterior guard contains all the chambers. The [ground-state gap](312-ground-state-gap.md) rules out this sequence if the scaled material areas have a fixed positive lower bound.

Under these assumptions, after a subsequence, **every bounded-energy chamber limit has zero trace on the entire disk circle and on one diameter.** The chamber restricted to a slightly larger disk converges, after dilations tending to one, to the two open half-disks with Dirichlet conditions. Its first two eigenvalues tend to one and its third stays strictly above one. On the full chamber a third low mode must put its mass outside the disk. This description is conditional on existence of the sequence.

## A trial converging strongly to a disk dipole

Fix \(r_j\downarrow a\) with \(r_j>a\) and \(g_j\downarrow0\) with \(g_j>0\). Apply the local cutoff argument with \(r_{0,j}=(a+r_j)/2\). For each \(j\) it gives a positive gap for every chamber with \(\lambda_2(C\cap B_{r_j})\ge1+g_j\). Choose strictly increasing indices \(i_j\) so late that \(\lambda_2(C_{i_j}\cap B_{r_j})<1+g_j\). Set
\[
             s_j=a/r_j,\qquad X_j=s_j C_{i_j},\qquad O_j=X_j\cap B_a,
             \qquad \nu_j=\lambda_1(X_j)=s_j^{-2}\lambda_1(C_{i_j})\to1 .
\]
In the first two Dirichlet modes of \(O_j\), choose a real unit \(L^2\) combination \(h_j\) perpendicular to the radial ground state of \(B_a\). Extend it by zero to the plane. The second disk eigenvalue is one, so
\[
                  1\le \|\nabla h_j\|_2^2 < s_j^{-2}(1+g_j)\longrightarrow1 .
\]
Weak \(H^1_0(B_a)\) and strong \(L^2(B_a)\) compactness give a unit limit attaining the second disk Rayleigh quotient. It is a real disk dipole \(h\). The gradient norms converge, giving strong \(H^1(\mathbb R^2)\) convergence of the zero extensions. After choosing its axis, \(h\) is a nonzero multiple of \(J_1(r)\cos\theta\). Write \(I\) for its open nodal diameter and \(B_+,B_-\) for the two open half-disks. [Local cutoff and disk endpoint](312-ground-state-gap.md#how-many-chambers-can-lack-the-uniform-gap-at-any-planar-size)

## The traces of all bounded-energy limits

Take any \(z_j\in H^1_0(X_j)\) whose zero extensions are uniformly bounded in \(H^1(\mathbb R^2)\) and converge weakly to \(z\). We give the proof for real functions and apply it separately to the two parts of a complex function. Use the nonnegative symmetric form on \(H^1_0(X_j)\) given by
\[
              b_j(f,g)=\int_{\mathbb R^2}(\nabla f\cdot\nabla g-\nu_j fg).
\]
Both \(h_j\) and \(|h_j|\) belong to this form domain and have \(b_j(h_j,h_j)=b_j(|h_j|,|h_j|)\to0\). For every \(\phi\in C_c^\infty(\mathbb R^2)\), the test \(\phi z_j\) belongs to \(H^1_0(X_j)\) and \(b_j(\phi z_j,\phi z_j)\) is bounded. Cauchy–Schwarz for \(b_j\) therefore gives \(b_j(h_j,\phi z_j)\to0\) and \(b_j(|h_j|,\phi z_j)\to0\). The moduli converge strongly in \(H^1\) as well. This follows from the real Sobolev chain rule and strong gradient convergence, since \(\nabla h=0\) almost everywhere on \(\{h=0\}\). Passing to the limit gives, for \(f=h,|h|\),
\[
     \int_{\mathbb R^2} \bigl(\nabla f\cdot\nabla(\phi z)-f\phi z\bigr)=0 .   \tag{1}
\]
For \(h\), Green's formula on the disk identifies (1) with \(\int_{\partial B_a}\partial_\nu h\,\phi\operatorname{Tr}z=0\). Its circle conormal is a nonzero multiple of \(\cos\theta\), because the Bessel zero is simple. Thus \(\operatorname{Tr}z=0\) almost everywhere on the circle. Apply (1) for \(|h|\) on the two half-disks separately. Their circular terms vanish by this trace. The two outward derivatives of \(|h|\) on \(I\) sum to \(-2|\nabla h|\). Its magnitude is positive everywhere on \(I\), including the disk center. We obtain \(\operatorname{Tr}z=0\) almost everywhere on the entire diameter.

Equivalently \(z\in H^1_0(\mathbb R^2\setminus(\partial B_a\cup\overline I))\). Indeed its restrictions to the two Lipschitz half-disks and to the exterior of the circle have zero boundary trace. Approximate them by compactly supported smooth functions in their respective domains and add their zero extensions. The statement also holds for weak limits taken in the original coordinates on \(C_{i_j}\). Dilating a bounded weakly convergent sequence by \(s_j\to1\) preserves its weak limit, as follows by changing variables against smooth compactly supported tests. The trace theorem applies to bounded-energy chamber sequences. The unnormalized physical pressures may have unbounded energy.

## Exact convergence of the inner Dirichlet problem

The spaces \(H^1_0(O_j)\), extended by zero into \(H^1_0(B_a)\), converge in the sense of Mosco to \(H^1_0(B_+\cup B_-)\). For the weak-limit condition, every bounded sequence from these spaces has limits supported in \(\overline B_a\) and the trace result puts them in the asserted space. For strong recovery first take \(\phi\in C_c^\infty(B_+\cup B_-)\). The function \(\phi/h\), extended by zero off its support neighborhood, is a smooth compactly supported multiplier in the disk, since \(h\) never vanishes there on the support of \(\phi\). Then
\[
                  h_j\,(\phi/h)\in H^1_0(O_j),\qquad
                  h_j\,(\phi/h)\longrightarrow \phi\quad\text{in }H^1 .
\]
Density and a diagonal choice give recovery for every member of the limit space.

All ordered Dirichlet eigenvalues converge to those of the disjoint half-disks. For the upper bound recover a finite basis of limit eigenfunctions and apply min–max to its span. For the lower bound use Rellich compactness in the fixed disk on the orthonormal eigenfunctions of \(O_j\) with bounded energies. Their limits remain orthonormal, satisfy the weak-limit condition, and lower semicontinuity applies to every linear combination. Each connected half-disk has simple ground energy one with ground state \(|h|\), and the two half-disks are congruent. In particular
\[
            \lambda_1(O_j),\lambda_2(O_j)\to1,\qquad
            \lambda_3(O_j)\to\lambda_2(B_+)>1 .                       \tag{2}
\]

## The third chamber trial has exterior mass

In \(X_j\) choose a real unit \(L^2\) combination \(w_j\) of its ground state and the scaled two native quadratures that is orthogonal to each half-disk ground state extended by zero. This is possible since the three trial directions are independent. The span has Rayleigh quotients between \(\nu_j\) and \(s_j^{-2}\), so \(b_j(w_j,w_j)\to0\). All \(X_j\) lie in a fixed ball. After extraction, \(w_j\rightharpoonup w\) in \(H^1(\mathbb R^2)\) and \(w_j\to w\) in \(L^2\) with \(\|w\|_2=1\).

On each half-disk the limit has zero trace. For a smooth test \(\phi\) compactly supported inside it take the strongly recovering test \(h_j(\phi/h)\). Cauchy–Schwarz for \(b_j\) and passage to the limit show \(\int\nabla w\cdot\nabla\phi=\int w\phi\). Thus \(w\) is a multiple of the ground state on each half-disk. The two orthogonality conditions pass to the limit and make both multiples zero. Consequently
\[
                 \int_{X_j\setminus B_a}|w_j|^2\longrightarrow1 .
\]
The limit gives a geometric lower bound as well. It has \(\int|\nabla w|^2\le1\), unit mass and bounded support outside the open disk. By symmetric decreasing rearrangement of \(|w|\) and the ground eigenvalue of a disk, its nonzero set has area at least \(\pi j_{0,1}^2\). Along an almost-everywhere convergent subsequence, almost every nonzero point of \(w\) must belong to all sufficiently late \(X_j\). We conclude
\[
                  \liminf_j |C_{i_j}\setminus B_{r_j}|
                         \ \ge\ \pi j_{0,1}^2                         \tag{3}
\]
in the original scaled coordinates. The area beyond any fixed slightly larger disk \(B_{a+t}\) has lower limit at least \(\pi j_{0,1}^2-\pi((a+t)^2-a^2)\), by subtracting the area of the intervening annulus. Physical areas acquire a factor \(k^{-2}\).

This exterior area can be located using the limiting measured field. By [exterior compactness](191-all-size-planar-list.md#compactness-on-any-fixed-exterior-collar), a further subsequence of the original native fields tends locally uniformly on \(|x|>a\) to \(U_\infty\), the incident plane plus an outgoing wave. In those original coordinates \(w_j(s_j\,\cdot)\to w\) strongly in \(L^2\), by strong convergence of \(w_j\) and continuity of dilations on the fixed limit. After extraction almost every point where \(w\ne0\) lies in all late \(C_{i_j}\). Almost all such points also have \(U_\infty\ne0\) by analyticity. If any of them could reach the far region along a compact path in \(\{|x|>a,\ U_\infty\ne0\}\), the path would have positive clearance and uniformly positive pressure for all late native fields. It would carry that native chamber to the common nonzero region outside the guard. Thus the union of the bounded components of \(\{|x|>a,\ U_\infty\ne0\}\) has area at least \(\pi j_{0,1}^2\).

Equations (2) and (3) constrain the same bounded nonzero chamber of the native field. A limiting datum with less exterior area cut off from infinity already excludes this degeneration. Whether every attainable sequence at the exact dipole radius can be excluded remains open.
