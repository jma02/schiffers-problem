# A possible second obstacle needs a path of uniformly positive pressure

Fix one incident plane of amplitude one and its full complex far field. Suppose the true planar sound-soft obstacle fits in a disk of radius \(R\), with \(kR\le2.367\). The rival has arbitrary size and may have several components. Use the wall class of the planar five-mode enclosure, which includes \(C^2\) walls. In the proof we center the true disk at zero, scale lengths by \(k\), and write \(U=e^{ix_1}+w\) for its total field. A chamber is a connected component of the true exterior where \(U\ne0\).

**If a distinct rival exists, one bounded chamber \(C\) contains a path of pressure magnitude greater than \(\epsilon_*>0\) between two opposite caps more than \(6.20/k\) apart.** In fact, for one of 28 possible unit axes \(v\), one connected component of \(\{x\in C:|U(x)|>\epsilon_*\}\) occupies more than \(4\cdot10^{-9}/k^2\) of area in **each** of \(kv\cdot x>3.10\) and \(kv\cdot x<-3.10\), in physical coordinates centered on the disk. The pressure threshold can be chosen uniformly over the allowed true obstacles, after normalizing the incident amplitude. We give a way to choose a threshold from the measured exterior field. The universal numerical constant here is for area.

The previous argument put neighborhoods of two wall contacts in the same chamber and obtained positive flux on patches with no uniform size. Its paths could approach zero pressure. The reason a path can now keep a positive pressure margin is that separating two substantial pieces at very small amplitude would require six low Dirichlet modes. The enclosure permits five. [Previous two-contact deduction](309-phase-transport.md) · [Planar enclosure](231-list-two.md)

## How much fluid must reach each side?

In the scaled coordinates let \(Q\) be the previously certified enclosing polygon. There is a bounded nonzero chamber of the true field in \(Q\). Indeed a putative rival has a support contact strictly outside the true disk. On a regular subarc nearby the native field vanishes and its inward collar belongs to a bounded chamber. It cannot cross the frontier of the unbounded common exterior, and the complement of \(Q\) lies in that common exterior. Each such chamber supplies two independent real Dirichlet modes at eigenvalue one, by continuation to the incident sine and cosine at infinity. Its positive ground state has eigenvalue strictly below one. Two different chambers would therefore require six modes in \(Q\). [Chamber argument](309-phase-transport.md#the-two-contacts-forced-by-the-planar-list-bound)

Set \(s=1025/1024\) and \(h=3.105\). For each of the 28 axes take one sign and intersect \(Q\) with all the retained half-planes \(\pm v\cdot x<h\), obtaining a polygon \(P\). **Every such \(P\) has \(\lambda_3(P)>s^2\).** The verifier counts modes through one on an outward-rounded enclosure of \(sP\) using the existing cut-cell bounds. A branch stops when at most two modes remain. Reflection in the incident axis covers both signs of the vertical cut. The search has 59 terminal enclosures, with a maximum depth of 28. A separate count on the full polygon gives \(\lambda_6(Q)>1025/1024\), from upper counts of three even and two odd modes on 18,169 upper-half cells. [Reproduce both counts](310-opposite-caps.py) · [Cut-cell inequality](178-cut-cells.md)

For any \(t<h\), one axis satisfies
\[
 |C\cap\{\pm v\cdot x>t\}| >
 \frac{4\pi(s^2-1)}{28e\,[s^2+(h-t)^{-2}]}
 \quad\text{for both signs}.                                           \tag{1}
\]
To see this, for each axis mark the side with less chamber area beyond \(t\), and retain the half-plane bounded at \(h\) that cuts off that side. Let \(S\) be the union in \(C\) of the marked caps beyond \(t\). On \(C\) take \(\chi\) to be the minimum of the 28 cutoffs that are one through \(t\), fall linearly to zero at \(h\), and stay zero beyond. Thus \(|\nabla\chi|\le1/(h-t)\) and the change occurs in \(S\).

Take any unit vector \(f\) in the span of the three orthonormal chamber modes. Its pointwise squared modulus is at most \(e/(4\pi)\). Indeed the spectral projector through one is bounded on the diagonal by \(e\) times the Dirichlet heat kernel at time one, and the free planar heat kernel has diagonal \(1/(4\pi)\). Put \(m=e|S|/(4\pi)\). The extension of \(\chi f\) lies in \(H^1_0(P)\) since it vanishes outside the closed Lipschitz polygon. With \(H_C\) the Dirichlet Laplacian, \(\|H_C f\|_2\le1\). Testing with \(\chi^2 f\) gives
\[
 \|\chi f\|_2^2\ge1-m,\qquad
 \|\nabla(\chi f)\|_2^2
 =\operatorname{Re}\langle\chi^2 f,H_C f\rangle+\int |f|^2|\nabla\chi|^2
 \le 1+m/(h-t)^2 .
\]
If \(m<1\), the three cutoff functions span a three-dimensional space and their largest Rayleigh quotient is at least \(\lambda_3(P)>s^2\). Rearranging and using the union bound proves (1). The case \(m\ge1\) already suffices. At \(t=3.10\) the verifier gives a rational area lower bound greater than \(\delta=8\cdot10^{-9}\). [Dirichlet heat kernel monotonicity](https://www.sciencedirect.com/science/article/abs/pii/S0022039622000328)

## Why very low pressure cannot separate two substantial pieces

Here is the part that works for other sizes and enclosures. In a bounded nonzero chamber write \(u=\Re U,\ v_2=\Im U,\ \rho=|U|\). Suppose each of several connected patches has \(\rho\ge b>0\), and every unit real linear combination of \(u,v_2,\rho\) has squared integral at least \(\gamma>0\) on each patch. If the patches meet \(m\) distinct components of \(\{\rho>\epsilon\}\), with \(0<\epsilon<b\), then any enclosing open \(Q\) satisfies
\[
 \lambda_{3m}(Q)\ \le\ k^2+
 \frac{2 k^2\int_C |U|}{\gamma\,(\epsilon^{-1}-b^{-1})}.              \tag{2}
\]
Lengths, energies, and eigenvalues in this formula can all be physical or all scaled. It counts how many well-observed pieces can be separated at low pressure.

Put \(B=(\epsilon^{-1}-b^{-1})^{-1}\). On each selected component cut off with \(\eta=B(\epsilon^{-1}-1/\rho)\) when \(\epsilon<\rho<b\) and with \(\eta=1\) when \(\rho\ge b\). Set \(\eta=0\) elsewhere. Its weighted gradient satisfies
\[
 e_0^2:=\int_C\rho^2|\nabla\eta|^2\ \le\ k^2 B\int_C\rho .           \tag{3}
\]
To verify this, write the cutoff profile as \(\eta_0(r)\), extended by zero up to \(\epsilon\) and by one above \(b\). Define \(G(0)=0,\ G'(r)=r^2\eta_0'(r)^2\). Then \(0\le G\le B\), since \(\int_\epsilon^b B^2r^{-2}\,dr=B\). The amplitude equation is \(-\Delta\rho=(k^2-|\nabla\arg U|^2)\rho\). Test it with \(G(\rho)\). Its gradient pairing integrates the squared weighted gradient over the entire transition strip, including the selected component, giving (3). This test is supported away from \(\rho=0\). The reciprocal profile minimizes \(\int_\epsilon^b r^2|\eta_0'|^2\,dr\) among profiles with these two endpoint values by Cauchy–Schwarz.

The three trial functions \(\eta u,\eta v_2,\eta\rho\) belong to \(H^1_0(C)\), as seen by cutting off slightly above \(\epsilon\) and taking the form-norm limit. The field vanishes continuously on the chamber boundary. Put \(q(f)=\int_C(|\nabla f|^2-k^2 f^2)\) and write a normalized linear combination as \(f=\eta\rho(H+c)\), with \(H=a_1\cos\theta+a_2\sin\theta,\ \theta=\arg U,\ a_1^2+a_2^2+c^2=1\). Only the gradient of the phase and periodic functions of the phase are used, so the phase can wind. The eigenfunction equations for \(\rho H,\ u,\ v_2\) and the amplitude equation give
\[
 q(f)=\int_C\rho^2\big[(H+c)^2+(H')^2\big]|\nabla\eta|^2
      -\int_C\rho^2|c\eta\nabla\theta+H'\nabla\eta|^2 .
\]
Indeed the shifted form of \(\eta\rho H\) is \(\int\rho^2 H^2|\nabla\eta|^2\). In the mixed term with \(\eta\rho\), testing the eigenfunction equation with \(\eta^2\rho\) adds \(-\int\eta\rho^2 H'\nabla\theta\cdot\nabla\eta\) to \(\int\rho^2H|\nabla\eta|^2\). The modulus term supplies the remaining negative square in \(\nabla\theta\). Since \((H+c)^2+(H')^2=1+2cH\le2\), we obtain \(q(f)\le2e_0^2\), while \(\|f\|_2^2\ge\gamma\) on the patch. The \(m\) components have disjoint nonzero sets and zero cross terms. Min–max proves (2).

## Obtaining the threshold from one measured field

For this data test fix the center of a disk known to enclose the true obstacle. If the center is unknown, a rejection must cover the feasible centers. Return to scaled lengths and define \(K=\overline Q\cap\{|x|\ge3.10\}\). The measured far field determines \(U\) on a neighborhood of this compact set through its outgoing expansion. Choose \(b>0\) with
\[
             |\{x\in K:|U(x)|<2b\}|<\delta/2.
\]
Such a choice exists because a nonzero real-analytic field has a zero set of area zero. Choose \(r>0\) so that each ball \(B_r(x)\) centered in \(K\) stays outside the true disk and \(|U|\ge b\) on it whenever \(|U(x)|\ge2b\). A bound on \(|\nabla U|\) on the enlarged compact set gives this choice. On all these balls the matrix of \((u,v_2,\rho)\) has a positive minimum eigenvalue, uniformly over the retained centers. At any center a linear dependence on its ball would confine the phase to a finite set of points on the unit circle, making a real quadrature vanish on an open set and hence throughout the native exterior. The incident plane excludes that possibility. Positivity at each center and compactness give a usable \(\gamma\).

There is also an exterior bound for the chamber energy \(E=\int_C|\nabla U|^2\). Take \(r_0=2.38,\ r_1=2.40\). Use a radial cutoff equal to one inside \(B_{r_0}\) and zero outside \(B_{r_1}\) on the zero-extended chamber eigenfunction. Since \(\lambda_1(B_{r_1})>1\), the same cutoff identity gives
\[
 E=\int_C|U|^2\le E_{\max}:=
 \int_{Q\setminus B_{r_0}}|U|^2+
 \frac{\int_{B_{r_1}\setminus B_{r_0}}|U|^2}
 {(r_1-r_0)^2[\lambda_1(B_{r_1})-1]} .
\]
Every term on the right uses the true exterior field. Since \(\int_C\rho\le\sqrt{|Q|E_{\max}}\), choose
\[
              \epsilon=
          \left(\frac1b+\frac{2048\sqrt{|Q|E_{\max}}}{\gamma}\right)^{-1}.
\]
If two of the retained balls centered in \(C\) lay in distinct components above this threshold, (2) would violate the verified sixth eigenvalue. Each retained ball centered in \(C\) belongs entirely to \(C\) because it is connected, lies in the true exterior, and has nonzero pressure. By (1), the retained centers have area greater than \(\delta/2\) in each of the two opposite caps. All those centers therefore lie in one component above the chosen pressure threshold.

The choices can be uniform over the true obstacles. The native fields are precompact with all derivatives on compact subsets outside the radius-2.367 disk. Every limit is the same incident plane plus an outgoing field. This follows from the factorial decay of the high angular coefficients on each strictly larger collar, or from the outgoing representation on a slightly smaller reporting circle after taking a limit there. A sequence violating the small-sublevel-area choice for \(b\) would have a limiting field vanishing on a set of positive area. The limits also exclude a vanishing real quadrature on a ball, so the same compactness supplies uniform \(r,\gamma\) and an upper bound for \(E_{\max}\). This establishes the asserted \(\epsilon_*\). [Exterior compactness argument](191-all-size-planar-list.md#compactness-on-any-fixed-exterior-collar)

Every line \(v\cdot x=t\) with \(2.40\le |t|\le3.10\) meets this path outside the true disk. A uniform bound on \(|\nabla U|\) on that collar gives an interval of uniform positive length in the same chamber on which \(|U|\ge\epsilon_*/2\). The endpoints of the full interval of chamber fluid on that line are native complex pressure zeros. Thus the two exterior zeros cannot collapse together on any of these cuts.

**Current on both sides.** In each opposite cap both signs of \(J\cdot v\), where \(J=\operatorname{Im}(\overline U\nabla U)\), carry a uniformly positive integral. To see this, the zero-extended chamber current is divergence free by the weak Dirichlet equation. Test it with \((\pm v\cdot x-3.10)_+\) times a cutoff equal to one near \(Q\). The signed normal current integrates to zero on each cap. For a compact limiting native field the real analytic function \(J\cdot v\) cannot vanish identically in the exterior of the true disk. If \(d\cdot v\ne0\), its limit at infinity is \(d\cdot v\) in the scaled units. If \(d\cdot v=0\), an identically vanishing normal current would make the phase constant on each forward \(v\)-ray in a distant half-plane where \(|w|<1/2\). The incident phase is constant on such a ray and \(w\to0\). Consequently \(e^{-id\cdot x}U\) is real there and, by analyticity, throughout the exterior of the disk. Its equation then gives \(d\cdot\nabla(e^{-id\cdot x}U)=0\); looking along far \(d\)-rays gives \(U=e^{id\cdot x}\). This is impossible for a collision limit because a rival support supplies a native zero in the fixed compact region \(r\ge3.10\) inside \(\overline Q\). [Opposite support theorem](231-list-two.md) · [Chamber flux identity](../../Schiffer_Ansh/scratchpad/chamber-directional-current.md)

It follows by compactness and (1) that the integral of \(|J\cdot v|\) over either chamber cap is bounded below. Otherwise a limiting analytic normal current would vanish on a set of area at least \(\delta\). The zero signed integral splits this lower bound equally between the two signs. Uniform exterior derivative bounds give small balls of each sign inside each cap: discard a thin strip at the cap plane, find a point of current bounded away from zero for each sign, and shrink around it. Such points also have pressure bounded away from zero since \(|J|\le|U||\nabla U|\). Decreasing \(b\) if needed puts these four balls in the common positive-pressure component. This proves counterflow within each cap. It does not identify a current trajectory joining the two caps.

## A test on the measured exterior

One may allow a path free passage through \(B_{2.40}\), since the interior field need not be known. Outside \(B_{2.38}\) disregard the closure of the unbounded component \(G\) of the measured nonzero field there. Every point in \(G\) already communicates with infinity, so this closure misses the open chamber \(C\). Form the open set
\[
 Q^\circ\cap\bigl(B_{2.40}\ \cup\
       \{\,|x|>2.38:\ |U(x)|>\epsilon\,\}\bigr)\ \setminus\overline G .
\]
If for every tested axis no component of this set covers \(\delta/2\) of area in both opposite caps, there is no distinct rival. This is a sufficient test on a datum, with no rival geometry as input.

**Check on the small-amplitude step.** On the disk of radius \(j_{1,1}\), take \(U=J_1(r)(\cos\varphi+i\alpha\sin\varphi)/\max J_1\), with the maximum taken on this disk and \(0<\alpha\le1\). Between the two opposite radius-of-maximum points of phase zero and \(\pi\), the largest possible minimum path pressure is exactly \(\alpha\). Every connecting path crosses the vertical axis and the circle of radial maximum attains that bound. The chamber and its spectrum stay fixed as \(\alpha\) decreases. Thus the phase independence on the observable patches, quantified by \(\gamma\), matters to a uniform pressure claim. This example is a chamber eigenmode. Numerical quadrature of the amplitude identity and the completed square at \(\alpha=1/8,1/4,1/2\) gives residuals below \(7\cdot10^{-13}\). Run the verifier with the option \(\texttt{--mode-check}\) for this numerical check. [Verifier](310-opposite-caps.py)

**Distance from uniqueness.** The bound rules out a possible last rival whose two substantial outer pieces can communicate only at arbitrarily low pressure. The path follows a pressure superlevel and may run across the current. The argument has not shown that every attainable far field fails the path test, or produced a positive lower bound on flux transported from one cap to the other. The explicit uniform one-wave radius remains \(2.3005/k\). [Current uniqueness bound](304-native-radius.md)
