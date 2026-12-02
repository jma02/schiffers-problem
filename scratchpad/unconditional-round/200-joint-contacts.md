# Joint circumcircle contacts at native radius 2.33

Scale to \(k=1\), center the native enclosing disk \(B_a\) at zero, take \(a=233/100\), and prescribe \(e^{ix}\). A rival has minimum enclosing radius \(R>3.79\). At this endpoint two independent transverse contacts near \((0,\pm4)\) are jointly excluded using only pressure and first derivatives. Axial circumcircle contacts behave differently. A single seven-mode outgoing expansion satisfies exact optical balance, every native real trace-energy inequality, and the third-order soft-wall jets at both tips of an ellipse with circumradius four. Together these results delimit a second-order joint-contact approach to excluding the last rival. [One-wave radius and width restrictions](199-rival-radius.md) · [Earlier coupled contact calculation](184-coupled.md) · [Interval verifier](200-joint-contacts.py)

## Which contacts are available

A minimum enclosing circle of a compact planar rival \(K\) has an antipodal contact pair or a contact triple whose convex hull contains its center. Write \(D\) for its closed circumdisk. Every contact \(p\) outside the *closed* native disk is accessible from the common exterior. Indeed \(p\) has a neighborhood disjoint from the native disk. Its portion outside \(D\) meets the connected exterior of \(D\cup B_a\). For intersecting disks their union is star-shaped about an intersection point, and for disjoint disks the exterior is path connected as well. At \(p\), the arc of the rival wall on the fluid side belongs locally to the same component by its one-sided graph. The native physical total therefore vanishes on that arc. Native contact with its enclosing circle follows by the limiting argument for the filled-disk energies. [Supporting-point regularity](172-walls.md) · [Real phase energies](180-quadrature-budget.md)

The geometric bounds alone need not make two circumcircle contacts accessible. The ellipse centered at \((5/2,0)\) with semiaxes \((4,2)\) meets every outer polygon bound and has width at least four in every direction. Its only circumcircle contacts are \((-3/2,0)\) and \((13/2,0)\). The first lies strictly inside \(B_a\), where the native outgoing expansion supplies no test. For either ellipse in this note, containment in the seven-sided family follows by comparing its support \(c v_x + \sqrt{A^2v_x^2+B^2v_y^2}\) with the stated levels for each normal. [Outer polygon](196-beveled-list.md)

## A shared linear reading at any finite number of contacts

Use the real cosine and sine basis with \(w_0=1\), \(w_n=2\) for \(n>0\). Write the outgoing expansion as
\[
 \sum_{n\ge0} w_n H_n^{(1)}(r)(b_{n,c}\cos n\theta+b_{n,s}\sin n\theta),
 \qquad b_{0,s}=0.
\]
The incident cosine coefficients are \(i^n\). Let \(s_n=Y_n(a)/J_n(a)\). For a real \(\lambda\) with \(\lambda-s_n>0\), the summed energy plus \(\lambda\) times the optical identity is nonpositive. Take complex linear combinations of the vanishing native readings at *all* contacts, and sum them. Denote the incident part by \(p\) and the two complex symbols of order \(n\) by \(f_{n,c},f_{n,s}\), with \(w_n\) factored out. Adding twice the real part of the combined reading to the energy, then minimizing over each outgoing coefficient, gives the following necessary condition
\[
  2\Re p-\sum_{n\ge0}\frac{w_n}{\lambda-s_n}
 \left(\left|\frac{\lambda-i}{2}(-i)^n+f_{n,c}\right|^2
                       +|f_{n,s}|^2\right)\le0.
\]
The modulus squares contain cross terms from distinct positions. In particular, one set of weights can test three contacts with arbitrary directions. If readings depend affinely on independent tangent-slope or curvature parameters, this lower bound is jointly concave in those parameters. Strict positivity at every vertex excludes the entire parameter box. The same completion in the two real coordinates of each coefficient admits the anisotropic matrices of the real-phase verifier. [Single-contact square completion](182-real-jets.md)

For the verified instance, take an upper and a lower position independently, with the following constraints at each
\[
 63/16\le r\le65/16,\qquad |x|/r\le 1/32,\qquad
       U=U_x+qU_y=0,\quad |q|\le1/32.
\]
The two values of \(q\) can differ. These constraints include possible antipodal circumcircle contacts from a nearly vertical diameter, and permit independent deviations of the two positions. At each position use \(\alpha U+\beta(U_x+qU_y)\), where \(\alpha=9-0.32i\), \(\beta=-0.89-19.9i\), and take \(\lambda=16\). The verifier divides each radial and direction-cosine interval into eight, checks both endpoint slopes independently, and obtains a lower bound greater than \(0.42\) on all \(128^2\) products. The sign of \(y\) selects the upper or lower half-plane. For comparison, at each exact tip \((0,\pm4)\) alone the *same* scalar energy \(Q+16L\), minimized under \(U=U_x=0\) over orders zero through four, is below \(-7.65\). Indeed pressure and the horizontal derivative have orthogonal coefficient rows at these tips. If \(m_p,m_x\) are their residuals at the energy center, \(g_p,g_x\) their squared dual norms and \(B_4\) the squared radius from these orders, the constrained minimum equals \(|m_p|^2/g_p+|m_x|^2/g_x-B_4\). The verifier checks this quantity directly. Thus the exclusion uses information lost by imposing this particular energy bound on the two contacts separately. For \(n>16\) the two angular symbols of one reading have Euclidean norm at most \(G|H_n(r_*)|(1+n/r_*)\), with \(r_*\) the common radial lower bound. The bound follows by rotating the radial and angular derivative symbols by \(n\theta\). Summing the growth factors \(G\) bounds the omitted joint terms, including the cross terms. [All-order tail estimates](162-trace.py)

## Both axial contacts admit the entire third-order jet

Use an ellipse centered at \((1,0)\) with semiaxes \(4\) and \(\sqrt{200/13}\). Its width exceeds \(7.8\) in every direction. The endpoints \((5,0)\), \((-3,0)\) are both exterior to the native disk and are its only circumcircle contacts. At both the ellipse has curvature \(\kappa=13/50>1/4\). Write the prescribed wave plus the outgoing part with cosine coefficients \(b_0,\ldots,b_6\) and zero sine coefficients. At either tip write \(d=\operatorname{sign}(x)\), \(r=|x|\), \(v=(d,0)\), and \(H=H_n^{(1)}(r)\). The two mode symbols for \(U\) and \(U_{yy}-\kappa U_v\) are
\[
 d^n H,\qquad
 d^n\big((1/r-\kappa)H'-(n/r)^2 H\big).
\]
Their incident terms are \(e^{ix}\) and \(-\kappa di e^{ix}\). Thus the four complex equations at the tips determine \(b_0,\ldots,b_3\) affinely from the three remaining coefficients. Reflection across the incidence axis makes the trace on each local ellipse graph even in \(y\). Its first and third derivatives vanish identically at the tip. The two displayed equations set its value and second derivative to zero as well.

With the notation of the real-phase energies the exact requirements are
\[
 L=\sum_n w_n(|b_n|^2+\Re((-i)^n b_n))=0,\qquad Q+|C|\le0,
\]
where \(Q=\sum_n w_n[-s_n|b_n|^2+\Im((-i)^n b_n)]\) and \(C=\sum_n w_n[(s_n-i)b_n^2-i^{n+1}b_n]\). The verifier sets
\[
 b_4=-0.32249367520-0.15825776455i,\quad
 b_5=0.05676294789+0.02597054729i,\quad
 b_6=t+0.01226341488i,\quad |t-0.03572207826|\le10^{-7}.
\]
Outward Hankel intervals show the four-by-four determinant is nonzero. Cramer's rule gives opposite optical signs at the two endpoints, below \(-5.1898\times10^{-6}\) and above \(5.1889\times10^{-6}\), respectively. On the entire segment \(Q+|C|<-0.05386\). Continuity supplies a single \(t\) obeying every constraint. The finite-jet and energy conditions therefore admit a common column for this geometrically allowed pair.

## A fourth-order condition distinguishes the axial column

At any regular contact \(U_v\ne0\), a suitable real quadrature has a nonzero normal derivative. Its zero set gives an analytic graph \((t,h(t))\) in tangent and normal coordinates. The wall coincides locally with this graph, by its one-sided graph property and uniqueness in the implicit function theorem. Write \(s=-h''(0)\), \(b=h'''(0)\). Differentiating the zero trace through orders three and four and eliminating the real \(h''''(0)\) gives
\[
 A+bU_v=0,\qquad \Im\big(\overline{U_v}(B+4bU_{tv})\big)=0,\quad
 A=U_{ttt}-3sU_{tv},\quad B=U_{tttt}-6sU_{ttv}+3s^2U_{vv}.
\]
The second-order relation \(U_{tt}=sU_v\) fixes \(s\), and \(b=-\Re(\overline{U_v}A)/|U_v|^2\). Thus the fourth-order test uses only values of the same physical field and its derivatives at the contact. It requires no a priori bound on the derivative of curvature.

At the two axial contacts the odd tangential derivatives vanish by reflection, so \(b=0\). Helmholtz gives \(U_{tttt}=U+2U_{vv}+U_{vvvv}\) and \(U_{ttv}=-U_v-U_{vvv}\). As \(U=0\), the relevant determinant becomes
\[
 \Im\big(\overline{U_v}[U_{vvvv}+6sU_{vvv}+(2+3s^2)U_{vv}]\big).
\]
Over the whole certified coefficient segment this lies in \((0.0020390,0.0020560)\) at \(x=5\) and in \((-0.71288,-0.71122)\) at \(x=-3\). In particular \(U_v\ne0\) at both. Either fourth-order test excludes a wall arc through its tip for this entire segment. Excluding all physically possible columns, positions and contact configurations at \(a=2.33\) remains open. [Real-phase inequalities](180-quadrature-budget.md) · [Earlier scalar two-contact witness](175-paired-contacts.md)

Run both interval checks from the repository root.

```sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --python 3.11 --with numpy python -IB scratchpad/unconditional-round/200-joint-contacts.py
```
