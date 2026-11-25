# Eight fixed directions for arbitrarily long connected planar obstacles

At every prescribed wavenumber \(k>0\), the eight planar directions
\[
 (\pm1,0),\qquad (0,\pm1),\qquad (\pm\sqrt3/2,\pm1/2)
\]
identify an explicit family of connected smooth sound-soft obstacles of **unbounded electrical diameter** among all compact regular closed sound-soft rivals with connected exterior. Here a regular closed solid \(K\) satisfies \(K=\overline{\operatorname{int}K}\), and we use the variational Dirichlet boundary condition. The four sign combinations in the last pair are independent. For each integer \(m\ge1\) a central cell contains a straight segment of \(m\) wavelengths and has transverse width at most one wavelength. Its width oscillates along that segment, and every such cell has no star center. The same directions identify any finite selection of cells of the same standing wave, with arbitrary common translation. The rival may have any number of components.

The construction extends to \(n\ge2\) with \(5\cdot2^{n-1}-2\) prescribed directions, including eighteen in three dimensions. The directions depend only on the dimension. In each dimension the connected examples already have unbounded electrical diameter. The construction uses exact far-field equality for the individual traveling waves and imposes a nodal-domain hypothesis on the true obstacle. The unrestricted question for general true obstacles remains open. [Earlier six-wave planar arrays](six-wave-periodic-ovals.md) · [Six directions in narrow opposite arcs](antipodal-angular-jets-on-a-planar-wall.md)

## The planar cells

Use wavelength-scaled coordinates, so \(k=1\). Put \(\alpha=\sqrt3/2\), fix \(0<c<1\), and form the real entire Helmholtz field
\[
 P_b(x,y)=\cos y+b\cos(\alpha x)\cos(y/2)+c\cos x .
\]
The identity \(\alpha^2+1/4=1\) gives exactly the eight incident directions above for every \(b>0\). Each line \(y=(2j+1)\pi\) has \(P_b=-1+c\cos x<0\). In the strip \(|y-2j\pi|<\pi\) write \(h=\cos((y-2j\pi)/2)\). Then
\[
 P_b=2h^2+(-1)^j b\cos(\alpha x)h+c\cos x-1,\qquad 0<h\le1 .
\]
As a polynomial in \(h\) it has two real roots of opposite signs, since the constant term is strictly negative. Its positive root \(H_j(x)\) is real analytic and simple. The points of positive field on a vertical line form the single interval
\[
     |y-2j\pi|<2\arccos H_j(x)
\]
whenever \(H_j(x)<1\). This happens precisely when the center trace
\[
    G_{j,b}(x)=1+(-1)^j b\cos(\alpha x)+c\cos x
\]
is positive. When \(G_{j,b}(x)=0\), the two boundary graphs meet at the strip center.

Outside a countable exceptional set of positive \(b\), every zero of both center traces is simple. At a zero, \(\cos(\alpha x)\ne0\) since \(1+c\cos x>0\). A multiple zero makes \(b\) a signed critical value of \((1+c\cos x)/\cos(\alpha x)\). This quotient is nonconstant analytic on each interval between its poles, as its numerator stays positive at each finite endpoint. Its critical values form a countable set. At the center of a strip, simplicity of the center trace gives a nonzero \(x\) derivative of \(P_b\). Away from the center on a zero graph the derivative in \(h\) and the derivative of \(h\) in \(y\) are both nonzero. Thus zero is a regular value of \(P_b\).

Choose \(b>1-c\) outside the exceptional set. Both center traces take negative values arbitrarily far in either longitudinal direction. For the plus trace, \((\cos(\alpha x),\cos x)\) comes arbitrarily close to \((-1,-1)\), where its value would be \(1-b-c<0\). For the minus trace use \((1,-1)\). Indeed one can take \(x=(2m+1)\pi\) and use density of irrational rotation by \(2\pi\alpha\), also in each tail. Consequently all positive intervals of every center trace are bounded. The above pair of graphs closes smoothly over each such interval, producing one compact analytic Jordan curve. Its whole bounded side has \(P_b>0\). These are all the zeros. The filled curves for a fixed \(b\) are pairwise disjoint.

At \(b_*=1-c\) the plus trace is
\[
       (1-c)(1+\cos(\alpha x))+c(1+\cos x)>0
\]
for every real \(x\). Equality would require \(x/\pi\) and \(\alpha x/\pi\) both to be odd integers. For any prescribed \(L>0\) the minimum on \([-L,L]\) is therefore positive. Choose \(b>b_*\) close enough, avoiding the countable exceptional set, that the plus trace remains positive on this interval. Its containing positive interval is bounded by the preceding paragraph. The corresponding single cell contains \([-L,L]\times\{0\}\), while its entire transverse width is at most \(2\pi\). Changing \(b\) changes coefficients and shapes while preserving the incident directions and wavenumber.

### An explicit cell of length at least \(m\) wavelengths

For each integer \(m\ge1\), take \(c=1/2\) and \(b=1/2+1/[224(m+1)^2]\). The positive cell containing the origin contains the segment \([-\pi m,\pi m]\times\{0\}\), and the full zero set is regular.

First, any algebraic \(c\in(0,1)\) and algebraic \(b\in(1-c,1+c)\) avoid multiple center zeros. At such a zero the two equations for the value and first derivative yield
\[
       b^2=(1+cX)^2+\frac{c^2}{\alpha^2}(1-X^2),\qquad X=\cos x.
\]
The quadratic coefficient is nonzero, so \(X\) is algebraic, and the zero-value equation makes \(\cos(\alpha x)\) algebraic too. Thus both \(e^{ix}\) and \(e^{i\alpha x}\) are algebraic. When \(e^{ix}\ne1\), the latter is a value of the former raised to the irrational algebraic power \(\alpha\), contradicting the Gelfond–Schneider theorem. When \(x=2\pi l\) for a nonzero integer \(l\), apply the same theorem to \((-1)^{2l\alpha}\). The remaining point \(x=0\) would require \(b=1+c\). [Niven, proof of the Gelfond–Schneider theorem](https://www.cambridge.org/core/books/abs/irrational-numbers/gelfondschneider-theorem/BEB195D155B5E21FC90467893CFBEE6E)

For \(|x|\le\pi m\), take odd integers \(q,p\) nearest to \(x/\pi,\alpha x/\pi\), respectively, and write \(s=x-\pi q\), \(t=\alpha x-\pi p\). Using \(1-\cos s\ge 2s^2/\pi^2\) for \(|s|\le\pi\) and the same bound for \(t\) gives
\[
   G_{0,1/2}(x)\ge \frac{s^2+t^2}{\pi^2}
     \ge \frac{(\alpha q-p)^2}{1+\alpha^2}
     \ge \frac{1}{112(m+1)^2}.
\]
Indeed \(|3q^2-4p^2|\ge1\), while \(4|\alpha q+p|\le8(m+1)\) by the nearest-odd-integer choice. The displayed change in \(b\) is at most half this uniform lower bound. Hence the whole segment stays strictly inside one positive cell.

The upper wall there is the graph of the half-width \(W(x)=2\arccos H_0(x)\). At \(x=3\pi/2+2\pi l\) the partial derivative in \(x\) of the defining quadratic, with \(h=H_0(x)\) held fixed, is at least \(1/2-b\alpha>1/20\). The derivative in \(h\) is positive and at most \(4+b\). Implicit differentiation gives \(W'(x)>1/50\). At \(x=\pi/2+2\pi l\) the same calculation gives \(W'(x)<-1/50\). These alternating slopes yield arbitrarily many width extrema on the segment.

In fact all the explicit cells have empty star kernel. The lower bound for \(G_{0,1/2}\) with interval parameter \(3/2\) gives \(1/700\) on \([-3\pi/2,3\pi/2]\), whereas \(b-1/2\le1/896\) for every \(m\ge1\). Thus the graph reaches \(x_0=3\pi/2\). Both sine and cosine are negative at \(\alpha x_0\), since \(\pi<\alpha x_0<3\pi/2\). The root equation there gives \(2H^2=1-b\cos(\alpha x_0)H>1\) for \(H=H_0(x_0)\), so \(W(x_0)<\pi/2\). Also
\[
 W'(x_0)=\frac{2(1/2-b\alpha\sin(\alpha x_0)H)}
 {(4H+b\cos(\alpha x_0))\sqrt{1-H^2}}
 >\frac{1}{4H\sqrt{1-H^2}}\ge\frac12 .
\]
Hence \(x_0W'(x_0)>3\pi/4>W(x_0)\), so the upper wall point \(p=(x_0,W(x_0))\) satisfies \(p\cdot\nu(p)<0\). The cell is centrally symmetric. Any star center \(z\) would satisfy both \((p-z)\cdot\nu(p)\ge0\) and \((-p-z)\cdot(-\nu(p))\ge0\), since segments from \(z\) reach these smooth wall points from the inside. Adding contradicts the strict sign.

## Excluding the last rival

The following observation works in every dimension \(n\ge2\). Suppose a real finite sum \(P\) of the prescribed unit-frequency plane waves has regular zero level. Assume that each compact connected component of that level bounds a bounded connected open set where \(P\) has one strict sign, that its entire boundary is the specified component, and that the resulting closed fills are pairwise disjoint. Select any nonempty finite collection of these fills as the true solid. Its complement is connected. For example a path from an exterior point to infinity can be detoured around the selected fills through their disjoint connected exterior collars. The same holds for a finite union of two such selections.

The scattered field of the true solid for the coherent incident field \(P\) vanishes since \(P\) has zero trace on its wall. Equality of the individually measured columns makes the rival \(K\) transparent to \(P\), by linearity, Rellich's lemma and continuation in its connected exterior \(E\). The variational Dirichlet condition puts every compact smooth cutoff of its zero-extended total in \(H^1_0(E)\), identified with a subspace of \(H^1(\mathbb R^n)\). Thus \(P\mathbf1_E\) belongs locally to \(H^1\). In any ball where \(P\ne0\), division gives an \(H^1\) characteristic. Its weak gradient is zero by differentiating \(\mathbf1_E^2=\mathbf1_E\), so it is almost everywhere constant on the ball. Every ball about a wall point contains open parts of both \(E\) and \(\operatorname{int}K\) by regular closedness. Hence \(\partial K\subset\{P=0\}\) pointwise. [Variational Dirichlet scattering](https://arxiv.org/html/2601.19456v1#S1) · [Transparent-field wall argument](generic-extra-waves-for-transparent-planar-solids.md)

In a regular level chart about any wall point the zero sheet has two connected local sides. Each side is wholly material or wholly exterior, since it misses \(\partial K\). Both kinds occur, so their common sheet is entirely wall in this chart. Thus the wall is relatively open and closed in the zero level and consists of complete components of that level. Compactness gives a finite cover of the wall by such charts, each meeting just one component. All the wall components are therefore compact and finite in number. By Jordan–Brouwer separation and connectedness of \(E\), the bounded side of each is contained in \(K\). The exterior of these finitely many disjoint fills is connected, misses \(\partial K\), and contains points arbitrarily far away. It is all fluid, proving that \(K\) equals the union of the fills. Translation multiplies the incident coefficients by constants and preserves this argument.

If a fill occurs in just one selection, the obstacle omitting it has a physical total \(U\) for any one prescribed traveling wave on a neighborhood of the whole fill. The joint exterior is connected and reaches the whole cell boundary, so equality of that column gives \(U=0\) there. The real and imaginary parts of \(U\) are linearly independent on its interior. Otherwise a nontrivial real quadrature vanishes throughout the omitting obstacle's connected exterior by unique continuation, contrary to the nondecaying corresponding quadrature of the incident plane wave at infinity. They would give two real Dirichlet modes at the measured energy. But \(P\) has one strict sign on the fill's interior, so that energy is its simple ground-state eigenvalue. This contradiction proves identification against all the stated rivals.

## Higher-dimensional connected examples

Let \(Q\) be a real finite sum of \(N\) unit-frequency plane waves on \(\mathbb R^{p}\), and set \(\beta=\sqrt3/2\). Choose \(a>0\) such that \(a,-a\) are regular values of \(Q\). The field on \(\mathbb R^{p+1}\)
\[
      P(t,y)=a\cos t+\cos(t/2)Q(\beta y)
\]
has \(2+2N\) unit directions. They are the two axial directions and \((\pm1/2,\beta d)\) for each direction \(d\) of \(Q\). On \(|t-2j\pi|<\pi\), put \(h=\cos((t-2j\pi)/2)\). The quadratic
\[
          2ah^2+(-1)^jQ(\beta y)h-a
\]
again has exactly one positive root \(H_j(y)\), with nonzero derivative of the quadratic at the root. Its positive fibers are the intervals \(|t-2j\pi|<2\arccos H_j(y)\) over the open base \(a+(-1)^jQ(\beta y)>0\). All strip boundaries have negative field. The zero hypersurface is regular, because at a seam where \(H_j=1\) regularity follows from the choice of \(\pm a\).

Each bounded connected component \(V\) of an open base yields exactly one compact zero hypersurface. The two graphs over \(V\) join along all of \(\partial V\). Their union with the seams is connected because each graph is connected and they meet in their closures. It is the entire boundary of the connected bounded open set of positive fibers over \(V\). The regular level theorem makes this boundary locally a single smooth sheet at each seam, and the base level theorem gives just one adjacent positive component there. Thus it forms an entire zero component. An unbounded base component produces only unbounded sheets since its graphs project onto the whole component. These descriptions exhaust every zero, and the bounded closed fills are pairwise disjoint. Jordan–Brouwer separation identifies the connected positive region with the bounded side of its compact connected boundary. The preceding scattering argument therefore applies to every finite selection of compact fills.

Start with a planar field and its arbitrarily long bounded positive cell \(C\) constructed above. More generally, given such a cell at any stage, a sufficiently small outward parallel surface encloses it and has \(Q<0\) everywhere, by compactness, regularity and the one-sign interior. The maximum on this parallel surface is \(-\delta<0\). Choose \(0<a<\delta\) with both \(\pm a\) regular values, which is possible by Sard's theorem on a countable exhaustion. In the even strip the component of \(\{Q>-a\}\) containing \(C\) is trapped inside this surface. At \(t=0\) the new bounded connected positive cell therefore contains a copy of \(C\) scaled by \(1/\beta\), including its line segment. Iteration keeps the same direction set for all choices of coefficients and lengths. From \(N_2=8\) and \(N_{p+1}=2+2N_p\) one obtains the stated count. Replacing spatial arguments by \(kx\) gives every prescribed positive measurement frequency.

Every explicit central cell can retain its lack of a star center at every lift. The field and the chosen cell are centrally symmetric. A point \(q\) on \(\partial C\) with \(q\cdot\nu(q)<0\) continues for small \(a>0\) to a nearby point \(q_a\) on \(Q=-a\) with the same strict sign, by regularity and continuity of the normal. The local normal segment connects the perturbed level to \(C\), so \(q_a\) lies on the boundary of the chosen base component. At the new wall point \((0,q_a/\beta)\) the normal has zero \(t\) component and its remaining direction is the outward base normal. The reflected point supplies the second inequality excluding a star center as in the planar argument. Choose \(a\) sufficiently small at each of the finitely many lifts.
