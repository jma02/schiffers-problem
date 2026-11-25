# Six prescribed waves when each band has at most one saddle height

Fix \(p,q>0\) with \(p^2+q^2=1\) and \(q\) irrational. Use the six incident directions \(\pm(0,1),\ \pm(p,q),\ \pm(p,-q)\). In wavelength-scaled coordinates consider
\[
 F(x,y)=c\cos(y+\gamma)+\Re\big(e^{ipx}(A_+e^{iqy}+A_-e^{-iqy})\big),\qquad c>0.
\]
Assume \(a=|A_+|>0\) and \(b=|A_-|>0\) are unequal. Set \(R(y)=|A_+e^{iqy}+A_-e^{-iqy}|\) and \(D(y)=R(y)^2-c^2\cos^2(y+\gamma)\). A band is a connected component of \(\{y:D(y)\ge0\}\). If **every band contains at most one height with \(D=D'=0\)**, these six individual full complex far fields identify every compact regular closed sound-soft solid whose wall lies in \(\{F=0\}\) among all compact regular closed sound-soft rivals with connected exterior. Both the true solid and the rival have connected exterior and use the variational Dirichlet condition. The coefficients, locations, size and number of cells may be unknown. This extends the [regular-level theorem on the same axes](six-fixed-waves-for-long-connected-obstacles.md) to walls with corners and cells touching at saddles. Spatial scaling gives every prescribed positive wavenumber.

## There are at most two singular heights

Put \(s=2(y+\gamma)\), \(t=2qy+\arg(A_+\overline{A_-})\), \(U=2ab\), \(V=c^2/2\), \(h=a^2+b^2-V\). Then \(D=h+U\cos t-V\cos s\). Since \(R\ge |a-b|>0\), a smooth global choice of argument straightens the coordinates to \(u=px+\arg(A_+e^{iqy}+A_-e^{-iqy})\). The zero equation is \(\cos u=L(y)=-c\cos(y+\gamma)/R(y)\). At \(D=0\), \(L=\pm1\) and \(D'=0\) is equivalent to \(L'=0\), precisely the condition that the repeated horizontal root be a critical zero of \(F\).

At any such point \(F_{xx}=-p^2R\cos u\ne0\). The physical Hessian has zero trace by \((\Delta+1)F=0\), so it has strictly negative determinant. At this critical point the coordinate change preserves the sign of the determinant; in the new coordinates the Hessian of \(R(\cos u-L)\) is diagonal with entries \(-RL\) and \(-RL''\). Thus \(LL''<0\) and \(D''=-2R^2LL''>0\). Every singular height is a strict quadratic minimum, with transverse nodal crossings on that horizontal row.

The equations \(D=D'=0\) give \(V\cos s=h+UY\) and \(V\sin s=qU\sin t\), with \(Y=\cos t\). Squaring yields
\[
 (1-q^2)U^2Y^2+2hUY+h^2+q^2U^2-V^2=0.
\]
The derivative of this polynomial at \(Y\) equals \(2U(h+(1-q^2)UY)=UD''/2>0\). Hence at most one root qualifies. There are at most two choices of \(t\bmod 2\pi\), and each determines \(s\bmod 2\pi\) uniquely. Each point of this phase torus can occur at most once on the real height axis, since a nonzero return would require both \(y_2-y_1\) and \(q(y_2-y_1)\) to be integer multiples of \(\pi\). This proves the two-height bound for arbitrary phases. If two heights occur, their phase points are conjugate under \((s,t)\mapsto(-s,-t)\). Consequently \(D\) is symmetric about their midpoint.

## Bounded cells and their contacts

If \(c<|a-b|\), then \(|L|<1\) everywhere and each sign channel extends over the entire height axis. At equality \(D\ge0\), and a zero requires \(\cos t=-1\) and \(\cos s=1\) simultaneously, so there is at most one pinch on the entire height axis. Again there is no bounded nodal domain. In either case compact solids with wall in the zero level cannot have nonempty interior. From now on take \(c>|a-b|\). Negative values of \(D\) occur arbitrarily far in both tails: along \(y=\pi n-\gamma\), irrational rotation brings \(\cos t\) arbitrarily close to \(-1\). Every band is therefore a compact interval \([l,r]\) with simple-zero endpoints. There are no isolated zero bands by the strict-minimum calculation. Interior zeros are precisely the saddle heights.

Read the endpoints and any interior saddle in increasing order, giving each its label \(L(y)=+1\) or \(-1\). At heights with \(|L|<1\), the sign-\(\sigma\) intervals on the horizontal fiber are
\[
 |u-(e_\sigma+2\pi j)|<w_\sigma(y),\qquad
 w_\sigma=\arccos(\sigma L),\qquad e_+=0,\quad e_-=\pi.
\]
Within the band, such a channel closes at a label \(\sigma\). At a label \(-\sigma\) its half-width reaches \(\pi\), and its two endpoints remain zeros. At an interior \(-\sigma\) pinch the open channel continues with the same index on both sides of that height; it stays disjoint from its horizontal neighbors. At a simple endpoint labeled \(-\sigma\), the channel meets a whole horizontal line of strict sign \(\sigma\) just outside the band, hence belongs to an unbounded nodal domain. It follows that the bounded sign-\(\sigma\) domains consist exactly of a channel of fixed index between two consecutive occurrences of the label \(\sigma\). The two wall graphs close at both ends. Their union is a Jordan curve, smooth except possibly at the isolated saddles. Each corner is a transverse nodal sector, so these domains are Lipschitz.

With at most three labels in the list, at most one sign has bounded domains in a band. For two labels there are no contacts between distinct closed bounded cells. For three labels, let \(\sigma\) denote a label repeated at least twice. There are precisely the following possibilities, including reversed lists.

| List of labels | Bounded cells and contacts |
| --- | --- |
| \(\sigma,\sigma,-\sigma\) | One cell per index between the first two heights. No two closed bounded cells meet. |
| \(\sigma,-\sigma,\sigma\) | One cell per index spanning the band. Neighboring indices touch at exactly one point at the middle height. The contact graph is an infinite path. |
| \(\sigma,\sigma,\sigma\) | Two cells per index on opposite sides of the middle height, touching there at exactly one point. Different indices are disjoint. |

Distinct bands have a gap between them. On any compact spatial window only finitely many closed bounded cells meet the window: the analytic nonconstant \(D\) has locally finitely many zeros, and the horizontal fiber centers have spacing \(2\pi\) in \(u\). Thus any finite collection of filled cells has pairwise disjoint interiors and its contact graph is a forest. Its complement is connected. To see this directly, mark all contact points on the Jordan boundaries, adding a vertex on each boundary without one. These curves give a finite embedded planar graph. Each circle initially contributes one independent cycle. Successive one-point identifications along the forest join different components and preserve the sum of their cycle ranks. Euler's formula therefore gives exactly one face per circle and one additional face. The open cell interiors are distinct faces, and filling all of them leaves just the unbounded face.

## Excluding a different selection

For a regular closed solid with wall in \(\{F=0\}\), every nodal domain is entirely material or entirely fluid. Only bounded domains can be material by compactness, and regular closedness recovers the solid as the union of their closures, since the zero level has empty interior. Local finiteness makes the selection finite. Conversely any finite selection has connected exterior by the forest argument, and \(F\) vanishes on its wall. For any compact cutoff, its restriction to the exterior has variational Dirichlet trace zero: multiply it by a Lipschitz cutoff vanishing within distance \(\epsilon\) of the solid and equal to one past distance \(2\epsilon\). On the transition strip \(|F|\) is bounded by a constant times the distance to the wall, by smoothness and its pointwise wall zeros. The cutoff error tends to zero in \(H^1\) on the exterior by dominated convergence. Hence \(F\) is its total field for incident \(F\).

If a rival matches the six columns, linearity, Rellich uniqueness and continuation show that it too has total field \(F\) for that coherent incident field. Its variational zero extension \(F\mathbf1_E\) belongs locally to \(H^1\), with \(E\) its exterior. On any ball where \(F\ne0\), division gives an \(H^1\) characteristic, necessarily constant almost everywhere. Every ball about a wall point has open material and fluid portions by regular closedness. Hence the rival wall also lies in \(\{F=0\}\), so it too is a finite selection.

The joint exterior of two selections is connected by the same forest argument. If the selections differ, take a bounded open cell \(C\) that just one occupies. Its interior lies in the omitting solid's connected exterior. Every regular open wall arc of \(C\) avoids all other selected cells except at finitely many contacts. Near each wall point away from the contacts and corners, the omitting total field \(W\) for any one measured traveling wave is smooth. It agrees on the exposed side with the other total and consequently vanishes on that arc. Its restriction to \(C\) belongs to \(H^1(C)\) by the locally \(H^1\) variational zero extension. The Lipschitz trace is zero almost everywhere on \(\partial C\) since only finitely many points were omitted. Hence \(W|_C\in H^1_0(C)\). Its real and imaginary parts are independent: a real quadrature vanishing on \(C\) would vanish on the whole omitting exterior by continuation, forcing the same nondecaying quadrature of the incident traveling wave to decay at infinity. Yet \(F|_C\) is a one-sign Dirichlet eigenfunction. The cell is connected, so its energy is the simple Dirichlet ground state. The two independent quadratures contradict simplicity.

The proof covers any one singular height, and two when they lie in different bands. With two interior saddles in one band the label list has four entries. The three-label argument no longer rules out bounded cells of both signs sharing boundary arcs or neighbors touching twice. The forest and exposed-cell proof does not settle that case.

For a concrete singular example take \(q=\sqrt3/2\), \(c=\sqrt2\), \(\gamma=\pi/6\), \(\arg(A_+\overline{A_-})=\pi/2\), and the positive \(a>b\) determined by \(a+b=\sqrt{5/2}\), \(a-b=1/\sqrt2\). Then \(h=1/2\), \(U=V=1\), and \(y=0\) gives the critical phase point \((s,t)=(\pi/3,\pi/2)\). To reach its conjugate would require both \(y/\pi\in\mathbb Z-1/3\) and \(qy/\pi\in\mathbb Z-1/2\), impossible by irrationality of \(q\). Thus the row at zero is the unique saddle height. Its band has three labels, so the table supplies a bounded cell with a genuine saddle corner. The six prescribed columns identify that cell against all the stated rivals.
