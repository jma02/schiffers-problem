# Six fixed plane waves identify arbitrarily long connected nodal obstacles

At every prescribed wavenumber \(k>0\), the same six planar traveling-wave directions
\[
  \pm(0,1),\qquad \pm(1/2,\sqrt3/2),\qquad \pm(1/2,-\sqrt3/2)
\]
identify explicit connected real-analytic sound-soft obstacles containing arbitrarily long straight segments. The rival may be **any compact regular closed sound-soft solid with connected exterior**, with the variational Dirichlet condition. The obstacles have empty star kernel, oscillating walls, and width less than \(1.04\) wavelengths in a fixed transverse direction. Each is a single nodal domain of a real sum supported on precisely the six measured directions. The measurements are the six individual full complex far-field columns.

More generally, fix \(p,q>0,\ p^2+q^2=1\), and measure the paired directions on the vertical axis and on the two axes represented by \((p,\pm q)\). These six columns identify **every** sound-soft solid whose wall lies in a regular zero level of any nonzero real standing wave on those axes. The coefficients, phases, translation, number of boundary components and size may all be unknown. The directions for the long connected examples may lie in arbitrarily narrow prescribed antipodal arcs. In dimension \(n\ge2\), a fixed bank of \(2^{n+1}-2\) directions gives arbitrarily long connected smooth examples, including fourteen directions in three dimensions. [Earlier eight-direction construction and higher-dimensional lift](fixed-waves-for-arbitrarily-long-connected-nodal-obstacles.md) · [Six-wave oval arrays](antipodal-angular-jets-on-a-planar-wall.md)

## Regular levels on the three axes

Set \(k=1\) by wavelength scaling. Any real standing wave on the three axes takes the form
\[
  F(x,y)=T(y)+\Re(e^{ipx} B(y)),\qquad
  T(y)=c\cos(y+\gamma),\qquad B(y)=A_+e^{iqy}+A_-e^{-iqy},
\]
with complex \(A_\pm\). Suppose zero is a regular value. If \(B\equiv0\), all zero components are horizontal lines. Otherwise each height with \(B=0\) either has no zero, or has the whole horizontal line as a zero component. In the latter case regularity makes the line relatively open in the zero set and it is relatively closed. A compact zero component therefore projects into a single interval of \(y\) with \(B\ne0\). On that interval write \(B=R e^{i\phi}\) with a smooth argument. In coordinates \((u,y)=(px+\phi(y),y)\), all zeros satisfy
\[
                  \cos u=L(y),\qquad L(y)=-T(y)/R(y).
\]
A compact component attains both extrema of its \(y\)-projection. It cannot be a horizontal segment, since \(R>0\) makes each horizontal zero fiber discrete. At an extremum \(\sin u=0\) by the implicit function theorem, so \(L=\pm1\). At every such tip \(L'\ne0\) by regularity. Each interval of \(\{|L|<1\}\) crossed by the component has two distinct branches at every index,
\[
                  u=2\pi j\pm\arccos L(y),\qquad j\in\mathbb Z .
\]
Along either branch \(y\) ranges over the entire interval. For a compact component both endpoints must be finite, strictly inside \(B\ne0\), and have \(|L|=1\). At these simple tips the local curve turns back into the same interval. A \(+1\) tip joins branches at the same index. A \(-1\) tip joins the plus branch of index \(j\) to the minus branch of index \(j+1\). Opposite tip signs force an index shift by one on each traverse out and back, producing an unbounded component. Equal signs \(\sigma=L(l)=L(r)\) produce simple closed ovals enclosing exactly
\[
      l<y<r,\qquad |u-u_0|<\arccos(\sigma L(y)).
\]
Here \(u_0\in2\pi\mathbb Z\) for \(\sigma=1\), and \(u_0\in\pi+2\pi\mathbb Z\) for \(\sigma=-1\). The entire inside has the sign \(\sigma\) and contains no other zero. The phase coordinate is smooth on a neighborhood of the closed interval, so these are also the bounded Jordan interiors in physical space. This accounts for every compact component. Their closed fills are pairwise disjoint and unnested.

## A phase that follows the long axis

Now fix \(p=1/2,\ q=\sqrt3/2,\ b=1/8\). For any integer \(m\ge5\), set
\[
 a=1+b-\frac{b}{64(m+1)^2},\qquad
 F(x,y)=\cos y+a\cos(px+qy)+b\cos(px-qy).
\]
The coordinates \((s,y)=(px+qy,y)\) are invertible and \(s\) is signed distance from the line \(s=0\). Define
\[
 R(y)e^{i\psi(y)}=a+be^{-2iqy},\qquad
 R(y)^2=(a-b)^2+4ab\cos^2(qy).
\]
Here \(a>b\), so the unique argument in \((-\pi/2,\pi/2)\) is analytic, odd, and satisfies \(|\psi|\le\arcsin(b/a)\). The function \(R\) is positive and even. The straightened zero coordinates are \(u=s+\psi(y)\) and \(L(y)=-\cos y/R(y)\). At \(a_*=1+b\), \(R(y)>|\cos y|\) for every \(y\). Equality would require both \(y=\pi n\) and \(qn\in\mathbb Z+1/2\), impossible for irrational \(q\). Slightly below this threshold the inequality persists on any specified finite interval, while its failures recur farther out.

For the displayed coefficients one has the stronger straight-line estimate
\[
        a+b\cos(2qy)>|\cos y|\qquad (|y|\le\pi m).                 \tag{1}
\]
Indeed write \(t=y-\pi n\) with \(n\) a nearest integer to \(y/\pi\), and \(v=\sqrt3y-\pi j\) with \(j\) a nearest odd integer to \(\sqrt3y/\pi\). We have \(|t|\le\pi/2,\ |v|\le\pi\). The inequality \(1-\cos z\ge2z^2/\pi^2\) on \([-\pi,\pi]\) gives
\[
\begin{split}
 1-|\cos y|+b(1+\cos(\sqrt3y))
 &\ge (2b/\pi^2)(t^2+v^2)\\
 &\ge (b/2)(\sqrt3n-j)^2
 \ge \frac{b}{32(m+1)^2}.
\end{split}
\]
The middle bound uses \(\pi(\sqrt3 n-j)=v-\sqrt3t\). For the last bound, \(|3n^2-j^2|\ge1\) since \(j\) is odd and \(\sqrt3\) irrational, and \(|\sqrt3n+j|\le2\sqrt3m+1\le4(m+1)\). Subtracting \(a_*-a\) proves (1). In particular \(R>|\cos y|\) throughout this interval. Conversely \(R<|\cos y|=1\) at infinitely many \(y=\pi n\) in both tails, since \(a-b<1\) and \(qn\bmod 1\) comes arbitrarily close to \(1/2\).

Put \(D=R^2-\cos^2y\). All its zeros are simple. In fact this holds for algebraic \(a>b>0,\ a+b>1\) and irrational algebraic \(0<q<1\). At a multiple zero the equations for value and derivative, with \(X=\cos(2y)\), \(V=\cos(2qy)\), are
\[
  4abV=1+X-2a^2-2b^2,\qquad \sin(2y)=4abq\sin(2qy).
\]
Eliminating \(V\) gives
\[
  1-X^2=16a^2b^2q^2-q^2(1+X-2a^2-2b^2)^2.
\]
The quadratic coefficient after rearrangement is \(q^2-1\ne0\), so \(X,V,e^{2iy},e^{2iqy}\) are all algebraic. If \(e^{2iy}\ne1\), then \(e^{2iqy}\) is a value of the algebraic base \(e^{2iy}\) to the irrational algebraic power \(q\), contradicting Gelfond–Schneider. If \(y=\pi l\ne0\), apply the same theorem to the value \(e^{2\pi ilq}\) of \((-1)^{2lq}\). At \(y=0\) one has \(D=(a+b)^2-1>0\). This proves simplicity. The identity \(D=R^2(1-L^2)\) gives \(L'\ne0\) at every tip. On the open branches \(\sin u\ne0\), so the whole zero set is regular. Every component of \(\{D>0\}\) is bounded by the negative values in both tails. The preceding component classification therefore describes the entire zero set, including the unbounded index-shifting curves. [Niven, Gelfond–Schneider theorem](https://www.cambridge.org/core/books/abs/irrational-numbers/gelfondschneider-theorem/BEB195D155B5E21FC90467893CFBEE6E)

## The central oval

The interval of \(\{D>0\}\) containing \(0\) is \((-Y,Y)\) for some \(Y>\pi m\), by evenness and (1). Its endpoint signs agree. Choose the oval with \(u_0=0\) for \(\sigma=1\) or \(u_0=\pi\) for \(\sigma=-1\). On the straight line \(s=u_0\),
\[
        \sigma F=\sigma\cos y+a+b\cos(2qy)>0\qquad (|y|\le\pi m).
\]
At \(y=0\) the line passes through the central fiber of this particular oval. The entire indicated segment therefore lies inside it. Its Euclidean length is \(2\pi m/p=4\pi m\), or \(2m\) wavelengths. The oval lies in
\[
  |s-u_0|<\pi+\arcsin(b/a).
\]
Its total transverse width is at most \(2\pi+2\arcsin(b/a)<1.04(2\pi)\), since \(b/a<0.12\).

In the linear coordinates \((s-u_0,y)\) the oval is centrally symmetric about the origin, since \(L\) is even and \(\psi\) odd. Its right wall is the graph
\[
      W(y)=-\psi(y)+\arccos(\sigma L(y)).
\]
At \(y=\pi(n+1/2)\), the derivative of the arccosine term is \(-\sigma\sin y/R(y)\). It alternates sign with magnitude at least \(1/(a+b)>0.8\). Also \(|\psi'|\le2qb/(a-b)<0.26\) by differentiating the argument. Thus \(W'>0.54\) and \(W'<-0.54\) alternately at the successive half-integer points in the straight segment. The wall has arbitrarily many extrema as \(m\) grows. One of \(y_0=5\pi/2,7\pi/2\) has \(W'(y_0)>0.54\). Then \(y_0W'(y_0)>\pi+\arcsin(b/a)\ge W(y_0)\). The outward normal at the graph point \(z=(W(y_0),y_0)\) is proportional to \((1,-W'(y_0))\), giving \(z\cdot\nu<0\). A star center \(h\) would need \((z-h)\cdot\nu\ge0\) there and \((-z-h)\cdot(-\nu)\ge0\) at its reflected point. Their sum contradicts the strict sign. Star-shapedness is invariant under the invertible affine change from physical coordinates.

## Sound-soft identification

Use any compact regular closed solid satisfying the regular-level hypothesis as the true solid, including any finite nonempty union of the filled ovals from a single field with arbitrary common translation. Its incident standing wave \(F\) vanishes on its wall. Its scattered field is zero. If a rival matches all six traveling-wave far fields, linearity, Rellich uniqueness and continuation in the rival's connected exterior \(E\) give \(F\) itself as its physical total for that superposition.

The variational Dirichlet condition makes \(F\mathbf1_E\) locally \(H^1\). On any ball where \(F\ne0\), division shows \(\mathbf1_E\) is \(H^1\) and hence constant almost everywhere there. Every ball about a rival wall point contains open subsets of exterior and interior material by regular closedness. Thus the wall lies pointwise in the zero set of \(F\). For either solid, each regular zero chart at a wall point has two connected sides, each wholly material or wholly exterior since it misses the wall. Both types must occur. The common sheet is consequently all wall locally. The compact wall is relatively open and closed in the zero set, so it consists of whole compact components. A finite cover by these wall charts shows there are only finitely many. The bounded Jordan side of each is material by exterior connectedness. The complement of the finitely many disjoint fills is connected, misses the wall, and reaches infinity. Hence both solids are selections of these fills. [Variational wall and component argument](fixed-waves-for-arbitrarily-long-connected-nodal-obstacles.md)

The exterior of two such selections taken together is connected. If an oval is selected by just one solid, the other solid's total field for any measured traveling wave is analytic throughout a neighborhood of that fill. Equality in the common exterior gives zero Dirichlet trace on its wall. The real and imaginary parts of the other total are independent over \(\mathbb R\) throughout the interior. A real relation would continue through its connected physical exterior and force the same quadrature of the incident plane wave to decay at infinity. Thus the interior would have two independent Dirichlet eigenfunctions at energy one. But \(\sigma F>0\) throughout that interior, making one its simple Dirichlet ground-state eigenvalue. This excludes the differing oval. Replacing \((x,y)\) by \((kx,ky)\) proves the conclusion at every positive wavenumber.

## Narrow arcs and higher dimensions

In any prescribed pair of opposite open arcs, rotate coordinates to put the vertical directions in their centers. Take \(p=1/M,\ q=\sqrt{1-M^{-2}}\) for a sufficiently large integer \(M\ge2\). Then \(q\) is algebraic irrational and all six directions are in the two arcs. On each fixed interval \(|y|\le\pi m\) the continuous function \(1-|\cos y|+b(1+\cos(2qy))\) has strictly positive minimum, since a simultaneous zero would require \(y=\pi n,\ qn\in\mathbb Z+1/2\). Choose a rational \(a\) below and sufficiently close to \(1+b\) that (1) holds there, \(a-b>0.99\), and \(a+b>1\). The same recurrence of \(D<0\), algebraic regularity proof, and even interval classification give the long oval. With \(b=1/8\) we still have \(|\psi'|\le2qb/(a-b)<0.26\), and the width and star-kernel arguments apply.

For the dimension lift, let \(Q\) be a field in dimension \(d\) from this construction with a selected long, one-sign bounded nodal domain \(C\). Translate to its symmetry center and multiply by its sign so \(Q>0\) inside. The field is even under central reflection about that center. With \(\beta=\sqrt3/2\), apply the field construction
\[
             P(t,z)=h\cos t+\cos(t/2)\,Q(\beta z),\qquad h>0 .
\]
The new directions are \(\pm(1,0)\) and \((\pm1/2,\beta e)\) for every old direction \(e\). Choose \(h\) small with \(\pm h\) regular values of \(Q\) and with \(Q<-h\) everywhere on a short outward parallel surface of \(\partial C\). Such a surface exists by compactness and regularity. In the even strip centered at \(t=0\), the component of \(\{Q>-h\}\) containing \(C\) is bounded. Over each base point of this component, after scaling by \(1/\beta\), the positive fiber is a single interval in \(t\) containing zero. Indeed in the strip \(|t-2j\pi|<\pi\), with \(H=\cos((t-2j\pi)/2)\), the field is
\[
          2hH^2+(-1)^jQ(\beta z)H-h .
\]
It has exactly one simple positive root in \(H\). That root is below one precisely on the strip's open base \(h+(-1)^jQ(\beta z)>0\). The upper and lower graphs join regularly at every base boundary point by regularity of \(\pm h\). Over a bounded connected base component the enclosed positive domain and its boundary are connected, and every compact zero component is of this form. An unbounded base component has no compact sheets, since both full interior graphs project onto it. Thus the compact fills are unnested and disjoint and the same identification argument holds, using Jordan–Brouwer separation. The chosen new domain contains the former segment, enlarged by \(1/\beta\), at \(t=0\). [Full lift and separation proof](fixed-waves-for-arbitrarily-long-connected-nodal-obstacles.md)

A strict inequality \(z\cdot\nu(z)<0\) on the original centrally symmetric boundary persists on the nearby base level \(Q=-h\) for sufficiently small \(h\), by continuity of the normal. Indeed the condition expresses the sign of the pairing of an outward conormal with the radial vector, which is preserved under the invertible linear coordinate change centered on the oval. The point continued along the local normal belongs to the boundary of the base component containing \(C\). At its lifted seam \(t=0\), the wall normal has zero \(t\) component and the same outward base direction. Central reflection preserves the new domain, so the two antipodal wall points again rule out any star center. Starting from \(N_2=6\) and using \(N_{d+1}=2+2N_d\) gives \(N_n=2^{n+1}-2\). The bank depends only on the dimension and the initial six directions.

Conversely, every nonzero complex superposition of measured waves vanishing on a compact embedded \(C^1\) wall without boundary needs at least \(2n+2\) active directions. This is sharp in the plane and gives a lower bound of eight versus the construction with fourteen in three dimensions. It applies even when the enclosed eigenvalue is multiple. [Closed hypersurface lower bound](minimum-wave-count-on-a-closed-hypersurface.md) · [Planar theorem](five-plane-waves-and-closed-planar-walls.md)
