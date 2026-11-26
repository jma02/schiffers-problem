# One prescribed wave orders every star-shaped rival of an asymmetric planar oval

Let \(F\) be univalent and holomorphic in a neighborhood of the closed unit disk, with nonzero derivative there, and suppose that its boundary image has strictly positive curvature. Fix \(A>2\) and put
\[
       f_m(t)=F(t)+m^{-A}t^m,\qquad D_m=f_m(\mathbb D).
\]
There are constants \(c>0\) and \(m_0\), depending only on \(F,A\), with the following property. At each \(m\ge m_0\), at every \(0<k\le c m/\log m\), and for every single traveling incident direction, **each star-shaped sound-soft solid with the same full complex far field contains \(\overline D_m\)**. Its star center, location and size are unrestricted. The competitor is a bounded closed solid with \(C^2\) boundary and connected exterior. In particular \(D_m\) is the unique smallest-area candidate in this class. At a strict enlargement the excess area is at least \(2\pi j_{0,1}^2/k^2\).

The bodies \(D_m\) themselves are strictly convex and real analytic. A polynomial \(F\) gives actual polynomial conformal maps. Neither reflection nor rotation invariance is needed. For each fixed integer \(s<A\) the approximation to \(F\) is in \(C^s\) on the circle. For instance \(F(t)=t+t^2/20+i t^3/50\) satisfies the hypotheses by the derivative bound on the disk and the estimate \(|tF''/F'|<1\) on the circle. The proof also gives an all-frequency geometric condition: for **any** matching star-shaped \(K\) with center \(c_0\),
\[
 \sup_{x\in\operatorname{conv}(\{c_0\}\cup\overline D_m)}
                \operatorname{dist}(x,K)\ \le C\frac{\log m}{m}.       \tag{1}
\]
An enclosing rival satisfies (1) automatically. The spectral step excludes a missing part of the true body.

## A boundary net from a single high polynomial coefficient

Write \(e=e^{i\theta}\), \(\epsilon=m^{-A}\), and
\[
     H(\tau,\theta)=\frac{F(e e^\tau)-F(e e^{-\tau})}{2\tau e}.
\]
For small real \(\tau\) this is smooth, even in \(\tau\), uniformly bounded above and away from zero, and \(H(0,\theta)=F'(e)\). Seek two distinct parameters \(t_-=e e^{-\tau},\ t_+=e e^\tau=1/\overline{t_-}\) with \(f_m(t_-)=f_m(t_+)\). The equations are
\[
     \epsilon\frac{\sinh(m\tau)}{\tau}=|H(\tau,\theta)|,
       \qquad e^{i(m-1)\theta}=-H(\tau,\theta)/|H(\tau,\theta)|.
                                                               \tag{2}
\]
For large \(m\) the first equation has a unique root in \([(A-1)\log(m)/(2m),\,2A\log(m)/m]\) at each angle. At the two endpoints its left side tends uniformly to zero and infinity, respectively. Throughout that interval its logarithmic derivative is \(m\coth(m\tau)-1/\tau\ge m/2\), while \(\partial_\tau\log |H|=O(\tau)\). Implicit differentiation gives \(\tau'(\theta)=O(1/m)\). Along this root the argument of \(H\) has bounded derivative and net winding zero, since \(H\) is uniformly close to the nonvanishing disk derivative \(F'\). Hence the angular phase in the second equation winds \(m-1\) times, with derivative \(m-1+O(1)\). Its \(m-1\) solutions have maximal consecutive spacing \(O(1/m)\).

The perturbation tends to zero in \(C^2\) on the closed disk. Univalence there follows from a positive lower bound for \(|F(v)-F(w)|/|v-w|\) and the small Lipschitz norm of the perturbation. Compactness and the nonzero derivative give univalence on a slightly larger disk for each fixed \(m\). Positive boundary curvature persists. At each solution of (2), the two physical tracks \(f_m(e e^s)\) and \(f_m(e e^{-s})\), \(0\le s\le\tau\), lie in \(B(f_m(e),C\log(m)/m)\): the \(F\) displacement is \(O(\tau)\), and \(\epsilon e^{m\tau}=2\tau |H|+\epsilon e^{-m\tau}=O(\tau)\).

At the far ends the tracks meet at a real physical point. In characteristic coordinates \(z=x+iy,w=x-iy\), the complexified wall is
\[
                \big(f_m(t), f_m^\#(1/t)\big),
             \qquad f_m^\#(v)=\overline{f_m(\bar v)} .
\]
The tangent there at \(t_-\) has unequal coordinate moduli. With \(s\) as parameter for the tracks their moduli at \(s=\tau\) are \(|t_- f_m'(t_-)|\) and \(|t_+ f_m'(t_+)|\). The former is bounded independently of \(m\), while the latter is at least \(m\epsilon e^{m\tau}-O(1)\gtrsim m\tau-O(1)\to\infty\). Thus neither parameter spacing nor the tangent calculation needs a symmetry of the reference.

## What the nodes imply at a point accessible from infinity

Write \(h=C_F\log(m)/m\), taking the constant sufficiently large enough for the fixed \(F,A\). If a wall point \(p\) outside \(K\) is adjacent to the unbounded joint exterior, then \(\operatorname{dist}(p,K)\le h\). Otherwise the disk \(B(p,h)\) is clear. The nearest angular node is within arc length \(O(1/m)\) on the true wall, and both of its entire characteristic tracks lie well inside this disk. Equality from the far field makes the rival total vanish on an accessible wall arc, or equivalently on its continuation along this local analytic wall from the accessible side. More precisely a sufficiently small ball about \(p\) misses \(K\). Its part exterior to the smooth true wall is connected and meets the unbounded joint exterior. The identity on the real wall propagates to the selected node along the short arc in \(B(p,h)\).

A nonzero real quadrature of the physical total then vanishes along the complexified wall up to the endpoint on the physical diagonal. To check the choice of analytic continuation, one can use the boundary Green representation on a concentric physical circle in \(B(p,h)\) enclosing the two tracks. In the product of the inner disk with its conjugate disk, each kernel argument \((z-y)(w-\bar y)\) is nonzero for a source \(y\) on the circle. Each has the logarithm continued from its physical determination on the diagonal. Integration of the kernel and its normal derivative gives the physical holomorphic germ throughout this product. The one-variable identity theorem now propagates along the parameter interval, with the endpoint germ belonging to the physical real quadrature.

The first nonzero homogeneous Taylor term at a zero of a real planar Helmholtz field is harmonic. In centered characteristic coordinates it has the form \(a z^b+\bar a w^b\), \(a\ne0, b\ge1\). Vanishing along the branch requires \(|z'|=|w'|\), contradicting the endpoint calculation. A nonzero quadrature exists by exterior unique continuation and the incident wave at infinity. This proves the distance assertion. It holds for arbitrary solids at accessible points, at every positive frequency. The [explicit symmetric oval](forced-radial-segments-for-polynomial-ovals.md) permits thinner, ray-shaped probes.

## Star centers outside the true body and bounded pockets

Fix any star center \(c_0\) of a matching \(K\) and put \(P=\operatorname{conv}(\{c_0\}\cup\overline D_m)\). On each ray from \(c_0\) that meets \(\overline D_m\), let \(y\) be the last point of the true body. If \(y\notin K\), the open ray beyond it misses both solids by convexity of \(D_m\) and star-shapedness of \(K\). Hence the preceding estimate applies. If \(y\in K\) its distance is zero. Every point in \(P\) is on a segment \([c_0,y]\) of this type, apart from the trivial case \(x=c_0\). For a nearest \(v_y\in K\), interpolate toward \(v_y\) with the same segment parameter. Since \([c_0,v_y]\subset K\), this proves (1) with bound \(h\).

Here is a spectral estimate that also treats bounded pockets outside **both** solids. Take a finite \(h\)-net of the last points \(y\), chosen among them, and let \(J\) be the union of the segments joining \(c_0\) to their respective \(v_y\). Then \(J\subset K\), \(J\subset P+\overline B_h\), and every point of \(P\) is within \(2h\) of \(J\), by the same interpolation. The domain
\[
              W=(P+B_{2h})\setminus J
\]
is connected and doubly connected in the sense of the number of complementary components on the sphere. Indeed \(J\) is a finite tree of straight segments with one common endpoint, allowing duplicate or collinear segments or a point. It lies strictly inside the convex outer domain. Removing such a tree leaves the domain path connected, as can also be seen by detouring around the boundary of a sufficiently small regular neighborhood of the tree. The inradius of \(W\) is at most \(4h\). Osserman's estimate with connectivity two gives \(\lambda_1(W)\ge 1/(64h^2)\). [Osserman, Theorem 8, p. 440](https://www.mathunion.org/fileadmin/ICM/Proceedings/ICM1978.1/ICM1978.1.ocr.pdf)

If \(\overline D_m\not\subset K\), a ball of true material lies outside \(K\). Let \(G\) be the unbounded joint exterior. Take the component \(L\) of \(E_K\setminus\overline G\) containing a point of that ball, where \(E_K=\mathbb R^2\setminus K\). It is bounded and contained in \(P\): from any point outside both \(K\) and \(P\) the ray away from \(c_0\) reaches infinity in the joint exterior. On the boundary of \(L\) the physical total of \(K\) vanishes. Frontier points on \(K\) use its own condition. Other frontier points approach \(G\) and are on the true wall, so equality in \(G\) gives the trace. The field is nonzero on \(L\) by continuation in \(E_K\). Restricting either real quadrature gives a Dirichlet eigenfunction when nonzero: truncate at small positive and negative levels, using continuity, the zero boundary values and local \(H^1\), to obtain membership in \(H^1_0(L)\). Thus \(k^2\ge\lambda_1(L)\ge\lambda_1(W)\). For a traveling plane wave the real and imaginary quadratures on \(L\) are independent by continuation to infinity, so simplicity of the lowest eigenvalue on this connected open set gives strict inequality at the first step. This proves the stated frequency interval.

Finally, a strictly larger matching solid contains a nonempty open discrepancy with two independent Dirichlet eigenfunctions at \(k^2\), by the same argument with the true field on the inside and the enclosing wall on the outside. On a connected component a real eigenfunction at this level changes sign by first-eigenvalue simplicity and orthogonality. Each sign occupies at least \(\pi j_{0,1}^2/k^2\) in area by Faber–Krahn applied to the two nonzero truncations. The discrepancy lies in \(K\setminus\overline D_m\). This gives the area gap, including for enlargements with contacts. The proof leaves strict enclosures of sufficient excess area as possible matches, and general non-star-shaped rivals may evade the interpolation.
