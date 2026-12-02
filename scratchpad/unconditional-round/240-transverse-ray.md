# Counting possible surrounding walls on a transverse ray

Use planar coordinates with wavenumber one, and let the incident wave be \(e^{ix_1}\). On the ray \(x=(0,r)\) it has the constant value one. If the outgoing field has angular orders at most \(n\), the real part of the total field has at most
\[
                         C(1+n+T-b)
\]
zeros on \(1\le b\le r\le T\), counted with multiplicity. The constant is independent of the amplitudes. In particular, a very large coefficient at one low order does not by itself cost a logarithm in counting surrounding walls. For a general physical field the proof below gives a measured bound in terms of zeros of a few explicitly specified real analytic coefficient functions in the inverse radius. A uniform bound for those zeros is open.

## One real Bessel solution

Write \(Y=(y,y')^t\) for a nonzero real solution of \(y''+r^{-1}y'+y=0\). For a real row \(c=(p,q)\), put
\[
 c^{[1]}=(p'-q,\ p+q'-q/r),\quad
 c^{[2]}=(c^{[1]})^{[1]},\qquad D_c=\det(c,c^{[1]}).
\]
Thus \((cY)'=c^{[1]}Y\). All coefficient functions below are real analytic on the interval and meromorphic in \(1/r\) at zero, with analytic continuation along the positive ray to infinity. For a nonzero row \(D_c\) is not identically zero. Indeed
\[
                D_c=p^2+q^2+pq'-qp'-pq/r.
\]
The leading Laurent coefficient of \(p^2+q^2\) at infinity is strictly positive, and the other terms have lower order there.

Let \(Z\) count zeros with multiplicity on \([b,T]\), and define \(K(c)=1+Z(D_c)+Z(q_*)\), with \(q_*=q\) if \(q\) is not identically zero and \(q_*=p\) otherwise. Then
\[
                     Z(cY)\le C\{1+T-b+K(c)\}.                   \tag{1}
\]
To prove this bound, first divide out common real zeros of \(p,q\), taking the smaller order at each zero. Their total order is at most \(Z(q_*)\). A common factor \(h\) contributes \(h^2\) to \(D_c\), so its removal only lowers the remaining count. If \(q\equiv0\), it suffices to count zeros of \(y\). In general the angle of the nonzero vector \((y,y')\) has absolute derivative at most \(1+1/(2r)\), directly from the differential equation. It decreases strictly for \(r\ge1\).

After removing the zeros of \(q,D_c\), the angle of the row \((p,q)\) stays in an interval of length \(\pi\) on each remaining interval. At a zero of \(cY\) the two angles differ by \(\pi/2\) modulo \(\pi\). The derivative of their difference there is \(-D_c/(p^2+q^2)\). Hence each such level can only be crossed once on this interval, since every crossing has the same nonzero orientation. The number of levels reached is at most a constant plus \(3/(2\pi)\) times the interval length. At an excluded point where \(cY=0\), its order is \(1+\operatorname{ord}D_c\). To see this, resolve the row \(c^{[1]}\) along \(c\) and its perpendicular. The equation for \((cY)'\) has the form \(a(cY)+D_c e\), where \(e\) is analytic and nonzero at the point. An integrating factor gives the stated order. Summing proves (1), including endpoints. In particular, for polynomial coefficients of degree at most \(d\), or such coefficients divided by a power of \(r\) of order \(O(d+1)\), the cost is \(O(1+T-b+d)\).

## Eliminating the second independent solution

Put \(J=(J_0,J_0')^t\), \(Y=(Y_0,Y_0')^t\). A finite outgoing expansion on the transverse ray has real total pressure
\[
                     F(r)=1+u(r)J(r)+v(r)Y(r).
\]
The rows \(u,v\) consist of real polynomials in \(1/r\) of degree at most \(n\). This is the ordinary adjacent-order recurrence for \(H^{(1)}_j\), starting with \(H^{(1)}_0\) and \(-{H^{(1)}_0}'\). Write \(f=F'=aJ+cY\), where \(a=u^{[1]},c=v^{[1]}\). If \(c=0\), (1) applies directly to \(aJ\). If \(a=c=0\), then \(F\equiv1\) by the outgoing decay. [NIST recurrence and derivatives](https://dlmf.nist.gov/10.6)

For \(c\ne0\) define the scalar operator and the resulting coefficient row
\[
\begin{aligned}
 Lg &=D_c g''-\det(c,c^{[2]})g'+\det(c^{[1]},c^{[2]})g,\\
 d &=D_c a^{[2]}-\det(c,c^{[2]})a^{[1]}+\det(c^{[1]},c^{[2]})a .
\end{aligned}
\]
The two solutions \(G=cJ,\ H=cY\) satisfy \(LG=LH=0\) by the determinant identity for three rows in two dimensions. Their Wronskian is \(W_0=2D_c/(\pi r)\), so they are independent. In particular \(Lf=dJ\). If \(Lf\equiv0\), analytic continuation from any interval where \(D_c\ne0\) gives \(f=\alpha G+\beta H\) with real constants. Bound its zeros by (1) using \(y=\alpha J_0+\beta Y_0\), unless \(f\equiv0\). [NIST Wronskian](https://dlmf.nist.gov/10.5.E2)

Otherwise the identities
\[
      (f/G)'=W(G,f)/G^2,\qquad
      \big(W(G,f)/W_0\big)'=G\,Lf/(D_cW_0)
\]
give \(Z(f)\le Z(Lf)+3Z(G)+2Z(D_c)+2\). Indeed a nonconstant real meromorphic function has at most \(Z(g')+1+\#\{\text{distinct poles of }g\}\) zeros, with multiplicity, by Rolle's theorem between consecutive zeros and at multiple zeros. Apply this first to \(f/G\), then to \(W(G,f)/W_0\). The poles of the first quotient are among the zeros of \(G\), and those of the second are among the zeros of \(D_c\). The displayed identities also account for any common zeros of their numerators and denominators. One more application of Rolle to \(F\) and (1) bound \(Z(F)\) by
\[
                    C\{1+T-b+K(c)+K(d)\},                       \tag{2}
\]
omitting \(K(d)\) if \(Lf\equiv0\), and using \(K(a)\) alone when \(c=0\). All row operations involve a fixed number of products and derivatives. For the finite expansion the denominators are powers of \(r\) and the numerator degrees are \(O(1+n)\). This proves the amplitude-independent claim.

## The measured version for a physical field

Set \(A=\max(1,kR)\) for a native disk of radius \(R\) before scaling. In the general expansion the rows \(u,v\) are real analytic in \(t=1/r\) all the way to \(t=0\) for \(r>512A\). Here is the convergence argument. With \(c_0=64A\) the angular coefficients have a tail bounded by a finite data-dependent multiple of \(c_0^j/j!\). The polynomials \(P_j,Q_j\) expressing \(H_j^{(1)}=P_jH^{(1)}_0+Q_j{H^{(1)}_0}'\) obey \(X_{j+1}=2jtX_j-X_{j-1}\). On \(|t|\le1/(8c_0)\) their norms \(M_j=c_0^j\|X_j\|_\infty/j!\) satisfy
\[
        M_{j+1}\le\tfrac14 M_j+\frac{c_0^2}{j(j+1)}M_{j-1}.
\]
For \(j\ge4c_0\) this bounds both subsequences geometrically. Summing the coefficients at the transverse angle thus produces two holomorphic coefficients; taking real and imaginary Taylor coefficients gives the stated real rows. The measured angular coefficients specify all of them. [Native tail bound](191-all-size-planar-list.md)

In the connected-candidate count choose the first reporting circle at \(b\in[2048A,2048A+2\pi]\) and a joining circle at \(T\) comparable to the large fixed multiple of \(m=64\lceil(64A)^2\rceil\) used for the far ray. The first circle, the joining circle and the entire far ray together cost \(O(A^2)\) zeros: the first uses the relative angular estimate on that circle, and at the joining circle the mean square outgoing amplitude is \(O(m/T)\). The bound on the far ray allows its direction to depend on the data. Connect the two circles along the fixed transverse ray. Every surrounding wall meets the resulting path. Any native wall zero of order \(s\) contributes at least \(s\) to the real pressure trace there, which tends to one at infinity and hence cannot vanish identically. Formula (2) proves
\[
       \#\{\text{connected candidates}\}
          \le C\{A^2+K(c)+K(d)\}
\]
with the same conventions in the exceptional cases. The true obstacle may be disconnected. For measured fields with \(K(c)+K(d)=O(A^2)\) this saves the logarithm even if the pressure on the reporting circle is large. [Circle and far-ray counts, and the wall-to-zero argument](236-connected-wall-count.md)

The proof gives a quadratic count for data of finite angular order \(O(A^2)\). A general sound-soft obstacle gives an infinite series. An arbitrarily small analytic perturbation near a multiple zero can change the real zero count, and the coefficient convergence above supplies no uniform bound on the zero counts of the rows in (2). On a prescribed ray the scalar counts can reach \(A^2\log A\) for formal outgoing waves satisfying the optical and measured coefficient bounds. Averaging the complex pressure over directions instead yields a quadratic bound for all physical connected candidates. This still allows a second candidate. [Fixed-ray example](239-fixed-ray-modulus.md) · [All connected candidates](239-quadratic-connected.md)
