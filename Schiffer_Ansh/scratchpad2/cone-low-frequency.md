# At small frequency the continued field has only transverse zeros inside the Laurent circle

Let
\[
 f(t)=a t+\sum_{j=1}^m b_j t^{-j},\qquad a>0,\quad b_m\ne0,\quad m\ge2
\]
be a regular univalent exterior map on \(|t|\ge1\) for a planar sound-soft obstacle. A translation and a change of parameter angle arrange this normalization, with an immaterial constant phase change of the total field \(U\). Fix a unit incidence direction \(\delta=d_1+i d_2\). Use the [entire continuation in the logarithms](../scratchpad/annular-double.md) of the total field. Its real parameter surface is \(t\ne0\), including points where \(f'=0\).

**Result.** For all sufficiently small \(k>0\), every common zero of the two real phases in \(0<|t|<1\) is transverse. In particular no extra zero arc can survive anywhere on this side of the true circle, even if its projection would fail to be an embedded wall. The conic incoming and outgoing amplitudes have no simultaneous zero of all phases at these frequencies. Their two-by-two determinant is nonzero on an open angular interval.

Near \(t=0\) take the physical coordinate \(z=f(t)=r e^{i\theta}\) on its \(m\)-fold cover, so \(\theta\) has period \(2\pi m\). Write
\[
 \nu=1/m,\qquad \lambda^m=b_m,\qquad
 t(z)=\lambda z^{-\nu}(1+O(|z|^{-\nu})),\qquad R=kr.
\]
The inverse is regular for \(r\ge r_0\) sufficiently large. Choose the determination of \(\theta\) consistent with \(\lambda\). Put
\[
 L=\log(1/k),\quad
 h_k=(L+\log 2-\gamma-\log a)/(2\pi)+i/4,\qquad
 C_k+i S_k=e^{i\arg h_k}U,\qquad D_k=k^{\nu-1}S_k ,
\]
with \(\gamma\) Euler's constant and \(C_k,S_k\) real on the real surface. For every \(c>0\),
\[
 \begin{aligned}
 C_k(R,\theta)&=-\nu J_0(R)+o(R^{-1/2}),\\
 D_k(R,\theta)&=-\frac{a\,2^\nu\Gamma(1+\nu)}{|\lambda|}
       J_\nu(R)\cos(\nu\theta+\arg\delta-\arg\lambda)+o(R^{-1/2}).
 \end{aligned} \tag{1}
\]
The errors times \(\sqrt R\) tend uniformly to zero as \(k\downarrow0\) for **all** \(R\ge c\), also after one radial or angular derivative. We prove the same convergence of the incoming and outgoing coefficients at infinity. The unscaled radial interval \(r_0\le r\le c/k\) for small \(c\) requires a separate logarithmic estimate.

## 1. A characteristic on the exterior sheet

Use \(A=\log t,\ B=\log v,\ X(A)=f(e^A),\ Y(B)=f^\#(e^B)\), where the sharp conjugates coefficients. On the real slice \(B=\bar A\). For each of the phases \(u\), continued by polarization,
\[
 u_{AB}=-\tfrac{k^2}4 X'(A)Y'(B)u,\qquad u(A,-A)=0.
 \tag{2}
\]
All logarithm paths below have bounded imaginary parts, with any prescribed fixed bound. Constants may depend on this bound.

Let \(\mu\) be the unit equilibrium charge on the wall and \(G_k=i H_0^{(1)}/4\) the outgoing kernel with argument \(k\) times distance. On the true exterior
\[
 U=e^{ik(\bar\delta X+\delta Y)/2}-\int G_k\,q_k\,ds,\qquad
 q_k\,ds=h_k^{-1}\mu+O_{L^2(ds)}(k)\,ds .
 \tag{3}
\]
This is the [augmented logarithmic layer estimate, experiment 1](../scratchpad/soft-exterior-pointwise-low-frequency.md), using capacity \(a\). For a source \(p\) on the wall set
\[
 H=(X-p)(Y-\bar p),\qquad \ell=\log H.
\]
On the product of exterior log half-planes choose the branch real on the physical slice. The two factors are nonzero in the open half-planes and boundary limits suffice in the integrals. The equilibrium identity is
\[
 \int\ell\,d\mu=2\log a+A+B .
\]
Indeed on the physical slice the equilibrium potential has the exterior Green function \(\log |t|\) in the normalization with unit logarithmic growth. Polarization gives the identity on the product. The kernel on the product has expansion
\[
 G_k=\big(h_k+\tfrac{\log a}{2\pi}-\ell/(4\pi)\big)J_0(k\sqrt H)
             +O(k^2|H| e^{C k\sqrt{|H|}}).
 \tag{4}
\]
The last term is an entire series in \(k^2 H\) with real coefficients, from the logarithmic series for \(Y_0\). The same bound holds for \(J_0(k\sqrt H)-1\). In taking real phases at independent \(A,B\), the operation is \(g^\dagger(A,B)=\overline{g(\bar B,\bar A)}\). In particular \(\ell,H\) are fixed for each \(p\).

On \(A=0,\ \Re B\ge0,\ T=e^{\Re B}\), we have \(|H|\le C T\) and \(\|\ell\|_{L^2(ds)}\le C(1+\log T)\). For the latter bound each wall approach gives at most an integrable squared logarithm in arclength, by regular univalence near the wall. The imaginary parts of the logs remain bounded on these paths. For instance \((f(t)-f(\tau))/(t-\tau)\) for \(|\tau|=1\) has a bounded continuous logarithm in \(t\) on the closed exterior including infinity, normalized there by \(\log a\), uniformly in \(\tau\). The remaining factor \(t-\tau\) uses \(\log t+\log(1-\tau/t)\).

Write \(P=(\bar\delta X(0)+\delta Y(B))/2\), \(\eta=\arg h_k\) and \(\rho=|h_k|^{-1}\). Substituting (3) into (4), including its conjugate polarization, gives
\[
 \begin{aligned}
 C_k(0,B)&=\rho B/(4\pi)+\cos(kP+\eta)-\cos\eta+O(E_k(T)),\\
 S_k(0,B)&=\sin(kP+\eta)-\sin\eta+O(E_k(T)),\\
 E_k(T)&= C\big[k(L+1+\log T)+k^2 T(1+L^{-1}\log T)\big]
                   e^{C k\sqrt T}.
 \end{aligned} \tag{5}
\]
The constant and logarithmic terms here use \(\rho h_k=e^{i\eta}\). Equations for \(u(A,0)\) on the exterior follow by the dagger symmetry. Crude bounds on either exterior characteristic, including the entire initial path of radial size at most \(T\), are
\[
 |C_k|\le C(1+L^{-1}\log T)e^{C kT},\qquad
 |S_k|\le C k(L+T)e^{C kT}.
 \tag{6}
\]
To see the second estimate absorb \(\log T\le L+kT\) in the error and bound the sine difference by \(C kT e^{C kT}\).

## 2. Passing to the sheet of the pole

For \(\Re A\le0\) put \(T=e^{-\Re A}\). Integrate (2) on the rectangle with corners \((0,-A),(A,B)\) to obtain
\[
 u(A,B)=u(0,B)-u(0,-A)
 -\tfrac{k^2}4\int_0^A X'(\alpha)
           \int_{-A}^B Y'(\beta)u(\alpha,\beta)\,d\beta\,d\alpha .
 \tag{7}
\]
Use a path from \(0\) to \(-A\) consisting of an initial imaginary turn followed by a real segment. Parameterize \(-\alpha,\beta\) on this path. The total variations of \(X(\alpha),Y(\beta)\) are \(O(T^m),O(T)\), respectively. If \(M(T)\) bounds \(|u(0,\cdot)|\) along the path and \(p=k^2 T^{m+1}\), then
\[
 \begin{aligned}
 |u(A,0)+u(0,-A)|&\le C M(T)\,p\,e^{C\sqrt p},\\
 |u(A,0)|&\le C M(T)e^{C\sqrt p}.
 \end{aligned} \tag{8}
\]
Here is the ordering justification for (8). Denote the path parameters of \(-A,B\) by \(s,t\) at any intermediate endpoint. When \(s\le t\), the integrated parameters satisfy \(s'\le s\le t'\le t\), and both decrease on iteration. The iterates cost at most \((C p)^j/(j!)^2\) since each ordered path variation supplies its own factorial. When \(t<s\), split the integral into \(s'\le t'\), already controlled by the preceding bound, and \(t'<s'\). In the latter region \(s'\le s,\ t'\ge t\), again giving two factorials. The already controlled part costs at most \(C p M(T)e^{C\sqrt p}\). Summing the second series and absorbing polynomial factors into the exponential proves both estimates, retaining the initial \(p\) for the difference. The same argument interchanges \(A,B\).

In particular put \(\sigma=(1+\nu)/2<1\). On either inner characteristic with physical modulus \(r\ge r_0\), one has \(T\asymp r^\nu\). Equations (6) and (8) give
\[
 \begin{aligned}
 |C_k|&\le C(1+L^{-1}\log r)e^{C k r^\sigma},\\
 |D_k|&\le C k^\nu(L+r^\nu)e^{C k r^\sigma}.
 \end{aligned} \tag{9}
\]
For \(r\le M/k\) with \(M\) fixed, \(p=O_M(k^{1-\nu})\). Equations (5) and (8) then give on the \(A\)-axis
\[
 C_k(A,0)=\rho A/(4\pi)+o_M(L^{-1}),\qquad
 D_k(A,0)=-\tfrac a2 k^\nu\delta e^{-A}+o_M(1).
 \tag{10}
\]
The error estimates are uniform for \(1\le T\le C_M k^{-\nu}\). In the second formula \(Y(-A)=a e^{-A}+O(1)\), \(\cos\eta\to1\), and the errors from the sine expansion and (5) after scaling are \(O_M(k^{1-\nu}+k^\nu L+k)\). Likewise on the \(B\)-axis conjugate the coefficients. On fixed compact inner axis sets one has the more precise \(L C_k(A,0)\to A/2\) and \(L C_k(0,B)\to B/2\).

For clarity, reconstruct from the two inner axes by the other rectangle identity
\[
 u(A,B)=u(A,0)+u(0,B)
 -\tfrac{k^2}4\int_0^A X'(\alpha)
        \int_0^B Y'(\beta)u(\alpha,\beta)\,d\beta\,d\alpha .
 \tag{11}
\]
The corner term is zero. For lengths \(V_X,V_Y\) in the physical variables and sum of side suprema \(N\), the total is bounded by \(C N e^{C k\sqrt{V_XV_Y}}\), and its difference from the two side values by \(C N k^2 V_XV_Y e^{C k\sqrt{V_XV_Y}}\), again by the two factorials. On compact log sets the estimates give \(L C_k(A,B)\to (A+B)/2\) locally uniformly, also in first derivatives by holomorphy. To include neighborhoods crossing \(\Re A=0\) or \(\Re B=0\), use (5) for the exterior axis portions.

On the real slice \(r_0\le r\le c/k\), \(0<c\le1\), take paths of variations \(O(r)\) with maximal inverse parameter modulus \(O(r^\nu)\). For example take bounded imaginary turns and then radial log segments. On the axes (10) gives \(N\le C(1+\log r)/L\) for \(C_k\). Hence
\[
 C_k(R,\theta)= -\frac{\rho \nu}{2\pi}\log r
             +O(1/L)+O\big(R^2(1+\log r)/L\big).
 \tag{12}
\]
Choose \(c\) small and \(r_0\) large. Since \(L\rho\to 2\pi\), this is strictly negative for all small \(k\). The remaining compact part of the inner real surface up to the true circle has \(L C_k\to\log|t|\) in \(C^1\). Thus \(C_k<0\) there except on the true rim itself, by its exact zero trace and the derivative margin at the rim.

## 3. The scale \(R\asymp1\)

Put \(x=kX,\ y=kY\) on the two inner inverses. On compact sets of the nonzero \(x,y\) log covers, (10) gives the limits on the first characteristic
\[
 C_k(A,0)\longrightarrow-\nu/2,\qquad
 D_k(A,0)\longrightarrow-\tfrac a2(\delta/\lambda)x^\nu .
\]
On the second characteristic replace \(x\) by \(y\) and conjugate the coefficients. The basepoint \((A,B)=(0,0)\) has value zero for all \(k\). The two limiting constants must **add** in (11), even though the individual side limits do not extend continuously to the original basepoint at this scale.

For each endpoint take a compact path to the inverse at modulus \(r_0\) on the desired ray, followed by the radial physical segment out to the endpoint. After multiplication by \(k\) the initial path has length \(O(k)\). All side data along the paths are bounded by (9) and the compact-axis estimates. In every fixed iterate of (11), contributions using the initial path in any integration vanish by its length. On the remaining radial segments the side limits hold away from the initial endpoint, so bounded convergence applies, with the entire series dominated by \(C^{j+1}/(j!)^2\) on compact sets. Thus the limiting solutions are obtained by iterating
\[
 u=g(x)+\tilde g(y)-\tfrac14\int_0^x\int_0^y u(\xi,\zeta)\,d\zeta\,d\xi
\]
with the displayed limiting sides. The same path bounds give local boundedness on compact complex log sets, so the convergence is locally uniform with derivatives by normal families. For constant data of sum one the series is \(J_0(\sqrt{xy})\). For data \(x^\nu\) it is
\[
 x^\nu\sum_{j\ge0}\frac{\Gamma(1+\nu)(-xy/4)^j}{j!\,\Gamma(1+\nu+j)}.
\]
Taking \(x=R e^{i\theta},\ y=R e^{-i\theta}\) proves (1) on compact positive intervals with derivatives.

## 4. Uniformity through arbitrarily large \(R\)

Here one must control large angular orders as \(k\) varies. Local convergence of Cauchy data on one circle alone would be insufficient for a growing radial interval. We use two independent complex characteristic endpoints to bound the regular Bessel coefficients. For fixed positive \(k\) a different coefficient argument using monodromy also gives the [full analytic asymptotic expansion on compact positive frequency bands](cone-divisor-compactness.md).

For \(u=C_k,D_k\) and integer Fourier index \(n\), put \(q=|n|/m\). The coefficient of \(e^{in\theta/m}\) has the form
\[
 u_n(R)=\alpha_n J_q(R)+\beta_n Y_q(R),\qquad R\ge k r_0,
\]
by separation of the polar equation on the cone. Fix a small \(s>0\), independent of \(k\). The data and first derivatives at \(R=s\) are bounded by §3. The Wronskian \(2/(\pi s)\) and the power series of \(J_q\) give
\[
 |\beta_n|\le C_s(1+q)(s/2)^q/\Gamma(1+q).
 \tag{13}
\]
All estimates below hold uniformly for small \(k\) depending on this fixed \(s\).

Take \(1/2<\tau<1\) and \(0<d<\min(2\tau-1,1/\sigma-1)\). For large \(q\) continue to \(R=i q^\tau\) in the first quadrant and shift the angular contour by
\[
 \theta\longmapsto\theta-i\,\operatorname{sgn}(n)(1+d-\tau)\log q .
\]
The two scaled coordinate moduli at the shifted contour, in one order, are
\[
 |x|=q^{1+d},\qquad |y|=q^{2\tau-1-d}.
\]
Both remain on the large inner inverses during the shift. The angular period persists by paired log periodicity, and all physical arguments on these paths stay in bounded lifted ranges. The radial Bessel representation extends to the rotated radius by holomorphic continuation of each Fourier integral.

Using the paths of §3, (9) bounds each side by a polynomial in \(q\) times
\(\exp(C k^{1-\sigma}q^{(1+d)\sigma})\). Indeed \(k^\nu L\) is bounded and \(\log r/L\le C(1+\log q)\). The further rectangle bound (11) costs at most \(C\exp(C q^\tau)\), since \(k\sqrt{V_XV_Y}\le C\sqrt{|xy|}\). Thus the shifted supremum is at most \(\exp(o(q))\), uniformly in small \(k\). The Fourier integral gives
\[
 |u_n(iq^\tau)|\le \exp(o(q))\,q^{-(1+d-\tau)q}.
 \tag{14}
\]

At \(R=i q^\tau\), the terms of the regular series have one phase, so
\[
 |J_q(i q^\tau)|\ge (q^\tau/2)^q/\Gamma(1+q).
\]
The singular solution satisfies
\[
 |Y_q(i q^\tau)|\le C e^{C q^\tau}(1+2q^{1-\tau})^{q+1}.
\]
Indeed the orders in \([0,2]\cap m^{-1}\mathbb Z\) obey the initial exponential bound by the fixed-order Hankel formula. Apply the three-term order recurrence, increasing order by one each time, controlling the maximum of two consecutive terms. Equations (13), (14) and Stirling now give for some constants \(B,\epsilon>0\)
\[
 |\alpha_n|\le \exp(o(q))(B q^{-d})^q+(B q^{1-2\tau})^q
             \le (B' q^{-\epsilon})^q\qquad(q\ \text{large}).
 \tag{15}
\]
The second term is the cost of \(\beta_n Y_q/J_q\). This step is why \(\tau>1/2\) is useful.

For real \(R\ge c>0\), the same order recurrence, starting with the finite set of bounded \(\sqrt R\,Y_j(R)\) at small lattice orders, yields
\[
 \sqrt R\big(|Y_q(R)|+|Y'_q(R)|\big)
      \le C_c(1+2(q+2)/c)^{q+3}.
 \tag{16}
\]
The derivative follows from the neighboring-order identity. For \(J_q\) and \(J_q'\) one can replace the right side by \(C_c B^q\) for fixed \(B\). For \(R\ge q\) this follows by using \(R\) in place of \(c\) in the recurrence factors. For \(c\le R<q\) bound the absolute power series by \((R/2)^q\exp(R^2/(4(q+1)))/\Gamma(1+q)\), and use the derivative identity with \(J_{q+1}\). These elementary estimates use the [Bessel series](https://dlmf.nist.gov/10.2.E2), [recurrences](https://dlmf.nist.gov/10.6), and [fixed-order Hankel expansion](https://dlmf.nist.gov/10.17).

Choose \(s\) in (13) sufficiently small relative to \(c\). Then (13) times (16) is summable over \(n\) even after multiplication by any fixed power of \(q\). The same follows from (15) for the regular terms. For every fixed \(n\) the coefficients tend to those of (1) by the data and derivatives at \(R=s\) and the Wronskian. Dominated convergence proves the claimed uniform estimates in (1) and for the first derivatives. It also passes the fixed-order large-\(R\) amplitudes through the sum, first at each small \(k\), then as \(k\) decreases to zero.

## 5. Nonzero determinant and transversality

Normalize the leading expansion of each real phase by
\[
 \sqrt R\,u=A_u(k,\theta)e^{iR}+
               \overline{A_u(k,\theta)}e^{-iR}+o(1),\qquad R\to+\infty.
\]
Let \(K=a\,2^\nu\Gamma(1+\nu)/|\lambda|\) and \(\Phi=\nu\theta+\arg\delta-\arg\lambda\). Uniformly in angle,
\[
 A_{C_k}\longrightarrow-\nu e^{-i\pi/4}/\sqrt{2\pi},\qquad
 A_{D_k}\longrightarrow-K\cos\Phi\,e^{-i(\pi/4+\pi\nu/2)}/\sqrt{2\pi}.
\]
Consequently \(A_{C_k}\) is nowhere zero and
\[
 \Im(A_{C_k}\overline{A_{D_k}})
       \longrightarrow \frac{\nu K}{2\pi}\sin(\pi\nu/2)\cos\Phi .
\]
Both the absence of simultaneous angular zeros and nonvanishing of the determinant on some interval are invariant under the real invertible change of phases used here. This supplies the low-frequency input for the [joint divisor compactness argument](cone-divisor-compactness.md).

To prove the stronger pointwise conclusion, \(J_0\) has simple positive zeros and shares none with \(J_\nu\), \(0<\nu<1\). Indeed the positive zeros increase strictly with order and \(J_1=-J_0'\) has interlacing zeros with \(J_0\), so \(j_{0,n}<j_{\nu,n}<j_{1,n}<j_{0,n+1}\). See [Bessel zeros and monotonicity](https://dlmf.nist.gov/10.21). On \(R\ge c\), whenever \(|\sqrt R J_0(R)|\) is sufficiently small, both \(|\sqrt R J'_0(R)|\) and \(|\sqrt R J_\nu(R)|\) are bounded below by a fixed positive constant. This follows on compact intervals from the zero properties and near infinity from the cosine asymptotics with phase gap \(\pi\nu/2\).

At any simultaneous zero of \(C_k,D_k\) with \(R\ge c\), (1) now forces \(\cos\Phi=o(1)\). In the Jacobian of \((\sqrt R C_k,\sqrt R D_k)\) with respect to \((R,\theta)\), both diagonal entries have magnitude bounded below, the upper right tends uniformly to zero, and the lower left stays bounded. Thus all such zeros are transverse for sufficiently small \(k\). Equation (12) and the compact estimate already excluded zeros in the remaining punctured disk. The cone coordinate is regular wherever this Jacobian argument is used.

**Scope.** This conclusion concerns the continued native surface for \(m\ge2\). The gain \(\sigma<1\) in the two-characteristic estimate fails when \(m=1\). The argument does not by itself exclude a zero arc at an isolated larger frequency.
