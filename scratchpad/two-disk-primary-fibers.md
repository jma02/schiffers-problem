# A reached primary center identifies a wall for two disks

Let two disjoint closed planar sound-soft disks scatter a prescribed traveling plane wave. Suppose its direction is nonparallel to the line of centers. On the complexification of any matching real wall arc, **attaining either physical disk center in either characteristic coordinate forces that arc to lie on a true circle**. Attainment is on any connected meromorphic continuation of the germ, allowing finite ramification in either projection. For axial incidence and unequal radii the proof gives the same result off an explicit countable set of frequencies depending only on the disks. Outside a countable union of proper real algebraic exceptions in the geometry it holds axially at every frequency, too. The proof uses both the total and its physical conjugate, obtainable from the same experiment.

Translate and rotate so the tested center is zero, the other is \(L>0\). Write their radii \(r,R\), so \(L>r+R\). With \(a=ik\bar d/2, b=ikd/2, P=ab=-k^2/4\), use optical coordinates \(X=az, W=bw\). The two signed incidents, after dividing by a common translation amplitude for each sign, are \(e^{\sigma(X+W)}\), \(\sigma=\pm1\), and the equation is \(U_{XW}=U\). Use a common ordinary anchor \(L_0\) in both optical coordinates; the two physical anchors need not coincide. Take either local determination from a fixed root access. The finite-word trace asymptotics on narrower growing sectors are independent of subsequent fixed-turn choices: a change of determination and its finite history contribute exponentially small relative errors there. [All-sheet estimates and fixed histories](../Schiffer_Ansh/scratchpad/disk-array-schottky.md) · [Signed logarithmic coefficients for disks](two-disk-exterior-map-omits-three.md)

## Comparing two finite words

An ordinary finite opposite value cannot accompany a finite word mark. A limiting point in either coordinate already identifies a true circle, and so does a finite-to-infinite pole. It remains to consider two finite word marks. For a word \(g\) of length \(l\) and remote optical coefficient \(B\in\{a,b\}\), use the chart
\[
 X_g(t)=A_l g(1/(Bt)),\qquad
 A_l=\begin{cases}P/B&l\text{ odd},\\ B&l\text{ even}.\end{cases}
\]
Here \(X_g\) can denote either physical characteristic scaled by its own optical coefficient. Its signed primary incident has remote exponent \(\sigma/t\). Its depth-\(l\) scattered trace has leading sign \((-1)^l\), times the primary incident with its full bounded-coordinate exponential, times \(1+O(t)\).

If the two charts on a reached zero germ are evaluated at \(t,h(t)\), choose a convergent Puiseux determination for \(h\). The finite-terminal transfer equation and its reverse give equality of the two directional positive-order indicators. Indeed both coordinates stay bounded, the scatter integrals have bounded kernels and their lengths on the Puiseux radial paths stay bounded. Applying the scalar Volterra inequality first with either trace as the forcing bounds the other by its directional exponential rate, with an arbitrary positive slack. On growing sectors the normalized terminal integrals are \(1+O(t^2)\) on the first side and \(1+O(h^2)\) on the second. These comparisons give the same pole order for \(1/t,1/h\) and the same complex leading coefficient: for the positive sign their positive directional real parts agree on a full turn of the local normalization. Thus \(h/t\to1\).

The coefficient at degree two in the **sign-even part** of the logarithmic trace expansion, ignoring its constant sign, is \(2P r_i^2\), where \(i\) is the last disk of the word. This follows from the primary pole formula: in optical coordinates the primary derivative at zero in the \(t\)-chart is \(P r_i^2\), and its opposite pole is exactly \(1/t\). All further bounded pair transfers have sign-odd degree-two coefficient. When composing with \(h(t)\), all terms in the signed phase remain sign-odd, even for fractional Puiseux powers. Equality on the candidate finite pair therefore requires equal last-disk radii. Since the tested first coordinate is the primary zero mark, unequal radii imply that both words end in reflection in the disk centered at zero. [Finite-word pole and jet calculation, equations (1)–(3)](two-disk-exterior-map-omits-three.md)

Put \(J_0(x)=r^2/x\), \(J_1(x)=L+R^2/(x-L)\). There is exactly one reduced word \(g_l\) of each length \(l\ge1\) ending in \(J_0\): its successive outer letters alternate. Write
\[
 x_l=g_l(\infty),\qquad \rho_l=\left.\frac{d}{ds}g_l(1/s)\right|_{s=0}.
\]
Take the tested coordinate first; interchanging the coordinates exchanges \(a,b\) and preserves all conclusions. Its depth is one, its coefficient is \(a\), and its remote coefficient is \(b\). The opposite coordinate has some depth \(m\), physical coefficient \(b\), and remote coefficient \(B=b\) for even \(m\), \(B=a\) for odd \(m\).

The primary in either chirality has the same dimensionless pair \((Pt r^2,1/t)\) and incident phase. With the equal anchors its trace has the same asymptotic series in both chiralities after division by \(-e^{\sigma(Pr^2t+1/t)}\). Indeed the zero equation at this circle is unchanged by swapping its two optical coordinates, and the primary finite-side Volterra kernel is the same. Remote zero-type terms and fixed histories are exponentially small relative to the phase, and each iteration of the weighted primary kernel gains one power of \(t\). This determines every finite asymptotic coefficient identically. In particular the common sign-even quadratic coefficient is \(K_2=2Pr^2\), and the primary cubic coefficients agree. The normalized logarithm has no sign-even linear term by the same primary formula.

The leading exponential comparison now gives
\[
 h(t)=t+c t^2+O(t^3),\qquad e^{-c}=(-1)^m .
 \tag{1}
\]
A negative Puiseux power of \(1/h-1/t\) would give unbounded growth or decay on a subray where both traces grow and their leading quotient must tend to a fixed nonzero constant. After its constant is identified, the relative \(1+O(t)\) estimates give \(1/h-1/t=-c+O(t)\). In particular \(\Re c=0\).

For a true step from a chart \(i\) to chart \(j\), write \(X_i=X_i(0)\), \(v_i=X_i'(0)\), with the same notation for \(j\). The additional cubic sign-even term of the logarithm of the trace at \(j\) divided by minus the trace at \(i\) is
\[
 2\Delta_{ij},\qquad \Delta_{ij}=(X_i-L_0)v_j-(X_j-L_0)v_i .
\]
In fact (2)–(3) of the pole calculation, with optical PDE coefficient one, give the normalized terminal logarithm even term \(-2v_i(X_j-L_0)t^3\) on side \(i\); the opposite terminal logarithm is subtracted when solving for the trace ratio. The same reasoning applies to the candidate pair since \(h=t+O(t^2)\); its reparameterization first affects the bounded terminal even term above degree three. Branch constants in logarithms do not affect these coefficients. Thus, subtracting the true chain of \(m-1\) edges from the candidate edge, the common primary cubic cancels and the composition of \(K_2h^2\) contributes \(2K_2 c\). This yields
\[
 K_2 c=\Delta_{1,m}^{\rm candidate}-\sum_{q=1}^{m-1}\Delta_{q,q+1}^{(B)} .
\]
Anchor terms telescope since both primary derivatives are \(Pr^2\) and both terminal derivatives agree. On the true chain \(X_q=A_qx_q,\ v_q=A_qB\rho_q,\ A_qA_{q+1}=P\). The tested candidate has \(X_1=0,v_1=Pr^2,X_m=b x_m\). Therefore
\[
 c=-\frac{b x_m r^2+B S_m}{2r^2},\qquad
 S_m=\sum_{q=1}^{m-1}(x_q\rho_{q+1}-x_{q+1}\rho_q).
 \tag{2}
\]

## An inequality for the reflected centers

Let \(0<\alpha<r<L-R<\beta<L\) denote the bipolar limits, one in each disk. Each inversion interchanges them, so \(\alpha\beta=r^2\), \((L-\alpha)(L-\beta)=R^2\). Put \(u=\alpha+\beta=x_2+r^2/L\), \(f(x)=(x-\alpha)(x-\beta)\). Since \(f(J_i x)=-J'_i(x)f(x)\) and \(f(0)=r^2\),
\[
 \rho_l=(-1)^{l-1}f(x_l).
\]
The odd centers increase from zero to \(\alpha\) and the even centers decrease from \(x_2\) to \(\beta\). Indeed the increasing composite \(J_0J_1\) maps \([0,\alpha]\) strictly toward its fixed endpoint \(\alpha\); applying decreasing \(J_1\) gives the even sequence. We claim
\[
 H_m:=S_m+x_mr^2<0\quad(m\ge3),\qquad H_2=0 .
 \tag{3}
\]
For even indices direct subtraction using the derivative formula gives
\[
 H_{2n+2}-H_{2n}=(x_{2n}-x_{2n+2})x_{2n+1}
 (x_{2n}+x_{2n+2}+x_{2n+1}-2u)<0 .
\]
Here \(x_{2n}\le x_2<u\), and \(x+J_1(x)<u\) on \([0,\alpha)\) since the derivative there is \(1-R^2/(L-x)^2>0\) and its endpoint value is \(u\). For an odd index put \(v=x_{2n}\), \(x=x_{2n+1}=r^2/v\). Substitution of \(S_{2n}\le-vr^2\) gives
\[
 H_{2n+1}\le x(v^2-2uv+3r^2)<0 .
\]
The quadratic in parentheses is decreasing from \(v=\beta\) to \(x_2<u\), and its value at \(\beta\) is \(\beta(\alpha-\beta)<0\). This proves (3).

Off axis \(\Re a=-\Re b\ne0\). Equations (1)–(2) require \(S_m=-x_m r^2\) at even depth and \(S_m=x_m r^2\) at odd depth. Both fail for \(m\ge3\) by (3). At \(m=1\) equation (2) gives \(c=0\), contradicting (1). At \(m=2\) it gives \(c=0\). The remaining adjacent pair is a genuine graph of the other circle. To pin its whole germ, set \(h=t+t^2 v\). On a strictly growing ray, divide the true-graph comparison by its leading trace. At \(|v|\) small the analytic normalized expression converges uniformly to \(1-e^{-\sigma v}\) up to a nonzero fixed sign; the two traces have opposite leading signs and bounded-terminal integrals tend to their unintegrated values. On the true determination it is exactly zero at \(v=0\), and Cauchy's estimate bounds its modulus below by \(C|v|\) on a fixed small disk for all small \(t\). Changing to the candidate determinations costs \(O(e^{-c'/|t|})\) there by the fixed-sheet estimates. The candidate root must thus have \(h-t=O(t^2e^{-c'/|t|})\), which forces the convergent Puiseux germ to be \(h=t\). Its circle identity propagates to the original arc.

In the axial case \(a=b=\pm ik/2\), (1)–(2) instead require
\[
 \frac{k|H_m|}{4r^2}\in\pi\mathbb Z_{>0},\qquad
 \frac{k|H_m|}{4\pi r^2}\equiv m\pmod2
 \qquad(m\ge3).
\]
Thus a countable union over \(m\) and both choices of tested primary suffices as an exceptional frequency set. For each fixed pair of disks it has a positive lower bound: the \(x_m\) are bounded and the \(\rho_m\) decay geometrically by uniform contraction on the two separated disks.

In the cases proved above every nontrue wall component consequently omits **both primary centers and both bipolar limits in each projection**, on every connected meromorphic joint continuation. On the exterior parameter region of its interior Riemann map, the bounded canonical companion also excludes physical infinity, giving five individual omitted values. These conclusions concern attained values; they do not prove that an unrestricted matching wall reaches any of them.

## Equal radii and a different last disk

For \(R=r\) the preceding same-last-disk proof continues to apply. We consider the other possibility and write \(V=Pr^2\). Use \(Y=L+1/(Bt)\) at the remote end of the chain whose last center is \(L\). Reflection in the midline exchanges the disks, so in these centered charts its physical finite marks and derivatives are \(L-x_q,\rho_q\). Its primary finite and remote optical coordinates are \(A_1L+Vt,BL+1/t\), and its primary signed exponent gains the constant \(\sigma(a+b)L\).

A change by \(\delta\) of the opposite optical anchor changes the primary trace by its normalized finite-terminal factor at displacement \(\delta\), up to relative exponentially small error. Thus its sign-even cubic coefficient changes by \(-2V\delta\), by (2)–(3) of the disk pole calculation. The finite-coordinate anchor occurs only in exponentially small compact histories. After centering both physical variables at \(L\), the new opposite anchor is \(L_0-BL\); relative to the primary at zero its sign-even cubic therefore gains \(2VBL\). The leading phase comparison and the cubic sum now give
\[
 e^{(a+b)L-c}=(-1)^m,\qquad
 c=-\frac{b r^2(L-x_m)+B(L\rho_m-S_m)}{2r^2}.
 \tag{4}
\]
Indeed the edge sum in the second chain uses \(S'_m=L(\rho_m-r^2)-S_m\). The new cubic difference contributes \(2VBL\) before division by \(2K_2\). The phase again gives \(\Re c=0\), since \(a+b\) is pure imaginary.

Assume nonaxial incidence. At even \(m\) the required real-part condition is impossible since
\[
 (L-x_m)r^2+L\rho_m-S_m\ \ge\ L(r^2+\rho_m)>0 .
\]
At odd \(m\) the necessary expression is \(G_m=(L-x_m)r^2-L\rho_m+S_m\). It vanishes at \(m=1\) and decreases at every subsequent odd index. Indeed now \(u=L\); with \(x=x_m,v=x_{m+1},y=x_{m+2}\), direct subtraction gives
\[
 G_{m+2}-G_m=(y-x)(v-L)(v-L+x+y)<0.
\]
Here \(L-v=r^2/(L-x)>x\) for \(x<\alpha\) by \(f(x)>0\), so \(v<L-x\) and \(y=r^2/v>L-v\).

We next exclude \(m=1\), including any resonant value accidentally allowed by (4). We detail the extra order in the terminal expansion. For any centered primary or finite-word chart \(X_i(t)=U_i+v_i t+w_i t^2+O(t^3)\) with leading log phase \(\sigma/t+O(1)\), the sign-even part, denoted by square brackets with subscript \(e\), of its bounded-terminal logarithm is
\[
 [\log A_{i,\sigma}(D)]_e
       =D(-2v_i t^3-6w_i t^4)+O(t^5),\qquad |D|\le C.
 \tag{5}
\]
To verify this, continue the localized Laplace expansion one order past the cubic formula. Write \(H=\partial_X\log F,\ \chi=\log F\). The zeroth moment is
\[
 H^{-1}+\chi'' H^{-3}-\chi''' H^{-4}+3(\chi'')^2 H^{-5}+O(t^5).
\]
The Taylor series of \(\chi(X-\xi)\) at terminal scale \(|\xi|=O(|t|^2)\) gives these coefficients by integration of the linear exponential. Each integrated fourth derivative in the exponent, cubic times quadratic, and cubic power of the quadratic costs \(O(|t|^3)\) relative; the remote tail is exponentially negligible by the exact-weight estimates. The degree-four leading terms of the last two explicit summands are sign-odd. The sign-even log of \(F\) starts at degree two, so \(H^{-1}\) is sign-odd through degree four. The kernel's second term contributes \(D^2/(2H^2)+O(t^5)\), canceled by the logarithm. Finally \(\chi''/H^3=-\frac12\partial_X(H^{-2})=-2v_it^3-6w_it^4+O(t^5)\). These remainder bounds are uniform on smaller signed growing sectors and fixed bounded \(D\)-disks.

For centered primary charts \(w_i=0\). Formula (5) shows that the sign-even quartic primary coefficient is independent of the opposite anchor. Its cubic is \(-2V\ell\) at centered opposite anchor \(\ell\): after this affine dependence was established above, the zero intercept follows from reflecting both centered coordinates and \(t\) to their negatives and interchanging \(\sigma\). The primary signed recursive expansion is invariant under this operation. Equivalently one can use the resulting polynomial identity in ordinary anchors at \(\ell,-\ell\). The coefficient at an anchor that is itself a singular mark refers only to evaluation of this polynomial identity. The trace there need never be defined.

For the two primary charts the signed linear log coefficient is the same \(2\sigma V\). The incident contributes \(\sigma Vt\), and the leading remote terminal logarithm is \(-\sigma Vt\), subtracted when solving for the trace. Bounded transfers start at degree two. Comparing order one in the signed log on the candidate finite pair therefore strengthens (1) to \(h=t+ct^2+c^2t^3+O(t^4)\); in particular no intervening Puiseux order enters. Since all displayed anchor dependences and the finite-terminal expressions are polynomials, evaluate their identity at formal common \(L_0=0\). The two centers have \(U_1=0, U_m=bL, v_1=v_m=V, w_1=w_m=0\). By (5) the even quartic term in their *candidate* finite-terminal log difference is zero: the two terms involving \(V^2\) from the moving endpoints cancel, and the opposite terminal multiplied by \(U_1\) vanishes. On the primary log side the common quartic term cancels. The second primary has cubic coefficient \(2VaL\), and \(K_2=2V\). Composition with \(h\) thus requires
\[
 0=3K_2c^2+3c(2VaL)=6V c(c+aL).
\]
But (4) at \(m=1\) gives \(c=-(a+b)L/2\). If \(c=0\), the phase in (4) is one, contrary to odd parity. If \(c=-aL\), then \(a=b\), contrary to nonaxial incidence. This finishes the primary-center identification theorem for **every pair of separated disks at every nonaxial traveling-wave incidence**, including equal radii.

## A fourth-order geometric condition at axial incidence

For a same-last-disk pair and \(a=b\), put \(\kappa_q=[s^2]g_q(1/s)\) and \(T_m=\sum_{q<m}(x_q\kappa_{q+1}-x_{q+1}\kappa_q)\). In addition to the discrete frequency condition above, a nonadjacent pairing requires
\[
                 4r^2 T_m=S_m^2-x_m^2r^4 .                 \tag{6}
\]
Use formal anchor zero again. In each true edge the even quartic change from (5) is \(6(U_iw_j-U_jw_i)\); the moving endpoint terms \(v_iv_j\) cancel. For the candidate edge the cubic reparameterization of the opposite terminal additionally gives \(6c v_j U_i\), zero since \(U_i=0\). Its quartic determinant is also zero since both \(U_i,w_i\) vanish. The linear signed comparison gives the same \(h=t+ct^2+c^2t^3+O(t^4)\) as before. Since the common primary even cubic is zero, the even log trace comparison at degree four now gives
\[
 3K_2c^2+6c b^3 S_m+6b^4T_m=0.
\]
Substituting \(K_2=2b^2r^2,c=-bH_m/(2r^2)\) gives (6).

For each \(m\ge3\), (6) defines a proper real algebraic exception in the three geometric parameters \(L,r,R\), after clearing the nonvanishing rational denominators on the separated-disk region. Here is a direct nonidentity test. Take fixed \(L>r\) and let \(\delta=R^2\downarrow0\). At odd \(m\ge3\), the limit of the left side minus the right side of (6) is \(r^4[(r^2/L)^2-L^2]\ne0\). At even \(m\ge4\) the constant is zero, and its linear coefficient equals
\[
 2r^4\frac{q^2(1-2q)}{1-q},\qquad q=r^2/L^2 .
\]
Indeed \(x_2=L-\delta/L\), \(x_3=r^2/L+O(\delta)\), and all even \(x_m\) with \(m\ge4\) are \(L-\delta/(L-r^2/L)+O(\delta^2)\). Further \(\rho_2=-r^2\delta/L^2\), \(\rho_3=r^4\delta/L^4+O(\delta^2)\), and all later \(\rho_m\) are \(O(\delta^2)\) for fixed \(m\). For a Möbius word, \(\kappa_m=\rho_m g_m^{-1}(\infty)\), as seen by expanding its linear-fractional formula; the inverse-word marks stay bounded. In particular \(g_2^{-1}(\infty)=r^2/L\), \(g_3^{-1}=g_3\). Substitution gives \(S_m=-Lr^2+(r^2/L+r^4/L^3)\delta+O(\delta^2)\) and \(T_m=(r^6/L^4)\delta+O(\delta^2)\), giving the stated coefficient. Choose any \(q\ne1/2\). Thus outside a countable union of proper real algebraic sets of unequal-radius separated geometries, **every incidence direction at every positive frequency** has the same primary-center identification property. Both choices of tested center are included by taking the union with the exceptions after the radius swap.

The [two-remote decay estimate](two-disk-joint-infinity.md) also excludes simultaneous characteristic poles on any continuation. Consequently physical infinity is omitted on arbitrary reached meromorphic joint surfaces as well, giving five global omissions whenever the primary-center test holds.
