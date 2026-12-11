# A Fourier commutator excludes two distinct levels of any finite Laurent map

Let
\[
 f(t)=a t+a_0+\sum_{\ell=1}^m b_\ell t^{-\ell},
 \qquad a b_m\ne0,\qquad m\ge2.
\]
Take any two different circle levels whose exteriors are univalently and regularly parametrized by \(f\), including at the rims. **No nonzero bounded Helmholtz solution at \(k>0\) on the exterior of the smaller level can vanish on both levels.** Thus no such pair can generate the same far field for a single prescribed traveling plane. The result includes arbitrary phases and sizes of the intervening Laurent coefficients, without an upper frequency bound.

Rescale the smaller parameter radius to 1 and write the other as \(e^L\), \(L>0\). By Rellich, equality of the two columns would give the smaller obstacle's total field zero trace also at the larger level. This solution is bounded by its incident and radiating asymptotics and boundary regularity. The incident plane has modulus one at infinity, so the solution is nonzero. We prove the stronger bounded-solution assertion below.

The [ordered-minor proof for a single negative term](two-level-fourier-obstruction.md) motivates the two different rates in this argument. General Laurent coefficients introduce shifts of either sign with complex weights. Here a commutator controls their effect at high positive Fourier indices.

## 1. Normalization and an exterior upper estimate

Write \(s=\log|t|\), \(q=m+1\), \(p=q-2>0\). Rotate the parameter so that the highest positive Fourier coefficient of \(k^2|tf'(t)|^2\) is positive. Take one nonzero real quadrature and write its Fourier coefficients in the angle as \(w_n(s)\). The equation and traces become
\[
 (-\partial_s^2+n^2)w_n=\sum_{\ell=-q}^q V_\ell(s)w_{n-\ell},
 \qquad w_n(0)=w_n(L)=0,\qquad V_q(s)=C e^{-ps},\quad C=k^2m|a b_m|>0.       \tag{1}
\]
The coefficients \(V_\ell\) are finite exponential sums. Only the diagonal can grow on \(s\ge0\), where \(V_0=O(e^{2s})\), since the only positive power in \(tf'(t)\) is 1 and all the others are negative. The \(w_n\) are uniformly bounded. Define for \(n\ge1\)
\[
           a_n=(n!)^{2/q}C^{-n/q},\qquad u_n=a_n w_n .
\]
We claim
\[
 \limsup_{n\to\infty}\frac1n\log |u_n'(L)|\le-\frac{pL}{q}.                \tag{2}
\]
As usual the logarithm of zero is \(-\infty\).

In \(x=s-L\ge0\), choose \(2/q<\sigma<1\) and \(2/(q\sigma)<d<\min(1,4/(q\sigma))\). Use a smooth function \(\psi\) vanishing on \([0,R]\), with \(0\le\psi'\le d\) and \(\psi'=d\) past \(R+1\). For fixed \(\epsilon>0\) use the positive barrier
\[
        B_n=M a_n^{-1}\exp\{n(-pL/q+\epsilon+\psi(x))\}.
\]
For \(x\le\sigma\log n\), after division by \(n^2 B_n\), the left side with the diagonal moved over is \(1-(\psi')^2+o(1)\). The sum on the right using absolute off-diagonal coefficients is
\[
 e^{-px-q\epsilon-q\psi(x)}+o(1)
\]
uniformly. Indeed each smaller positive shift costs \(O(n^{-2/q})\) or less, and each negative shift of size \(j\) costs \(O(n^{-2+j(d\sigma-2/q)})=o(1)\). Taking \(R\) large gives a strict supersolution for large \(n\). For \(x\ge\sigma\log n\) the barrier exceeds the uniform bound for large \(n\) by Stirling and \(d\sigma>2/q\). Increase \(M\) to dominate the first \(q\) rows of this tail everywhere.

For detail, take the supremum \(S\) of all positive defects \((|w_n|-B_n)_+\), finite by boundedness. A positive row maximum is interior in the comparison region. There \((|w_n|)''\ge\Re(w_n''\bar w_n/|w_n|)\). Equation (1) and the supersolution bound give a maximum at most \(O(n^{-2})S\), hence at most \(S/2\) for every row under comparison. Thus \(S=0\). On \(0\le x\le1/n\), (1) bounds \(|w_n''|\) by \(O(n^2)B_n(0)\). Taylor's formula gives \(|w'_n(L)|\le O(n)B_n(0)\), which implies (2). On \([0,L]\) the same comparison with \(M a_n^{-1}e^{n\epsilon}\) and both ends zero gives
\[
                   \limsup_n n^{-1}\log\|u_n\|_{L^2(0,L)}\le0 .           \tag{3}
\]

## 2. The normalized rows cannot decay faster than every exponential

For any smooth real \(f_0\) on \([0,L]\) put
\[
             \tau=\limsup_n n^{-1}\log\|e^{-nf_0}u_n\|_{L^2(0,L)} .
\]
We check that \(\tau\) is finite on both sides. It suffices by (3) to rule out superexponential decay of \(\|u_n\|_2\).

Some positive-index \(w_{j_0}\) is nonzero on the shell. Otherwise reality leaves only the constant mode, which the highest shift kills, contradicting unique continuation. Fix a compact subinterval of \((0,L)\) where a fixed phase of \(w_{j_0}\) has real part bounded below by a positive constant. For every large integer \(b\), take a nonnegative cutoff \(\chi_b\) supported there, of integral one, with \(\|\partial^j\chi_b\|_2\le A(A b)^j\) for \(0\le j\le2b\), with fixed \(A\). One construction convolves a fixed smooth unit-mass bump with \(2b\) normalized boxes of width \(c/b\) for \(c\) sufficiently small. Each derivative can be placed on a different box, whose derivative has total variation \(2b/c\).

Express \(w_j\) from equation (1) at index \(j+q\) by dividing by \(V_q\). This uses a differential term involving \(((j+q)^2-\partial_s^2)w_{j+q}\) and multiplication terms involving \(w_{j+q-\ell}\) for \(\ell<q\). Iterate \(b\) times, testing the result against \(\chi_b\). Each branch advances by at least one per step, reaching \(k'\in[j_0+b,j_0+2qb]\). If it uses \(d_0\) differential terms then \(k'\ge qd_0\). After integrating derivatives onto the test function, the resulting test has norm at most
\[
                         A_1^b(A_1 b)^{2d_0}.
\]
Indeed split the fixed exponential sums into individual terms, with at most exponentially many branches. At each step a single exponential factor multiplies the previous test, so the accumulated exponent is bounded in absolute value by \(O(b)\). Differentiation twice either hits the exponential or raises the bump derivative order, at cost \(O(b^2)\) with the stated derivative bounds. The factors \((j+q)^2\) have the same bound. These estimates include the fixed compact-interval bound for the final exponential.

Converting \(w_{k'}\) to \(u_{k'}\) divides this by \(a_{k'}\ge A_2^{-b}(d_0!)^2\), using \((qd_0)!\ge(d_0!)^q\). Since \(b^{d_0}/d_0!\le e^b\), summing the branches gives
\[
     0<c_0\le\left|\int w_{j_0}\chi_b\right|
       \le A_3^b\max_{j_0+b\le k'\le j_0+2qb}\|u_{k'}\|_2 .
\]
This proves the desired lower finiteness.

## 3. Localization at the exact exponential rate

Take \(F=f_0+\tau\), \(\alpha=F'=f_0'\), and \(B(s)=e^{-ps-qF(s)}\). Thus \(z_n=e^{-nF}u_n\) satisfies \(\limsup n^{-1}\log\|z_n\|_2=0\). Choose integers \(M\to\infty\) with \(\|z_M\|_2\ge e^{-o(M)}\). For fixed \(0<\delta<1\) form
\[
       v_n=Z^{-1}\mathbf1_{M/2\le n\le2M}
                    e^{-\delta(n-M)^2/(2M)}z_n,\qquad
                    \sum_n\|v_n\|_2^2=1 .                              \tag{4}
\]
Use the Hilbert norm on this direct sum of \(L^2(0,L)\) spaces throughout. The normalizer \(Z\ge e^{-o(M)}\). Outside \(|n/M-1|<\gamma\), for any fixed \(\gamma>0\), the mass is exponentially small in \(M\), since \(\|z_n\|_2\le e^{o(n)}\) in the upper-bound sense. The same estimate holds on the finitely many omitted rows adjoining the cutoff if one omits the indicator in their definition.

Let \(D=-i\partial_s/n\) act separately on the rows, let \((S_\ell v)_n=v_{n-\ell}\), and write
\[
 S=S_q,\qquad {\mathcal C}=(S+S^*)/2,\qquad {\mathcal J}=(S^*-S)/(2i).
\]
All operators need be computed only within a fixed number of rows of the support in (4), where \(n>0\). Conjugating (1) and dividing by \(n^2\) gives
\[
 P v=O(e^{-c_\delta M}),\qquad
 P=D^2+1-\alpha^2-i(\alpha D+D\alpha)-\sum_{\ell=-q}^q c_{n,\ell}(s) S_\ell ,
\]
\[
 c_{n,\ell}=\frac{a_n}{n^2a_{n-\ell}}\,V_\ell e^{-\ell F}
   \exp\left[-\frac{\delta}{2M}\{2\ell(n-M)-\ell^2\}\right].              \tag{5}
\]
The only error is the cutoff in (4), which commutes with all derivatives. In particular \(c_{n,q}=B+O(\delta+M^{-1})\) and the other coefficients are \(O(M^{-2/q})\). These bounds hold through any fixed number of \(s\)-derivatives. For each fixed integer shift in \(n\), the differences of those error coefficients are \(O((\delta+M^{-2/q})/M)\) by the finite products in the factorial ratios. Constants here and below can depend on the fixed weight \(F\), and are uniform for \(0<\delta<1\).

We have \(\|Dv\|+\|D^2v\|=O(1)\), since (5) bounds the second norm by \(O(1+\|Dv\|)\) and Dirichlet integration gives \(\|Dv\|^2\le\|D^2v\|\|v\|\). Applying these estimates to rows outside each fixed relative neighborhood of \(M\), allowing a fixed number of neighboring rows in the right side, gives exponential smallness of both derivative norms there as well.

## 4. A positive commutator at the maximal rate

Suppose the endpoint conditions
\[
       \alpha(0)\le0,\qquad
       \alpha(L)\ge0\quad\text{or}\quad F(L)>-pL/q                      \tag{6}
\]
hold. Split \(P=X+iY\) into its formally Hermitian parts, taking the adjoints of the full coefficient-shift terms in (5). The principal parts are
\[
 X_0=D^2+1-\alpha^2-B{\mathcal C},\qquad
 Y_0=-(\alpha D+D\alpha)+B{\mathcal J}.
\]
With the inner product linear in its first argument, integration by parts gives
\[
 \|Pv\|^2=\|Xv\|^2+\|Yv\|^2+
        \langle i[X,Y]v,v\rangle+
            2\sum_n\left[\frac{\alpha}{n}|Dv_n|^2\right]_0^L .          \tag{7}
\]
In fact \(v\) vanishes at both ends, and \(Yv=-2\alpha Dv\) there. The boundary term is nonnegative apart from an exponentially small possible deficit at \(L\). If \(\alpha(L)<0\), apply (2) and \(F(L)>-pL/q\) to (4), where the derivative of its weight times the zero trace gives no contribution.

For clarity the commutator expansion on the functions (4) is
\[
\begin{split}
 M\langle i[X,Y]v,v\rangle
 =\big\langle\big(&-4\alpha'(D^2+\alpha^2)
       +2 B'{\mathcal J} D+2q B{\mathcal C} D^2\\
       &-2\alpha B'{\mathcal C}+2q\alpha B{\mathcal J}D\big)v,v\big\rangle
                 +O(\delta)+o(1).                                     \tag{8}
\end{split}
\]
Here the small \(o\) is for \(M\to\infty\) at fixed \(\delta\). The identities used are
\[
 [D,a(s)]=-i a'/n,\qquad [D,S_\ell]=-(\ell/n)S_\ell D,\qquad
 [D,{\mathcal C}]=(iq/n){\mathcal J} D,\qquad
 [D,{\mathcal J}]=-(iq/n){\mathcal C} D .
\]
In particular the first term in (8) comes from the differential parts alone, the next two from commuting \(D^2\) with \(B{\mathcal J}\), and the last two from commuting \(-B{\mathcal C}\) with \(-(\alpha D+D\alpha)\). Two leading shift terms commute. A second differentiation of a coefficient, or shifting an already occurring \(1/n\), costs \(O(M^{-2})\) before multiplication by \(M\). For the errors \(X-X_0,Y-Y_0\), commuting with a differential term gains \(1/M\) by the displayed identities and the derivative bounds after (5). Commuting two coefficient-shift terms takes at least one difference of coefficients in the row index, and the leading coefficients are independent of that index. These give \(O(\delta)+o(1)\) in (8) after using the derivative bounds. Finally \(M/n\) was replaced by one using concentration of \(v,Dv,D^2v\).

By (7) and (8), \(\|Xv\|+\|Yv\|=O(M^{-1/2})\). Consequently
\[
 B{\mathcal C}v=(D^2+1-\alpha^2)v+O(\delta)+o(1),\qquad
 B{\mathcal J}v=2\alpha Dv+O(\delta)+o(1).
\]
Move the Hermitian shift factors in (8) onto the undifferentiated vector to use these two relations. In terms involving \(B'\) use \(B'/B=-p-q\alpha\). For a smooth scalar \(a\), the real part of \(\langle aD^2v,v\rangle\) is \(\int a|Dv|^2+O(M^{-1})\), with sums over rows implicit. Thus (7) and (8) give
\[
 \begin{split}
 2q\|D^2v\|^2+
 \int_0^L\!\sum_n\big\{
  &(2q-2p\alpha-4\alpha')|Dv_n|^2\\
  &+[2\alpha(p+q\alpha)(1-\alpha^2)-4\alpha^2\alpha']|v_n|^2
                   \big\}\,ds
      \le O(\delta)+o(1).                                               \tag{9}
 \end{split}
\]
The argument uses the full adjoints before estimating errors. Estimating the omitted shifts directly in the original squared norm could lose the required power of \(M\).

## 5. Two choices of weight are incompatible

First take \(f_0(s)=\mu s^2\) with fixed \(\mu>0\) small. Then (6) holds. In (9) the coefficient of \(|Dv_n|^2\) is uniformly positive, and that of \(|v_n|^2\) is positive on \((0,L]\) and zero at 0. Let \(M\to\infty\) and then \(\delta\downarrow0\), or take a diagonal sequence. Both derivative norms tend to zero and all the unit mass concentrates at \(s=0\). Equation (5) now gives \(\|v-BSv\|\to0\). The shift is an isometry on these sequences and preserves their distribution in \(s\), so \(B(0)=1\). Since \(f_0(0)=0\), this forces
\[
                  \limsup_n n^{-1}\log\|e^{-n\mu s^2}u_n\|_2=0.          \tag{10}
\]

Next fix \(0<\eta<p/(2q)\) and \(\nu>q^2/p\). Put
\[
 f_0(s)=-\frac{p}{q}s+\frac{\eta}{\nu}(1-e^{-\nu s}).
\]
This weight has \(f_0\le0\), so its growth rate \(\tau\) is at least zero by (10). Thus \(F(L)\ge f_0(L)>-pL/q\) and (6) holds. Direct differentiation gives
\[
 -p/q<\alpha=-p/q+\eta e^{-\nu s}<-p/(2q),\qquad \alpha'=-\nu\eta e^{-\nu s}<0.
\]
The coefficient of \(|Dv_n|^2\) in (9) is positive, while the coefficient of \(|v_n|^2\) is now
\[
                  2\alpha\eta e^{-\nu s}\{q(1-\alpha^2)+2\nu\alpha\}>0
\]
uniformly on \([0,L]\), since the braces are bounded above by \(q-\nu p/q<0\). This contradicts the normalization in (4) by taking \(M\to\infty\) and then \(\delta\downarrow0\). The two-level exclusion follows.

**Scope and check.** The positive number \(p=m-1\) is essential in the first weight. At \(m=1\) the calculation cannot force concentration at zero by this argument, consistent with the bounded confocal double modes. The proof uses a finite highest shift and exact circle levels. A noncircular zero loop on the Laurent covering need not give the two zero endpoint conditions in (1).
