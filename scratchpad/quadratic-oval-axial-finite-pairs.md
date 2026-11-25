# The sixth coefficient determines every finite mark pair for axial incidence

In the [quadratic oval](quadratic-oval-local-pole-graph.md), take the incident direction on the real symmetry axis, with either orientation, and any \(k>0\). Suppose the two signed totals vanish on a continued wall arc reaching a finite-order chart with both physical projections at isolated marks \(X_i,X_j\). Then \(|i-j|=1\), and the reached Puiseux graph is the true graph between those adjacent marks. This has no exceptional axial frequencies. The argument uses both quadratures of the single measured traveling wave.

Use the logarithmic coordinate \(t\), with \(t=0\) at the marks, and put
\[
 Z_i(t)=H(\lambda^i e^t),\quad X_i=Z_i(0),\quad
 v_i=Z_i'(0),\quad w_i=Z_i''(0),\quad
 Y(t)=H(e^t)=B/t^2+e-B/12+O(t^2).
\]
Here \(H(q)=e+Bq/(1-q)^2,\ e=-1/K,\ B=(K^2-4)/K,\ K>4\). The remote function \(Y\) is even. Axial incidence means \(a=b=\pm ik/2\) in the signed plane \(\exp(\sigma b(z+w))\), and \(P=b^2\). Reflection interchanges the two characteristics. Choose the same real ordinary anchor \(L\) in both, so their scattered traces at any \(Z_i\) have the same asymptotic expansions, including on other determinations by the zero-type loop estimate. Write \(F_{i,\sigma}\) for the resulting traces as functions of \(t\). On its signed growing sectors the leading expression is
\[
                F_{i,\sigma}(t)
               =(-1)^i e^{\sigma b (Y(t)+Z_1(t))}(1+O(t)).
\]
All logarithms of relative amplitudes below mean the expansions after removal of these displayed factors. Their sign-even part is the arithmetic mean of the two formal series, evaluated from each sign's growing sectors. Adding the common term \(\sigma bZ_1(t)\) has no effect on these even coefficients. Denote the even logarithmic trace by \(E_i(t)\).

## The two coefficients of the first trace

For \(x=Z_i(t)\) let \(\chi(x)=\log F_{i,\sigma}(t)\), \(h=\partial_x\chi,\ \eta=(\partial_x^2\chi)/h^2\). The normalized terminal integral from the other endpoint displacement \(V\) has the form
\[
 A(V)=1+\int^x V J'((x-y)V)e^{\chi(y)-\chi(x)}\,dy,\qquad
 J(u)=\sum_{\ell\ge0}(Pu)^\ell/(\ell!)^2,\qquad u=PV/h .
\]
For \(V=Y(t)-L=O(t^{-2})\), the [localized moments](quadratic-oval-local-pole-graph.md) give, one order beyond the cubic formula,
\[
                \log A(V)=u+\eta(u+u^2/2)+O(t^5).
\]
Indeed \(u=O(t)\), \(\eta=O(t^2)\), and each exponential moment of fixed degree \(q\) has multiplier \(1+(q+1)(q+2)\eta/2+O(t^4)\). The first moment starts at order \(u\), so its omitted relative \(O(t^4)\) first contributes at order five. The \(q=0,1\) curvature corrections before taking the logarithm are \(\eta(u+3u^2/2)\). The constant-curvature-free terms sum to \(e^u\) through degree four, giving the stated coefficient. On the localized scale \(|x-y|=O(|t|^3)\) the \(q\ge4\) Bessel tail has bound \(O(|t|^5)\), by its entire series and the growing weight.

At the primary mark, \(\partial_t\chi=\sigma bY'+O(1)\), and the constant term of the \(O(1)\) remainder is sign-odd. In fact the leading \(O(t)\) logarithmic correction at the true primary graph is \(-PVZ_1'/(\sigma bY')+O(t^2)\), whose linear coefficient is sign-odd. The derivative of the other known term \(\sigma b Z_1\) is also sign-odd. Thus \(u\) is sign-odd through degree four, including its inverse-derivative correction \(O(t^4)\). The first term of \(\eta u^2\), in degree four, is sign-odd as well. The even term through degree four comes entirely from \(\eta u=PV\,(\partial_x^2\chi)/h^3\). Up to errors \(O(t^8)\) before multiplication by \(V\), the derivative factor is
\[
 \frac{\partial_x^2\chi}{h^3}
     =\frac1{b^2}
       \left(Z_i'\frac{Y''}{Y'^3}-\frac{Z_i''}{Y'^2}\right)+O(t^8)
     =-\frac{3v_i t^5+4w_i t^6}{4b^2B^2}+O(t^7).
\]
The formula follows by writing the exact factor as \(Z_i'\chi_{tt}/\chi_t^3-Z_i''/\chi_t^2\) in the \(t\) coordinate. Derivatives of the sectorial remainders are justified on smaller sectors by the logarithmic expansions. The primary zero-graph identity gives \(E_1=-(\log A(Y-L))_{\rm even}\) to all algebraic orders. Consequently
\[
                 E_1(t)=C_3 t^3+C_4 t^4+O(t^5),
       \qquad C_3=\frac{3v_1}{4B},\qquad C_4=\frac{w_1}{B}.
                                                        \tag{1}
\]

## Comparison through degree six at finite pairs

For a bounded endpoint displacement \(V\), \(u=O(t^3)\). The same moments now give \(\log A(V)=u+\eta u+O(t^7)\) to the required order. The \(O(t^4)\) relative moment remainder starts in degree seven, and \(\eta u^2\) starts in degree eight. Bounded finite transfers change the logarithm of a trace by \(O(t^3)\) and cannot change its linear term, so \(\chi_t-\sigma bY'\) still has sign-odd constant term. It follows that \(u\) is sign-odd through degree six. On the model pair \(Z_i(t),Z_j(t)\) the finite correction from the \(i\) end therefore has even expansion
\[
 C_{ij}(t)=
 -\frac{3(X_j-L)v_i t^5+
        [\,4(X_j-L)w_i+3v_jv_i\,]t^6}{4B^2}+O(t^7).         \tag{2}
\]
In particular all \(E_i\) have the same two initial coefficients (1). The same estimates give analytic formal dependence of the correction on its bounded endpoint \(Z_j(t')\), with the first sign-even term in degree five in the integration endpoint parameter \(t\).

Consider an arbitrary reached finite pair \(Z_i(t),Z_j(g(t))\). Agreement of the two signed leading indicators gives \(g(t)/t\to\pm1\) on its Puiseux cover, since the coefficient of \(Y\) is the same in both characteristics. Equality of the leading sign-even cubic (1) gives \(g(t)/t\to1\). In the even identity the two corrections (2) start in order five. Comparing \(E_j(g)\) with \(E_j(t)\) and using (1) shows \(g-t=O(t^3)\), including for Puiseux powers. In particular the coefficients of the finite corrections through sixth order are unchanged by replacing \(g\) by \(t\). The even compatibility next gives
\[
                   g(t)=t+c t^3+d_4 t^4+o(t^4).
\]
There are no powers strictly between three and four here: after inserting the degree-three coefficient every such Puiseux term would contribute first through \(3C_3t^2(g-t-c t^3)\) at a noninteger degree strictly between five and six, with no matching contribution.

Let \(T_{ij}^v\) denote the sum over consecutive edges \(i\le s<j\) of \((X_s-L)v_{s+1}-(X_{s+1}-L)v_s\), minus the same expression for the direct edge \(ij\). Define \(T_{ij}^w\) by replacing \(v\) by \(w\). For \(j=i\) both are zero; use transposition to take \(j\ge i\). On each true adjacent pair the reached graph is \(g=t\). Subtract the even direct identity from the sum of these true identities. Formula (2) gives
\[
       3C_3 c=-\frac{3T_{ij}^v}{4B^2},\qquad
       3C_3 d_4+4C_4c=-\frac{T_{ij}^w}{B^2}.                 \tag{3}
\]
The terms \(3v_jv_i\) are symmetric and cancel. The sign-sensitive comparison supplies another equation. The signed logarithms of all the raw traces, after removing signs \((-1)^i\), agree through degree one when evaluated at the same \(t\): true finite transfers start at degree three. At \((t,g(t))\) their leading phase difference from \(Y\) is
\[
                  Y(g)-Y(t)=-2Bc-2B d_4 t+o(t).
\]
The change of the remaining leading exponential \(Z_1(g)-Z_1(t)\) is \(O(t^3)\). A choice of logarithm for the cancellation changes only the constant. Its degree-one coefficient proves \(d_4=0\).

## The geometric inequality

With \(x_i=X_i-e>0\) the mark derivatives have the exact form
\[
       v(x)=x\sqrt{1+4x/B},\qquad
       w(x)=v(x)v'(x)=x(1+6x/B).
\]
Here \(X_i\) strictly decreases with \(i\). For \(j\ge i+2\), \(T_{ij}^v\) is the sum of the oriented triangular determinants built on the successive points \((X_s,v_s),(X_{s+1},v_{s+1})\) with common vertex \((X_i,v_i)\). It is independent of \(L\), and every triangle is strictly negative because \(v\) is strictly convex and the abscissas decrease. Explicitly
\[
 v''(x)=\frac4B\frac{1+3x/B}{(1+4x/B)^{3/2}}\le\frac4B,\qquad
 w''(x)=\frac{12}B .
\]
The same nonpositive triangle test applied to the convex function \(w-3v\) gives \(T_{ij}^w/T_{ij}^v\ge3\). In contrast (1) and (3), since \(d_4=0\), require
\[
  \frac{T_{ij}^w}{T_{ij}^v}=\frac{4w_1}{3v_1}
   =\frac43\frac{1+6x_1/B}{\sqrt{1+4x_1/B}}
   <\sqrt3,
\]
because \(x_1/B=1/(K^2-4)<1/12\). This excludes every nonadjacent distinct pair at every frequency.

For \(i=j\), (3) gives \(c=0\). Thus \(Y(g)-Y(t)\to0\), and the two traces have the *same* leading sign and factor; their sum plus the relatively \(O(t^3)\) finite kernel corrections cannot vanish. For \(j=i+1\), the model graph \(g=t\) is already a true graph. If another Puiseux graph differed in its first term of order \(\ell>1\), subtract its even compatibility from that of the true one. The raw logarithmic difference has leading coefficient \(3C_3t^2(g-t)\). Corrections at the first end depend on the other parameter through a bounded endpoint with sign-even order at least five, giving \(O(t^5(g-t))\). At the other end substitution into the sign-even correction begins with \(O(t^4(g-t))\). Higher terms of the raw logarithm give \(O(t^3(g-t))\). Expansion to any fixed order is available from the localized moments, so there can be no first differing Puiseux term. Hence \(g=t\) as claimed.
