# One attained quadratic wall pole determines the whole germ

Let the true oval be \(f(\mathbb D)\), \(f(t)=t+t^2/K\), \(K>4\). Use the notation of the [all-sheet finite-mark proof](quadratic-oval-algebraic-rival-rigidity.md):
\[
 H(q)=e+B_0 q/(1-q)^2,\qquad
 Z_j(s)=H(\lambda^j(1+s)),\qquad
 Y(s)=H(1+s)=B_0/s^2+B_0/s+e,
\]
where \(B_0>0,\ 0<\lambda<1,\ j\ge1\), \(x_j=Z_j(0)\), \(x_1=0\). Put \(D_j=Z_j'(0)=B_0\lambda^j(1+\lambda^j)/(1-\lambda^j)^3>0\), strictly decreasing with \(j\). The signed incident waves in the independent physical characteristics are \(\exp[\sigma(a z+b w)]\), where \(a=ik\bar d/2, b=ikd/2,\ |d|=1,\ \sigma=\pm1\). Write \(P=ab=-k^2/4\).

Suppose an analytically continued common zero arc of **both signed totals** reaches a finite-order chart with first coordinate \(z=Z_j(s)\) and second coordinate a convergent meromorphic or Puiseux pole \(w=W(s)\). Allow finite ramification in taking \(s\) as coordinate. Access is from a physical zero arc by continuation of both variables off the measured exceptional sites; individual sheets may differ. Then \(j=1\) and \(W(s)=Y(s)\) identically on the germ. The statement with the two characteristics exchanged also holds. Thus a single such pole determines the true wall, even on a noncompact continuation surface and without global algebraicity or a prior bound on the pole order. A physical component containing the original arc equals the full true wall by the [analytic arc propagation argument](quadratic-oval-algebraic-rival-rigidity.md).

## A normalized terminal integral

Fix physical opposite anchors. At any isolated mark, denote the first scattered trace by \(F_{j,\sigma}(s)\) when evaluated at \(Z_j(s)\). The previous primary relative estimate and finite-pair transfer on suitable growing sectors give
\[
 F_{j,\sigma}(s)=(-1)^j
       \exp\big(\sigma[A_j Z_1(s)+B_jY(s)]\big)(1+O(s)),
 \quad (A_j,B_j)=
   \begin{cases}(a,b)&j\text{ odd},\\
     (b,a)&j\text{ even}.\end{cases}             \tag{1}
\]
For the second trace interchange \(a,b\). All estimates on a growing ray hold uniformly on a smaller closed sector where \(\Re(\sigma B_jB_0/s^2)>c/|s|^2\). The other sign has its own chosen growth sectors. Differences between sheets at finite marks are exponentially negligible relative to the growing expression. Compact histories and finite anchor changes obey the same statement for the leading equivalence. When using several identities below, keep their physical anchors fixed. [All-sheet conclusion](quadratic-oval-unrestricted-rival-marks.md) · [Finite-chain transfer](quadratic-oval-algebraic-rival-rigidity.md)

Write \(Z=Z_j, x=Z(s), r=|s|\). Let \(\chi(x)=\log F_{j,\sigma}(Z^{-1}(x))\) on a growing sector and put \(h=\chi'(x)\), \(\eta=\chi''(x)/h^2\). Logarithmic derivative estimates from (1), on smaller sectors by Cauchy's inequalities, give \(h=\sigma B_jY'/Z'+O(1)\), \(\chi''=O(r^{-4}),\ \chi'''=O(r^{-5})\), and \(|h|\asymp r^{-3}\). Define the normalized contribution of the first trace and its terminal integral in the Goursat formula by
\[
 A_\sigma(v)=1+\int^{x} v J'((x-y)v)e^{\chi(y)-\chi(x)}\,dy,\qquad
 J(u)=\sum_{q\ge0}(Pu)^q/(q!)^2,qquad v=w-w_0 .
\]
The lower endpoint of the integral is on a compact initial side of the sector. A different fixed compact access contributes exponentially negligible errors for \(|v|\le C/r^2\), since its kernel costs only a polynomial times \(e^{C'/r}\). With no such additional prefix the normalization at \(v=0\) is exactly one. Uniformly over \(|v|\le C/r^2\),
\[
 \log A_\sigma(v)=u+\eta u+O(r^4),\qquad u=Pv/h .
                                                                    \tag{2}
\]
Also, uniformly on any such disk after starting on a larger one,
\[
          \partial_v\log A_\sigma(v)=P/h+P\chi''/h^3+O(r^6).                \tag{3}
\]

To verify (2), the moments of order \(q=0,1,2\) satisfy
\[
 \int^x (x-y)^q e^{\chi(y)-\chi(x)}dy
 =\frac{q!}{h^{q+1}}\left[1+\frac{(q+1)(q+2)}2\eta+O(r^4)\right].
\]
Deform the terminal part to a straight segment inside the fixed growing sector, in the outward radial direction of the finite chart. Along \(\xi=x-y\) there, \(\Re(h\xi)\ge c|\xi|/r^3\); either take a straight physical ray itself or its fixed angular tangent, which has the same strictly growing phase. On \(|\xi|\le r^{5/2}\) Taylor expand the exponent as \(-h\xi+\chi''\xi^2/2+O(r^{-5}|\xi|^3)\). After integration against \(e^{-c|\xi|/r^3}\), the relative remainder from the cubic Taylor error and the square of the quadratic term is \(O(r^4)\). Beyond \(r^{5/2}\) the ratio of the exact leading weights gains \(e^{-c/\sqrt r}\) until radius \(2r\), and exponentially more beyond; this remains negligible after the Bessel factor \(e^{C\sqrt{|\xi|}/r}\), by the same weighted Volterra inequality at the primary mark. The linear Laplace moments along the oriented ray are \(q!/h^{q+1}\). The \(J'\) tail starting at \(q=3\) costs \(O(r^4)\): on the localized integral \(|v|\le C/r^2\), \(|\xi|\) has scale \(r^3\), and its exponential-series remainder is bounded by a fixed power times \(e^{C\sqrt{|v\xi|}}\). Hence \(A_\sigma=1+u+u^2/2+u^3/6+\eta u+O(r^4)\), giving (2). Cauchy's estimate on a \(v\)-disk of radius comparable to \(r^{-2}\) proves (3).

For later use one more uniform order follows from the same estimates. Keep moments through \(q=3\); their relative errors above are \(O(r^4)\), beginning at absolute order \(O(r^5)\) because each is multiplied by at least one power of \(u\). Starting the Bessel tail at \(q=4\) also costs \(O(r^5)\). Summing the quadratic moment corrections through order four gives
\[
    \log A_\sigma(v)=u+\eta(u+u^2/2)+O(r^5),\qquad |v|\le C/r^2 .
\]
Indeed the relative moment coefficients sum by
\(\sum_{n\ge1}n(n+1)u^n/(2n!)=e^u(u+u^2/2)\). Cauchy in \(v\) improves the differentiated remainder to \(O(r^7)\). At bounded \(v\) the extra derivative \(\eta uP/h\) is \(O(r^8)\), so
\[
       \log A_\sigma(v)= Pv/h+Pv\chi''/h^3+O(r^7).
\]
In the logarithmic parameter \(t=\log(1+s)\), the known first primary correction and the \(O(t^3)\) finite-pair transport imply that the constant term in \(d(\log F_{j,\sigma})/dt-\sigma B_j dY/dt\) is sign-odd. Thus \(1/h\) is sign-odd through order six, since \((dY/dt)^{-2}=O(t^6)\). In the large-\(v\) formula the fourth-order coefficient of \(\eta u^2\) is sign-odd as well. These bounds justify the sixth-order comparison at two finite marks.

Below an even coefficient means the arithmetic mean of the two **formal** signed coefficients, calculated on the respective growth sectors. This never adds two numerical relative estimates on a ray where only one sign grows. The traces in (1), after dividing out the known exponential and sign, admit finite power expansions to any fixed order with coefficients independent of the chosen growing subsector for that sign. One direct proof at the primary graph is to evaluate the normalized scalar Volterra equation using repeated substitutions. Its integral gains one factor \(O(r)\) on the exact incident weight. Each finite substitution into a power-series jet gives a jet by the localized Laplace calculation above carried out to that order. An \(O(r^N)\) input error yields \(O(r^{N+1})\) in the integral: on the near interval the input radius is at most \(2r\), and the remainder on the earlier part loses \(e^{-c/r^2}\). Starting from (1) proves the claim by induction. At finite graph pairs the same procedure has a bounded kernel and gains \(O(r^3)\). Fixed histories are exponentially negligible and all-sheet differences have zero order-two type. This gives the additive logarithmic expansions as well, with the branch tending to zero for the normalized leading term. The resulting coefficients are obtained by differentiation and algebraic operations on the fixed phase and amplitude jets, which explains their consistency on different growing sectors. A convergent Puiseux change of coordinates in an asserted zero graph allows the corresponding comparison on a common cover by the same computations.

At the primary graph \((Z_1,Y)\), the remote side of the Goursat formula and compact histories are exponentially negligible for either growing sign since the remote trace has zero exponential type in physical distance. Consequently the normalized logarithm of \(F_{1,\sigma}\) is \(-\log A_\sigma(Y-w_0)\) up to exponentially small errors after removing its leading incident and minus sign. By (2), the first sign-even positive-order term is
\[
                       +\frac{3P D_1}{4 B_1^2 B_0}s^3 .                       \tag{4}
\]
Indeed \(u=P(Y-w_0)Z_1'/(\sigma B_1Y')+O(r^4)\) is sign-odd at orders through three. Also
\[
 \frac{\chi''}{h^3}
     =\frac1{B_1^2}\left[Z_1'\frac{Y''}{Y'^3}
                                      -\frac{Z_1''}{Y'^2}\right]+O(r^6),
 \qquad
          Y''/Y'^3=-3s^5/(4B_0^2)+O(s^6).
\]
The leading even term in \(\log A\) thus has the opposite sign to (4). On a true finite graph the two terminal normalized factors have bounded \(v\), so (3), integrated from zero, gives \(\log A=Pv/h+O(r^5)\), whose order-three term is sign-odd. The opposite trace therefore inherits (4), with \(B_j\) taking the role of \(B_1\) appropriate to its primary chirality. Iterating proves that for every \(j\) the first sign-even positive-order coefficient of the normalized logarithm in (1) is \(3PD_1s^3/(4B_j^2 B_0)\).

## The opposite pole selects the direct mark

An arbitrary pole \(W(s)\sim\gamma s^{-m}\) on a convergent Puiseux chart must have \(m=2\), and \(b\gamma=B_j B_0\). For completeness the center-to-infinity Goursat proof works on this reached graph: the known remote trace is \(\exp(o(|W|))\) on any finite turn, so on a closed sector where the signed incident grows like \(e^{c/r^m}\) it is negligible, as is its finite path integral after the kernel cost \(e^{O(r^{-m/2})}\). The unknown terminal kernel has bound \(Cr^{-m}e^{Cr^{-m/2}\sqrt{u-r}}\) and its integrated norm against the exact incident-modulus weight is \(O(r)\). On a nongrowing ray use \(e^{\epsilon/r^m}\). Thus the maximum of the two signed first traces has growth order precisely \(m\), whereas (1) has order two, on any common nonglancing ray. Their signed leading angular indicators agree, yielding \(b\gamma=B_j B_0\). This is the [measured Schwarz pole estimate](measured-schwarz-pole.md), with a possibly nonnative remote trace of arbitrarily small exponential type.

The logarithmic identity from the candidate graph, on the appropriate growth sectors, equates \(\log F_{j,\sigma}+\log A_\sigma(W-w_0)\) to its signed incident exponent up to an additive constant and an exponentially small remainder. The incident exponent is purely sign-odd. The first even positive-order term on the left, at order three, equals
\[
             \frac{3P}{4 B_j^2 B_0^2}\left(D_1B_0-D_j\gamma\right)s^3.
\]
Here (2) only requires \(W=\gamma s^{-2}(1+o(1))\); all fractional lower corrections from \(u\) up to this order are sign-odd, because \(1/h=Z_j'/(\sigma B_jY')+O(r^6)\). The even term must vanish. Since \(|\gamma|=B_0\) and the \(D_j\) are positive and strictly decreasing, \(j=1\), and hence \(\gamma=B_0\).

## The constant displacement also vanishes

Now compare the reached candidate \(W\) with the true pole \(Y\) using the same first trace \(F_{1,\sigma}\); additive sheet changes of this trace and fixed histories are exponentially negligible. The leading relative estimates imply \(e^{\sigma b(W-Y)}=1+O(r)\) on a growing ray. Taking a continuous logarithm there and using the convergent Puiseux expansion yields \(W-Y=C+O(r)\), with \(e^{bC}=1\). For the corresponding end of (3), uniformly for \(v\) between \(Y-w_0\) and \(W-w_0\),
\[
   \partial_v\log A_\sigma(v)=
       \frac{P Z_1'}{\sigma b Y'}
             -\frac{3P D_1}{4 b^2 B_0^2}s^5+O(r^6).
\]
The first term is sign-odd (its further integer-power expansion is unnecessary). Integrating over the bounded displacement \(W-Y\) and comparing the two zero-graph equalities gives, up to exponentially small errors,
\[
 e^{\sigma b(W-Y)}
        =\frac{A_\sigma(W-w_0)}{A_\sigma(Y-w_0)}.
\]
In the logarithmic expansions on the two signed sectors the constants on the left from the choice of logarithm are opposite: equivalently subtract \(\sigma b C\) first, using \(e^{bC}=1\). The remaining left-hand side and the first derivative term on the right are sign-odd to every order. The even coefficient of \(s^5\) on the right is \(-3P D_1 C/(4b^2 B_0^2)\). Thus \(C=0\).

Finally \(W-Y=O(r)\). If the two graphs were on exactly the same determination in the two variables, the usual Rouché test at an accessible pole would make them the same germ. Here no common-sheet assumption is needed: on the true determination the candidate total at \((Z_1(s),W(s))\) is exponentially small **relative to the growing incident**, since the trace changes have zero order-two type at the finite mark and zero exponential type at infinity, and the remaining kernel histories are subcritical. Equivalently retain the preceding quotient identity with its exponentially small relative error. By (3), \(\log A_\sigma(W-w_0)-\log A_\sigma(Y-w_0)=O(r^3|W-Y|)\). On one growing ray and using \(C=0\), the logarithm of the left side is exactly \(\sigma b(W-Y)\). Thus \(|W-Y|\le C' e^{-c'/r^2}\) on that ray. A nonzero convergent Puiseux germ cannot obey this estimate. This proves equality of the graphs across their chart.
