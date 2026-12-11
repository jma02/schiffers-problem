# A one-sided rational covering test with a pole at the center

Suppose a connected planar sound-soft solid has a rational exterior parametrization \(f\), regular and univalent on the closed exterior of the unit circle with simple pole at infinity, and \(f(0)\) finite. Give the same exterior hypotheses to another rational parametrization \(g\), except that \(g\) has a pole of order \(m\ge2\) at zero. At a prescribed \(k>0\) and traveling direction, equality of the complex far fields forces
\[
            f=g\circ h,\qquad \deg h\ge2,\qquad
            h(\infty)=\infty,\quad h'( \infty)\ne0,                    \tag{1}
\]
where \(h\) is rational and regular and univalent on the closed unit exterior (with its simple pole at infinity in the sphere convention). Moreover
\[
               h(0)=1/\bar p
           \quad\text{for some nonzero finite pole }p\text{ of }g.      \tag{2}
\]
Thus an indecomposable \(f\), for example one of prime degree, cannot match such a \(g\). The same exclusion holds if the degree of \(g\) does not strictly divide that of \(f\). No assumption of nesting is made.

## The stabilizer inclusion

Use the [rational continuation and growth argument](rational-no-centered-pole.md), with \(A(t)=g(1/t)\), \(B(v)=g^\#(v)\). We check what survives when zero is a pole of \(g\). In the continuation proof delete all poles of \(A\) or \(B\) as before. They may now coincide. The diagonal formula, the two spaces of model germs with an entire characteristic trace, and the simultaneous loop decomposition still apply. These use the coefficients on compact paths missing all poles and the physical interior or exterior traces on those paths. They do not use disjointness of the deleted sets.

At every nonzero finite pole of \(B\) the bound \(C\exp(C\sqrt{|W|})\) after any access persists, since \(A\) is finite there. At the pole \(v=0\) of order \(m\), the inverse on a far ray has \(v\asymp |W|^{-1/m}\) in modulus. The length traveled by \(A(v)\) on a terminal branch is now \(O(1+|W|^{1/m})\), and that of \(B(v)\) is \(O(1+|W|)\). For a model with entire horizontal trace, the ordered primitives in the continuation proof give the bound
\[
                         C\exp(C|W|^{(1+1/m)/2}).
\]
Indeed the \(n\) integrated kernels cost at most \((C(1+|W|)^{1+1/m})^n/(n!)^2\), and the initial entire derivative costs at most \(C\exp(C(1+|W|^{1/(2m)}))\) on the spatial paths used. For a model with entire vertical trace the rectangular bound is unchanged since the terminal first coordinate stays fixed. For a direct approach through the parameter interior the native horizontal derivative on the spatial paths costs \(C\exp(C(1+|W|^{1/m}))\), from the incident plane and compact-boundary layer in \(A\). The terminal \(A\)-path has bounded argument variation by the Puiseux expansion. Use the ordered contour following that path and returning along it to a fixed exterior chart, so no straight segment through the physical obstacle is needed. Since \(1/m\le(1+1/m)/2\), this gives the same upper bound. The loop comparison therefore proves strictly sublinear logarithmic growth on **all finite-pole inverse ends** of \(g^\#\), for every access.

Take the common physical germ at a far point and any loop of the punctured \(W\)-plane fixing the distinguished root of \(f^\#\). On the terminal ray of maximal incident growth the \(f\) continuation still grows as \(e^{k|W|/2+O(1)}\). The corresponding \(g^\#\) root cannot lead to a finite pole by the preceding estimate. Thus every loop fixing the distinguished \(f^\#\) root fixes the distinguished \(g^\#\) root. We need no statement about growth on the other loops returning to \(g^\#\)'s distinguished root.

Matching endpoints of lifted paths gives a covering map from the \(f^\#\) parameter surface to the \(g^\#\) parameter surface over the common punctured base. It is well defined by the stabilizer inclusion and onto by connectedness. Its isolated punctures extend by compactness and finiteness of the target fibers. Conjugating gives \(f=g\circ h\) with \(h\) rational, sending the distinguished pole to infinity with local degree one. Exterior injectivity and regularity of \(f\) imply those of \(h\).

## The reflected-pole condition

Finiteness of \(f(0)\) implies \(h(0)\) is finite and is not a pole of \(g\), in particular \(h(0)\ne0\). Suppose it also misses every reciprocal conjugate of a pole of \(g\). Then the horizontal parameter path for the \(g\)-field can reach \(h(0)\) through regular coefficients of its characteristic equation. We explain how to retain the branch tied to the physical \(f\)-wall.

Choose a radial path \(t=re^{i\theta}\) from some large \(r_0\) to 0 missing, apart from its terminal 0, all poles of \(f,h\) and all preimages by \(h\) of zero, poles of \(g\), and reciprocal conjugate poles of \(g\). All these lists are finite. At \(t_0=r_0 e^{i\theta}\) and \(v_0=\bar t_0\) the physical products agree as germs in the \(f\)-coordinates, since
\[
              Z=f(t)=g(h(t)),\qquad W=f^\#(v)=g^\#(h^\#(v)).
\]
Continue the horizontal trace at fixed \(v_0\) along this full \(t\)-path using the \(g\)-germ. The parameter \(1/h(t)\) avoids the poles of \(A,B\) by construction, including at the terminal point by assumption. Sections 1 and 2 of the rational continuation argument therefore give a holomorphic horizontal trace on the path and a full terminal disk. Until the unit rim is reached this is the \(f\)-field in its native exterior product, by uniqueness of continuation.

Use the vertical edge at \(t_0\) from the \(f\)-field, along the conjugate radial line from \(v_0\) inward to \(e^{-i\theta}\) and then out to infinity. Analyticity at the initial wall crossing supplies the small extension at the rim as in the [two-track proof](two-pole-track-rigidity.md). Equivalently the inward and outward vertical edges can use an arbitrarily short inward detour within the exterior collar, starting the zero identity there by the local analytic crossing germ. Rectangular integration from these edges agrees with the physical solution on the initial exterior product. In particular its trace vanishes at
\[
                        v=e^{-i\theta}r,\qquad t=1/v,\qquad r\ge1
\]
by analytic continuation from the true \(f\)-rim.

Subtract the incident plane before rectangular integration. The horizontal edge of the difference is bounded on the chosen compact path and a terminal disk, since \(f(0)\) is finite. The vertical edge at \(t_0\) grows only as \(C\exp(C\sqrt{|W|})\). The same bound holds on the rectangle by the factorial series in the two physical path lengths, of orders \(O(1)\) and \(O(1+|W|)\) respectively. At large modulus rotate \(v\) through bounded arguments to make the incident term grow as \(e^{k|W|/2+O(1)}\), retaining \(t=1/v\) in the terminal disk. This contradicts the zero identity and proves (2).

If \(h\) is affine, put the two candidates in the common parameter of \(g\). The \(g\)-circle has center zero and the other circle has center \(h(0)\ne0\), with finite value of \(g\) there. The horizontal test just given can use the straight \(g\)-parameter segment ending at \(h(0)\) even when (2) holds. For clarity, until entering the \(g\)-disk the trace is the native horizontal trace and is regular at every **exterior** point, including reciprocal conjugate poles on this sheet. Choose a ray from \(h(0)\) directed away from 0 and use it from infinity to that center. Since \(|h(0)|>1\) by (2), the ray stays strictly outside the \(g\)-disk. It is the image under \(h\) of a radial \(t\)-path. Thus the same horizontal extension and contradiction apply. This proves \(\deg h\ge2\) in (1).

**Limit.** The growth exponent at the centered pole becomes 1 at \(m=1\). The stabilizer inclusion does not follow from the displayed estimate at that endpoint. The argument also leaves possible nontrivial factorizations obeying (2) when \(m\ge2\).
