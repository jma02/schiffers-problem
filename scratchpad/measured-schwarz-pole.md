# A characteristic trace determines the principal part of an accessible wall pole

This is a local criterion for a single prescribed traveling wave, \(k>0\), in two-dimensional Dirichlet scattering. It applies, for instance, at the direct endpoint of the [quadratic oval's measured segment](even-dimensional-wall-monodromy.md). Let \(c\) be a boundary point of a compact set \(C\) outside which the scattered field has a single-valued real continuation. Let \(H\) be an open half-plane bounded by a support line through \(c\), disjoint from \(C\). Assume \(C\) admits shrinking smooth enclosing neighborhoods with connected exterior, as does a convex carrier. Both the outgoing and conjugate incoming scattered fields have native complex determinations \(V^\pm(z,w)\) on \(H\times\bar H\) in the independent characteristic coordinates \(z,w\), where \(\bar H=\{\bar z:z\in H\}\). Indeed on each product of strictly inset half-planes use a Green representation on an enclosing contour disjoint from those half-planes, taking the kernel branch fixed from physical points. These representations agree on overlaps by uniqueness. Compact portions of the product require just one such contour. Rellich determines both determinations from the complex far field and the prescribed plane wave.

Suppose the two totals vanish on the **native** complexified wall graph \(w=S(z)\) on a sector at \(c\) in \(H\). Let \(S\) have a convergent Laurent or Puiseux expansion with a pole there, of order \(m>0\), so \(S(c+r e^{i\theta})=\alpha e^{-im\theta}r^{-m}(1+o(1))\) in the chosen determination, \(\alpha\ne0\). Work on an open angular interval where \(S(z)\) goes to infinity inside a closed angular subsector of \(\bar H\). These access hypotheses concern the branch reached by continuation from the physical far exterior. Put \(d_c=d_1+i d_2\) and \(I^\pm(z,w)=\exp(\pm ik(\bar d_c z+d_c w)/2)\).

Fix any \(w_0\in\bar H\). On each ray of the interval where the indicated sign has positive incident growth,
\[
       V^\pm(c+r e^{i\theta},w_0)
            =-I^\pm(c+r e^{i\theta},S(c+r e^{i\theta}))(1+O(r)).
\]
The constants need only be uniform on closed subintervals where the growth is strictly positive. Consequently the exact same column cannot support two such native graph germs on the same angular interval with different principal parts. Their constant terms may differ only by an integer multiple of \(4\pi/(k d_c)\).

## The characteristic integral

Write \(z=z(r)=c+r e^{i\theta}\), \(z_0=z(r_0)\), \(g(r)=V^\pm(z(r),w_0)\), and \(B(w)=V^\pm(z_0,w)\). Use the regular kernel \(J(v)=\sum_{j\ge0}(-k^2v/4)^j/(j!)^2\). The characteristic equation \(V_{zw}=-(k^2/4)V\) gives
\[
\begin{split}
 V(z,w)={}&g(r)+B(w)-V(z_0,w_0)J((z-z_0)(w-w_0))\\
 &+\int_{z_0}^z V(x,w_0)(w-w_0)J'((z-x)(w-w_0))\,dx\\
 &+\int_{w_0}^w B(y)(z-z_0)J'((z-z_0)(w-y))\,dy .
\end{split}
\]
One proof integrates the two side derivatives against \(J\) along the rectangle and then integrates by parts on each side. The result has the stated characteristic equation and side traces, which determine it by Volterra iteration.

At \(w=S(z)\) the left side is \(-I^\pm(z,S(z))\). Besides \(g\) and its one-dimensional integral along \(z(r)\), the other terms on the right have absolute value at most \(\exp(C(1+r^{-m/2}))\). For the side \(B\), use a fixed compact contour with positive clearance from \(z_0,w_0\) and from the straight paths to the remote points \(S(z)\). The Hankel kernel at fixed \(z_0\) and its first source derivatives are bounded by a polynomial times \(\exp(C\sqrt{1+|y|})\) there. Its logarithmic branch is fixed in the half-planes. The absolute \(J,J'\) series satisfy the same square-root exponential bound in their argument. These facts also bound the other finite side terms and the path lengths, with constants allowed to depend on \(r_0\).

The integral against \(g(t)\), \(r\le t\le r_0\), has kernel bounded by
\[
            C r^{-m}\exp(Cr^{-m/2}\sqrt{t-r}) .
\]
Set \(b=\mp(k/2)\Im(d_c\alpha e^{-im\theta})>0\), and use the exact positive weight \(\omega(r)=|I^\pm(z(r),S(z(r)))|\). The convergent expansion gives \((\log\omega)'=-m b r^{-m-1}(1+o(1))\). For \(r\le t\le2r\), \(\omega(t)/\omega(r)\le\exp(-c_1(t-r)/r^{m+1})\). The weighted kernel integral over this part is \(O(r)\) by the substitution \(t-r=r^{m+1}v\), giving an integrable majorant \(\exp(C\sqrt{r v}-c_1v)\). For \(2r\le t\le r_0\) the weight ratio is at most \(\exp(-c_2/r^m)\) after shrinking \(r_0\), which dominates the kernel bound there. The whole weighted integral thus has norm \(O(r)\). The constants in this kernel bound are uniform under reducing \(r_0\) because the only far side endpoint in the kernel is \(S(z(r))\).

Choose \(r_0\) small enough for the uniform weighted integral norm to be less than \(1/2\). The side terms divided by \(\omega\) are bounded and are \(o(r)\) as \(r\downarrow0\). On any truncated interval \([\delta,r_0]\) take the supremum of \(|g|/\omega\) in the integral identity. The contraction bound supplies a constant independent of \(\delta\). Substituting this uniform bound back into the identity gives \(g=-I^\pm+O(r\omega)\), as claimed. If the signed leading indicator is negative or zero, an upper bound suffices: use the weight \(\exp(q/r^m)\) for any \(q>0\). The same contraction estimate gives \(\limsup r^m\log^+|g|\le0\). Taking both signs, the largest indicator on a nonglancing ray is \((k/2)|\Im(d_c\alpha e^{-im\theta})|\).

## Comparing two candidate poles from the same data

For each candidate, a nonglancing ray has a positive indicator for one of the two signs. The power \(m\) follows from the growth order of \(\max(|V^+|,|V^-|)\). The signed indicators then give the entire real function \(\Im(d_c\alpha e^{-im\theta})\) on the shared angular interval. Its values on any open subinterval determine the complex coefficient \(\alpha\). Hence two candidate poles have the same \(m,\alpha\); choose a ray where the same sign grows for both. The proved relative estimate implies \(\exp(\pm ikd_c(S_1-S_2)/2)=1+O(r)\) there. A continuous logarithm on this tail now puts \(S_1-S_2\) within \(O(r)\) of one fixed integer multiple of \(4\pi/(kd_c)\). The convergent Puiseux expansions therefore agree in all negative powers and have the stated constant-term ambiguity. This comparison is also valid in a regular analytic ray parametrization \(z=c+v r+O(r^2)\), \(v\ne0\), by the same bounds on \(z(t)-z(r)\) and \(z'(r)\).

In fact **two such germs with the same constant term coincide identically**. On the growing ray evaluate the characteristic identity at \(w=S(z)+s\) for \(|s|\le L\), with \(L\) any fixed constant. The estimates for the kernel and both finite side terms hold uniformly there. The previously obtained bound on \(|g|/\omega\) therefore gives \(V^\pm(z,S(z)+s)=g(r)+O(r\omega(r))\). For the signed total \(U^\pm=I^\pm+V^\pm\) this implies
\[
   \frac{U^\pm(z,S(z)+s)}{I^\pm(z,S(z))}
        = e^{\pm ik d_c s/2}-1+O(r),
\]
uniformly on that disk. Take a small fixed circle about zero containing no other zero of the limiting exponential minus one. By Rouché's theorem the exact total has precisely one zero inside, counted with multiplicity. Since \(s=0\) is already a zero, a second germ with \(S_2(z)-S(z)\to0\) agrees with it on the ray and thus throughout the germ. In particular the accessible wall germs at the given pole, when nonempty, admit distinct integer labels relative to any one of them by their constant shifts. All the higher Puiseux coefficients are fixed once one such constant is fixed.

## The two signed growth sectors eliminate every nonzero integer shift

If \(m>1\), the exact single column determines **the whole accessible Puiseux wall germ**, including its constant term. There is at most one such germ on a shared determination and access sector. For any \(m>0\) the same result holds whenever the accessible sector in \(z\) contains two rays on which \(\Im(d_c\alpha e^{-im\theta})\) has opposite signs. The extra information is a higher-order term of the scattered field, with opposite coefficients for the two signs. Both fields are obtained from the single measured column by real-space conjugation.

Here the sector in \(z\) can be enlarged to the whole outward half-plane of the support line, after restricting the radius near the endpoint. Indeed the convergent Puiseux series for either wall graph continues there on its fixed determination, with \(|S(z)|\to\infty\) uniformly on closed angular subintervals. In the second coordinate use the exterior of a fixed large disk containing \(C\), allowing its argument to turn continuously from the initial access. The native layer continues on this log cover, jointly with \(z\) in \(H\): on each compact path choose a thin enclosing contour keeping positive clearance from \(z\), and use continued logarithms for \(w\) outside the disk. Branches on different compact sets agree by continuation from the initial determination. This continues the zero identity on the graph along angular rotations in \(z\) and its Puiseux companion in \(w\). Two candidates already shown to differ by a bounded shift on their original sector have bounded difference on the enlarged sector by their convergent series. Thus they use the same far-end log branch for bounded shifts in \(w\).

The characteristic formula with fixed anchor \(w_0\) continues on these branches by taking its integration path for \(y\) from \(w_0\) out along the original half-plane, then around outside the large disk and out to \(S(z)+s\). Such paths have length \(O(1+|S(z)|)\), bounded winding and bounded arguments on each fixed angular interval, and can use one common source contour for the side trace at the fixed \(z_0\). Thus the bound \(\exp(C(1+r^{-m/2}))\) on the finite side terms is unchanged. The \(z\)-integral kernel is entire in \(w\) and independent of those path choices. This verifies the earlier estimates on each enlarged growing subsector, with any fixed bounded complex shift \(s\). In particular when \(m>1\), the outward angular interval has length \(\pi\) and the phase \(m\theta\) sweeps more than \(\pi\), guaranteeing both signs.

Take the coordinate origin at \(c\), suppressing the known constant incident phase. For a sign \(\sigma=\pm1\) put \(a=\sigma ik\bar d_c/2,\ b=\sigma ikd_c/2\), so \(ab=-k^2/4\). On a closed subsector with this sign growing define
\[
             P(z,s)=-e^{-az-bS(z)}V^\sigma(z,S(z)+s),\qquad
             T(z)=1/S'(z).
\]
The wall gives \(P(z,0)=1\). For \(j=1,2\) and bounded \(s\) the differentiated characteristic integral gives
\[
              |\partial_s^j P(z,s)|=O(r^{j(m+1)}).
\]
In detail the first derivative of the kernel \((w-w_0)J'((z-x)(w-w_0))\) is \(abJ((z-x)(w-w_0))\), by the differential equation of its series. Its second derivative is \(ab(z-x)J'((z-x)(w-w_0))\). The finite side terms and their derivatives stay negligible by Cauchy's estimate on a slightly larger \(s\)-disk. The integral against \(|g(t)|/\omega(r)\) is now bounded by a constant times the integral of
\[
        (t-r)^{j-1}\exp(Cr^{-m/2}\sqrt{t-r})\,{\omega(t)\over\omega(r)} .
\]
The substitution and far-tail estimate above give \(O(r^{j(m+1)})\). Uniformity in a slightly wider growing angular sector permits a \(z\)-derivative at fixed \(s\), costing \(O(1/r)\) by Cauchy's estimate.

Changing variables in the Helmholtz equation gives the exact identity
\[
       P_s=aT P+b^{-1}P_{ss}-(T/b)(P_{zs}+aP_s).
\]
Write \(P_1(z)=P_s(z,0)\). Since \(T=O(r^{m+1})\), the derivative bounds first give \(P_1=aT+O(r^{2m+1})\). Differentiate this uniform holomorphic estimate on a smaller subsector to find \(P_1'=aT'+O(r^{2m})\). Substituting back yields
\[
             P_1=aT-(a/b)TT'+o(r^{2m+1}).
\]
Indeed the two error scales are \(O(r^{2m+2})\) and \(O(r^{3m+1})\). Taylor's formula in the bounded \(s\)-disk therefore gives \(P(z,s)=1+s[aT-(a/b)TT']+o(r^{2m+1})\).

Suppose a second Puiseux wall graph is \(S+\Delta\), where \(\Delta\to D\) and \(e^{bD}=1\). Its zero gives \(e^{b\Delta}=P(z,\Delta)\). Taking the logarithm near one first gives \(\Delta-D=O(T)\). The squared error is \(O(r^{2m+2})\). Substitution into the preceding formula now gives
\[
        \Delta-D-(a/b)D T=-(a/b^2)D\, TT'+o(r^{2m+1}).
\]
In particular the quotient on the left divided by \(TT'\) has limit \(-(a/b^2)D\): the leading coefficient of \(TT'\) is nonzero at power \(2m+1\). That quotient is a meromorphic Puiseux germ independent of the sign since \(a/b=\bar d_c/d_c\). A finite limit of a convergent Puiseux germ is the same throughout the enlarged angular interval. On a growing subsector for the other sign the very same quotient has the opposite limit. Hence \(D=0\), and the simple-zero argument above gives \(\Delta=0\). For the [quadratic oval](quadratic-oval-endpoint-growth.md), its exposed pole has order two. Thus even a rival from outside the quadratic family cannot have a different accessible Puiseux wall germ there.
