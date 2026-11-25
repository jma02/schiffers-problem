# Audit of the complex trace argument for a sound-soft sphere

Write \(t=1/r,\ b=\mu\). On the complex common-zero curve of the physical total field and its reflection suppose

\[
 e^{i(b-1)/t}=t^q A(t,b),\qquad
 e^{-i(b-1)/t}=t^q A^\#(t,b),\qquad q\in\mathbb N ,
\]

with any common overall signs absorbed in \(A\). Here \(A^\#(t,b)=\overline{A(\bar t,\bar b)}\), \(A\) is entire and \(\log^+|A|\le C(1+|t|)(1+|b|)\). The two equations imply \(H=1-t^{2q}AA^\#=0\), \(H(0,b)=1\). An irreducible complex curve \(Z\) obtained from a real wall germ is closed analytic in \(\mathbb C^2\). Indeed the common-zero set is analytic for \(t\ne0\), and near each finite \((0,b_0)\) it is empty because \(H(0,b_0)=1\). Its one-dimensional irreducible components are irreducible components of \(\{H=0\}\). Each is taken with its reduced positive cycle multiplicity. No entire vertical fiber \(b=\mathrm{constant}\) lies in this zero set.

**Conclusion.** The function \(t\) is constant on \(Z\).

## 1. Uniform counting and continuity on slices

Count \(t_j\) in a slice of \(Z\) over \(b\) with local intersection multiplicities. Let \(r_j=1/t_j\). All \(t_j\) are nonzero. The one-variable Jensen inequality applied to \(H(\cdot,b)\) on radius \(2T\), and \(|H(0,b)|=1\), give

\[
 \#\{|t_j|\le T\}\le C(1+T)(1+|b|),\qquad T\ge1 .
\]

Local multiplicities of \(Z\)'s slice are bounded by the zero multiplicities for \(H\). In particular the tails \(\sum_{|t_j|\ge T}|t_j|^{-p}\le C_{p,B}T^{1-p}\) are uniform on \(|b|\le B\) for every \(p>1\), by dyadic summation. For \(S_p(b)=\sum_jr_j^p\), this already gives continuity. Fix \(b_0\), and choose an arbitrarily large \(T\) with no root of \(H(\cdot,b_0)\) on its circle. Nearby slices have no roots on this circle, and the finitely many slice roots of \(Z\) within it move as locally finite analytic cycles by Weierstrass preparation in disjoint neighborhoods of the original roots. The finite power sum is continuous across branching, and the uniform tails are arbitrarily small.

Uniform tails alone would not justify applying the Weierstrass convergence theorem to those cutoffs: the root-free neighborhood of the contour can depend on \(T\). The following argument supplies the missing holomorphy.

## 2. A closed-current proof of holomorphy for all integers \(p\ge4\)

The two-complex-dimensional Jensen estimate and the Poincaré–Lelong formula bound the Euclidean area of \(Z\cap B_L\) by \(O(L^4)\), \(L\ge1\). In detail, the Riesz measure of \(\log|H|\) on \(\mathbb R^4\) is a fixed constant times the area of its zero divisor with multiplicities. Its integrated radial mass up to \(2L\), with weight \(s^{-3}\), is bounded by a constant times \(\sup_{B_{2L}}\log^+|H|-\log|H(0,0)|=O(L^2)\). On \([L,2L]\) the mass is at least the mass in \(B_L\). This gives \(O(L^4)\) there. The reduced closed analytic cycle \(Z\) has no greater area. The integration current has zero boundary even at its singular points. [Lelong, *Intégration sur un ensemble analytique complexe*](https://www.numdam.org/articles/10.24033/bsmf.1488/)

Choose a compactly supported smooth test function \(\psi(b)\). The area formula for projection of a complex curve gives, up to the fixed convention for area forms,

\[
 \int_{\mathbb C} S_p(b)\,d\big(\psi(b)\,db\big)
   =\lim_{T\to\infty}\int_Z \chi(t/T)t^{-p}\,d\big(\psi(b)\,db\big),
\]

where \(\chi\) is smooth, equals one on the closed unit disk and zero outside the disk of radius two. The equality is first the ordinary sheetwise change of variables away from ramification, then dominated convergence by the slice count. Critical values form a null set, since projection is nonconstant on a complex curve. On compact sets of \(b\) the support on \(Z\) stays a positive distance from \(t=0\). One may insert an additional smooth cutoff vanishing near \(t=0\) that equals one on a neighborhood of this support.

Stokes for the closed current moves \(d\) to \(\chi(t/T)t^{-p}\). The term \(d(t^{-p})\wedge db\) vanishes on the complex curve, since its holomorphic dimension is one. On the transitioning annulus \(|d\chi(t/T)|\le C/T\), \(|t^{-p}|\le T^{-p}\), and the area over the support of \(\psi\) is \(O_\psi(T^4)\). The change in the integral therefore tends to zero at rate \(O_\psi(T^{3-p})\) for each integer \(p\ge4\). Thus \(\bar\partial S_p=0\) distributionally, and its continuity identifies it everywhere with an entire function.

## 3. Only the even power sums are necessary

Let \(f_j=(b-1)r_j\). If \(|r_j|\ge1\), the two exponential equations give
\(\exp(|\Im f_j|)\le |t_j|^q\max(|A|,|A^\#|)\le\exp(C(1+|b|))\). These roots number at most \(C(1+|b|)\). For \(|r_j|<1\), use \(|\Im f_j|\le(1+|b|)|r_j|\) and sum the dyadic counting bounds. Hence

\[
 \sum_j|\Im f_j|^{2m}\le C_m(1+|b|)^{2m+1}\qquad(m\ge2).
\]

For any complex \(z\), \(\Re z^{2m}\ge c_m|z|^{2m}-C_m|\Im z|^{2m}\) with \(c_m>0\). Near the real axis the even power has real part at least \(|z|^{2m}/2\), and outside this cone \(|\Im z|\ge c'_m|z|\). Thus the entire \(F_m(b)=(b-1)^{2m}S_{2m}(b)\) has real part bounded below by \(-C_m(1+|b|)^{2m+1}\). Borel–Carathéodory applied to \(-F_m\) on concentric circles, followed by Cauchy's coefficient bound, makes \(F_m\) a polynomial of degree at most \(2m+1\). It has a zero of order at least \(2m\) at \(b=1\). Division shows **each \(S_{2m}\) for \(m\ge2\) is affine**, without estimates on odd moments.

For fixed \(b\) define the meromorphic function

\[
 Q_b(z)=\sum_j\frac{r_j^4}{1-zr_j^2}.
\]

Since \(r_j\to0\) along an infinite fiber and \(\sum |r_j|^4<\infty\), this is normally convergent away from its discrete poles. A common nonzero value \(u=r_j^2\) of multiplicity \(M\) contributes residue \(-Mu\ne0\) at \(z=1/u\). Its Taylor coefficients at zero are \(S_{4+2l}(b)\), all affine. Consequently

\[
 Q_b(z)=(1-b)Q_0(z)+bQ_1(z)
\]

near zero and by meromorphic continuation in \(z\) everywhere. Every pole belongs to the countable fixed union of poles for \(b=0,1\). Hence \(r^2\) maps the connected curve \(Z\) continuously to a countable set and must be constant. So is \(t\).

**What worked.** A global polynomial area estimate compensates for nonproperness at \(t=\infty\). The fourth and higher even moments carry all moving poles with nonzero residues even at multiple roots. No global generator of the prime divisor, finite-degree assumption, or global labeling of branches is needed.

**Potential shortcut that failed.** Holomorphicity of each finite sum near a fixed basepoint, with a neighborhood shrinking with the truncation, does not prove that its infinite limit is holomorphic. The current estimate addresses exactly that problem. Requiring the trace for \(p=2\) would unnecessarily demand additional estimates.
