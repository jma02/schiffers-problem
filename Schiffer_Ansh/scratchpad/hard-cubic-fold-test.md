# A cubic far-field test for the planar hard two-wall alternative

The [quadratic multiplicity estimate](hard-local-two-valued.md) allows at most two nearby realizations per exceptional true component. For a prescribed positive frequency and traveling plane wave, the following third-order test separates all nearby pairs on a given exceptional normal pencil, or in a specified finite-dimensional family satisfying a joint rank test. An explicit radiating example shows why this cannot follow from local Neumann collar identities alone.

## 1. Exact third coefficient without differentiating any moving DtN operator

Fix a smooth planar hard reference and an exceptional component of its wall. Write \(s\) for arclength, \(r\) for outward normal distance, \(\ell\) for curvature with metric \(dr^2+(1+\ell r)^2ds^2\), and \(U=u(s,0)\). Set \(W=\operatorname{Im}(\bar U U')\) and \(h=1/W\) on the exceptional component, zero on the other components. The factors of an arbitrary nonzero real speed multiplier may be restored by homogeneity. On the normal pencil \(r=t h(s)\), an unnormalized Neumann operator is

\[
 N_t v=v_r(s,th)-t h'(1+\ell th)^{-2}v_s(s,th).
\]

Use power-series coefficients without factorials, writing the total field on fixed exterior subsets as \(u_t=u+t^2 v_2+t^3 v_3+O(t^4)\). The first Eulerian derivative vanishes by the [one-wave shape-kernel identity](hard-planar-shape-kernel.md). Set \(A=u_{rr}|_0,B=u_{rrr}|_0,C=u_{rrrr}|_0\). Then with primes denoting arclength derivatives,

\[
 A=(h'/h)U',\qquad B=-3\ell A-2\ell k^2U+\ell'U',
\]

by the Neumann PDE and the exceptional identity. Taylor expansion of \(N_t u\) gives at orders two and three

\[
 R_2=\tfrac12 h^2B+2\ell hh'U'
     =\tfrac12(\ell hh'+\ell' h^2)U'-\ell k^2h^2U,
 \qquad
 R_3=\tfrac16h^3 C-\tfrac12 h^2 h'A'-3\ell^2h^2h'U'.
\]

In particular \(R_2\) is not identically zero: \(U,U'\) are linearly independent over the reals and some \(\ell\ne0\) on a closed component. One outgoing Neumann solve with \(\partial_n v_2=-R_2\) supplies the full cubic boundary load, explicitly

\[
    \partial_n v_3=-R_3-h(v_2)_{rr}|_0+h'(v_2)_s|_0 .
\]

On fixed wall components the loads for both solves are zero. The notation above in the chosen component takes its one-sided physical jets, all determined by the smooth exterior forward problem. No analytic continuation of \(u\) to a fixed *inner* collar for \(t<0\) is needed to justify the Taylor formulas: pull back by a smooth tubular diffeomorphism, differentiate the fixed-domain smooth family and use the chain rule for the trace on the moving boundary. The Eulerian derivatives on the reference exterior are equivalently defined by subtracting the corresponding transport terms from the material derivatives. Standard smooth forward differentiability in the scalar amplitude follows from the smooth coefficient pullback, an outgoing truncation, and boundary regularity. The formulas can also be checked by differentiating along positive \(t\), when the unperturbed field is directly defined on the deformed wall (choose the sign of \(h\) outward).

If the two complex boundary loads \(\partial_n v_2,\partial_n v_3\) are linearly independent over the reals as functions, the pencil's full complex far fields are pairwise distinct near \(t=0\). This is a physically checkable criterion using the reference wave and one auxiliary linear solve. Rellich and uniqueness identify independence of these loads with independence of the corresponding far coefficients \(a,b\). Choose two real receiver functionals detecting that independence (real and imaginary parts at finitely many far angles suffice). For two candidate parameters \(m-q,m+q\), the divided far-field difference has expansion

\[
     {F(m+q)-F(m-q)\over 2q}=2a m+b(3m^2+q^2)+O((|m|+|q|)^3).
\]

Equivalently this expression extends smoothly in \((m,\rho=q^2)\) down to \(\rho=0\), with derivative at zero having columns \(2a,b\). This follows from the integral form of the symmetric difference and evenness in \(q\); locally a smooth even function of \(q\) is smooth in \(q^2\) up to its endpoint. After projection to the two receivers its linearization is invertible. The origin is its isolated zero, and in fact \(\|F(t)-F(s)\|\ge c|t-s|^3\) locally. The cubic exponent cannot be improved uniformly by the Taylor expansion on \((s,t)=(-q,q)\) when this criterion holds.

For a smooth \(p\)-parameter immersed family with one-dimensional linearized kernel, choose \(p-1\) independent receiver coordinates \(y\) of the full pattern. Complete to coordinates \((y,t)\) by the inverse function theorem, with \(t\) the kernel direction at the reference. A pair with equal data must have common \(y\). Apply the same difference to the full remaining output \(F(y,t)\). Its derivative at the origin in variables \((y,m,\rho)\) has columns

\[
 F_{ty_1},\ldots,F_{ty_{p-1}},\ F_{tt},\ F_{ttt}/6.
\]

If these \(p+1\) columns are independent, finitely many receiver coordinates select an invertible matrix and all pairs near the reference are distinguished in this family. For a general chosen parametrization the displayed derivatives include its own accelerations; the simple \(R_2,R_3\) above concern the affine kernel pencil. Independence only of \(F_{tt},F_{ttt}\) with the other family coordinates free would be insufficient: the map \((y,t)\mapsto(y,t^2,yt+t^3)\) has double points at \(y=-t^2\) approaching the origin.

**What worked.** The third output uses the actual second-order radiating field and gives a test for genuine pairwise injectivity on a singular one-parameter pencil, with a cubic conditional stability bound. **What remains.** The independent-column condition has not been proved from the traveling-wave hypothesis on every exceptional component. Infinite-dimensional normal neighborhoods permit transverse motions outside the tested finite family.

## 2. An actual fold for a single cylindrical incident mode

At the same fixed \(k>0\), take instead the regular entire cylindrical incidence \(J_m(kr)e^{im\theta}\) with integer \(m\ge1\). This is physically admissible as a Herglotz superposition but is different from the one prescribed traveling plane wave. For a sound-hard disk of radius \(a\) the only nonzero far angular coefficient is proportional to

\[
  S_m(z)=-\frac{J'_m(z)}{(H_m^{(1)})'(z)}=-\tfrac12(1+e^{-2i\phi_m(z)}),\qquad z=ka,
  \quad \phi_m=\arg(J'_m+iY'_m).
\]

The complex denominator never vanishes on the positive axis by the Bessel Wronskian. Bessel's ODE and the same Wronskian give the *real* phase derivative

\[
 \phi_m'(z)=\frac{2(1-m^2/z^2)}{\pi z[(J_m')^2+(Y_m')^2]}.
\]

It vanishes simply at \(z=m\), changing from negative to positive. Thus arbitrarily small neighborhoods of \(a=m/k\) contain distinct radii of equal \(\phi_m\) and hence exactly the same entire outgoing far field. The wall trace at the exceptional radius is a nonzero constant multiple of \(e^{im\theta}\), yielding \(W\ne0,E=0\), with constant invisible speed. All far observables are functions of the single real phase \(\phi_m\), so every third versus second test along this radial pencil fails, as does every higher-order attempt to separate its two local branches from this datum. This provides a global radiating model of the two-wall phenomenon, including the exact Helmholtz equation, both phases, a strictly convex analytic boundary and the compact exterior condition. A proof of the unrestricted traveling-wave statement must exploit some additional property of that incidence.

For the same disk/radial family, the effect of the incident angular components can be determined completely. Every nonzero incident coefficient of order \(\ell\) measures \(S_{|\ell|}\). A second active absolute angular order removes the fold, since the derivatives of the two phases cannot vanish at the same positive \(z\). Equivalently the known-center disk radius has an injective real differential locally at all positive radii whenever two distinct absolute orders are present. A traveling plane wave has a nonzero zeroth coefficient and hence already obeys this statement via \(\phi'_0(z)>0\). If all active orders have the same value \(m\ge1\), they all share exactly the same folded phase. Thus multimode illumination is the precise missing ingredient for *this* geometry.

As a floating-point check with \(m=1\), I evaluated the 30-term small-argument \(J_0,Y_0\) series and their derivatives, then used \(Z_1=-Z'_0\) and \(Z'_1=Z_0-Z_1/z\). Bisection on the right of one paired \(z_-=0.99\) with \(z_+\approx1.01003344013977\), giving \(S_1\approx-0.12264005298943+0.32802358206717i\) for each radius. The zeroth coefficient, present for a traveling plane wave, instead changes from \(-0.23414170-0.42346117i\) to \(-0.24770878-0.43168176i\). The analytic phase derivative above establishes the exact fold without using numerical coincidence.

**What worked.** Separation of variables makes the apparent two-valued derivative degeneracy an exact full-far-field fold for a closely related wave, and explains explicitly how mode diversity removes it for a single traveling plane wave on a disk. **What remains.** On an arbitrary obstacle a single incident plane wave need not excite decoupled shape channels. No corresponding universal cubic independence has yet been established there.
