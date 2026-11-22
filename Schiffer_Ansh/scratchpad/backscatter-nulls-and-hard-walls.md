# The backward hard-wall argument at every backscatter multiplicity

Fix \(k>0\) and a three-dimensional traveling plane wave in direction \(d\). In a complex physical far chart write \(s=d\cdot x,\ q=x-sd\in\mathbb C^2\), and \(R^2=s^2+q\cdot q\). Use the backward branch \(R\sim-s\) at bounded \(q\). The two fields are \(U_\epsilon=e^{i\epsilon ks}+W_\epsilon\), \(\epsilon=\pm1\); \(W_+\) is scattered, \(W_-(x)=\overline{W_+(\bar x)}\), and \(F_\epsilon\) is their signed far amplitude. The ordinary optical theorem gives \(F_\epsilon(d)\ne0\).

In the [arbitrary hard body of revolution theorem](hard-rotational-obstacles-all-rivals.md), **the backscatter assumption can be deleted entirely**. The remaining forward Hessian or forward null-line test is unchanged. For an arbitrary nonsymmetric physical field we also obtain a local measured obstruction: every backward-reaching nonplanar invariant complex hypersurface requires one-sided angular Fourier content of a specific centered column about the incident direction. Reaching the backward chart is an additional premise in applying the obstruction to a general physical rival.

## 1. The Herglotz latitude bridge

For any sign \(\epsilon\) use a real orthonormal basis of \(d^\perp\) and its real unit circle \(e_\theta\). Define
\[
 G_\epsilon(t,q)=\int_0^{2\pi}e^{i\epsilon k\sqrt{1-t^2}\,q\cdot e_\theta}
   F_\epsilon(td+\sqrt{1-t^2}\,e_\theta)\,d\theta .
\]
The compact-source far integral gives an entire ambient extension of \(F_\epsilon\). After angular integration the square root enters evenly, by \(\theta\mapsto\theta+\pi\). Thus \(G_\epsilon\) is entire in \(t,q\), in particular through \(t=\pm1\). The Herglotz field with density \(F_\epsilon\) on the unit sphere is
\[
 {\cal H}_\epsilon(sd+q)=\int_{-1}^1 e^{i\epsilon kst}G_\epsilon(t,q)\,dt .
\]
For bounded real \(q\) and real negative \(s\to-\infty\), repeated integration by parts gives its two endpoint expansions. The coefficients of \(e^{-i\epsilon ks}s^{-j-1}\) are nonzero constants times \(\partial_t^jG_\epsilon(-1,q)\). They are also the backward outgoing polynomials of \(W_\epsilon\), up to nonzero constants. To check the signs and separation, project the Herglotz integral on each round degree \(n\). Its multiplier is \(4\pi(i\epsilon)^n j_n(kR)\), which splits into the two signed spherical Hankel functions. The part with radial phase \(e^{i\epsilon kR}\) has far amplitude \(2\pi F_\epsilon/(i\epsilon k)\), and is therefore exactly \(2\pi W_\epsilon/(i\epsilon k)\) outside an enclosing sphere. The other part has the opposite radial phase and amplitude a nonzero constant times \(F_\epsilon(-\omega)\). Both series converge normally in the large-radius bounded-angle chart, by the compact-source factorial bound on the degree coefficients and the spherical Hankel recurrence. The two signed power expansions in \(1/s\) are separable on the real negative axis: at a putative first different coefficient, two sequences on which \(e^{2iks}\) has opposite signs force both coefficient differences to vanish. This verifies the correspondence at all orders. Both sides are polynomial in \(q\), so it also holds for every fixed complex \(q\).

If every backward polynomial \(M_j(q)\) of \(W_\epsilon\) has its complex gradient tangent to a regular nonconstant analytic plane-curve germ \(\Gamma\subset\mathbb C^2\), then \(\nabla_qG_\epsilon(t,q)\) is tangent to \(\Gamma\) at every complex \(t\), by the Taylor series at \(-1\) and the identity theorem. Write \(f_\epsilon(\xi)=F_\epsilon(d\sqrt{1-\xi\cdot\xi}+\xi)\). Expansion at \(t=1\), using \(\int e_\theta\otimes e_\theta\,d\theta=\pi I\), gives
\[
 \nabla_q\partial_t G_\epsilon(1,q)=2\pi k^2 F_\epsilon(d)(q-c_\epsilon),
 \qquad c_\epsilon=\frac{i\epsilon\,\nabla f_\epsilon(0)}{kF_\epsilon(d)} .
\]
Consequently \(\Gamma\) lies on an affine complex line \(L\) through \(c_\epsilon\). A radial vector field about \(c_\epsilon\) has straight integral curves away from its center. All polynomial tangencies then hold on the entire line by polynomial identity. No derivative or value at the backward pole was assumed nonzero.

**What worked.** The incoming stationary endpoint of the latitude integral has been separated from its outgoing endpoint. The latter's entire jet continues the gradient constraint from backscatter to the nonvanishing forward amplitude.

## 2. Simple backward zero on a true body of revolution

For clarity this particular case admits a short proof. The true meridian plane \(P=\operatorname{span}(a,d)\) is a reflection plane (in coordinates with origin on the true axis). Suppose \(F_\epsilon(-d)=0\) but its first angular gradient there is nonzero. The first nonconstant backward polynomial is \(M_1(q)=\ell\cdot q+c\) with \(\ell\ne0\) in the complex span of the real meridional transverse direction \(e_1\in P\). This follows directly from the compact far expansion: the quadratic radial phase term was proportional to \(F_\epsilon(-d)\), and reflection kills the other transverse first derivative. Hence the terminal line is parallel to \(e_1\). Section 1 places it through \(c_\epsilon\), which is also in \(\mathbb C e_1\) by the forward reflection symmetry. Its cylinder \(\mathbb C_s\times L\) is exactly the complexified physical meridian \(P\). Both physical gradients preserve this plane, so the incident-dominant flow from its backward terminal values gives \(P\) itself. Thus the hypothesized nonplanar component cannot reach that backward sector.

The same conclusion in this simple-null case can be seen without the Herglotz bridge. Write the line as \(q_2=b\). Its polynomial Neumann condition makes the opposite scattered field Neumann on the complex plane \(q_2=b\) by convergence at backward infinity. Analytic Cauchy uniqueness for the noncharacteristic plane gives the corresponding reflection symmetry locally. Together with reflection in \(q_2=0\) this makes translation by \(2be_2\) preserve the scattered germ. The identities continue to the full large backward cone: at fixed large negative real \(s\) they are analytic on the expanding bounded-angle disk \(|q|<c|s|\), and bounded complex translations cost only a fixed reduction of that disk. Comparing far coefficients there forces \((e^{2i\epsilon kb\omega_2}-1)F_\epsilon(\omega)=0\) on a real open set. Nontrivial far scattering implies \(b=0\).

## 3. Promote a nonisotropic terminal line to an exact plane

In a backward-dominant sector choose the sign \(\sigma\) for which \(E=e^{-2i\sigma ks}\) tends to zero exponentially on the ray. The terminal straightening from [the original backward flow, Experiment 2](hard-oblique-spheroid-frobenius.md) does not use backscatter. The dominant gradient carries bounded terminal labels \(q_\infty\) to \(q=q_\infty+O(E/s)\), with this estimate on compact label sets and their fixed derivatives. A local ordinary sheet of the invariant component is the image of one nonconstant transverse curve germ \(\Gamma\). Tangency of the opposite gradient forces all its backward polynomial gradients to be tangent to \(\Gamma\): after the straightening, replacing \(q\) by \(q_\infty\) and its Jacobian by the identity costs only exponentially small errors. Multiply by the common radial phase, compare powers of \(1/s\), and use that the opposite incident field has no transverse derivative. This argument does not divide by the first backward far coefficient. By Section 1 the germ is a line \(L\).

Write the two exact fields on bounded complex transverse sets as
\[
 U_\sigma=e^{i\sigma ks}+e^{-i\sigma ks}A(s,q),\qquad
 U_{-\sigma}=e^{-i\sigma ks}+e^{i\sigma ks}B(s,q).
\]
Both \(A,B\) have convergent expansions in powers \(s^{-j-1}\) with polynomial coefficients. Let \(M(q)\) be the first nonzero polynomial of \(B\), at order \(s^{-j-1}\). Such an index exists since the scattered field is nonzero. The equation \(B_{ss}+2i\sigma k B_s+\Delta_q B=0\) implies \(\Delta_qM=0\).

Suppose \(L\) is nonisotropic. Choose affine complex orthonormal tangential and normal coordinates \(y,n\) in the transverse plane with \(L=\{n=0\}\); the ambient Laplacian remains \(\partial_y^2+\partial_n^2\). Every coefficient of \(B_n(s,y,0)\) is zero, hence this derivative vanishes exactly. The trace \(m(y)=M(y,0)\) is a nonzero polynomial: zero trace and normal trace of the harmonic polynomial on this noncharacteristic line would force \(M=0\).

If \(A_n(s,y,0)\) also vanishes identically then the exact plane is preserved by the dominant gradient, and its terminal flow gives just this plane. Otherwise let \(s^{-\ell-1}P(y)\) be its first nonzero polynomial term. Write the transported wall as \(n=g(s,y)\) near any fixed regular terminal subarc. Its asymptotics on a compact subarc are
\[
 g=C E s^{-\ell-1}(P+O(1/s)),\quad
 g_y=C E s^{-\ell-1}(P'+O(1/s)),\quad
 g_s=C E s^{-\ell-1}(-2i\sigma k P+O(1/s)),
 \qquad C=(2k^2)^{-1}.
\]
Indeed along the dominant characteristic the normal slope is \(E A_n/(i\sigma k+O(E/s))\). The actual transverse arguments differ from the terminal ones by \(O(E/s)\), exponentially smaller than any finite inverse power. Integration from infinity along the ray gives the leading \(1/(-2i\sigma k)\) factor and a relative additive \(O(1/s)\) coefficient error, uniformly on the subarc. Cauchy estimates allow differentiation in the terminal label and inversion of its tangential coordinate map, which is the identity plus \(O(E/s)\). The dominant tangency equation gives the last derivative estimate.

Apply the opposite wall condition \( (U_{-\sigma})_n=g_s(U_{-\sigma})_s+g_y(U_{-\sigma})_y\). Its normalized normal derivative expands as \(s^{-j-1}M_{nn}(y,0)g\) to leading order, since \(B_n(s,y,0)=0\) exactly. Taking the coefficient of \(CE s^{-j-\ell-2}\) yields
\[
      M_{nn}(y,0)P(y)-m'(y)P'(y)-2k^2 m(y)P(y)=0 .
\]
Harmonicity gives \(M_{nn}(y,0)=-m''(y)\). The nondifferentiated term \(2k^2mP\) has degree strictly higher than both derivative products, impossible for nonzero polynomials \(m,P\). Therefore the dominant field also preserves the original plane. This proves exact planarity for *every* backward nonisotropic terminal line in a general compact-source column.

**What worked.** The first exponentially small displacement of the wall has a polynomial coefficient. Its forced \(2k^2mP\) cannot be canceled by tangential derivatives of lower degree. This replaces the opposite-flow contraction that had required a nonzero value of \(F(-d)\).

## 4. Isotropic lines, angular handedness and an arbitrary nonsymmetric column

Suppose \(L=c_\epsilon+\mathbb C l\) is isotropic for the opposite sign \(\epsilon=-\sigma\), with \(l=e_1\pm i e_2\) in a real orthonormal transverse frame. Since its complex normal is also \(l\), tangency says that \(G_\epsilon(t,q)\) is constant along the line. Differentiating there at \(c_\epsilon\) to every order \(j\ge1\) gives, for every real \(|t|<1\),
\[
 \int_0^{2\pi} e^{\pm i j\theta}\,
      e^{i\epsilon k c_\epsilon\cdot\omega_\perp}
           F_\epsilon(td+\sqrt{1-t^2}e_\theta)\,d\theta=0 .
\]
Thus the measured centered column has no angular Fourier modes of one sign about \(d\) anywhere on the real sphere. This is an individual-frequency optical restriction for every compact nonsymmetric physical scatterer. Either sign's column is determined by the measured one via conjugacy, which interchanges handedness. If both handednesses occur, no nonplanar invariant surface can reach the backward chart by Section 3. This is a backward local exclusion; access of a rival wall to such a chart requires a separate global continuation argument.

For a true body of revolution at nonaxial incidence, the true meridian reflection preserves \(F_\epsilon\) and fixes the complex center \(c_\epsilon\). The centered far field is even in the meridian azimuth about \(d\). One-sided spectrum therefore makes it zonal. Translating \(W_\epsilon\) by the bounded complex \(c_\epsilon\) in a far chart gives exactly that centered amplitude, hence the translated scattered germ is rotational about \(d\). This follows by the spherical outgoing/incoming expansion at infinity or analytic continuation of the compact Green kernel through the bounded translation, followed by uniqueness of the normalized expansion. Its backward coefficients are consequently polynomials in \((q-c_\epsilon)\cdot(q-c_\epsilon)\). In particular the first nonzero harmonic polynomial \(M\) of Section 3 is a **nonzero constant**: a rotational polynomial in two variables is a polynomial in the squared radius, whose positive powers have nonzero Laplacian of distinct degrees.

In null coordinates \(z,w\) with \(L=\{w=0\}\) and \((\nabla U)^w=2U_z,\ (\nabla U)^z=2U_w\), the opposite tangency is \(2B_z(s,z,0)=0\). If the dominant field's \(2A_z(s,z,0)\) has a first nonzero coefficient \(P\), the same terminal integration gives the graph \(w=g(s,z)=C E s^{-\ell-1}(P+O(1/s))\). In the opposite graph equation \(2(U_{-\sigma})_z=g_s(U_{-\sigma})_s+2g_z(U_{-\sigma})_w\), both transverse terms have zero leading coefficient because \(M\) is constant; the longitudinal one leaves \(2k^2MP=0\). This contradiction again gives exact planarity. The argument also applies to any nonsymmetric column in which \(M\) happens to be constant.

**Conclusion.** Every backward-reaching invariant component of a true three-dimensional hard body of revolution at nonaxial incidence is planar, for every \(k>0\), including backscatter zeros of arbitrary multiplicity. In the unrestricted-rival path theorem retain just the real forward null-ruling test (in particular its nonscalar-Hessian sufficient condition). A general compact nonsymmetric scatterer has the same backward planarity conclusion whenever its optically centered opposite far column has azimuthal Fourier content of both signs about the incident direction. For a completely arbitrary nonsymmetric obstacle the argument still needs a way to transport its putative competing wall to the far chart; the local optical condition alone does not prove such transport.
