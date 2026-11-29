# Finite complex-source beam arrays cannot produce a sound-soft wall in odd dimension

Let \(n\ge3\) be odd and \(k>0\). The full far field of a nonempty bounded sound-soft obstacle with \(C^2\) boundary and connected exterior, illuminated by \(e^{ikd\cdot x}\), cannot equal
\[
  \sum_{j=1}^m e^{-ik\omega\cdot p_j} Q_j(\omega),\qquad
  p_j\in\mathbb C^n,\quad Q_j\in\mathbb C[\omega_1,\ldots,\omega_n].
\]
The centers need not come in conjugate pairs. Thus two exact Dirichlet walls cannot be manufactured by fitting either one to a finite sum of complex-source beams, even with arbitrary finite-order derivatives. The proof extends the [real-point argument](finite-point-source-exclusion.md). An unpaired complex source requires a separate treatment because it contributes a singularity to only one of the two radiation conditions.

## Complex fields on a finite cover

Write \(x=(y,t)\) with \(t=d\cdot x\), and \(p=(s_p,\tau_p)\). Every dot in complex coordinates is bilinear. The outgoing kernel at a complex center uses \(r_p^2=(x-p)\cdot(x-p)\) and the branch \(r_p=|x|-\widehat x\cdot p+O(1/|x|)\) near real infinity. Its derivatives produce all exponential-polynomial far fields in the statement, up to the fixed dimensional normalization. Combine repeated sites and reduce their differential operators modulo the Helmholtz equation by harmonic decomposition. At each nonzero site the summand has the form
\[
 M_p^\epsilon(x)=\sum_{\ell=0}^{L} P_\ell(x-p)
     (r_p^{-1}\partial_{r_p})^\ell\Phi^\epsilon(r_p),
 \qquad P_L\ne0 ,
\]
where the \(P_\ell\) are homogeneous harmonic. This identity follows by contracting radial derivatives against a trace-free tensor. Each field \(U^\epsilon=e^{\epsilon ikt}+\sum_p M_p^\epsilon\), for \(\epsilon=+,-\), uses its outgoing or incoming kernel respectively. For the incoming field conjugate both the centers and the coefficients. The two real germs near infinity are complex conjugates. The case of an empty configuration follows from the nonvanishing incident trace.

Let \(S\) be the union of the two supports and \(a=(n-1)/2\). On either square-root sheet
\[
 (r^{-1}\partial_r)^\ell\Phi^\epsilon(r)
 =C_{\ell,\epsilon}e^{\epsilon ikr}r^{-a-\ell}(1+O(1/r))
 \quad (|r|\to\infty),\qquad
 =B_{\ell,\epsilon}r^{2-n-2\ell}(1+O(r))\quad(r\to0).
\]
The constants are nonzero. The uniform large-\(r\) estimate follows from the finite polynomial in \(1/r\) in the half-integer Hankel formula. [NIST DLMF, equations 10.49.6–7](https://dlmf.nist.gov/10.49.i)

Choose a real unit \(e\in d^\perp\) such that for both \(\sigma=\pm1\)

- the numbers \(\tau_p-\sigma i e\cdot s_p\), \(p\in S\), are pairwise distinct
- \(P_L(e,\sigma i)\ne0\) for every highest polynomial in either field.

For the first property, an affine linear form vanishing throughout the real transverse unit sphere has zero constant and linear parts. For the second, the real sphere is a uniqueness set on its connected complex quadric. Vanishing throughout one of these slices would extend by homogeneity to an open part of the complex null cone. Divisibility by its irreducible quadratic form contradicts harmonic decomposition. There are only finitely many proper real analytic exceptional sets on a sphere of positive dimension.

Suppose there were a physical wall. Near a maximizer of \(t\) its transverse projection contains an open set, with the wall given by a \(C^2\) graph. The real characteristic \((x-p)\cdot(x-p)=0\) for \(p=b+ic\) with \(c\ne0\) is the sphere \(|x-b|=|c|\) in \((x-b)\cdot c=0\). For a real center it is one point. Their finite union has real codimension at least two, so choose a smaller graph patch avoiding them. Rellich uniqueness identifies the outgoing field outside a large ball. Continue this germ through the connected physical exterior to the patch, along a path avoiding the real characteristics, and continue its conjugate along the same path. Such paths exist by perturbing polygonal paths off the finitely many codimension-two submanifolds. Both fields vanish on the patch on some sheets.

Fix \(y_0\) inside the projected patch and put \(y=y_0+ze\), \(z\in\mathbb C\). At real \(z=R\to\infty\) the axial branch points satisfy
\[
 t_{p,\sigma}(R)=\sigma iR+\gamma_{p,\sigma}+O(R^{-1}),\qquad
 \gamma_{p,\sigma}=\tau_p+\sigma i e\cdot(y_0-s_p).
 \tag{1}
\]
Remove from the complex \(z\)-line the zeros of the discriminants of the quadratics \(r_p^2\) in \(t\), their pairwise resultants, and the resultants of \(r_p^2\) with its active highest polynomials \(P_L(x-p)\). All are nonzero polynomials by (1) and the choice of \(e\), so only finitely many points are removed. Call the remainder \(Y\).

On the finite square-root cover away from the characteristics the common zero set projects properly to \(Y\). For \(z\) in a compact subset of \(Y\), escape to a finite characteristic is impossible because at least one field has a unique site there with a nonzero pole of highest order. At axial infinity \(r_p=\pm(t-\tau_p)+O(1/|t|)\) uniformly on compact transverse sets. Each scattered sum has magnitude \(O(|t|^{-a}e^{k|\Im t|})\), whereas one incident exponential has magnitude \(e^{k|\Im t|}\). This proves properness. By the proper mapping theorem the image is analytic in the one-dimensional connected \(Y\). The wall puts a real interval into that image, so the image would contain every sufficiently large positive \(R\).

## Root localization

Suppose there is a common zero on some sheets at \(z=R\) for arbitrarily large \(R\). For real \(y\), the inequality
\[
 |\Im\sqrt{(X+iV)\cdot(X+iV)}|\le|V|,\qquad X,V\in\mathbb R^n,
\]
follows from \(|(X+iV)\cdot(X+iV)|\le|X|^2+|V|^2\). Hence \(|\Im r_p|\le|\Im t|+|\Im p|\). If \(|t|>3R\), all \(|r_p|\) are comparable to \(R+|t|\). The same is true if \(|t|\le3R\) and all \(|r_p|\ge R/10\). In both cases all scattered terms are \(O(R^{-a} e^{k|\Im t|})\), too small for the stronger incident exponential.

It remains that \(|t|\le3R\) and some \(|r_p|<R/10\). Then \(t/R\) is within \(1/10\) of one of \(\pm i\) for large \(R\), by \(r_p^2/R^2=1+(t/R)^2+O(1/R)\). All \(|r_q|<R/5\) since \(r_p^2-r_q^2=O(R)\). If every active site of the stronger field had \(|r_q|\ge1\), its scattered sum would be \(O(R^C e^{kR/5})\), contradicting the incident factor larger than \(e^{0.9kR}\). Thus an active site \(p\) of the stronger field has \(|r_p|<1\). Its branch point \(t_*=t_{p,\sigma}(R)\) satisfies \(|t-t_*|=O(1/R)\), the opposite root being of order \(R\) away. Every \(q\ne p\) now has \(|r_q|\asymp\sqrt R\) by (1). Its contribution is at most \(e^{C\sqrt R}\), and \(|\Im t|=R+O(1)\). The strong term at \(p\) has magnitude comparable to \(e^{kR}\). Its finite pole order gives the upper bound \(C R^L |r_p|^{-(n-2+2L)}\), implying that, uniformly for large \(R\),
\[
 |r_p|+|t-t_*|\le e^{-cR},\qquad c>0.                  \tag{2}
\]
If \(p\) also occurs in the weak field, its highest polynomial there has size comparable to \(R^{L'}\) by the choice of \(e\). Its leading pole, of size comparable to \(R^{L'}|r_p|^{-(n-2+2L')}\), dominates its own lower orders and is exponentially large. All other weak terms are at most \(e^{C\sqrt R}\). This excludes every shared site.

## A common sequence for unpaired sites

Suppose the strong site \(p\) is absent from the weak field of sign \(\epsilon\). The weak scattered sum \(W\) is holomorphic as a function of \(t\) on a fixed disk about \(t_*\) on each choice of sheets, and \(|W|+|\partial_t W|\le e^{C\sqrt R}\) on a smaller disk. Indeed (1) gives uniform positive separation between the same-sign roots at distinct sites. The radii there are all comparable to \(\sqrt R\), and the polynomial factors cost only fixed powers of \(R\). From the zero of the weak field, its incident magnitude \(O(e^{-kR})\), and (2), we obtain
\[
 |W(y_0+Re,t_*)|\le e^{-c'R}.                             \tag{3}
\]

Write \(u=\sqrt R\). At the exact root \(t_*\), every weak site \(q\) has
\[
 r_q=c_q u+O(1/u),\qquad
 c_q^2=2\sigma i(\gamma_{p,\sigma}-\gamma_{q,\sigma}).
\]
The \(c_q^2\) are distinct and nonzero. The signs of their square roots represent all sheet choices. The expansion follows by factoring \(r_q^2=(t_*-t_{q,\sigma})(t_*-t_{q,-\sigma})\). For the top order \(L_q\) at \(q\), the polynomial is \(u^{2L_q}(P_{L_q}(e,\sigma i)+O(u^{-2}))\). Lower orders lose at least one factor of \(u^{-1}\) after including radial derivatives. Thus
\[
 W(y_0+Re,t_*)=\sum_q b_q\,u^{L_q-a}\exp(\lambda_q u)(1+O(u^{-1})),
 \qquad \lambda_q=\epsilon ikc_q,\quad b_q\ne0.            \tag{4}
\]
The exponents \(\lambda_q\) are distinct. Let \(M\) be the largest real part among them and \(B\) the largest power \(L_q-a\) at that real part. Dividing (4) by \(e^{Mu}u^B\) gives \(T(u)+o(1)\), where \(T\) is a nonzero sum of \(b_q e^{i\Im\lambda_q u}\) with distinct real frequencies. Linear independence of the exponentials gives nonvanishing as a function even when several leading exponents have the same real part.

There are only finitely many such \(T\)'s over both signs, sites and sheets. Choose \(u_0\) where none vanishes, since the zero sets are discrete. There are positive integers \(h_j\to\infty\) with \(e^{i\beta h_j}\to1\) simultaneously for all frequencies on the finite list. To see this, choose a convergent subsequence of the vectors \((e^{im\beta})_\beta\) at integer \(m\) with successive gaps tending to infinity and take those gaps. All \(|T(u_0+h_j)|\) then have a common positive lower bound. On \(R_j=(u_0+h_j)^2\), every possible weak sum in (4) is at least \(e^{-C\sqrt{R_j}}\) for large \(j\). This contradicts (3). Thus these transverse fibers have no common zero, contrary to the projected wall interval.

## A cancellation check in three dimensions

Three monopoles at \(p_j=ih_j d\) with \(h_j=1,2,4\), unit strengths and \(k=1\) produce an exact tie among all the real parts of the weak exponents. Set \(y_0=0\). At the outgoing root \(t_*=ih_j-iR\), the incoming distances at the conjugate sites are \(\eta_{j\ell}=\sqrt{2R(h_j+h_\ell)-(h_j+h_\ell)^2}\) up to sign. For \(R=u^2\), the table gives the minimum of \(\left|u\sum_\ell e^{-i\delta_\ell\eta_{j\ell}}/(\delta_\ell\eta_{j\ell})\right|\) over the three \(j\)'s and eight sign patterns \(\delta_\ell=\pm1\). The fixed \(1/(4\pi)\) factor is omitted. This checks interference in (4). The proof uses recurrence independently of these samples.

| \(u\) | Minimum over 24 cases |
| ---: | ---: |
| 16.47 | 0.515536 |
| 106.57 | 0.468620 |
| 1006.55 | 0.407934 |
| 10000.34 | 0.393676 |
| 100002.19 | 0.553282 |

To reproduce an entry, compute the three rows of \(\eta\) from the displayed formula. For each row and sign choice form the displayed complex sum, take its magnitude, and retain the smallest of the 24 values.
