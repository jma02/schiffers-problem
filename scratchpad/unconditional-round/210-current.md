# A pointwise quadratic test on the native circle

Normalize \(k=1\) and let the native sound-soft obstacle be enclosed in a disk of radius \(a<j_{0,1}\). On its rim put \(F=U\), \(G=a\partial_r U\). These two quantities are determined by the complex far-field column for the prescribed plane and its outgoing expansion. Use angular measure \(d\mu=d\theta/(2\pi)\) and Fourier coefficients \(f_n=\int e^{-in\theta}f\,d\mu\). The regular interior conormal \(D\), including the factor \(a\), has symbol
\[
             d_n=aJ'_{|n|}(a)/J_{|n|}(a).
\]
For any constant \(z\in\mathbb C\) take \(u=\Re(zF)\), \(g=\Re(zG)\). At every azimuth of a strictly enclosing circle,
\[
           4ug-2uDu-D(u^2)-d_0u^2\ \ge 0.                         \tag{1}
\]
The tests at one azimuth for all \(z\) form one real symmetric two-by-two matrix inequality, by polarization. Every entry is quadratic in the Cauchy data. The estimate holds with no lower size or area bound on the native solid and permits disconnected material.

For the proof fix the azimuth \(x\) and put \(t=u(x)\ne0\), \(s=\operatorname{sign}t\). On the empty disk take the regular Helmholtz lift of the nonnegative trace
\[
                         b(y)=\frac{(u(y)+t)^2}{4|t|}.
\]
It dominates \(s u\) on the circle since \(b-su=(u-t)^2/(4|t|)\); the values agree at \(x\). The lift is nonnegative everywhere by the subground maximum principle. On every material wall the native real solution vanishes. The maximum principle applied to their difference in the native fluid therefore makes the lift dominate the signed native solution throughout. Their radial derivatives at the coincident point satisfy \(s g(x)\ge Db(x)\). Expanding \(4|t|Db(x)\) gives (1). If \(t=0\), the lift of \(u^2\) is nonnegative and takes value zero at \(x\), so \(D(u^2)(x)\le0\). The quadratic majorant gives a polynomial alternative to evaluating the positive-part boundary trace in the [sign-port tests](143-contours.md).

If the native solid merely fits in the closed disk, apply (1) on circles \(a+\epsilon<j_{0,1}\). A candidate column that continues smoothly to the closed reporting circle must still satisfy (1) there by taking \(\epsilon\downarrow0\). For a general physical column one may test the strictly enclosing circles directly. For one-sided \(C^{1,\mathrm{Dini}}\) walls the native field and gradient extend continuously from its fluid side. The circle traces then converge in \(C^1\) tangentially, by taking the exterior gradient at contacts. The conormal multipliers are uniformly bounded from \(H^1\) to \(L^2\) on a compact subground interval, from \(d_n=|n|+O((1+|n|)^{-1})\). The symbols vary continuously there. Thus (1) also passes in \(L^2\) to the touching circle, in particular against nonnegative smooth weights. For an analytic proposed column the smooth limiting statement supplies the pointwise check at any azimuth.

## The two axial contacts at \(a=2.33\)

The [seven outgoing coefficients for two axial tips](200-joint-contacts.md) satisfy all native real trace energies and exact optical balance at some parameter in \(|t-0.03572207826|\le10^{-7}\). The column has the third-order soft-wall contact jet at both \((5,0)\) and \((-3,0)\). **Every parameter in that interval fails (1)**. Only the imaginary quadrature and the native point \((0,2.33)\) are needed. There \(u>2\), and the left hand side of (1) belongs to \((-46.890,-46.859)\). Thus the optical and two-phase energy relaxation for the final pair allows an outgoing column excluded before taking any wall derivatives at either tip. The fourth-order wall test in the earlier calculation gives a different exclusion of the same column.

[The verifier](210-axial.py) uses the enclosed four-by-four system and its three prescribed high orders on the entire parameter interval. The Wronskian gives the \(n\)th complex coefficient of \(G-DF\) as \(2i b_n/(\pi J_{|n|}(a))\). At the top of the disk, the imaginary incident pressure and radial conormal both vanish. The only infinite series needing a remainder in (1) is \(D(u^2)\). Truncating the *pressure* at order 12, compute its square by convolution, retaining all 25 possible absolute orders from zero through 24. Outside the truncation the Fourier coefficients are those of the plane, bounded by \((a/2)^{|n|}/|n|!\) by the alternating Bessel series. Positivity of the disk excursion kernel below gives \(d_n\ge d_0>-32\), and \(d_n=|n|-aJ_{|n|+1}/J_{|n|}\le |n|\). Hence \(|d_{n+m}|\le(32+|n|)(32+|m|)\). If \(A,B\) bound the retained and omitted coefficient sums with weight \(32+|n|\), the complete square has error at most \(2AB+B^2\). The omitted majorant decreases by more than a factor of two from its first term in each sign. All numerical decisions use outward bounds.

The same parameter interval also fails a test of finite Fourier bandwidth. Integrate (1) against the Fejér kernel \(\psi\) of degree 24 centered at \(\pi/2\), normalized by \(\int\psi\,d\mu=1\). Self-adjointness moves \(D\) off the square. The resulting necessary condition is
\[
 \int \big(4\psi ug-2\psi uDu-(D\psi+d_0\psi)u^2\big)\,d\mu\ \ge0. \tag{1a}
\]
Its matrix in the Fourier coefficients only couples orders differing by at most 24, including the known incident terms. The verifier finds its left hand side in \((-5.164,-5.132)\). In the convolution of the two real pressure series, the multiplier for the \(n,m\) term is \(d_n+d_m-d_{n+m}-d_0\), after writing the remaining part as \(4u(g-Du)\). Each Fejér weight has modulus at most one. The error bound for this sum uses four times the preceding weighted remainder, and the known finite Fourier support of \(g-Du\) bounds the last tail.

## A flat-contact pilot at \(a=2.19\)

At each of the [three test points for the \(2.19\) polygon](207-inner-modes.md), take the proposed wall curvature to be zero. Impose \(U=U_\tau=U_{\tau\tau}=0\) with that face's tangent \(\tau\). A floating calculation at scattered orders \(|n|\le12\), including both sine and cosine coefficients, found a separating quadratic form at all three points. The *older* optical and real-energy constraints already separated all three cases in this truncation. The experiment therefore gives no additional contact exclusion attributable to (1).

| Contact | Smallest eigenvalue of a separating combination from the older forms | With pointwise tests available |
|---|---:|---:|
| \((27/8,391/128)\) | 0.00243 | 0.00409 |
| \((-7/16,1785/512)\) | 0.00451 | 0.00311 |
| \((351/64,0)\) | 0.000645 | 0.00152 |

The numbers are margins attained by an early-stopping search, not optimized scores. The [pilot](210-flat-pilot.py) eliminates the six real linear contact equations on the homogenized incident-plus-outgoing unknowns, samples the energies at 12 real phases and both signs of the optical equality, and separately includes (1) at 16 azimuths for the same phases. It searches nonnegative combinations of the negatives of the resulting matrices, each divided by its spectral norm, for a positive smallest eigenvalue on the null space. A linear program bounds this eigenvalue at a growing list of test vectors. Angular differentiation on the native circle uses 96 equally spaced nodes. As a sanity check, the physical centered disk of radius \(1.1\) gave a sampled minimum \(1.9881\) for (1) on the radius-\(2.19\) reporting circle, over 96 positions and 48 phases with outgoing orders through 18. The contact pilot does not enclose rounding, the angular quadrature or the contributions of higher scattered orders. It proves no exclusion for the unrestricted one-wave problem.

## A two-sided bound on angular current

Write \([v,w]=\Im(\bar v w)\), \(J=[F,G]\), and \(J_0=[F,DF]\). There is a separate family of tests which uses the relative phase in the two parts of the pressure. Let \(P_0(x,y)\) be minus the off-diagonal kernel of \(D\), and \(P_K(x,y)\) its counterpart for the disk with the native material grounded. Both use \(d\mu\). For \(x\ne y\) these kernels are symmetric and
\[
                        0\le P_K(x,y)\le P_0(x,y).
\]
Indeed nonnegative outer data supported away from \(x\) give positive free and perforated lifts. The free lift dominates the perforated lift, and both vanish near \(x\) on the rim. Taking inward derivatives there and then shrinking the input support proves the bounds. With strict clearance, the two conormal kernels differ by a smooth kernel on the whole outer rim, as follows by solving on the perforated fluid with the empty-disk Poisson solution as inner-wall datum. [Interior kernel argument](../../Schiffer_Ansh/scratchpad/one-room-source-and-core-defect.md)

For every real smooth weight \(h\), symmetric integration of the off-diagonal kernel yields
\[
 \left|\int h(2J-J_0)\,d\mu\right|
 \le \tfrac12\iint P_0(x,y)\,|h(x)-h(y)|\,|[F(x),F(y)]|\,d\mu_xd\mu_y.       \tag{2}
\]
To see this, represent \(D f=d_0 f+\operatorname{pv}\int P_0(x,y)(f(x)-f(y))\,d\mu_y\). The analogous perforated expression has real zeroth-order term \(D_K1\). Both local terms drop out of the current. The disk representation follows by subtracting the Laplace multiplier \(|n|\): its kernel is \(1/(1-\cos(x-y))\) off the diagonal with the negative conormal sign, and its difference from \(D\) has order \(-1\) with a locally integrable logarithmic kernel. Equivalently the correction multiplier is \(-aJ_{|n|+1}/J_{|n|}=-a^2/(2(|n|+1))+O((1+|n|)^{-2})\) by the Bessel series. After symmetrizing, the integral for the centered current has the same integrand as in (2) with signed kernel \(-(2P_K-P_0)\) and without absolute values. Both differences vanish to first order across the diagonal, so the integral is absolutely convergent. An indicator of a finite union of arcs can also be used by a limit: the additional factor \(|[F(x),F(y)]|=O(|x-y|)\) makes the cross integral finite even at the finitely many endpoints. [Bessel recurrences](https://dlmf.nist.gov/10.6)

For \(h=e^{-im\theta}\) the same absolute bound follows directly by complex linearity of the symmetrized identity. Since \(|[F(x),F(y)]|\le |F(x)|\,|F(y)-F(x)|\), Cauchy–Schwarz gives a test requiring only Fourier sums,
\[
   |(2J-J_0)_m|^2
       \le (d_m-d_0)\left(\sum_n|F_n|^2\right)
                         \left(\sum_n(d_n-d_0)|F_n|^2\right).                   \tag{3}
\]
Here \(\int P_0(x,y)|h(x)-h(y)|^2d\mu_y=2(d_m-d_0)\) for each \(x\). The double integral with \(|F(x)-F(y)|^2\) equals twice the second weighted sum. These identities also prove \(d_m\ge d_0\). At \(m=0\) one recovers zero net current. The positive square root of the product on the right of (3) equals the infimum, over \(v>0\), of \(\tfrac12(v(d_m-d_0)\sum|F_n|^2+v^{-1}\sum(d_n-d_0)|F_n|^2)\). Taking arbitrary phases of the left hand side before that infimum expresses (3) as quadratic tests coupling Fourier orders differing by \(m\).

### A calibrated column at \(a=2.35\)

The centered-current restriction is stronger than optical conservation and the two real energies, even with a positive symmetric kernel for the conormal increment. As a control prescribe the artificial relation \(G=(D+T)F\), where \(T\) is circular convolution with multipliers
\[
 t_n=10^4\bigl(1+\tfrac12(-1)^n\bigr)(1-|n|/9)_+ .
\]
This kernel is a Fejér kernel of degree eight plus half its translate by \(\pi\), times \(10^4\). It is strictly positive since the two nonnegative kernels have disjoint zero sets. Its eigenvalues are nonnegative. The impedance increment thus satisfies both the kernel positivity and energy tests, and the two observed real phases have strictly positive energy for every nonzero real combination, as checked from their zeroth and first Fourier coefficients. Self-adjointness gives the exact optical identity for the resulting plane and outgoing column. The incoming plane retains its prescribed amplitude and direction.

With \(n\) in the following coefficients replaced by \(|n|\) inside Bessel orders and powers of \(i\), radial matching gives
\[
 F_n=\frac{i^{|n|}J_{|n|}}{1+i\pi t_n J_{|n|}H^{(1)}_{|n|}/2},
 \quad b_n=-i\pi t_n J_{|n|}F_n/2,\quad G_n=(d_n+t_n)F_n .
\]
The Wronskian proves these formulas directly. The denominators have positive imaginary part whenever \(t_n>0\); all other denominators equal one. For \(m=2\), the centered current coefficient exceeds \(0.000189\), while (3) requires it to be smaller in modulus than \(0.000012\) for these pressures. [Exact rational verification](210-current.py)

The check evaluates the real current harmonic by summing \(\tfrac12(d_{n+2}+2t_{n+2}-d_n-2t_n)\Im(\bar F_nF_{n+2})\). The column is even in azimuth. Every pair entirely outside the eight altered orders has vanishing imaginary product since its absolute orders have the same parity. The norm and energy tails use \(d_n\le|n|\) and the factorial Bessel majorant. An injective positive increment with a strictly positive kernel gives the same separation after adding a sufficiently small positive multiple of the Poisson convolution with eigenvalues \(2^{-|n|}\). The coefficients and their energy and current sums are continuous at zero perturbation: the finitely many altered modes have nonvanishing denominators, and at high orders \(J_nH_n^{(1)}=O(1/n)\) with factorial incident tails. [Large-order Bessel asymptotics](https://dlmf.nist.gov/10.19)

The exclusions concern native realizability of specified columns. Neither calibrated control exhausts the pressures that could support distinct matching walls. A uniform last-pair exclusion would have to impose the new quadratic conditions jointly with the contact constraints over every remaining position and allowable column.

~~~sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/210-axial.py
python3 -IB scratchpad/unconditional-round/210-current.py
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/210-flat-pilot.py --order 12 --point front-oblique
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/210-flat-pilot.py --order 12 --point rear-oblique
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/210-flat-pilot.py --order 12 --point forward
~~~
