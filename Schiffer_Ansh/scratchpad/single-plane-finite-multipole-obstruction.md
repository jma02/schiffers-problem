# A single measured plane wave requires an infinite outgoing angular tail

Fix a prescribed traveling incident wave \(I(x)=e^{ikd\cdot x}\), \(k>0\), and a trial multipole center \(z\). No other incident angle is used. In every dimension \(n\ge2\), no compact nonempty smooth sound-soft obstacle with connected exterior has a scattered far field supported on finitely many spherical harmonic degrees about \(z\). This holds for every \(z\), independently of whether it is in the solid. In fact every prescribed nonzero low-order block requires a **positive** remaining tail in a suitable explicitly weighted exterior continuation norm. A related small-tail test can identify a physical generator against all soft rivals without knowing either geometry.

## Experiment 1. A finite outgoing expansion has no zero-wall patch

Put \(r=|x-z|\). Normalize radial factors \(\psi_\ell\) by \(\psi_\ell(r)\sim e^{ikr}r^{-(n-1)/2}\); they are the outgoing Hankel factors \(r^{-(n-2)/2}H^{(1)}_{\ell+(n-2)/2}(kr)\) times a known complex constant. First suppose \(n\) is odd. For any finite spherical-harmonic pattern \(P\), its physical outgoing field has the form
\[
           w_P(x)=e^{ikr}A(x,r),\qquad r^2=(x-z)\cdot(x-z),
\]
where \(A\) is rational in \(x,r\) with possible real singularity only at \(z\). This follows from the finite inverse-power polynomial for half-integer Hankel functions and the realization of spherical harmonics as homogeneous harmonic polynomials restricted to the sphere. \(A\) tends uniformly to zero at real infinity. [Finite Hankel formulas](https://dlmf.nist.gov/10.49)

Suppose \(U_P=I+w_P\) vanished on a real \(C^1\) hypersurface patch away from \(z\). The patch lifts by \(r=|x-z|\) to the real algebraic hypersurface \(|A|^2=1\) on the positive-real quadric. This is a proper zero locus since \(A\to0\) at infinity. A semialgebraic smooth stratification gives, on a smaller patch, a relatively open part of a nonsingular real algebraic branch of dimension \(n-1\). To justify this even if the defining polynomial vanishes to high order, take the reduced zero set, stratify it, and use Baire or the dimension bound for the union of its lower strata. A smooth real piece of an algebraic set on its top regular locus is locally Nash. The two submanifolds have equal dimensions, so containment there gives relative openness.

On this smaller patch
\[
     e^{ik(d\cdot x-r)}=-A(x,r).
\]
The real algebraic function \(s=d\cdot x-r\) is constant on some open subpatch. Otherwise choose a regular point with \(ds\ne0\) on its tangent. Intersect the algebraic branch with generic real affine hyperplanes through that point to cut a nonsingular one-dimensional algebraic germ on which \(ds\ne0\). On the compact normalization of its irreducible complex projective curve both \(s,A\) are meromorphic; the exponential identity continues along its complement of finitely many poles. A nonconstant \(s\) has a pole, where \(e^{iks}\) has an essential singularity, contradicting meromorphicity of \(A\).

The level \(d\cdot x-r=d\cdot z\) is a ray and has insufficient dimension. Each lower level is a connected, unbounded smooth paraboloid. The original wall patch on that paraboloid is relatively open; analytic continuation of the real analytic function \(U_P\) over the paraboloid forces it to vanish all along it. This contradicts \(|w_P|\to0\) there. Higher levels are empty. This rules out every zero-wall patch, including real-analytic ones.

Consequently \(Z_P=\{I+w_P=0\}\setminus\{z\}\) is a real-analytic set of local dimension at most \(n-2\). It has zero Newton capacity on compact subsets away from \(z\). One can stratify locally, exhaust each smooth stratum by countably many compact smooth pieces, and use the logarithmic normal cutoff on a codimension-two patch (an ordinary power cutoff suffices in greater codimension). Removing \(Z_P\) from a connected open set leaves it path connected: perturb a finite polygonal path off the countably many strata, or use their vanishing \((n-1)\)-dimensional measure and a two-segment path in each ball. The far pattern of an actual soft obstacle cannot equal \(P\). Indeed the physical exterior with at most one point deleted is connected; continuation from infinity identifies both fields there. Any open boundary patch away from that point would give the forbidden zero hypersurface.

### A meridian proof valid in every dimension, including the plane

In fact every real meridian plane through \(z\) containing \(d\) has only isolated zeros of \(I+w_P\) off \(z\). Fix a unit transverse direction, put \(v=e^{i\theta}\) on this plane with \(d\cdot(x-z)=r(v+v^{-1})/2\), and set \(p=(n-1)/2\). Since spherical harmonics are restrictions of polynomials, the finite outgoing wave on this plane and its conjugate there have the analytic continuations
\[
 w=e^{ikr}r^{-p}A(r,v),\qquad
 w^\#=e^{-ikr}r^{-p}B(r,v),\qquad
 A=\sum_{j=l}^h a_j(r)v^j,\quad B=\sum_{j=l}^h \overline{a_j(\bar r)}v^{-j}.
\]
All coefficients are holomorphic in \(\Re r>0\), where the radial powers use their native branch. If \(w\) vanishes identically on this plane there are no zeros of \(I+w\). Otherwise retain the two nonzero extreme coefficients \(a_l,a_h\). On every closed subsector of \(|\arg r|<\pi/2\), the \(a_j\)'s are bounded at infinity, and each nonzero one has a leading asymptotic \(c_j r^{-m_j}(1+O(1/r))\) with finite \(m_j\) and \(c_j\ne0\). Indeed each is a finite combination of fixed-order normalized outgoing Hankel series. In their expansion the coefficient of \(r^{-s}\), after extracting the common leading normalization for each radial mode, is a polynomial of degree \(s\) with nonzero top coefficient in \((\ell+(n-2)/2)^2\). Those squared orders are distinct for distinct \(\ell\). The first as many powers as the number of participating orders already form an invertible Vandermonde-type system. This argument only uses uniform finite-order sector asymptotics. [Hankel expansion coefficients](https://dlmf.nist.gov/10.17)

A real zero arc of constant \(r>0\) would identify a Laurent polynomial with a nonzero multiple of \(\exp(ikr(v+v^{-1})/2)\) on an open angular arc, impossible by its essential singularity at \(v=0\). On any other real zero arc pass to a regular point of the real-analytic zero locus where \(r\) varies. By analytic continuation,
\[
            A(r,v)B(r,v)=r^{n-1},\qquad
            e^{ik[d\cdot z+g]}=-w,\quad g=r(v+v^{-1})/2 .              \tag{4}
\]
The first equation is polynomial after multiplication by \(v^{h-l}\). If \(h=l\) it has no angular variable, and would hold identically in \(r\), contradicting boundedness of \(AB\) at infinity. Thus \(\Delta=h-l\ge1\). Drop repeated polynomial factors over the field of meromorphic functions on the right half-plane. Away from a discrete set of poles, branch points and disappearing extreme coefficients, its roots give a finite covering of this connected punctured domain. There is a nonempty finite orbit consisting of all continuations of the chosen genuine zero branch; the second equality in (4) holds on the entire orbit by identity. The orbit is used so no zero of the first equation alone is mistaken for a zero of the plane-plus-outgoing field.

On every fixed smaller sector at large \(|r|\), **all** roots obey, with constants independent of the local branch,
\[
           c|r|^{(n-1)/\Delta}\ \le\ \max(|v|,|v|^{-1})
                             \ \le\ C |r|^L .
\]
The lower bound follows from \(|AB|\le C\max(|v|,|v|^{-1})^\Delta\). The extreme Laurent coefficients of \(AB\) are single products \(a_h(r)\overline{a_l(\bar r)}\) and \(a_l(r)\overline{a_h(\bar r)}\); their inverse-power lower bounds give the upper estimate by applying the elementary polynomial root bound in both \(v\) and \(1/v\). Hence \(|g|\ge c'|r|^{1+(n-1)/\Delta}\). On the authentic orbit, \(ww^\#=1\) and both \(w,w^\#\) have modulus at most \(C|r|^{L'}\exp(k|\operatorname{Im}r|)\). Consequently \(|\operatorname{Im}g|\le |\operatorname{Im}r|+C\log|r|=O(|r|)\) by the second equality in (4).

Define \(H=(\sum g_j^2)^{1/2}\) by taking the principal square root of the symmetric sum over this orbit. For large \(|r|\), \(\sum(\operatorname{Re} g_j)^2\) dominates \(\sum(\operatorname{Im}g_j)^2\), and the real part of the sum of squares is positive. It follows that \(|H|\ge c|r|^{1+(n-1)/\Delta}\) and \(|\operatorname{Im}H|=O(|r|)\). For the latter assertion divide \(|\sum(\operatorname{Re}g_j)(\operatorname{Im}g_j)|\) by \(\operatorname{Re}H\), using Cauchy–Schwarz and \(\operatorname{Re}H\gtrsim(\sum(\operatorname{Re}g_j)^2)^{1/2}\). The symmetric sum is single valued and locally bounded across each exceptional base radius by the same polynomial root bound, so it extends holomorphically across these isolated points throughout the far sector. The principal square root does too. On disks about large positive real \(r\) of radius \(\epsilon r\) inside the sector, the interior harmonic gradient estimate applied to \(\operatorname{Im}H\) gives \(|H'(r)|\le C\). Integrating on the real axis gives \(H(r)=O(r)\), contradicting the superlinear lower bound.

This proves the claimed meridian isolation. In \(n\ge3\), a real-analytic zero hypersurface away from the incidence axis would have a positive-dimensional fiber under projection to the transverse azimuth \(S^{n-2}\): take a patch of maximum rank and use the constant-rank theorem. This would give a forbidden curve in a meridian plane. The axis itself has dimension at most \(n-2\). In \(n=2\) meridian isolation is already the result. All zero-set, capacity, connectivity and physical conclusions above therefore hold in every dimension. For \(n=2\) use Dirichlet capacity relative to a fixed bounding ball; a point has zero relative capacity by the logarithmic cutoff.

## Experiment 2. Quantitative lower bound without knowing the obstacle

For a fixed integer \(M\ge0\), let \(P=\sum_{\ell\le M}\Pi_\ell F\ne0\) be the measured low block of the actual scattered far pattern in this frame. Write \(N_\ell\) for the harmonic multiplicity, \(s_n=|S^{n-1}|\), and define
\[
 \mathcal T_a(F;M)=\sum_{\ell>M}\sqrt{N_\ell/s_n}\,\|\Pi_\ell F\|_2
                 \sup_{r\ge a}|\psi_\ell(r)|.
\]
By the addition theorem this majorizes the uniform error between the true outgoing continuation and \(w_P\) on \(r\ge a\). If finite, the series converges there uniformly, solves Helmholtz weakly for \(r>a\) and is therefore analytic there. If the sum is infinite it automatically exceeds any of the lower bounds below. A finite uniform-error upper bound obtained directly for the actual outgoing continuation may replace the series in every sufficient test.

For \(\delta>0\) small, let \(H_{a,\delta}\) be the compact complement of the unbounded component of
\[
            \{r>a,\ |I+w_P|>\delta\}.
\]
A common outer bounding ball for all small \(\delta\) comes from the explicit decay of \(w_P\). As \(\delta\downarrow0\), the compact sets decrease to \(\bar B_a(z)\cup(Z_P\cap\{r>a\})\). Indeed the complement of this last set is connected, and a compact joining path avoiding it has a strictly positive minimum of \(|I+w_P|\). Thus both volume and Newton capacity converge to those of \(\bar B_a\), by downward continuity of measure and capacity on decreasing compact sets and the zero capacity of the extra strata.

If \(\mathcal T_a(F;M)<\delta\), every admissible generator of \(F\) lies inside \(H_{a,\delta}\). For a path to infinity in its complement the analytically continued total has nonzero trace along the path. A first physical wall contact would be approached from the external fluid on that path, and the native solution agrees by continuation up to this contact. The Dirichlet trace gives a contradiction.

For each nonzero \(P\) there exist \(a=a(P,k,d,z)>0\) and \(\delta=\delta(P,k,d,z)>0\) such that **every** matching physical low block satisfies \(\mathcal T_a(F;M)\ge\delta\). Pick a common outer ball for \(H_{a,\delta}\), independent of small \(a,\delta\), and use capacity relative to a larger fixed ball in dimension two. The uniform small-capacity scattering estimate in a fixed guard bounds \(\|F\|_2\) by a quantity tending to zero as the capacity of the contained soft solid tends to zero. Choose \(a\) small enough, then \(\delta\) small enough, that containment in \(H_{a,\delta}\) would force \(\|F\|_2<\|P\|_2\). Orthogonal harmonic projection gives the reverse inequality. This argument makes no assumption about the number or shape of components, their total diameter, or their distance from the trial center. The weight can be very large; the result is a near-field continuation norm bound and gives no positive unweighted \(L^2\) lower bound by itself. [Shape-uniform small-capacity scattering, Eq. (1)](capacity.md)

In three dimensions there is a fully explicit comparison for testing a static outer bound on capacity. Put \(c=\operatorname{cap}(H_{a,\delta})/(4\pi)\). For \(kc<\log(3/2)\), each contained soft solid satisfies
\[
                    \|F\|_\infty\le \frac{2c}{3e^{-kc}-2}.                \tag{1}
\]
Indeed its equilibrium potential \(p\) obeys \(r p\to c_K\le c\) at infinity. The Yukawa estimate gives \(|w|\le(p+b)/(3e^{-kc_K}-2)\), with \(0\le b\le p\), so taking the far limit proves (1). Thus any certified upper bound for \(c\) with \(2\sqrt{4\pi}c/(3e^{-kc}-2)<\|P\|_2\) yields the explicit lower bound \(\mathcal T_a(F;M)\ge\delta\). [Yukawa field comparison](soft-yukawa-comparison.md)

## Experiment 3. A physical low block with a numerical lower bound for every geometry

In three dimensions take \(k=1,z=0\), \(b=1/8,\ s=\sin b\), and measure the constant spherical-harmonic block \(P=C=-e^{-ib}s\), meaning the far pattern's spherical average equals \(C\). This is exactly the monopole of the physical soft sphere of radius \(b\) under any prescribed plane. The following inequality must hold for every compact soft geometry producing this monopole:
\[
             a=s/32,\qquad
             \mathcal T_a(F;0)\ \ge\ \delta=(s/24)e^{-10}
                                      >2.35\,10^{-7}.                    \tag{2}
\]
Put \(t=d\cdot x\). Then
\[
       |I+w_P|^2=(1-s/r)^2+4(s/r)\sin^2((r-b-t)/2).
\]
The model zeros form a circle of radius \(\rho_0=\sqrt{s^2-(s-b)^2}\) in the plane \(t_0=s-b\). If \(|I+w_P|\le\delta\), then \(|r-s|\le2s\delta\), \(s/r\ge1-\delta\). Also \(|r-b-t|\le2r+b<1\). The sine lower bound on that interval gives \(|r-b-t|\le\pi\delta/(2\sqrt{1-\delta})<2\delta\), hence \(|t-t_0|<(2+2s)\delta\). For this \(\delta<10^{-5}\), \(r>0.12,\ |t|<0.001\), and the same bounds hold along the straight segment in \((r,t)\) joining to \((s,t_0)\). The derivatives of \(\rho=(r^2-t^2)^{1/2}\) there satisfy \(|\partial_r\rho|<1.001,\ |\partial_t\rho|<0.01\); the Euclidean distance to the circle is less than \(6\delta\).

The ball \(\bar B_a\) and the closed tube of radius \(h=6\delta\) about the circle are disjoint and their union has connected complement. For instance generic planar paths in any axial meridian half-plane can avoid the separate tube cross-section disk and the central half-disk and escape to infinity. Thus even the filled \(H_{a,\delta}\) is contained in their union. Put \(D_0=s/4\). The logarithmic cutoff \(\log(D_0/v)/\log(D_0/h)\) on normal distances \(h<v<D_0\) from the circle, equal to one inside \(h\) and zero outside \(D_0\), has squared-gradient integral \(4\pi^2\rho_0/\log(D_0/h)\). This uses the exact area \(4\pi^2\rho_0 v\) of a distance-\(v\) torus for \(v<D_0<\rho_0\). Capacity subadditivity and \(\log(D_0/h)=10\) give
\[
       c\le s/32+\pi\rho_0/10\le s(1/32+\pi/10)<0.044 .
\]
Formula (1) then has right side less than \(0.102\) (already \(e^{-c}\ge1-c\) suffices). But \(\|F\|_\infty\ge|C|=s>0.124\). This proves (2). Numerically small (2) is strictly stronger than showing the tail is nonzero; it applies equally when the scatterer is not a ball. It is not a bound on any single high partial wave.

## Experiment 4. A uniqueness certificate from the same measured tail

Full identification uses a different regime of \(a,\delta\). If \(\mathcal T_a(F;M)<\delta\) and
\[
       |H_{a,\delta}|<2\omega_n(j_{n/2-1,1}/k)^n,                      \tag{3}
\]
the single measured column identifies its physical generator among all admissible smooth soft rivals. In fact the exterior complement of \(H_{a,\delta}\) is connected and accessible for all candidates, so the filled union of any pair lies inside \(H_{a,\delta}\). Distinct candidates require a bounded discrepancy supporting two independent real Dirichlet eigenfunctions at \(k^2\). A real eigenfunction independent of the positive ground state changes sign, and each sign domain costs at least one Faber–Krahn ball of volume. The strict bound (3) excludes this. This reasoning does not require the measured total to have a strictly positive lower bound everywhere in the entire annulus; a connected network outside a small-volume omitted set suffices. For any finite model and any \(a\) with \(|B_a|<2\omega_n(j_{n/2-1,1}/k)^n\), (3) holds for all sufficiently small \(\delta\) by Experiment 2. The weighted tail still has to pass at the actual measured column. [Discrepancy and volume proof](capacity.md)

The radius-\(1/8\) physical ball passes the positive uniqueness test with \(a=1,\delta=1/2,M=0\). The model satisfies \(|I+w_P|\ge1-s>1/2\) on \(r\ge1\), so \(H_{a,\delta}=\bar B_1\). Its actual spherical scattered field has degree-\(\ell\) term
\[
 -(2\ell+1)i^\ell j_\ell(b)\frac{h_\ell^{(1)}(r)}{h_\ell^{(1)}(b)}
                 P_\ell(d\cdot x/r).
\]
Here \(P_\ell\) is the ordinary Legendre polynomial. Since \(r^2|h_\ell^{(1)}(r)|^2\) is a polynomial in \(r^{-2}\) with nonnegative coefficients, the modulus ratio is at most \(b/r\) for \(r\ge1\). Poisson's integral bounds \(|j_\ell(b)|\le b^\ell/(2\ell+1)!!\). The addition theorem then gives \(\mathcal T_1(F;0)\le b^2/(1-b/3)<0.017\), including all angular orders. The known spherical shape verifies the example only: (2) and (3) as data tests concern every possible generator. [Finite products for spherical Bessel moduli](https://dlmf.nist.gov/10.49)

**What worked.** The traveling-wave exponential on a putative finite-multipole nodal patch forces a level of the optical path difference \(d\cdot x-r\). Algebraicity in odd dimension and outgoing decay exclude every such patch. This makes the excluded low-amplitude sets converge in capacity to the chosen core and converts a qualitative tail requirement into a deterministic positive one-wave threshold, with an explicit physical monopole benchmark and a separate all-rival uniqueness regime.

**What remains.** An exact physical column can have rapidly decreasing angular coefficients in the usual far-field norm. The weights here explicitly account for the cost of continuation. Neither (2) nor (3) proves unconditional unrestricted identification of arbitrary large unknown solids.
