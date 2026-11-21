# Logarithmic capacity from relative angular coefficients at one frequency

For one prescribed planar traveling wave, two distinct confocal soft ellipses have the **same entire family of connected continuation carriers** for their outgoing fields. Their logarithmic capacities can nevertheless be read from the relative decay of their separated far coefficients. The frequency is fixed, and no long-wavelength limit is taken.

## 1. A capacity formula independent of the smallness of individual incident coefficients

Center the trial foci at \(\pm f\) on the real axis by translating and rotating the datum. Let \(k>0\), \(q=k^2f^2/4\), and \(E_\rho\) be the filled positive elliptic level
\[
   x=f\cosh\rho\cos\theta,\qquad y=f\sinh\rho\sin\theta,\qquad \rho>0 .
\]
Use orthonormal Mathieu angular modes \(\phi_n\) of \(-\partial_\theta^2+2q\cos2\theta\), chosen with a definite angular reflection parity, and order label \(n\) in each even or odd sequence. Then \(\lambda_n=n^2+O_q(1)\). Fix any calibration level \(s>0\). Let \(F_n(s)\) be the single-column far coefficient for \(E_s\) at the same incident direction and frequency. This is a forward calibration on a fully known geometry, computable by the separated ODE. Let \(F_n\) denote the observed coefficient for the unknown \(E_\rho\). In every high nonzero channel,
\[
  \frac{F_n}{F_n(s)}
       = e^{\,2n(\rho-s)}\big(1+O_{\rho,s,f,k}(n^{-1})\big).       \tag{1}
\]
Consequently
\[
 \boxed{\displaystyle
  \operatorname{cap}_{\log}(\overline E_\rho)
    =\frac{fe^s}{2}
       \lim_{\substack{n\to\infty\\ F_n(s)\ne0}}
              \left|\frac{F_n}{F_n(s)}\right|^{1/(2n)}.}           \tag{2}
\]
The capacity follows from the first Laurent coefficient of the normalized exterior conformal map \(w\mapsto f(e^\rho w+e^{-\rho}/w)/2\). The ordinary unit-disk convention is used. For data already known to come from some ellipse, the foci can be recovered by the [doubly-factorial single-column test](confocal-far-field-test.md). Equivalently, if data from an arbitrary admissible generator pass that test for a pair of noncoincident foci, (2) applies.

Write \(I_n(t)\) for the angular projection of the prescribed incident plane on the level \(t\), and \(H_n(t)\) for the outgoing separated radial mode with the far coefficient normalized to one in that angular channel. Both satisfy
\[
           y''=(\lambda_n-2q\cosh 2t)y .                           \tag{3}
\]
The physical exterior solution with zero value on level \(t\) has far coefficient \(F_n(t)=-I_n(t)/H_n(t)\). The outgoing mode has no zero on any positive real level by exterior uniqueness or its nonzero flux. The reflection \((t,\theta)\mapsto(-t,-\theta)\) preserves the physical incident field. Thus \(I_n\) has the corresponding radial parity. It is either identically zero or a fixed complex multiple of the real regular solution with even Cauchy data \((1,0)\) or odd data \((0,1)\) at zero. On every fixed compact interval containing \([0,\max(\rho,s)]\), the coefficient in (3) lies between \(n^2-C\) and \(n^2+C\). Positive Volterra iteration from 0 sandwiches the normalized even solution between the two corresponding cosh functions. For the odd solution use \(\sinh(\sqrt{n^2\pm C}\,t)/\sqrt{n^2\pm C}\). Hence
\[
          I_n(\rho)/I_n(s)=e^{n(\rho-s)}(1+O(1/n))
\]
in every active channel. All sufficiently high active modes are nonzero at both specified positive levels. At least one unbounded set of active labels exists. Otherwise the plane traces on all expanding confocal levels would lie in a fixed finite-dimensional angular span. Those traces differ uniformly by \(O(e^{-t})\) from \(e^{ikfe^t d\cdot(\cos\theta,\sin\theta)/2}\), which tend weakly to zero with fixed nonzero norm. This is impossible in finite dimension. This argument covers axial and transverse incidence where an entire parity subsequence may vanish.

For the outgoing factor take \(p=\min(s,\rho)\), \(b=\max(s,\rho)\) and an auxiliary physical level \(M>2b-p\). Normalize \(y(t)=H_n(t)/H_n(p)\). A unit \(L^2\)-normalized \(\phi_n\) as Dirichlet data on the positive smooth level \(p\) has Sobolev norms at most polynomial in \(n\). The outgoing exterior solution therefore has at level \(M\) an \(L^2\) trace of at most polynomial size, by the fixed-boundary exterior resolvent and interior regularity in the free collar. The solution is \(y(t)\phi_n(\theta)\) by separation, so \(|y(M)|\le C(1+n)^A\). This avoids an asymptotic expansion of growing-order outgoing Mathieu functions near their turning point.

On \([p,M]\), solve the two real endpoint problems \(b_p(p)=1,b_p(M)=0\) and \(b_M(p)=0,b_M(M)=1\) for (3). Their solutions are positive in the interior for all large \(n\). The one-dimensional maximum principle sandwiches \(b_p\) and \(b_M\) between the corresponding constant-coefficient sinh quotients with \(\sqrt{n^2-C}\) and \(\sqrt{n^2+C}\). Thus at fixed \(b<M\),
\[
  b_p(b)=e^{-n(b-p)}(1+O(1/n)),\qquad
  b_M(b)=O(e^{-n(M-b)}).
\]
Here the case \(b=p\) is immediate. Since \(y=b_p+y(M)b_M\) and \(M-b>b-p\), the far endpoint is exponentially negligible relative to \(b_p(b)\). This proves \(H_n(\rho)/H_n(s)=e^{-n(\rho-s)}(1+O(1/n))\) and hence (1). In particular calibration cancels every angular excitation or normalization factor exactly. Relative phase tends to zero after factoring out the positive \(e^{2n(\rho-s)}\), even when both original coefficients are very small.

**Outcome.** A fixed-frequency formula reads the conformal radius of an unknown noncircular ellipse from actual high angular coefficients. The quantitative exponent comes twice, once from the regular interior wave and once from the decaying radial transfer of the normalized outgoing wave. It is an exact-data asymptotic. Dividing extremely small measured coefficients is not claimed stable under noise.

## 2. A countertest to recovery by any connected continuation carrier

For the same confocal ellipse, call a compact filled continuum \(C\) a carrier if the physical exterior germ admits a single-valued real analytic continuation to \(\mathbb R^2\setminus C\). The germ can be taken for the scattered or total field, since the incident wave is entire. The full collection of such carriers consists precisely of the filled continua containing both foci, independent of \(\rho\).

In fact the lifted physical field on the elliptic cylinder is analytic at every finite nonpole parameter, including both critical parameters above the foci. This follows either from the angular Mathieu continuation or from the finite-band analytic continuation for the Laurent map \(w\mapsto f(w+w^{-1})/2\). The two branches give distinct germs. Otherwise their equality propagates over the connected two-sheet covering, producing a single-valued Helmholtz function throughout the twice-punctured physical plane. It is bounded near both foci by the analytic lifts. The point singularities of this bounded real Helmholtz solution are removable, by the planar disk expansion or the removable-singularity theorem. The scattered part would be an entire outgoing solution and would vanish identically. A nonzero traveling plane cannot then vanish on the nonempty soft wall. Thus a loop that exchanges the two sheets necessarily changes the continued germ. [Analytic propagation and sheet distinction](algebraic.md)

If a focus is exterior to \(C\), a small loop around that focus avoiding \(C\) and the other focus exchanges the sheets. The loop is accessible from infinity in the connected complement, avoiding the other focus. This excludes such a carrier. Conversely if \(C\) contains both foci, any closed curve in its complement has the same winding number around both, since the index is constant on the connected set \(C\). Monodromy of \(\sqrt{z^2-f^2}\) on that curve is trivial, so the exterior inverse and the lifted physical field are single-valued there. In particular the smallest **convex** carrier is the focal segment.

The infimum of logarithmic capacities over all these carriers is \(f/2\), attained by the segment. For every connected carrier its orthogonal projection to the focal line contains that segment. Lifting sets of interval Fekete points to the continuum can only increase the product of pairwise distances. Passage to the transfinite-diameter limit gives the capacity lower bound. The segment's capacity is \(f/2\) by its explicit exterior conformal map. The actual capacities \(fe^\rho/2\) can grow arbitrarily large with this entire family of continuation supports kept *exactly* the same.

**Outcome.** This is a physical fixed-frequency counterexample to any rule based solely on which filled connected sets support single-valued analytic continuation. It applies even when all such sets are known, rather than just the leading complex-angular exponential type or one chosen branch cut. The capacity information in (2) is carried by the field amplitudes on the known double cover.

## 3. Why all circular first exponential types see the foci and miss the level

Translate the circular expansion center to \(c\) by the known far-field phase and denote the corresponding ordinary angular Fourier coefficients by \(\widehat F_m^c\). The exact identity for a physical noncircular ellipse with foci \(z_\pm\) is
\[
   \frac2k\max_{\sigma=\pm1}\limsup_{n\to\infty}
       [(n-1)!\,|\widehat F^c_{\sigma n}|]^{1/n}
     =\max(|c-z_+|,|c-z_-|).                                     \tag{4}
\]
Indeed, far-to-near circular continuation multiplies order \(m\) by a fixed-normalization factor of order-independent modulus times \(H_{|m|}^{(1)}(kr)\). At fixed positive radius its large-\(n\) magnitude is asymptotic to \((n-1)!(2/(kr))^n/\pi\). Thus the left side of (4) is the radial abscissa of normal convergence of the circular series; outside it the series and all fixed derivatives converge on compact subsets and solve the PDE. No choice of a smaller radius than the right side can give such a single-valued exterior continuation by §2. Conversely the field is single valued and smooth outside every disk of greater radius. Its angular trace on a slightly smaller still admissible circle gives the coefficient bounds by orthogonal angular projection and radial outgoing uniqueness. This proves (4). [Large-order Bessel formulas](https://dlmf.nist.gov/10.19)

Taking all centers gives the farthest-distance transform of the fixed focal segment. In particular the two focal endpoints are recoverable under the elliptical model: the minimizer of the right side is their midpoint, giving their half-distance there, and the directions minimizing the increase of squared radius away from the midpoint are perpendicular to their connecting line. Equivalently intersect all the closed disks with the data-determined radii to get the focal segment. Every confocal level has *exactly* this same transform. At every center the corresponding circular **double** factorial limsup with the maximum over both signs is infinite because (4) is strictly positive.

## 4. Absolute Mathieu amplitudes give capacity without a calibration scatterer

Let \(\phi_n=\mathrm{ce}_n\) be the real \(L^2(d\theta)\)-normalized angular reflection-even Mathieu eigenfunction labeled by the unperturbed round order \(n\), so that it approximates a normalized \(\cos n\theta\). This refers to the angular reflection parity and includes both even and odd integers \(n\). Write \(F_n=\int F(\theta)\phi_n(\theta)\,d\theta\). The absolute formula is
\[
 \boxed{\displaystyle
       \operatorname{cap}_{\log}(\bar E_\rho)=
           \frac2k\limsup_{n\to\infty}
             [(n!)^2 |F_n|]^{1/(2n)}.}                              \tag{5}
\]
It uses a single physical illumination at one \(k>0\), without dividing by another measured or computed column. One can use (4) first for the coordinate system, and the earlier confocal recognition test when an elliptical model has not already been specified.

To prove the normalization, put \(\Psi(t,\theta,\alpha)=e^{ik(f\cosh t\cos\theta\cos\alpha+f\sinh t\sin\theta\sin\alpha)}\). Denote the angular operator by \(L\). Direct differentiation gives \(L_\theta\Psi=L_\alpha\Psi\): the difference of squared phase derivatives equals \(k^2 f^2(\sin^2\theta-\sin^2\alpha)\), canceled by the angular potentials. The integral against \(\phi_n(\alpha)\) has even \(\theta\) parity, and the corresponding even eigenvalue is simple by one-dimensional Sturm–Liouville theory on \([0,\pi]\) with Neumann ends. Hence
\[
       \int_0^{2\pi}\Psi(t,\theta,\alpha)\phi_n(\alpha)\,d\alpha
           =E_n(t)\phi_n(\theta).
\]
Kernel symmetry in \(\theta,\alpha\) gives \(I_n(t)=E_n(t)\phi_n(\alpha_d)\) at the incident angle. The regular radial function \(E_n\) is even. We will show
\[
                 [n! |E_n(\rho)|]^{1/n}\longrightarrow kfe^\rho/4 .
                                                                         \tag{6}
\]

Take \(T_n\) with \(fe^{T_n}/2=n^{3/4}/k\), and evaluate this angular integral at \(\theta=0\). Its physical argument is \(z_n=k f\cosh T_n=n^{3/4}+O(n^{-3/4})\). In the normalized cosine basis, the coefficient of order \(n\) in \(\phi_n\) tends to 1 after choosing its sign, and the coefficient at degree \(n\pm2j\) in the allowable range has magnitude at most \(C(C/n)^j/j!\). For each lower cutoff \(n-2j\), invert the compression of \(L-\lambda_n\) to all indices at most that cutoff. The gap is at least \(2nj-O_q(1)\) because \(j\le n/2\), and the only outside forcing comes from the immediately neighboring index. Iteration gives the stated lower bound on decay; the larger cutoff has gap at least \(4nj-O_q(1)\) and the same argument bounds the upper tail. All estimates are independent of \(n\) for fixed \(q\), also at degree zero where the basis normalization changes by a bounded factor. In particular \(\phi_n(0)=1/\sqrt\pi+o(1)\).

The integral of \(e^{iz_n\cos\alpha}\) against each cosine of order \(m\) is its known normalization constant times \(i^mJ_m(z_n)\). For \(m\ge n/2\), the Bessel functions are positive from zero to \(z_n\) for all large \(n\). For example orders past \(2z_n\) are in the disconjugate region by the radial Bessel equation for \(\sqrt z J_m(z)\). At any \(z\le z_n\), their successive ratio is less than 1, since backward use of \(r_j=z/[2(j+1)-zr_{j+1}]\) from the large-order limit \(r_j=J_{j+1}/J_j\to0\) gives \(0<r_j\le z/[2(j+1)-z]\). The three-term recurrence then gives \(J_{n-2j}(z_n)/J_n(z_n)\le(2n/z_n)^{2j}\) for \(j\le n/4\), while all higher-order positive ratios are at most one. Thus the relative total of the low near-index corrections is at most \(O(e^{Cn/z_n^2}-1)=o(1)\).

For the more remote indices \(j>n/4\), use \(|J_m(z_n)|\le1\) from the Fourier integral. Their coefficients sum to \(\exp[-\tfrac12n\log n+O(n)]\) or less by the preceding factorial bound. On the other hand \(J_n(z_n)=(z_n/2)^n(n!)^{-1}\exp[O(z_n^2/n)]\). For the lower side of this estimate integrate \(J_n'/J_n=n/z-r_n(z)\) from zero, using the positive ratio bound just derived. The high orders \(m>n\) contribute a relative \(O(n^{-1})\). The full integral at \(\theta=0\) is therefore its nonzero principal cosine term times \(1+o(1)\), with no cancellation in magnitude. In particular
\[
          n! |E_n(T_n)|=(z_n/2)^n\exp(o(n)).
\]
The normalized real even radial solution is positive throughout \([0,T_n]\), where the coefficient of (3) lies between \(n^2-Cn^{3/2}\) and \(n^2+C\). Comparison with cosh as in §1 gives
\(\log |E_n(T_n)/E_n(\rho)|=n(T_n-\rho)+O(n^{1/2}\log n)=n(T_n-\rho)+o(n)\). Inserting the definition of \(T_n\) proves (6).

It remains to relate this one incident factor to the outgoing normalization, rather than assume a second factorial asymptotic. The normalized outgoing \(H_n(t)\) from §1 has asymptotic \(e^{ikr}/\sqrt r\) for \(r=fe^t/2\to\infty\), with its once-differentiated asymptotic. For each fixed \(n\), stationary phase of the smooth normalized Herglotz wave defining \(E_n\) gives two terms
\[
   E_n(t)=\sqrt{2\pi/(kr)}
        \big[e^{ikr-i\pi/4}+(-1)^n e^{-ikr+i\pi/4}\big]+O_n(r^{-3/2}).
\]
Here the \(O(1/r)\) correction of confocal position and direction does not change the leading terms, and the same stationary-phase expansion applies after radial differentiation with its appropriate radial factor. The parity \(\phi_n(\theta+\pi)=(-1)^n\phi_n(\theta)\) follows from the degrees \(n+2j\) in the cosine expansion. The radial Wronskian is therefore constant of **modulus** \(2\sqrt{2\pi k}\), independent of \(n\). At a fixed positive \(\rho\), comparison of logarithmic derivatives in the positive even Riccati equation gives \(E_n'/E_n=n+O(1/n)\). For \(H_n\), set \(p=\rho\) in the two-endpoint calculation of §1. Taking derivatives of the bounding constant-coefficient endpoint kernels at their shared endpoint gives \(b_p'(p)=-n+O(1/n)\) and \(b_M'(p)=O(ne^{-n(M-p)})\). Hence \(H_n'/H_n=-n+O(1/n)\). It follows that
\[
    |F_n|=|\phi_n(\alpha_d)|\,\frac{|E_n(\rho)|^2 n}{\sqrt{2\pi k}}
                   (1+O(n^{-2})).
\]
The angular bounds above give \(\phi_n(\alpha_d)=\cos(n\alpha_d)/\sqrt\pi+O(1/n)\) uniformly. For every fixed real \(\alpha_d\), infinitely many integers have \(|\cos(n\alpha_d)|\ge1/2\), by periodicity or elementary circular recurrence. Together with (6) this proves (5). The use of a limsup allows zeros and small values at the unused orders.

**Outcome.** Two different coefficient scales separate two pieces of geometry. The ordinary basis determines the location of the segment through its one-factorial scale; using the corresponding Mathieu coordinates, the absolute two-factorial scale determines the radius of the physical boundary in conformal coordinates. The \(n^{3/4}\) intermediate argument simultaneously prevents angular leakage from dominating the incident mode and stays below the Bessel turning point. A general nonseparable analytic wall couples its high angular modes, so (5) has not been proved as a basis-independent capacity reconstruction.

## 5. Universal complex leading coefficient, wall type and a second geometric term

For \(\phi_n\) as in §4 and \(C=\operatorname{cap}_{\log}(\bar E_\rho)\), the higher-precision formula is
\[
  F_n=\sigma\,\frac{(2\pi)^{3/2}e^{-3\pi i/4}}{\sqrt k}\,
       n\,\phi_n(\alpha_d)\frac{(kC/2)^{2n}}{(n!)^2}
               [1+O(n^{-1/3})],                                    \tag{7}
\]
where \(\sigma=1\) for a sound-soft ellipse and \(\sigma=-1\) for a sound-hard ellipse. A zero angular incident factor gives \(F_n=0\) exactly. The far normalization is \(u^s=r^{-1/2}e^{ikr}(F+O(r^{-1}))\), and the incident plane is centered with unit amplitude at the focal midpoint. If initially in a translated frame, apply the entire known translation factor, including the incident constant phase, before testing the sign.

Use \(kf e^{T}/2=n^{2/3}\) now, \(z=kf\cosh T=n^{2/3}+O(n^{-2/3})\). The Fourier compression argument in §4 still bounds the relative near-index correction by \(O(n/z^2)=O(n^{-1/3})\). Deep leakage is negligible since the leading Bessel size is \(\exp[-(n/3)\log n+O(n)]\). Therefore
\[
    E_n(T)=2\pi i^n J_n(z)[1+O(n^{-1/3})].
\]
The successive Bessel quotient recurrence on \(0\le t\le z\) sharpens to \(J_{n+1}(t)/J_n(t)=t/[2(n+1)]+O(t^3/n^3)\). Integration gives
\[
  J_n(z)=\frac{(z/2)^n}{n!}
       \exp\!\left[-\frac{z^2}{4(n+1)}+O(z^4/n^3)\right].
\]
For the even regular radial solution \(v\), write \(\beta(t)=\sqrt{\lambda_n-2q\cosh2t}\). For \(0<t\le T\) this is comparable with \(n\), and \(p=v'/v\ge0\). The exact equation \((p-\beta)'+(p+\beta)(p-\beta)=-\beta'\) yields \(|p(t)-\beta(t)|\le n e^{-c n t}+C e^{2t}/n^2\) since \(|\beta'|\le C e^{2t}/n\). On the fixed-to-growing interval \([\rho,T]\), expand \(\beta=n+(\lambda_n-n^2-2q\cosh2t)/(2n)+O((1+e^{4t})/n^3)\). Integration, using \(q\sinh 2T/(2n)=z^2/(4n)+O(1/n)\), gives
\[
    \log[v(T)/v(\rho)]=n(T-\rho)-z^2/(4n)+O(n^{-1/3}).
\]
The two \(z^2/(4n)\) corrections cancel. Finally \(n\log[z/(kf e^T/2)]=O(n^{-1/3})\), so
\[
   E_n(\rho)=2\pi i^n(kC/2)^n(n!)^{-1}
                       [1+O(n^{-1/3})].
\]
The preceding far Wronskian, with convention \(W[E,H]=EH'-E'H\), is \(2i\sqrt{2\pi k}(-1)^n e^{i\pi/4}\). For soft walls \(F_n=-\phi_n(\alpha_d)E_n/H_n\); substituting \(H_n'/H_n-E_n'/E_n=-2n+O(1/n)\) proves (7) with its phase and sign. For a hard wall the radial/normal derivative differs by a nonzero metric factor, so \(F_n=-\phi_n(\alpha_d)E_n'/H_n'\), giving the opposite sign. Under the model that the generator is an ellipse of unknown label, (4) applies also to the hard case by the same double-cover argument. A physical plane cannot have vanishing normal derivative on the entire ellipse, for example at a point maximizing \(d\cdot x\). Thus the one-column foci, capacity, and sign together decide the geometry and wall label in that model.

For relative soft channels on two different positive levels one can also retain the next term:
\[
   \lim_{\substack{n\to\infty\\ \phi_n(\alpha_d)\ne0}}
     n\log\left|e^{-2n(\rho-s)}F_n(\rho)/F_n(s)\right|
       =-q(\sinh 2\rho-\sinh 2s)
       =-\frac{k^2}{2\pi}(|E_\rho|-|E_s|).                        \tag{8}
\]
The cosine-block eigenvalue satisfies \(\lambda_n-n^2=O(1/n)\) by projecting its equation at the principal index and using the two \(O(1/n)\) neighboring coefficients. On the fixed interval joining \(s,\rho\), the same Riccati equation shows \(E_n'/E_n=\beta+O(n^{-2})\). For the outgoing branch first prescribe \(v(M)=1,v'(M)=-n\) at an auxiliary \(M>2\max(s,\rho)-\min(s,\rho)\). The resulting solution is positive and decreasing for \(t\le M\) on the fixed comparison interval, since the potential is positive. For \(p_-=v'/v\), the equation for \(p_-+\beta\) propagates stably *backward* with rate \(\beta-p_-\gtrsim n\) and forcing \(\beta'=O(1/n)\). Thus \(p_-=-\beta+O(n^{-2})\) uniformly away from \(M\). Normalize \(v\) and the outgoing \(H_n\) to value 1 at the left endpoint. Their difference is a polynomially bounded multiple of the right endpoint kernel \(b_M\) of §1, exponentially negligible relative to \(v\) on the indicated interval. This remains so after one derivative: by positivity and convexity of \(b_M\), bound its derivative by a forward difference over \(1/n\), using its exponentially small value there. Thus \(H_n'/H_n=-\beta+O(n^{-2})\) on the interval. Integrating the real part of the logarithmic derivative yields (8), with the signed orientation if \(\rho<s\). Both geometric quantities in (8) are strictly increasing in the confocal radius.

The [separated-wave experiment](soft_confocal_capacity_check.py) evaluates both ratios for a genuine ellipse model at \(k=1.3\), \(f=1\), \(\rho=0.95\), \(s=0.4\) and incident angle \(0.27\). It uses even-angular spectral diagonalization, real regular radial integration, exterior outgoing radial integration, and exact Wronskian normalization for the Herglotz input. The outgoing cutoff and integration step are varied in the script.

| Order | Calibrated capacity, (2) | Absolute root, (5) | Root corrected by (7) |
|---:|---:|---:|---:|
| 8 | 1.282353434 | 1.594016099 | 1.278662257 |
| 16 | 1.290303438 | 1.455632855 | 1.289353787 |
| 32 | 1.292219240 | 1.400677939 | 1.291982528 |
| 48 | 1.292572500 | 1.373618204 | 1.292467551 |
| 64 | 1.292696033 | 1.277792934 | 1.292637190 |

The exact capacity is \(1.292854830\) to the displayed precision. The dip of the uncorrected root at order 64 is due to the small angular excitation at that order. The area coefficient in (8) is \(-1.005574053\); orders 8, 32 and 64 give \(-1.043943637,-1.007078890,-1.006256521\). The computations are floating-point consistency tests. Equations (7) and (8) are proved independently of the numerics.

**Outcome.** The absolute asymptotic retains one phase sign that distinguishes Dirichlet from Neumann, and the next *relative* logarithmic term measures shell area. Angular excitation can cause large finite-order bias in the raw root; the known incident factor corrects it in the exact-data model.

## 6. An entire one-sided linearized tail is free at fixed capacity

The following different experiment tests a proposed extension of the circular coefficient mechanism to general analytic walls. Fix a positive \(k\), an analytic width \(B>0\), and a degree cutoff \(N\ge1\). Choose a sufficiently small *positive* \(R\) depending on \(k,B\); the actual measurement is still at exactly the given \(k\). Around the circular soft obstacle \(B_R\), among deformations keeping logarithmic capacity identically \(R\), the whole positive circular far-coefficient tail of the **shape derivative** is freely prescribable after normalization by the circular outgoing radial factors.

For the claim write \(Q(\theta)\) for the physical conormal at the disk and let \(Q_0\) be its nonzero mean. In the exponentially weighted Laurent algebra \(\|v\|_B=\sum_m e^{B|m|}|v_m|\), one has \(\|Q/Q_0-1\|_B\to0\) as \(kR\downarrow0\). In fact \(Q_m=-2i i^m e^{-im\alpha_d}/[\pi R H_m^{(1)}(kR)]\) for nonnegative order, with the corresponding parity formula at negative indices. Thus \(R|Q_0|\asymp1/|\log(kR)|\), and \(R|Q_{\pm m}|\le C(kR)^m/(m-1)!\) for \(m\ge1\) as in the [disk conormal calculation](soft-backscatter-slope-and-conformal-moments.md).

Take any complex tail \(g=\sum_{m\ge N}g_m e^{im\theta}\) with finite \(\|g\|_B\). There exists a real height \(h=h_++\bar h_+\), with \(h_+\) supported in indices \(m\ge N\), fulfilling \(P_{\ge N}[(Q/Q_0)h]=g\). In this one-sided Banach space, viewed over the reals, the left member as a map of \(h_+\) differs from the identity by operator norm at most \(2\|Q/Q_0-1\|_B<1\). Its real-linear Neumann series gives the result.

These are actual analytic shape variations preserving capacity exactly. For small real \(\epsilon\) take the exterior conformal map
\[
       f_\epsilon(w)=Rw+2\epsilon\sum_{m\ge N}
                               \overline{(h_+)_m}\,w^{1-m}.
\]
It extends analytically across the unit circle; it is injective on the closed exterior for small \(\epsilon\) by the difference bound \(|w^{-j}-v^{-j}|\le j|w-v|\) there. Its capacity is its unchanged leading Laurent coefficient \(R\), and it leaves all lower-index perturbing coefficients zero. Its boundary normal speed at zero is exactly the real \(h\). The Dirichlet shape derivative is outgoing with boundary value \(-hQ\); taking ordinary circular coefficients gives, for \(m\ge N\),
\[
      \dot{\widehat F}_m=
        -\sqrt{2/(\pi k)}\,e^{-im\pi/2-i\pi/4}
              Q_0\,g_m/H_m^{(1)}(kR).
\]
Every prescribed tail in this displayed response class therefore occurs. In particular one can make arbitrarily selected subsequences vanish or prescribe their relative phases while the capacity remains exactly constant along the entire shape path.

There is also an explicit such geometric family of rational nonelliptical ovals without any small-size assumption. For \(\beta=ae^{i\psi}\), \(0<a<1\), use \(f_\epsilon(w)=Rw+2\epsilon\beta^2/(w-\beta)\). Its linearized normal velocity has positive Fourier coefficients \(\bar\beta^m\), \(m\ge2\), and zero mean and first modes. Since \(Q\) is angularly entire on \(\mathbb C^*\) for the disk, \((hQ)_n/\bar\beta^n\to Q(1/\bar\beta)\); its complementary tail \(m<2\) is negligible by the factorial conormal bounds at fixed \(kR\). Choose \(\psi\) to avoid the isolated zeros on that parameter circle. Then the ordinary first circular type of the *linearized* positive far tail is exactly \(aR\), by the same Hankel asymptotic as (4). The number \(aR\) ranges over \((0,R)\) while every member of every one of these families has capacity \(R\). The nonzero interior pole is displaced from the unit parameter disk's center and hence its normalized exterior conformal map is not that of an ellipse.

**Outcome.** The countertest is realized by actual analytic, capacity-preserving shape paths and applies to infinitely many complex Fourier measurements simultaneously at first order. It rules out treating ordinary one-sided high coefficients as constrained by capacity in a shape derivative argument around a disk. It does not interchange differentiation in the shape parameter with the infinite-degree limit of the nonlinear measured column, or supply two obstacles with identical full physical data.

## 7. Assembly with the geometric arc results for rivals of unknown component labels

Suppose the true obstacle is a noncircular filled ellipse, with either homogeneous Dirichlet or homogeneous Neumann condition. Its geometry and its label are identified against arbitrary admissible bounded \(C^2\) rivals whose boundary components carry either of those homogeneous conditions. The geometric argument for the unrestricted rival uses the previously derived continuation theorems in addition to the coefficient computations above.

Both [the soft ellipse proof](soft-ellipse-all-k.md) and [the hard ellipse proof](hard-ellipse-all-k.md) first obtain the same holomorphic continuation on the elliptic cylinder, linear-angular exponential type and physical far-sector outgoing/incoming bounds. For the hard case this is Experiment 1 of the latter proof; for the soft case it is the separated Dirichlet estimate. The scattered field is nonzero for either physical wall label, and the optical identity supplies the nonzero forward value in the hard-arc calculation. Reflection of a true ellipse in either of its principal axes preserves *either* homogeneous boundary condition. The geometry of the two focal branch lines, and their nontrivial complex monodromy used in the hard-arc proof, likewise use these continuation properties and nonzero scattering.

Follow an accessible exterior path from infinity to a separated rival wall arc on a regular lift, detouring the two focal points. Agreement of analytic germs makes that rival's actual wall relation hold on the lift. For a soft arc the meridian divisor calculation uses just \(U=U^\#=0\) on that arc and the continued field's growth at infinity. It forces constant signed confocal level. For a hard arc, use Experiments 2 through the nonconstant-projection exclusion of the hard ellipse proof. Their input at the *tested* arc is the tangency of both quadrature gradients. Their inputs about the *true* ellipse are the continuation, far bounds, nonzero radiation, and focal reflection arrangement above. They force constant signed confocal level on any nonaxial tested subarc. Neither classification used an endpoint energy identity with the original wall label until after obtaining the constant level.

At any such real constant rival level the Dirichlet or Neumann relation propagates around the complete level by angular analyticity. At a distinct signed real level \(\mu_*\ne\rho\), the separated radial energy identity integrates \(|y_n'|^2+(\lambda_n-2q\cosh2t)|y_n|^2\) between \(\mu_*\) and \(\rho\). Its endpoint terms vanish whether a particular endpoint prescribes \(y_n=0\) or \(y_n'=0\). The integrand is coercive for all large angular orders on that compact signed interval, even through 0. All high total modes would vanish identically, contradicting the weakly oscillatory fixed-norm real far traces as in §1. At \(\mu_*=\rho\) opposite labels give *both* zero Cauchy data on the level, also impossible. Hence rival arcs of either possible label away from the incidence axis must be on the true ellipse with its correct label. The only additional exceptional set for hard arcs is the incidence line and isolated foci. A compact regular boundary component cannot lie in that line, and the line through the center intersects the ellipse transversely, preventing a smooth junction. The full component must therefore be the true ellipse and its label is the original one. A second disjoint compact regular component cannot remain. This proves the assertion.

**Outcome.** The endpoint radial energy argument works with different endpoint conditions. The separate analytic arc classifications make the soft/hard sign in (7) applicable without an a priori ellipticity assumption on a proposed componentwise-labeled rival to a true ellipse.
