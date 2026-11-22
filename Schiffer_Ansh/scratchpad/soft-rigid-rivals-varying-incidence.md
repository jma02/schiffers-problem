# Varying one incident direction with a fixed obstacle and a moving rigid rival

Fix \(k>0\). The planar sound-soft obstacles below are bounded nonempty finite unions of \(C^2\) solids with connected exterior. For a fixed true geometry \(D\) and a fixed reference rival geometry \(K\), including when \(K=D\), **only finitely many incident directions can admit a distinct equal-data rigid image of \(K\)**. Its translations, rotations and choice of orientation may be completely unknown and may depend on the direction. Each candidate comparison uses only the one indicated traveling-wave far-field column. There is no nesting assumption.

The proof uses the established all-rivals one-column theorem for a soft disk in one exceptional rotation case. For a noncircular true \(D\) the argument below does not need that special theorem. A separate conclusion is that rotationally invariant *full far-field intensity* determines that the true planar body is a disk up to translation; this uses unitarity only at the forward direction, joint complex angular growth, reciprocity and full-data uniqueness.

## 1. A budget for inclusion-comparable buried rivals from different directions

Fix a connected outer \(D\). If a strict inner rival \(K\Subset D\) gives the same column at direction \(d\), the connected shell \(\Omega_K=D\setminus\bar K\) has two real Dirichlet eigenfunctions at \(k^2\). For a fixed \(K\), the restrictions for any list of distinct directions are complex-linearly independent: continue a relation to the physical exterior of \(K\) and take the large-ball mean square of the finite plane-wave sum. Thus at most \(\dim E_{\Omega_K}(k^2)\) different directions work for that inner rival. For any family of pairwise inclusion-comparable strict inner rivals in the *same* outer \(D\), these eigenspace dimensions sum to at most \(N_{<}^D(k^2)-1\), where \(N_<\) is the Dirichlet counting function. Indeed strict inclusion of bounded connected shells strictly decreases each ordered eigenvalue upon enlargement: in an equality case, from the span of the first \(j\) zero-extended smaller eigenmodes take a vector orthogonal to the first \(j-1\) larger modes. The min–max equality makes that vector a larger eigenfunction zero on the open set difference, impossible by continuation. The same applies when enlarging a strict shell to \(D\). Consequently the contiguous equal-\(k^2\) index blocks for the ordered shells are disjoint, all below or equal to \(N_<^D(k^2)\); the first index of any such block is at least two. The finite-subfamily argument covers chains of any cardinality. A bound on the number of all distinct incident directions covered by that chain follows by summing the fixed-rival counts.

For a general differentiable motion of an analytic buried soft wall, the eigenmode transport has different boundary data. At a regular point with conormal \(q\), the angular derivative of the fixed-outer continued field on the moving inner wall is \(-v q\), with \(v\) its real normal speed. Testing the differentiated shell equation against either of the original quadratures gives \(\int v q_aq_b\,ds=0\) for \(a,b\in\{\Re,\Im\}\), hence \(\int v|q|^2\,ds=0\). All normal speeds here use one consistent boundary orientation. This forbids nonzero sign-definite speed for a connected motion, but leaves sign-changing velocities. These relations do not imply that the angular derivative itself is a homogeneous shell eigenfunction.

**What worked.** Strict eigenvalue monotonicity counts resonant inner footprints even when their incident directions differ. **Limit.** The comparison order is essential; a continuously shearing family can have pairwise noncomparable members.

## 2. Analytic angular kernel and conventions

Write \(d_t=(\cos t,\sin t)\), \(F_E(\alpha,t)=F_E(d_\alpha,d_t;k)\), and \(f_E(\gamma,t)=F_E(t+\gamma,t)\). With the usual far-field normalization, the needed transformation laws are
\[
\begin{split}
 f_E(\gamma,t)&=f_E(-\gamma,t+\gamma+\pi),\\
 F_{b+R_\xi K}(\alpha,t)
   &=e^{ik(d_t-d_\alpha)\cdot b}\,F_K(\alpha-\xi,t-\xi).
\end{split}
\]
The first identity is reciprocity. Both follow equivalently from the Green identity and rigid covariance of the physical exterior problem.

For complex \(t_*=e^{it},w=e^{i\gamma}\) use \(d(z)=((z+z^{-1})/2,(z-z^{-1})/(2i))\). Let \(f(w,t_*)=F_K(d(wt_*),d(t_*))\). This is holomorphic on \((\mathbb C^*)^2\) and obeys a bound
\[
 |f(w,t_*)|\le C(1+|t_*|+|t_*|^{-1}+|wt_*|+|wt_*|^{-1})^M
 \exp\!\big[C(|t_*|+|t_*|^{-1}+|wt_*|+|wt_*|^{-1})\big].       \tag{1}
\]
For fixed real \(k\), the incident trace and its finite Sobolev norms on the true compact wall obey the exponential estimate in the incident direction alone. The bounded outgoing fixed-domain solution operator supplies the boundary density, and the far-field layer integral against its exponential kernel supplies the separate receiver estimate. This also proves joint holomorphy by linearity and local uniform bounds. The same estimate holds after any one fixed translation. Every real incident direction has nonzero far field: otherwise Rellich would make the total field the incident plane, inconsistent with the Dirichlet condition. The optical theorem puts the forward value, after one fixed nonzero normalization, strictly in the same open half-plane for every real incident direction.

## 3. When an intensity depending only on scattering angle forces a disk

Assume \(|f(w,t)|\) is independent of \(|t|=1\) for each \(|w|=1\). Near \(w=1\) on that circle the fibers are all nonzero by the strict forward theorem and compactness. For any such fixed \(w\), put \(g(t)=f(w,t)\). The Schwarz identity \(g(t)\overline{g(1/\bar t)}=\text{constant}>0\) on \(\mathbb C^*\) makes \(g\) zero-free, with upper bounds (1) on both \(g\) and \(1/g\). Hence
\[
                        g(t)=A t^m\exp(Bt+C/t).
\]
For detail take \(m\) the winding number around the unit circle and choose a holomorphic logarithm \(l\) of \(g(t)t^{-m}\). The harmonic real part of \(l\) is \(O_w(|t|+|t|^{-1}+|\log|t||+1)\) on every circle. The \(j\)th angular Fourier coefficient of \(\Re l(re^{i\theta})\), for \(j>0\), is \((l_jr^j+\bar l_{-j}r^{-j})/2\), with \(l_j\) the Laurent coefficients. Sending \(r\) to infinity and to zero kills both coefficients for \(j>1\). At the forward fiber \(m=0\) because its whole physical trace lies in a fixed open half-plane. Winding persists throughout a real arc about \(w=1\).

Put \(T=t\partial_t\) and \(Q=T f/f\). The meromorphic identity \(T^2Q=Q\) holds globally in both variables: on the arc it follows from the displayed decomposition with \(m=0\), and after clearing denominators one-variable identity in \(w\) continues it. On any non-identically-zero complex \(w\)-fiber, a pole of \(Q\) at \(t_0\ne0\) would give its second logarithmic derivative \(T^2Q\) a pole of order two higher. Thus the fiber has no zeros, and the Euler equation gives \(Q=B(w)t-C(w)/t\). At \(t=1\) these coefficients are \((TQ+Q)/2\) and \((TQ-Q)/2\), respectively, so they are meromorphic functions of \(w\). The exceptional identically zero fibers are among the discrete zeros of \(f(w,1)\), which is nonzero near \(w=1\). Each ordinary fiber integrates to \(f=A(w)\exp(B(w)t+C(w)/t)\). Letting \(t\to\infty\) and \(t\to0\) on rays attaining maximal real growth, (1) yields
\[
       |B(w)|\le C_1(1+|w|),\qquad |C(w)|\le C_1(1+|w|^{-1}).
\]
The constants are independent of \(w\); for each fixed ordinary \(w\), the additive constant \(\log|A(w)|\) and all the polynomial factors disappear after division by \(|t|\) or \(|t|^{-1}\). These bounds remove every interior pole in \(w\), and their growth at \(0,\infty\) gives \(B(w)=b_0+b_1w,\ C(w)=c_0+c_1/w\). Then \(A(w)=f(w,1)e^{-B(w)-C(w)}\) extends holomorphically too, proving the decomposition through the exceptional fibers. Constant physical modulus gives \(C(w)=-\overline{B(w)}\) on the real arc, so \(c_i=-\bar b_i\). On the physical torus this means
\[
             F_K(\omega,d)=A(\omega/d)\exp(ik(e\cdot d+e'\cdot\omega))
\]
for two real vectors \(e,e'\); \(\omega/d\) denotes the relative angular unit complex number. Reciprocity forces \(e+e'=0\): take any fixed nonvanishing relative angle close to forward and vary the simultaneous real angle. The ratio \(A(w)/A(1/w)\) would otherwise equal the varying phase \(\exp[-ik(e+e')\cdot(d+\omega)]\). Translating \(K\) by \(-e\) now gives a simultaneously rotation-invariant *complex* full kernel. Full incident-data uniqueness forces invariance of that centered obstacle under every rotation. A bounded nonempty smooth rotation-invariant obstacle with connected exterior is a disk; any extra annular component would enclose bounded exterior fluid. This also gives a characterization independent of the moving-family question.

**What worked.** Constant modulus on each physical angular fiber removes zeros and permits a logarithm. The joint, separately exponential angular type then reduces the apparent scattering-angle-dependent phase centers to one ordinary physical translation. **Limit.** Intensity on a single incident column cannot be substituted for the two-variable rotational-intensity assumption.

## 4. Varying translations: the reciprocal gauge is impossible at complex angles

Suppose \(b(t)+K\) matches \(D\) at incident \(d_t\) for every \(t\) in an interval \(I\), with \(b\in C^1\). Evaluate at receiver \(-d_u\), \(t,u\in I\), and apply reciprocity to both kernels. Their nonzero kernel factors cancel on a dense subset: the kernel \(F_K(-d_u,d_t)\) is real analytic and cannot vanish on a full open rectangle by (1) and nontrivial scattering. By continuity,
\[
         k(d_t+d_u)\cdot[b(t)-b(u)]\in 2\pi\mathbb Z .
\]
The continuous expression is identically zero since it vanishes on the diagonal. Differentiation at \(u=t\) gives \(b'(t)=g(t)Jd_t\), with \(J\) the quarter-turn. Taking \(u=\mu+q,t=\mu-q\) yields \(\int_{-q}^q g(\mu+s)\sin s\,ds=0\) for small \(q\). Its \(q\)-derivative gives \(g(\mu+q)=g(\mu-q)\), making \(g\) constant and \(b(t)=b_0+c d_t\).

Absorb the fixed \(b_0\) in \(K\). The remaining identity for the full angular kernels is
\[
               F_D(\omega,d)=e^{ikc(1-\omega\cdot d)}F_K(\omega,d).
\]
It extends first from the real incidence interval and then to the complex angular torus. Evaluate at receiver parameter \(az\) and incident parameter \(b/z\) for unit constants \(a,b\) with a nonzero physical value at \(z=1\). Both kernels have log upper bounds \(O(R+\log R)\) for \(|z|=R\to\infty\). If \(c\ne0\), the gauge exponent has leading term \(\lambda z^2\), with \(\lambda=-ikca/(2b)\ne0\). The two upper bounds imply
\[
  \log|F_K|\le O(R+\log R)-\max(0,\Re(\lambda z^2)).
\]
Its circular mean is at most \(O(R+\log R)-|\lambda|R^2/\pi\). For a nonzero holomorphic function on \(\mathbb C^*\) these circular log means are finite and convex in \(\log R\), hence bounded below by an affine function of \(\log R\) for \(R\ge2\). Contradiction. Thus \(c=0\), the rival is fixed and full-data uniqueness yields its equality with \(D\).

**What worked.** Reciprocity restricts arbitrary translation speeds to an incident-axis shift; the latter would impose bilinear complex-direction growth larger than for any compact physical scatterer. **Limit.** Dropping compact-source growth leaves a formal reciprocal angular kernel with precisely this extra gauge.

## 5. Varying rotations and translations on an interval

Suppose \(b(t)+R_{\xi(t)}K\) matches the same fixed \(D\) for all \(t\) on a connected interval, with a \(C^1\) pose and real angular lift. Write \(h(t)=t-\xi(t)\) and \(p_E(\gamma,t)=|f_E(\gamma,t)|^2\), real analytic in its real angles. Translation drops out to give \(p_D(\gamma,t)=p_K(\gamma,h(t))\). For \(\gamma=-\pi+\delta\) apply reciprocity, first to \(D\), then to \(K\). For \(t,t+\delta\) in the interval this gives exactly
\[
 p_K(-\pi+\delta,h(t))
     =p_K(-\pi+\delta,h(t+\delta)-\delta).
\]
Write \(p_K(-\pi+\delta,u)=\sum_{j\ge0}a_j(u)\delta^j\). If any \(a_j\) varies, let \(m\) be its lowest such index. All preceding terms cancel. Divide the difference by \(\delta^{m+1}\) and take the limit, using the analytic remainder and its first \(u\)-derivative, to obtain \((1-h'(t))a'_m(h(t))=0\). If somewhere \(h'\not\in\{0,1\}\), an open interval of \(h\)-values then makes \(a_m\) constant by analyticity, a contradiction. Thus all \(a_m\) are constant in this case, and continuation in \(\gamma\) gives rotational intensity for \(K\). Section 3 makes \(K\) a disk, so its varying rotations about an off-center origin are just translations of this disk; Section 4 applies. If \(h'\) always belongs to \(\{0,1\}\), it is constant by continuity. For \(h'=1\) the rotation is fixed and Section 4 applies directly. For \(h'=0\) the equation gives rotational intensity for \(D\), hence \(D\) is a disk by Section 3. The established all-frequency one-wave soft-disk uniqueness theorem then forces the actual rival to be this same disk at every \(t\). [One-wave disk theorem](soft-disk-angular-fibers.md)

Even with no explicit pose parametrization the exceptional directions form a **finite set**. Pick one reference for each of the two orientation components of Euclidean isometries (reflect \(K\) for the second). Pose translations are uniformly bounded for a candidate giving an equal column at any real incidence: the fixed \(D\)-field has scattered modulus \(<1/2\) outside a common ball for the compact illumination circle. A farthest support point of a candidate outside that ball is accessible from the unbounded joint exterior by its outward radial ray; zero Dirichlet trace there would contradict the modulus bound. Thus the candidate lies in the ball.

On a compact pose search consider the nonnegative real-analytic mismatch \(E_1(t,g)=\int|F_D(\alpha,t)-F_{gK}(\alpha,t)|^2\,d\alpha\), and \(E_{\rm full}(g)=\int E_1(t,g)\,dt\). Analytic dependence follows from (1), rigid covariance and compact integration. By full-data uniqueness \(E_{\rm full}>0\) is exactly the distinct-footprint condition. Hence \(E_1=0,\ E_{\rm full}>0\) defines a relatively compact semianalytic incidence set. Its projected directions are subanalytic in the circle, a finite union of intervals and points. If an interval occurred, a real-analytic stratum of the incidence set has rank one for the projection somewhere; otherwise its finitely many connected strata project to isolated directions. The local submersion theorem gives a \(C^1\) pose section on an interval with \(E_{\rm full}>0\) there, contradicted above. This proves finiteness. The same subanalytic reduction to smooth branches applies to an arbitrary compact finite-dimensional real-analytic family with analytic full kernels, but excluding those branches requires additional structure.

**What worked.** Backscatter reciprocity controls both unknown angles at nearby incidences. The analytic incidence correspondence replaces any assumption that independently chosen poses vary smoothly. **What remains.** An arbitrary smooth rival can deform its intrinsic shape as the incident direction changes. The finite candidate list at each fixed incidence does not bound the exceptional directions over infinitely many unrestricted shape families. The argument establishes the one-wave exceptional-direction theorem over an entire rigid-motion orbit, not over all possible smooth rival geometries.
