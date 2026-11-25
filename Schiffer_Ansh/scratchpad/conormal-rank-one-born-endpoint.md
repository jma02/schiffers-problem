# Exact first Born reconstruction for a calibrated rank-one trial surface

Fix one plane wave \(I=e^{ikd\cdot x}\) in three dimensions, \(k>0\). Let \(K\Subset D\) be bounded smooth sound-soft solids with connected exteriors. No nesting symmetry or shell spectral restriction is needed. Let \(\Gamma=\partial D\), \(\eta=\partial_\nu U_D\) for the prescribed plane and solid-outward normal, and \(\Delta=F_D-F_K\) for far fields normalized by \(e^{ikr}/r\). All inner products below are linear in their first argument. This calculation uses a known outer reference and a nonlocal trial surface interaction. The two endpoint obstacles themselves have ordinary local Dirichlet boundary conditions.

## One Hermitian rank-one interaction

On \(\Gamma\) put \(Qf=\eta\langle f,\eta\rangle\). This is a positive Hermitian operator. In general its kernel is complex and it is not a reciprocal real material law. Write \(g=U_K|_\Gamma\), \(M_K\) for the outgoing inner-background Green trace and \(B_K\) for its outgoing far map. The piecewise continuous outgoing field equal to \(U_K\) in the shell and \(U_K-U_D\) outside \(D\) is the single layer with density exactly \(\eta\). Hence
\[
   M_K\eta=g,\qquad B_K\eta=-\Delta .
\]
Set \(a=\langle g,\eta\rangle\). Define the known complex linear functional
\[
 P_D(f)=-4\pi f(d)+2ik\int_{S^2} f(\omega)\overline{F_D(\omega,d)}\,dS.
\]
Green's identity outside \(D\) with \(\bar U_D\), applied to its outgoing field of trace \(-g\) and far field \(\Delta\), gives \(a=P_D(\Delta)\). The flux of the same single layer gives \(\operatorname{Im}a=k\|\Delta\|_2^2\). For any finite real positive strength the trial response and its first derivative are consequently
\[
 F_t-F_K=\frac{t a}{1+t a}\,\Delta,\qquad b_1=a\Delta,\qquad P_D(b_1)=a^2 .
\]
Indeed its scalar density is \(t\eta\langle U_t,\eta\rangle\) and its trace is \(g-t M_K\eta\langle U_t,\eta\rangle\). The physical square root of \(P_D(b_1)\) is the one with positive imaginary part whenever \(b_1\ne0\). Recover \(\Delta=b_1/a\); if \(b_1=0\), the flux identity gives \(\Delta=0\). Thus the *complete* Dirichlet endpoint difference is exactly encoded by a single complex first Born **column**, for arbitrary prescribed nested shapes, even at repeated shell resonances. For a single given finite positive \(t\), setting \(y=P_D(F_D-F_t)\) yields \(\Delta=(F_D-F_t)/(1-ty)\). For the one native input, the infinite-strength interaction reproduces the outer Dirichlet column even though a rank-one operator does not impose the full Dirichlet law for general inputs.

If the unmodified inner column was measured and the reference \(D\) is known, \(b_1=P_D(F_D-F_K)(F_D-F_K)\) is already an exactly computable synthetic statistic. Its construction adds no physical illumination and no information to that measurement. Conversely, knowing only the ordinary column of an unassigned shape does not reveal the physical local-coating derivatives for arbitrary trial pairs. This calibrated result does not establish positivity of \(\|\Delta\|\) for every pair of distinct obstacles.

For two inputs relative to the same reference, put \(Y=b_1-b'_1,\ s=\|\Delta-\Delta'\|_2\). The reconstruction satisfies
\[
 s\le (8\|Y\|_2/k)^{1/3}+(16|P_D(Y)|/k^2)^{1/4}.
\]
Indeed let \(r=\max(\|\Delta\|,\|\Delta'\|)\), reorder so the first input realizes \(r\), and use \(|a|,|a+a'|\ge kr^2\). Then \(s\le\|Y\|/(kr^2)+|P_DY|/(k^2r^3)\). Substitute \(r\ge s/2\) and bound the two summands. Against the zero column alone \(\|b_1\|\ge k\|\Delta\|^3\). The estimate retains the known forward point functional explicitly. Physical full-column data are smooth in observation angle.

## Three positive real reciprocal interactions

Use \(u=\operatorname{Re}\eta,\ v=\operatorname{Im}\eta\). For each \(\xi=u,v,u+v\), use the real symmetric positive surface kernel \(\xi(x)\xi(y)\). Write \(s_\xi=\int_\Gamma g\xi\) and \(b_\xi=-s_\xi B_K\xi\) for its first predicted column. The background Green far-field formula, or bilinear exterior Green reciprocity without conjugation, gives
\[
 4\pi(B_K\xi)(-d)=s_\xi,\qquad s_\xi^2=-4\pi b_\xi(-d).
\]
Thus three backscatter readings give \(s_u,s_v\) up to one common sign, using the square of their sum to fix their relative sign. If both are zero the endpoints coincide. Otherwise \(a=s_u-i s_v\) has strictly positive imaginary part, which fixes the common sign. Any two nonzero members of \(s_u,s_v,s_u+s_v\) for linearly independent coefficient rows recover the corresponding \(B_K\xi=-b_\xi/s_\xi\), and hence \(\Delta=-B_Ku-iB_Kv\). If only one basis vector is needed the same formulas reduce to one real rank-one interaction. This construction needs no recovery of Cauchy data from the far field.

In particular the three complex **backscatter scalars alone** give the exact endpoint discrepancy norm \(\|\Delta\|_2=\sqrt{\operatorname{Im}(s_u-i s_v)/k}\) with the physical sign chosen above. Simultaneous vanishing of the first two backscatter scalars already detects exact endpoint equality. These are measurements or calculations for explicit modified surface laws. A single actual uncoated measurement with a known reference already gives its discrepancy norm by the relative optical theorem.

In fact the three reciprocal backscatter statistics themselves can be synthesized without propagating the measured field inward. Bilinear Green reciprocity on the *fixed outer* wall applied to the outgoing field of trace \(g\) and far field \(-\Delta\) gives \(s_u+i s_v=-4\pi\Delta(-d)\). The conjugated identity gave \(s_u-i s_v=P_D(\Delta)\). These two linear equations express each \(s_\xi\), and hence each predicted \(b_\xi(-d)\), solely through the known reference, the native forward and backward readings and one coherent angular integral of the original column. This does not synthesize the entire three probe columns for an unknown background.

## Eccentric sphere check

Take \(k=1\), outer radius 2 centered at zero, inner radius .5 centered at \((.45,-.25,.17)\), and \(d=(2,1,-2)/3\). A partial-wave solver evaluates the uncoated fields on the outer wall and the inner-background Green far amplitude by mixed reciprocity. It computes three real trial derivatives, recovers the sign from backscatter, and compares five predicted endpoint directions with a direct translated-sphere far-field calculation. All auxiliary direction evaluations belong to the known model; \(d\) is the only physical input. At two quadrature resolutions the reconstructed squared discrepancy was \(39.084664748809\), and \(a=38.032066083649+39.084664748809 i\). The largest observed angular amplitude discrepancy was \(1.3\,10^{-14}\). These are numerical cross-checks of the identities. [Reproduction](conormal-born-eccentric-balls.py)

**What worked.** Using the known outer conormal as the surface density forces the first derivative and the exact endpoint to point in the same far-field direction. Flux and a signed forward measurement determine the missing complex multiplier. Separating the conormal into two real functions makes an independent reciprocal implementation possible. **What failed.** The complex square does not by itself choose a phase branch; forward flux or the signed imaginary part of the recovered conormal pairing is needed. The calibrated kernel is nonlocal. A general local scalar coating does not have this algebraic identity. [Local first Born zero test](soft-nested-distorted-born-and-single-wave-stopping.md) · [Confocal local interaction](confocal-two-born-coefficients-and-stability.md)
