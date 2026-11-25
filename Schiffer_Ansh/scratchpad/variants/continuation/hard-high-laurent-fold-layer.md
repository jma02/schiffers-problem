# The Neumann critical layer of a high Laurent perturbation

In a regular finite Laurent component chart \(g\) of a planar scattering array, perturb \(g\) to \(f_m=g+m^{-P}t^{-m}\). Perturb the other components likewise. Fix a compact positive set of waves; all fields below are the actual coupled physical fields of this array with its prescribed component labels. Here the component under investigation has a **hard** true wall. Write \(F(\theta)=U_g(0,\theta)\), \(a(\theta)=e^{i\theta}g'(e^{i\theta})\), \(T=(P-1)\log m/m\), \(\epsilon=m^{1-P}\), and
\[
           J_0(\theta)=\Im\big(\overline{F'}[F''+k^2|a|^2F]\big).
\]
This quantity is the intrinsic \(\Im(\overline{U_\tau}(U_{\tau\tau}+k^2U))\) times the positive cube of chart speed. The additional term from differentiating the speed is real in this expression.

## 1. The reflected oscillatory forcing at the terminal fold

Let \(r=-s>0\) be the inward depth and \(B=\epsilon e^{mr-im\theta}\). For every fixed real \(C\), uniformly for \(0<r\le T+C/m\),
\[
\begin{split}
 U_m(-r,\theta)&=F(\theta)+o(1),\qquad
       \partial_\theta U_m(-r,\theta)=F'(\theta)+o(1),\\
 r^{-1}\partial_s U_m(-r,\theta)
       &=F''(\theta)+k^2\big[|a(\theta)|^2-
                           \Re(\overline{a(\theta)}B)\big]F(\theta)+o(1).
\end{split}                                                    \tag{1}
\]
On the terminal layers \(|r-T|\le C/m\) the errors in (1) also tend to zero with one derivative in \(m\theta,mr\). Take \(P\) sufficiently large to absorb fixed physical smoothness losses.

Here is a direct approximation. Use \(B_\pm=\epsilon e^{-m(s\pm i\theta)}\) throughout the strip and define
\[
 \begin{split}
 D_1&= k^2 F(\theta)(\bar a(\theta)B_+ +a(\theta) B_-)
                           [-s/(2m)-1/(2m^2)],\\
 D_2&=- k^2F(\theta)\epsilon^2
                        [e^{-2ms}+2ms-1]/(4m^2).
 \end{split}
\]
All three terms of \(U_{\rm app}=U_g+D_1+D_2\) have zero normal derivative at \(s=0\). On complex angular lines the barred coefficients are holomorphic Schwarz extensions of their real-axis values. Put \(T'=T+(C+4)/m,\ L=2T'\), enlarging the additive constant if necessary. Use the same Wiener mode norm \(\sum_n\sup_s e^{w(s)|n|}|\hat u_n(s)|\) as in the [Dirichlet audit](../../soft-high-laurent-return-audit.md), with \(w=T'-s/2\) outside and \(w=T'-r\) inside. On these strips \(\|B_\pm\|=O_C(1)\) since \(\epsilon e^{mT'}=O_C(1)\); its quadratic product is bounded also. All fixed base analytic functions have bounded weighted norms. Their replacement at \(s=0\) costs \(O(T)\) when they are smooth in \(s\) with a fixed analytic angular width. In the equation
\[
 (\Delta+V_m)U_{\rm app}=\mathcal R,\qquad
                V_m=k^2|t g'(t)-B_+|^2
\]
one has \(\|\mathcal R\|=O_C(T)\) on both strips. Indeed \(\Delta\{[-s/(2m)-1/(2m^2)]B_\pm\}=B_\pm\). Its product rule cross terms with \(\theta\)-dependent coefficients cost \(O(T+1/m)\) from one angular differentiation of the oscillation. The normal second derivative of \(D_2\) cancels the \(\epsilon^2 e^{-2ms}F\) term. The difference between \(t g'(t),U_g(s)\) and their frozen wall coefficients costs \(O(T)\). The undifferentiated \(V_m(D_1+D_2)\) and other remainders satisfy the same bound.

For \(R=U_m-U_{\rm app}\), the physical top error at \(s=L\) is \(O(m^{C_0-P})\) in unweighted \(\ell^1\), by fixed-domain exterior stability, plus the negligible top values of \(D_1,D_2\). Take \(P>C_0+6\). The outer mixed Green kernel (Neumann at \(0\), Dirichlet at \(L\)) is bounded by the sum of the free Dirichlet-line kernel estimates with its reflected image. For \(n\ne0\) the usual bounds are \(C|n|^{-1}(e^{-|n||s-t|}+e^{-|n|(s+t)})\) and \(CL\), and the zero mode is bounded by \(L\). Weighted integration gives \(O(L^2)\) in the indicated norm: use the \(CL\) bound for \(|n|L\le1\) and integrate the exponentials for the other modes. The homogeneous top multiplier \(\cosh(ns)/\cosh(nL)\) permits this same width with bounded norm. Thus the zero-order bounded potential is absorbed and \(\|R\|=O(T^3)\), including \(\|R(0)\|_{T'}=O(T^3)\). Inward Cauchy propagation with \(\partial_sR(0)=0\) and the losing weights likewise gives \(\|R\|=O(T^3)\). A reserved angular width \(\ge 3/m\) on the stated real range gives \(\partial_\theta^jR=O(m^j T^3)\) for \(j\le 2\). For \(\partial_s R\) use the derivative of the free cosh propagator and Duhamel: its norm on a slightly smaller reserved width is \(O(mT^3+T^2)\); its angular derivative costs one more \(O(m)\). The equation gives \(\|\partial_{ss}R\|_\infty=O(m^2T^3+T)=o(1)\); as \(\partial_sR(0)=0\) this yields \(\partial_sR/r=o(1)\) uniformly to the wall. At \(r=T+O(1/m)\) the derivatives of \(\partial_sR/r\) in \(m\theta,mr\) tend to zero by the same estimates.

Finally \(\partial_sD_1(-r)/r=-k^2F\Re(\bar a B)\) exactly. The corresponding \(D_2\) term costs \(O(\epsilon^2(e^{2mr}-1)/(mr))=O_C(1/\log m)\) throughout the range; its first terminal scaled derivatives have the same bound. The Taylor coefficient of the base follows from \(\partial_sU_g=0\) and the base PDE. This proves (1).

**What worked.** Forcing the high Fourier mode is nearly resonant with its inward homogeneous exponential and leaves the displayed secular \(sB_\pm\) term. Its normal derivative survives division by \(r\). Discarding the potential perturbation because the real walls are close would give the wrong limiting determinant at the fold.

## 2. A favorable exposed hard mark excludes every rival label

Suppose a sequence of waves, genuine candidate fields and exposed true marks converges to a mark and wave for which \(J_0\ne0\) and \(F\ne0\). It suffices that the freely exposed true arcs contain a fixed open subarc meeting such a mark. Shrink around the mark so \(|F|,|F'|,|J_0|\) are bounded below. The full real pullback continuation equals the hypothetical physical rival on the inward accessible region issuing from the subarc. Soft contact is excluded everywhere in its small fixed angular strip by (1).

Take a zero \(t_c=e^{-r_c+i\theta_c}\) of \(f'_m\) with \(\theta_c\) tending to this mark. Such zeros exist with distance \(O(1/m)\) to the chosen argument and \(r_c=T+(\log |a(\theta_c)|)/m+o(1/m)\), by solving \(tg'(t)=\epsilon t^{-m}\) as in the return audit §9. Set \(X=m(\theta-\theta_c), Y=m(r-r_c)\). Below the terminal layer, \(0<r<r_c-M/m\), the determinant
\[
 D_m={1\over r}\Im(\overline{\partial_\theta U_m}\,\partial_s U_m)
\]
is bounded away from zero on this arc if \(M\) is fixed sufficiently large and then \(m\) sufficiently large, by (1). The whole compact prefix of the ray is therefore accessible after departure, since at a first regular hard contact the two gradients must be tangent and at a critical contact both parameter gradients must vanish.

On bounded terminal windows \(D_m\) converges in \(C^1(X,Y)\) to
\[
             j-c\,e^Y\cos X,\qquad
 j=J_0(\theta_*),\qquad
 c=k^2|a(\theta_*)|^2\Im(\overline{F'(\theta_*)}F(\theta_*)).
\]
Here the exact fold equation pins down the complex phase in \(B\). Choose a real phase \(P_m\) with \(\partial_\theta P_m\) uniformly positive in the window. Its \(\partial_sP_m=O(T)\). At a first regular hard contact one needs both \(D_m=0\) and the derivative of \(D_m\) along the parameter gradient of \(P_m\) to vanish. In the chosen normalization the latter condition is
\[
   (\partial_\theta P_m)\partial_X D_m
                      -(\partial_s P_m)\partial_Y D_m=0 .
\]
This follows by differentiating the determinant along the hard wall and using conformality; dividing by the positive \(r\) does not affect tangency at a determinant zero. At a physical first contact with a critical \(f_m'=0\), the nonzero parameter derivative of \(P_m\) itself is impossible by one-sided boundedness of the actual physical gradient. Consequently all limiting contact points must satisfy \(j-c e^Y\cos X=c e^Y\sin X=0\). Since \(j\ne0\), these points form a discrete set (empty if \(c=0\)).

From the deep prefix \(Y=-M\), every compact path avoiding this discrete set is accessible for large \(m\) by the two contact tests and their uniform convergence. If the exact terminal origin is not in this set, this reaches the free fold and contradicts the chain rule. If it is in the set, reach a small fixed circle about that origin, wholly avoiding other suspect points, from the prefix. For all large \(m\) the whole circle lies in the same open accessible component. Within the circle \(\partial_\theta P_m\) has a strictly positive lower bound. If its enclosed disk contains a point outside that open component, its nonempty inner frontier is compact inside the circle. Every frontier point must be on a regular hard rival wall, since soft and critical contacts were excluded above. Under a local inverse, the frontier there contains and locally coincides with a smooth boundary arc tangent to \(\nabla P_m\). Maximizing the first coordinate \(X\) on the compact frontier contradicts this tangency and the strictly positive first component of the vector field. The whole disk is therefore accessible; its free fold gives the same contradiction. All statements about physical gradients at contacts concern one fixed smooth rival at a time.

**What worked.** The asymptotic determinant may change sign between the wall and the fold, but its limiting zero curves have horizontal tangency only at isolated pairs of coordinates. Even an isolated suspect at the exact fold cannot hide an island: its compact frontier would support a gradient with strictly monotonically increasing horizontal coordinate.

## 3. Arbitrary exposed marks and componentwise labels

For every hard true wall of the fixed finite Laurent base and every wave of the prescribed compact set, assume
\[
    (F,F')\ne(0,0),\qquad (F',F'')\ne(0,0)
          \quad\hbox{at all marks},\qquad
                     J_0\not\equiv0\quad\hbox{on that wall}.                \tag{2}
\]
Then every mixed same-column rival **contains** the perturbed true array, which may itself have arbitrary fixed soft and hard component labels. A soft exposed component is covered by [the two-polynomial proof](../../soft-high-laurent-mixed-side-cells.md). For a hard exposed component, take the full open angular interval on the true wall outside the rival containing a freely exposed mark. Equality with the rival propagates along the whole interval from the initial physical germ; the true parameter map is conformal on a neighborhood of the true wall. If the entire component is free, choose a favorable mark at once.

At an endpoint of a proper exposed interval the rival has a wall. On a soft rival wall the perturbed hard trace \(F_m\) must vanish. On a hard rival wall one must have \(F_m'=0\). Indeed if a real tangential derivative is nonzero, the corresponding real gradient of the true-field continuation is nonzero and tangent to the true wall. It is also tangent to the rival wall on its local adjacent fluid side by physical equality. This uses the full local one-sided neighborhood of the rival's first contact, where the analytic true continuation exists and agrees by unique continuation from the approached open subset. The uniqueness of the local integral curve through this nonstationary point forces both walls to agree on a neighborhood of the endpoint, incompatible with the intervening free interval.

Pass to a limiting wave and a fixed component when considering any failing sequence. By (2), the zeros of \(F\) and \(F'\) are disjoint and simple as maps of the single real angle, in the sense that at a zero some real derivative is nonzero. In disjoint fixed intervals about these finitely many points, \(C^2\) physical trace convergence gives at most one zero of either \(F_m\) or \(F_m'\) in each, and none elsewhere. Hence a proper exposed interval has a subsequential open interior limit of positive length. This includes a whole circle minus one point. On that limiting interval the analytic finite-Laurent base has \(J_0\ne0\) somewhere, by (2), and then \(F\ne0\) at some such point. Section 2 gives the contradiction.

**What worked.** The endpoints of a hard exposed arc are detected by two simple boundary tests, one for each possible contact label. Uniform simplicity suffices to prevent a shrinking interval; the fold analysis is then needed only at favorable marks. **Unconditional strict-burial variant.** For a fixed wave with a freely exposed *complete* hard wall, only \(J_0\not\equiv0\) on that component is needed. The simple endpoint conditions are unnecessary.

In particular start from **any** fixed regular finite Laurent array, prior to any generic selection. For every true labeling and every band wave, \(m\) sufficiently large excludes any strictly buried mixed rival. If there is a soft true wall, use its favorable-conormal proof in the return audit §9. Otherwise the measured momentum identity on the pure hard array gives a nonzero tensor equal to the sum of the integrals of the planar hard-wall density \(-j\,\tau\) against the solid normals. Indeed its far-field form is \(k^3\int(\theta\theta^t-dd^t)|F_{\rm far}|^2\); its \(d\)-direction quadratic form is strictly negative since a nonempty hard obstacle has a nonzero analytic pattern. Thus \(j\ne0\) at some mark on at least one component, and one may ensure that the trace is nonzero there by moving slightly. A strictly buried candidate leaves that whole wall free. Take finite parameter covers on the compact band and handle the finitely many labelings with the common large \(P,m\). [Wall momentum identity](../../plane-wave-wall-momentum-tensors.md)

## 4. Selecting finite Laurent walls when the true labels are also unknown

For a smooth reference \(D_*\) with a fixed true labeling impose the following compact-band physical conditions:

* no exterior common soft or hard arc, and no exterior complex \(U=\nabla U=0\);
* on each soft component, only simple zeros of its complex conormal;
* on each hard component, the first two jet inequalities in (2), and no open interval on which \(j=\Im(\overline{U_\tau}(U_{\tau\tau}+k^2U))\) vanishes identically.

The absence of proper **containing** mixed rivals is open at such a reference in a sufficiently high fixed smooth topology. The confinement, Hausdorff wall limit and positive-diameter free-trajectory argument of [the exterior stability proof](../../soft-containing-mixed-stability.md) apply directly. Here are the modifications when hard true components are present.

* A positive-diameter wall limit wholly on the true boundary lies on one component and contains an interval of that component. If the true wall is soft, a hard limiting wall is excluded by transverse flow as previously. A soft limiting wall stays within the shrinking solid offset of this *individual* true component, since its Jordan offset has connected complement. It therefore contains no other true component. If it contains this soft component, or if it contains none, the difference is a nonempty Dirichlet room of uniformly positive area. Its area tends to zero because its inner and outer boundaries are close to this true wall in the containing case. In the satellite case, if its area did not tend to zero it would have to enter the interior of the true component as the outer wall shrinks onto it, which containment by another disjoint rival component prohibits. Thus the same contradiction holds.
* If the true wall is hard, a soft limiting wall would make \(U=0\) along a hard true interval, impossible by physical Cauchy uniqueness. For a hard approaching wall, choose on the limiting interval a point with \(j\ne0\). In ordinary oriented normal/tangential coordinates the outward derivative of the determinant \(J=\det(\nabla\Re U,\nabla\Im U)\) on the wall is \(\pm j\): use \(\partial_\nu U=0\), \(\partial_{\nu\nu}U=-\partial_{\tau\tau}U-k^2U\), and the zero normal component in the derivative of the tangent/normal frame. The determinant vanishes identically on every exact hard true wall. Uniform \(C^2\) convergence up to the varying smooth boundaries therefore gives a physical half-neighborhood in which \(J_j=0\) only on the true wall. Any approaching hard rival wall must coincide with the true wall on a local patch there. If it is a disjoint satellite outside the true component, another rival component containing this true component precludes contact. If the rival component contains the true one, same-sided hard contact propagates around the whole component by the existing planar contact lemma, giving complete coincidence and contradicting selection of a distinct component. [Planar contact and containing-wall classification](../../planar-mixed-hausdorff-isolation.md)
* A shrinking hard satellite lies entirely in the physical true fluid, and its zero mean plus two stationary points for each real phase give \(U=\nabla U=0\) at its limit, as before. On a true hard wall this would require \(F=F'=0\), excluded by (2). On a true soft wall the simple conormal saddle still excludes collapse. A shrinking soft satellite entirely in the fluid is excluded by Faber–Krahn.

The stated conditions may be achieved arbitrarily near any smooth reference. The exterior tests and the soft-boundary jet follow [the proof for soft references](../../soft-containing-mixed-stability.md), §3, using the remote Hessian for the actual label of the active patch. For the true hard trace output instead, a real covector on \(F,F',F''\) corresponds to an outgoing adjoint with **Neumann** boundary distribution given by the corresponding complex linear combination of \(\delta_x,\partial_\tau\delta_x,\partial_\tau^2\delta_x\), up to nonsingular scalars and lower-order coordinate terms. Green reciprocity gives this distribution by transposition, as for the soft conormal outputs. The active remote patches avoid the marked points and carry the same regular physical kernels as in [the two-type remote Hessian proof](../../all-waves-both-wall-types.md). The singular prescribed boundary distribution prevents smooth continuation as a constant multiple of the conjugate physical field. Thus the two-stage submersion argument applies to these boundary functionals as well. The two complex jet pairs in (2) each impose four real conditions on a three-dimensional nuisance space (angle, frequency, incidence).

For the zero-interval test on \(j\), use three distinct fixed marked points with \(|F'|\) bounded below. At each the linearization of \(j\) has a nonzero top coefficient on the opposite real tangential second derivative, since \(F'\ne0\). The three corresponding boundary distributions are independent because the supports differ. Nonlinear second-output derivatives add only smooth finite-rank kernels on the remote patches. There are three real equations on two wave parameters, so each fixed triple with specified positive thresholds can be eliminated by the same two-stage argument. Take countably many triples of distinct rational marks in component coordinates and positive thresholds. An interval with \(j=0\) contains such a triple: a hard trace cannot have \(F'=0\) on an open interval, since its complex constant value would give zero Cauchy data for a real phase. The finite-labeled arrays admit only finitely many assignments, so the same smooth references can satisfy all of these conditions simultaneously for **every** true labeling.

In the remote variations use local material marks and local arclength derivatives on the untouched marked patches. Global exterior Riemann-angle marks need not stay fixed under distant shape changes. This convention preserves the two jet-pair zero tests and the \(j\) test under every regular reparametrization; the final finite-Laurent inner calculation expresses the same conditions in its independent conformal angle.

Approximate this smooth reference by finite Laurent charts for each component in the topology required for containing-rival stability and the jet-pair inequalities. For the last condition in (2) only nonidentity on each *whole* finite Laurent component is necessary. It persists for these approximants: for each wave and each original wall some mark has \(j\ne0\); cover the compact wave set with finitely many such marked tests with strict margin, including all components and labelings. Choose the Laurent approximation close enough to preserve them. The perturbed charts \(f_m\) can then be chosen with a single \(P\) and \(m\) handling all finitely many true assignments and the full compact wave set, and remaining inside each of the containing-rival exclusion neighborhoods.

Consequently **finite multicomponent planar Laurent-parametrized analytic obstacles identified by each individual wave in a chosen compact positive band, simultaneously for every true assignment and among all admissible unknown-label rivals, are dense in each prescribed finite smooth topology**. Once the footprint is equal, a changed label gives zero physical Cauchy data on that component. The construction uses no random choice. It chooses the original smooth references and finite coefficients existentially, and addresses a preassigned compact band.

In fact all Laurent coefficients can be chosen in \(\mathbb Q+i\mathbb Q\). After truncation only finitely many coefficients vary, and all conditions enforced at the finite-base step (including the finitely covered strict detector for \(J_0\)) hold in real open neighborhoods. Approximation of the leading coefficients, translations and negative Laurent coefficients by rational complex numbers thus preserves them, along with ordinary exterior univalence and disjointness. Choose \(P\) a sufficiently large integer, so the appended coefficient is rational too. This is an exact coefficient class for the dense existence statement; no effective search cutoff for its successful members is supplied.

**What worked.** A simple conormal saddle excludes collapsing Neumann rooms at soft walls, and the trace-value/derivative test excludes them at hard walls. Along a sizeable hard–hard near contact the true determinant's simple normal derivative gives uniform separation away from the exact wall. The same scalar \(j\) supplies this exterior separation and the inward fold test, with distinct arguments on its two sides.
