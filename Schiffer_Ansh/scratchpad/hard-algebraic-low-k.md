# Static streamline rigidity beyond rational exterior charts

The [rational one-wave low-frequency theorem](hard-rational-low-k.md) extends to the following true planar analytic hard Jordan shapes. The comparison is against every admissible \(C^2\) hard obstacle with connected exterior.

* The normalized exterior map \(f\) is single-valued and holomorphic on the sphere apart from finitely many ordinary poles and isolated singularities. There is an ordinary pole \(b\ne0,\infty\) in the open unit disk. Then one traveling plane wave identifies the true obstacle for all sufficiently small \(k>0\), with a threshold uniform in all directions.
* The normalized map \(f\) is an algebraic germ with an ordinary or Puiseux pole above some \(b\ne0\) in the open unit disk on every determination there. Then the same conclusion holds for each direction outside an explicit finite set, uniformly for directions in compact subsets of the passing set. A simpler location condition below gives **all directions**, including for a concrete nonrational algebraic exterior map.

The normalized map is always assumed regular and univalent on the physical closed exterior. The additional pole condition is a convenient sufficient condition which guarantees a first contact with an unrestricted nested rival. The finite-exception rule concerns directions, and has no probabilistic interpretation.

## Experiment 1. Isolate two independent square-root monodromies

As in the rational proof put \(Z=\bar d t+d/t\), \(F(Z)=f(t(Z))\), \(X=a\Re Z\), \(Y=-|f(t)|^2/4+\Re H(t)\), and \(P=tH'\). The complexified second static Neumann condition on a horizontal streamline \(\Im Z=c\) is
\[
 2(H_Z-H_Z^*(Z-2ic))=
 F'(Z) F^*(Z-2ic)-F(Z)(F^*)'(Z-2ic).                    \tag{1}
\]

In the single-valued case \(P\) is single-valued outside a finite parameter set. On the exterior it is the derivative of the exterior harmonic correction times \(t\), holomorphic with at most polynomial growth at infinity. On the inner disk use \(P=\tfrac12t(f'h-fh')-P^\#\), \(h=f^*(1/t)\); \(P^\#\) there is its reflected exterior germ. These agree through a wall collar and provide the desired continuation away from the finitely many isolated singular parameters and their reciprocal conjugates. Neither \(H\) itself nor its periods need be single valued. Exclude the preimages of all the isolated singularities of (1) from the common biquadratic cover for \(Z\) and \(Z-2ic\). This removal of finitely many fibers leaves it connected; the two involutions act on the resulting domain after removing whole fibers. Each unshifted function is single valued on its own quadratic cover, and each shifted function on the other. Taking the two independent differences in (1) gives the same impossible Wronskian and sign change as in the rational proof, for every \(c\ne0\). Allowed isolated essential singularities do not change this monodromy.

For algebraic \(f\), let \(E\) contain its finite branch and pole parameters on every sheet, their reciprocal conjugates, and \(0,\infty\). Define the finite set
\[
 \Sigma_d=\{-2,2\}\cup
        \{\bar d t+d/t:\ t\in E\setminus\{0,\infty\}\}.
\]
Both the unshifted function \(F\) and \(H_Z\) admit continuation along every path avoiding \(\Sigma_d\), with every sheet regular away from this set and infinity. For \(H_Z\) this does not require algebraicity. In the parameter variable put \(Q=t(f'h-fh')/2\); \(Q\) is algebraic with singularities only in \(E\). On a wall collar \(P+P^\#=Q\). The exterior germ \(P\) is single valued on the outer hemisphere, and \(P^\#\) is single valued on the inner hemisphere apart from zero. Around any inner based loop the change of \(P\) is the algebraic germ change of \(Q\). Around any outer based loop the change of \(P\) is zero. Thus arbitrary loop words return \(P\) plus a finite sum of freely continuable algebraic germs. Subdivision into one-sided paths joined along the common collar gives its continuation along all paths omitting \(E\). Dividing by \(tZ'(t)\) gives the asserted continuation of \(H_Z\). Including all sheets' exceptional parameters in \(E\) ensures that a loop encircling an ordinary point outside \(\Sigma_d\) acts trivially on all determinations. The same conclusions apply to the shifted conjugate with singular set \(2ic+\overline{\Sigma_d}\).

It suffices that for **each** real \(c\ne0\), \(\Sigma_d\) lacks at least one member of the pair
\[
                      2+2ic,\qquad -2+2ic.                 \tag{2}
\]
Choose the corresponding sign \(s\in\{2,-2\}\). Then \(s\notin 2ic+\overline{\Sigma_d}\) and \(s+2ic\notin\Sigma_d\). The unshifted \(F\) has a genuine simple transposition about \(s\) on the sheet reached by going first back to the regular physical conformal collar, then around the appropriate \(t=\pm d\). Indeed the \(t\)-coordinate of \(F\) interchanges its two roots at \(s\), while \(f'\ne0\) there. One can perform that path from the initial branch of the proposed physical arc: reverse its fixed continuation path to the wall and use a small path within the physical collar, perturbing the stems to avoid all finitely many additional singular values of both sides. Any extra crossings of the \(Z\) critical values may be avoided by small detours in the regular \(t\)-charts, preserving the selected continuation. The resulting based loop acts trivially on both shifted functions on **every** sheet, since the latter are regular over its center. In the same manner a loop about \(s+2ic\) interchanges the two appropriate shifted \(F^*\) germs and fixes every unshifted germ. Taking the two differences in (1) yields \(A'B-AB'=0\), where both \(A,B\) are nonzero. Their ratio is constant, but repeating the first local transposition negates only \(A\). Thus (1) cannot hold on a nonzero-height physical arc.

The sufficient test (2) fails for at most finitely many incident directions for each fixed \(f\): a failure requires \(\Re(\bar d t+d/t)=2\) or \(-2\) for some \(t\in E\setminus\{0,\infty\}\). For fixed such \(t\) this real part is \((|t|+|t|^{-1})\cos(\arg t-\arg d)\), giving finitely many choices. This overcounts the exceptional set. If all nonzero finite parameters in \(E\) are on one ray from the origin, their real parts after this projection all have the same sign or are all zero. They cannot supply both members of (2) for any \(c\ne0\). In that case the conclusion applies to every incident direction.

**What worked.** The algebraic exterior harmonic derivative can be multivalued, but its singularities still occupy a specified finite set on the parameter sphere. Two simple geometric branch loops which act independently on the two sides of (1) suffice. **Where it stops.** When the branch sets block both of the indicated loops for a particular direction and height, the argument supplies no classification of that height. An unrestricted natural boundary can prevent continuation of either sheet to the required branch loops.

## Experiment 2. Reach an interior pole without global rational properness

Assume for a contradiction a family of low-frequency strictly contained rivals \(K_j\) as in the rational proof. The uniform fixed-shape phase and collar results still apply. Choose a compact inner parameter path in one open half-disk adjacent to the true circle, staying off the incidence diameter, all branch or singular parameters, all poles and all zeros of the reached \(f'\). End near a pole \(b\ne0\) on a determination on which \(f\to\infty\), where the nearby image already lies outside the fixed true obstacle. If every determination at \(b\) has a pole, the desired determination is reached along any generic path to it inside the appropriate half-disk. If \(b\) lies on the diameter choose either adjacent side. Alternatively, for a given direction it suffices that one such pole determination is reachable in an adjacent half-disk. In the single-valued isolated-singularity case the zeros of \(f'\) on a compact pole approach are isolated and can also be avoided.

If no physical first contact with \(K_j\) occurred along the path, the further short path into a punctured neighborhood of the pole would remain in the physical exterior of \(K_j\) because its entire image stays outside \(D\). This contradicts the split Neumann boundary condition. More explicitly, continue the actual competitor field \(V(z,w)\) in the independent physical exterior coordinates \((f(t),h(t))\). The coordinate \(\overline{h(t)}=f(1/\bar t)\) always belongs to the physical true exterior, hence to the rival exterior along this inner path. Starting at its true-wall point \(f'V_z=h'V_w\) by the true Neumann condition and equality of physical fields. The split equality therefore continues up to and about the punctured pole neighborhood. At \(b\ne0\) its \(h\)-coordinate is a finite exterior point. In a local Puiseux parameter \(\xi\) with \(f\sim C\xi^{-m}\), choose a ray on which the modulus of the incident exponential grows as \(e^{c_1 |f|}\), \(c_1>0\). The compact physical layer for the rival and its first characteristic derivatives have size at most a polynomial in \(|f|\) times \(e^{C_1\sqrt{|f|}}\) there, because the other characteristic stays bounded and separated from the conjugate source contour. Any finite transported logarithmic branches satisfy the same bound. The incident contribution to \(f_\xi V_z-h_\xi V_w\) contains a nonzero factor of order \(|\xi|^{-m-1}\) from \(f_\xi\), while \(h_\xi\) stays bounded. This is impossible. Each individual rival has finite layer constants; uniform control of those constants in \(j\) is unnecessary since the contradiction is taken at fixed \(j\) at the end. [Split exterior layer estimates](joint-exterior-winding.md)

Consequently every rival hits the fixed compact truncated physical image, with a first contact away from the true wall by the uniform collar. On the fixed path the \((k,k^2)\) expansion and its derivatives continue by the compact Goursat calculation of the rational proof: it requires only the reached analytic \(f\)-germ along the path and the physical outer reflected branch, with analytic coefficients bounded on compact neighborhoods. A limiting first contact gives a common static Neumann arc off the incidence diameter, which Experiment 1 excluded. This proves the stated low-frequency result, uniformly in every compact family of directions where the corresponding limiting direction passes.

As a nonrational algebraic example take
\[
 f(t)=t+\frac{i}{100(t-1/4)}
          +\frac1{100}\big(\sqrt{1-(1/3)/t}-1\big),
\]
using the physical square-root branch with value \(1\) at infinity. Subtracting \(t\), the divided difference on the closed unit exterior has modulus bounded by
\[
    \frac{1/100}{(1-1/4)^2}
        +\frac{1/300}{2\sqrt{1-1/3}}<1 .
\]
Here \(\Re\sqrt{1-(1/3)/t}\ge\sqrt{1-1/3}\). The map is therefore regular univalent there. Every determination is polar at \(1/4\), and all finite nonzero branch/pole parameters and their reciprocal conjugates are positive real. The result holds for this true shape uniformly in every incident direction.

A single-valued example with an essential singularity is
\[
 f(t)=t+\frac{i}{100(t-1/4)}
          +10^{-3}\big(\exp(1/(t+1/4))-1\big).
\]
Its exterior divided-difference remainder is at most
\((1/100+10^{-3}e^{4/3})(1-1/4)^{-2}<1\).
The distinct ordinary pole \(1/4\) and essential singularity \(-1/4\) satisfy the first version of the theorem.

**What worked.** An accessible inner pole in one characteristic and a bounded physical value in the other force a wall crossing on one fixed compact curve. This works with genuine multivalued algebraic maps and with isolated essential singularities elsewhere. **Where it stops.** If all finite sheets of \(f\) lack an accessible noncentral pole, this particular first-contact construction is unavailable.
