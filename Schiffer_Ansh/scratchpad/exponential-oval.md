# Strictly nested planar obstacles with a transcendental analytic outer wall

Fix the prescribed wave number \(k>0\) and one traveling plane wave with arbitrary direction \(d\). The rivals below are arbitrary admissible strictly smaller obstacles, including disconnected rivals, unless a separate hypothesis is stated. There is no common rotational symmetry or incidence averaging.

## 1. Prescribed roots on nonalgebraic analytic walls

Let \(f(z)=P(z)e^{Q(z)}\), \(P,Q\) nonconstant complex polynomials, and let \(D\) be a bounded regular Jordan component of \(\{|f|<R\}\) containing every root of \(P\). For a matching rival \(K\Subset D\), every root lies in \(\overline K\), for soft or hard boundary conditions.

Write \(f^*(w)=\overline{f(\bar w)}\). The complexified outer wall satisfies \(f(z)f^*(w)=R^2\). With \(w\in D^*\setminus\overline K^*\), the continued \(z\) satisfies \(|f(z)|>R\), automatically staying exterior to \(D\). The only nonzero critical values of \(f\) come from its finite critical-point set, given by zeros of \(P'+P Q'\). Its inverse continues along every piecewise smooth compact target path missing zero and these values. Indeed outside a large disk \(|f'/f|=|Q'+P'/P|\) is bounded below by a positive constant, so an inverse lift can have only bounded Euclidean length there along a path of bounded logarithmic length \(\int|dt/t|\). It cannot escape to infinity at a finite point of such a path. Any remaining obstruction in a compact set is an ordinary critical value.

If \(a\in D\setminus\overline K\) is an omitted root, take an access path for \(w\) from the outer wall toward \(\bar a\), avoiding the discrete bad preimages and all other roots, and lift \(z\) as above. On its approach \(|f(z)|\to\infty\), hence \(|z|\to\infty\). For a large fixed \(T\), all nearby values \(|f(z)|>T\) allow continuation of a chosen inverse \(w\) in a small ball about \(\bar a\), allowing the finite ramification at the omitted root. There is access from some large \(z\) to a whole interior ray of a positive sector of \(\Re Q(z)\), staying in \(|f|>T\). To check this, on \(|z|=r\gg1\),
\[
 r^{-\deg Q}\log |f(re^{i\theta})|
    =\Re(Q_{\rm lead} e^{i(\deg Q)\theta})+O(r^{-1}+r^{-\deg Q}\log r)
\]
uniformly, with the same convergence in the angular first derivative. The superlevel arcs on each large circle are the intervals about the positive maxima of this cosine: away from its simple zeros their signs are fixed, and near those zeros the angular derivative has fixed nonzero sign. Rotate within such an interval to a chosen interior direction, then go radially to infinity. There are finitely many sectors and an open range of directions in each.

Choose a direction on which \(|\Im(d_-z)|\ge c|z|\), \(d_-=d_1-id_2\). The continued incident wave, or the continued reflected conjugate of the same measured physical field, then grows like \(e^{c'|z|}\). Both enjoy the same homogeneous wall condition. The compact-source Hankel layers cost at most a polynomial times \(e^{C\sqrt{|z|}}\), since \(w\) stays in the source-free ball and \(z\) tends radially to infinity. Branches of \(w-\bar y\) stay bounded in argument there even if \(w\) winds about \(\bar a\); \(z-y\) has bounded argument on the ray. For a hard wall use the differentiated trace \(U_z-w'(z)U_w\); implicit differentiation gives \(w'=O((1+|z|)^{\deg Q-1}|w-\bar a|)\to0\). Its incident coefficient therefore tends to a nonzero constant. This proves the root assertion.

These ovals are genuinely nonalgebraic. If a wall arc belonged to an irreducible complex algebraic curve, on its compact normalization \(Q(z)+Q^*(w)\) would be meromorphic and its exponential would equal the meromorphic \(R^2/(P(z)P^*(w))\). A nonconstant meromorphic function on a compact curve has a pole, whose exponential is essential. Thus \(Q(z)+Q^*(w)\) would be constant, making \(\Re Q\) constant on the arc and hence on the whole real-analytic outer Jordan wall. The interior maximum principle would force \(Q\) constant.

**What worked.** The exterior inverse now has infinitely many sheets, but finite logarithmic target length prevents escape at finite nonzero regular values. Inside a positive sector, a root can still be detected by the different exponential orders of the incident and compact-source fields.

**Where it stops.** The root statement by itself does not force an arbitrary connected rival to contain all material between roots.

## 2. Winding-neutral loops survive the infinitely sheeted inverse

Write \(K_j\) for the connected components of \(K\), \(F_j\) for their physical layer far fields and \(F=\sum_j F_j\). Let \(r_j\) be the root counts with multiplicities in \(\overline K_j\), so that \(\sum r_j=\deg P\). Then for every integer vector \(m\) with \(\sum_j m_j r_j=0\), the Herglotz field with density \(\sum_j m_j F_j\) satisfies the homogeneous outer wall condition.

The needed inverse-monodromy fact follows from the continuation result in experiment 1. The restriction over the target plane punctured at zero and its finitely many nonzero critical values is an unbranched covering: every finite path lifts, and over a simply connected disk of regular values its inverse germs form disjoint holomorphic inverse branches by the monodromy theorem. A small loop about a single nonzero critical value acts by a permutation of finite support on the inverse fiber. To see this choose the access path into a punctured disk about that value and continue each germ radially to the center. A finite endpoint exists by the same logarithmic-length bound at infinity; branches ending at a regular preimage extend across the target disk there and give trivial local monodromy. There are finitely many critical preimages and their local degrees are finite. A loop of zero winding about zero is a finite product of conjugates of loops about the nonzero critical values, by the fundamental group of a finitely punctured plane. Its permutation therefore has finite support and finite order. There is no claim that the full inverse permutation group is finite.

Realize \(m\) as the windings of one based \(w\)-loop inside \(D^*\setminus\overline K^*\), concatenating access paths and component collars. Avoid preimages of all critical values for \(R^2/f^*(w)\) by arbitrarily small detours; every required preimage set on a compact path is finite. Connect the base back to a regular physical wall point. The target winding of \(R^2/f^*(w)\) about zero is \(-\sum_j m_jr_j=0\). Repeat the loop \(L\ge1\) times to close its \(z\)-lift using the finite-order fact. The \(z\)-loop lies outside \(\overline D\), so winds with one common integer about all roots of \(P\) and all inner components. Its \(f(z)\) winding is zero; since \(e^Q\) has a global logarithm and all roots lie in \(D\), that integer is zero. The continued kernel windings for sources on \(\partial K_j\) are exactly \(Lm_j\). The logarithmic Hankel monodromy gives the claimed entire Herglotz trace, first on an open outer arc and then on its whole connected wall. Its physical pairing also gives \(\langle F,\sum_j m_jF_j\rangle=0\). The normal differential gives the hard version. [Physical winding and Herglotz pairing](joint-exterior-winding.md)

In particular \(nF_j-r_j F\), \(n=\deg P\), all give homogeneous outer Herglotz fields. The nonzero physical layer columns \(F_j\) are linearly independent by gluing any putative zero combination through individual solids and free-space radiation uniqueness. Every root-containing component is nonzero since deleting a dark one would leave a smaller rival omitting a root. Hence for \(t\) root-containing components the outer eigenspace at \(k^2\) must have dimension at least \(t-1\). More generally the same rank bound applies to the number of all *nonzero* components: on the index set with nonzero columns choose vectors satisfying one weighted linear constraint and extend by zero.

If the roots form a \(\delta\)-net of \(\overline D\), the [connected zero-continuum Poincaré argument](joint-exterior-winding.md) gives for a Dirichlet collision
\[
      1\le C k^2 (t+1)^3\delta^2,\qquad
      t\le 1+N_{B_b}(k^2),\quad \overline D\subset B_b.
\]
Consequently for any finite upper frequency this excludes *every strictly smaller admissible rival* once the planted mesh is sufficiently fine, with no unknown component count. To realize examples, start from the weighted Faber construction in [the density theorem](lemniscate-density.md) using a mesh with strict margin. Multiply its polynomial by \(e^{\epsilon Q}\) with any fixed nonconstant polynomial \(Q\). On a fixed collar the defining function and its derivatives converge to the original as \(\epsilon\to0\); the perturbed regular wall is a single graph there, with all roots inside its bounded component. Although far unbounded sublevel components now exist, a fixed enclosing collar contour remains strictly above the level and separates them. The net and no-protrusion neighborhood persist. Thus nonalgebraic analytic walls with no algebraic boundary arc are dense with the same simultaneous finite-band uniqueness conclusion.

**What worked.** Only zero-winding target loops are required to compare the source components. Infinite monodromy around the asymptotic value zero does not prevent returning such loops after finitely many repetitions.

**Where it stops.** The mesh criterion still depends on the largest wave number under consideration. It does not imply uniqueness of arbitrary analytic reference walls.

## 3. A single-root oval forces a positive-area convex core at every frequency

Set \(f(z)=z e^{z^q}\), \(q\ge3\), \(r_*=(qe)^{-1/q}\), and fix \(0<R<r_*\). Its bounded sublevel component \(D\) about zero has a regular analytic Jordan wall and \(f\) is conformal onto \(|t|<R\) there. Indeed solve \(Z e^Z=q t^q\), \(Z=q z^q\). On \(|Z|=1\), \(|Ze^Z|\ge e^{-1}\), so Rouché gives exactly one root of \(|Z|<1\) for \(|t|<r_*\). This root is analytic and \(z=t\exp(-Z/q)\) is its physical inverse. The continuation is regular on the closed subdisk \(|t|\le R\), and \(|Z|\) cannot reach one from that component in the sublevel. The \(q\) simple critical values are \(v_j=r_* e^{i(2j+1)\pi/q}\).

Let \(r_\#\in(0,q^{-1/q})\) solve
\[
             r_\#e^{-r_\#^q}=R^2/r_*.
\]
Every matching strictly inner obstacle \(K\), of any shape or component count, must intersect *each* closed radial segment from radius \(r_\#\) to the true wall at angle \((2j+1)\pi/q\). In particular
\[
                   \overline B_{r_\#\cos(\pi/q)}
                          \subseteq\operatorname{conv}\overline K .
\]
The latter follows by testing the support function in every direction and using the nearest one of the \(q\) ray angles. The conclusion holds for either boundary condition at every prescribed \(k,d\). The rival never has to be rotationally symmetric.

To prove the ray test, use the reflected \(w\)-segment corresponding to a missed physical one. In \(t=f(z)=R^2/f^*(w)\) this is the straight radial segment from the physical value of modulus \(R\) to the critical value \(v_j\); on the selected rays \(r\mapsto r e^{-r^q}\) is strictly increasing up to the first critical point. A small terminal \(w\)-loop around the interior endpoint and the reverse access path avoid all sources and exchange the principal \(z\)-inverse with the other local critical sheet. The simple critical is genuinely on the principal branch since its \(Z\)-coordinate decreases to \(-1\) on the negative real axis as \(q t^q\) approaches \(-1/e\) from the right. At every step \(|f(z)|\ge R\) keeps \(z\) outside the true open \(D\), hence clear of the strictly inner sources. At the base the new \(z\) sheet is nonprincipal.

Travel repeatedly, in each orientation, on \(|t|=R\) with \(w\) on its physical inverse oval \(f^*(w)=R^2/t\). At the endpoints \(w=w_0\); on the new sheet \(Z_m=q z_m^q\) satisfies \(\Re Z_m<-1\) throughout every loop. For \(|q t^q|<e^{-1}\) the sole root in \(|Z|<1\) is principal and no root has \(|Z|=1\); on all others \(\Re Z=\log|q t^q|-\log|Z|<-1\). Use a logarithm of \(Z\) with argument in \((\pi/2,3\pi/2)\). As \(t\) turns \(m\) times, \(\Im(Z_m+\log Z_m)=2\pi q m+O(1)\). Consequently \(|Z_m|\asymp |m|\) and \(\Re Z_m=-\log |m|+O(1)\). The chosen \(q\)-th root \(z_m\) stays in one fixed angular sector of opening \(\pi/q\), since \(Z\) stays in that halfplane. Its two limiting directions for \(m\to+\infty,-\infty\) are the two edges of this sector. Their separation \(\pi/q\) is neither zero nor \(\pi\), so on at least one tail \(|\Im(d_-z_m)|\gtrsim |z_m|\). Use the physical or conjugate-reflected total field to obtain incident magnitude at least \(e^{c|z_m|}\).

The continued compact-source layers at these endpoints have modulus at most \(C(1+|m|)^C e^{C\sqrt{|z_m|}}\). Indeed \(w_0\) has a fixed positive clearance. Each real \(w\)-turn winds once about all sources. The \(z\)-path eventually stays well outside their compact support in one fixed sector, with bounded logarithmic argument for every \(z-y\). Thus the only possible large Hankel monodromy coefficients are linear in \(|m|\); standard sector bounds at the endpoints give the remaining exponential. The hard wall differential can be taken with \(w\) as parameter. At \(w_0\), \(z'_m=-(f^*)'(w_0)R^2/[(f^*(w_0))^2f'(z_m)]\) is \(O(|z_m|^{1-q})\), since \(f'(z_m)=f(z_m)(qz_m^{q-1}+1/z_m)\). Its incident normal factor \(d_-z'_m-d_+\) tends to \(-d_+\ne0\). The scattered differential still satisfies the stated bound. Since \(|m|\asymp |z_m|^q\), the zero trace or normal differential is impossible. This proves the ray claims.

**What worked.** Returning to the same physical \(w\) after switching an inverse critical sheet produces an unbounded sequence of actual \(z\)-arguments. The growth term from repeated Hankel monodromy is polynomial; the incident plane wave dominates it. Critical points provide \(q\) constraints even though \(P\) has just one root.

**Where it stops.** The argument forces intersection somewhere on each indicated segment. A missed inner endpoint alone need not give an access path on the principal sheet if the rival blocks the segment. The convex hull conclusion does not fill gaps between material from different components.

## 4. Removing all symmetry while retaining the positive-area core

Fix \(q\ge3,R<r_*\), and \(\theta/\pi\) irrational. Set \(f_\epsilon(z)=z\exp(z^q+\epsilon e^{i\theta}z)\) with sufficiently small real \(\epsilon\ne0\). The bounded component \(D_\epsilon\) near \(D\) is a regular Jordan wall containing its sole root. Its Riemann map onto \(|t|<R\) is \(f_\epsilon\), since its degree is one by the argument principle and the degree equals the multiplicity of zero. The physical inverse on and near \(|t|\le R\) and the perturbed simple critical values \(v_{\epsilon,j}\) vary continuously, by local holomorphic inverse charts and compactness.

For each \(j\), take the target segment \(R e^{i\arg v_{\epsilon,j}}\) to \(v_{\epsilon,j}\). The principal \(z\)-inverse reaches the simple critical there: on a shortened compact access segment this follows by continuity, and in a fixed small terminal disk the two colliding summands remain a single two-sheeted local cover of the moved critical value. The other critical values stay away. The physical reflected \(w\)-access arc is the inverse of \(R^2/t\) by \(f_\epsilon^*\) along that segment. Its distance from the corresponding radial segment of experiment 3 tends to zero uniformly, and the physical arc is inside the outer wall except at its start.

After switching sheets the two tails on \(|f_\epsilon(z)|=R\) again tend to infinity along directions differing by \(\pi/q\). Here are details of the needed stability at infinity. At \(\epsilon=0\) the nonprincipal level arcs used in experiment 3 have two ends in the adjacent limiting directions specified there. On a sufficiently large fixed circle \(|z|=L\), the equation \(\log|f_\epsilon|- \log R=0\) has precisely \(2q\) transverse intersections for every small \(\epsilon\), and the same holds on every larger circle: divide by \(|z|^q\) and use \(C^1\) angular convergence to \(\cos(q\arg z)\), uniform in the perturbation. Thus outside \(B_L\) the level consists of \(2q\) individual radial graphs whose limiting angles are unchanged. On the compact disk the original level is regular, transverse to the disk boundary, and has a product collar at each arc; small \(C^1\) variations preserve all the arc pairings, by the implicit function theorem in these collars. The nonprincipal basepoint is also obtained by continuation along a fixed compact path, and stays on its paired arc. Along an end \(\arg z\) stays bounded in a fixed sector, so \(\Im(z^q+\epsilon e^{i\theta}z+\log z)=2\pi m+O(1)\) at the endpoints after \(m\) turns, and \(|z|^q\asymp |m|\). The growth comparison and the hard derivative estimates in experiment 3 apply with unchanged exponents.

Accordingly every matching strictly smaller rival must meet every one of the \(q\) perturbed physical access arcs. Its convex hull contains a disk centered at zero of radius at least \(r_\#\cos(\pi/q)-o(1)\) as \(\epsilon\to0\), uniformly over frequency, direction and competitors.

The perturbed solid has no nonidentity Euclidean symmetry. An orientation-preserving symmetry \(T\) would act on \(f_\epsilon/R\) by a disk Möbius automorphism. The identity extends meromorphically to the plane. The entire function \(f_\epsilon\) attains every complex value: it has an essential singularity at infinity, and zero, attained only once, already exhausts the possible exceptional value in the great Picard theorem. Thus the disk automorphism cannot have a finite pole and must be a rotation. It follows from the unique zero that \(T(0)=0\). Writing \(Tz=cz\), the leading and linear terms of the exponent require \(c^q=1\) and \(c=1\). An orientation-reversing symmetry would similarly give \(Tz=c\bar z\); comparison with the conjugated Riemann map requires \(c^q=1\) and \(c=e^{-2i\theta}\), inconsistent with \(\theta/\pi\) irrational. Experiment 1 also shows this wall has no algebraic real arc.

**What worked.** The two infinite endpoints come from the pairing of a regular real level curve in the inverse variable, which persists under small nonsymmetric perturbations. An actual covariance identity for rotated illuminations is unnecessary.

**Where it stops.** The lower radius can approach the size of the outer shape by taking \(q\) large and \(R\) near its first critical modulus, but the core belongs to the convex hull, not necessarily to the rival solid.

For a numerical size check set \(R=0.999\,r_*\) in the unperturbed examples. The outer circumradius \(r_{\max}\) solves \(r_{\max}e^{-r_{\max}^q}=R\) on the same increasing branch as \(r_\#\). Bisection of the two scalar equations on \([0,q^{-1/q}]\) gives the following ratios, rounded to six decimals.

| \(q\) | \(r_\#\cos(\pi/q)/r_{\max}\) |
| --- | --- |
| 3 | 0.494511 |
| 8 | 0.917529 |
| 16 | 0.975909 |
| 32 | 0.991573 |
| 64 | 0.996113 |

The exact lower bound is the formula in experiment 3; the numerical ratios illustrate its scale.

**All-frequency circumradius exclusion.** Given any \(0<\gamma<1\), there exists a bounded planar Jordan obstacle \(D\) with a real-analytic, nonalgebraic boundary and no nonidentity Euclidean symmetry such that every strictly nested obstacle \(K\) with the same single plane-wave data satisfies
\[
                     \operatorname{circumrad}(K) > \gamma\operatorname{circumrad}(D).
\]
This holds simultaneously for every \(k>0\) and every real incident direction, with either common sound-soft or common sound-hard condition. Choose \(q\) so that \(\cos(\pi/q)>\gamma\). As \(R\uparrow r_*\), both increasing-branch solutions \(r_\#\) and \(r_{\max}\) tend to \(q^{-1/q}\), giving a strict ratio greater than \(\gamma\) before perturbation. The perturbed hull still contains a centered disk of radius \(r_\#\cos(\pi/q)-o(1)\), and the circumradius of the outer wall varies continuously in Hausdorff distance. Fix a sufficiently small nonzero perturbation. Any closed disk covering \(K\) also covers its convex hull and hence the forced inner disk, proving the assertion.
