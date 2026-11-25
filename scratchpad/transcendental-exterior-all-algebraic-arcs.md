# One real plane distinguishes an explicit analytic oval from every rival with an algebraic arc

Put
\[
     F(\zeta)=\zeta+\epsilon(e^{1/\zeta}-1),\qquad
                         \epsilon=i/100 .
\]
Take the bounded obstacle enclosed by \(F(|\zeta|=1)\). At every
\(k>0\) and for every one real incident traveling plane wave, its
complex sound-soft far field differs from that of every admissible
rival having **even one open wall arc on a real algebraic curve of
any degree**. No bound is imposed on the rival's other walls,
location, coefficients or degree. The true obstacle is real analytic
and strictly positively curved. Arbitrarily small nonzero purely
imaginary \(\epsilon\) give the same conclusion arbitrarily close to
the disk in every fixed \(C^m\) norm.

Indeed on the closed unit exterior the perturbation is Lipschitz with
constant at most \(e|\epsilon|\), by the power series and
\(|\zeta^{-j}-\eta^{-j}|\le j|\zeta-\eta|\). On the wall its first
and second angular derivatives have norms at most \(e|\epsilon|\)
and \(2e|\epsilon|\). These bounds preserve regularity, injectivity
and positive signed curvature for the displayed \(\epsilon\).
The proof below works for all sufficiently small nonreal \(\epsilon\).
It uses the critical values of an infinite inverse covering of this
true shape and a constraint on successive critical values of the
conjugate covering. The earlier [finite Laurent degree theorem](one-wave-bounded-degree-patches.md)
permits a prescribed upper bound on rival degree.

## Physical analytic continuation

Use characteristic coordinates \(z=x_1+i x_2,\ w=x_1-i x_2\).
The true outgoing total and its incoming real-space conjugate extend
holomorphically to the independent variables \(A,B\in\mathbb C\)
where \(z=F(e^A)\), \(w=F^\#(e^B)\),
\(F^\#(\eta)=\overline{F(\bar\eta)}\). The physical real germ is
\(B=\bar A\), \(\Re A>0\).

To verify this without a finite Fourier bandwidth assumption, set
\(A=s+i\theta,\ B=s-i\theta\) and use the pulled-back cylinder
equation with potential
\(V=k^2 e^{A+B}F'(e^A)(F^\#)'(e^B)\). It is entire in both variables
and periodic in \(\theta\). On every compact set of complex \(s\),
its Fourier coefficients satisfy
\[
              \sup_s\sum_j e^{b|j|}|V_j(s)|<\infty
                    \quad\text{for every finite } b
\]
by shifting the angular contour in a slightly wider strip.
These bounds suffice at both uses of bandwidth in the
[real-strip Green proof](../Schiffer_Ansh/scratchpad/algebraic.md).
For clarity, odd reflection of the Dirichlet field on \([-L,L]\)
with the evenly reflected real potential gives for each nonzero
mode \(n\) the Dirichlet Green convolution against
\(\sum_j V_j u_{n-j}\) with kernel bounded by
\(e^{-|n||s-s'|}/(2|n|)\). For \(0<h<1\), take the weight
\(\exp(h(L-|s|)\min(|n|,N))\). In the convolution its transfer costs
at most \(e^{h|n||s-s'|}e^{hL|j|}\). After summing in \(j\) and
integrating, the weighted supremum is multiplied by at most
\(C_L/n^2\); truncate at \(N\) before absorbing large modes and
use boundedness of the finitely many low modes. Interpolated endpoint
data cost a bounded constant because of their homogeneous Green
decay. Let \(N\to\infty\) and take arbitrarily large \(L\). The
trace and its first \(s\)-derivative at zero then have superexponential
Fourier decay; for the derivative use the ODE bound on \(u_n''\) in
a smaller strip and the first-derivative interpolation estimate.
To evolve these Cauchy data over \(|s|\le T\) in complex \(s\), use
the norm with weights \(e^{(b+T-|s|)|n|}\) along radial segments.
The free propagator costs \(C_T e^{|n||s-s'|}\) in the normalized
state \((u_n,u_n'/(1+|n|))\); the forcing convolution is bounded
by the preceding summed estimate at weight \(b+T\). Picard
iteration gives \(C^j T^j/j!\) uniformly on the disk. Its
holomorphic terms and arbitrary \(b,T\) give the desired joint
continuation, agreeing with the physical field by uniqueness.
This also proves the continuation of the scattered parts after
subtracting the two elementary incident factors.

Two consequences of this continuation will be used. When \(z\) goes
to infinity along a ray on the native local inverse
\(\zeta=F^{-1}(z)=z+O(1/z)\), and \(B\) ranges in any fixed compact
set, both continued scattered fields are \(O(\exp(C\sqrt{|z|}))\)
for the chosen logarithm determinations. The symmetric bound holds
with \(z,w\) exchanged. The [native Goursat estimate](laurent-exterior-against-quadrature-patches.md)
applies verbatim: anchor at \(B_0=\bar A_0\) for a large point of
the given \(z\)-ray, continue the physical compact-source Hankel
layer there with \(w\) fixed, then use the Goursat equation in
\(A,B\). Its iterates cost \((C|z|)^j/(j!)^2\) on bounded \(B\)-paths.
No truncation of \(F\) enters this estimate. If **both** inverse
sheets are native at infinity, one may instead use the physical
Hankel layers with both coordinates outside a disk containing the
true body. Every fixed pair of reached logarithm determinations can
be realized by independent loops of the large native coordinates.
Along a Puiseux ray at infinity the layer therefore has bounded
sheet indices. These assertions concern both the physical total and
its conjugate evaluated on the same continued wall germ.

## The countably sheeted inverse and its permutations

In the variable \(u=1/\zeta\) write
\[
        f(u)=u^{-1}+\epsilon(e^u-1),\qquad
        T(u)=-\epsilon+u^{-1}+u^{-2}.
\]
The finite critical points solve \(e^u u^2=1/\epsilon\), and their
values are \(T(u)\). They are simple since a multiple critical point
would require \(u=-2,\ \epsilon=e^2/4\). Write \(\Sigma\) for their
values together with the only possible finite accumulation value
\(-\epsilon\). This is a compact countable set. All sufficiently large
critical points have critical values different from every other
critical value. Indeed \(T(u)=T(v)\) for distinct \(u,v\) requires
\(1/u+1/v=-1\). If there were infinitely many such pairs with
\(u\to\infty\), the distinct partners would tend to \(-1\), contrary
to discreteness of the critical-point equation there.

The map \(f:f^{-1}(\mathbb C\setminus\Sigma)\to\mathbb C\setminus\Sigma\)
is an unbranched covering with countably infinite fibers. Here and
below the domain of \(f\) is \(\mathbb C^*\). On a small closed disk
of target values away from \(-\epsilon\), all large inverse arguments
are given by the branches
\[
 u=L_j(z)+\log(1-1/((z+\epsilon)u)),\qquad
 L_j(z)=\log((z+\epsilon)/\epsilon)+2\pi i j .
 \tag{1}
\]
For all large \(|j|\) this is a uniform contraction on, for example,
the unit disk about \(L_j(z)\), with error \(O(1/|j|)\) in its
solution and holomorphic dependence on \(z\). Conversely every
sufficiently large solution must have this form with its corresponding
integer \(j\), by taking logarithms in the original equation. The
remaining inverse arguments stay in a compact subset of \(\mathbb C^*\)
on this target disk; the pole at \(u=0\) cannot be reached. At a
target off \(\Sigma\) the ordinary implicit branches from the finitely
many remaining points thus give, after shrinking, an evenly covered
neighborhood. At an isolated simple critical value with no other
critical preimage the same argument shows that its local loop acts
as a **single transposition**, fixing every other sheet.

For a large target circle about \(-\epsilon\), its monodromy fixes
the native branch near \(u=0\) and shifts all the other sheets in
one bi-infinite cycle. Indeed for \(|z+\epsilon|=R\gg1\) all the
centers \(L_j\) in (1) now have large positive real part. The unit
disks about them give unique roots uniformly in \(j\), and a circuit
changes \(L_j\) into \(L_{j+1}\). For completeness there is exactly
one small root by inversion of the simple pole at \(u=0\).
In the annulus \(2/R\le|u|\le1\) the equation
\(z+\epsilon=1/u+\epsilon e^u\) fails for large \(R\).
All solutions with \(|u|\ge1\) satisfy (1) and lie within
\(O(1/R)\) of one of its centers. The small roots \(|u|<2/R\)
are covered by the unique pole inverse. This proves the asserted
permutation of the entire fiber.

The covering is connected since its domain is a plane domain minus
a closed countable set. For use below, inside any connected real
surface removal of a relatively closed countable set preserves path
connectedness, and the inclusion of what remains is surjective on
fundamental groups based away from that set. In a finite chain of
coordinate disks covering any chosen path, use polygonal detours
through generic intermediate points to avoid the countably many
forbidden sites, retaining a homotopy relative to the endpoints in
the original disks. Applying this argument to a loop gives the second
claim. Thus the inverse monodromy is transitive. Its native stabilizer
is transitive on all other sheets by the large circle just proved.
The action is doubly transitive. By conjugating the single transposition
it therefore contains every transposition and hence all finite-support
permutations of its countable fiber. All these statements also hold for
\(f^\#\), with \(\epsilon\) replaced by \(\bar\epsilon\).

## A hypothetical algebraic arc pairs all sufficiently large critical values

As in the [finite-cover argument](algebraic-arc-translation-test.md),
pass to a regular subarc of an irreducible real algebraic curve.
On its compact normalization \(X\) the characteristic coordinates
\(z,w\) are nonconstant finite meromorphic maps. Delete from \(X\)
the poles and all preimages of \(\Sigma,\bar\Sigma\) under \(z,w\)
respectively, and, for convenience, the ramification points of both
coordinate maps. The remaining connected surface \(Y\) has the
pulled-back unbranched inverse covers for \(f\) and \(f^\#\).
A physical zero germ on their pair cover is obtained by a real access
path through the rival exterior avoiding the closed countable set
\(\Sigma\) in the physical plane, followed by restriction to the
wall germ. Logarithms along each finite path exist; they need not be
globally single-valued on the pair cover.

The monodromy of each separate cover over \(Y\) contains the finitary
alternating group on its inverse fiber. For the \(z\) coordinate,
temporarily delete from the target plane \(\Sigma\) and the finite
branch values of \(z\) (and infinity). The monodromy image of \(f\)
is still its full group, since loops can be perturbed off the finitely
many extra points. The connected finite cover \(z\) on the preimage
of that target gives a finite-index subgroup of its fundamental
group, hence a finite-index subgroup of the full inverse permutation
group after taking its image. Further deletions on \(X\) needed for
\(Y\) remove only relatively closed countable sets and do not reduce
the image. More precisely the common refinement obtained by making
all these deletions is contained in \(Y\), which is enough for this
lower bound. Any finite-index subgroup of a group containing all
finitary permutations contains their finitary alternating subgroup.
Indeed the homomorphism to the permutations of finitely many cosets
is trivial on the alternating permutations supported on any sufficiently
large finite subset, by simplicity of \(A_N\) for \(N\ge5\) and
\(N!/2\) larger than the finite target order. Enlarge these subsets
to include any fixed finite support. This proves the claim for
each of the two covers.

Let \(b\) be an isolated simple critical value of \(f\) with one
critical preimage, different also from the finitely many branch
values of \(z\). Suppose some \(x\in X\) with \(z(x)=b\) has \(w(x)\)
finite and outside \(\bar\Sigma\). A small loop around \(x\), based
through an access in \(Y\), acts by one transposition on the \(f\)
sheets and trivially on every \(f^\#\) sheet. The local disk exists
since \(b\) is isolated in \(\Sigma\) and \(w(x)\notin\bar\Sigma\).
Conjugating the pair permutation by the monodromy over \(Y\)
produces all transpositions with the second coordinate fixed,
since the first projection contains the finitary alternating group.
The second projection is transitive. It follows that the **whole
pair cover over \(Y\) is connected**.

Such connectivity contradicts the physical zero germ. Take an end
of \(X\) with \(z=\infty\), and use a punctured inverse sector
in \(z\). Always choose the native first inverse. If \(w\) has
a finite limit, take a regular finite nonzero second inverse there.
Every value has such a preimage: (1) supplies infinitely many
regular roots away from the exceptional value, and at
\(w=-\bar\epsilon\) the equation is \(v e^v=-1/\bar\epsilon\),
with infinitely many ordinary roots by the same logarithmic
contraction \(v=L-\log v\) at large indices. If \(w\) has a pole,
choose its native inverse as well. These are definite local inverse
germs at the end. Choose an ordinary point on this sector over
\(Y\). Connectivity joins the physical seed to this chosen pair
over the ordinary point. Both zero identities continue along the
joining path and then along the local end germs, even across values
singular only on other sheets. If needed choose the desired ray
after this joining inside a smaller sector. This step uses no
properness of the infinite covers.

For finite \(w\), choose a \(z\)-ray with a growing incident factor
of size \(\exp(c|z|)\), contradicting the one-native bound. When
both coordinates have poles of different orders, choose a ray on
the end along which one incident factor grows like
\(\exp(c\max(|z|,|w|))\). The two-native physical compact-source
Hankel layers grow at most polynomially times \(\exp(C\sqrt{|zw|})\).
For equal pole orders take \(\sqrt{zw}\) large positive real along an
inverse ray. All continued source distances are then
\(\pm(\sqrt{zw}+O(1))\), so both scattered layers tend to zero while
the incident product is one. The sheet indices in each case are
bounded along a Puiseux ray because both large coordinates have
limiting arguments. These contradictions show that, at *every*
preimage of each sufficiently large-index critical value \(b=T(u)\),
one has
\[
                       w\in\bar\Sigma\cup\{\infty\}.
 \tag{2}
\]
Finitely many \(z\)-branch values and finitely many colliding critical
values can have no effect on (2) in the tail.

## Successive critical values cannot lie on the proposed curve

Use the large critical roots in the upper half-plane. For all large
positive integers \(n\) the equation
\[
    u_n+2\log u_n=C_\epsilon+2\pi i n,\qquad e^{C_\epsilon}=1/\epsilon
\]
has a unique solution near \(L_n-2\log L_n\),
\(L_n=C_\epsilon+2\pi i n\), with error \(O((\log n)/n)\).
Indeed the map \(u\mapsto L_n-2\log u\) is a contraction in the
unit disk about this center using the upper-half-plane logarithm.
Thus \(u_n=x_n+i y_n\), \(y_n\sim2\pi n\),
\(u_{n+1}-u_n=2\pi i+o(1)\), and exactly
\(x_n=-2\log|u_n|-\log|\epsilon|=-2\log y_n+O(1)\).
The corresponding critical values \(T(u_n)\) are distinct and
tend to \(-\epsilon\).

Over a sector about the positive imaginary \(u\)-ray at infinity,
use any fixed algebraic Puiseux branch \(w=w(T(u))\) of \(X\).
It is nonconstant there. Along the sequence \(u_n\), property (2)
forces \(w(T(u_n))\) to approach \(-\bar\epsilon\): these values
have a limit in the Riemann sphere by the Puiseux expansion, and
the only accumulation value of the bounded \(\bar\Sigma\) is
\(-\bar\epsilon\). No fixed value (also infinity) can occur
infinitely often on this nonconstant Puiseux branch. In particular
each sufficiently late value is a distinct-from-limit conjugate
critical value. Put \(\widetilde T(v)=-\bar\epsilon+v^{-1}+v^{-2}\);
its inverse near \(-\bar\epsilon\) with \(v\to\infty\) is single
valued meromorphic. It defines a fixed algebraic Puiseux germ
\(v(u)=\widetilde T^{-1}(w(T(u)))\to\infty\). The other rational
inverse stays near \(-1\), so cannot be critical at infinitely many
of the different target values. By (2), after removing a finite
prefix, the same germ satisfies
\[
                 e^{v(u_n)}v(u_n)^2=1/\bar\epsilon
                         \quad\hbox{for every }n .
 \tag{3}
\]

We prove directly that no such algebraic germ exists for nonreal
\(\epsilon\). Write its growth exponent as \(\alpha>0\), so
\(|v(iy)|\asymp y^\alpha\) for \(y\to+\infty\). The leading coefficient
of \(v(iy)\) is purely imaginary: otherwise (3) would have
\(\Re v(u_n)\) of order \(y_n^\alpha\), whereas (3) gives
\(\Re v(u_n)=-2\alpha\log y_n+O(1)\). Thus
\(v(iy)\sim i C y^\alpha\) for \(C\in\mathbb R\setminus\{0\}\).
Convergent Puiseux differentiation gives
\(\Re v'(iy)=C\alpha y^{\alpha-1}(1+O(y^{-\delta}))\)
for some \(\delta>0\), and \(v''=O(y^{\alpha-2})\) in a smaller
sector. With \(D(y)=\Re v(iy)\), Taylor expansion by the *real*
offset \(x_n\) now gives
\[
 \Re v(u_n)=D(y_n)-2 C\alpha y_n^{\alpha-1}\log y_n
                +O(y_n^{\alpha-1})
                +O(y_n^{\alpha-2}(\log y_n)^2).
 \tag{4}
\]
The real part \(D(y)\) has a convergent real Puiseux expansion
with no logarithms. If \(\alpha>1\), (4) would require it to be
asymptotic on \(y_n\) to a nonzero multiple of
\(y_n^{\alpha-1}\log y_n\), impossible by its leading power.
If \(0<\alpha<1\), it would instead be asymptotic to
\(-2\alpha\log y_n\), also impossible. At \(\alpha=1\) it would
be \(2(C-1)\log y_n+O(1)\), requiring \(C=1\).
Consequently \(v(u)/u\to1\) in this sector.

Fix the analytic logarithm tending to zero of \(v(u)/u\). The germ
\[
                     J(u)=v(u)-u+2\log(v(u)/u)
\]
is meromorphic in a Puiseux parameter at infinity. Its derivative is
\(O(|u|^{-\delta'})\) there for some \(\delta'>0\), since all powers
of \(v-u\) have order strictly below one. By the consecutive-root
spacing \(J(u_{n+1})-J(u_n)\to0\). Equations (3) and the defining
critical-root equation give \(e^{J(u_n)}=\epsilon/\bar\epsilon\).
These \(J(u_n)\) lie in one discrete \(2\pi i\)-lattice, so eventually
are constant. Meromorphicity at the puncture forces \(J\) to be
that same constant as a germ. In particular
\[
             e^{\,v-u}=(\epsilon/\bar\epsilon)(u/v)^2 .
\]
On the compact normalization of the algebraic function \(v(u)\),
both \(u\) and \(v\) are meromorphic. A nonconstant \(v-u\) has a
pole somewhere and its exponential there is essential, incompatible
with the meromorphic right side by continuation. Thus \(v-u\) is
constant, which also forces \(v/u\) constant and hence \(v=u\)
by its limit. The identity would give \(\epsilon=\bar\epsilon\).
This contradiction proves the claimed exclusion without a degree
bound.

The unknown part of an unrestricted smooth rival could be
transcendental on every open wall patch. This theorem only
requires one algebraic patch to rule it out; it does not determine
all rivals of the explicit oval.

## One wave also identifies an unknown member of a six-real-parameter family

Allow exterior maps of the form
\[
       F_{a,c,\epsilon}(\zeta)
          =a\,[\zeta+\epsilon(e^{1/\zeta}-1)]+c,\qquad
          a,c,\epsilon\in\mathbb C,\quad a\epsilon\ne0,\quad
          0<|\epsilon|<1/50 .
\]
Then a single prescribed real traveling wave at any positive frequency
identifies **all three complex parameters** among these templates.
In particular the scale, rotation, translation and mirror pose may
all be unknown. For this family-identification statement \(\epsilon\)
may also be real. Over this specified range there are no multiple
critical points coming from \(\epsilon=e^2/4\).

First the real analytic continuations of the physical total field
on different inverse sheets of a single template have distinct
germs. On real paths the log coordinates are conjugates, and joint
angular periodicity makes the field a well-defined real analytic
function of each ordinary inverse sheet. Equality of field germs
at an exterior basepoint thus defines an invariant equivalence
relation under its doubly transitive monodromy. If two sheets agree
they all agree. In the latter case the physical total is single
valued on the complement of \(a\Sigma+c\). At every point of this
set of omitted values an ordinary finite inverse exists, as proved
above, including at the accumulation point. The real analytic germ
on that inverse gives a continuation on a full neighborhood: it
equals the descended germ throughout the neighborhood minus the
omitted set, by continuation and connectedness after deleting the
closed countable subset. Patching these germs would make the
scattered wave entire and outgoing, hence zero, inconsistent with
the nonvanishing incident trace. This proves the distinct-germ claim.

If two templates yield the same column, each isolated single
transposition value of the first must belong to \(a_2\Sigma_2+c_2\).
Otherwise a small loop around it, approached in the complement of
both exceptional sets, changes a first field germ and changes no
second field germ. To see the change starting from the measured
germ, reach a first sheet moved by the local transposition before
performing the loop; the full monodromy on the first sheets survives
deletion of the second countable closed exceptional set by the
path perturbation argument above. For the second chart the small
circle lifts within regular neighborhoods and changes neither
inverse nor field on any reached sheet. This contradicts uniqueness
of continuation from the common measured exterior. Exchanging
templates gives the reverse inclusion for their single transposition
values.

All but finitely many critical values are distinct single
transposition values, and each set of values has its unique
accumulation point \(c-a\epsilon\). Thus the accumulation marks
coincide and the two sets of offsets from that mark agree in a
sufficiently small punctured disk. For one template the offsets are
\[
             a\,h(u),\qquad h(u)=1/u+1/u^2,\qquad
                                  e^u u^2=1/\epsilon .
\]
All large roots are indexed once by sufficiently large positive or
negative integers, with \(\Im u_n=2\pi n+O(1)\) and
\(\Re u_n=-2\log |u_n|-\log|\epsilon|\). Indeed the real-part
equation confines a large root to an upper or lower imaginary
sector, the logarithmic equation gives its integer there, and
substitution back into \(u=L_n-2\log u\) puts it in the respective
contraction disk already used above. Consequently
\[
   \#\{\,a h(u): |a h(u)|>r\,\}\sim |a|/(\pi r)\quad(r\downarrow0).
\]
Finite unmatched offsets do not affect this count. The common germ
of the two critical-value sets determines \(|a|\). Their tangent
directions at the mark are exactly \(\pm i a/|a|\). Moreover
\[
          \Re h(u_n)
       = \frac{-2\log|u_n|+O(1)}{|u_n|^2}<0
\]
for every sufficiently large root. The tangent axis and occupied
side therefore distinguish \(a\) from \(-a\). Thus \(a_1=a_2\).
After division by this common number, matching sufficiently small
offsets of the two templates identifies their large \(u\)'s by
the injectivity of \(h(u)\) near infinity as a function of \(1/u\).
The shared root equation gives \(\epsilon_1=\epsilon_2\);
the common accumulation mark then gives \(c_1=c_2\).
