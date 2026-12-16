# A finite test using the ends of reflection chains

Use the planar sound-soft setting of
[switching the inverse branch](switching-the-inverse-branch.md).
In particular $F$ is rational, regular and injective on a
neighborhood of $a\le|t|\le1$, and maps the annulus onto
$W\setminus\overline K$ in that order. The common components
$A$ outside $\overline W$ are arbitrary under the separation,
$C^2$ and connected exterior assumptions there. Put
$$
 E=(\mathbb C\setminus\overline{K\cup A})\cup\{\infty\}.
$$
Let $\Omega$ be the component of $\{|t|>a\}\cap F^{-1}(E)$
containing the gap annulus, on the sphere. Let $h$ be the
number of poles in $\Omega$ counted with multiplicity. This
is the degree of the proper map $\Omega\to E$.

Use two copies of the nonzero finite parameter plane. A horizontal
parameter $t$ has label $t$ and a vertical parameter $v$ has label
$\bar v$. Each vertex of label $u$ in one copy is joined to the
vertices of labels $1/\bar u$ and $a^2/\bar u$ in the other.
Thus a line of vertices containing the horizontal label $z$ has
the order
$$
 \cdots-H_{-1}-V_{-1}-H_0-V_0-H_1-V_1-\cdots,\quad
 H_j:a^{2j}z,\qquad V_j:a^{-2j}/\bar z .
 \tag{1}
$$
Mark a vertex if its label is a pole of $F$. Labels in opposite
copies are kept separate. There are only finitely many marks.
On every line with a mark take the segment from its first mark
to its last, counting a singleton as a segment. Let $T$ be
the **finite set of labels** on all these segments, together
with zero and infinity. A mark at either endpoint is called
an end mark. Interchanging the copies preserves the construction.

**Theorem 1.** Suppose
$$
 h\ge3,\qquad\text{or}\qquad
 h=2\ \text{and there is no }c\ne0\text{ with }F(t)=F(c/t)
                         \text{ identically}.
 \tag{2}
$$
If some end mark has label in $\Omega$, then for every $k>0$
and every direction $d$,
$$
         u^\infty_{K\cup A}(\cdot,d)
                       \ne u^\infty_{W\cup A}(\cdot,d).
 \tag{3}
$$
There is no condition on pole orders, leading coefficients or
critical values in this result.

**Theorem 2.** Let $h\ge2$. Suppose that

* each finite critical value of $F$ has a unique critical preimage,
  of local degree two,
* some finite critical value has a regular preimage outside $T$.

Then (3) holds. No end mark needs to be accessible in $\Omega$.
In particular **under the hypotheses of the earlier
[inverse branch theorem](switching-the-inverse-branch.md),
one wave always suffices**, including equal orders at the ends
and maps finite at both ends. Its countable exclusion set contains
the finite set $T$ used here.

The two results apply to any prescribed single wave, hence to
either wave in a pair, also for opposite directions. We prove
them by showing that continuing a trace on the reflection
lines leaves only finitely many possible singularities. We use
the [finite Laurent theorem](finite-laurent-annulus-exclusion.md)
if there are no marks at all, so assume henceforth there is at
least one finite nonzero pole.

## 1. How many inverse values can stay on the reflected lines?

Write $S$ for zero, infinity and all labels on the **whole**
lines containing a mark, as in the inverse branch theorem.
It is a finite union of geometric progressions with their
limits. The following elementary observation is useful.

**Lemma.** With at most finitely many exceptions among physical
values $X$, the fiber $F^{-1}(X)$ contains at most two distinct
points of $S$. In the absence of the symmetry in (2), it contains
at most one.

Indeed, if infinitely many distinct values have two distinct
such preimages, pass to a sequence with one fixed progression
for each preimage. Both preimages tend to ends after taking
subsequences, since a compact subannulus contains finitely
many points of $S$. At a given end write $u=t$ at zero and
$u=1/t$ at infinity. After using a local coordinate in the target
at the limiting value, the map is
$$
                         A u^m(1+O(u)),\qquad A\ne0,\quad m>0 .
$$
Two distinct preimages approaching the same end would have ratio
tending to an $m$th root of unity in this coordinate. Their ratio
belongs to a fixed nonzero constant times $a^{2\mathbb Z}$, so
it must eventually be a constant $\lambda$. This gives
$F(\lambda t)=F(t)$ identically, replacing $\lambda$ by its
inverse if necessary, by rationality. As $|\lambda|=1$ this
contradicts injectivity on the gap annulus unless $\lambda=1$,
which contradicts distinctness. This already excludes three
preimages for infinitely many values.

For opposite ends let $u=t$ near zero and $v=1/t'$ near
infinity. If the local degrees are $m,n$, the same argument
makes $u^m/v^n$ eventually a nonzero constant. Write $v=s^m$,
$u=b s^n$ along a subsequence, taking a fixed choice of the
constant $b$ among finitely many roots. We obtain the identity
$$
                        F(b s^n)=F(s^{-m}).
$$
The degrees of the two rational functions are $n\deg F$ and
$m\deg F$, so $m=n$. This gives the excluded inversion symmetry,
proving the lemma.

## 2. A regular inverse removes a possible singularity

Assume equality in (3). At a gap base fix the traces $f(t)$
and $g(v)$ of the total field in separate coordinates
$X=F(t)$, $Y=F^\#(v)$, $F^\#(v)=\overline{F(\bar v)}$.
They continue on all paths off $S$ and $\bar S$, respectively,
by the [annulus induction](pole-orbits-of-the-gap-map.md#2-why-infinitely-many-reflected-points-cause-no-difficulty).
Their common solution satisfies
$$
      V_{tv}=-(k^2/4)F'(t)(F^\#)'(v)V,\qquad
      V(t,r^2/t)=0\quad(r=a,1)
 \tag{4}
$$
from the two rims. These facts use only the continuation part
of that proof.

At a nonzero finite label call a vertex regular for its trace
if every determination obtained off the deleted set near that
point extends holomorphically across the point. In particular
we test all lifts after any access into a punctured disk.
Away from the deleted set this is automatic. We claim that
under (2) only finitely many vertices can fail this test.

For the horizontal proof choose a regular physical value $X_0$
in the exterior with $h$ distinct preimages in $\Omega$. Exclude
the compact countable set
$$
 B=\{\infty\}\cup F(S)\cup\{\text{critical values of }F\}
$$
when choosing $X_0$ and when following paths initially. At these
$h$ preimages use paths from the gap base inside $\Omega$ avoiding
$S$. The $h$ germs of the trace as functions of $X$ differ
from one another by entire functions of $X$. Indeed a change
in a continued logarithm in the Green kernel adds only the
regular Bessel series integrated on a compact boundary, as in
[Section 2 of the inverse branch proof](switching-the-inverse-branch.md#2-carrying-the-physical-plane-term-to-every-pole).

Consider $t_*\in S\setminus\{0,\infty\}$ such that $X_*=F(t_*)$
is finite, is not a critical value, and has fewer than $h$
preimages in $S$. Take a small disk about $X_*$ with disjoint
holomorphic inverse branches. Shrink it so that every branch
centered outside $S$ stays outside $S$. This is possible by
closedness. We show that the horizontal vertex $t_*$ is regular
for its trace.

Take any access for $f$ into the terminal punctured disk of
$t_*$. Begin it by the fixed path to the first of the $h$
preimages of $X_0$ followed by its reverse. After that initial
forward path, perturb the remaining path to avoid $F^{-1}(B)$,
moving its endpoint slightly in the terminal disk if necessary.
This preserves the determination by continuation along a short
terminal adjustment and homotopy off $S$. Indeed a compact
path off $S$ has positive distance from $S$ on the sphere.
In a chain of small disks there, polygonal arcs avoiding a
countable set exist since the forbidden intermediate vertices
for two segments lie on countably many lines.

Project this remaining path by $F$ and follow all $h$ inverses
from $X_0$ simultaneously. They remain distinct, all paths avoid
$S$, and the first lift is the chosen path. At the terminal
point at least one lift lies on a branch centered outside $S$.
Its trace continues holomorphically over the whole physical disk,
by the monodromy theorem on that disk and continuation off $S$.
The difference from the first trace is the same entire function
throughout the projection. Thus the first trace also extends to
the entire disk in $X$, and composing with $F$ removes its
parameter singularity. This works for the originally prescribed
determination. By the lemma and (2) the values omitted from this
argument have only finitely many preimages in total. The proof
for the vertical trace follows by conjugating the parameter map
and exterior, using the vertical Green kernel. This proves the
claim.

## 3. Reflection forces regularity up to the last pole

If both endpoints of an edge are unmarked, regularity for the
two traces is equivalent there. Indeed choose any access for
one trace. Starting at the appropriate wall as in (4), undo
the horizontal or vertical wall access before following the
specified path. Continue the other variable simultaneously by
the indicated reflection. The reflected path misses its deleted
set since the sets were chosen invariantly. Compact changes
of the fixed coordinate preserve local regularity at an unmarked
vertex by [the rectangle formula](rational-maps-of-the-gap.md#1-estimates-for-passing-from-one-trace-to-another).
At the terminal disk, if the reflected trace is regular, the
diagonal integral in the same reference determines the first
trace by a Volterra equation with holomorphic coefficients.
Starting just inside the disk it continues across the center.
No division by a coordinate derivative occurs, so a critical
point with finite value causes no exception. Reverse the roles
to obtain the equivalence.

On the two infinite tails of each line beyond the end marks,
regularity therefore holds at every vertex. Otherwise infinitely
many vertices would fail the test of Section 2. In particular
all nonzero finite labels outside $T$ are regular for their
traces. At any such point a sufficiently small loop about it
returns every determination unchanged. It suffices that all
accesses give extensions across the center. A loop in an
isolated punctured disk can be reduced to one as small as
needed after a radial access.

At an end mark of order $m$ take the edge toward the adjacent
infinite tail. Its other endpoint is unmarked and regular for
its trace. On approach to the marked point within parameter
distance $\epsilon$ along a ray with bounded turns, the two
physical lengths are $O(1+\epsilon^{-m})$ and $O(1)$.
On any access obtained as above the regular input has bounded
variation on the terminal arc, after compact changes at its
fixed coordinate. The diagonal estimate
[(4) of the rational gap proof](rational-maps-of-the-gap.md#1-estimates-for-passing-from-one-trace-to-another)
and the rectangle formula for returning to the original base
therefore give, for **every** determination at that end mark,
$$
                     |f|\ \text{or}\ |g|
                      \ \le C\exp(C\epsilon^{-m/2}).
 \tag{5}
$$
Polynomial factors can be absorbed by increasing the constant.
In particular (5) is incompatible with a physical plane term
plus a remainder of square-root exponential growth in the
physical variable. For example on the horizontal side the
incident term at fixed $Y_b$ is
$$
       e^{\eta F(t)+\sigma Y_b},\qquad
       \eta=ik(d_1-i d_2)/2,\quad \sigma=ik(d_1+i d_2)/2 .
$$
Since $\eta\ne0$ the leading pole sweeps a full circle and
one can choose an approach with $\Re(\eta F(t))>c\epsilon^{-m}$,
$c>0$. A mark in $\Omega$ has just such a determination by
the physical Green formula. For a vertical mark use the
conjugate parameter access and $\sigma\ne0$. This proves
Theorem 1.

## 4. Putting a plane term at an end mark

Under the hypotheses of Theorem 2 the degree $N=\deg F$ is at
least three, since one fiber contains a critical point of degree
two and a regular point. The permutations of the inverse branches
give the full symmetric group, by
[Section 1 of the inverse branch proof](switching-the-inverse-branch.md#1-changing-a-second-inverse-without-changing-the-first-germ).
Indeed the transpositions from the finite branch values generate
a transitive group. Also $F(t)=F(c/t)$ is impossible here.
Such a transformation permutes a regular fiber and commutes with
every inverse permutation by continuation. A permutation commuting
with every transposition fixes all letters when $N\ge3$, since it
preserves every unordered pair. The nonidentity inversion cannot
fix three distinct points. Thus (2) holds and Sections 2 and 3
apply.

Here is why the finite test using $T$ suffices to switch inverse
values even if the regular companion of a critical point lies
in $S$. Work over the complement of $B$ as in Section 2.
Choose two distinct preimages in $\Omega$ of a large regular
physical base point $X_0\notin B$ and fix the first one.
Take a regular preimage $t_*$ outside $T$ of the critical value
in the second hypothesis. It is regular for the horizontal trace
by Section 3. A small loop about this critical value lifted to
the regular branch near $t_*$ therefore returns **every**
determination there unchanged. Choose a circle avoiding $B$
and enclosing no other critical value, in a chart small enough
that the regular lift meets no point of $S$ except possibly
the center inside the lifted loop. Such a circle exists by
countability and isolation of the nonzero finite labels.

Join this parameter loop to the fixed first preimage by any
path off $F^{-1}(B)$ and return along the reverse path. Its
projection transposes two of the other inverses and fixes
the first. The trace on the first returns unchanged by the
preceding paragraph. The same holds for every conjugate of
this loop by a parameter loop off $F^{-1}(B)$ based at that
first preimage. Indeed the conjugating access just gives
another determination to which the same argument applies.
The projections of the conjugating loops realize every
permutation fixing the first inverse, by lifting physical
loops and avoiding the extra countable set as in the inverse
branch proof. Hence the conjugates realize all transpositions
of the remaining inverses without changing the first trace.

As in [Section 2 of that proof](switching-the-inverse-branch.md#2-carrying-the-physical-plane-term-to-every-pole),
transport the second inverse to a branch over $X_0$ tending
to an end mark, or use the first directly if it already gives
that branch. We may use a horizontal end mark by interchange
of the copies. The two initial physical germs differed by an
entire function of square-root exponential growth. They still
differ by that function after the projected loop, with the
first unchanged. Choose $X_0$ on an outgoing physical ray of
strict incident growth missing $B$. We obtain a determination
at the end mark with the physical plane term and an error of
square-root exponential growth. This contradicts (5), proving
Theorem 2.

## 5. Repeated products in an explicit family

Take $a=1/2$, $D\ge2$ an even integer, and
$$
 \begin{aligned}
 F(t)&=\frac{10t}{10-t}
   +\delta_D\sum_{r\in\{10,1/10,5/2\}}
                      \left(\frac{r}{t-r}\right)^D,\qquad
 \delta_D=10^{-D-2}.
 \end{aligned}
$$
On $0.49\le |t|,|u|\le1.01$ the first divided difference has
modulus at least $100/(11.01)^2$. The perturbation costs at most
$$
        \delta_D D \sum_r \frac{r^D}{s_r^{D+1}},
 \quad (s_{10},s_{1/10},s_{5/2})=(8.99,0.39,1.49).
$$
This is less than $0.001$ at $D=2$ and decreases thereafter
since $r/s_r<2$. Thus we have a regular univalent collar, and
turning on the perturbation preserves the nesting.
Here $F(0)=3\delta_D$ and $F(\infty)=-10$, excluding inversion
symmetry.

The marks on the line starting at horizontal $10$ are exactly
the three successive vertices
$$
                     H_0:10,\qquad V_0:1/10,\qquad H_1:5/2 .
$$
The other line is obtained by interchanging the copies.
The two exterior poles are end marks. At least one belongs
to $\Omega$ by properness, so $h\ge D$. For either exterior
pole as the starting point, the two products of leading
coefficients in [the separated pole test](directions-from-separated-poles.md)
are both $\delta_D^2$. Indeed the three leading coefficients
in the logarithmic parameter (1) are all $\delta_D$ by evenness
of $D$. The distinctness requirement of the
[earlier sign argument](opposite-waves-and-isolated-products.md)
fails. Theorem 1 proves (3) without separating those products.

**What worked.** If infinitely many parameter values stayed
singular, their physical fibers would contain several points
from fixed geometric progressions. The only possible persistent
pair is related by inversion. This forces regularity along
the infinite tails under (2), giving the strict growth loss
at their end marks. The [checks](check_ends_of_chains.py)
verify the reflection lines, repeated coefficients and collar
bounds in the family, and the role of inversion in the lemma.

**Where this stops.** With only one inverse in $\Omega$ the
second access in Section 2 is unavailable. With two inverses
the inversion symmetry can produce repeated pairs on infinitely
many fibers. The first theorem also needs an accessible end mark
and the second uses its branch assumptions. Neither proof covers
arbitrary gap maps or unrelated obstacles.
