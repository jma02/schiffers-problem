# It suffices to test one side of a reachable pole

Use the planar sound-soft comparison, rational gap map $F$,
exterior component $\Omega$, degree $h$ and ordered reflection
lines of [the finite test](poles-at-the-ends-of-reflection-chains.md).
Assume $h\ge3$, or $h=2$ with $F(t)\ne F(c/t)$ as rational
functions for every $c\ne0$. In particular neither simplicity
nor separation of the critical values is required.

**Theorem.** At a finite nonzero pole $P$ in $\Omega$ choose
one of the two directions along its line. Write $d_0=D>0$
for its pole order, and $d_1=E,d_2,d_3,\ldots$ for the orders
at successive vertices on the chosen side. Use zero for regular
values of the map. If
$$
         d_j+d_{j+1}<\max(2D,D+E)\qquad(j\ge1),
 \tag{1}
$$
then the two obstacles $K\cup A$ and $W\cup A$ give different
complex far fields for every $k>0$ and every single incident
direction. There is no order test on the other side of $P$.
One may stop (1) at any unmarked vertex known to be regular
for the trace in the sense below, including the first such
vertex beyond the last pole.

**Corollary.** If either neighbor of $P$ is the last pole on
its side, its order can be arbitrary, and (1) holds. In
particular a line consisting of a reachable pole between
two adjacent poles and no other poles on that line is excluded
without comparing any leading coefficients.

Here and below a marked vertex means a pole of the physical
coordinate. A regular vertex for a trace is one where **every**
determination along the allowed paths extends holomorphically
across the point. By [Sections 2 and 3 of the finite test](poles-at-the-ends-of-reflection-chains.md#2-a-regular-inverse-removes-a-possible-singularity),
under a match both infinite tails outside the first and last
marks on each line are regular for the corresponding traces.

## 1. Propagating an upper bound to the neighbor

Suppose there is a match. Take the horizontal copy of $P$,
interchanging the two copies of the line if needed. Choose
the first regular unmarked stopping vertex at position $L\ge1$
on the tested side, or just take a point beyond the last mark.
Only $1\le j<L$ is needed in (1). Set
$$
                   M=\max(2D,D+E),\qquad \beta=M/2-1/4.
$$
Use one local coordinate $w$ vanishing at the tested point in
each chart, carried by the changes $t\mapsto r^2/t$ in the
two parameter variables. Parameter distances remain comparable
to $|w|$ along this finite list.

At vertex 1 every determination has the bound
$$
                       C\exp(C|w|^{-\beta})
 \tag{2}
$$
on each bounded interval of lifted angles. Indeed the trace at
$L$ is holomorphic. Move backwards one edge at a time using
the two zero identities and
[the diagonal variation and rectangle formulas](rational-maps-of-the-gap.md#1-estimates-for-passing-from-one-trace-to-another).
For an edge of orders $d_j,d_{j+1}$, the two lengths on a radial
approach with bounded turns are $O(1+|w|^{-d_j})$ and
$O(1+|w|^{-d_{j+1}})$. Apart from a polynomial factor, the cost
is bounded by
$$
                C\exp(C|w|^{-(d_j+d_{j+1})/2}) .
$$
Compact changes of fixed coordinates cost at most the same,
and Cauchy estimates on slightly larger sectors give (2) for
variations as well. The half sum is at most $(M-1)/2$ by
integrality. Each passage applies to any specified output
access by starting on the appropriate rim and retracing
the wall access on the output side before following that
path. The other access is its simultaneous reflection.
This proves (2) for $L>1$. If $L=1$ the neighbor itself is
regular for the trace and $E=0$.

At $P$ we have a determination with horizontal trace
$$
             e^{\eta X+\sigma Y_b}+O(e^{C\sqrt{|X|}}),
       \qquad X=F(t),\quad \eta\sigma=-k^2/4,\quad\eta\ne0 ,
 \tag{3}
$$
by a path in $\Omega$ and the physical Green representation.
The bound holds on bounded turns. Use this path to obtain the
last diagonal pairing with vertex 1. If $E<D$ the same estimate
as above across this edge preserves (2) with $\beta<D$. That
contradicts (3) along a ray of strict growth.

If $E\ge D$, both coordinates tend to infinity and the preceding
length estimate across the last edge is insufficient. Instead
read (2) in the vertical physical coordinate $Y$, giving the
bound
$$
              C e^{C|Y|^\gamma},\qquad
              \gamma=\frac{D+E-1/2}{2E}<1 .
$$
We have a common solution of $U_{XY}=-(k^2/4)U$ vanishing on
the curve of pole orders $D,E$. Each coordinate has an inverse
in a root of its reciprocal. On changing to a base on the curve,
subtract the entire incident solution first on the horizontal
side. The compact changes preserve its square-root error and
the vertical bound since $\gamma>1/2$. Thus these are precisely
the local data (8) of
[the exceptional pair proof](one-exceptional-reflected-pair.md#2-the-physical-trace-at-the-cut).
Sections 3 and 4 there exclude them by the equal and unequal
order calculations respectively. Those calculations only use
the two local traces and the continued zero curve. This proves
the theorem. If the neighbor is the last pole, the only
nonzero sum to check beyond $P$ is $E+0<M$, proving the corollary.

## 2. A finite way to find earlier stopping points

The following optional reduction can shorten the side that
needs to be tested. Start with the finite set $T$ in the
[finite test](poles-at-the-ends-of-reflection-chains.md), which
includes zero, infinity and all marked labels. Keep both
copies throughout. Remove only unmarked labels in $\mathbb C^*$.

* If one end of an edge between unmarked vertices is already
  outside the set, remove its other end.
* For a remaining unmarked label $u$, put $X=F(u)$. In the
  fiber over $X$ count all critical preimages with their full
  local degrees, together with all regular preimages still
  in the set, counting the latter once each. If the sum is
  less than $h$, remove $u$.

Repeat until the set stops changing. Every removed label
is regular for both corresponding traces under a match.
The first rule is the two-way regularity in Section 3 of
the finite test. For the second, use its Section 2 argument
following the $h$ inverses from a physical base point. A
small disk about $X$ has as many nearby distinct inverse
values around each critical preimage over a regular nearby
value as that preimage's local degree. These are all included
in the upper count. Hence at least one of the $h$ lifts
must approach a regular preimage already known to be regular
for the trace. Its holomorphic inverse gives an extension of
the physical germ after the chosen access. The first germ
differs by an entire function, so composition with $F$ gives
the desired extension at $u$, even if $u$ is critical.
For the vertical statement conjugate the parameter map.
These are sufficient removal rules. A surviving point need
not be a genuine singularity.

## 3. Arbitrary unequal orders on the two sides

Take $a=1/2$, $P=10$ and integers $D\ge2$, $E,J\ge1$.
An example is
$$
 F(t)=\frac{10t}{10-t}+10^{-4}
 \left[\frac{1}{(t-10)^D}+\frac{10^{-E}}{(t-1/10)^E}
              +\frac{40^{-J}}{(t-1/40)^J}\right].
$$
On $0.49\le|t|,|u|\le1.01$ the perturbation costs at most
$$
       10^{-4}\left(\frac{D}{8.99^{D+1}}+
           \frac{E\,(1/10)^E}{0.39^{E+1}}+
           \frac{J\,(1/40)^J}{0.465^{J+1}}\right)<0.001
$$
in divided difference, since each summand decreases in its
indicated range. The unperturbed divided difference has
modulus at least $100/(11.01)^2$. Thus the gap collar is
univalent and maintains the correct nesting by homotopy.
The values at infinity and zero are different since
$F(\infty)=-10$ and $|F(0)|<0.001$.
The only exterior pole is $10$, so $h=D$ by properness.
Its two neighbors are $1/10$ and $1/40$ and are end marks.
In particular $E,J$ can both be larger than $2D$ and no
leading coefficient test is needed.

**What worked.** Having a regular trace on just one tail
allows propagation inward from that side. At the final edge
the local two-pole argument handles a neighbor of arbitrarily
large order. The [checks](check_one_side_pole.py) verify the
order inequalities and the example.

**Where this stops.** If both sides contain sufficiently large
order sums before reaching a regular vertex, (2) may be as
large as the incident term. The proof also uses the hypothesis
on the number of accessible inverse values.
