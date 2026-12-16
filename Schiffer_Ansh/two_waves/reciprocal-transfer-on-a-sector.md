# Local reciprocity through a shrinking circular layer

This lemma compares two real fields that are large on opposite
sides of the same sound-soft layer. The comparison allows very
different rates of attenuation. It uses auxiliary Dirichlet
problems on a fixed sector, independently of the number of gaps.

Work at $k=1$ near $r=c>0$. The only obstacles in a fixed annulus
about $c$ lie in $|r-c|\le\epsilon_n$, where $\epsilon_n\to0$.
Assume finitely many disjoint $C^2$ solid components at each $n$.
Each real field solves $(\Delta+1)v_n=0$ in the fluid of the
annulus and vanishes on the material. Extend by zero there.
We use the following hypotheses for **one** sequence $v_n$,
designating either side as the source side and the opposite
one as the receiving side. These names describe the sizes of
the fields. No physical sources are placed in this annulus.

* On compact subsets of the open source side $v_n$ converges
  smoothly to $v$, smooth up to $r=c$, with zero trace there.
  Write $d$ for its normal derivative pointing **into the source
  side**.
* For some $a_n>0$ tending to zero, $v_n/a_n$ converges smoothly
  on compact subsets of the open receiving side. Up to a fixed
  small distance on that side we have

$$
         |v_n/a_n|\le C(|r-c|-\epsilon_n)^{-P}
                       \quad (|r-c|>\epsilon_n) .                \tag{1}
$$

* Either $\epsilon_n\log(1/a_n)\to0$, or we have the following
  disk condition on an angular interval $I$. Disks of radius
  $\epsilon_n$ centered on $r=c$ are present at angles becoming
  dense in $I$, with the two clear tips specified in
  [the disk row proof](equal-disks-in-a-thin-layer.md). From each
  tip on the receiving side out to distance $\epsilon_n$ along
  its radius assume $|v_n/a_n|\le C\epsilon_n^{-P}$, increasing
  $P$ if needed. This last bound follows from (1) and uniform
  doubling in fluid disks, exactly as at the inner tip in that
  proof. In the logarithmic case take $I$ to be any interval.

Write $f$ for the trace of the receiving limit of $v_n/a_n$ at
$r=c$, in distributions, as justified below.

**Sign conclusion.** On $\{d>0\}\cap I$, $f$ is a nonnegative
measure, and on $\{d<0\}\cap I$ it is nonpositive.

**Reciprocity conclusion.** Suppose also $w_n$ satisfies the same
hypotheses with the two sides reversed, using scale $b_n\to0$,
source derivative $e$ and receiving trace $p$. Both conditions
must hold on the interval under consideration. Pass to a subsequence
where

$$
     A=\lim \frac{a_n}{a_n+b_n},\qquad B=\lim \frac{b_n}{a_n+b_n}.
$$

Then on every open subinterval where $d$ and $e$ are nonzero,

$$
                             A e f = B d p                       \tag{2}
$$

as measures. Neither $A$ nor $B$ is assumed positive.

## 1. Trace and sign

For clarity we give the details that permit a receiving trace
which is initially only a distribution. On receiving circles
up to and including the moving edge $|r-c|=\epsilon_n$, the
Fourier coefficients of $v_n/a_n$ have a uniform polynomial
bound in the order $m$. Indeed start at distance
$\rho=l/(1+|m|)$ from the edge, for fixed small $l$. There
(1) and the interior gradient bound give
$|u_m|+\rho |u_m'|\le C\rho^{-P}$ for the radial coefficient.
On the remaining interval of length $\rho$ the radial equation

$$
                u_m''+r^{-1}u_m'+(1-m^2/r^2)u_m=0
$$

for $(u_m,\rho u_m')$ has bounded matrix in the variable scaled
by $\rho$. This proves the bound by integration. Farther from
the edge (1) suffices. Each fixed coefficient converges up to
the moving edge by the same equation from a fixed interior
circle. Testing against smooth functions gives the claimed trace
and distributional convergence on the moving edge.

We record the size estimates needed for the sign conclusion.
Put $\delta_n=\epsilon_n+a_n^{1/(P+1)}$ with $P\ge1$.
In a fixed smaller annulus one has

$$
 \begin{aligned}
  |v_n|&\le C,\\
  \max_{|r-c|\le\epsilon_n}|v_n|&\le C\delta_n,\\
  |v_n-v|&\le C\delta_n+o(1)|r-c|
       \qquad\text{in the source side beyond the layer}.
 \end{aligned}                                                    \tag{3}
$$

These are the estimates in [Section 3 of the real field argument](all-radii-for-two-waves.md)
in either radial orientation. Here are also details for use on
a sector with zero angular sides. Bound $|v_n|$ between fixed
circles by comparison with a multiple of $\cos(2(r-c))$, taking
the width small. The extended modulus satisfies
$(\Delta+1)|v_n|\ge0$. The maximum $M_n$ in the layer tends to
zero by the mean inequality at a maximizing point, first taking
$n\to\infty$ on a fixed averaging disk and then shrinking it.
Indeed the bounded limiting field is continuous and zero at $c$.
Outside the layer we have the radial comparison
$|v_n|\le M_n+C(|r-c|-\epsilon_n)$ close to either edge, by
adding a sufficiently large multiple of $2t/l-t^2/l^2$ with
$t=|r-c|-\epsilon_n$, for fixed small $l$. Average again at
a maximum on a disk of radius $\eta M_n$ for small fixed $\eta$.
Unless $\epsilon_n>\eta M_n/16$, a fixed fraction of the disk
is at least $\eta M_n/2$ into the receiving side past its edge,
so (1) bounds that part by $C a_n(\eta M_n)^{-P}$. The rest is
bounded by $M_n+C\eta M_n$. The mean inequality with the
$O((\eta M_n)^2)$ error gives $M_n\le C\delta_n$.
The final line of (3) is radial comparison on the source side
for the difference, from $C\delta_n$ at its edge to $o(1)$
at a fixed distance. On a sector these arguments work unchanged
for fields with zero angular sides, extending their modulus by
zero beyond the sector and using comparison with the limiting
solution which is also zero on the sides. Convergence at a fixed
distance there is uniform up to the sides by reflection.

On compact intervals where $d>0$, (3) makes $v_n$ positive
on the source side between distance $D\delta_n$ and a fixed
small distance from the circle for sufficiently large fixed $D$.
Then

$$
                         (-v_n/a_n)_+                            \tag{4}
$$

is locally uniformly bounded across the layer on those intervals.
In the logarithmic case this follows from
[Section 4 of the passage proof](a-thin-layer-with-one-opening.md).
The three bounds for (4) are zero on the indicated source strip,
$C|r-c|^{-P}$ on the receiving side beyond $D\delta_n$, and
$C/a_n$ everywhere. From a large value $m$ the mean inequality
forces a doubled value within $C(\delta_n+m^{-1/P})$. The total
distance through enough doublings to exceed the last bound is
$O(\delta_n(1+|\log a_n|)+m^{-1/P})$.

In the disk case the remaining subsequences have
$a_n\le\exp(-\gamma/\epsilon_n)$ for fixed $\gamma>0$.
Equations (3) and the receiving tip hypothesis give precisely the
two bounds for [the disk tip argument](equal-disks-in-a-thin-layer.md).
On the source side, $v_n/\epsilon_n$ is bounded on fixed multiples
of the layer width and at least one near distance $D\epsilon_n$,
increasing $D$ if needed. Its negative part vanishes in the limit
on compact angular subintervals throughout the scaled strip by
comparison with the cosine times decaying exponentials there.
With the radial orientation reversed use
$y=(c-r)/\epsilon_n$ in place of $(r-c)/\epsilon_n$.
Only the sign of the first derivative term of size $O(\epsilon_n)$
changes. The harmonic cap limit and Hopf lemma give nonnegativity
from the source tip to distance $D\epsilon_n$. Two such radial
lines bound a smaller sector. Comparison there bounds (4) by
$C\epsilon_n^{-P}$ through the layer, so the same doubling of
large values takes only $O(1+|\log\epsilon_n|)$ steps.
This proves the local bound for (4) in either case.

In fact (4) tends uniformly to zero at points tending to the
circle on smaller closed angular intervals. Otherwise a sequence
of point values approaches a positive limsup $M$ at some circle
point, taking the limsup over all sequences approaching that
point. In arbitrarily small fixed neighborhoods all late values
are at most $M+o(1)$ as the neighborhoods shrink. The mean
inequality on a small fixed disk about the sequence points sees
zero on the source half in the limit. Letting the radius tend to
zero gives $M\le M/2$. This argument uses
$(\Delta+1)(-v_n/a_n)_+\ge0$ across material. Consequently the
distributional limit at the receiving edge is nonnegative on this
interval. Moreover the scaled traces there have uniformly bounded
local $L^1$ norms since negative parts are bounded and tests by
smooth cutoffs are bounded. Changing signs gives the other case.

## 2. Testing on a sector

Take a closed interval $[s,t]\subset I$ on which both source
derivatives are strictly positive, after changing signs as needed.
Use the sector $s<\theta<t$, $c-l<r<c+l$ with $l$ fixed
sufficiently small and all obstacles removed. In particular
the two source limits are positive at their respective fixed
end circles. In what follows, Dirichlet problems on the cut
sector are defined by the energy form on $H^1_0$ of its open
fluid part with a smooth lift near the end carrying the data.
No regularity at intersections with the angular sides is required.
Coercivity follows from the radial interval Poincaré inequality
by extension by zero, uniformly for small $l$. Comparison follows
by testing with positive parts. Equivalently one can first use
slightly varied angles transverse to all the finitely many boundary
curves for each $n$, choosing a single pair of regular angles for
the countable sequence, by the one-dimensional critical value
theorem. Such intervals suffice to cover the open sets in (2).
We use these regular cuts below.

For a finite sine sum $\phi$ on $[s,t]$ let $T_n[\phi]$ solve
the equation with values $\phi$ at the end on the source side
of $v_n$ and zero on the other end, the angular sides and all
material. On the receiving side the bound (1) and, if relevant,
the receiving tip bound both hold for $T_n[\phi]$ with the same
scale $a_n$. Indeed on this sector

$$
           |T_n[\phi]|\le C_\phi\big(v_n+C a_n\cos(2(r-c))\big).
                                                                    \tag{5}
$$

The expression in parentheses is a supersolution, nonnegative
everywhere by (4), the source positivity and (1) away from the
layer. It is uniformly positive at the source end. Comparison
proves (5). The same inequality bounds the $L^1$ norm of
$T_n[\phi]/a_n$ on the moving receiving edge over the **whole**
angular interval, using the local bound just proved for $v_n$
on a slightly larger interval.

The unscaled $T_n[\phi]$ tend to zero on compact subsets of
the receiving side by (5). Their source limit is the Dirichlet
solution on the fixed half-sector with the given end data
and zero elsewhere, including $r=c$. Indeed the lift and
coercivity give uniform $H^1$ bounds for the zero extensions.
Thus there is a common trace across $c$ and it is zero by the
receiving limit. Uniqueness of the half-sector solution gives
the assertion for the whole sequence. Write $D\phi$ for the
derivative of this limiting solution at $c$ pointing into its
source side. In the basis

$$
           S_j(\theta)=\sin(j\pi(\theta-s)/(t-s)),\qquad j\ge1,
$$

$D$ is diagonal with strictly positive entries by the radial
equation. The solution for a single mode has radial factor
zero at $c$ and one at the prescribed end. It has no other
zero, by coercivity on shorter intervals, and has nonzero
derivative by uniqueness.

Pass to subsequences with weak measure limits on the closed
interval of the scaled edge data of the tests, initially on
the countable basis of sines. For $T_n[\phi]/a_n$ denote
this limit by $f_\phi$. On the open interval we have

$$
                           f_\phi=\frac{D\phi}{d} f .             \tag{6}
$$

To prove it, apply the sign argument of Section 1 to
$T_n[\phi]-q v_n$ for each rational $q$. The bounds (1), (3)
and the receiving tip estimates hold by the separate bounds on
the two fields. For (3) on $T_n[\phi]$ use its zero sides
and the just proved half-sector limit. The local proof of (4)
only needs those bounds, so on $\{D\phi>qd\}$ we obtain
$f_\phi-q f\ge0$, with the reversed inequality on $\{D\phi<qd\}$.
These comparisons imply (6), for instance by bounding the
density between rational lower and upper bounds on intervals.
In detail, on any compact subinterval the comparisons for two
large opposite choices of $q$ first give absolute continuity with
respect to $f$. Then apply all rational comparisons simultaneously
outside a single $f$-null set. This proof also shows that any
endpoint masses left in the extracted limits have no bearing
on (6).

Perform the same construction from the other end using $w_n$
and end data $\psi$. Write $\widetilde T_n[\psi]$ for the test,
$\widetilde D\psi$ for its limiting derivative and $p_\psi$ for
the limit of its receiving edge values divided by $b_n$. Thus
$p_\psi=(\widetilde D\psi/e)p$ in the open interval.

## 3. Comparing the two ends

Integrate the symmetric energy pairing of the two test solutions
first using one equation, then the other. In the receiving strip
for $T_n[\phi]$ the fixed end of that strip has zero data for
this test. Green's identity in that strip against the solution
with $\psi$ there and zero at its moving edge gives

$$
 -\int_{\text{end of }\psi} \psi\,\partial_\nu T_n[\phi]\,ds
    =\int_{\text{receiving edge of }T_n}
                 T_n[\phi]\,\widetilde D_n\psi\,ds .              \tag{7}
$$

Here the left normal is outward from the sector, and
$\widetilde D_n\psi$ is the derivative from the moving edge
into that strip for the solution with end data $\psi$. In this
formula the end of $\psi$ is the fixed circle on which $\psi$
was prescribed, on either radial side. The strip contains no
material in its interior. Separation of variables gives uniform
convergence $\widetilde D_n\psi\to\widetilde D\psi$ by continuous
dependence of each radial equation on its endpoints.

The left side of (7) equals the same expression with the two
tests interchanged by symmetry of the full sector pairing.
Apply (7) on both sides, divide by $a_n+b_n$ and pass to
the limit. The line elements tend to $c\,d\theta$, and all
test derivatives vanish at $s,t$ so there are no endpoint
contributions. Using (6) gives

$$
      \int_{(s,t)} (D\phi)(\widetilde D\psi)
                     \left(\frac A d\,df-\frac B e\,dp\right)=0 .
$$

Choose $\widetilde D\psi=S_1$ and vary $D\phi$ through all finite
sine sums. These are uniformly dense in continuous functions
vanishing at both endpoints by odd extension and Fejér summation.
Since $S_1>0$ in the interior, this proves (2). The signs can
be restored by linearity.

[Checks](check_sector_transfer.py) verify the two normal signs
and the radius factors for separated tests.

**What worked.** A single field with positive limiting derivative
dominates the auxiliary tests on the whole sector. This gives
the same receiving scale for each test. The auxiliary Dirichlet
problems use no additional measured incident directions.

**Where this stops.** Equation (2) is local on intervals where
both derivatives are nonzero. To cover angles without a dense
row of clear tips the proof uses the two logarithmic bounds.
