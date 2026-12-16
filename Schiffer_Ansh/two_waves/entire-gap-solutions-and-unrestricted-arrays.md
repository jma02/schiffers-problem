# A fixed region with only three dimensions left after entire extensions

Fix $k>0$ in $\mathbb R^N$, $N\ge2$. Let $C$ be a nonempty bounded connected open set and put
$$
 X=\{u\in H^1_0(C;\mathbb R):(\Delta+k^2)u=0\},\qquad h=\dim X .
$$
Let $Y\subset X$ be the subspace of restrictions of real entire Helmholtz solutions and $Y_0\subset Y$ the subspace for which this unique extension tends to zero at infinity. Write $t=\dim Y$ and $t_0=\dim Y_0$.

Consider all experiments $(D,\{a,b\})$ where $D$ is a bounded nonempty sound-soft obstacle with $C^2$ boundary and connected exterior, $a,b$ are distinct unit directions (possibly opposite), $C$ is in that exterior, and **both total fields vanish on $\partial C$** in their continuous traces. This includes matching comparisons with a fixed region of disagreement. An example is
$$
 D=A\cup K,\qquad D'=A\cup W,\qquad
      \overline K\subset W,\qquad C=W\setminus\overline K
$$
with fixed $K,W$ and arbitrary common material $A$ outside and separated from $\overline W$. No initial bound on the number, location or sizes of the components of $D$ is imposed.

**Theorem.** If $h-t<3$ there are no such experiments. Suppose
$$
                               h-t=3 .                              \tag{1}
$$
Then the following hold.

1. All possible obstacles $D$ lie in one ball depending only on $C,k$. There is a finite set of unoriented lines such that **each pair contains at least one direction on these lines**.
2. If $h\le7$ **or** $t_0=0$, there are only finitely many choices of $(D,\{a,b\})$, even with both directions allowed to vary. One may include all competitors $D'$ giving the same full complex far fields for the two prescribed directions, with no bound on $D'$.
3. In particular for a region with $h=4$ and at least one nonzero entire eigenfunction, the list is finite. If an experiment exists then $t=1$, $t_0=0$, and this one eigenfunction determines a finite list of explicit incident combinations and patterns in the nonopposite case. For opposite waves it determines the incident axis and a finite list of possible solids by its nodal domains.

The [earlier result through multiplicity seven](seven-solutions-with-blocked-exteriors.md) assumes an enclosing ball. The point of (1) is that it forces one. The argument for $t_0=0$ needs no upper bound on $h$. Finiteness of the experiments does not prove uniqueness for a member of the list.

## 1. A combination in a fixed finite-dimensional space

For a finite angular measure $p$ put $H_p(x)=\int e^{ik\theta\cdot x}\,dp(\theta)$, using the same notation for a density relative to sphere measure. Let $J$ conjugate and reverse directions. Thus $H_{Jp}=\overline{H_p}$. We use the normalization of [the measured-pattern test](four-measured-patterns-and-entire-fields.md), with $F_D$ the far-field operator and $I+c_k F_D$ unitary.

The four real and imaginary parts on $C$ span a real four-dimensional subspace $V\subset X$ by the independence and truncation arguments of that test. Its proof applies verbatim here. It needs just the connected exterior of $D$ and the stated zeros on $\partial C$. In particular $\dim(V\cap Y)\le1$, and every nonzero member of $V\cap Y$ extends as
$$
      f=H_\mu+H_v,\qquad
      p=A\delta_a+B\delta_b,\qquad
      \mu=p+Jp\ne0,\qquad v=c_k F_Dp=Jv.                          \tag{2}
$$
Here $\mu$ is atomic, $v$ is an analytic density, and $f$ vanishes on $\partial D$ as well as $\partial C$. This proves the assertion for $h-t<3$. Under (1) every experiment supplies such an $f$ by the dimension formula. Its two patterns have rank three in the measured-pattern test.

Take the real subspace of $Y$ of fields whose entire extensions are sums of finitely many plane waves and an angular integral with analytic density. Both pieces are unique by injectivity of the Fourier transform on finite measures. Choose a basis. The union $S$ of the finite atomic supports of these basis fields is finite and the densities span a finite-dimensional real space $M$ of analytic functions. Thus (2) has $\operatorname{supp}\mu\subset S$ and $v\in M$. This proves the finite set assertion. For nonopposite waves both directions with nonzero coefficients in $p$ lie in $S\cup(-S)$. For opposite waves both directions do as well, since $\mu\ne0$. One of the two measured directions can have coefficient zero in the combination, so this argument alone need not fix the second line.

Normalize by a real factor so the sum of squared moduli of the point masses of $\mu$ is one. We claim a uniform bound
$$
                               \|v\|_2\le C_{C,k}.                   \tag{3}
$$
In fact unitarity gives, writing $p_d$ for an atomic coefficient,
$$
 \|v\|_2^2
       =-2\Re\sum_d \overline{p_d}v(d)
       =-\sum_d\overline{\mu_d}v(d).                              \tag{4}
$$
For the first equality approximate the point masses by smooth bumps. The $L^2$ norm of the approximating input cancels from the two sides of the isometry identity. The images under $c_kF_D$ converge uniformly by smoothness of the kernel, and the input measures have bounded total variation for this fixed experiment. For the second equality use $Jv=v$. The evaluation map $v\mapsto(v(d))_{d\in S}$ is bounded in the $L^2$ norm on $M$ by finite dimensionality. Cauchy–Schwarz yields (3). In particular a large purely imaginary standing wave added to the incident combination cannot spoil the estimate.

## 2. Bounding the walls

The outgoing corrections for the combinations $p$ have patterns $v/c_k$ in a fixed bounded part of a finite-dimensional space. Choose a basis of the real span of the patterns **that actually occur**, each basis member coming from one experiment. Outside a fixed ball containing the basis obstacles we can realize every one of the patterns by a bounded linear combination of these basis outgoing waves. These reference waves and their gradients tend uniformly to zero at infinity by the exterior representation. The bound and ball can be chosen using the family defined by $C,k$ alone. The physical correction for any given experiment agrees with its reference wave on the unbounded common exterior by Rellich's lemma.

Here is the [supporting point argument](one-equal-amplitude-measurement.md) in this setting. All possible directions in the support of $p$ belong to a fixed finite set. Take a basis of unit normals, none parallel to a difference of two distinct members of this finite set. Use each normal with both signs. For any of them, say $\nu$, consider a point $x$ maximizing $\nu\cdot x$ on $\overline D$. If the support value exceeds the radius of the reference ball, the exterior side of the wall near $x$ is connected to infinity in the common exterior through the supporting half-space. Thus the reference wave $w$ and its first derivatives agree with those of the physical correction from that side. For two nonzero terms choose a unit tangent vector $e\perp\nu$ with $e\cdot(a-b)\ne0$. The zero trace and its tangential derivative give
$$
 \begin{pmatrix}1&1\\ik e\cdot a&ik e\cdot b\end{pmatrix}
  \binom{A e^{ika\cdot x}}{B e^{ikb\cdot x}}
                  =-\binom{w(x)}{\partial_e w(x)}.                \tag{5}
$$
The vector on the left before matrix multiplication has norm at least $1/2$ because $\mu=p+Jp$ has atomic norm one. Pick just one $e$ for each normal and ordered pair. The finitely many matrices have uniformly bounded inverses. Thus the support value cannot be arbitrarily large. With just one term the first row suffices. The intersection of the resulting half-spaces is bounded, proving the enclosure.

For $h\le7$ we can now apply [the fixed-ball theorem](seven-solutions-with-blocked-exteriors.md), even when the obstacles of two different experiments together block access from $C$ to infinity, to obtain finiteness. The argument to this point did not require $t_0=0$.

## 3. No decaying entire eigenfunction

Assume $t_0=0$. For a specified choice of one or two distinct lines from $S$, all fields (2) supported on these lines are proportional over the reals. Indeed the [independent lines proof](cancellation-on-independent-lines.md) puts the atomic vectors vanishing with a correction on $\partial C$ in one complex line at most. The $J$-fixed vectors in such a line have real dimension at most one. Two fields with identical atomic part would differ by a decaying entire eigenfunction of $C$, hence would be equal.

We justify that use of the independent lines proof because $C$ need not be smooth. The fields used here vanish pointwise on $\partial C$. In the common-zero continuation arguments of that proof and [the two-plane proof](plane-waves-plus-regular-densities.md), a wall graph provides initial common zeros on a bounded $t$ interval for real $s$ near zero. Instead start the line at an interior point of $C$. After a small translation of that point along $\ell$ it remains inside $C$, and the line must exit in bounded distance. This also allows the open choice of initial phases used in the independent lines proof.

There is one extra detail in the equal-amplitude nonparallel step of the two-plane proof. The starting zeros must avoid the parallel hyperplanes on which the two plane terms sum to zero, since some of their factors are divided out. Start inside $C$ in the open slab between two successive such hyperplanes and join that point to a point outside $\overline C$ in the same slab. We may do this by a finite polygonal path in the slab with all segments parallel to vectors arbitrarily close to the chosen atomic direction $a$. Indeed take a basis of unit vectors close to $a$, split the straight displacement into many equal steps and implement each step in the basis. The deviations from the segment tend uniformly to zero. Perturb the intermediate vertices slightly so none is on $\partial C$, keeping all directions within the allowed open cones about $\pm a$. Some segment then starts inside and ends outside $\overline C$. The same is true after small translations along $\ell$. Its direction up to sign can replace $a$ as the vector multiplying $t$ in that proof. The strict strip inequalities at the two fixed heights persist by continuity, as detailed in [Section 2 here](cancellation-on-independent-lines.md). The two projected frequencies in $t$ stay distinct, the simple real zeros stay equally spaced and the endpoint frequencies in the $s$ variable are unchanged. The segment supplies the required initial zeros off the hyperplanes, regardless of the choice of orientation of $t$. This verifies the only additional geometric input.

Consequently there are just finitely many possibilities for the normalized $(\mu,v)$ in (2). We treat their one-line and two-line possibilities separately.

* **Nonopposite measured directions.** For each line present, choose which sign was actually incident. Its coefficient in $p$ is the corresponding mass of $\mu$. Thus we know a finite list of pairs $(p,v/c_k)$, even when only one of the two measured directions contributes. For each, the [finite list for a fixed two-plane sum](one-equal-amplitude-measurement.md) or the [single-wave finite list](../scratchpad/finitely-many.md) gives only finitely many $D$. For each $D$ at most $h$ distinct incident directions can have the required zero traces. Their complex total fields on $C$ are independent by unique continuation to infinity, comparison of the incident sums and mean square averaging. This counts the second direction even when its coefficient in $p$ is zero.
* **Opposite measured directions.** The nonzero $\mu$ determines the axis but need not determine $p$. Fix the corresponding field $f$. Every candidate has boundary in $\{f=0\}$ and lies in the fixed ball from Section 2. Each candidate contains whole nodal domains of $f$, meaning connected components of $\{f\ne0\}$. More precisely each nodal domain meeting $D$ is contained in $D$ by continuity and connectedness, since it misses $\partial D$. There are only finitely many such domains contained in the ball. They are disjoint, and restricting $f$ to each one gives a Dirichlet eigenfunction by truncation, hence a uniform positive volume bound by Faber–Krahn. The chosen domains determine $D$ by taking the interior of the closure of their union, since $D$ is regular open and the zeros have empty interior. This gives a finite list for the axis.

For every resulting $D$ and pair, all competitors are counted by the finite list for its first wave. Finally if $h=4$ and $t>0$, existence forces $h-t=3$ and $t_0=0$ by [the measured-pattern theorem](four-measured-patterns-and-entire-fields.md). The single entire eigenfunction must have precisely the form (2) up to scale, which gives the stated alternatives.

**What worked.** The three-dimensional quotient forces an entire real part. Its finitely many possible atomic frequencies limit the incidence combinations. The energy identity then bounds their patterns, even when the opposite incident coefficients cannot be recovered. A basis of actual outgoing solutions converts this into an enclosure shared by the whole family.

**Where this stops.** The general multiplicity-four case can have $t=0$. In that case none of the four required real fields need have an entire extension. The enclosure just proved also does not by itself establish finiteness when $h>7$ and $t_0>0$.

[Checks](check_entire_gap.py) verify the real-part reduction of the energy pairing, the signed supports and the supporting-point matrices.
