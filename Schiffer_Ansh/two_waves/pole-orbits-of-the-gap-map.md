# Which poles of a planar gap map can be reached from the fluid?

Let $\overline K\subset W$ for two bounded Jordan domains in the plane. Compare $K\cup A$ and $W\cup A$ with the sound-soft condition. The common components $A$ may be absent or lie a positive distance outside $\overline W$. Assume $C^2$ boundaries and connected exteriors. Let $F$ map $a<|t|<1$ conformally onto $W\setminus\overline K$, with inner circle going to $\partial K$. It is holomorphic and one-to-one on a neighborhood of the closed annulus.

The following test uses just the **locations and orders of poles** in its simplest form. A pole of very large order on one ray need have no effect on the test at a pole on another ray.

**Theorem.** Suppose $F$ is meromorphic on the sphere except for a compact set $B\subset\{|t|<a\}$ of one-dimensional Hausdorff measure zero. Include zero in $B$. Suppose $F$ is regular at infinity, meaning that its value is finite. For each pole $P$ with $1<|P|<\infty$, consider only the points
$$
 \mathcal R(P)=\{a^{2j}P,\ a^{2j}/\bar P:j\in\mathbb Z\},
 \qquad R_r(z)=r^2/\bar z,\quad r\in\{a,1\}.
\tag{1}
$$
Require $\mathcal R(P)\cap B=\varnothing$. Write $n(z)$ for the order of the pole of $F$ at $z$, using zero at a regular point. Suppose that for every such $P$,
$$
 n(z)+n(R_r(z))<2n(P)
       \qquad(z\in\mathcal R(P),\ r=a,1).
\tag{2}
$$
Then for every $k>0$ and every incident direction $d$,
$$
 u^\infty_{K\cup A}(\cdot,d)\ne u^\infty_{W\cup A}(\cdot,d).
\tag{3}
$$

In particular (2) holds for poles of arbitrary orders if the only pole in each indicated set (1) is $P$ itself. There is no growth condition on approach to $B$. The theorem permits an infinite sequence of poles tending to zero, even if their images by repeated reflections are dense in the parameter plane.

Two refinements hold.

* Equality in (2) is allowed if both orders equal $n(P)$ and one physical coordinate is an ordinary Laurent series in the other. Specifically, put $F^\#(v)=\overline{F(\bar v)}$. Near the point $z$ in (2) require
  $$
  F(t)=c F^\#(r^2/t)+\delta(1/F^\#(r^2/t)),
       \qquad c\ne0,\quad \delta\ \text{holomorphic at zero}.
  \tag{4}
  $$
  In particular, equality for two simple poles is always allowed by local inversion.
* Without any condition at infinity, (3) holds as soon as **one** finite pole $P$ passing the test can be reached from the gap in the following sense. There is a path in the finite parameter plane from the gap to $P$ on which, before the endpoint, $F$ is finite and belongs to the exterior $E$ of $K\cup A$. We only need $F$ meromorphic on $\mathbb C\setminus B$ in this version.

Thus either of two arbitrary prescribed directions, including opposite directions, distinguishes this pair.

**Corollary for rational maps.** Suppose $F$ is rational, $B=\{0\}$, and the test above holds for all its finite exterior poles. Write $p,q$ for its orders at infinity and zero respectively, allowing order zero. Then (3) holds if
$$
       p=0,\qquad p>q,\qquad\text{or}\qquad p=q=1.
\tag{5}
$$
When $A$ is empty it also holds for $p=1$ with **any** $q$. No univalence of the continuation beyond the original collar is assumed.

## 1. A local estimate under reflection

Suppose the two patterns agree. By Rellich's lemma the total field $U$ for $K\cup A$ vanishes also on $\partial W$. Use $X=x_1+i x_2$, $Y=x_1-i x_2$ as independent complex variables and write
$$
 V(t,v)=U(F(t),F^\#(v)),\qquad
 V_{tv}=-(k^2/4) F'(t)(F^\#)'(v)V,\qquad
 V(t,r^2/t)=0\quad(r=a,1).
\tag{6}
$$
The last two identities start as analytic germs at the respective circles. We use [the integral formulas and initial continuation in Sections 1–3 of the rational gap proof](rational-maps-of-the-gap.md). Their derivations up to the initial annulus only use holomorphy on the collar. In particular the analytic continuation at the inner Dirichlet boundary follows from the local Fourier argument there.

Fix the pole $P$ being tested, $D=n(P)>0$. A horizontal parameter $t$ has label $t$, a vertical parameter $v$ has label $\bar v$. The order of its physical coordinate at either label $z$ is $n(z)$ and (6) exchanges the labels $z,R_r(z)$. This explains the conjugation in (1).

We bound growth only at the points of $\mathcal R(P)$. Let $\rho$ denote parameter distance to such a point in the appropriate copy of the plane. The estimate we propagate on each determination, uniformly through each bounded interval of lifted angles, is
$$
       |f|\le C_\epsilon \exp(\epsilon \rho^{-D})
                 \qquad\text{for every }\epsilon>0 .
\tag{7}
$$
The same estimate applies to variation on a radial approach with bounded circular turns. Indeed use Cauchy's estimate on disks of radius proportional to $\rho$, first taking a smaller $\epsilon$ on a slightly larger sector. Polynomial factors are absorbed by increasing $\epsilon$.

Consider two operations on the traces in (6).

1. Change the fixed coordinate along a compact history, using the two coordinate traces and the rectangle formula (6) of the rational gap proof. If the varying physical coordinate has order $j$, its length along the radial approach is $O(1+\rho^{-j})$. This operation costs at most a polynomial in $1/\rho$ times $\exp(C\rho^{-j/2})$. In all cases $j<2D$, so it preserves (7).
2. Pass from the horizontal to the vertical trace at a wall base, or conversely, using the zero diagonal in (6). In the common parameter $t$ the two coordinate functions are $F(t),F^\#(r^2/t)$. If their orders are $j,l$, the variation estimate (4) of the rational gap proof costs at most a polynomial times $\exp(C\rho^{-(j+l)/2})$. This preserves (7) under (2). The input must vanish at the wall base, as it does for (6).

In the equality case allowed by (4), use physical coordinates on the lifted neighborhoods of the two poles. Each coordinate is locally invertible for sufficiently small positive parameter distance and its modulus is comparable to $\rho^{-D}$. The lifts cover all bounded intervals of physical arguments, using the $D$th root of the reciprocal as local parameter. The input has subexponential growth in its own coordinate by (7). The output has at most exponential growth by the variation estimate just used. The subexponential conclusion of [Section 2 of the rational gap proof](rational-maps-of-the-gap.md#2-passing-a-simple-pole-in-both-coordinates) therefore applies. Its Laplace calculation uses precisely (4) on these lifted sectors. The two traces continue independently there by the rectangle formula. In the reverse direction (4) has an inverse of the same form by inversion at infinity. This proves (7) also for that operation.

## 2. Why infinitely many reflected points cause no difficulty

Adjoin to $B$ the poles of $F$ and infinity to get a closed subset $T$ of the sphere. It is closed since the poles are locally finite off $B\cup\{\infty\}$. Let $S$ be the union of all images of $T$ under finite strings of the two reflections (1), including the empty string. Both $T$ and $S$ have length zero in the spherical metric. This follows by countable subadditivity since each reflection is smooth on the sphere. All exclusions below are in terms of labels.

Although $S$ need not be closed, the following two facts suffice.

* In any connected open subset of the finite plane, points off $S$ can be joined inside that set by polygonal paths off $S$. In a disk, the directions to $S$ from either endpoint have angular measure zero by radial projection on countably many closed annuli about that endpoint. Choose an intermediate point outside both families of rays. A chain of disks gives the general case. The same projection argument gives a final straight segment to any specified point avoiding $S$ except at that endpoint, in any open range of angles.
* Each **finite** union of reflected copies of $T$ is closed and has a punctured neighborhood free of that union at every point of $\mathcal R(P)$. Indeed every reflected image of a tested label is again in (1), hence away from $B$ and the ends, where poles are isolated.

Here are the continuation details. Use as auxiliary germs those continuing along every path off some finite union as in the second fact, and satisfying (7) on every determination near each tested point on the logarithmic cover of a punctured disk. The finite union may depend on the germ. The base is always off $S$. These germs are closed under sums and further continuation off $S$. They include entire functions of the varying physical coordinate $X$ of growth $O(\exp(C\sqrt{1+|X|}))$ composed with $F$, and the vertical counterparts. This follows from $n(z)<2D$ on (1).

Both operations in Section 1 carry auxiliary germs to auxiliary germs, with the vanishing condition at the base for operation 2. Indeed the rectangle formula adds at most $T$ to the exclusions for the varying label. For operation 2, the input exclusions are reflected, and we add at most $T\cup R_r(T)$. The diagonal integral (5) of the rational gap proof continues the output whenever the input and the two coefficient functions continue holomorphically along the path. The integral equation there is solved along the actual path, including through critical points. The estimates of Section 1 apply at every tested point because each of these exclusion sets leaves a punctured disk there.

For the two original traces $V(t,\bar t_b), V(t_b,v)$ at a base $t_b$ in the gap off $S$, we propagate three properties on open annuli:

1. continuation along every path off $S$ in that annulus,
2. an auxiliary germ as the difference after any loop off $S$,
3. for a compact access in that annulus to a tested point, avoiding $S$ before the endpoint and ending along a straight segment, continuation on the logarithmic cover of some punctured disk there with (7).

In property 3 the disk may depend on the access. The assertion also allows a final smooth arc with nonzero tangent, as is obtained by reflection of a straight segment. Initially all properties hold in a collar of the closed annulus by the physical representation in [Section 3 of the rational gap proof](rational-maps-of-the-gap.md). In particular on a loop the logarithm in the two-dimensional Green kernel changes by an integer multiple of $2\pi i$ at each source. Its coefficient is an entire Bessel series of square-root exponential growth in the varying coordinate. The incident term does not change.

For clarity, operation 1 preserves the loop property because on returning the varying parameter, the other trace acquires only an entire function of its physical coordinate of square-root exponential growth. This is the integral over the extra compact history in the rectangle formula. Apply operation 1 to the difference of the solutions, whose varying trace is auxiliary by hypothesis. For operation 2 return **both** arguments around the same loop in the common parameter. The difference of the returned and starting solutions still vanishes on the diagonal. Each returned trace differs from the trace continued in its own argument alone by an entire term of the same growth, by integrating over the extra compact history at the other endpoint in the diagonal integral. Thus the difference of solutions has an auxiliary input vanishing at the base. Its output is auxiliary as well, and removing the entire term proves the assertion for the singly continued output. In both operations property 3 follows locally by the same formulas on the terminal punctured disk, after the compact initial history. Only the coefficient functions and the chosen input branch are needed on that disk.

Put $L=\log(1/a)$. Given the properties on $-L-b<\log|t|<b$, $b>0$, reflect this annulus across either rim. To obtain a trace there, change the fixed coordinate to a point on the wall, apply operation 2 from the opposite trace, and undo the change of fixed coordinate for the output. Choose the accesses to the wall point together on the physical slice, off $S$. This gives the original germ in the overlap by (6) and reversal of the fixed path. The old annulus and either reflected annulus have connected overlap even after removing $S$ by the first fact above. Thus at any switch of annuli the incoming determination differs from an available one by an auxiliary germ, by comparing against a common path in the overlap and using property 2. Continue this difference separately. The two reflected annuli intersect only inside the old one, if at all.

Every compact path uses only finitely many switches by the open cover **before** deletion. This proves properties 1 and 2 on the union, since the finitely many contributions on a loop are auxiliary. For property 3 take the last part in one annulus containing the endpoint in its interior. The finitely many auxiliary differences have punctured disks there by the second fact, and we intersect those disks with the terminal disk for the chosen branch. This proves property 3 without assuming a disk disjoint from the entire reflected set. The new range is $-2L-b<\log|t|<L+b$. Induction proves the properties along every compact access in $\mathbb C^*$.

## 3. Comparing with the physical wave

Suppose $P$ is reachable as in the theorem. Before the endpoint we can take the parameter path off $S$ by the first fact of Section 2, in the open inverse image of the fluid. Near $P$ the whole punctured disk maps into $E$. Choose the final angle there so that for $X=F(t)$,
$$
 \Re(\eta X)>c|X|,\qquad
 \eta=ik(d_1-i d_2)/2,\quad \sigma=ik(d_1+i d_2)/2 ,
\tag{8}
$$
where $d_1,d_2$ are the real components of the one direction $d$. This is possible since $\eta\ne0$ and the leading pole term sweeps a full circle. By the physical Green formula at fixed $Y_b=F^\#(\bar t_b)$ the horizontal trace is
$$
       e^{\eta X+\sigma Y_b}+O(\exp(C\sqrt{|X|})).
\tag{9}
$$
Indeed the boundary is compact and each squared distance $(X-w)(Y_b-\bar w)$ is $O(|X|)$ for a source $w$. On the terminal sector the continued logarithms cost at most $O(1+\log |X|)$, as in [Section 4 of the rational gap proof](rational-maps-of-the-gap.md). This is the same determination as in property 3 by continuation from the gap. Since $|X|$ is comparable to $\rho^{-D}$, (8)–(9) contradict (7).

To see why a finite pole can be reached when $F$ is regular at infinity, include infinity in the physical exterior, writing $E_*=E\cup\{\infty\}$. On the parameter sphere let $\Omega$ be the component of
$$
              \{|t|>a\}\cap F^{-1}(E_*)
$$
containing the gap annulus, with infinity allowed in $\{|t|>a\}$. The map $\Omega\to E_*$ is proper. Indeed a converging subsequence over a compact part of $E_*$ cannot reach the inner circle, which maps to $\partial K$, and its limit belongs to the same component by local connectedness. Its image is open and closed in $E_*$, hence all of it. In particular there is a pole in $\Omega$, necessarily finite in the regular case and outside $|t|\le1$. It can be reached inside $\Omega$ avoiding all other poles and the parameter infinity. This proves the theorem.

## 4. Rational maps with a pole at infinity

Assume equal patterns in the corollary. The same properness argument still applies. By Section 3 no finite pole can belong to $\Omega$, so $\infty\in\Omega$ and $p>0$.

For $p>q$ or $p=q=1$ we detail why [Sections 4–5 of the rational gap proof](rational-maps-of-the-gap.md) apply with arbitrary finite pole orders. In the loop argument of Section 2 keep only the auxiliary germ condition of continuation off a finite union, replacing (7) by the two bounds
$$
 O_\epsilon(\exp(\epsilon |t|^p))\quad(t\to\infty),\qquad
 O_\epsilon(\exp(\epsilon |t|^{-p}))\quad(t\to0)
$$
for every $\epsilon>0$ on bounded lifted angles. No local estimates at finite nonzero punctures are now needed. Each finite union contains only finitely many points since $F$ is rational. The initial loop terms and fixed-coordinate changes preserve these bounds because $q\le p$. For the diagonal operation the sum of the orders is $p+q<2p$ when $p>q$, and when $p=q=1$ the two simple poles satisfy (4) in local coordinates. Hence the same induction gives the loop property with these end bounds. In this use of the argument we propagate only properties 1 and 2, since neither end lies in the annuli.

The physical determination near infinity has (9). Any other horizontal determination reached by a compact path off $S$ there differs from it by an auxiliary germ. That difference has only finitely many possible punctures, so it has the stated bound on the lifted tail. Thus the hypotheses for the two comparisons in the cited proof are unchanged. In its notation, along $v=1/T$ the **same** vertical determination is used against $F(a^2 T)$ and $F(T)$. For $p>q$ the diagonal estimates cost $\exp(o(|T|^p))$ and the two positive incident rates on an appropriate ray differ by the factor $a^{2p}$. For $p=q=1$ the two continuations of the vertical Laplace transform have distinct required nonzero singularities, each regular for the other by the calculation there. Both cases contradict equality.

Finally take $A$ empty and $p=1$, with $q$ arbitrary. The proper map $\Omega\to E_*$ has degree one since the only preimage of infinity there is a simple pole. Indeed the number of preimages counted with multiplicity is locally constant by properness and the argument principle on small disks around each preimage. It follows that $\Omega$ has no boundary point $z$ with $|z|>a$. Such a point would have $F(z)\in\partial K$. Take points of $\Omega$ tending to $z$. Their images eventually lie in the physical gap, so they have preimages in the parameter gap tending to the inner circle, contradicting degree one. Consequently $\Omega=\{|t|>a\}$ on the sphere. Choose a ray avoiding the finitely many inner nonzero poles. The outward part maps into $E$ and the two ends have ordinary Laurent expansions. The [two-pole path theorem](two-poles-on-a-path-through-the-gap.md) proves (3) for every $q$. This finishes the corollary.

## 5. Example and limits of the test

Take $a=1/2$ and enumerate without repetition the rational pairs $(r_m,s_m)$ in $[0,2)\times[0,1)$ with $s_m\ne 1/2$, starting at $m=1$. Put
$$
 \tau_m=a^{2m+r_m}e^{2\pi i s_m},\qquad
 F(t)=\frac{t}{(1+t/1000)^2}+
             \frac1{1000}\sum_{m\ge1}\frac{2^{-m}}{t-\tau_m}.
$$
The series converges locally normally off zero and its listed poles, including at infinity. The inner poles have modulus at most $1/4$. The sole exterior pole $P=-1000$ is double, and no $\tau_m$ is on its ray. Thus (2) holds with $D=2$, although the dilates $a^{2j}\tau_m$ alone are dense in $\mathbb C^*$ by the enumeration. The initial gap is genuine. On $0.49\le |t|,|u|\le1.01$ the divided difference of the first term is
$$
              \frac{1-tu/1000^2}{(1+t/1000)^2(1+u/1000)^2}.
$$
It differs from one by at most $((1+h)^4-1+h^2)/(1-h)^4$ with $h=1.01/1000$. The series costs at most $0.001/(0.49-0.25)^2$. The sum is less than $0.022$, so the map is injective with nonzero derivative throughout the collar. The straight homotopy from the identity preserves this estimate and hence the order of the two circles.

The [exact arithmetic checks](check_pole_orbits.py) verify the collar bound and illustrate the distinction between (2), the simple-pole equality case, and a failure of the test. They do not establish continuation. What works is the control of each individual change of determination, even when the union of all possible exclusions is dense. If the reflected orders are too large the estimate for a change can be as large as the plane wave. Moreover the proof needs a suitable continuation of the gap map. It gives no general two-wave conclusion for arbitrary walls.
