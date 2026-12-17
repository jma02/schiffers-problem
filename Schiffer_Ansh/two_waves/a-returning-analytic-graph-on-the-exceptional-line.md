# A returning analytic graph on the exceptional line

In the setting of the [necessary graph theorem](a-necessary-graph-on-the-exceptional-line.md), let the planar true obstacle have a rational exterior map $f$ with simple poles at infinity and zero. Write $a$ for the leading coefficient and $b_1$ for the residue at zero. The remaining opposite directions satisfy
$$
               c=a/\bar b_1=d^2,\qquad |d|=1,\qquad d,-d
$$
in complex notation. The competitor is any admissible bounded $C^2$ sound-soft solid with connected exterior.

**Theorem.** If a distinct match exists at any $k>0$, the continued common zero curve through the reached off-rim arc contains, on suitable fixed accesses, a germ
$$
                   u=\phi(t),\qquad \phi(0)=0,\qquad \phi'(0)=1,             \tag{1}
$$
where $\phi$ is holomorphic on a full disk about zero and $\phi(t)\not\equiv t$. The zero identities continue along this graph for arbitrarily many turns about zero. In physical coordinates
$$
      X=f(1/t)-f(1),\qquad Y=\overline{f(\bar u)-f(1)}
$$
the relation has the convergent form $X=cY+\widetilde\Delta(1/Y)$, with $\widetilde\Delta$ holomorphic at zero. In particular all the local graphs selected on consecutive half-turns in the proof below join up and have the same displacement constant. The holomorphic relation need not be assumed for either an arc or a parametrization of the competitor.

The issue in passing from sectorial expansions to (1) is that the same formal expansion can describe different holomorphic functions on a narrow sector. We use both measured fields to join simple roots through the intervening directions and obtain factorial bounds on the expansion over more than a full turn.

## 1. The singular terms cancel on a translated straight line

Choose the first of the successive half-turns in the necessary graph theorem, and give the corresponding incident field the plus sign. Fix
$$
 \alpha=ik\bar d/2,\quad \beta=ikd/2=c\alpha,\quad
 x=\alpha X,\quad v=\beta Y,\qquad z=x+v,\quad w=x-v .
$$
Here $d$ denotes that choice of sign. Write $U_+,U_-$ for the normalized fields with incident terms $e^{\pm z}$. They solve $U_{xv}=U$. The matching diagonal $t=u$ has equation $x=v+\delta(v)$, where $\delta$ is holomorphic at infinity. We work on fixed determinations of the lifted exteriors, always with $w$ in a fixed bounded disk, enlarged as needed. Throughout, an access to a point on a lift specifies the paths used in both coordinates.

We show a local fact about either field $U$ with sign $\varepsilon=1$ or $-1$. On a determination about the positive $z$ ray, take $Z_0$ large positive and form
$$
    \mathcal L(p,w)=\int_{Z_0}^\infty e^{-pz}
                U((z+w)/2,(z-w)/2)\,dz .                                 \tag{2}
$$
Initially $\Re p$ is large. This transform continues along paths off $1,-1$ in the finite plane. Near either point $p_*$ on a fixed continuation it is meromorphic in $\sqrt{p-p_*}$ with at most a simple pole in that local coordinate, jointly with $w$ holomorphic. The same assertion holds when starting about a negative ray in the variables $-x,-v$.

Here are the details. First choose matching lifts. Fix $v_0$ large positive, $\delta_0=\delta(\infty)$, $x_0=v_0+\delta_0$ and use the translated traces
$$
       u_0(l)=U(x_0+l,v_0),\qquad h(l)=U(x_0,v_0+l),\qquad
       H(q)=\int_0^\infty e^{-q l}h(l)\,dl .
$$
The first trace is $A e^{\varepsilon l}$ plus a small trace, where $A=e^{\varepsilon(x_0+v_0)}$. Small means bounded by $C e^{C\sqrt{|l|}}$ on fixed accesses and bounded intervals of lifted angles at infinity. This is [the simple pole trace bound](equal-pole-small-traces.md) with compact transport of the opposite anchor. Both traces are at most exponential there. For the second one the initial exponential bound follows from the two moving lengths $O(1+|l|)$ in [the centered continuation estimate (3)](../scratchpad2/rational-centered-continuation.md).

Set $S=q+1/q$ and $D=q-1/q$. Formula (4) of [the equal-order Laplace calculation](../scratchpad2/equal-track-laplace-test.md), in these scaled variables, reads
$$
 D\int_0^\infty e^{-Sl}U(x_0+l+b,v_0+l)\,dl
        =e^{b/q}qH(q)+Q(q,b),                                             \tag{3}
$$
where
$$
 Q(q,b)=\int_0^b e^{(b-t)/q}u_0'(t)\,dt+
                \int_0^\infty e^{-qt}u_0'(b+t)\,dt .
$$
Take $v_0$ large enough for the desired $b$ disk. In $Q$ the only singularity away from $q=0$ is the simple pole $A\varepsilon e^{\varepsilon b}/(q-\varepsilon)$, by rotation for the small trace.

In fact
$$
                           H(q)+\frac{A}{q-\varepsilon}
$$
is holomorphic through $\varepsilon$ on every fixed continuation. To check this stronger conclusion in (5)–(6) of the equal-order calculation, substitute $H(q)=H_{\rm r}(q)-A/(q-\varepsilon)$. For every bounded shift $b$ the resulting known numerator
$$
                 Q(q,b)-\frac{Aq e^{b/q}}{q-\varepsilon}
$$
is holomorphic there since $1/\varepsilon=\varepsilon$. This is a joint cancellation in $b$, so it also holds coefficient by coefficient for $b=\delta(v_0+l)-\delta_0$ expanded in $1/(v_0+l)$. In the integral equation the numerators for positive degrees occur under integration with $dS/D=dq/q$. Thus the new unknown $qH_{\rm r}$ has a holomorphic inhomogeneous term and holomorphic Volterra kernel through $\varepsilon$. The factorial majorants in (5)–(6) of that calculation hold on the added disk by Cauchy's estimate in $b$ after cancellation. Splitting off the fixed prior history and solving by ordered iteration on the disk proves the assertion. No logarithm is left.

It follows from (3) that the only local denominator away from zero is $D$. Changing the two accesses from matching to actual adds a solution with two small traces, by [the simple pole estimate](equal-pole-small-traces.md) and the compact endpoint integrals. Its two shifted trace transforms are holomorphic on the logarithmic plane by ray rotation. Hence (3) again has only the denominator $D$. Finally set $b=w-\delta_0$, $z=2l+2v_0+w$, $S=2p$. The change of the initial endpoint costs a holomorphic finite integral. Since $q=p\pm\sqrt{p^2-1}$ and $D^2=4(p^2-1)$, this proves the assertion for (2). Starting in $-x,-v$ interchanges the incident signs and gives the same calculation.

## 2. A uniform estimate through the intervening ray

Take one adjacent pair of determinations, initially with $\arg z=0,\pi$. We will use both fields separately in this step. For either put
$$
                        F(z,w)=U((z+w)/2,(z-w)/2).
$$
On every fixed sector under consideration $F$ grows at most exponentially in $|z|$ on bounded $w$ disks. Indeed the traces are at most exponential and the rectangular integration costs at most $\sum_{j\ge0}(C|z|^2)^j/(j!)^2$ up to initial exponential bounds. Uniformity holds on bounded lifted angle intervals by the same path estimates as for (3).

Fix a small $0<\theta<\pi/4$ inside the sectors of the two local graphs. For $\theta\le\arg z\le\pi-\theta$ we claim
$$
        F(z,w)=I_+(z,w)+I_-(z,w)+O(e^{-a_0|z|}),                           \tag{4}
$$
for some $a_0>0$. Here $I_\pm$ are finite integrals from $\pm1$ to a common point $iL$, $L>0$, of the form
$$
       \int_{\pm1}^{iL} e^{pz}\frac{B_\pm(p,w)}{\sqrt{p\mp1}}\,dp,          \tag{5}
$$
with $B_\pm$ holomorphic on neighborhoods of the straight segments and in $w$. All orientations and constant factors are included in $B_\pm$. The jump used for $I_-$ starts on the next determination, reached by increasing the lifted angle of $z$ by $\pi$.

For the first ray rotate the integration from $Z_0$ in (2) to the direction of $z-Z_0$, whose angle $\theta'$ tends to $\theta$. These transforms agree by continuation from large positive $p$. Uniformly at infinity on the side $\Re(e^{i\theta'}p)\ge-\eta$, for a small fixed $\eta>0$, we have on the initial exterior determination
$$
          e^{p Z_0}\mathcal L(p,w)=F(Z_0,w)/p+O(|p|^{-2}).
$$
In fact for large $|p|$ turn the ray from $Z_0$ so that $p$ times its direction is positive real. All needed angles stay a fixed distance from the negative real axis. Thus for large $Z_0$ the translated rays stay in the holomorphic exterior sector, and integration by parts twice proves the estimate by the exponential bound on the field and its derivatives. The turns use overlapping decay sectors as in the inversion in [the small trace proof](equal-pole-small-traces.md).

Subtract $e^{-p Z_0}F(Z_0,w)/(p+2)$ for absolute inversion. Its explicit inverse is exponentially small on this ray. Fourier inversion on the rotated line of absolute convergence and contour deformation to $\Re(e^{i\theta'}p)=-\eta$ leave just the cut from $1$ to $iL$, with $L\sin\theta>\eta$ and $\eta<\cos\theta$. More explicitly, use the cut up to its intersection with the new line, which stays away from $-1$ and $-2$. The horizontal connectors in the rotated coordinates vanish by the subtracted estimate. Each half of the new line contributes $O(e^{-a|z|})$, using the two determinations at the intersection and the initial determination at the two remote ends. The small circle at $1$ vanishes by Section 1. The two bank values differ by a holomorphic numerator divided by $\sqrt{p-1}$, since the integer powers in the local expansion cancel. The segment can be extended to $iL$ with exponentially small error. This proves $F=I_++O(e^{-a|z|})$ there, uniformly on the fixed $w$ disk. The same argument at $\arg z=\pi-\theta$ in the variables $-x,-v$ gives the formula with $I_-$, using the reflected cut in the transformed variable.

On each edge the other integral is exponentially small by the real parts at its two endpoints. Apply the sector maximum principle to $(F-I_+-I_-)\exp(-i a' z)$ with a sufficiently small $a'>0$. The opening is strictly less than $\pi$ and the growth at most exponential. The product is uniformly bounded, which proves (4). On a lower half-turn one uses the endpoint $-iL$ and the opposite exponential weight. The proof holds on each lifted half-turn using its own initial and final germs.

We record two consequences. On the first ray the leading coefficients of $\sqrt{2\pi z}e^{-z}F(z,w)$ on bounded $w$ disks are
$$
                  2(w-w_0)\quad\text{for }U_+,\qquad
                  0\quad\text{for }U_- .                                \tag{6}
$$
Here $w_0=\delta_0+\alpha C$ from the first local graph. For the first field this is (5) of the necessary graph theorem, since $N=\sqrt{z^2-w^2}=z+O(1/z)$ and $w=\alpha(X-cY)$. For the second, the regular angular formula at the opposite saddle has leading term independent of bounded $w$ because $s$ differs from its limit by $O(1/z)$. This term vanishes by the common graph. These statements hold also on a small sector by the estimates there. At the other ray, with $\sqrt{-2\pi z}e^z$, the two fields exchange roles and the active coefficient is $-2(w-w_1)$ for the next constant $w_1$ in the same $w$ coordinate.

On the portion of the sector where $\Re z\ge0$, the integral $I_+$ has its ordinary endpoint expansion uniformly: the real exponential decreases by at least a fixed positive multiple of $|z|$ between its endpoints. For $I_-$ the analogous assertion holds near the imaginary ray, and away from that ray on this portion both endpoints have a strict gap below $\Re z$. The respective leading coefficients are those just identified, since the endpoint moment expansions of (5) continue from the two edges. Consequently
$$
          \sqrt{2\pi z}\,e^{-z} F_+(z,w)=2(w-w_0)+O(1/|z|)
                                   \quad (\Re z\ge0) .                    \tag{7}
$$
Here $F_+$ denotes $F$ for $U_+$. The zero leading coefficient at the negative endpoint is essential at $\Re z=0$. Similarly for $F_-$ on $\Re z\le0$ we obtain the active coefficient $-2(w-w_1)$. Both estimates hold also on every fixed overlap strip $|\Re z|\le M$ since the two exponentials there have bounded ratio. These estimates apply in the stated sector, and the original local estimates cover the small sectors at the two real rays.

## 3. Joining the graphs and returning after one turn

Take the $w$ disk large enough for all the finitely many constants being compared. On the right portion, including its extension by one unit into the overlap strip, (7) gives a unique simple zero near $w_0$ by Rouché. It varies holomorphically with $z$ and agrees on the first edge with the local graph, reparametrized by $z$. This reparametrization is valid since $z=N+O(1/N)$ on the local graph with derivative $1+O(1/N^2)$ on smaller sectors, by Cauchy's estimate. The inverse exists there for large $z$ by applying Rouché on a fixed small circle about $N=z$. The other fields vanish on the continued graph by the identity theorem. The same construction from the left uses $F_-$. On the overlap the continued first graph must also give a zero of $F_-$ in the fixed disk. Its estimate forces $w_0=w_1$ and equality of the two graphs by simplicity. This joins the local graphs on any fixed finite run of successive determinations.

Here are details of the return argument. On each of the edge rays the graph $w(z)$ satisfies an estimate with constants $C,A$ independent of $n$ and $z$,
$$
               \left|w(z)-\sum_{j<n}a_j z^{-j}\right|
                         \le C A^n n! |z|^{-n} \qquad(n\ge1).              \tag{8}
$$
Initially the coefficients may depend on the ray. To see the estimate, use (4)–(5) for the active field. After the normalization in (7), the other integral and the error are exponentially small. Taylor expansion of the holomorphic numerator at the active endpoint on a fixed short portion gives coefficients $f_j(w)$ bounded by $C_1 A_1^j j!$ on a fixed disk about the limiting root. The remainder after $n$ terms is at most $C_1 A_1^n n! |z|^{-n}$ for $n\le d|z|$ with $d>0$ sufficiently small. Indeed the Taylor tail on that portion is bounded by $C_2^n$ times distance to the power $n$, and integration gives the moment $\Gamma(n+1/2)$ with a fixed angle margin. Extending the polynomial integrals to infinity costs an exponentially small error by the same margin and $n\le d|z|$. The rest of the original segment costs an exponentially small error as well. The identical estimate works on the other edge with the corresponding sign.

For the implicit equation use the polynomial $\sum_{j<n} f_j(w)\tau^j$, $\tau=1/z$. On $|\tau|\le d_1/n$ for small fixed $d_1$ it and its first derivative differ from the nondegenerate linear leading term and derivative by $O(|\tau|)$. Its nearby root is holomorphic and uniformly bounded there. The first $n$ Taylor coefficients are the formal implicit coefficients, independent of the truncation through this order. Cauchy's estimate on the half disk bounds the Taylor error by $C_3(2n/d_1)^n|\tau|^n$. The actual root differs from the polynomial root by at most a constant times the equation error by the derivative bound. This proves (8) for $|z|\ge C_4 n$, using $n^n\le e^n n!$. Also $|a_j|\le C_5 A_5^j j!$ by taking truncation $j+1$. For $|z|<C_4 n$ use boundedness of the graph and these coefficient bounds. In fact after multiplication by $|z|^n$ each term costs at most $C_5 A_5^j j!(C_4 n)^{n-j}$, which is at most $C_6^n n!$ using $j!\le n^j$. This proves (8) in the remaining range.

The edge series agree. First the limits agree by the overlap argument. If the coefficients below degree $j$ agree, multiply the common remainder by $z^j$. This holomorphic function has polynomial growth and is bounded on the two edge rays of the intervening sector of width less than $\pi$. The sector maximum principle bounds it throughout. Its two edge limits must coincide. For detail, the same bounds hold on slightly enlarged sectors by choosing the edges slightly farther out within the local sectors, where the series is unchanged by the original local expansion. Dilating $z$ by positive factors tending to infinity gives a normal family there. Any limit is constant by its known values on one interior ray, so has that same value on the other. This proves agreement by induction. Across each small sector about a real ray we already have a single expansion from the original local graph.

Apply the maximum principle again to $z^n$ times the remainder in (8) for each fixed $n$. On the fixed inner arc the boundedness of $w$ and the coefficient bounds cost at most $C A^n n!$ with enlarged constants. Thus (8) holds uniformly on the whole intervening sector. The same argument spans the small sectors between edge rays. There are only finitely many sectors in the run, so a single pair of constants suffices.

Take, for example, six successive half-turn indices as permitted in the necessary graph theorem. On a lifted sector of opening strictly greater than $\pi$ both $w(z)$ and its continuation one turn later exist and satisfy (8) with the same series in $1/z$. Subtract and take $n=\lfloor |z|/(2A)\rfloor$. Since $n!\le n^n$, their difference is bounded by $C'e^{-a|z|}$ for some $a>0$. This forces identity. Indeed a rotated, translated half-plane fits in the sector outside the inner circle, including its finite boundary points. A nonzero bounded holomorphic function there has integrable negative logarithm on the boundary with weight $1/(1+t^2)$ by the disk map, Jensen's inequality at a nonzero value and Fatou's lemma. Exponential decay on the boundary violates this. Analytic continuation now gives equality throughout the overlap.

Hence $w$ descends to a bounded single-valued function near infinity and is holomorphic in $1/z$ there. Inverting $v=(z-w)/2$ gives the claimed convergent relation in $Y$. Since $A(t)=f(1/t)-f(1)$ and $B(u)=\overline{f(\bar u)-f(1)}$ have leading terms $a/t,\bar b_1/u$ and $c\bar b_1=a$, inversion of their simple pole charts gives (1). The graph contains local pieces of the original continued common curve, and its identities extend with the graph along every turn by analytic continuation on the lifted product. If $\phi(t)=t$ identically, continuation on the original normalized component gives $t=u$ back on the physical arc. There $u=1/\bar t$, contradicting the off-rim choice.

**What worked.** The joint pole cancellation in (3) leaves only square-root branch points. The two fields control opposite ends of the finite integrals, giving a common graph through the transition. The factorial estimate on more than a turn excludes separate graphs with merely the same coefficients. [Checks](check_returning_graph.py) verify the pole cancellation, test the two endpoint factors and exhibit the need for a sufficiently wide overlap.

**What remains.** This proves a local analytic relation returning after a circuit. It does not yet prove that the returning relation is the original diagonal or that it continues algebraically over the sphere.
