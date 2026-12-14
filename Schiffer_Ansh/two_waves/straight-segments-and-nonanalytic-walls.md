# One prescribed wave when the only analytic parts of the wall are straight

**Theorem.** Let $D$ be a bounded nonempty planar sound-soft solid with $C^2$ boundary and connected exterior. Suppose there are finitely many pairwise disjoint closed straight segments on its boundary such that the remainder contains no nonempty real analytic open arc. There is no restriction on the positions, directions or lengths of the segments. For any $k>0$ and any prescribed $d\in S^1$, equality of the full complex far fields
$$
            u^\infty_D(\hat x,d)=u^\infty_{D'}(\hat x,d)
                         \qquad(\hat x\in S^1)
$$
implies $D'=D$ for every admissible sound-soft competitor $D'$. In particular either member of a prescribed pair of plane waves suffices. Here and below solids include their boundaries. Disconnected material is allowed on both sides.

For zero segments this is the [result without analytic arcs](../scratchpad2/green-heights-and-arbitrary-planar-walls.md). The new case includes straight segments inside indentations, even when both extensions of a segment along its supporting line run back into the material. At the endpoints of a segment the wall can join the remaining boundary to arbitrarily high order.

The idea is to glue two copies of the exterior along just the straight segments. Odd reflection gives the actual wave on the resulting surface. A positive harmonic function on it will have zero normal derivative on **every** zero arc of the wave. We prove this using a complexification on the product of two covering disks. The two disks keep track of the two complex coordinates independently. A useful point is that although repeated reflections can move points arbitrarily far, they preserve lengths. This gives a direct estimate without any restriction on the group of reflections.

## 1. The doubled exterior

Suppose there is at least one segment. Write $E=\mathbb C\setminus D$. Give one copy of $E$ its usual complex coordinate and the other the conjugate coordinate. Join corresponding interior points of the specified segments. Use the ordinary Euclidean reflection across each supporting line to give charts at the joins. Omit the rest of the boundary, including the endpoints, and omit the two infinities. Call the connected surface $Y$. Its plane charts have orientation-preserving rigid motions as transition maps.

The following description at the missing boundary will be useful. First add the two infinities as ordinary points in inverse coordinates. At a point in the remainder of the boundary, a local conformal flattening of $E$ gives a half-disk chart, with derivative continuous and nonzero up to the wall. For example take a positive harmonic function on a small smooth-sided subdomain with zero data on the local wall and positive data elsewhere. Boundary regularity and Hopf's lemma give a conformal chart by adjoining a harmonic conjugate. At an endpoint choose the flattening to put the joined segment on the positive real radius, with endpoint zero. Use its conjugate on the other copy. The charts agree across that radius by reflection, so the result is a slit disk with the negative real radius missing. Taking a square root gives a half-disk at the new boundary point. This constructs a compact bordered surface with ordinary conformal boundary charts. In particular a fixed smooth metric in these charts controls Euclidean path lengths on each copy away from infinity, including at endpoints. In fact the differential of the physical coordinate is $O(|s|)$ in a square-root chart $s$.

The boundary is nonempty since a closed $C^2$ wall cannot be made of the finitely many disjoint segments. On this compact surface let $g$ be the sum of the two Dirichlet Green functions with logarithmic poles of coefficient one, one at each infinity. Thus on $Y$,
$$
  g>0,\qquad \Delta g=0,\qquad g=\log|\xi|+O(1)
                    \quad\text{at either end},                   \tag{1}
$$
where $\xi$ is the coordinate of that copy. It is zero on the remaining boundary. By the symmetry interchanging copies it has zero normal derivative on all the joins. At a segment endpoint $a$ its restriction to either copy satisfies
$$
        g=O(|\xi-a|^{1/2}),\qquad
        |\nabla g|=O(|\xi-a|^{-1/2}).                             \tag{2}
$$
Here $a$ is written in that copy's coordinate. Indeed $g$ is harmonic with zero data in the square-root chart.

Use the universal cover $M$ of $Y$. We recall precisely the distance estimates we use from the [two-copy distance argument, Section 1](disk-arrays-with-nowhere-analytic-components.md). Extend the compact surface slightly across its boundary by conformal collars, retaining the punctures, to get $Y'$. This is possible by reflection in the half-disk boundary charts and includes the square-root charts. Inclusion induces an isomorphism on fundamental groups. The universal cover of $Y'$ is a disk. For example a Green function on its filled bordered surface with an ordinary interior pole rules out the plane as universal cover since its pullback would be a nonconstant positive superharmonic function on the plane. The inverse image of $Y$ in this disk is connected and simply connected by the fundamental group isomorphism, hence represents $M$. Use hyperbolic distance $l$ in the larger disk from a fixed base lift. Then

1. On any holomorphic map of the unit disk into $M$, $1+l$ has a positive harmonic majorant with square-integrable boundary density. Almost every radius ends in $M$ or at an actual lift of the remaining boundary in the larger disk.
2. Fix $T$ large enough that $|\xi|>T$ lies in the two ends. A path from the base to a point $P$ may be taken with Euclidean length at most $\exp(C(1+l(P)))$ in the part up to the final radial segment, staying in the compact range $|\xi|\le T$ there. The last segment, if needed, is a straight ray from radius $T$ to the endpoint in its own copy. The bound on length refers to the sum of lengths in the plane charts and includes all turns.

Here are details to check the application at slit endpoints. The proof of the first assertion in the cited argument only needs a smooth compact bordered surface in conformal charts after filling the ends. For the hyperbolic length element $\lambda$ of $Y'$ one has $\lambda\asymp |d\xi|/(|\xi|\log|\xi|)$ near either puncture. The upper estimate follows from an included punctured disk. For the lower one put that model metric on the ends and extend smoothly away from them on the filled surface minus the punctures. Multiply it by the exponential of a bounded smooth function having sufficiently large positive Laplacian in a smooth background metric, obtained by the Dirichlet problem. The curvature formula makes the curvature uniformly negative, and comparison on the covering disk after constant rescaling proves the lower bound. In the compact part of the closure of $Y$ in $Y'$ the metrics are comparable.

In the larger disk with base zero put $D_0(v)=\log(1/(1-|v|^2))$. This differs from $l$ by a bounded amount, has hyperbolic Laplacian one and hyperbolic gradient of norm at most one. On $Y$ take $\phi=\sqrt{1+g}+\psi$ with $\psi\ge0$ solving $-\Delta\psi=1$ with zero boundary data on the filled enlarged surface in a smooth metric. Then $\Delta_\lambda\phi\le-c\phi$ and $|\nabla_\lambda\phi|\le C\phi$. On the compact part use smoothness in boundary charts and the strict inequality from $\psi$. On the ends use $|\nabla_\lambda g|\asymp1+g$ from (1). Thus $e^{\eta D_0}\phi$ is positive superharmonic on $M$ for small $\eta>0$. Its pullback gives bounded circle means for $e^{\eta D_0}$, so subharmonicity of $1+D_0$ gives the asserted majorant by taking weak limits in $L^2$ on increasing circles. Fatou's theorem for the larger disk coordinate and the exponential estimate exclude limits on the unit circle almost everywhere. The countably many lifted segment endpoints also have preimage of angular measure zero for a nonconstant map, by boundary uniqueness for bounded holomorphic functions.

For the second assertion project a shortest path in the larger disk. Move the added collar back across the boundary with a Lipschitz collar retraction and a small inward displacement, correcting the endpoint in the collar. This preserves the lift and costs $O(1+l(P))$ hyperbolic length. On end excursions $\log\log|\xi|$ grows at most linearly in that length. Radial projection to $|\xi|=T$ costs at most $C\exp(C l(P))$ in Euclidean length per unit of hyperbolic length, preserving all turns. Restore the final radial segment. The square-root chart bound checks the compact part. These estimates require no bound on how many times a path crosses a joined segment.

## 2. Independent complex coordinates and an estimate at infinity

Write $u$ for the total field on the first copy, and give it the negative of its physical value at the corresponding point on the second. The Dirichlet condition and odd reflection give an analytic Helmholtz solution across every join. This follows also by testing the reflected equation weakly, since the two normal derivatives agree in the plane chart. Lift the real and imaginary parts to $M$. On $M$ there is a holomorphic local coordinate $X$ defined globally as a function, obtained by continuing a plane chart by rigid motions along paths. The transitions are rigid and $M$ is simply connected, so this is single valued. It need not be one-to-one. In each lifted end $X=c+\rho\xi$ with $|\rho|=1$. Use $x=X(S)$ and $y=\overline{X(S)}$ on the physical diagonal. The equation for either lifted real solution $v$ is $v_{xy}=-pv$, where $p=k^2/4$.

We need its complexification on the full product $M\times\overline M$, with the second factor given the conjugate complex structure. For $P,Q\in M$ put $A=X(P)$, $B=\overline{X(Q)}$ and
$$
 J(s,t)=\sum_{n\ge0}\frac{(-pst)^n}{(n!)^2},\qquad
 V(x,y)=J(A-x,B-y).
$$
Then
$$
 U(P,\bar Q)=v(Q)+
        \int_Q^P \left(v_x V\,dx+v V_y\,dy\right).                \tag{3}
$$
Here $\bar Q$ denotes the corresponding point of the conjugate surface. The integral runs along the physical diagonal. The form is closed because $V_{xy}=-pV$, so its integral is path independent on $M$. The only endpoint term at $P$ is $v_x(P)\,dA$, since $V_y=0$ at $x=A$. The $dx$ term at $Q$ cancels the corresponding derivative of $v(Q)$. This gives holomorphy in $P,\bar Q$. The diagonal values give the required analytic continuation and hence $U_{AB}=-pU$ in every pair of charts. The same formula and its first derivatives extend continuously to fixed ordinary wall lifts from the free side, allowing either or both variables to approach the wall. Indeed the diagonal field and first derivatives extend continuously there, and the integrals can use a fixed compact path with short final arcs. The mixed derivative extends by the equation.

Use $U$ also for the vector formed from the two real solutions. Its two complex combinations $U_1\pm iU_2$ have diagonal data $u,\bar u$ with the indicated sign change on the second copy. The physical total field and its first derivatives are uniformly bounded on both copies by boundary regularity and the exterior radiation asymptotics. Thus along a diagonal path of length $L$ formula (3) bounds each combination by $C e^{C(1+L)}$. This uses
$$
 |J(s,t)|\le e^{k\sqrt{|st|}},\qquad
 |J_t(s,t)|\le p|s|e^{k\sqrt{|st|}}
$$
from the series.

Put $R(P)=\max(T,|\xi(P)|)$ using the constant value $T$ in the compact part. We prove that there is a constant $C_0$ such that at every joint zero,
$$
 \left|\log R(P)-\log R(Q)\right|
                     \le C_0(1+l(P)+l(Q))                         \tag{4}
$$
**if two nonparallel waves are used**. For the one-wave proof we need the following more precise alternative. For $R=R(P)$, $S=R(Q)$, take
$$
                  R>L_0\{S+\exp(C_1(1+l(P)+l(Q)))\} .             \tag{5}
$$
With fixed constants $C_1,L_0$ sufficiently large, the angle $\theta$ of $\xi(P)=Re^{i\theta}$ must satisfy
$$
              |\Re(\alpha e^{i\theta})|< k/4,                     \tag{6}
$$
where $\alpha$ is the coefficient of $\xi$ in the incident exponential in that copy. On the first copy $\alpha=ik\bar d/2$ in complex notation for the direction, on the second it is $ikd/2$. In particular $|\alpha|=k/2$. The threshold $k/4$ in (6) can be replaced by any smaller positive constant, changing $L_0$. This gives (4) by compactness of the angle circle for two nonparallel directions, since their two real parts cannot vanish together. Interchanging $P,Q$ is permissible by the conjugate symmetry of each real component.

To prove (6) fix the point $P_0$ at radius $T$ starting the last ray in the path to $P$. Join $P_0$ to $Q$ by reversing the prefix and taking the path to $Q$. Its length is bounded by
$$
                     B_0=S+\exp(C_1(1+l(P)+l(Q)))
$$
after increasing $C_1$. Use the plane chart of $P_0$ for the developed coordinates everywhere, so the coordinate on the final ray is $\xi$. In this choice subtract from either complex combination the exact plane wave of this copy, with its sign, namely
$$
        I_\pm(x,y)=\sigma\exp(\pm(\alpha x+\beta y)),
          \qquad \alpha\beta=-p,\quad |\beta|=k/2,
$$
where $\sigma$ is $1$ or $-1$ according to the copy. This is a globally defined solution on the product in these developed coordinates. For the difference we bound the two traces starting at $(P_0,\bar P_0)$ separately.

* On the first-variable ray with second point fixed at $\bar P_0$, the bound is $C e^{C\sqrt R}$. Indeed the whole ray uses a single physical exterior chart in one copy. In the single-layer formula for the scattered part, the arguments of the order-zero Hankel kernel are given by the product $(x-a)(y-\bar a)$ with $a$ on the bounded source wall. The entire parts and logarithm coefficients have bound $C e^{C\sqrt R}$ by the order-zero series, absorbing polynomial factors. The logarithms along the ray cost $O(1+\log R)$, with $T$ chosen larger than twice the source radius. The conjugate field uses the incoming kernel with the same bound. These germs agree with (3) by their diagonal values and analytic continuation along the ray. This trace estimate is independent of the lift of the ray.
* On the second-variable path with first point fixed at $P_0$, the bound is $C e^{C B_0}$ by (3) and the same bound on $I_\pm$, since the path starts in the chosen chart at radius $T$.

Integrating the mixed equation over the two paths and iterating now gives
$$
      |U_1\pm iU_2-I_\pm|(P,\bar Q)
                 \le C\exp(C(\sqrt R+B_0+\sqrt{R B_0})).            \tag{7}
$$
Indeed the boundary terms are the two traces minus their common initial value. The $n$th integral on them costs at most $(p R B_0)^n/(n!)^2$ by the two independent orderings of path lengths. At the endpoint the larger of the two incident moduli is at least $\exp(R|\Re(\alpha e^{i\theta})|-C B_0)$. This contradicts a joint zero if (6) fails and $L_0$ is sufficiently large. For a fixed opposite point, even at an ordinary edge, the same estimate on a fixed ray with a fixed prefix shows that the first real component is nontrivial in the free variable. Use an angle with nonzero real part, so that one incident term grows and the other decays. This slice assertion holds in both variables.

## 3. Where joint zero curves can end

We give the details needed to use the [finite wall argument](../scratchpad2/finite-wall-free-characteristic.md) on this surface. A path of joint zeros cannot converge on the enlarged covers to a pair consisting of an ordinary unjoined wall point in the first variable and a free point in the second. The same holds with the variables reversed.

Indeed fix a one-sided chart $z$ at the first point and a small free second-coordinate disk at the other. The slice assertion and the continuity in (3) allow a circle in the disk separating the limiting zero of $U_1$ from other roots. For all nearby $z$ up to the wall there is no zero on the circle. The power sums of the roots inside are holomorphic in $z$ with $C^1$ traces by contour integration of the logarithmic derivative. The product of $U_2$ over these roots vanishes identically, since it is holomorphic and vanishes along the approaching path. Holomorphy follows for example from the determinant of $U_2$ evaluated by contour calculus on the companion matrix of the monic root polynomial. The path projects to a continuum of first values since it tends to the wall.

On a smaller open wall interval the maximal number $m$ of distinct roots in the open half-patch is attained. In fact the determinant of the $m$ by $m$ matrix of power sums of orders $i+j$, $0\le i,j<m$, is nonzero somewhere by the Vandermonde formula, hence cannot vanish along the whole edge by one-sided uniqueness. No larger count is possible on the edge by continuity. Isolating each cluster by a circle now gives holomorphic root graphs with $C^1$ traces by taking cluster means. One graph $w=Z(z)$ carries both zeros by the product identity. It is nonconstant by the slice assertion. On a shorter interval $U_w(z,Z(z))$ is nonzero, since otherwise one-sided uniqueness and zero Cauchy data on a regular noncharacteristic part of the graph would force the first component to vanish identically. On a further interval the physical derivative vector $U_w(z,\bar z)$ is nonzero and its projective ratio is real and nonconstant on every subinterval. Indeed both derivatives are real normal derivatives times the same complex factor. A constant ratio would give zero Cauchy data for a nontrivial real combination of the physical fields, impossible by continuation and the incident cosine and sine at infinity.

Choose a conformal flattening so the physical conjugate point has coordinate $h(\tau)$ holomorphic on an upper half-disk, and $z(\tau)=\overline{h(\bar\tau)}$ on the lower one. They have $C^1$ traces and nonzero derivatives. Use the global developed plane chart agreeing with $z$ here and its conjugate in the other variable. On the real diameter put $Z=Z(z(\tau))$, $Y(w)=U(z(\tau),w)$,
$$
 q=Y_w(h),\qquad r=Y_w(Z),\qquad H_0=\int_h^Z Y(w)\,dw .
$$
All second points and paths retain their lifts, even if their plane images coincide. With dot denoting the real parameter derivative, the two zeros and the mixed equation give
$$
 \dot Y(w)=-q\dot h-p\dot z\int_h^w Y,\qquad
 r\dot Z=q\dot h+p\dot z H_0 .                                    \tag{8}
$$
If $r,H_0$ are independent anywhere, (8) solves for $\dot z,\dot Z$ on a subinterval. Otherwise $r,q$ are collinear. With entries relabeled where needed, $e=r_1/r_2=q_1/q_2$ is holomorphic from below and real on the edge, so extends by reflection. On a subinterval $\dot e\ne0$. The mixed derivative vanishes at the second zero, giving
$$
       \dot Z=\frac{\dot e\,r_2}{Y_{1,ww}(Z)-eY_{2,ww}(Z)} .
$$
The denominator is nonzero by the differentiated identity. If $H_0$ is nonzero somewhere, solve (8) for $\dot z$ there. If $H_0$ vanishes throughout, differentiating it gives
$$
           0=-(Z-h)q\dot h-p\dot z\int_h^Z (Z-w)Y(w)\,dw .
$$
This determines $\dot z$ on a subinterval unless $Z=h$ as developed coordinates throughout. In that case the lower holomorphic $Z$ and upper holomorphic $h$ glue, giving an analytic physical arc immediately.

In the solved cases the equations for $z,Z,Y$ continue them from the real interval into the upper half-disk. To see this take a thin simply connected bounded neighborhood of a joining path in the second cover, including a one-sided boundary chart at $h$ and an interior disk about $Z$. Use the norm $\sup |Y|+\sup |Y_w|$ with continuous boundary values. Primitives are bounded by the finite intrinsic path bound, and all derivatives evaluated about $Z$ are bounded on smaller disks by Cauchy's estimates. Use $Z$ as a local coordinate of the chosen lift. Evaluation at the given $h(\tau)$ is continuous up to the edge for each state. Thus the solved equations are locally uniformly Lipschitz in the unknowns, holomorphic inside the upper half-disk and continuous to its edge after shrinking to keep denominators nonzero. Equation (3) and the mixed equation give the real-axis identities in this norm. Picard iteration from a real point on straight segments in a small closed upper half-disk gives a solution holomorphic inside, with the original trace by real-axis uniqueness. Gluing $z$ to its lower half-disk gives an analytic arc, contrary to the hypothesis. This proves the assertion about the limits.

Now take any regular real analytic arc of zeros of the physical total field in $E$. Lift it to $M$. The complexified arc lies in the joint zeros in $M\times\overline M$. Take its irreducible curve component, normalize and take the universal cover of the normalization. This is a disk since the projections into the larger covering disks are bounded and nonconstant. Write $P,\bar Q$ for the two holomorphic maps and put
$$
                         H=g(P),\qquad L=g(Q).
$$
Almost every parameter radius has two limits in the enlarged covers by Section 1, neither a lifted endpoint. They cannot both be free. Otherwise the lifted curve converges in the product, and local properness and finite fibers of the normalization give convergence there by connectedness of the tail cluster set. A covering chart would then give convergence inside the parameter disk. Just one free limit was excluded above. Thus $H,L$ are positive harmonic functions with radial limits zero almost everywhere.

We must still compare their possible singular boundary measures. Choose a positive harmonic $B_1$ with $L^2$ boundary density majorizing a sufficiently large multiple of $1+l(P)+l(Q)$, by Section 1. Wherever $f=H-L-B_1>0$, (1) implies (5), so (6) confines $\xi(P)$ to a fixed angular interval of length less than $2\pi$ on each connected component. Here $P$ remains in a single lifted end. Choose a logarithm with $|\Im\log\xi(P)-\theta_*|\le\pi$ there. For each $\epsilon>0$ the function
$$
       \left[f-\epsilon\left\{\Re((\log\xi(P)-i\theta_*)^2)+\pi^2\right\}\right]_+
$$
on this component, extended by zero elsewhere, is bounded subharmonic. Indeed the penalty is at least $\epsilon(\log R)^2$, whereas $f\le\log R+C$, and pasting is valid because $f=0$ on the interior boundary. Its radial upper limit is zero almost everywhere. The submean inequality on increasing disks gives zero everywhere. Letting $\epsilon$ decrease to zero excludes any such component. Interchange the variables to conclude $|H-L|\le B_1$. Thus $H-L$ has bounded square means and zero boundary values almost everywhere, giving $H=L$.

On the physical arc choose a local holomorphic function $\Phi$ with real part $g$. Then $\Phi(P)$ and $\overline{\Phi(Q)}$ differ by a purely imaginary constant on the curve, since their real parts agree. On the physical diagonal $P=Q$ this makes $\Im\Phi$ constant along the arc. By the Cauchy–Riemann equations,
$$
                  \partial_\nu g=0
         \quad\text{on every regular physical zero arc in }E.       \tag{9}
$$
If the arc is initially only smooth, apply the analytic implicit function theorem at regular zeros of the first real component. Critical zeros of that component are isolated locally by the leading nonzero homogeneous harmonic polynomial and its gradient. Thus (9) suffices also on such arcs.

## 4. Comparison of the two solids

Let $E'$ denote the competitor's exterior and $G$ the unbounded component of $E\cap E'$. By Rellich uniqueness and continuation the two fields agree on $G$. If $D'$ has a point outside $D$, the bounded open set $O=E\setminus\overline G$ is nonempty. Its boundary is contained in $\partial D$ and $\partial G\cap E$. At each point of the latter set the local exterior side of $\partial D'$ is connected and meets $G$, so the field of $D$ vanishes on a local arc of $\partial D'$. Thus (9) applies there. On $\partial D$ either $g=0$ or $\partial_\nu g=0$ away from the finitely many endpoints by Section 1. Integration gives
$$
                \int_O|\nabla g|^2
                   =\int_{\partial^* O}g\,\partial_\nu g=0,        \tag{10}
$$
which is impossible since $g$ is nonconstant harmonic in the connected exterior.

Here and below the boundaries are contained in finitely many compact $C^2$ curves, so the bounded open sets have finite perimeter. The normal on the reduced boundary $\partial^* O$ is a containing curve normal up to sign almost everywhere. Away from endpoints the vector field $g\nabla g$ admits local continuous Sobolev extensions across the wall by boundary regularity, so Gauss–Green applies by smoothing. At endpoints (2) gives locally integrable energy and bounded $g\nabla g$. A cutoff vanishing within radius $\delta$ and equal to one outside radius $2\delta$ has derivative $O(1/\delta)$, giving error $O(\delta)$ at each endpoint. This justifies (10) even for complicated contacts.

It follows that $D'\subseteq D$ and $G=E$. If $D'\ne D$, some point of $\partial D$ is missing from $D'$ by connectedness of $E'$ and a path from a point of the material difference to infinity. Thus an open arc of $\partial D$ is free of $D'$. It cannot meet the open remainder of the wall since there the analytic field of $D'$ would give a real analytic zero subarc. Hence there is an open subsegment free of $D'$ on one of the straight segments.

Reflect the entire exterior $E$ across the supporting line of this subsegment by the Euclidean reflection $J_0$. In $J_0(E)\cap E'$ take the component $O'$ adjoining the subsegment on its reflected side. It is nonempty. The total field $u'$ of $D'$ satisfies
$$
                          u'(x)=-u(J_0 x)\quad(x\in O')            \tag{11}
$$
by odd reflection locally across the subsegment and continuation. If $O'$ were unbounded it would contain all sufficiently distant points, since the excluded sets are bounded. On the supporting line sufficiently far away, (11) would give $2e^{ikd\cdot x}=o(1)$, which is impossible.

Apply (10) on this bounded $O'$ to $g\circ J_0$. On $J_0(\partial D)$ the original zero value or zero normal derivative applies. On $\partial O'\cap J_0(E)$ the boundary condition of $D'$ and (11) give a reflected physical zero arc for $u$, and (9) applies. This again forces zero energy on a nonempty open set, a contradiction. It rules out even a competitor that agrees with the original wall right up to an endpoint of a straight segment. This proves the theorem.

## What the argument uses

Following the zero line in the physical exterior alone can stop at another part of the solid. The reflected surface makes it possible to integrate on the whole bounded component in (11). The global formula (3) controls the independent complex coordinates without requiring the reflected copies to be disjoint in the plane. The [algebra checks](check_straight_segments.py) verify the kernel identities and the two-coordinate change at a reflection. The analytic estimates and the boundary argument are separate from those checks.

The proof does require exact odd reflection. A curved analytic arc does not in general preserve the Helmholtz equation under geometric reflection. The finite list of joins also ensures ordinary boundary charts away from finitely many square-root endpoints. The argument gives no unrestricted two-wave conclusion for obstacles with arbitrary curved analytic portions.
