# An energy test for isolated parts of a limiting solid

Let $D$ be a fixed sound-soft obstacle in $\mathbb R^n$, $n\ge2$,
and let $P,Q$ be plane waves of the same fixed wavenumber $k>0$
from any two distinct directions. Write obstacles as closed solids
with $C^2$ boundary and connected exterior. Take distinct competitors
$H_j$ with the same full complex far field as $D$ for **some**
nonzero mixture of $P,Q$, possibly different for each $j$. Suppose
$K$ is nonempty compact, $E=\mathbb R^n\setminus K$ connected, and

$$
 \sup_{x\in H_j}\operatorname{dist}(x,K)+
 \sup_{x\in\partial K}\operatorname{dist}(x,H_j)\longrightarrow0 .
                                                                  \tag{1}
$$

For instance one can take a Hausdorff limit and fill all its
bounded complementary components. By the
[finite list for one mixture](one-equal-amplitude-measurement.md)
we may extract a sequence of distinct ratios, swap $P,Q$ if
necessary, and take the incidents to be $P+(z_*+t_j)Q$ with
$0\ne t_j\to0$. Write $u_j$ for the corresponding total field of
$H_j$, extended by zero on $H_j$, and $G_j$ for the unbounded
component of $E\setminus H_j$.

**Theorem.** Fix $i$. Suppose $V$ is a ball where, after a constant
rotation, $\Re u_i>0$ on $\overline V$. If $B$ is any open set
with $\overline B\subset V$ and $\partial B\subset G_i$, then
$B\cap K=\varnothing$. No regularity or measure condition on $K$
is needed.

**In the plane**, every component of $G_i\cap V$ is therefore simply
connected. Indeed the interior of every simple polygonal loop in
the component lies in $V$ and misses $K$ by the theorem. Since
$V$ misses $H_i$, the whole filled polygon lies in the component.
The polygonal loop criterion gives simple connectivity.

**Corollary.** If $x\in\partial K\cap\overline{G_i}$, then the
component of $K$ containing $x$ cannot be contained in such a
ball $V$. In particular at a singleton component one necessarily
has $u_i(x)=0$. Thus in **every dimension** the filled limiting
set in (1) cannot be totally disconnected.

To see the first claim, if the component were contained in $V$,
take a subset $L$ of $K$ both relatively open and closed with
$x\in L\subset V$. For example, the points reachable from $x$
in $K$ by finite chains of steps shorter than $1/m$ form nested
compact relatively open sets as $m$ increases. Their intersection
is the component of $x$. Indeed a separation of that intersection
into two compact parts would put every sufficiently late set in
two separated neighborhoods meeting both parts, impossible for
the short steps. Compactness now gives the desired $L$.

Choose a smooth cutoff supported in $V\setminus(K\setminus L)$
equal to one near $L$. A regular level between zero and one is a
finite union of compact connected smooth hypersurfaces in $V\cap E$.
Some such hypersurface surrounds $x$, by separation of $x$ from
infinity. In detail, a transverse path from $x$ to infinity
crosses the level an odd number of times, hence crosses some
connected hypersurface an odd number of times. By Jordan–Brouwer
separation $x$ lies in its bounded side $B$, whose closure lies
in $V$ since $V$ is a ball. A path in $G_i$ from a point close
to $x$ to infinity must cross that hypersurface, so its entirety
lies in $G_i$ by connectedness and $V\subset\mathbb R^n\setminus H_i$.
This contradicts the theorem. At a singleton with $u_i(x)\ne0$
we could always choose such a $V$ after rotation.

If all components are singletons we have zero values on all
$\partial K\cap\overline{G_i}$ for every $i$. The compactness
argument in [Section 3 of the cavity volume proof](mixtures-at-arbitrary-cavity-volume.md)
then gives $H_j\subset K$ eventually, impossible since $H_j$ has
interior. That section uses only these zero values, (1), (2),
the outer Green identity on a ball and compactness of $H^1$ on
the ball, all valid in any dimension.

## 1. Two solutions and their zero extensions

We use the continuation and simultaneous access facts from
[Section 2 of the inaccessible fluid proof](mixtures-with-inaccessible-fluid.md).
Those facts use only (1), connectedness of $E$ and the distinct
ratios. There are analytic Helmholtz solutions $a,b$ in $E$ with

$$
 u_j=a+t_j b\ \text{in }G_j,\qquad
 u_i(x)u_j(x)=0\quad (x\in\partial K\cap\overline{G_i\cap G_j},\
 i\ne j).                                                       \tag{2}
$$

Every compact subset of $E$ lies in $G_j$ for all large $j$.
Rotate all fields together so that $\chi=\Re u_i>0$ on
$\overline V$. Put

$$
 U=u_i/\chi=1+iY,\qquad A=a/\chi,\qquad
 \lambda_j=-t_j/(t_i-t_j)\quad(j\ne i).
$$

In $V$ division by the real solution $\chi$ turns the equation
into $\operatorname{div}(\chi^2\nabla f)=0$. Write

$$
             \mathfrak d(f,g)=\int_B\chi^2\nabla f\cdot\nabla\bar g .
$$

In particular $U$ solves the transformed equation
throughout $V$.

Assume $B$ meets $K$. Then $B$ contains a point of $\partial K$
because $\partial B$ misses $K$ and $K$ is bounded away from
$\partial B$. Every component of $B\cap E$ reaches the inner
collar of $\partial B$ by a path in $E$ to infinity stopped at
first exit. In particular $B\cap E\subset G_i$. For all late $j$
a common neighborhood of $\partial B$ lies in $G_i\cap G_j$.
In $B$ put

$$
 W_j=\frac{u_j}{(1-t_j/t_i)\chi}\,1_{G_j},\qquad
              W_j=A-\lambda_j U\quad\text{on }B\cap G_j .        \tag{3}
$$

In $B$ the clipped function is continuous with zero values along
the boundary of $G_j$. On $\partial H_j$ this is the sound-soft
condition, and on $\partial K$ it follows from (2) and $\chi>0$.
Consequently $W_j\in H^1(B)$ and $\eta W_j\in H^1_0(B\cap G_j)$
for each smooth cutoff $\eta$ compactly supported in $B$. Indeed
one may truncate away from zero on $G_j$, extend by zero and
remove the truncation in $H^1$ using the finite energy of the
individual physical field. All zero-trace spaces below are
understood by zero extension.

The $W_j$ are bounded in $H^1(B)$. Their common collar formula
(3) gives uniformly bounded smooth data there, with all
derivatives bounded on a smaller collar. Multiply the collar
formula by a fixed smooth cutoff equal to one near $\partial B$
and supported in the collar, obtaining $L_j$. Testing with
$W_j-L_j\in H^1_0(B\cap G_j)$ gives
$\mathfrak d(W_j,W_j)=\mathfrak d(W_j,L_j)$. This bounds the gradients, and Poincaré
on $H^1_0(B)$ applied to the difference bounds the norms.
The pointwise limit is $A$ in $B\cap E$ and zero elsewhere.
Use this zero extension for $A$ henceforth. Weak closure yields

$$
 A\in H^1(B),\qquad \eta A\in H^1_0(B\cap E)
                         \quad(\eta\in C^\infty_c(B)).            \tag{4}
$$

In particular $\mathfrak d(A,f)=0$ for $f\in H^1_0(B\cap E)$ by the equation.

## 2. A fixed functional and a varying energy

Define

$$
 V_j=U-(A-W_j)/\lambda_j=v_j+i y_j,\qquad
 \mathcal N_j=\{f\in H^1_0(B): f=0\ \text{a.e. on }B\cap G_j\}.
$$

Then $V_j\in\mathcal N_j$ by (3), and $V_j-U$ has local zero
trace as in (4). For each $f\in\mathcal N_j$,

$$
                   \mathfrak d(V_j,f)=-\mathfrak d(A,f)/\lambda_j .                 \tag{5}
$$

Indeed $U$ solves the equation across $B$ and the gradients of
$W_j$ and $f$ have disjoint supports up to null sets, in the sense
that their product is zero almost everywhere. Thus $\mathfrak d(V_j,f)=0$
if also $f\in H^1_0(B\cap E)$.

Fix a real cutoff $\eta$ supported in $B$ and equal to one away
from the common collar, so $V_j=\eta V_j$ for all sufficiently
late $j$. Then $V_j-\eta U\in H^1_0(B\cap E)$. Testing (5)
against $V_j$ gives

$$
                  \mathfrak d(V_j,V_j)=\frac{-\mathfrak d(A,\eta U)}{\lambda_j}.     \tag{6}
$$

The left side is strictly positive for every sufficiently late
$j$. Otherwise $V_j=0$ by Poincaré. Since $V_j=U$ almost
everywhere on $B\cap K$, this set would have zero volume.
But by (1) an interior point of $H_j$ lies in $B$ for every late
$j$, since $B$ contains a point of $\partial K$. There would be
an open ball in $B\cap E$ inside $H_j$. There $W_j=0$ and
$A=\lambda_j U$, which by continuation in $G_i$ would make
$a$ proportional to $a+t_i b$. This contradicts the independence
of the two incident fields at infinity.

Consequently all late $\lambda_j$ lie on **one ray**. Multiply
$A,W_j,\lambda_j$ by the same unimodular constant to make
$\lambda_j>0$. This leaves $V_j,U$ unchanged. Write
$A=P_0+i Q_0$ after this rotation. We now have, for real
$f\in\mathcal N_j$,

$$
    \mathfrak d(v_j,f)=-\mathfrak d(P_0,f)/\lambda_j,\qquad
    \mathfrak d(y_j,f)=-\mathfrak d(Q_0,f)/\lambda_j.                                \tag{7}
$$

Both real functions minimize energy for their data in the sense
of orthogonality to $\mathcal N_j\cap H^1_0(B\cap E)$.

## 3. A bounded difference of two energies

Suppress the subscript $j$ on $v,y$. We first have

$$
                0\le v\le1,\qquad |y|\le M v,\qquad
                   M=\sup_{\overline B}|Y|.                       \tag{8}
$$

Indeed test the orthogonality just proved with the negative
part of $v$, the positive part of $v-1$ and the positive parts
of $\pm y-Mv$, respectively, using the corresponding linear
combination of equations. These are admissible because $v,y$
vanish on $G_j$ and agree with $1,Y$ at $K$ in the sense of
(4). More explicitly, $v-\eta,y-\eta Y$ are in $H^1_0(B\cap E)$.
Use $0\le\eta\le1$, approximate these differences by compactly
supported functions there and take the indicated truncations.
Outside their supports the truncations are zero. This proves the
zero-trace assertion without a regular boundary.

Consider the real number

$$
 T_j=\mathfrak d(y,y)-\mathfrak d(v,vY^2)
       =\frac{-\mathfrak d(Q_0,\eta Y)+\mathfrak d(P_0,\eta Y^2)}{\lambda_j}.          \tag{9}
$$

The equality follows from (7), since $y-\eta Y$ and
$(v-\eta)Y^2$ belong to $H^1_0(B\cap E)$. In particular the
numerator is **fixed**. We claim

$$
              0\le T_j\le\int_B\chi^2 v^2|\nabla Y|^2 .           \tag{10}
$$

For the upper bound use $y-vY\in\mathcal N_j\cap H^1_0(B\cap E)$.
Then $\mathfrak d(y,y)\le \mathfrak d(vY,vY)$. Expanding the square gives the upper
bound. For the lower bound take $\epsilon>0$. The two tests
$y^2/(v+\epsilon)$ and $vY^2/(1+\epsilon)$ belong to
$\mathcal N_j$ and have difference in $H^1_0(B\cap E)$.
This follows by the same approximation as for (8), using bounded
truncations of the approximants and a denominator bounded below
by $\epsilon$. Near $K$ the approximating values are $1,Y$,
and off a compact subset of $B$ both tests vanish. By
orthogonality and direct differentiation,

$$
 \begin{aligned}
 \mathfrak d(y,y)-\frac{\mathfrak d(v,vY^2)}{1+\epsilon}
   &=\mathfrak d(y,y)-\mathfrak d(v,y^2/(v+\epsilon))\\
   &=\int_B\chi^2\left|\nabla y-
                 \frac{y}{v+\epsilon}\nabla v\right|^2 .
 \end{aligned}                                                   \tag{11}
$$

Letting $\epsilon$ decrease to zero proves (10). Its upper bound
is uniform by (8). As $\lambda_j\to0$, (9) forces $T_j=0$ for
every sufficiently late $j$. By (11) and Fatou's lemma,

$$
                 v\nabla y-y\nabla v=0\quad\text{a.e. in }\{v>0\}.
                                                                  \tag{12}
$$

## 4. The contradiction

For each such $j$ there is an open ball in $B\cap E$ where
$v>0$ and $W_j=0$. Indeed $V_j$ is continuous in $B\cap E$,
and if $v$ vanished there both components would vanish there
by (8). On $B\cap K$ one has $v=1$ almost everywhere. Hence
$\nabla v=0$ almost everywhere on $B$ by locality, so $v=0$
by Poincaré and $y=0$ by (8), contradicting (6). On a ball of
positivity we are outside $G_j$ by (3). Thus $V_j=U-A/\lambda_j$
is analytic there, and (12) says $y=c v$ with $c$ real on a
smaller ball.

This real linear relation between the two components of
$U-A/\lambda_j$ continues throughout the component of $B\cap E$
containing that ball. It reaches the common collar, where
$U-A/\lambda_j=-W_j/\lambda_j$ by (3). Hence the physical
field $u_j$ takes values in a fixed real line through zero on
an open set. This is impossible. The relation would hold
throughout the connected exterior by real analyticity. The
incident part would obey it as well, since a finite sum of
exponentials tending to zero at infinity has zero coefficients
after grouping identical frequencies, by averaging. The rotated
scattered field would then be real and outgoing, hence zero
by the radiation condition and Rellich uniqueness. The only
possible nonzero real incident combination after rotation is
a standing wave from opposite directions. Its zeros are parallel
planes, which cannot contain the entire boundary of a bounded
nonempty smooth obstacle. This proves the theorem.

[Checks](check_cluster_energy.py) verify the rotation, the
square identities and the two bounds for an explicit annulus.

**What worked.** The field clipped at the moving solid has an
exact relation to a fixed solution on the outer collar. Its
difference from the limiting field, divided by the coefficient
change, gives (6) and (9). A bounded energy difference then
forces a constant phase of an actual total field. No normal
derivative on the limiting solid is used.

**Where this stops.** A piece extending outside the ball may not
admit an enclosing surface in $G_i$. The test also uses infinitely
many distinct mixtures. A single competitor matching both waves
is a different case.
