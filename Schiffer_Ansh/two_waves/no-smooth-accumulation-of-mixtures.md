# Obstacles matching different mixtures cannot approach the same smooth wall

Fix $n\ge2$, $k>0$ and a nonempty bounded sound-soft obstacle $D$ with
$C^2$ boundary and connected exterior. Fix two distinct plane waves
$P,Q$ at $k$, including the possibility of opposite directions. Write
$F_D(I)$ for the full complex far field with incident field $I$.
Consider the union over **all** relative amplitudes and phases,
$$
 \mathcal M=\{H:\ F_H(aP+bQ)=F_D(aP+bQ)
                      \text{ for some } (a,b)\ne(0,0)\}.        \tag{1}
$$
The competitors have the same admissibility conditions as $D$.
Their material may be disconnected. The weight can differ for
every competitor.

**Theorem.** Fix any admissible $K$, whether or not it belongs to
$\mathcal M$. There exists $\epsilon>0$ such that the only possible
member of $\mathcal M$ satisfying
$$
 \{x\in K:\operatorname{dist}(x,\partial K)>\epsilon\}
 \ \subset H\ \subset
 \{x:\operatorname{dist}(x,\overline K)<\epsilon\},\qquad
 E_K\cap E_H\ \text{connected},                                \tag{2}
$$
is $K$ itself. Here $E_K=\mathbb R^n\setminus\overline K$.
We also allow $P,Q$ to be any two independent finite sums of
plane waves at $k$ if at least one has nonzero scattered pattern
for $D$.

In particular, among **all** weights there is no sequence of
different matching obstacles whose walls are normal graphs of
heights tending uniformly to zero over the wall of $K$. The
heights may change sign and no derivative bound is needed.
Such graphs satisfy (2) for sufficiently small heights, since
the common exterior in the collar lies above the maximum of the
two heights and connects to the unchanged exterior farther out.
Consequently any class compact in the smooth wall topology
(for example, compact in $C^2$ boundary charts with admissible
limits) contains only finitely many members of (1). Within such
a class only finitely many relative phases can give more candidates
than the two separate measurements, since a fixed extra candidate
works at most at one ratio.

The [earlier theorem](one-equal-amplitude-measurement.md) gives
countability over all weights for two plane waves and finiteness
among matches containing $D$. Here $K$ need have no relation to
$D$ and the approaching walls can cross $\partial K$.

## 1. What a convergent sequence would imply

Suppose $H_j\ne K$ satisfy (1) and (2) with $\epsilon_j\to0$.
Pass to a convergent subsequence of ratios in the complex
projective line and if necessary interchange $P,Q$. By linearity
normalize the incidents to
$$
             I_j=I_0+t_j Q,\qquad I_0=P+z_* Q,\qquad t_j\to0.
$$
Use the total fields $f,g$ of $D$ for $I_0,Q$, respectively.
Let $u_j$ be the total field of $H_j$ for $I_j$, extended by zero
in the material. On the outside of a single large ball containing
all obstacles, and on a collar of its boundary, Rellich's lemma gives
$$
                             u_j=f+t_j g .                     \tag{3}
$$
Use this fixed ball $B$ below, and the Hermitian form, linear in
its first variable,
$$
 \mathcal Q(v,w)=\int_B(\nabla v\cdot\nabla\bar w-k^2 v\bar w).
$$

We will use the following compactness observation twice. Suppose
$v_j\in H^1(B)$ solve Helmholtz on every compact subset of
$B\cap E_K$ for all sufficiently large $j$ (depending on the
subset), vanish eventually on every compact subset of $K$, and
equal a fixed bounded sequence of fields on a common outer collar.
If $\mathcal Q(v_j,v_j)$ is bounded **above**, then $v_j$ are
bounded in $H^1(B)$. Indeed, if their norms tend to infinity
along a subsequence, divide by the norms, pass to a weak $H^1$
limit and use strong $L^2$ convergence on $B$. The limit vanishes
on the outer collar, hence throughout $B\cap E_K$ by the equation
and connectedness. It vanishes also in $K$, so the normalized
gradients have squared norms tending to one, contradicting the
upper bound after normalization.

By Green's formula
$\mathcal Q(u_j,u_j)=\int_{\partial B}\partial_r u_j\,\bar u_j$,
bounded by (3). Zero extension is in $H^1$ by the Dirichlet
condition. The observation and (2) give a limit $u$ which is
zero in $K$, solves Helmholtz in $B\cap E_K$, and equals $f$ on
the outer collar. As a single $H^1$ function it has zero exterior
trace on $\partial K$. Extending by $f$ outside $B$ therefore gives
the physical total field of $K$ for $I_0$. In particular
$$
                         F_K(I_0)=F_D(I_0).                    \tag{4}
$$

**Small volume test.** For all large $j$, $H_j$ and $K$ cannot
match for the same nonzero incident combination. Otherwise, by
connectedness of $E_K\cap E_{H_j}$, the respective total field
on a nonempty open material difference vanishes on its boundary.
Indeed each boundary point is on its own wall or reached by
equality in the common fluid. One of the two open differences is
nonempty since the solids are regular. The restricted field is
nontrivial by continuation and independence of the incidents.
It lies in $H^1_0$ by truncating real and imaginary parts away
from zero, even on an irregular difference. This would give a
Dirichlet eigenfunction at $k^2$ supported in a collar of volume
tending to zero. The [elementary Fourier volume bound](one-equal-amplitude-measurement.md#2-why-the-exceptional-set-is-countable)
precludes this.

Thus $t_j\ne0$ eventually by (4). If the same value occurs
infinitely often it must be zero. We can therefore pass to
pairwise distinct $t_j$ with
$$
          t_j/|t_j|\longrightarrow \tau,\qquad |\tau|=1,\qquad
          \Re(t_j\bar\tau)>0\quad\text{for all }j .             \tag{5}
$$

## 2. The sign on the limiting wall

Let $\nu$ be the outward material normal of $K$. We claim that
with the zero extensions specified above,
$$
           \Re\big(\partial_\nu u(p)\,\overline{u_i(p)}\big)
                      \le 0\qquad (p\in\partial K)             \tag{6}
$$
for every $i$ in (5). It suffices to consider $p\in E_{H_i}$
where $u_i(p)\ne0$ and $\partial_\nu u(p)\ne0$. Else the product
is zero. Only the limiting field needs a derivative at $\partial K$.
It is $C^1$ up to this $C^2$ boundary by local Dirichlet regularity.

Fix such $i,p$. On the connected $E_K\cap E_{H_i}$ put
$$
                         g_i=(u_i-u)/t_i .
$$
It equals $g$ near infinity, and has a continuous exterior value
$g_i(p)=u_i(p)/t_i\ne0$. We first show that
$$
                         p\notin E_{H_m}\qquad(m\ne i).        \tag{7}
$$

Suppose instead that a ball about $p$ is free of $H_i,H_m$.
On it define
$$
             b=\frac{u_i-u_m}{t_i-t_m},\qquad a=u_i-t_i b .
$$
Then $a=u$ and $b=g_i$ on the fluid side of $\partial K$ in
a smaller ball. To see this carefully, take a point $y$ on that
side. Connect it to the outer collar in $E_K\cap E_{H_i}$ and
also in $E_K\cap E_{H_m}$. The two fixed compact paths are free
of $H_j$ for every sufficiently large $j$ by (2).
Starting from (3) and continuing along these paths yields
$$
             u_j=u+t_j g_i=u+t_j g_m
                       \quad\text{near }y .
$$
Thus $g_i=g_m$ there, proving the assertions by the definitions
and continuation throughout the local fluid side. In particular
$b(p)\ne0$. Shrink to a normal coordinate box about $p$ with
$b$ nowhere zero. Both $a,b$ are real analytic on the entire box.

By [the rank calculation](one-equal-amplitude-measurement.md#1-the-quotient-of-the-two-total-fields-has-real-rank-two-somewhere)
the analytic scalar
$$
 G=\left|(b\nabla a-a\nabla b)\wedge
                \overline{(b\nabla a-a\nabla b)}\right|^2
$$
is not identically zero there. Indeed $a,b$ are continuations of
$f,g$ along the first path, and replacing $P$ by $P+z_*Q$ retains
independence and at least one nonzero scattered pattern.

For all large $j$, on the top slice of the box at fixed positive
normal height we have $u_j=a+t_j b$ by the same path argument
and connectedness of the slice. More explicitly, choose $y$ on
that slice and keep the closure of the slice in the local chart
at positive distance from $K$. By (2) it is eventually free of
$H_j$. On each normal line starting from a base point $q$ of the
box, take the greatest height $h_j(q)$ in the box with
$q+h_j(q)\nu(q)\in\overline H_j$. Such a height exists and is
between $-\epsilon_j$ and $\epsilon_j$ by (2), using a fixed
small tubular neighborhood. From the top slice to just above
this height the line is in the fluid of $H_j$. Continuing the
identity down that segment gives
$$
              a+t_j b=0\quad\text{at }q+h_j(q)\nu(q).
$$
It holds on a wall patch there as well. The local fluid side
of a smooth wall is connected and meets the segment, so equality
extends to that side and then to the wall. Thus $G=0$ at this
point since $b\nabla a-a\nabla b$ annihilates all wall tangents.

For fixed $q$ these heights are distinct because $b\ne0$ and
the $t_j$ are distinct. They tend to zero. The restriction of $G$
to the straight normal line is real analytic and therefore
identically zero in the box. Varying $q$ gives an open set of
zeros, a contradiction. This proves (7).

Now work with $i$ alone. By (7) the greatest height $h_j=h_j(p)$
on the normal through $p$ is **nonnegative** for all $j\ne i$.
For large $j$ the same path argument from the top of this line
in $E_K\cap E_{H_i}$ gives
$$
               u(p+h_j\nu)+t_j g_i(p+h_j\nu)=0 .             \tag{8}
$$
At height zero take the exterior limits. In fact $h_j>0$ since
$g_i(p)\ne0$. Dividing (8) by $h_j$ and using (5) gives
$$
          g_i(p)=-\bar\tau\,\lambda\,\partial_\nu u(p),\qquad
          \lambda=\lim_j h_j/|t_j|
                  =|g_i(p)|/|\partial_\nu u(p)|>0 .
$$
Consequently
$$
   \Re(\partial_\nu u\,\overline{u_i})(p)
       =-\lambda\Re(t_i\bar\tau)|\partial_\nu u(p)|^2\le0,
$$
as claimed. Neither a uniform lower bound for $|\partial_\nu u|$
nor a bound on the rate of approach of the walls was used.

## 3. Recovering the second measurement at the limit

On the outer sphere let
$$
                 A(v,w)=\int_{\partial B}\partial_r v\,\bar w .
$$
On the span of $f,g$ this form is Hermitian. Both fields of the
reference obstacle vanish on its wall, so Green's formula identifies
$A$ there with the Hermitian volume form in $B\cap E_D$.
By (3) and (4), the traces and normal derivatives of $u,u_i$ on
the sphere belong to these same data. On the diagonal,
$\mathcal Q(u,u)=A(u,u)$ and $\mathcal Q(u_i,u_i)=A(u_i,u_i)$.
For the mixed term integrate by parts on $B\cap E_K$, remembering
that its inner normal pointing out of the fluid is $-\nu$:
$$
          \mathcal Q(u,u_i)
           =A(u,u_i)-\int_{\partial K}\partial_\nu u\,\bar u_i .
$$
The test function here is the zero extension of $u_i$ throughout
$B$. Thus for $v_i=(u_i-u)/t_i$,
$$
 \mathcal Q(v_i,v_i)= A(g,g)
       +\frac{2}{|t_i|^2}\Re\int_{\partial K}\partial_\nu u\,\bar u_i
       \ \le\ A(g,g)                                          \tag{9}
$$
by (6). This sign is the reason to integrate using the limiting
field and its own wall.

On the outer collar $v_i=g$ exactly. On compact subsets of $K$
it is eventually zero and on compact subsets of $E_K$ it eventually
solves Helmholtz. By the compactness observation applied to (9)
the $v_i$ are bounded in $H^1(B)$. A weak limit is zero in $K$,
has zero trace on $\partial K$, solves Helmholtz outside $K$ and
equals $g$ on the outer collar. Extending it by $g$ yields the
physical solution of $K$ for the input $Q$. Therefore
$$
                            F_K(Q)=F_D(Q).
$$
Together with (4) this gives agreement of $K,D$ at every mixture.
Now $K,H_j$ match for $I_j$, contrary to the small volume test.
This proves the theorem. $\square$

**What worked and what remains.** If two different approaching
obstacles both left a neighborhood of the same point of the
limiting wall in fluid, their two fields would continue both
reference fields across that point. The rank calculation prevents
an infinite sequence of distinct zero heights there whenever the
continued second field is nonzero. At the remaining points the
one-sided approach forces the sign in (6). This controls the
energy of a difference quotient even at critical points of the
limiting field. A sequence losing smoothness in the limit,
leaving material gaps deep inside the limit, or cutting off
bounded components of the common fluid need not satisfy (2).
The argument also allows an isolated competitor for the two
separate prescribed waves.
