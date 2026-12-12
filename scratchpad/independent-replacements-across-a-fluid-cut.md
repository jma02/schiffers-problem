# Independent obstacle replacements across a fluid cut

Fix one wavenumber and one incident plane wave. Let $D$ be a verified bounded sound-soft obstacle with finitely many disjoint smooth material components, connected exterior and total field $U_D$. A capsule is the closure of a bounded smooth connected domain $V$ whose exterior is connected. Its surface need only be in the fluid. In particular the total field may have nonzero trace there.

## Exact local test

Take finitely many pairwise disjoint capsules $\overline V_j$ whose boundaries $S_j$ miss $D$. Freeze the material $A$ outside their union. Inside each $V_j$ allow any specified collection of smooth admissible replacements $L_j\Subset V_j$, including the empty one if desired. Both $A$ and $D\cap V_j$ are unions of whole components. For a replacement $L\Subset V_j$, let $R_{j,L}$ map $a=\partial_\nu u+i\gamma u$ to $b=\partial_\nu u-i\gamma u$ on $S_j$, where $\gamma>0$, $\nu$ points out of $V_j$, and $u$ solves Helmholtz in $V_j\setminus L$ with zero trace on $\partial L$. This interior Robin map exists at every real positive wavenumber. The imaginary part of Green's formula gives zero Cauchy data for a homogeneous solution, and the Fredholm alternative gives solvability. The fluid in $V_j$ is connected by detours in collars of the separated inner components.

Use the true exterior Cauchy data

\[
 a_j=(\partial_\nu+i\gamma)U_D|_{S_j},\qquad
 b_j=(\partial_\nu-i\gamma)U_D|_{S_j}.
\]

Then $A\cup\bigcup_j L_j$ gives exactly the original far field if and only if

\[
                   R_{j,L_j}a_j=b_j \qquad\hbox{for every }j.
\]

Indeed the connected exterior of $A\cup\bigcup_j\overline V_j$ reaches all of their surfaces. Connectedness follows by detouring around each of these disjoint full solids along its connected outer collar. If the assembly matches, Rellich's lemma fixes its field on that whole exterior and hence fixes both traces on every $S_j$. Conversely the interior Robin solution for a passing choice has both prescribed traces. Gluing it to $U_D$ outside all capsules gives a weak Helmholtz solution with the correct soft traces, incidence and far field. The exterior of the assembly is connected by the same collar argument. An all-empty assembly cannot pass because the original nonempty obstacle has nonzero far field.

Consequently the complete list with this fixed exterior and these permitted fillings is a Cartesian product. In particular, if each capsule offers its original filling and one different trial, the exact number is $2^q$, where $q$ is the number of trials passing their individual test. No proposed change outside the capsules is included in that count. The tests use the original wave and the trial's interior solution. The two original native fields alone provide the obstruction below.

## A cut at every branch of an arbitrary pair

For two matches $D,H$, root the incidence tree of material components $C$ of the ordinary union $D\cup H$ and components of the joint fluid at infinity. Each $C$ has one parent fluid region $Q$. The material vertices in its descendant branch are precisely those in $T_C$, the union of $C$ and all bounded components of $\mathbb R^n\setminus C$. Distinct branches at incomparable material vertices give disjoint compact $T_C$. These facts also follow from the component labels in the proof of the [pocket exchange theorem](../finite-list/finite_list.tex) (`thm:pocket-minimum-exchanges`). Along a tree path only the intervening material vertex can change its own complement label. The parent-side label for $C$ is the unbounded component of its complement. Every child-side label is a bounded component.

There is a smooth capsule containing $T_C$ strictly inside whose boundary lies in $Q$ and whose material contents are exactly that branch for both owners. Such capsules can be chosen disjointly for any antichain. Here are details for arbitrary compact $C$. The filled compactum $T_C$ is connected with connected exterior and $\partial T_C\subset C$. Choose any small neighborhood $N$ of $T_C$ missing the outside raw components and one point $x\in Q$. Such a point exists since $Q$ has the unbounded complement label at $C$. For an antichain take the neighborhoods disjoint. Every compact connected full set $T$ has a smooth capsule neighborhood inside any given neighborhood $N$. In a large closed ball, the compact set outside $N$ has a finite cover by balls in $E_T$ each joined to infinity by a path there. Take a connected smooth regular superlevel neighborhood of $T$ avoiding these closed balls and paths, by a cutoff and Sard's theorem, retaining the component containing $T$. It may be chosen well inside the large ball. Fill its bounded holes. No protected point can be swallowed, so the filled neighborhood lies in $N$. Its boundary is smooth and connected by separation of the original disjoint smooth boundary components. Applied to $T_C$, this produces a connected surface disjoint from all raw material. The incident $Q$ has points inside the capsule approaching $C$, and contains the protected exterior point $x$. A path in $Q$ crosses its surface, so the entire connected surface is in $Q$.

For any antichain, keep the $D$ material outside all its capsules and offer $D\cap V_j$ and $H\cap V_j$ inside each. Discard duplicate choices. The exact power-of-two count above applies even when the two native fields have different real solution planes on every cutting pocket. If $D\vee H$ contains exactly these two physical matches, every branch with changing material both inside and outside has strictly positive mismatch in **both** directions,

\[
 \|R_{j,H\cap V_j}a_{j,D}-b_{j,D}\|_{L^2(S_j)}>0,
 \qquad
 \|R_{j,D\cap V_j}a_{j,H}-b_{j,H}\|_{L^2(S_j)}>0.
\]

Either zero would give a third physical match inside $D\cup H$. Changing the cut surface within the parent pocket while preserving its material contents cannot change whether a mismatch vanishes, since it tests the same physical assembly.

## What the two original fields certify

Let $u_{D,1},u_{D,2}$ and $u_{H,1},u_{H,2}$ be the real and imaginary parts of the two physical native fields. On a cut with common normal $\nu$, form the real matrix

\[
 J_{ab}=\int_S (u_{D,a}\partial_\nu u_{H,b}-u_{H,b}\partial_\nu u_{D,a})\,dS .
\]

Its rank is a lower bound on the real rank of the Robin mismatch on the two $D$-quadratures for the $H$-filling, and likewise in the reverse direction. Indeed, a passing real combination extends with its full Cauchy data inside the opposite filling. Green's identity against either native quadrature there puts its coefficient vector in the left, respectively right, kernel of $J$. Thus rank two rules out even a single nonzero transferable real phase in either direction. The integral is invariant under homologous choices of oriented cut in the joint fluid by the divergence theorem.

The [regional source product](../finite-list/finite_list.tex) (`thm:full-source-product`) treats components of a matching upper solid. The [balanced component exchange](../finite-list/finite_list.tex) (`thm:pocket-balanced-component-exchanges`) tests native layer selections under individual far-field balances. The present test instead fixes one exterior geometry and its full Cauchy datum on a joint-fluid cut, allowing the interior conormals to change. A pair whose ordinary union has a single variable material vertex offers no cut splitting two changes; in particular the argument does not eliminate a connected strictly nested pair.
