# One prescribed soft plane wave has only finitely many realizations

Fix \(N\ge2,\ k>0\), one incident direction, and its full complex sound-soft
pattern \(A\). Among **all** bounded \(C^2\) obstacles with connected
exterior, there are only **finitely many** realizations of \(A\). The
bound depends on an enclosure for these data, not on any assumed curvature,
component count, topology, or size of a rival. This does **not** prove
that the number is one.

In particular, the exceptional set of second directions in
[the countable-fiber argument](two-soft-waves.md) is actually **finite**.
There is an \(\epsilon(A)>0\) such that *every* second incidence with
\(0<|d_1-d_0|<\epsilon(A)\) separates the entire first fiber. This is
not a uniform angular tolerance over all first measurements.

## 1. A filled hull can swallow only whole nonzero chambers

Write \(E_i=\mathbb R^N\setminus\bar D_i\). A chamber for \(D_i\) means
a connected component of \(\{x\in E_i:u_i(x)\ne0\}\) for the **complex
total field**, not for its real part. As in [the enclosure proof](first-pattern.md),
choose \(R\) enclosing a reference with \(|u^s|<1\) on \(|x|\ge R\).
The farthest-point argument confines **all** realizations to \(\bar B_R\);
enlarge \(R\) slightly. Their fields agree outside \(B_R\), where the
incident wave has modulus one. Thus all points there belong to the
unbounded nonzero chamber of each field. All other chambers are bounded.

Every bounded chamber \(C\) has volume at least
\[
   v_k=\omega_N(j_{N/2-1,1}/k)^N .
\]
Indeed \(u_i=0\) continuously on \(\partial C\): a boundary point in
\(E_i\) is a zero, and on \(\partial D_i\) this is the physical Dirichlet
condition. The field belongs to \(H^1_0(C)\) by truncating its real and
imaginary parts towards zero, and is a nonzero eigenfunction there.
Faber-Krahn applies without any seam regularity. In particular there are
at most \(M=\lfloor |B_R|/v_k\rfloor\) bounded chambers per realization.

For a finite nonempty family \(I\), let \(K_I\) be the union of its
obstacle closures with all bounded complementary components filled in.
It is compact and regular closed (the closure of its interior);
\(G_I=\mathbb R^N\setminus K_I\) is its connected unbounded exterior.
For every \(i\in I\), \(u_i=0\) on \(\partial K_I\cap E_i\). Every such
point lies on some member's boundary; take its trace from \(G_I\), where
all the fields agree. **No** continuation identity in a bounded common
exterior component has been asserted.

Consequently no chamber in \(E_i\) can intersect both the interior and
the exterior of \(K_I\): a connecting path would cross that zero boundary.
Moreover
\[
   K_I=\overline{D_i\ \cup\
            \bigcup_{\substack{C\text{ a chamber of }i\\ C\subset {\rm int}K_I}} C}.
   \tag{1}
\]
The right side is contained in \(K_I\). Conversely, the nonzero points
are dense in every open subset of \(E_i\) by unique continuation, and
\(\partial D_i\) has empty interior. This gives a dense subset of
\({\rm int}K_I\) on the right, hence the equality by regular closure.
It is the **filled hull**, not \(D_j\) itself, that has this property.

Two useful consequences for a fixed finite family with total hull \(K\)
and \(q=\lfloor |K|/v_k\rfloor\): for fixed \(i\), at most \(2^q-1\)
distinct *proper* pair hulls \(K_{\{i,j\}}\subsetneq K\) occur. Only
the at most \(q\) chambers of \(i\) inside \(K\) can be chosen in (1).
Each proper pair hull has volume at most \(|K|-v_k\), because at least
one such chamber is omitted. Likewise the enclosing rivals of a fixed
obstacle are finite. This alone does not yet count the nonnested rivals.

## 2. A smooth outer nodal wall cannot partly leave a soft obstacle

Here is the local fact used to handle hidden cavities. In a chart let a
physical \(C^2\) Dirichlet boundary be \(x_N=f(y)\), exterior above,
and let a \(C^1\) graph \(x_N=g(y)\ge f(y)\) be another wall on which
the *same* total field vanishes. Zeros on the upper graph inside the
physical exterior suffice. On a connected chart one cannot have both
positive height \(h=g-f>0\) and contact \(h=0\).

If there were a transition, choose a positive point \(a\) close enough
to an interior transition that its distance to the zero set is smaller
than its distance to the chart edge. Take a nearest zero \(p\). The
ball \(B(a,|a-p|)\) has positive height throughout. This selects **one**
suitable contact point; no interior-ball assumption on the contact set
is made. At \(p\), \(\nabla h=0\). For every \(v\) with
\((a-p)\cdot v>0\), \(y=p+rv\) is inside that ball for small \(r>0\),
and \(0<h(p+rv)=o(r)\).

Take \(w=\Re u_i\), which is not identically zero by the far plane wave.
The lift \(W(x,t)=e^{kt}w(x)\) is harmonic in \(E_i\times\mathbb R\)
and zero on its physical wall. Use [Kenig-Zhao, Theorem 1.1,
estimates (1.2)-(1.4)](https://arxiv.org/abs/2107.06324) at
\((p,f(p),0)\). The product boundary is locally \(C^2\), hence
\(C^1\)-Dini; the result is local, with finite frequency for a nonzero
solution at a fixed small radius. In coordinates translated to this
point there is a **nonzero** homogeneous harmonic polynomial \(P_m\)
with \(W(X)=P_m(X)+o(|X|^m)\) and
\(\nabla W(X)=\nabla P_m(X)+o(|X|^{m-1})\) up to the wall from the
physical side. Estimate (1.4) bounds the error by
\(C|X|^{m-1}\mathring\theta(2|X|)\) throughout the relative ball,
with \(\mathring\theta(s)\to0\); it is not restricted to nontangential
approach. The first estimate and the lower boundary values give
\(P_m(v,Lv,\tau)=0\) for all \(v,\tau\), where \(L=\nabla f(p)\).

On the indicated open half-space of \(v\)'s, subtract the values of
\(W(\cdot,r\tau)\) on the two graphs at \(p+rv\), and divide by the
**actual positive height**. The result is the average of
\(\partial_{x_N}W\) over the intervening vertical segment and equals
zero. After division by \(r^{m-1}\), the gradient estimate gives
\(\partial_{x_N}P_m(v,Lv,\tau)=0\) for all those \(v\) and all \(\tau\):
every scaled point on the segment tends to \((v,Lv,\tau)\). This
derivative vanishes on the whole tangent plane by polynomial identity.
The vertical vector is transverse; since \(P_m=0\) there, its full normal
derivative is zero there too. Zero Cauchy data on a plane force a harmonic
polynomial to vanish, a contradiction. Using only the *value* remainder
would be invalid: the height may be much smaller than any power of \(r\).

In particular, if \(K_I\) has \(C^1\) boundary, then for each \(i\in I\)
the window \(W_i=\partial K_I\setminus\bar D_i\) is a union of whole
connected boundary components. At any contact the nesting
\(\bar D_i\subset K_I\) gives tangent graphs with the same exterior
side. The region between the graphs lies in \(E_i\), regardless of what
other obstacles occupy there, and the upper trace is zero by step 1.
The local fact makes the contact set open as well as closed on the wall.
For a nested matching pair with connected boundaries this gives a
simple necessary condition: unless the shapes coincide, the two
boundaries must be disjoint and thus at positive distance.

## 3. Three or more equal pair hulls force a regular outer wall

Take \(n\ge3\) distinct members such that **every pair** has exactly the
same filled hull \(K\). At each \(p\in\partial K\) at most one member
misses \(p\): the boundary of a pair hull is contained in the two
original closures. A member covering \(p\) has \(p\) on its boundary,
not in its interior. This holds at **every nearby boundary point** as
well, not just at \(p\).

Fix any three members. Choose a projection direction transverse to the
boundaries of those containing \(p\), and in a small cylinder represent
them by \(C^2\) graphs \(f_1,f_2,f_3\). If one member misses \(p\), shrink
the cylinder to avoid it and use a dummy constant for its graph. On
\(\partial K\) at least two actual graph heights agree at the point, so
it lies on the continuous graph \(b={\rm median}(f_1,f_2,f_3)\);
the dummy value cannot change a repeated height. Shrink the base disk
so \(b\) stays strictly between the cylinder caps. The regions above and
below \(b\) are connected and avoid \(\partial K\). Both interior and
exterior of \(K\) occur arbitrarily near \(p\) by regular closure, and
neither open region can live in the graph alone. Hence the two sides
have opposite membership and the **whole** median graph is the boundary.

It is in fact \(C^1\). At every base point at least two graphs equal
\(b\). The finitely many closed sets \(\{b=f_i=f_j\}\) cover the disk;
their interiors together are dense by Baire's theorem on every subdisk.
At every point a fixed pair has
identical first jets and value \(b\), by taking a sequence of such
interior points and a constant subsequence of pairs. The median always
lies between the values of **any chosen pair**. The first-order Taylor
estimates of this jet-matched pair squeeze the median to the same jet.
The resulting derivative is continuous: along any sequence a subsequence
of realizing pairs is constant, and two pairs out of three share an index,
so every limiting jet agrees with the derivative at the limit. Thus
\(\partial K\) is a compact embedded \(C^1\) hypersurface. Without the
*pair hull* hypothesis, the maximum of smooth graphs may instead have a
corner: the median is not the general formula for a union boundary.

## 4. Count the equal-pair family, then all families

The windows \(W_i\) are pairwise disjoint and, by steps 2-3, are unions
of complete components of \(\partial K\). For each nonempty window
choose one component \(\Sigma_i\) that it contains. By Jordan-Brouwer
separation, this compact connected embedded hypersurface has a bounded
side \(B_i\). The connected unbounded \(E_K\) lies on the other side,
so \(B_i\subset{\rm int}K\). Bounded sides of distinct components are
disjoint: \(B_i\) avoids \(\Sigma_j\subset\partial K\), so if \(B_i\)
met \(B_j\), its connectedness would give \(B_i\subset B_j\). Then
\(\Sigma_i\subset\overline B_j=B_j\cup\Sigma_j\); since distinct
components are disjoint, \(\Sigma_i\subset B_j\subset{\rm int}K\),
contradicting \(\Sigma_i\subset\partial K\).

Since the whole compact \(\Sigma_i\) misses \(\bar D_i\), some open
part just inside it lies in \(B_i\cap E_i\). On a component \(\Omega_i\) of this
intersection, \(u_i\) is a nonzero Dirichlet eigenfunction: its boundary
is in \(\Sigma_i\cup\partial D_i\), with both traces zero, and \(E_i\)
is connected to infinity. Thus \(|B_i|\ge|\Omega_i|\ge v_k\). This assigns a
*disjoint solid* of positive minimum volume to each window, not just an
uncontrolled collar. A windowless member has \(\partial K\subset\bar D_i\);
any path from infinity to \({\rm int}K\) crosses that wall, so its connected
exterior cannot reach \({\rm int}K\). Hence \(\bar D_i=K\).
There is at most one such member. An equal-pair family therefore has
size at most \(\max(2,q+1)\), including the case \(n<3\).

Finally take an arbitrary finite subfamily of distinct realizations with
total filled hull \(K\) and integer rank \(q=\lfloor |K|/v_k\rfloor\).
The explicit (very loose) bound
\[
       T_0=1,\qquad T_q=(q+1)\{1+(2^q-1)T_{q-1}\},\quad q\ge1
\]
suffices. At rank zero (1) shows \(K=\bar D_i\) for every member.
Otherwise choose a member and partition the rest by its pair hull
with that member. Set aside all groups with a proper pair hull; each
group's own total hull is contained in that proper hull, so its rank
is at most \(q-1\). There are at most \(2^q-1\) such groups at this step.
Continue choosing only from the retained pool (pair hull \(K\)), testing
against each new choice in turn. All chosen members have pair hull \(K\)
with each other, so there are at most \(q+1\) choices. Induction bounds
each set-aside group by \(T_{q-1}\), proving the recurrence. Since
\(q\le M\), **every finite subfamily** has size at most \(T_M\); therefore
so does the full fiber, without any compactness assumption on shapes.

Each distinct pair agrees for only finitely many incidence directions
by linear independence and the bounded Dirichlet discrepancy eigenspace.
Taking a *finite* union proves the asserted finite exceptions. For any
nonexceptional second direction the finitely many full patterns have a
positive minimum pairwise distance if there are at least two candidates.
Neither this separation nor stability under perturbing the **first**
pattern is supplied uniformly.

## Controls and remaining gap

`soft_chamber_control.py` uses an exact periodic Helmholtz field made
from six plane waves, whose smooth disjoint translated nodal ovals are
actual Dirichlet walls. Any union of chosen oval interiors gives the
same zero scattered field for that **superposition**. The Boolean model
therefore checks hull grouping on genuinely realizable geometry; the
family omitting one different whole oval in turn explains why multiple
members can have equal pair hulls. It is not a single-plane-wave
counterexample: the illumination has zeros arbitrarily far away. As a
separate control, adjacent nodal rays of the regular cylindrical wave
\(J_m(r)\sin(m\theta)\) meet at angle \(\pi/m\), not tangentially. A smooth
function can have two tangent zero sheets if it is not a Helmholtz field.

**Worked:** one true prescribed plane wave reduces the full soft inverse
problem to a *finite* ambiguity, and localized slit windows cannot keep
a smooth filled hull while preserving the data. **What failed:** growth
of filled volume alone does not count incomparable shapes. A finite
exceptional set of directions still depends on the data; the argument
does not eliminate even a single distinct pair or give a universal
second direction. For Neumann a nonzero chamber has no Dirichlet
volume floor and two tangent hard sheets can carry the same local plane
wave along a common invariant direction.
