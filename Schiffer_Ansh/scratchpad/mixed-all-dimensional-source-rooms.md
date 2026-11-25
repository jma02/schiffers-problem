# Local sources and compulsory components of mixed obstacles in every dimension

Fix \(n\ge2,\ k>0\), one traveling plane wave \(I\), and an exact complex far field from a nonempty bounded mixed obstacle. The wall is compact \(C^2\), the exterior connected, and each separate wall component carries a homogeneous Dirichlet or Neumann condition. Pure wall types are included. This argument identifies compulsory regions and gives an exact finite-configuration test in every dimension. The additional planar theorem shows that the contact restriction in the last assertion is automatic there. [Planar stream rooms](mixed-stream-rooms.md)

## 1. The only initial geometry required is a common measured exterior

Take a sufficiently far exterior seed, outside every candidate. Such a radius is obtained by using the incident-dominated far germ and its first derivatives in \(n\) independent directions \(e\) with \(d\cdot e\ne0\). On any excessively distant directional support, radial escape along that support normal gives agreement with the physical far germ, incompatible with either a Dirichlet zero or a Neumann normal zero there. Saturate the seed by analytically continued finite-time trajectories of \(J=\operatorname{Im}(\bar U\nabla U)\) in both directions. Their union \(A\) is open and connected, and agrees with the same saturation inside the exterior of each physical generator. Indeed a continued analytic germ reaching a first wall hit has analytic current tangent to that smooth wall near the hit, including the case of zero current. Uniqueness of its local ordinary differential equation prevents the hit from the exterior in finite time. Finite existing physical trajectory segments conversely continue their germs.

Then \(R=\operatorname{int}\overline A\) is connected, regular open, contains a full far exterior, belongs to every physical exterior, and carries the common field and all of its derivatives there. Let \(G_j\) be the components of \(\operatorname{int}(\mathbb R^n\setminus R)\). They are bounded and at most countable; their boundaries are subsets of \(\partial R\). Every open solid component of every generator belongs to a single \(G_j\). In fact the following results work with **any** data-defined common regular open connected exterior \(R\) having the preceding properties. No scalar stream function, smooth recovered frontier, or assumption on its measure is required.

## 2. A measured vector at every compulsory site

Choose \(p>n\), and a global \(W^{2,p}_{\rm loc}\) function \(F\) agreeing with the measured \(U\) on \(R\). Such a lift exists by the ordinary up-to-wall regularity of one actual mixed solution and the extension theorem through its separated smooth walls. If desired, choose it canonically by minimizing a strictly convex equivalent \(W^{2,p}\) norm on a large disk or ball with that agreement; its admissible set is closed and nonempty. Extend outside by the measured far field solution, with agreement on the joining collar. For each room put
\[
        f_j={\bf1}_{G_j}(\Delta+k^2)F,\qquad
        W_j=\mathcal G_k*f_j,\qquad q_j=W_j^\infty ,
        \qquad (\Delta+k^2)\mathcal G_k=-\delta_0.
\]
These are compact \(L^p\) sources and locally \(W^{2,p}\) outgoing waves. The far fields are a known constant times \(\int_{G_j} e^{-ik\omega\cdot x}(\Delta+k^2)F(x)\,dx\).

If \(h\in W^{2,p}_{\rm loc}\) vanishes along with its first derivatives on \(\partial G_j\), then \({\bf1}_{G_j}h\) has the same Sobolev regularity and
\[
      (\Delta+k^2)({\bf1}_{G_j}h)
                 ={\bf1}_{G_j}(\Delta+k^2)h .
\]
Indeed signed positive-level truncation of a continuous \(W^{1,p}\) function vanishing on an arbitrary open set's boundary gives zero extension with the restricted first derivatives; apply this to \(h\) and each of its first derivatives. All quantities can be localized with compact cutoffs. The continuous traces of a difference of two lifts and of all its first derivatives vanish on \(\partial G_j\) by agreement in \(R\). The change in \(W_j\) is therefore minus the compactly supported function \({\bf1}_{G_j}h\), so \(q_j\) and the total background \(F+W_j\) on \(\overline G_j\), including its first traces, are independent of the lift.

Also \(f=(\Delta+k^2)F\) vanishes almost everywhere on \(\partial R\), without a measure-zero frontier hypothesis. To see this let \(U_0^e\) be a globally Sobolev-extended actual solution. Its physical Helmholtz equation holds at every frontier point in its open exterior, and the rest of that frontier is contained in smooth physical walls of Lebesgue measure zero. Each first derivative of \(F-U_0^e\) vanishes on \(\partial R\) by continuity. Its Sobolev gradient vanishes almost everywhere there by the locality of the gradient on a level set. This gives \((\Delta+k^2)(F-U_0^e)=0\) almost everywhere on \(\partial R\). Consequently \(f=\sum_j f_j\) in \(L^p\). By entire outgoing uniqueness \(F=I-\mathcal G_k*f\), and the full scattered far field is \(-\sum_j q_j\), an absolutely uniformly convergent sum because the disjoint \(f_j\) have summable \(L^1\) norms.

## 3. Exact assembly, including geometry at touching rooms

Try a finite array of labeled smooth filled solid components with mutually disjoint closures, each one's open solid inside one measured room. Use their union in \(G_j\) as the local trial \(L_j\), allowing \(\varnothing\). On the exterior of each nonempty local trial solve just its one-body or multi-component outgoing homogeneous Helmholtz problem with boundary data
\[
        B_{L_j}V_j=B_{L_j}(F+W_j) ,
\]
where \(B\) uses Dirichlet or Neumann traces as labeled. Take \(V_j=0\) for an empty trial. The global proposed configuration has the measured far field **if and only if \(V_j^\infty=q_j\) for every \(j\)**.

For necessity, a global physical solution \(U^e\) extended across its walls gives \(V_j=W_j-{\bf1}_{G_j}(U^e-F)\) in the local trial exterior. This is \(W^{2,p}_{\rm loc}\) by the zero-jet formula, solves the homogeneous equation there and has exactly the prescribed boundary traces, including where a trial wall meets \(\partial G_j\). Outside \(\overline G_j\) it is \(W_j\). Conversely equality of the far fields implies \(V_j=W_j\) on \(R\) by Rellich and continuation, since \(R\) is connected and free for every trial. As needed extend \(V_j\) through its own smooth trial walls in \(W^{2,p}_{\rm loc}\); this regularity of the exterior solution holds for the given Sobolev Dirichlet/Neumann traces. Set \(P_j=F+W_j-V_j^e\). On the chosen local exterior in \(G_j\) it solves Helmholtz and on the new walls meets their assigned conditions. Its value and gradient agree on \(\partial G_j\) with the far-exterior jet of \(F\), including at any trial-wall contacts. Relative to any actual baseline \(U_0^e\), only finitely many room fillings change because both physical solids have finite component count. The patched field is
\[
         U_0^e+\sum_{j\ {\rm changed}}{\bf1}_{G_j}(P_j-U_0^e).
\]
The zero-jet formula makes this \(W^{2,p}_{\rm loc}\), with the Helmholtz equation in the assembled exterior and all its wall conditions. No differential gluing across an irregular junction is required. The finite union of disjoint filled smooth components has connected exterior by detours along separated exterior collars. The incident and radiating fields remain those on \(R\). An entirely empty assembly cannot pass these tests for a datum from a nonempty generator, since a traveling plane wave cannot obey either wall type on an entire bounded smooth solid.

The stated disjointness is part of the proposed configuration's admissibility. More intrinsically, take any finitely occupied list of individually realized room choices. It is globally possible exactly when its selected closed solid components in different rooms do not touch. Necessity is geometric for compact smooth admissible walls. Sufficiency follows either by this trial test or by using the selected physical extensions directly in the displayed formula. In two dimensions the wall's own stream level has enough separation from its tangent directions to forbid all such new contacts. The underlying flow argument used here does not prove that geometric step in \(n\ge3\).

## 4. Consequences for actual obstacle components

The room \(G_j\) can be emptied **if and only if \(q_j=0\)**. In the sufficient direction remove that room's solid components from any baseline and retain the others; this introduces no new geometric contacts and the preceding assembly applies. Necessity follows from the empty trial. Hence there are only finitely many rooms with nonzero \(q_j\), since any given physical generator must occupy them all. All optional rooms can be emptied simultaneously, leaving exactly this minimum set of occupied regions. It is nonempty since the measured scattering is nonzero.

The nonzero \(q_j\) are linearly independent over \(\mathbb C\). For if \(\sum a_jq_j=0\), the corresponding outgoing finite sum \(W=\sum a_j W_j\) vanishes throughout \(R\). Thus \({\bf1}_{G_j}W\in W^{2,p}\) and its Helmholtz image equals \(-a_j f_j\). A compact Helmholtz image gives zero far field, so each \(a_jq_j=0\). Their measurable Gram rank is precisely the number of compulsory occupied sites and is a lower bound for the number of solid components in every configuration, with arbitrary labels. If any connected generator exists, there is exactly one compulsory site; it contains the entire open solid of every connected alternative. No competing convexity, reach or common boundary label is assumed.

For any realized filling in a compulsory room, its radiating test solution continues the outgoing partial germ outside the convex hull of its local solid. Thus its local solid hull contains the nonempty least convex carrier determined from \(q_j\), independently of the rest of the configuration. In an optional room the zero partial radiation makes a candidate possible precisely when its local background \(F+W_j\) has the indicated zero wall traces, subject to avoiding the chosen other solids.

**What worked.** The identical first jets of physically available Sobolev extensions on every common exterior frontier shift all differential matching to separate compact volume sources. Deleting solid components never creates a new contact, so compulsory occupation is exactly measurable in every dimension. **Limit.** A nonzero partial far field may have more than one possible labeled filling. The planar exclusion of contacts between arbitrary realized fillings has no all-dimensional proof here.
