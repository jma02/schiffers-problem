# Reconstruct every convex sound-soft candidate from one prescribed wave

Use exact full complex far-field data at \(k>0\) and fixed incidence in \(\mathbb R^n\), \(n\ge2\). Suppose the datum has at least one bounded full-dimensional convex sound-soft generator. The following finite, intrinsic construction gives **all** its full-dimensional convex generators. It uses real analytic continuation and Sobolev membership on explicitly defined sets. Smoothness is optional. A convex solid has a Lipschitz wall with a pointwise continuous zero Dirichlet total field by exterior Dirichlet regularity.

## 1. One continued field and a finite list of open sets

Start from the outgoing scattered-field germ at infinity determined by the data. Call a compact convex set \(L\) a carrier when this germ has a single-valued Helmholtz continuation through \(\mathbb R^n\setminus L\). Large closed balls qualify. Put \(C=\bigcap L\), intersecting these carriers. The continuation outside \(C\) is unique and exists: for any \(x\) outside two candidate carriers, choose strict separating vectors from \(x\) to each carrier. There is a nonzero direction having nonpositive dot products with both vectors. This follows by taking an orthogonal direction for dependent vectors, or solving the two scalar equations with right side \(-1\) for independent vectors. The ray from \(x\) in that direction misses both carriers. Hence the complement of their union is connected, and their two continuations equal each other by the identity theorem from infinity. The continuations therefore glue on the complement of their full intersection. Were \(C\) empty, the scattered field would be an entire outgoing free solution and hence zero, impossible for a nonempty soft generator under a traveling plane wave. Thus \(C\) is nonempty, compact and convex. It is contained in every convex generator, including ones with corners, since the physical exterior of each generator supplies a carrier.

Write \(U\) for the continued total field on \(E_C=\mathbb R^n\setminus C\). Put \(V=\{x\in E_C:U(x)\ne0\}\). There is precisely one unbounded component \(A\) since the entire exterior of a large ball belongs to \(V\) by outgoing decay. Every other component is open, bounded and lies in that same ball. Form a list \(B_1,\ldots,B_m\) of the bounded components \(B\) of \(V\) for which
\[
   \operatorname{Re}U|_B,\ \operatorname{Im}U|_B\in H^1_0(B).
\]
The test includes the part of \(\partial B\) that may lie on the continuation carrier. Across such points the test can fail for a continued field. Membership is automatic on a bounded nonzero component of a *physical* exterior field because all boundary values vanish continuously and the solution has finite local energy. To see this, separately truncate the positive and negative parts of a real phase above height \(\epsilon\), obtaining compactly supported Sobolev functions in the component. They approach the phase in \(H^1\) as \(\epsilon\downarrow0\).

The list is finite. On an available component both real phases are weak Dirichlet eigenfunctions at \(k^2\). They are independent: a real relation would continue throughout connected \(E_C\) and contradict the phase of the unit traveling incidence at infinity. Simplicity and positivity of the first eigenfunction on the connected open component imply that each of these eigenfunctions changes sign. Applying Faber–Krahn to its two sign sets gives
\[
  |B|\ \ge\ v=2\omega_n(j_{n/2-1,1}/k)^n.
\]
Distinct listed sets are disjoint. No regularity or component bound for the zero set is used.

## 2. Select by convexity, without solving additional forward problems

For each \(S\subset\{1,\ldots,m\}\) form
\[
 E_S=\operatorname{int}\overline{\,A\cup\bigcup_{i\in S}B_i\,},
 \qquad K_S=\mathbb R^n\setminus E_S .
\]
Keep those \(K_S\) containing \(C\) that are bounded convex sets with nonempty interior. These survivors are exactly the closed convex generators of the original column. Impose the desired wall regularity on the survivors if the original comparison class requires it.

**Necessity.** Let \(K\) be any such generator. The field on \(E_K\) is \(U\) by continuation. At every point of \(\partial K\cap E_C\), continuity from the physical exterior gives \(U=0\). Thus each component of \(V\) lies entirely inside \(K\) or entirely in \(E_K\), and \(A\) belongs to \(E_K\). Each bounded component in \(E_K\) is available by the truncation argument just given, including at contacts with \(C\). All physical nonzero points in \(E_K\) are precisely \(A\) and this sublist of available components. They are dense in the physical exterior because \(U\) is real analytic there and nontrivial. Since \(E_K\) is regular open, their interior of closure gives \(E_K\). In particular \(K=K_S\) for their indices.

**Sufficiency.** For a surviving \(K_S\), every point of its exterior lies in \(E_C\). An omitted component of \(V\) cannot meet \(E_S\), because it is open and disjoint from the union defining \(E_S\). Hence on \(E_S\) the nonzero points of \(U\) are precisely the selected components together with \(A\). Fix any smooth compactly supported cutoff. On \(A\) the cutoff times \(U\) has zero extension in \(H^1\), as follows using any compatible convex generator and the same truncation proof locally. In detail, its real and imaginary parts are continuous up to \(\partial A\) with value zero, since \(A\) is a physical nonzero component and any limit point on \(C\) accessible from \(A\) is a true wall point. Their compactly truncated positive and negative parts therefore approximate the cutoff phases. On the finitely many selected \(B_i\), zero-extension Sobolev membership holds by the definition of the list. The sum of these extensions is the cutoff times \(U\) on \(E_S\) and is zero almost everywhere in the interior of \(K_S\). The Lipschitz trace theorem gives homogeneous exterior Dirichlet trace there. The restriction of the known \(U\) solves Helmholtz throughout \(E_S\) and has the prescribed outgoing scattered germ. Exterior uniqueness identifies its measurement with the input.

**What worked.** The least convex analytic carrier supplies a single field valid beyond all physical exteriors. Bounded continued cells that could ever be in a convex physical exterior are identifiable by an \(H^1_0\) test, and each has a positive data-independent volume cost. Only finitely many Boolean selections remain, with purely geometric survivor tests. This sharpens an abstract finite upper bound to a description of exactly what each datum determines. **Limit.** Several subsets can pass the convexity test at the level of the argument. A complete universal convex uniqueness proof would have to exclude two different survivors. Finding the exact carrier and the real continued zero set uses exact data and is not a stability theorem.

## 3. Direct sufficient tests for a singleton

If \(m=0\), the obstacle is recovered as \(\mathbb R^n\setminus\operatorname{int}\bar A\). More generally let
\[
 H=\mathbb R^n\setminus\bar A,\qquad
 P=\{x\in\bar H:\operatorname{conv}(C\cup\{x\})\subset\bar H\}.
\]
Both sets are determined by the measured column. Every candidate satisfies \(C\subset K\subset P\): its interior cannot meet \(\bar A\), it is the closure of its interior, and convexity gives the last containment. If candidates differ, select a point in the interior of one outside the closure of the other with \(U\ne0\). Its entire nonzero component lies in the first interior and the second exterior, so is an available \(B_i\) contained in \(\operatorname{int}P\setminus C\). Consequently it suffices for uniqueness that each connected component of the open set \(\operatorname{int}P\setminus C\) have volume less than \(v\), or have second variational Dirichlet eigenvalue strictly greater than \(k^2\). For the latter, extend the two independent eigenfunctions of \(B_i\) by zero and use the min–max principle on the containing component. These tests permit arbitrarily large total volume or diameter when the uncertainty is divided into small disconnected regions.

**What worked.** Convex chords between the continued-field carrier and a possible obstacle point prune the outer accessible enclosure before any spectrum is calculated. **Limit.** A singular carrier can be much smaller than the true obstacle, as it is for a ball. The sufficient tests may then require the more precise cell-selection step.
