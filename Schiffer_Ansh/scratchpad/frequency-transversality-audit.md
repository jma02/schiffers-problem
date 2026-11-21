# What two collisions at different frequencies imply

Consider a fixed pair of distinct bounded \(C^2\) obstacles in \(\mathbb R^N\), \(N\ge2\), with connected exteriors and the same homogeneous Dirichlet or Neumann condition. A collision at \((k,d)\) means equality of the full complex far-field columns for that one plane wave. Write \(E_i=\mathbb R^N\setminus\overline D_i\), let \(G\) be the unbounded component of the common exterior and put \(M_i=E_i\setminus G\). Both \(M_i\) are bounded. At least one contains a nonempty open ball since each admissible obstacle is the interior of its closure.

## 1. Audit of the first frequency derivative

At any positive frequency one may differentiate the direct problems locally on a fixed truncated exterior with the outgoing spherical Dirichlet-to-Neumann map. At a collision the differentiated difference on \(G\) solves homogeneous Helmholtz. It is outgoing even though the derivative of an individual outgoing wave need not be outgoing. In the exterior Green formula on a common large sphere, the terms with the differentiated kernel multiply the original Cauchy trace differences, both zero at the collision. Thus its outgoing far field is exactly the difference of the differentiated columns.

If the differentiated columns also agreed, Rellich and continuation would give equality of the two derivatives throughout \(G\). With \(U_i\) the total field at the collision and \(V_i=\partial_k U_i\),

\[
 X_i=\overline{U_i}\nabla V_i-V_i\nabla\overline{U_i},
 \qquad \operatorname{div}X_i=-2k|U_i|^2 .
\]

The original and differentiated homogeneous boundary conditions make \(X_i\cdot\nu_i=0\) on the true wall. For \(C^2\) walls the functions and first spatial derivatives are continuous up to the boundary on compact sets. This follows, for example, from local \(W^{2,p}\) boundary regularity on \(C^{1,1}\) charts for homogeneous Dirichlet or Neumann data, iterated from \(H^1\) until \(p>N\), followed by Sobolev embedding. The derivative equation has the continuous forcing \(-2kU_i\).

For clarity, one can subtract the integrations on \(E_i\) and \(G\) without assuming any trace theorem on the discrepancy. Take a smooth outer cutoff \(\eta=1\) on a ball containing both closures and supported in a larger ball. In \(G\) use the additional Lipschitz cutoff \(h_\epsilon(\min_j\operatorname{dist}(x,\overline D_j))\), zero for distances below \(\epsilon\) and one above \(2\epsilon\), with slope bounded by \(2/\epsilon\). Its product with \(\eta\) is compactly supported in \(G\), since \(\partial G\) lies on the union of the walls. For almost every point in its transition layer the distance derivative is the normal of a nearest individual wall. This holds at differentiability points of the minimum, including a tie where both active gradients must coincide. Small tubular neighborhoods of the two compact walls give a layer volume \(O(\epsilon)\). On the side in \(G\), \(X_1=X_2\), so use the \(X_j\) belonging to that nearest wall. Its scalar product with the normal is \(o(1)\) there uniformly as \(\epsilon\to0\). Hence the cutoff-gradient integral tends to zero. The surviving terms on the support of \(\nabla\eta\) are common to both exterior integrals and cancel on subtraction. This gives \(\int_{M_i}|U_i|^2=0\). Unique continuation from an interior ball of some \(M_i\) contradicts the incoming plane wave. The transversality theorem in [the original note](stress.md) passes these checks for either boundary condition, including touching and trapping configurations.

**What worked.** Both delicate steps use data on smooth individual walls or the common enclosing sphere. **Where it stops.** The proof uses an extra frequency derivative at the collision. Observation-angle derivatives at fixed frequency produce a different equation.

## 2. Exact orthogonality at two collision frequencies

Let \((k,d)\) and \((l,e)\) be two collisions of the fixed pair with \(k\ne l\). The two incident directions can be chosen independently. Then on each \(M_i\),

\[
 \int_{M_i}\overline{u_i(x;k,d)}\,u_i(x;l,e)\,dx=0.
\]

Indeed, take the first field in the preceding Wronskian to be \(u_i(k,d)\) and the second to be \(u_i(l,e)\). Each agrees with its counterpart on \(G\) by its own collision. The normal Wronskian on the true wall again vanishes. Its divergence is \((k^2-l^2)\overline{u_i(k,d)}u_i(l,e)\). The same cutoff subtraction proves the identity. This argument works for any two incident entire fields for which the respective direct problems are posed and have equal columns.

**Consequence.** In every compact interval \([a,b]\subset(0,\infty)\) there are only finitely many wavenumbers at which the fixed pair collides for *at least one* plane-wave direction. This includes arbitrary sound-hard obstacles. To prove it, fix an index with interior in \(M_i\). If infinitely many distinct \(k_j\in[a,b]\) were collision frequencies, pick a direction \(d_j\) for each. Pass to a subsequence converging in the compact parameter set \([a,b]\times S^{N-1}\). Continuity of the physical fields on any fixed truncated individual exterior in \(L^2\) gives \(u_i(k_j,d_j)|_{M_i}\to U\) in \(L^2(M_i)\). The limit is the restriction of a physical field, hence nonzero by unique continuation and its plane wave at infinity. Orthogonality for all distinct terms forces its norm to be zero instead. This proof needs no compact resolvent for an irregular Neumann discrepancy.

The proof also gives a size bound once the pair is specified. The image \(\mathcal U=\{u_i(k,d)|_{M_i}\}\) of the compact parameter set is compact in \(L^2(M_i)\). Its norms have a positive minimum \(m\). For any finite cover of \(\mathcal U\) by balls of radius less than \(m/\sqrt2\), the number of allowed collision frequencies is at most the number of covering balls. Indeed each orthogonal pair has distance at least \(\sqrt2m\). The constants depend on the actual pair.

The same results cover a comparison where the wall types of the two candidates differ. Even a componentwise choice of Dirichlet, Neumann, or fixed real Robin condition with smooth coefficient has zero Wronskian flux on its own wall. The argument needs each individual direct problem to remain differentiable and uniquely solvable. No comparison of coefficients on different walls enters. If the underlying obstacles coincide but continuous real Robin coefficients differ on an open patch, or if one uses Dirichlet and the other Neumann on the same component, equality of even the undifferentiated columns would impose zero Cauchy data on a wall patch. This is impossible by continuation. A frequency-dependent Robin coefficient would contribute a new derivative boundary term.

**What worked.** Comparing two actual fields removes all derivatives and permits unrelated directions. A possible sequence of varying hard-wall resonances would require orthogonal fields converging to a nonzero physical field. **Where it stops.** Finitely many exceptional frequencies may include the one prescribed in Problem 1. Moving the obstacle pair changes both the exceptional set and the covering number.

## 3. Allowing the incident wave to change to first order

Let \(H=\partial_k(F_1-F_2)(\cdot,d)\) at a collision. For any entire homogeneous Helmholtz incident field \(I\) at this frequency, denote its two scattered far fields by \(P_i I\). Then

\[
             H\ne(P_1-P_2)I.
\]

Indeed, subtract the total field produced by \(I\) from each frequency derivative \(V_i\). This preserves its inhomogeneous volume equation and homogeneous wall data. If the displayed inequality failed, the modified derivative difference would be outgoing with zero far field on \(G\). The argument of Experiment 1 gives the same contradiction. In particular \(H\) is outside the complex span of all incident-direction derivatives of \(F_1-F_2\) at \(d\). Incident derivatives of the plane wave are entire fixed-frequency Helmholtz solutions. Any differentiable variation of the direction together with **nonzero frequency speed** still separates the two columns to first order. The argument also allows a differentiable variation of the incoming amplitude or a common added Herglotz field.

For nested obstacles in three dimensions the conclusion is uniform over these incident corrections in the far-field norm. Write \(D_1\subsetneq D_2\) and \(F=F_1=F_2\), with the normalization of Problem 1. Set

\[
 L_F(h)=4\pi h(d)-2ik\int_{S^2}h(\omega)\overline{F(\omega)}\,d\omega .
\]

For any \(I\), \(L_F((P_1-P_2)I)=0\). Apply Green's identity separately on each truncated individual exterior to the total fields for \(I\) and the conjugate of the base total field. Both solve homogeneous equations, so each Wronskian has zero divergence and zero inner flux. On the outer sphere the base fields agree and the difference of the fields for \(I\) is outgoing. The far-field representation and the outgoing-outgoing-conjugate flux give the asserted identity as in [the time-delay calculation](stress.md). This annihilation holds for unordered pairs as well. For a nested pair the same calculation on the frequency derivative gives \(L_F(H)=2k\int_{D_2\setminus\overline D_1}|u_1|^2>0\). Therefore

\[
 \inf_I\|H-(P_1-P_2)I\|_\infty\ \ge\
 \frac{2k\int_{D_2\setminus\overline D_1}|u_1|^2}
      {4\pi+2k\|F\|_{L^1(S^2)}} .
\]

**What worked.** Even an arbitrary entire incident correction cannot cancel the frequency derivative. For nested rivals a continuous linear functional controls the distance from the closure of the whole correction space. **Where it stops.** For unordered rivals the corresponding signed difference of intensities need not be positive. The rough-domain proof still excludes exact cancellation but supplies no distance from the closure in that case.
