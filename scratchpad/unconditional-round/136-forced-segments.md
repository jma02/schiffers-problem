# Locating compulsory material from a directional derivative of the measured wave

Let \(F\) be the full complex far field of a sound-soft obstacle for one prescribed traveling plane, at one \(k>0\). Write \(w\) for its scattered field near infinity. Choose a unit vector \(e\), put \(s=e\cdot x\), \(y=x-se\), and form
\[
 Z=(\partial_s-ik)w,\qquad F_Z(\theta)=ik(\theta\cdot e-1)F(\theta).
\]
The differentiated outgoing expansion gives this formula. The vector \(e\) is a choice in processing the original measured column. When it equals the incident direction this derivative also annihilates the incident wave.

The first test below applies to any compact region outside which \(Z\) has a known single-valued continuation. The second identifies specific straight segments that must lie in the **interior of every candidate**, when \(Z\) is an outgoing finite point multipole field. It also gives an obstruction on the original angular data in every odd dimension \(n\ge3\).

## A projection test for any compact carrier

Let \(C\) be compact and suppose the outgoing \(Z\) continues as a single-valued Helmholtz solution on its exterior, with any components used below reached from infinity. Write \(\pi x=y\). Choose \(R\) so large that \(C\) and all admissible candidates lie strictly between the reporting planes \(s=\pm R\); such an enclosure follows from the [finite-list argument](../../finite_list_short.tex). For \(y\notin\pi C\), calculate
\[
 H(y)=e^{-ikR}w(R,y)-e^{ikR}w(-R,y)
              -\int_{-R}^{R}e^{-ikt} Z(t,y)\,dt .
\]
This harmonic function of \(y\) vanishes on every unbounded component of \(e^\perp\setminus\pi C\). If it is nonzero anywhere in a component \(V\) of that complement, then
\[
                         \overline V\ \subset\ \pi K
\]
for **every** matching solid \(K\). In particular, a whole proposed core is excluded if its projection misses any part of \(V\).

Indeed integrate \((\partial_s-ik)W=Z\) along a free line starting from either reporting plane, using the respective measured value of \(w\) there. The two resulting functions solve Helmholtz on their tubes: \((\partial_s-ik)(\Delta+k^2)W=0\), with zero initial residual since the fields agree near their starting plane. Their difference is \(e^{iks}H(y)\), up to the sign of the subtraction. Helmholtz gives \(\Delta_y H=0\). It vanishes far outside a ball by use of the physical solution all along the line. If the line misses both \(K\) and \(C\), continuation along it gives \(H(y)=0\) by the same argument for \(K\). Nonzero values are dense in \(V\) when \(H\) is nontrivial there; \(\pi K\) is closed. This proves the test. One can also obtain the required \(Z\) from the single real field \(A=\Re(e^{-iks}w)\) wherever that field continues:
\[
                Z=e^{iks}\big(\partial_s A+i\Delta A/(2k)\big).
\]
This follows directly by applying Helmholtz to \(e^{iks}(A+iB)\).

## Exact line segments when the differentiated wave has finitely many point sources

Suppose \(n\ge3\) and \(F_Z\) is the radiation pattern of finite-order multipoles at finitely many real points \(a_j=(s_j,y_j)\). Equivalently it has a representation as a finite sum of polynomials in \(\theta\) times \(e^{-ik\theta\cdot a_j}\). Use an outgoing distribution \(Z\) representing that field and write, with \(L=\Delta+k^2\),
\[
                LZ=\sum_j P_j(\partial_s,\partial_y)\delta_{a_j}.
\]
The sign of the source convention above is fixed by \(LZ\). Combine coincident points and drop removable ones. On each line \(y=y_0\) containing marks, sort them by \(s_j\). For each open gap between successive marks, and for either unbounded end, take the following polynomial class at any \(s\) in the gap:
\[
 R_{y_0,s}(\eta)=
 \left[\sum_{\substack{y_j=y_0\\ s_j<s}}e^{-iks_j}P_j(ik,\eta)\right]
 \quad\hbox{in}\quad
 \mathbb C[\eta_1,\ldots,\eta_{n-1}]/(\eta_1^2+\cdots+\eta_{n-1}^2).
 \tag{1}
\]
The class is invariant under the choice of a point-supported correction to the representative \(Z\); its change in \(LZ\) specializes at \(\partial_s=ik\) to a multiple of \(\sum\eta_l^2\). Two multipole representations giving the same far field agree off their combined finite site set by Rellich and continuation, so the same invariance applies when comparing them after adding removable sites.

* A zero class means the physical determination of \(w\) from the complement of the lines extends regularly across every point of the open gap. The two unbounded ends always have zero class.
* A nonzero class means every point of the open gap is a nonremovable transverse singularity. For an attainable column the **closed segment** between its endpoint marks lies strictly inside a single material component of each compatible obstacle. Several adjoining compulsory segments on one line belong to the same component.
* For odd \(n\ge3\) an attainable column satisfying the finite multipole hypothesis must have at least one nonzero gap. In particular two distinct marks have the same transverse projection. If the hypothesis holds for a given \(e\), it cannot hold for any other oriented unit vector for that same nonempty obstacle's column.

Here is the distributional calculation. Integrate \((\partial_s-ik)W=Z\) with the physical scattered field as initial solution on a left half-space lying beyond all obstacles and sites. This distributional antiderivative exists by convolution in \(s\) with the forward step after multiplication by \(e^{-iks}\), using a cutoff to retain the fixed smooth initial solution. The residual \(LW\) is the corresponding antiderivative of \(LZ\) with zero initial value. On a gap in a tube meeting only one marked line it is
\[
                  LW=e^{iks}P(\partial_y)\delta_{y_0},
 \qquad
 P(\eta)=\sum_{y_j=y_0,\ s_j<s}e^{-iks_j}P_j(ik,\eta).
\]
The terms supported right on the marks are irrelevant inside the gap. The factor \(ik\) results from applying each longitudinal derivative of a delta to \(e^{-iks}\). Off the finite union of lines the resulting solution is analytic by ellipticity. It equals any candidate's physical field on the part of its connected exterior away from these lines: removing finitely many lines of codimension at least two from a connected open set leaves it path connected, and equality holds on an initial open set.

Let \(m=n-1\), and let \(G_m\) be the real Laplace fundamental solution satisfying \(\Delta_y G_m=\delta_0\). Subtract \(e^{iks}P(\partial_y)G_m(y-y_0)\) from \(W\) in the tube. The remainder is analytic across the line by elliptic regularity. A multiple of \(\sum\eta_l^2\) in \(P\) contributes only a distribution supported directly on the line. The remaining transverse derivatives are determined by the harmonic homogeneous parts of the polynomial modulo that ideal. If the highest nonzero part has degree \(l\), its term off the origin is a nonzero multiple of
\[
 |y-y_0|^{2-m-l}\,Y_l\!\left((y-y_0)/|y-y_0|\right)
\]
for a nonzero spherical harmonic \(Y_l\), with the logarithm in the case \(m=2,l=0\). This follows by taking trace-free homogeneous derivatives of the radial fundamental solution. The formula is valid also for complex coefficients. It diverges on some directions in every open cone, since \(Y_l\) cannot vanish on an open set. This establishes both alternatives and forces zero class on the right unbounded gap by comparison with the smooth far exterior.

For a nonzero gap, an interior point cannot be fluid for a matching obstacle. It cannot be a smooth wall point either. The open gap must already belong to the closed solid, so its line is tangent at any such wall point. The exterior then contains a transverse open cone of approach in the slice \(s=\mathrm{constant}\). The diverging term there contradicts boundedness of the native field up to a sound-soft wall. At each nonremovable mark \(Z\) itself is a nontrivial outgoing point multipole and diverges on some directions in every open spatial cone, by the same highest trace-free derivative argument for the leading Newtonian singularity. The native \(Z=(\partial_s-ik)w\) is bounded up to the \(C^2\) wall by boundary regularity. Thus all such marks are strictly inside every candidate as well. Removing artificial sites never removes a genuine endpoint at which the class changes. For a subdivision by an artificial mark inside a gap, the same transverse cone argument applies there. Compactness and connectedness now give the closed-segment assertion.

If all gaps have zero class, choose for each \(P\) on each gap a transverse polynomial \(Q\) with \(P(\eta)=|\eta|_{\rm alg}^2 Q(\eta)\), where \(|\eta|_{\rm alg}^2=\sum\eta_l^2\). Subtract \(e^{iks}Q(\partial_y)\delta_{y_0}\) restricted to each such interval from \(W\), using its indicator in the longitudinal variable. The result has \(L\)-source supported solely on the finite set of marks. It is outgoing because it agrees near infinity with the physical germ by regularity across all unbounded line portions. Hence the original \(w\) itself is an outgoing finite point multipole field. The [odd-dimensional finite multipole exclusion](../finite-point-source-exclusion.md) rules this out for a nonempty sound-soft obstacle and a single prescribed traveling plane. No analogous exclusion in even dimension is used here.

For nonparallel vectors \(e,e'\), the two line families intersect only at finitely many points. A compulsory singular gap for \(e\) contains a point off every \(e'\)-line. The two analytic determinations agree off the combined lines by connectedness and continuation from infinity, so regularity from the \(e'\) representation contradicts the transverse singularity there. For the opposite direction the two differentiated fields add to \(-2ik w\), which would itself be a finite point multipole. This proves uniqueness of the oriented direction in odd dimension.

## What this says for one measured quadrature

Suppose \(A=\Re(e^{-iks}w)\) admits single-valued real analytic continuation on \(\mathbb R^n\) except for finitely many isolated marks, with at most power growth there. It has a distributional extension across the marks (subtract a sufficiently long Taylor polynomial of each test function locally). The displayed formula for \(Z\) then gives a distribution solving Helmholtz off the marks and outgoing at infinity. Its \(L\)-source is a finite sum of multipoles. Thus (1) applies. In odd dimensions, a scalar continuation with isolated finite-order marks cannot have all those marks at different transverse positions. A recovered nonzero gap gives a positive diameter bound for one *specified* compulsory piece of every candidate, without any restriction on its number of components. If a proposed region for a buried replacement omits part of that piece in the replaced host component, the replacement is excluded.

As a check, take a compact line source \(LW=i e^{iks}\mathbf1_{(a,b)}(s)\delta_0(y)\) and its outgoing solution. Differentiating gives \(LZ=i e^{ika}\delta_{(a,0)}-i e^{ikb}\delta_{(b,0)}\); the classes in order are \(0,i,0\). On the middle interval \(W-i e^{iks}G_m(y)\) is regular, so the real demodulated quadrature extends across the open segment although the full field diverges there. A source and one incident plane realize this calculation. Existence of a sound-soft wall for those data is a separate requirement.

An arbitrary one-wave far field need not have a finite multipole derivative, and two shapes can both surround the same compulsory segment. There is no contradiction for an arbitrary buried pair yet. The first projection test still applies when the singularities of the differentiated wave occupy a general compact carrier.
