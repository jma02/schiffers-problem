# A single attained isolated mark identifies a quadratic oval

Fix \(K>4\), the physical planar obstacle \(D=f(\mathbb D)\), \(f(t)=t+t^2/K\), and one prescribed traveling plane wave at \(k>0\). All statements transform under physical similarity. Use the measured points
\[
 X_j=H(\lambda^j),\qquad H(q)=e+B_0q/(1-q)^2,\quad
 e=-1/K,\quad 0<\lambda<1,\quad B_0>0,\quad X_1=0 .
\]
Suppose a regular analytic arc of an admissible \(C^2\) rival sharing this column has a joint meromorphic continuation \(z,w\) on **any** connected Riemann surface \(X\). On the physical arc \(w=\bar z\). For every wavenumber and incidence direction, attainment of **any one** \(X_j\) by either projection forces the entire component to be the true oval. The fifth-order calculation below resolves off-axis incidence and leaves only finitely many pairs on the axis. The [sixth-order calculation](quadratic-oval-axial-finite-pairs.md) eliminates those pairs at the very same wavenumber.

Write \(a=ik\bar d/2,\ b=ikd/2\), with \(d=d_x+id_y\), and \(P=ab\). Use the normalized real charts
\[
 Z_j(s)=H(\lambda^j(1+s)),\qquad v_j=Z_j'(0)>0,\qquad
 Y(s)=H(1+s)=B_0/s^2+B_0/s+e .
\]
The true wall provides the remote graph \((Z_1,Y)\) and all consecutive finite graphs \((Z_j,Z_{j+1})\) in either characteristic order, on suitable sheets. The reached scattered characteristic traces in each sign \(\sigma=\pm1\) have the sharp exponential expansions at these marks from the [local pole and moment calculation](quadratic-oval-local-pole-graph.md). Both signs are supplied by the given physical field and its conjugate. All anchors below are the same ordinary real value \(L\) in the two coordinates.

## First three orders at a finite pair

If \(z\) attains \(X_i\), the [fiber test](quadratic-oval-transcendental-rival-arcs.md) restricts \(w\) to another mark, \(e,c_b=-K/4\), or infinity. Attainment of \(e\) already identifies the component. A companion at \(c_b\) cannot balance the isolated mark since even on the possible double cover its traces are bounded on the terminal turn. The same bounded-kernel argument as for a finite ordinary value then applies. A pole at the companion identifies the primary graph by the [local pole theorem](quadratic-oval-local-pole-graph.md). It remains to compare a finite pair \(Z_i(s),Z_j(h(s))\), where \(h\) is a convergent Puiseux germ with \(h(0)=0\). The traveling exponent transported to \(i\) has remote coefficient \(B_i\), either \(a\) or \(b\), by parity. The second characteristic at \(j\) has the complementary parity rule. Write \(B_j\) for its remote coefficient in this comparison.

In a growing sector the trace at a label \(l\) has leading equivalent
\[
          (-1)^l e^{\sigma(A_l Z_1(s)+B_l Y(s))}(1+O(s)),
\]
where \(A_l\) is the other incident coefficient. Compact histories are negligible and determination differences are exponentially small relative to this equivalent on smaller growing sectors. At two finite endpoints the kernels are bounded. Comparing the two traces in both directions along terminal rays makes their positive indicators equal in the common local parameter. More explicitly, a bound \(e^{C/r^\alpha}\) for one trace passes to the other with the same exponent and arbitrarily small increase of \(C\), by the bounded-kernel Volterra estimate on the finite-length Puiseux paths. The same implication holds for the coefficient on each ray, including zero by using any strictly positive upper weight. On an open family of growing rays this first forces the orders to agree, then equality of the real parts of the two leading complex exponents. Hence
\[
            h(s)=\gamma s(1+o(1)),\qquad
            \gamma^2=B_j/B_i .
\]
Indeed the known exponents in the two charts are of order two. The powers and coefficients are compared on a common ramified cover before returning to \(s\).

For brevity, a sign-even coefficient below means the mean of the two formal coefficients on their respective growing sectors. The normalized logarithms at a primary graph and after any finite chain have their first positive sign-even term
\[
                 C_3(B_l)s^3,\qquad C_3(B_l)=3P v_1/(4B_l^2 B_0).
\]
At a bounded finite graph the logarithmic correction from either terminal integral starts at order three and is sign-odd at that order. Thus comparing the finite pair gives \(C_3(B_i)=C_3(B_j)\gamma^3\). In conjunction with the displayed square this gives \(\gamma=1\) and \(B_i=B_j=:B\). If the labels have the same parity, this is possible only at axial incidence \(d=\pm1\). In the opposite-parity case the two traces come from the very same primary chirality. In the same-parity axial case the two primaries coincide by the physical reflection symmetry, with the chosen common real anchor. Thus in every surviving case the full primary expansions are identical.

The leading equivalents, the fact \(Z_1(0)=0\), and the relative \(O(s^3)\) terminal factors on a growing ray now give
\[
          Y(h)-Y(s)=D_0+O(s),\qquad
          e^{B D_0}=(-1)^{i-j+1}.
\]
Here a continuous logarithm on the tail gives a single constant. Convergent Puiseux comparison then implies \(h(s)=s+c s^3+O(s^4)\), \(D_0=-2B_0c\). The boundedness first rules out fractional exponents between one and three, and the \(O(s)\) error similarly rules them out between three and four.

## The fifth-order coefficient is an oriented area

For an oriented pair of labels put \(\Delta_{ij}=(X_i-L)v_j-(X_j-L)v_i\). On a finite zero graph the sign-even fifth-order coefficient in the logarithm of the ratio of the second trace to minus the first trace is
\[
                  C_5\,\Delta_{ij},\qquad
                  C_5=3P/(4B^2 B_0^2).
\]
In detail, at a finite trace \(F(Z_l(s))\) put \(\chi=\log F\) in the physical coordinate and \(v\) equal to the opposite endpoint minus \(L\). The logarithmic derivative with respect to \(v\) of its normalized integral factor \(A_\sigma(v)\) is
\[
        \frac{P Z_l'(s)}{\sigma B Y'(s)}
             -\frac{3P v_l}{4B^2 B_0^2}s^5+O(s^6)
\]
by the [terminal moment estimate](quadratic-oval-local-pole-graph.md). Integrate from \(v=0\) to the bounded opposite displacement. The first displayed term is sign-odd, including the possible changes of endpoint by a Puiseux germ. For the second term only the constant displacement contributes at order five. At \(Z_j(h)\) the same estimate holds in \(h=s+O(s^3)\). The zero equation \(F_i A_i+F_j A_j=\text{exponentially smaller terms}\) gives the claimed coefficient by subtracting the two logarithmic corrections in the order \(A_i-A_j\) for their logarithms. This calculation also shows there is no sign-even change at orders below five in any finite transfer.

Exchange the projections if needed to assume \(i\le j\). Compare the candidate finite pair with the chain of actual consecutive finite pairs in the same chiralities. At axial incidence either primary may be used. The common primary sign-even logarithm contributes \(3 C_3(B)c\,s^5\) to its difference between \(h\) and \(s\). Indeed its leading term is \(C_3(B)s^3\), and its fourth and higher terms change only at order six and higher. These are formal finite expansions with the sectorial differentiated remainder bounds proved in the moment calculation. Any previous finite transfers occurring before label \(i\) change only at orders higher than five in their sign-even parts on replacing \(s\) by \(h\). The remote exponential difference is entirely sign-odd. Hence
\[
     c=-\frac{T_{ij}}{3B_0 v_1},\qquad
     T_{ij}=\sum_{s=i}^{j-1}\Delta_{s,s+1}-\Delta_{ij}.
\]
In particular \(c\) is real. This formula allows \(i=j\), where both terms in \(T_{ii}\) vanish. The parity condition on \(D_0\) then requires \(1=-1\), excluding that case.

The anchor \(L\) cancels from \(T_{ij}\). In the real plane put \(P_i=(X_i,v_i)\). With \(x=X_i-e\) one has \(v_i=x\sqrt{1+4x/B_0}\), a strictly increasing strictly convex function of \(x>0\); its second derivative is \((4/B_0)(1+3x/B_0)/(1+4x/B_0)^{3/2}\). For \(j>i+1\), triangulation gives
\[
       T_{ij}=\sum_{s=i+1}^{j-1}\det(P_s-P_i,P_{s+1}-P_i)<0 .
\]
The inequality follows from strictly ordered chord slopes since \(X_i>X_s>X_{s+1}\). This is twice the signed area between the chain and its closing chord. For fixed \(i\), \(|T_{ij}|\) strictly increases with \(j\ge i+1\); it is bounded by \(2(X_i-e)v_i\), which tends to zero with \(i\) uniformly in \(j>i\).

Off the symmetry axis \(\Re B\ne0\), so the phase condition forces \(D_0=c=0\). Thus \(j=i+1\). On the axis \(B=\pm ik/2\); for any nonadjacent pair we necessarily have
\[
            k |T_{ij}|/(3v_1)=\pi n,\qquad
            n\ge1,\qquad n\equiv i-j+1\pmod 2 .
\]
At any fixed \(k\) this permits only finitely many nonadjacent pairs: the area bound excludes all sufficiently large smaller labels, and for each remaining smaller label strict monotonicity allows at most one larger label for each of finitely many eligible integers. Thus beyond a finite index only adjacent pairs can occur. Outside the countable union of these arithmetic lists over all nonadjacent pairs, every label has only adjacent partners even on the axis.

To remove the arithmetic exceptions, take \(s=e^t-1\) so that the remote phase \(H(e^t)\) is even. In that coordinate let \(w_i\) be the second derivative of \(H(\lambda^i e^t)\) at zero, and let \(T^w_{ij}\) be the triangle-area sum obtained by replacing each \(v_i\) by \(w_i\). The sixth coefficient and the signed first coefficient require \(T^w_{ij}/T_{ij}=4w_1/(3v_1)\) for nonadjacent labels. Writing \(x=X-e\), one has \(w=x(1+6x/B_0)\) and \(w''\ge3v''\). Convexity applied to \(w-3v\) makes the area ratio at least three, whereas \(4w_1/(3v_1)<\sqrt3\) for \(K>4\). Thus no nonadjacent pair survives. [Moment expansion and determinant calculation](quadratic-oval-axial-finite-pairs.md)

## Adjacent labels give the true germ

For \(j=i+1\), \(T_{ij}=0\) and \(h(s)=s+O(s^4)\). The genuine adjacent zero graph on its own reached determination is \((Z_i(s),Z_j(s))\). Fix a closed subsector of positive growth. At \((Z_i(s),Z_j(s+s^3 v))\), divide the genuine two-variable total by its first growing trace. Uniformly on a small fixed complex \(v\)-disk the result tends to \(1-\exp(-2\sigma B B_0v)\). Indeed the second trace has its value relative to the first fixed by the genuine zero at \(v=0\); moving its argument as displayed changes its leading exponential by precisely that limiting factor, and both bounded normalized terminal factors tend to one. The limit has nonzero derivative at zero. Cauchy's estimates and the exact zero at zero therefore bound the normalized modulus from below by \(c_1|v|\) on a sufficiently small fixed disk for all small \(s\).

On this same disk changing to the candidate determination changes the normalized total by \(O(e^{-c_2/|s|^2})\). At either finite mark a difference of traces on two fixed accesses has arbitrarily small order-two type. The terminal kernels are bounded, compact histories are bounded, and the terminal integrals of these trace differences retain their small-type bounds. Applying this estimate at \(v=(h(s)-s)/s^3=o(1)\) on the ray forces \(h(s)-s\) to be exponentially flat. The convergent Puiseux germ is therefore identically zero after subtraction of \(s\). The true algebraic relation between \(Z_i\) and \(Z_{i+1}\) holds on the whole connected continuation surface by the identity theorem, so the original arc identifies the true component.

## Nonalgebraic arcs and common essential singularities

A nonalgebraic matching arc omits \(e\) and **every** \(X_j\) in both projections on every joint continuation. In particular an arc parametrized by an arbitrary meromorphic pair on the complex plane or punctured plane identifies its component, by Picard. More generally suppose the pair is meromorphic on a connected compact Riemann surface minus a closed countable set. Fill all points at which both coordinates extend meromorphically to a neighborhood. If the remaining compact countable exceptional set were nonempty it would have an isolated point. On its punctured disk neither coordinate can have an essential singularity since each omits at least three fixed spherical values, by the great Picard theorem applied there. Both therefore extend, contrary to construction. The pair is meromorphic on the whole compact surface and its nonconstant first projection attains \(e\). This identifies the true oval. The argument permits both coordinates to have essential singularities at the same parameters before matching is imposed.

For an arbitrary connected false rival the interior Riemann map consequently encounters a continuation obstruction opposite the preimage of **every** mark, from any analytic wall arc. All the marks and \(e\) lie strictly inside each such rival. Repeating the [Riemann-map estimate for power ovals](power-oval-rival-continuation.md) with the set \(\{e,X_1,X_2,\ldots\}\), of diameter \(1/K\), gives
\[
       R\le K R_0+\sqrt{1+(K R_0)^2}
\]
for the radius of any disk of single-valued meromorphic continuation of an interior Riemann map of a real-analytic false rival. The enclosing radius \(R_0\) comes from the measured field and is uniform over all rivals. This bound is in the physical normalization \(f(t)=t+t^2/K\).
