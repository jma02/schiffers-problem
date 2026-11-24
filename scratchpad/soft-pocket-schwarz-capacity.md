# A fixed sound-soft pocket needs a positive-capacity obstruction to Schwarz reflection

Let \(W\subset\mathbb C\) be a bounded connected domain with finitely
many disjoint regular real-analytic Jordan boundary curves. Its local
Schwarz function \(S\) is holomorphic across each wall and satisfies
\(S(y)=\bar y\) on it. A **carrier** is a compact \(K\subset W\) such
that a *single-valued meromorphic* \(S\) on \(W\setminus K\) agrees with
all these wall germs from inside. Poles are allowed away from \(K\).
The complement need not be connected. Carriers exist: leave only
disjoint thin collars of the walls. Define the shape quantity
\[
 b(W)=\inf_K {\rm Cap}(K),\qquad
 {\rm Cap}(K)=\inf_{\substack{u\in C_c^\infty(\mathbb R^2;\mathbb R)\\
                                     u\ge1\ {\rm near}\ K}}
                       \int_{\mathbb R^2}(|u|^2+|\nabla u|^2).
\]
This is the inhomogeneous Sobolev capacity in the **plane**, not a
capacity requiring the test functions to vanish on the pocket wall.
In particular the infimum permits carriers approaching that wall.

**Theorem.** Suppose \(W\) lies in the connected exterior \(E_D\) of
a bounded \(C^2\) sound-soft obstacle. The total field of one prescribed
traveling plane wave at \(k>0\) cannot have zero Dirichlet trace on
\(\partial W\) unless \(b(W)>0\). The closure of \(W\) need not be
in \(E_D\): the pocket may touch the true obstacle or surround a
component in a hole. No smooth continuation through the true wall is
used. The same conclusion holds even for a single nonzero real
phase \(\Re(cU_d)\) vanishing on the wall.

More generally, use an incident wave
\(I_\mu(x)=\int_{S^1} e^{ikx\cdot d}\,d\mu(d)\) with a finite complex
Borel measure. **If \(b(W)=0\), any such returning measure must be
atomless.** Even a single atom mixed with arbitrary other atoms or a
continuous background is excluded. A smooth density is not thereby
excluded. The estimate below produces a strictly positive lower
bound on *every* admissible carrier if one physical return with an
atom exists. Its constant need not be known from the far field.

## 1. Parallel paths in the exact direction of one angular atom

Identify unit directions with complex numbers. Use the independent
characteristic variables \(z=x_1+i x_2,\ \zeta=x_1-i x_2\). Write
\(d_0\) for an atom of \(\mu\). A physical soft total field has the form
\[
 U=I_\mu+\int_{\partial D} \sigma(p)\,\tfrac i4
        H_0^{(1)}\!\left(k\sqrt{(z-p)(\zeta-\bar p)}\right)ds_p .
                                                               \tag{1}
\]
On the real plane the square root is positive; the single-layer
density is the negative total outer normal derivative in this
convention. It is bounded on the compact \(C^2\) wall by Dirichlet
regularity. The sign will not matter. This is the representation of
the actual exterior solution; there is no source inside a detached
pocket and no agreement asserted in hidden common fluid.

Choose a free arc of the *outer* wall of \(W\) from which one can
escape to infinity outside the filled pocket and \(\bar D\). To see
it exists, take a path in the open \(E_D\) from \(W\) to outside an
enclosing ball and take its last hit of the outer pocket wall. This
hit and a small disk about it are free. The outward side of the
disk is accessible and can be joined to infinity in the joint exterior.
Straighten the start along the outward normal and choose a simple
smooth escape path with a straight tail parallel to \(-i d_0\);
the direction can be chosen outside a large enclosing ball. Thicken
this one path to an injective smooth strip \(z=\Psi(s,t)\),
\(s\in J=(-a,a),\ t\ge0\), with the following properties:

- The starts form a short arclength-parametrised free wall arc.
  For \(t>0\) the strip is outside the filled pocket and has uniform
  positive clearance from \(\bar D\), including its starting edge.
- \(|\Psi_t|\) and \(|\Psi_t|^2/|\det D\Psi|\) are bounded. Uniformly
  in \(s\), \(\Psi(s,t)=-i d_0 t+O(1)\) as \(t\to\infty\).

A small normal collar gives the start; tubular coordinates along a
compact embedded connector give its middle, followed by translated
parallel rays. One can take the connector initially normal and join
its transverse sections to the starting wall chart in the free disk.
Shrinking the width on the compact part supplies the stated bounds.
All these choices precede \(K\). A general argument lifting *almost
every direction* from a mark does not by itself supply the required
direction when other angular mass accumulates at \(d_0\).

## 2. A length-area estimate including the monodromy of the true sources

Fix any carrier. At \(\Psi(s,0)\) lift each outward curve by the local
inverse of the antiholomorphic map \(y\mapsto\overline{S(y)}\) fixing
the wall, and denote the lift by \(Y(s,t)\). Local Schwarz reflection
exchanges the two sides, so the lift starts *inside* \(W\). Continue
the regular inverse as long as it exists in \(W\setminus K\); call its
stopping time \(L(s)\), possibly infinite. On the open set
\(0<t<L(s)\) the lift is locally an anticonformal map of \(z\) followed
in strip coordinates. Indeed continuation along a compact regular
segment persists for nearby segments, using finitely many inverse
charts. The initial inverses also exist on a collar of their
starting marks because \(K\) is compactly interior. Hence \(L\) is
lower semicontinuous, and the truncated lift domains and lengths are
measurable. The lift \(Y\) is globally **injective on this strip**:
its image coordinate
recovers \(z=\overline{S(Y)}\), and \(\Psi\) is injective. It cannot
exit through a pocket wall for \(t>0\), since there \(z=Y\) would
be on that wall. The reflected coordinate \(\zeta=\bar Y\) is
holomorphic in \(z\) on each such chart.

Apart from measure-zero many \(s\), a finite stop must approach \(K\).
The critical values on nonconstant sheets in \(W\setminus K\) form a
countable set; the disjoint primary curves meeting it account for
at most countably many marks. Constant components cannot carry a
regular inverse. At a finite target a pole cannot be a limit. A
subsequence converging to an interior regular point would instead
continue the inverse, by using a small target disk with a regular
inverse containing that subsequence and the target endpoint. A
boundary limit at \(t>0\) was just ruled out; compactness of
\(\bar W\) proves the assertion.

On each lifted path the wall identity gives \(U(z,\bar Y)=0\),
with the physical germ in (1) continued from the start. Both
characteristic factors stay nonzero on every compact lifted segment
since \(z,Y\in E_D\). The kernel logarithms are continued from their
initial real product logs, uniformly over compact source/path
segments. The wall identity holds initially on an open real wall
arc and therefore along the holomorphic graph by the identity theorem.

We need a sheet bound uniform in the carrier, not an estimate for
just the principal Hankel function at the endpoint. Put
\[
       m(y)=1+\int_{\partial D}|y-p|^{-1}\,ds_p .
\]
This function belongs to \(L^2(W)\) even for attached pockets. Near a
compact \(C^2\) wall in tubular coordinates it is bounded by
\(C(1+|\log {\rm dist}(y,\partial D)|)\): the local arclength integral
is bounded by \(C\int_0^1(\delta^2+h^2)^{-1/2}dh\), and the distant
part is bounded. The squared logarithm is integrable in the tube.
Conformal change of area and injectivity give
\[
 \int_J\int_0^{\min(T,L(s))} m(Y)^2 |Y_t|^2\,dt\,ds
 \le \sup\frac{|\Psi_t|^2}{|\det D\Psi|}\int_W m^2=:C_0 .          \tag{2}
\]
This applies to truncated lifts by exhaustion; it requires no
Jacobian bound on the Schwarz function. By Cauchy-Schwarz and
Markov, on at least half of \(J\) the weighted length of the lift
up to that time is at most \(\sqrt{2C_0 T/|J|}\).

At any surviving terminal point of these good marks write
\(Q_p=(z-p)(\bar Y-\bar p)\). Then \(|Q_p|\le C(1+T)\), since the
reflected points stay bounded. For the **continued** product logs,
\[
        \int_{\partial D}|\log Q_p|\,ds_p\le C(1+T+\sqrt T).        \tag{3}
\]
The starting logs are uniformly bounded. Integrate the two
logarithmic derivatives along the path: the primary one costs
\(O(T)\) by clearance and the bound on \(|\Psi_t|\); the reflected
one, integrated over sources in absolute value, costs at most the
weighted length in (2). Thus (3) also counts windings around material
in a hole. The source need not be a finite set of multipoles.

On every sheet the \(H_0^{(1)}(k\sqrt Q)\) series is an entire function
of \(Q\) plus a constant times \(J_0(k\sqrt Q)\log Q\); both entire
factors are bounded by \(C e^{C\sqrt{|Q|}}\). For example their
coefficients are dominated by
\((1+H_n)(k^2/4)^n/(n!)^2\) up to constants, with \(H_n\) harmonic
numbers, and \(1+H_n\le C2^n\).
[Bessel and logarithmic series](https://dlmf.nist.gov/10.8)
Equations (1) and (3) therefore bound the scattered part at good
surviving endpoints by \(C(1+T+\sqrt T)e^{C\sqrt{1+T}}\).

## 3. Recover the atomic mass and bound the capacity

Divide the continued incident field by
\(I_{d_0}(z,\zeta)=\exp[ik(\bar d_0 z+d_0\zeta)/2]\), whose modulus
is \(e^{kT/2+O(1)}\) at our endpoints. Uniformly for bounded
\(\zeta\) and \(z=-i d_0 T+O(1)\),
\[
                  I_\mu(z,\zeta)/I_{d_0}(z,\zeta)
                         \ \longrightarrow\ \mu(\{d_0\}).
\]
Indeed at \(d=d_0\) the ratio of kernels is one and elsewhere its
modulus is bounded by \(C\exp[-kT(1-\Re(\bar d d_0))/2]\).
Dominated convergence against total variation off that atom proves
uniform convergence, without a gap in angular support. The scattered
upper bound divided by \(I_{d_0}\) tends to zero. Choose **one finite
\(T\)** large enough that the zero-wall identity is impossible at
every good surviving endpoint, uniformly in \(K\). Thus at least
\(|J|/2\) of the marks must stop by \(T\), and their lifts approach
\(K\) except on the null exceptional set.

For any admissible test \(u\) for \({\rm Cap}(K)\), each such mark
satisfies
\[
 1\le |u(\Psi(s,0))|+
                    \int_0^{L(s)}|\nabla u(Y)|\,|Y_t|\,dt .
\]
The integral may be taken only up to a point entering the neighbourhood
where \(u\ge1\). Square, integrate and use (2) with \(m\) replaced by
\(|\nabla u|\). This gives
\[
 |J|/2\ \le\ 2\int_J |u(\Psi(s,0))|^2ds
                   +2TC_\Psi\int_W |\nabla u|^2
       \ \le\ C_T\|u\|_{H^1(\mathbb R^2)}^2 .
\]
The last step is the ordinary trace estimate on a fixed smooth arc,
also obtained by integrating the one-dimensional trace inequality
on its normal collar. This step matters when \(K\) approaches the
starting wall. Infimising proves \(b(W)>0\). For \(\Re(cU_d)\),
\(c\ne0\), the incident measure has the two distinct nonzero masses
\(c/2,\bar c/2\) at \(d,-d\); the conjugated layer uses \(H_0^{(2)}\),
which has the same bound with continued logarithms. Apply the
same proof to their sum.

**Worked:** the full variation of the source logarithms, averaged
over an injective strip, distinguishes a single traveling atom from
even an arbitrary continuous background. It gives a necessary
condition on the geometry of the *unperturbed* pocket. **What failed /
remains:** individual lifted paths can wind arbitrarily; a bound on
the two endpoint distances alone does not bound a Hankel sheet.
Positive \(b(W)\) is not sufficient for a pocket and there is no
universal positive constant asserted. General discrepancies may
have nonanalytic or nonsmooth seams. See [fixed examples and
countercontrols](soft-pocket-schwarz-examples.md). For finite-valued
continuation, also see [the degree-sensitive estimate](soft-pocket-lemniscate.md).
