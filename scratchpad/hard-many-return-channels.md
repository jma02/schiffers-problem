# Many independent large responses are necessary for a buried hard wall

Fix a reference hard obstacle \(D\), \(k>0\), and the prescribed sequence
from [the containment result](hard-positive-trace.md): its closure
contains an open aperture, or in two dimensions it is any infinite
sequence of distinct directions. Solids on both sides are bounded, with
compact \(C^2\) walls, connected exteriors and homogeneous Neumann
condition. Multiple solid components and handles are allowed, sealed
fluid cavities are not. All measurements are the original, separate
plane-wave columns at that one \(k\).

The [previous obstruction](hard-inward-resolvent.md) requires the
largest singular value of the localized outgoing resolvent to diverge
if distinct rivals match prefixes of unbounded length. Here **every
fixed-index singular value must diverge**, even for a restricted source
and observation operator which never examines the near field inside the
rival chambers. This rules out arbitrarily large amplification confined
to any *fixed number* of input-output channels. It does not bound the
number of channels an unrestricted solid can have. In the plane the
necessary gain grows **at least exponentially in the number of distinct
matched directions**. In higher dimensions there is a quantitative
version in terms of angular coverage.

## 1. Fixed sources and an accessible observation region

By the finite-prefix containment and clearance theorem, all sufficiently
late exact rivals \(K\) lie inside \(\bar D\). Every changed component
\(\Sigma\) of \(\partial D\) is globally analytic and **one fixed
two-sided collar** of it is free of every rival changing it. A distinct
contained rival must change at least one component. Choose a fixed
nonempty wall patch on each potentially changed component. Given
\(q\ge1\), choose \(q\) distinct points \(p_i\) of that patch and \(r>0\)
so that the closed balls \(\bar B_{4r}(p_i)\) are disjoint and lie in the
free collar. When considering this component, only rivals changing it
are tested. Denote the outward normals by \(\nu_i\).

The key change from the approaching-pole proof is to put a **normal
dipole exactly at the true wall point**, in the open fluid of the rival.
Put \(h_i(x)=\nu_i\cdot\nabla_{p_i}\Phi_k(x-p_i)\), with
\((-\Delta-k^2)\Phi_k=\delta_0\). Fix cutoffs \(\chi_i\) supported in
\(B_{3r}(p_i)\), equal to one on \(B_{2r}(p_i)\), and set
\[
 f_i=2\nabla\chi_i\cdot\nabla h_i+(\Delta\chi_i)h_i .
\]
These loads are supported in the fixed disjoint annuli
\(W_i=B_{3r}(p_i)\setminus\bar B_{2r}(p_i)\) (up to their null edges).
They are fixed smooth loads, independent of the prefix length, rival
and gain threshold. Each is nonzero: otherwise \(\chi_i h_i\) would be
a compactly supported outgoing free dipole solution, contrary to the
free dipole's nonzero far field and uniqueness. Thus disjoint support
makes \(Ja=\sum_i a_i f_i\) injective. Let \(R_K\) be the outgoing
Neumann resolvent at \(k\), from loads supported in \(W=\bigcup_i W_i\).

The outputs are on \(\mathcal O\), a **fixed bounded open** subset of
\(E_D\cup\bigcup_i B_{4r}(p_i)\), independent of \(K\).
Use the union of \(B_{3r}(p_i)\), a free annulus about a large enclosing
sphere, and finitely many overlapping open balls in \(E_D\) connecting
that annulus to the exterior half of each probe ball. Such paths exist
by connectedness. Choose the balls with positive overlap; only interior
estimates on compact subsets will be needed. The outer annulus is
disjoint from all \(W_i\). Define
\[
        T_K:L^2(W)\longrightarrow L^2(\mathcal O),
                    \qquad T_K f=(R_K f)|_{\mathcal O}.
\]
This operator is compact for each fixed admissible \(K\), by local elliptic
estimates or restriction of its bounded \(H^1\) solution on a larger
truncated exterior and Rellich compactness there. The observation set
and all the loads lie in rival fluid. There is no uniform estimate on
the whole truncated rival exterior in what follows.

**Claim.** For fixed \(q,L<\infty\), some finite prefix excludes every
distinct rival changing \(\Sigma\) with \(s_q(T_K)\le L\), where
singular values decrease and are counted with multiplicity. One can
take the largest of the finitely many component-specific prefixes.
In particular the \(q\)-th singular value of the full localized
resolvent from the previous note must tend to infinity along **every**
sequence of distinct-from-\(D\) rivals matching prefixes tending to
infinity: \(T_K\) is its compression by contractions. The claim applies
also for bounded gain after subtraction of *any rival-dependent*
operator of rank \(<q\), irrespective of the size of that operator.
In fact the **least** gain on the one fixed \(q\)-dimensional source
space \({\rm ran}\,J\) tends to infinity.

## 2. Zero angular samples and a nonzero local flux

For any coefficient vector \(a\) of Euclidean norm one let
\[
      v=R_K Ja,\qquad w=v+\sum_i a_i\chi_i h_i
                 =\sum_i a_i\,\partial_{\nu_i,p_i}G_K(\cdot,p_i).
\]
The identity follows by applying the operator to the cutoffs; their
supports avoid the actual rival wall. On every compact subset of
\(\mathcal O\setminus\{p_i\}\) the homogeneous field \(w\) has local
\(L^2\) norm at most \(C M\), \(M=1+\|T_K Ja\|_2\). Its far field
vanishes at \(-d_j\) for *each* matched direction: mixed reciprocity
identifies the dipole far field with a nonzero constant times
\(\nu_i\cdot\nabla u_K(p_i,d_j)\). This is zero by equality in
\(E_D\), the true Neumann condition and continuity of the rival field
at the mark. No Green kernel of \(D\) with a pole on its own wall is
used.

On the other hand, with \(S_i=\partial B_r(p_i)\), outward radial
normal \(n\), and \(\phi_i=\sin(k\nu_i\cdot(x-p_i))/k\), Green's
bilinear identity gives exactly
\[
            \int_{S_i}(w\partial_n\phi_i-\phi_i\partial_n w)=a_i .
                                                                    \tag{1}
\]
Indeed a parameter derivative of \(\delta_{p_i}\) paired with \(\phi_i\)
is \(+\partial_{\nu_i}\phi_i(p_i)=1\); regular fields contribute zero.

If for a sequence of longer and longer matching prefixes there were
unit \(a_n\) with \(M_n\) bounded, take \(a_n\to a\) on a subsequence.
Interior estimates give smooth convergence of a subsequence of \(w_n\)
on compact pole-free subsets of \(\mathcal O\). Cauchy convergence on
the enclosing sphere and the outgoing representation give an outgoing
limit there with convergent far fields. It has every \(-d_j\) as a
zero, hence vanishes identically in angle. Rellich and continuation
through \(\mathcal O\setminus\{p_i\}\) make the limit zero around every
\(S_i\). Equation (1) would give \(a_i=0\) for all \(i\), impossible.
Since this holds for the least-gain vector on \({\rm ran}\,J\),
the singular-value min-max principle proves the claim. A norm bound
after subtraction of an operator of rank less than \(q\) bounds
\(s_q\), even when its exceptional subspace varies with the rival.

**Worked:** independent test sources can be placed on any small changed
patch. A dipole placed at the true wall has both the exact angular
zeros and an exact nonzero local flux at a *fixed* radius. **What failed:** one
cannot just apply the old operator-norm argument \(q\) times. Many
large output columns can be parallel; the common bound has to be on a
linear combination, and its coefficients must be tracked through
reciprocity and continuation. This is not a count of resonance poles.

## 3. Any finite number of large channels really is possible

One can even fit the controls for **all** \(P\) in a *single* fixed
enclosing ball \(B_A\), at the same prescribed \(k\). Start with two
unit lobes joined symmetrically by a smooth narrow cylindrical neck
of fixed length and radius \(\eta\); keep its middle third straight,
and the whole connected dumbbell in a fixed ball. An odd trial equal
to \(+1,-1\) in the lobes and linear through the middle third of the
neck has zero mean, energy \(O(\eta^{N-1})\), and squared mass bounded
below. The positive first nonconstant Neumann eigenvalue \(\lambda_2\)
therefore tends to zero. Scaling the entire cell by \(\sqrt{\lambda_2}/k\)
makes that eigenvalue *exactly* \(k^2\) in arbitrarily small diameter.
Fit countably many such fixed cells \(Q_i\) inside disjoint small balls
in \(B_A\). Each is a smooth topological ball with a Neumann mode
\(\psi_i\) at \(k^2\). Surround each by a thin smooth hard shell with
one shrinking aperture; use an outer tubular offset of thickness less
than the individual collar radius, cut a transverse opening, and
smooth its lips away from the rest of the inner wall, removing material.
This keeps \(Q_i\) fluid and leaves its wall unchanged away from a
neighborhood shrinking to one point. At stage \(n\) use only the first
\(n\) shells, shrinking every fixed aperture to zero as \(n\to\infty\).
Every finite array has connected exterior. No limit array is asserted
to be admissible.

For any fixed \(P\), take smooth compactly supported unit loads \(g_i\)
in the first \(P\) cells with \(\int_{Q_i}g_i\bar\psi_i\ne0\).
As \(n\to\infty\), the *least*
output norm over all unit combinations \(\sum a_i g_i\) tends to
infinity for observations in a ball enclosing everything with clearance.
Otherwise choose a bounded sequence of outputs and take \(a_n\to a\).
A source-free annulus and the real energy identity give a uniform
\(H^1\) bound inside a slightly smaller enclosing sphere. Restrict to
each \(Q_i\) and pass to weak limits. Tests supported away from its
one aperture point satisfy the closed-cell weak Neumann equation in
the limit; such tests are dense in \(H^1(Q_i)\) by the zero \(H^1\)
capacity of a point in \(N\ge2\). Testing with \(\psi_i\) gives
\(a_i\int g_i\bar\psi_i=0\) for every \(i\), contradicting \(\|a\|=1\).
This is a coupled physical argument; no sum of independent approximate
scatterers is substituted for the actual array.

**Worked:** by min-max the same sequence of physical arrays has
\(s_P\to\infty\) for every fixed \(P\), at one prescribed \(k\) in one
fixed enclosure, not just \(s_1\to\infty\).
**What it does not show:** these loads are *inside the chambers*, not
in the fixed free wall balls with observation accessible from infinity.
No stationarity of any prescribed plane-wave column has been asserted.

## 4. A quantitative lower bound for the gain in the plane

In \(N=2\) there are constants \(b_q,c_q>0, m_q<\infty\), depending
on the reference, frequency, fixed probes and sequence but not on the
rival, such that every distinct matching rival changing this component
at prefix length \(m\ge m_q\) satisfies
\[
                       1+s_q(T_K)\ \ge\ b_q \exp(c_q m).            \tag{2}
\]
No angular separation or grid regularity of the *distinct* directions
is required. The proof has two distinct propagation costs; the
factorially small exterior far field is not itself a small near field.

For every unit vector \(a\), use the outgoing \(w\) and \(M=1+\|T_KJa\|_2\)
of section 2. Outside a fixed large circle of radius \(R\) it is
homogeneous. Its Cauchy traces there are bounded by \(C M\) by interior
estimates on the outer annulus; denote its far field by \(F\).

Write \(z=e^{i\theta}\) for angular position, and use the holomorphic
complex direction \(((z+z^{-1})/2,(z-z^{-1})/(2i))\). Green's formula
on the fixed circle gives \(|F(z)|\le C M e^{C R'}\) on
\(|z|=R',1/R'\) for \(R'\ge2\), since only the exponential plane
factor and its first normal derivative occur. On the real circle
\(F\) vanishes at the \(m\) prescribed receiver angles by reciprocity.
Divide by \(z^{-l}\prod_{j=1}^m(z-z_j)\), \(l=\lfloor m/2\rfloor\);
the quotient is holomorphic on the closed annulus. Its two boundary
bounds and the maximum principle give on \(|z|=1\)
\[
 \|F\|_\infty\le CM e^{C R'}2^m(1-1/R')^{-m}(R')^{-l}.
\]
Choose \(R'=m\) for large \(m\): \(\|F\|_\infty\le
M\exp[-(m/2)\log m+O_D(m)]\).

On a fixed annulus strictly beyond \(R\), split the outgoing circular
Hankel expansion into \(|n|\le\lfloor m/4\rfloor\) and its tail. Each
low coefficient from the far field is bounded by \(C\|F\|_\infty\),
with only a unit-modulus degree phase in this normalization. On any
fixed positive radial interval the first \(l'\) Hankel factors grow at
most \(\exp[l'\log l'+O(l')]\) for large \(l'\), by the fixed-argument
large-order asymptotic of \(Y_n\) and the much smaller \(J_n\).
The low sum thus costs at most \(CM e^{-c m\log m}\). For the high
orders use instead the trace Fourier coefficients on radius \(R\)
bounded by \(CM\); uniformly at radii \(R_1\le s\le R_2\) with
\(R<R_1\), \(|H_n^{(1)}(ks)/H_n^{(1)}(kR)|\le C(R/R_1)^{|n|}\).
This follows from the same asymptotic uniformly on compact positive
intervals, increasing \(C\) for finitely many orders. Choose all three
radii inside the free part of \(\mathcal O\). Hence \(w\) there is
\(O(M e^{-c' m})\), including on a fixed small ball of this annulus.

The outer smallness now propagates to all of \(\bigcup_i S_i\) by
**fixed** finite ball chains in \(\mathcal O\) avoiding all poles. No
wall or singularity is crossed in the rival's domain. Cover the compact
spheres by finitely many such terminal balls. In all enlarged balls the
norm is \(O(M)\): the regular field is bounded in \(L^2(\mathcal O)\)
and the cutoff free dipoles stay a fixed distance from their poles.
For the three-ball steps lift \(w\) to the harmonic function
\(e^{ks}w(x)\) in one extra coordinate. Harmonic ball \(L^2\) norms
are logarithmically convex in log radius by the orthogonal homogeneous
expansion. Start with a smaller lifted ball in the small outer annulus,
and put each successive small ball inside its predecessor's intermediate
ball. Finitely many steps replace \(e^{-c'm}\) by \(e^{-c''m}\) for
some \(c''>0\). Interior estimates give \(|w|+|\nabla w|\le CM
e^{-c''m}\) on all the target spheres. By (1) at least one flux has
modulus \(\ge1/\sqrt q\); hence \(M\ge b\exp(c''m)\), uniformly for
**every** unit coefficient vector. With \(\|J\|<\infty\), min-max on
\({\rm ran}\,J\) gives (2) after adjusting constants. The same bound
holds for the full localized resolvent; one may minimize the finitely
many constants over possible changed components.

**Worked:** the real zeros need not be evenly spaced. Balancing the
zero polynomial by a Laurent monomial controls it on both boundary
circles of the complex annulus. **What failed:** applying a far-to-near
estimate to an approaching monopole with the pole distance tending to
zero does not justify a uniform exponent. Fixed wall dipoles and the
fixed-radius flux (1) remove that additional continuation cost.

## 5. A coverage version in arbitrary dimension

Here require the measured set at this prefix to have geodesic covering
radius \(h=\max_{\omega\in S^{N-1}}\min_{j\le m}{\rm dist}(\omega,-d_j)\)
on the **whole** receiver sphere. Assume the preliminary containment and
clearance prefix is included. For \(h\) sufficiently small, (2) holds
with \(m\) in the exponential replaced by \(1/h\), with different
constants. A full-sphere grid is a stronger hypothesis than a sequence
dense in one aperture; sections 1-2 do not require a grid.

Indeed truncate the far representer's plane exponential on the fixed
enclosing sphere at Taylor degree \(l-1\). Its normal derivative has
one additional linear direction factor. This gives a spherical
polynomial \(P_l\) of degree at most \(l\) and a uniform remainder
\(\epsilon_l\le C M(C_0/l)^l\) on the real unit sphere, by the
exponential series on a bounded spatial sphere. The restriction of
\(P_l\) to any great circle is a trigonometric polynomial of degree
\(\le l\). Bernstein's inequality along the shortest geodesic to a
sample gives \(\|P_l\|_\infty\le\epsilon_l+lh\|P_l\|_\infty\),
since \(F\) vanishes at all samples. Choose \(l=\lfloor1/(2h)\rfloor\).
Then \(\|F\|_\infty\le3\epsilon_l\).

For the low spherical harmonics through \(l/2\) the radial factors are
\(s^{-(N-2)/2}H_{n+(N-2)/2}^{(1)}(ks)\), with degree-independent
far coefficient modulus up to a fixed normalization. Projection onto
each degree in sup norm costs at most its dimension by the addition
theorem, hence only a polynomial factor. The same fixed-argument Hankel
estimates as in section 4 give low sum \(CM e^{-c l\log l}\); the
tail from the bounding-sphere trace is at most \(CM e^{-c'l}\) on a
separated outer annulus, absorbing its polynomial factors. The fixed
ball chains and flux now imply \(M\ge b\exp(c/h)\). For a design with
\(h_m\le C m^{-1/(N-1)}\) this gives stretched exponential growth in
\(m\). A list confined to a lower-dimensional great circle in \(N>2\)
does not give this conclusion: a nonzero spherical polynomial can
vanish on that whole circle.

## Independent checks

[The numerical control](wall_dipole_control.py) uses five point dipoles
at radius 2.4 in the actual exterior of a radius-1.2 hard disk, at
\(k=1\). Directly integrating the Green flux around the five **different**
marks reproduces the identity matrix to \(4.5\cdot10^{-16}\). The
radial derivative of a physical plane-wave total, computed separately,
predicts the dipole far field to \(4.3\cdot10^{-6}\) at radius \(10^5\).
Choosing a source combination to cancel four angular readings gives
nonzero held-out readings (norm 0.237); it does not match plane-wave
columns for two obstacles.

As a continuation control, \(H_l^{(1)}(s)\sin(l\theta)\) has \(2l\)
exact real zeros. Normalized on radius 2, the far amplitude at \(l=64\)
is of order \(10^{-87}\); the amplitude on radius 4 is instead about
\(1.049\,(1/2)^{64}\). This is a formal outgoing mode, not a collision.
It checks why one must spend part of the factorial angular smallness
before propagating an **exponential** near-field estimate. Another
test clusters 25 of 31 zeros into an arc of width 0.05 radians.

**What remains:** (2) is a necessary condition for an exact match, not
a stability estimate for noisy data. The constants depend on the
reference, collar and number of marks. We have neither a universal
upper bound on this accessible multi-channel gain for arbitrary hard
walls nor a construction attaining it while matching the prescribed
physical columns. The aperture array only demonstrates unbounded gain
for internal sources. The single-wave problem is unchanged.
